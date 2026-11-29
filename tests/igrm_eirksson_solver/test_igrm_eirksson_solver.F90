module eriksson_source_balance_data

   implicit none
   private

   integer(kind=4), parameter, public :: CONSTANT_SOURCE = 1
   integer(kind=4), parameter, public :: LINEAR_TIME_SOURCE = 2
   integer(kind=4), save, public :: source_kind = CONSTANT_SOURCE
   real(kind=8), save, public :: source_time = 0.d0

   public :: balance_forcing

contains

function balance_forcing(un, du, X) result(value)
   implicit none

   real(kind=8), intent(in) :: un, du(3), X(3)
   real(kind=8) :: value, phi

   phi = X(1)*(1.d0 - X(1))*X(2)*(1.d0 - X(2))* &
         X(3)*(1.d0 - X(3))
   select case (source_kind)
   case (CONSTANT_SOURCE)
      value = phi
   case (LINEAR_TIME_SOURCE)
      value = source_time*phi
   case default
      value = 0.d0
   end select
   value = value + 0.d0*un + 0.d0*sum(du)

end function balance_forcing

end module eriksson_source_balance_data


program test_igrm_eirksson_solver

   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use ADSS, only: Cleanup_ADS, Cleanup_data, Initialize_igrm
   use communicators, only: Cleanup_Communicators, CreateCommunicators
   use eriksson_source_balance_data, only: balance_forcing, &
      CONSTANT_SOURCE, LINEAR_TIME_SOURCE, source_kind, source_time
   use input_data, only: TIME_SCHEME_BE, TIME_SCHEME_DG, TIME_SCHEME_PR
   use my_mpi, only: GatherFullSolution
   use parallelism, only: Cleanup_Parallelism, InitializeParallelism, MYRANK
   use Setup, only: ADS_compute_data, ADS_Setup
   use time_scheme, only: TimeScheme3D
   use transient_scheme, only: AdvanceErikssonStep, &
      ConfigureErikssonTimeScheme, ForcingEvaluationTime

   implicit none

   integer(kind=4), parameter :: NELEM(3) = (/1, 1, 1/)
   integer(kind=4), parameter :: P_TEST(3) = (/3, 3, 3/)
   integer(kind=4), parameter :: C_TEST(3) = (/2, 2, 2/)
   integer(kind=4), parameter :: P_TRIAL(3) = (/2, 2, 2/)
   integer(kind=4), parameter :: C_TRIAL(3) = (/1, 1, 1/)
   integer(kind=4), parameter :: FULL_STEPS = 3
   real(kind=8), parameter :: TIME_STEP = 0.1d0
   real(kind=8), parameter :: ZERO_VELOCITY(3) = 0.d0
   real(kind=8), parameter :: COEFFICIENT_TOLERANCE = 2.d-11
   real(kind=8), parameter :: RESIDUAL_TOLERANCE = 2.d-11
   integer(kind=4), parameter :: SCHEMES(3) = &
      (/TIME_SCHEME_DG, TIME_SCHEME_PR, TIME_SCHEME_BE/)
   integer(kind=4), parameter :: SOURCES(2) = &
      (/CONSTANT_SOURCE, LINEAR_TIME_SOURCE/)

   integer(kind=4) :: checks, failures, ierr, cleanup_ierr
   integer(kind=4) :: ischeme, isource

   checks = 0
   failures = 0

   call InitializeParallelism(1, 1, 1, ierr)
   call check('one-rank MPI initialization succeeds', ierr == 0)
   call CreateCommunicators(ierr)
   call check('directional communicators initialize', ierr == 0)

   do ischeme = 1, size(SCHEMES)
      do isource = 1, size(SOURCES)
         call run_balance_case(SCHEMES(ischeme), SOURCES(isource))
      end do
   end do

   call Cleanup_Communicators(cleanup_ierr)
   call check('communicator cleanup succeeds', cleanup_ierr == 0)

   if (MYRANK == 0) then
      if (failures == 0) then
         write (*, '(A,I0,A)') 'PASS (', checks, &
            ' transient Eriksson source-balance checks)'
      else
         write (*, '(A,I0,A,I0,A)') 'FAIL (', failures, ' of ', checks, &
            ' transient Eriksson source-balance checks)'
      end if
   end if

   call Cleanup_Parallelism(cleanup_ierr)
   if (failures /= 0) stop 1

contains

subroutine run_balance_case(scheme_id, requested_source)
   integer(kind=4), intent(in) :: scheme_id, requested_source

   type(ADS_Setup) :: ads_test, ads_trial
   type(ADS_compute_data) :: ads_data
   type(TimeScheme3D) :: scheme
   real(kind=8), allocatable :: coefficients(:, :, :)
   real(kind=8) :: amplitude, maximum_difference, maximum_residual
   real(kind=8) :: expected, old_time
   integer(kind=4) :: ix, iy, iz, local_ierr, step
   character(len=96) :: label

   call Initialize_igrm(NELEM, P_TEST, C_TEST, P_TRIAL, C_TRIAL, &
                        ads_test, ads_trial, ads_data, local_ierr)
   call check(case_label(scheme_id, requested_source, 'spaces initialize'), &
              local_ierr == 0)
   if (local_ierr /= 0) return

   ads_test%tau = TIME_STEP
   ads_trial%tau = TIME_STEP
   ads_data%R = 0.d0
   call ConfigureErikssonTimeScheme(scheme_id, TIME_STEP, scheme, &
                                    diffusion=0.d0, &
                                    velocity=ZERO_VELOCITY)

   source_kind = requested_source
   maximum_residual = 0.d0
   do step = 1, FULL_STEPS
      old_time = real(step - 1, kind=8)*TIME_STEP
      source_time = ForcingEvaluationTime(scheme_id, old_time, TIME_STEP)
      call AdvanceErikssonStep(scheme, step, ads_test, ads_trial, ads_data, &
                               local_ierr, maximum_residual, balance_forcing)
      call check(case_label(scheme_id, requested_source, &
                            'full step returns success'), local_ierr == 0)
      if (local_ierr /= 0) exit
      call check(case_label(scheme_id, requested_source, &
                            'linear solve residual is finite and small'), &
                 ieee_is_finite(maximum_residual) .and. &
                 maximum_residual >= 0.d0 .and. &
                 maximum_residual <= RESIDUAL_TOLERANCE)
      call GatherFullSolution(0, ads_data%FF, coefficients, ads_trial%n, &
                              ads_trial%p, ads_trial%s)
      if (MYRANK == 0) then
         amplitude = expected_amplitude(scheme_id, requested_source, step)
         maximum_difference = 0.d0
         do iz = lbound(coefficients, 3), ubound(coefficients, 3)
            do iy = lbound(coefficients, 2), ubound(coefficients, 2)
               do ix = lbound(coefficients, 1), ubound(coefficients, 1)
                  expected = 0.d0
                  if (ix == 1 .and. iy == 1 .and. iz == 1) &
                     expected = amplitude/8.d0
                  maximum_difference = max(maximum_difference, &
                     abs(coefficients(ix, iy, iz) - expected))
               end do
            end do
         end do
         write (label, '(A,1X,ES12.4)') &
            'complete coefficient maximum difference', maximum_difference
         call check(case_label(scheme_id, requested_source, trim(label)), &
                    maximum_difference <= COEFFICIENT_TOLERANCE)
         call check(case_label(scheme_id, requested_source, &
                    'all six Bernstein boundary coefficient planes vanish'), &
                    boundary_coefficients_are_zero(coefficients))
         deallocate (coefficients)
      end if
   end do

   call Cleanup_ADS(ads_test, cleanup_ierr)
   call check(case_label(scheme_id, requested_source, &
                         'test-space cleanup succeeds'), cleanup_ierr == 0)
   call Cleanup_ADS(ads_trial, cleanup_ierr)
   call check(case_label(scheme_id, requested_source, &
                         'trial-space cleanup succeeds'), cleanup_ierr == 0)
   call Cleanup_data(ads_data, cleanup_ierr)
   call check(case_label(scheme_id, requested_source, &
                         'runtime-data cleanup succeeds'), cleanup_ierr == 0)

end subroutine run_balance_case

pure function expected_amplitude(scheme_id, requested_source, completed_steps) &
   result(value)
   integer(kind=4), intent(in) :: scheme_id, requested_source, completed_steps
   real(kind=8) :: value, abscissa

   if (requested_source == CONSTANT_SOURCE) then
      value = real(completed_steps, kind=8)*TIME_STEP
      return
   end if

   select case (scheme_id)
   case (TIME_SCHEME_DG)
      abscissa = 0.5d0
   case (TIME_SCHEME_PR)
      abscissa = 2.d0/3.d0
   case (TIME_SCHEME_BE)
      abscissa = 1.d0
   case default
      abscissa = 0.d0
   end select
   value = TIME_STEP*TIME_STEP*( &
      0.5d0*real(completed_steps*(completed_steps - 1), kind=8) + &
      abscissa*real(completed_steps, kind=8))

end function expected_amplitude

pure logical function boundary_coefficients_are_zero(values) result(matches)
   real(kind=8), intent(in) :: values(0:, 0:, 0:)

   matches = maxval(abs(values(0, :, :))) <= COEFFICIENT_TOLERANCE .and. &
             maxval(abs(values(ubound(values, 1), :, :))) <= &
                COEFFICIENT_TOLERANCE .and. &
             maxval(abs(values(:, 0, :))) <= COEFFICIENT_TOLERANCE .and. &
             maxval(abs(values(:, ubound(values, 2), :))) <= &
                COEFFICIENT_TOLERANCE .and. &
             maxval(abs(values(:, :, 0))) <= COEFFICIENT_TOLERANCE .and. &
             maxval(abs(values(:, :, ubound(values, 3)))) <= &
                COEFFICIENT_TOLERANCE

end function boundary_coefficients_are_zero

function case_label(scheme_id, requested_source, detail) result(label)
   integer(kind=4), intent(in) :: scheme_id, requested_source
   character(*), intent(in) :: detail
   character(len=180) :: label
   character(len=8) :: scheme_name, source_name

   select case (scheme_id)
   case (TIME_SCHEME_DG)
      scheme_name = 'dg'
   case (TIME_SCHEME_PR)
      scheme_name = 'pr'
   case (TIME_SCHEME_BE)
      scheme_name = 'be'
   case default
      scheme_name = 'unknown'
   end select
   if (requested_source == CONSTANT_SOURCE) then
      source_name = 'constant'
   else
      source_name = 'linear-t'
   end if
   label = trim(scheme_name)//'/'//trim(source_name)//': '//trim(detail)

end function case_label

subroutine check(label, condition)
   character(*), intent(in) :: label
   logical, intent(in) :: condition

   checks = checks + 1
   if (.not. condition) failures = failures + 1
   if (MYRANK == 0) then
      if (condition) then
         write (*, '(A,1X,A)') 'PASS', trim(label)
      else
         write (*, '(A,1X,A)') 'FAIL', trim(label)
      end if
   end if

end subroutine check

end program test_igrm_eirksson_solver
