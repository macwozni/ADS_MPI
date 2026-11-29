!------------------------------------------------------------------------------
!> @file transient_scheme.F90
!> @brief Problem-local configuration of the existing 3D iGRM schemes.
!------------------------------------------------------------------------------
module transient_scheme

   implicit none
   private

   public :: ConfigureErikssonTimeScheme
   public :: AdvanceErikssonStep
   public :: ForcingEvaluationTime
   public :: SchemeDescription

contains

!> Configure the engine table, then apply the physical epsilon and beta.
subroutine ConfigureErikssonTimeScheme(scheme_id, time_step, scheme, &
                                        diffusion, velocity)
   use, intrinsic :: iso_fortran_env, only: error_unit
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use input_data, only: BETA, EPSILON_VALUE, TIME_SCHEME_BE, &
                         TIME_SCHEME_DG, TIME_SCHEME_PR
   use time_scheme, only: ConfigureBackwardEuler3DTimeScheme, &
                          ConfigureDouglasGunn3DTimeScheme, &
                          ConfigurePeacemanRachford3DTimeScheme, TimeScheme3D
   implicit none

   integer(kind=4), intent(in) :: scheme_id
   real(kind=8), intent(in) :: time_step
   type(TimeScheme3D), intent(out) :: scheme
   real(kind=8), intent(in), optional :: diffusion, velocity(3)
   real(kind=8) :: configured_diffusion, configured_velocity(3)
   integer(kind=4) :: axis

   configured_diffusion = EPSILON_VALUE
   configured_velocity = BETA
   if (present(diffusion)) configured_diffusion = diffusion
   if (present(velocity)) configured_velocity = velocity
   if (.not. ieee_is_finite(time_step) .or. time_step <= 0.d0) then
      write (error_unit, '(A)') 'time step must be positive and finite'
      stop 5
   end if
   if (.not. ieee_is_finite(configured_diffusion) .or. &
       configured_diffusion < 0.d0) then
      write (error_unit, '(A)') 'diffusion must be nonnegative and finite'
      stop 5
   end if
   if (.not. all(ieee_is_finite(configured_velocity))) then
      write (error_unit, '(A)') 'velocity components must be finite'
      stop 5
   end if

   select case (scheme_id)
   case (TIME_SCHEME_DG)
      call ConfigureDouglasGunn3DTimeScheme(time_step, scheme, &
                                             include_transport=.true.)
   case (TIME_SCHEME_PR)
      call ConfigurePeacemanRachford3DTimeScheme(time_step, scheme, &
                                                  include_transport=.true.)
   case (TIME_SCHEME_BE)
      call ConfigureBackwardEuler3DTimeScheme(time_step, scheme, &
                                               include_transport=.true.)
   case default
      write (error_unit, '(A)') &
         'unsupported igrm_eirksson time-scheme identifier'
      stop 5
   end select

   do axis = 1, 3
      scheme%lhs_mix(2, axis, :) = &
         configured_diffusion*scheme%lhs_mix(2, axis, :)
      scheme%lhs_mix(4, axis, :) = &
         configured_velocity(axis)*scheme%lhs_mix(4, axis, :)
      scheme%alpha_step(2*axis - 1, :) = &
         configured_diffusion*scheme%alpha_step(2*axis - 1, :)
      scheme%alpha_step(2*axis, :) = &
         configured_velocity(axis)*scheme%alpha_step(2*axis, :)
   end do

end subroutine ConfigureErikssonTimeScheme

!> Perform one complete x-y-z engine step and reduce its MUMPS diagnostic.
subroutine AdvanceErikssonStep(scheme, step, ads_test, ads_trial, ads_data, &
                               ierr, maximum_scaled_residual, &
                               forcing_callback)
   use ADSS, only: MultiStep
   use Interfaces, only: forcing_fun
   use Setup, only: ADS_compute_data, ADS_Setup
   use RHS_fun, only: forcing
   use time_scheme, only: TimeScheme3D
   use mpi
   implicit none

   type(TimeScheme3D), intent(in) :: scheme
   integer(kind=4), intent(in) :: step
   type(ADS_Setup), intent(in) :: ads_test, ads_trial
   type(ADS_compute_data), intent(inout) :: ads_data
   integer(kind=4), intent(out) :: ierr
   real(kind=8), intent(out) :: maximum_scaled_residual
   procedure(forcing_fun), optional :: forcing_callback
   real(kind=8) :: local_scaled_residual
   integer(kind=4) :: reduce_ierr

   if (present(forcing_callback)) then
      call MultiStep(step, scheme%mix, forcing_callback, ads_test, ads_trial, &
                     ads_data, 1, scheme%alpha_step, ierr, &
                     lhs_mix=scheme%lhs_mix, &
                     rhs_du_state=scheme%rhs_du_state, &
                     maximum_scaled_residual=local_scaled_residual)
   else
      call MultiStep(step, scheme%mix, forcing, ads_test, ads_trial, ads_data, &
                     1, scheme%alpha_step, ierr, lhs_mix=scheme%lhs_mix, &
                     rhs_du_state=scheme%rhs_du_state, &
                     maximum_scaled_residual=local_scaled_residual)
   end if
   if (ierr /= 0) then
      maximum_scaled_residual = huge(0.d0)
      return
   end if

   call MPI_Allreduce(local_scaled_residual, maximum_scaled_residual, 1, &
                      MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, &
                      reduce_ierr)
   if (reduce_ierr /= 0) ierr = reduce_ierr

end subroutine AdvanceErikssonStep

!> Source sampling moment used by the available Fortran variant.
pure function ForcingEvaluationTime(scheme_id, old_time, time_step) &
   result(evaluation_time)
   use input_data, only: TIME_SCHEME_BE, TIME_SCHEME_DG, TIME_SCHEME_PR
   implicit none

   integer(kind=4), intent(in) :: scheme_id
   real(kind=8), intent(in) :: old_time, time_step
   real(kind=8) :: evaluation_time

   select case (scheme_id)
   case (TIME_SCHEME_DG)
      evaluation_time = old_time + 0.5d0*time_step
   case (TIME_SCHEME_PR)
      evaluation_time = old_time + (2.d0/3.d0)*time_step
   case (TIME_SCHEME_BE)
      evaluation_time = old_time + time_step
   case default
      evaluation_time = old_time
   end select

end function ForcingEvaluationTime

pure function SchemeDescription(scheme_id) result(description)
   use input_data, only: TIME_SCHEME_BE, TIME_SCHEME_DG, TIME_SCHEME_PR
   implicit none

   integer(kind=4), intent(in) :: scheme_id
   character(len=64) :: description

   select case (scheme_id)
   case (TIME_SCHEME_DG)
      description = '3D Douglas-Gunn half-step factorization'
   case (TIME_SCHEME_PR)
      description = '3D Douglas correction, theta=2/3 (selector pr)'
   case (TIME_SCHEME_BE)
      description = '3D approximate-factorization Backward Euler correction'
   case default
      description = 'unknown'
   end select

end function SchemeDescription

end module transient_scheme
