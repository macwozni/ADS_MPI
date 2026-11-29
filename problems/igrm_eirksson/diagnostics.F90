!------------------------------------------------------------------------------
!> @file diagnostics.F90
!> @brief Problem-local, read-only diagnostics for MPI/OpenMP verification.
!------------------------------------------------------------------------------
module eriksson_diagnostics

   implicit none
   private

   public :: EnvironmentFlag
   public :: ReportParallelActivity
   public :: ReportSolutionDiagnostics

contains

logical function EnvironmentFlag(name, default_value) result(enabled)
   implicit none

   character(*), intent(in) :: name
   logical, intent(in) :: default_value
   character(len=32) :: raw
   integer(kind=4) :: length, status

   enabled = default_value
   raw = ''
   call get_environment_variable(name, raw, length, status, trim_name=.true.)
   if (status /= 0 .or. length <= 0) return

   select case (raw(1:length))
   case ('1', 'true', 'TRUE', 'yes', 'YES', 'on', 'ON')
      enabled = .true.
   case ('0', 'false', 'FALSE', 'no', 'NO', 'off', 'OFF')
      enabled = .false.
   case default
      enabled = default_value
   end select

end function EnvironmentFlag

!> Gather callback counts which originate inside the engine's OpenMP RHS loop.
subroutine ReportParallelActivity(step, ierr)
   use parallelism, only: MYRANK, NRPROC
   use RHS_fun, only: GetForcingInstrumentation
   use mpi
   implicit none

   integer(kind=4), intent(in) :: step
   integer(kind=4), intent(out) :: ierr
   integer(kind=4) :: active, maximum, rank
   integer(kind=8) :: calls
   integer(kind=4), allocatable :: all_active(:), all_maximum(:)
   integer(kind=8), allocatable :: all_calls(:)

   call GetForcingInstrumentation(active, maximum, calls)
   allocate (all_active(NRPROC), all_maximum(NRPROC), all_calls(NRPROC))
   all_active = 0
   all_maximum = 0
   all_calls = 0_8

   call MPI_Gather(active, 1, MPI_INTEGER, all_active, 1, MPI_INTEGER, 0, &
                   MPI_COMM_WORLD, ierr)
   if (ierr /= 0) then
      deallocate (all_active, all_maximum, all_calls)
      return
   end if
   call MPI_Gather(maximum, 1, MPI_INTEGER, all_maximum, 1, MPI_INTEGER, 0, &
                   MPI_COMM_WORLD, ierr)
   if (ierr /= 0) then
      deallocate (all_active, all_maximum, all_calls)
      return
   end if
   call MPI_Gather(calls, 1, MPI_INTEGER8, all_calls, 1, MPI_INTEGER8, 0, &
                   MPI_COMM_WORLD, ierr)
   if (ierr /= 0) then
      deallocate (all_active, all_maximum, all_calls)
      return
   end if

   if (MYRANK == 0) then
      do rank = 0, NRPROC - 1
         write (*, '(A,1X,I0,1X,I0,1X,I0,1X,I0,1X,I0)') &
            'ERIKSSON_PARALLEL', step, rank, all_active(rank + 1), &
            all_maximum(rank + 1), all_calls(rank + 1)
      end do
   end if

   deallocate (all_active, all_maximum, all_calls)

end subroutine ReportParallelActivity

!> Gather coefficients through the public MPI helper and inspect the field.
subroutine ReportSolutionDiagnostics(step, time, ads, part, &
                                     maximum_boundary_value, ierr)
   use Setup, only: ADS_Setup
   use basis, only: DersBasisFuns, FindSpan
   use input_data, only: exact_gradient_at, exact_solution_at
   use my_mpi, only: GatherFullSolution
   use parallelism, only: MYRANK
   use mpi
   implicit none

   integer(kind=4), intent(in) :: step
   real(kind=8), intent(in) :: time
   type(ADS_Setup), intent(in) :: ads
   real(kind=8), intent(in) :: part(:, :)
   real(kind=8), intent(out) :: maximum_boundary_value
   integer(kind=4), intent(out) :: ierr
   real(kind=8), allocatable :: coefficients(:, :, :)
   real(kind=8), parameter :: sample_points(3, 3) = reshape((/ &
      0.23d0, 0.41d0, 0.67d0, &
      0.71d0, 0.19d0, 0.53d0, &
      0.37d0, 0.83d0, 0.29d0/), (/3, 3/))
   real(kind=8), parameter :: face_tangential(2, 3) = reshape((/ &
      0.17d0, 0.63d0, 0.43d0, 0.79d0, 0.68d0, 0.31d0/), (/2, 3/))
   real(kind=8) :: exact_gradient(3), gradient(3), point(3), value
   integer(kind=4) :: axis, face, ix, iy, iz, sample

   call GatherFullSolution(0, part, coefficients, ads%n, ads%p, ads%s)
   maximum_boundary_value = 0.d0
   ierr = 0

   if (MYRANK == 0) then
      do iz = 0, ads%n(3)
         do iy = 0, ads%n(2)
            do ix = 0, ads%n(1)
               write (*, '(A,1X,I0,1X,3(I0,1X),ES25.16E3)') &
                  'ERIKSSON_COEFF', step, ix, iy, iz, &
                  coefficients(ix, iy, iz)
            end do
         end do
      end do

      do sample = 1, size(sample_points, 2)
         point = sample_points(:, sample)
         call EvaluateFieldAndGradient(ads, coefficients, point, value, gradient)
         exact_gradient = exact_gradient_at(point, time)
         write (*, '(A,1X,I0,1X,I0,1X,ES25.16E3,1X,3(ES25.16E3,1X),4(ES25.16E3,1X))') &
            'ERIKSSON_SAMPLE', step, sample, time, point, value, gradient
         write (*, '(A,1X,I0,1X,I0,1X,4(ES25.16E3,1X))') &
            'ERIKSSON_EXACT_SAMPLE', step, sample, &
            exact_solution_at(point, time), exact_gradient
      end do

      ! On an open tensor-product B-spline basis, each boundary trace is
      ! represented by the corresponding boundary coefficient plane.  Its
      ! coefficient maximum is therefore a global, conservative trace check,
      ! unlike sampling one arbitrary point per face.
      maximum_boundary_value = max( &
         maxval(abs(coefficients(lbound(coefficients, 1), :, :))), &
         maxval(abs(coefficients(ubound(coefficients, 1), :, :))), &
         maxval(abs(coefficients(:, lbound(coefficients, 2), :))), &
         maxval(abs(coefficients(:, ubound(coefficients, 2), :))), &
         maxval(abs(coefficients(:, :, lbound(coefficients, 3)))), &
         maxval(abs(coefficients(:, :, ubound(coefficients, 3)))))

      do axis = 1, 3
         do face = 0, 1
            point(axis) = real(face, kind=8)
            point(mod(axis, 3) + 1) = face_tangential(1, axis)
            point(mod(axis + 1, 3) + 1) = face_tangential(2, axis)
            call EvaluateFieldAndGradient(ads, coefficients, point, value, &
                                          gradient)
            write (*, '(A,1X,I0,1X,I0,1X,I0,1X,ES25.16E3)') &
               'ERIKSSON_BOUNDARY', step, axis, face, value
         end do
      end do
      write (*, '(A,1X,I0,1X,ES25.16E3)') &
         'ERIKSSON_BOUNDARY_MAX', step, maximum_boundary_value

      deallocate (coefficients)
   end if

   call MPI_Bcast(maximum_boundary_value, 1, MPI_DOUBLE_PRECISION, 0, &
                  MPI_COMM_WORLD, ierr)

contains

subroutine EvaluateFieldAndGradient(space, coeffs, X, field, grad)
   type(ADS_Setup), intent(in) :: space
   real(kind=8), intent(in) :: coeffs(0:, 0:, 0:), X(3)
   real(kind=8), intent(out) :: field, grad(3)
   real(kind=8) :: bx(0:space%p(1), 0:1)
   real(kind=8) :: by(0:space%p(2), 0:1)
   real(kind=8) :: bz(0:space%p(3), 0:1)
   real(kind=8) :: coefficient
   integer(kind=4) :: span(3), first(3), a, b, c

   span(1) = FindSpan(space%n(1), space%p(1), X(1), space%Ux)
   span(2) = FindSpan(space%n(2), space%p(2), X(2), space%Uy)
   span(3) = FindSpan(space%n(3), space%p(3), X(3), space%Uz)
   call DersBasisFuns(span(1), X(1), space%p(1), 1, space%Ux, bx)
   call DersBasisFuns(span(2), X(2), space%p(2), 1, space%Uy, by)
   call DersBasisFuns(span(3), X(3), space%p(3), 1, space%Uz, bz)
   first = span - space%p

   field = 0.d0
   grad = 0.d0
   do c = 0, space%p(3)
      do b = 0, space%p(2)
         do a = 0, space%p(1)
            coefficient = coeffs(first(1) + a, first(2) + b, first(3) + c)
            field = field + coefficient*bx(a, 0)*by(b, 0)*bz(c, 0)
            grad(1) = grad(1) + coefficient*bx(a, 1)*by(b, 0)*bz(c, 0)
            grad(2) = grad(2) + coefficient*bx(a, 0)*by(b, 1)*bz(c, 0)
            grad(3) = grad(3) + coefficient*bx(a, 0)*by(b, 0)*bz(c, 1)
         end do
      end do
   end do

end subroutine EvaluateFieldAndGradient

end subroutine ReportSolutionDiagnostics

end module eriksson_diagnostics
