!------------------------------------------------------------------------------
!> @file input_data.F90
!> @brief Data and manufactured solution for transient 3D igrm_eirksson.
!------------------------------------------------------------------------------
module input_data

   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use argument_parser, only: ARG_TIME_SCHEME_DG => TIME_SCHEME_DG, &
                              ARG_TIME_SCHEME_PR => TIME_SCHEME_PR, &
                              ARG_TIME_SCHEME_BE => TIME_SCHEME_BE, &
                              ReadIntegerArgument, ReadRealArgument, &
                              ReadTimeSchemeArgument, &
                              RequireNonnegativeInteger, &
                              RequirePositiveInteger, RequirePositiveReal, &
                              RequireSafeSplineDimensions

   implicit none
   private

   real(kind=8), parameter, public :: PI = &
      3.141592653589793238462643383279502884197d0
   real(kind=8), parameter, public :: EPSILON_VALUE = 1.d-2
   real(kind=8), parameter, public :: BETA(3) = (/1.d0, 0.d0, 0.d0/)
   integer(kind=4), parameter, public :: MAX_POLYNOMIAL_DEGREE = 9

   integer(kind=4), parameter, public :: TIME_SCHEME_DG = ARG_TIME_SCHEME_DG
   integer(kind=4), parameter, public :: TIME_SCHEME_PR = ARG_TIME_SCHEME_PR
   integer(kind=4), parameter, public :: TIME_SCHEME_BE = ARG_TIME_SCHEME_BE

   integer(kind=4), public :: nelem(3)
   integer(kind=4), public :: p_test(3), c_test(3)
   integer(kind=4), public :: p_trial(3), c_trial(3)
   integer(kind=4), public :: procx, procy, procz
   integer(kind=4), public :: steps
   integer(kind=4), public :: selected_time_scheme = TIME_SCHEME_DG
   real(kind=8), public :: dt
   character(len=32), public :: time_scheme = 'dg'

   real(kind=8), save :: exact_time = 0.d0
   real(kind=8), save :: source_time = 0.d0

   public :: InitializeParameters
   public :: SplineDofs
   public :: spatial_shape
   public :: exact_solution_at
   public :: exact_time_derivative_at
   public :: exact_gradient_at
   public :: exact_laplacian_at
   public :: exact_forcing_at
   public :: exact_solution
   public :: initial_condition
   public :: SetExactTime
   public :: SetSourceTime
   public :: GetExactTime
   public :: GetSourceTime

contains

!> Read the complete, problem-local transient driver contract.
subroutine InitializeParameters
   implicit none

   integer(kind=4) :: axis
   integer(kind=8) :: test_extent, trial_extent
   real(kind=8) :: final_time

   if (command_argument_count() /= 21) then
      write (*, '(A)') 'proper usage with arguments: ' // &
         '<nelem_x> <nelem_y> <nelem_z> ' // &
         '<ptest_x> <ptest_y> <ptest_z> ' // &
         '<ctest_x> <ctest_y> <ctest_z> ' // &
         '<ptrial_x> <ptrial_y> <ptrial_z> ' // &
         '<ctrial_x> <ctrial_y> <ctrial_z> ' // &
         '<procx> <procy> <procz> <steps> <dt> <dg|pr|be>'
      stop 5
   end if

   do axis = 1, 3
      call ReadIntegerArgument(axis, nelem(axis))
      call ReadIntegerArgument(axis + 3, p_test(axis))
      call ReadIntegerArgument(axis + 6, c_test(axis))
      call ReadIntegerArgument(axis + 9, p_trial(axis))
      call ReadIntegerArgument(axis + 12, c_trial(axis))
   end do
   call ReadIntegerArgument(16, procx)
   call ReadIntegerArgument(17, procy)
   call ReadIntegerArgument(18, procz)
   call ReadIntegerArgument(19, steps)
   call ReadRealArgument(20, dt)
   call ReadTimeSchemeArgument(21, selected_time_scheme, time_scheme)

   do axis = 1, 3
      call RequirePositiveInteger(nelem(axis), 'number of elements')
      call RequirePositiveInteger(p_test(axis), &
                                  'test polynomial degree')
      call RequirePositiveInteger(p_trial(axis), &
                                  'trial polynomial degree')
      if (p_test(axis) > MAX_POLYNOMIAL_DEGREE .or. &
          p_trial(axis) > MAX_POLYNOMIAL_DEGREE) then
         write (*, '(A,I0)') 'polynomial degree exceeds supported maximum ', &
                             MAX_POLYNOMIAL_DEGREE
         stop 5
      end if
      call ValidateContinuity(c_test(axis), p_test(axis), 'test')
      call ValidateContinuity(c_trial(axis), p_trial(axis), 'trial')
      call RequireSafeSplineDimensions(nelem(axis), p_test(axis))
      call RequireSafeSplineDimensions(nelem(axis), p_trial(axis))

      test_extent = SplineDofs(nelem(axis), p_test(axis), c_test(axis))
      trial_extent = SplineDofs(nelem(axis), p_trial(axis), c_trial(axis))
      call ValidateSplineExtent(test_extent, p_test(axis))
      call ValidateSplineExtent(trial_extent, p_trial(axis))
      if (test_extent <= trial_extent) then
         write (*, '(A,I0,A,I0,A)') &
            'test-space dimension ', test_extent, &
            ' must be greater than trial-space dimension ', trial_extent, &
            ' in every direction'
         stop 5
      end if
   end do

   call RequirePositiveInteger(procx, 'process-grid dimension')
   call RequirePositiveInteger(procy, 'process-grid dimension')
   call RequirePositiveInteger(procz, 'process-grid dimension')
   call RequireNonnegativeInteger(steps, 'number of full time steps')
   call RequirePositiveReal(dt, 'time step')
   final_time = real(steps, kind=8)*dt
   if (.not. ieee_is_finite(dt) .or. .not. ieee_is_finite(final_time)) then
      write (*, '(A)') 'time step and final physical time must be finite'
      stop 5
   end if

end subroutine InitializeParameters

!> Number of basis functions for an N-element degree-p C^c space.
pure function SplineDofs(element_count, degree, continuity) result(dofs)
   implicit none
   integer(kind=4), intent(in) :: element_count, degree, continuity
   integer(kind=8) :: dofs

   dofs = int(degree, kind=8) + 1_8 + &
      (int(element_count, kind=8) - 1_8)* &
      int(degree - continuity, kind=8)

end function SplineDofs

!> S(x,y,z)=sin(pi*x)sin(pi*y)sin(pi*z).
pure function spatial_shape(X) result(value)
   implicit none
   real(kind=8), intent(in) :: X(3)
   real(kind=8) :: value

   value = sin(PI*X(1))*sin(PI*X(2))*sin(PI*X(3))

end function spatial_shape

!> u(x,y,z,t)=sin(pi*t)S(x,y,z).
pure function exact_solution_at(X, time) result(value)
   implicit none
   real(kind=8), intent(in) :: X(3), time
   real(kind=8) :: value

   value = sin(PI*time)*spatial_shape(X)

end function exact_solution_at

!> Partial derivative of the manufactured field with respect to time.
pure function exact_time_derivative_at(X, time) result(value)
   implicit none
   real(kind=8), intent(in) :: X(3), time
   real(kind=8) :: value

   value = PI*cos(PI*time)*spatial_shape(X)

end function exact_time_derivative_at

!> Spatial gradient of the manufactured field.
pure function exact_gradient_at(X, time) result(value)
   implicit none
   real(kind=8), intent(in) :: X(3), time
   real(kind=8) :: value(3), temporal_factor

   temporal_factor = PI*sin(PI*time)
   value(1) = temporal_factor*cos(PI*X(1))*sin(PI*X(2))*sin(PI*X(3))
   value(2) = temporal_factor*sin(PI*X(1))*cos(PI*X(2))*sin(PI*X(3))
   value(3) = temporal_factor*sin(PI*X(1))*sin(PI*X(2))*cos(PI*X(3))

end function exact_gradient_at

!> Laplacian: Delta u = -3*pi^2*u.
pure function exact_laplacian_at(X, time) result(value)
   implicit none
   real(kind=8), intent(in) :: X(3), time
   real(kind=8) :: value

   value = -3.d0*PI*PI*exact_solution_at(X, time)

end function exact_laplacian_at

!> Manufactured source u_t-epsilon*Delta(u)+beta dot grad(u).
pure function exact_forcing_at(X, time) result(value)
   implicit none
   real(kind=8), intent(in) :: X(3), time
   real(kind=8) :: value
   real(kind=8) :: gradient(3)

   gradient = exact_gradient_at(X, time)
   value = exact_time_derivative_at(X, time) - &
           EPSILON_VALUE*exact_laplacian_at(X, time) + &
           dot_product(BETA, gradient)

end function exact_forcing_at

!> Callback-compatible exact field at the diagnostic physical time.
function exact_solution(X) result(value)
   implicit none
   real(kind=8), intent(in) :: X(3)
   real(kind=8) :: value

   value = exact_solution_at(X, exact_time)

end function exact_solution

!> Initial condition, identically zero at t=0.
pure function initial_condition(X) result(value)
   implicit none
   real(kind=8), intent(in) :: X(3)
   real(kind=8) :: value

   value = exact_solution_at(X, 0.d0)

end function initial_condition

subroutine SetExactTime(time)
   implicit none
   real(kind=8), intent(in) :: time

   exact_time = time

end subroutine SetExactTime

subroutine SetSourceTime(time)
   implicit none
   real(kind=8), intent(in) :: time

   source_time = time

end subroutine SetSourceTime

pure function GetExactTime() result(time)
   implicit none
   real(kind=8) :: time

   time = exact_time

end function GetExactTime

pure function GetSourceTime() result(time)
   implicit none
   real(kind=8) :: time

   time = source_time

end function GetSourceTime

subroutine ValidateContinuity(continuity, degree, space_name)
   implicit none
   integer(kind=4), intent(in) :: continuity, degree
   character(*), intent(in) :: space_name

   if (continuity < 0 .or. continuity > degree - 1) then
      write (*, '(A)') trim(space_name)// &
         ' continuity must be between zero and polynomial degree minus one'
      stop 5
   end if

end subroutine ValidateContinuity

subroutine ValidateSplineExtent(dofs, degree)
   implicit none
   integer(kind=8), intent(in) :: dofs
   integer(kind=4), intent(in) :: degree
   integer(kind=8) :: max_default_integer

   max_default_integer = int(huge(degree), kind=8)
   if (dofs <= 0_8 .or. &
       dofs > max_default_integer - int(degree, kind=8) - 1_8) then
      write (*, '(A)') 'spline dimensions exceed supported integer range'
      stop 5
   end if

end subroutine ValidateSplineExtent

end module input_data
