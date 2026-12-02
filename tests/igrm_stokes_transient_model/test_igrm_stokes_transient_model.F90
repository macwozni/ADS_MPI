program test_igrm_stokes_transient_model

   use igrm_stokes_transient_model, only: &
      TRANSIENT_STOKES_VISCOSITY, PRESSURE_REFERENCE_POINT, &
      transient_profile, transient_profile_derivative, &
      transient_profile_second_derivative, &
      transient_profile_third_derivative, transient_velocity, &
      transient_velocity_gradient, transient_velocity_time_derivative, &
      transient_velocity_laplacian, transient_velocity_divergence, &
      transient_pressure, transient_pressure_gradient, &
      transient_pressure_mean, transient_body_force, auxiliary_pressure, &
      auxiliary_pressure_gradient
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

   implicit none

   integer(kind=4) :: checks, failures, axis, side
   integer(kind=4), parameter :: SIMPSON_INTERVALS = 1000
   real(kind=8), parameter :: VALUE_TOL = 2.d-14
   real(kind=8), parameter :: FIRST_DERIVATIVE_TOL = 2.d-9
   real(kind=8), parameter :: SECOND_DERIVATIVE_TOL = 2.d-6
   real(kind=8), parameter :: H_FIRST = 1.d-6
   real(kind=8), parameter :: H_SECOND = 2.d-4
   real(kind=8) :: X(3), shifted(3), time
   real(kind=8) :: velocity(3), expected_velocity(3)
   real(kind=8) :: gradient(3, 3), gradient_fd(3, 3)
   real(kind=8) :: time_derivative(3), time_derivative_fd(3)
   real(kind=8) :: laplacian(3), laplacian_fd(3)
   real(kind=8) :: pressure_gradient(3), pressure_gradient_fd(3)
   real(kind=8) :: force(3), force_fd(3), auxiliary_gradient_fd(3)
   real(kind=8) :: boundary_point(3), pressure_integral
   real(kind=8) :: max_gradient_error, max_laplacian_error
   real(kind=8) :: max_momentum_error

   checks = 0
   failures = 0
   X = (/0.23d0, 0.37d0, 0.61d0/)
   time = 0.42d0

   call check(abs(transient_profile(X(1)) - &
      X(1)**2*(1.d0 - X(1))**2) <= VALUE_TOL, &
      'profile value')
   call check(abs(transient_profile_derivative(X(1)) - &
      (2.d0*X(1) - 6.d0*X(1)**2 + 4.d0*X(1)**3)) <= VALUE_TOL, &
      'profile first derivative')
   call check(abs(transient_profile_second_derivative(X(1)) - &
      (2.d0 - 12.d0*X(1) + 12.d0*X(1)**2)) <= VALUE_TOL, &
      'profile second derivative')
   call check(abs(transient_profile_third_derivative(X(1)) - &
      (-12.d0 + 24.d0*X(1))) <= VALUE_TOL, &
      'profile third derivative')

   velocity = transient_velocity(X, time)
   expected_velocity = reference_velocity(X, time)
   call check(maxval(abs(velocity - expected_velocity)) <= VALUE_TOL, &
      'three explicit curl components')
   call check(all(abs(velocity) > 1.d-8), &
      'all velocity components are nontrivial')
   call check(all(ieee_is_finite(velocity)), 'velocity is finite')

   do axis = 1, 3
      shifted = X
      shifted(axis) = shifted(axis) + 1.d-3
      call check(maxval(abs(transient_velocity(shifted, time) - velocity)) > &
         1.d-10, 'velocity depends on every spatial coordinate')
   end do

   gradient = transient_velocity_gradient(X, time)
   gradient_fd = finite_difference_gradient(X, time, H_FIRST)
   max_gradient_error = maxval(abs(gradient - gradient_fd))
   call check(max_gradient_error <= FIRST_DERIVATIVE_TOL, &
      'velocity gradient matches independent differences')
   call check(abs(gradient(1, 1) + gradient(2, 2) + gradient(3, 3)) <= &
      VALUE_TOL, 'gradient trace is zero')
   call check(abs(transient_velocity_divergence(X, time)) <= VALUE_TOL, &
      'analytic divergence is zero')
   call check(abs(gradient_fd(1, 1) + gradient_fd(2, 2) + &
      gradient_fd(3, 3)) <= FIRST_DERIVATIVE_TOL, &
      'finite-difference divergence is zero')

   time_derivative = transient_velocity_time_derivative(X, time)
   time_derivative_fd = (transient_velocity(X, time + H_FIRST) - &
      transient_velocity(X, time - H_FIRST))/(2.d0*H_FIRST)
   call check(maxval(abs(time_derivative + velocity)) <= VALUE_TOL, &
      'time derivative equals minus velocity')
   call check(maxval(abs(time_derivative - time_derivative_fd)) <= &
      FIRST_DERIVATIVE_TOL, &
      'time derivative matches independent differences')

   laplacian = transient_velocity_laplacian(X, time)
   laplacian_fd = finite_difference_laplacian(X, time, H_SECOND)
   max_laplacian_error = maxval(abs(laplacian - laplacian_fd))
   call check(max_laplacian_error <= SECOND_DERIVATIVE_TOL, &
      'velocity Laplacian matches independent differences')

   pressure_gradient = transient_pressure_gradient(X, time)
   pressure_gradient_fd = finite_difference_pressure_gradient( &
      X, time, H_FIRST, .false.)
   call check(abs(transient_pressure(X, time) - &
      exp(-time)*(X(1)*(1.d0 - X(1)) - 1.d0/6.d0)) <= VALUE_TOL, &
      'pressure value')
   call check(maxval(abs(pressure_gradient - pressure_gradient_fd)) <= &
      FIRST_DERIVATIVE_TOL, &
      'pressure gradient matches independent differences')
   pressure_integral = integrate_pressure_simpson(time, SIMPSON_INTERVALS)
   call check(abs(pressure_integral - transient_pressure_mean(time)) <= &
      VALUE_TOL, 'projection pressure has zero spatial mean')

   force = transient_body_force(X, time)
   force_fd = time_derivative_fd - &
      TRANSIENT_STOKES_VISCOSITY*laplacian_fd + pressure_gradient_fd
   max_momentum_error = maxval(abs(force - force_fd))
   call check(max_momentum_error <= SECOND_DERIVATIVE_TOL, &
      'manufactured momentum identity')
   call check(all(ieee_is_finite(force)), 'body force is finite')

   do axis = 1, 3
      do side = 0, 1
         boundary_point = X
         boundary_point(axis) = real(side, kind=8)
         call check(maxval(abs(transient_velocity(boundary_point, time))) <= &
            VALUE_TOL, 'velocity vanishes on a cube face')
      end do
   end do

   call check(maxval(abs(transient_velocity(X, 0.d0))) > 1.d-8, &
      'initial velocity is nonzero')
   call check(abs(transient_pressure(X, 0.d0) - &
      (X(1)*(1.d0 - X(1)) - 1.d0/6.d0)) <= VALUE_TOL, &
      'initial pressure is the exact t=0 field')

   auxiliary_gradient_fd = finite_difference_pressure_gradient( &
      X, time, H_FIRST, .true.)
   call check(all(abs(auxiliary_pressure_gradient(X, time)) > 1.d-8), &
      'auxiliary pressure gradient couples all axes')
   call check(maxval(abs(auxiliary_pressure_gradient(X, time) - &
      auxiliary_gradient_fd)) <= FIRST_DERIVATIVE_TOL, &
      'auxiliary pressure gradient matches independent differences')
   call check(abs(auxiliary_pressure(PRESSURE_REFERENCE_POINT, time)) <= &
      VALUE_TOL, 'auxiliary pressure uses the same point normalization')

   write (*, '(A,I0)') 'PASS transient model checks=', checks - failures
   write (*, '(A,ES12.4)') 'MAX velocity-gradient difference=', &
      max_gradient_error
   write (*, '(A,ES12.4)') 'MAX velocity-Laplacian difference=', &
      max_laplacian_error
   write (*, '(A,ES12.4)') 'MAX momentum-identity difference=', &
      max_momentum_error

   if (failures /= 0) then
      write (*, '(A,I0,A,I0)') 'FAIL transient model checks=', failures, &
         '/', checks
      stop 1
   end if

contains

subroutine check(condition, label)
   implicit none
   logical, intent(in) :: condition
   character(*), intent(in) :: label

   checks = checks + 1
   if (.not. condition) then
      failures = failures + 1
      write (*, '(A,A)') 'FAIL: ', trim(label)
   end if

end subroutine check

pure function profile_reference(s) result(value)
   implicit none
   real(kind=8), intent(in) :: s
   real(kind=8) :: value

   value = s*s*(1.d0 - s)*(1.d0 - s)

end function profile_reference

pure function derivative_reference(s) result(value)
   implicit none
   real(kind=8), intent(in) :: s
   real(kind=8) :: value

   value = 2.d0*s - 6.d0*s*s + 4.d0*s*s*s

end function derivative_reference

pure function reference_velocity(point, reference_time) result(value)
   implicit none
   real(kind=8), intent(in) :: point(3), reference_time
   real(kind=8) :: value(3), a(3), d(3), decay
   integer(kind=4) :: direction

   do direction = 1, 3
      a(direction) = profile_reference(point(direction))
      d(direction) = derivative_reference(point(direction))
   end do
   decay = exp(-reference_time)

   value = decay*(/ &
      a(1)*(3.d0*d(2)*a(3) - 2.d0*a(2)*d(3)), &
      a(2)*(a(1)*d(3) - 3.d0*d(1)*a(3)), &
      a(3)*(2.d0*d(1)*a(2) - a(1)*d(2))/)

end function reference_velocity

function finite_difference_gradient(point, reference_time, step) result(value)
   implicit none
   real(kind=8), intent(in) :: point(3), reference_time, step
   real(kind=8) :: value(3, 3), left(3), right(3)
   integer(kind=4) :: direction

   do direction = 1, 3
      left = point
      right = point
      left(direction) = left(direction) - step
      right(direction) = right(direction) + step
      value(:, direction) = &
         (transient_velocity(right, reference_time) - &
          transient_velocity(left, reference_time))/(2.d0*step)
   end do

end function finite_difference_gradient

function finite_difference_laplacian(point, reference_time, step) &
   result(value)
   implicit none
   real(kind=8), intent(in) :: point(3), reference_time, step
   real(kind=8) :: value(3), left(3), right(3), center(3)
   integer(kind=4) :: direction

   center = transient_velocity(point, reference_time)
   value = 0.d0
   do direction = 1, 3
      left = point
      right = point
      left(direction) = left(direction) - step
      right(direction) = right(direction) + step
      value = value + (transient_velocity(right, reference_time) - &
         2.d0*center + transient_velocity(left, reference_time))/(step*step)
   end do

end function finite_difference_laplacian

function finite_difference_pressure_gradient(point, reference_time, step, &
   use_auxiliary) result(value)
   implicit none
   real(kind=8), intent(in) :: point(3), reference_time, step
   logical, intent(in) :: use_auxiliary
   real(kind=8) :: value(3), left(3), right(3), left_value, right_value
   integer(kind=4) :: direction

   do direction = 1, 3
      left = point
      right = point
      left(direction) = left(direction) - step
      right(direction) = right(direction) + step
      if (use_auxiliary) then
         left_value = auxiliary_pressure(left, reference_time)
         right_value = auxiliary_pressure(right, reference_time)
      else
         left_value = transient_pressure(left, reference_time)
         right_value = transient_pressure(right, reference_time)
      end if
      value(direction) = (right_value - left_value)/(2.d0*step)
   end do

end function finite_difference_pressure_gradient

function integrate_pressure_simpson(reference_time, intervals) result(value)
   implicit none
   real(kind=8), intent(in) :: reference_time
   integer(kind=4), intent(in) :: intervals
   real(kind=8) :: value, point(3), spacing, coefficient
   integer(kind=4) :: index

   point = 0.d0
   spacing = 1.d0/real(intervals, kind=8)
   value = 0.d0
   do index = 0, intervals
      point(1) = real(index, kind=8)*spacing
      if (index == 0 .or. index == intervals) then
         coefficient = 1.d0
      else if (mod(index, 2) == 0) then
         coefficient = 2.d0
      else
         coefficient = 4.d0
      end if
      value = value + coefficient*transient_pressure(point, reference_time)
   end do
   value = value*spacing/3.d0

end function integrate_pressure_simpson

end program test_igrm_stokes_transient_model
