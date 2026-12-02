!------------------------------------------------------------------------------
!> @file transient_model.F90
!> @brief Analytic manufactured data for the requested transient 3D Stokes case.
!>
!> This module is deliberately independent of the legacy stationary solver.
!> It specifies the continuous verification problem evolved by the
!> problem-level projection coordinator.  The velocity is
!> exp(-t) curl(Phi*c), where
!> Phi=a(x)a(y)a(z), a(s)=s^2(1-s)^2, and c=(1,2,3).
!------------------------------------------------------------------------------
module igrm_stokes_transient_model

   implicit none
   private

   real(kind=8), parameter, public :: TRANSIENT_STOKES_VISCOSITY = 1.d0
   ! Retained for the auxiliary analytic-field test; the projection pressure
   ! itself is normalized by its spatial mean, not by this point.
   real(kind=8), parameter, public :: PRESSURE_REFERENCE_POINT(3) = &
      (/0.d0, 0.d0, 0.d0/)

   public :: transient_profile
   public :: transient_profile_derivative
   public :: transient_profile_second_derivative
   public :: transient_profile_third_derivative
   public :: transient_velocity
   public :: transient_velocity_gradient
   public :: transient_velocity_time_derivative
   public :: transient_velocity_laplacian
   public :: transient_velocity_divergence
   public :: transient_pressure
   public :: transient_pressure_gradient
   public :: transient_pressure_mean
   public :: transient_body_force
   public :: auxiliary_pressure
   public :: auxiliary_pressure_gradient

contains

!> Polynomial profile a(s)=s^2(1-s)^2 inherited from the 2D reference case.
pure function transient_profile(s) result(value)
   implicit none
   real(kind=8), intent(in) :: s
   real(kind=8) :: value

   value = s*s*(1.d0 - s)*(1.d0 - s)

end function transient_profile

!> First derivative a'(s)=2s-6s^2+4s^3.
pure function transient_profile_derivative(s) result(value)
   implicit none
   real(kind=8), intent(in) :: s
   real(kind=8) :: value

   value = 2.d0*s - 6.d0*s*s + 4.d0*s*s*s

end function transient_profile_derivative

!> Second derivative a''(s)=2-12s+12s^2.
pure function transient_profile_second_derivative(s) result(value)
   implicit none
   real(kind=8), intent(in) :: s
   real(kind=8) :: value

   value = 2.d0 - 12.d0*s + 12.d0*s*s

end function transient_profile_second_derivative

!> Third derivative a'''(s)=-12+24s.
pure function transient_profile_third_derivative(s) result(value)
   implicit none
   real(kind=8), intent(in) :: s
   real(kind=8) :: value

   value = -12.d0 + 24.d0*s

end function transient_profile_third_derivative

!> Exact velocity exp(-t) (grad(Phi) x (1,2,3)).
pure function transient_velocity(X, time) result(value)
   implicit none
   real(kind=8), intent(in) :: X(3), time
   real(kind=8) :: value(3)
   real(kind=8) :: a(3), d(3), decay
   integer(kind=4) :: axis

   do axis = 1, 3
      a(axis) = transient_profile(X(axis))
      d(axis) = transient_profile_derivative(X(axis))
   end do
   decay = exp(-time)

   value(1) = decay*a(1)*(3.d0*d(2)*a(3) - 2.d0*a(2)*d(3))
   value(2) = decay*a(2)*(a(1)*d(3) - 3.d0*d(1)*a(3))
   value(3) = decay*a(3)*(2.d0*d(1)*a(2) - a(1)*d(2))

end function transient_velocity

!> Spatial gradient; value(component, coordinate direction).
pure function transient_velocity_gradient(X, time) result(value)
   implicit none
   real(kind=8), intent(in) :: X(3), time
   real(kind=8) :: value(3, 3)
   real(kind=8) :: a(3), d(3), dd(3), decay
   integer(kind=4) :: axis

   do axis = 1, 3
      a(axis) = transient_profile(X(axis))
      d(axis) = transient_profile_derivative(X(axis))
      dd(axis) = transient_profile_second_derivative(X(axis))
   end do
   decay = exp(-time)

   value(1, 1) = decay*d(1)*(3.d0*d(2)*a(3) - 2.d0*a(2)*d(3))
   value(1, 2) = decay*a(1)*(3.d0*dd(2)*a(3) - 2.d0*d(2)*d(3))
   value(1, 3) = decay*a(1)*(3.d0*d(2)*d(3) - 2.d0*a(2)*dd(3))

   value(2, 1) = decay*a(2)*(d(1)*d(3) - 3.d0*dd(1)*a(3))
   value(2, 2) = decay*d(2)*(a(1)*d(3) - 3.d0*d(1)*a(3))
   value(2, 3) = decay*a(2)*(a(1)*dd(3) - 3.d0*d(1)*d(3))

   value(3, 1) = decay*a(3)*(2.d0*dd(1)*a(2) - d(1)*d(2))
   value(3, 2) = decay*a(3)*(2.d0*d(1)*d(2) - a(1)*dd(2))
   value(3, 3) = decay*d(3)*(2.d0*d(1)*a(2) - a(1)*d(2))

end function transient_velocity_gradient

!> Time derivative, equal to -u for the exp(-t) manufactured field.
pure function transient_velocity_time_derivative(X, time) result(value)
   implicit none
   real(kind=8), intent(in) :: X(3), time
   real(kind=8) :: value(3)

   value = -transient_velocity(X, time)

end function transient_velocity_time_derivative

!> Component-wise spatial Laplacian of the exact velocity.
pure function transient_velocity_laplacian(X, time) result(value)
   implicit none
   real(kind=8), intent(in) :: X(3), time
   real(kind=8) :: value(3)
   real(kind=8) :: a(3), d(3), dd(3), ddd(3), decay
   real(kind=8) :: curl_x_laplacian, curl_y_laplacian
   real(kind=8) :: curl_z_laplacian
   integer(kind=4) :: axis

   do axis = 1, 3
      a(axis) = transient_profile(X(axis))
      d(axis) = transient_profile_derivative(X(axis))
      dd(axis) = transient_profile_second_derivative(X(axis))
      ddd(axis) = transient_profile_third_derivative(X(axis))
   end do
   decay = exp(-time)

   curl_x_laplacian = &
      3.d0*(dd(1)*d(2)*a(3) + a(1)*ddd(2)*a(3) + &
             a(1)*d(2)*dd(3)) - &
      2.d0*(dd(1)*a(2)*d(3) + a(1)*dd(2)*d(3) + &
             a(1)*a(2)*ddd(3))

   curl_y_laplacian = &
      dd(1)*a(2)*d(3) + a(1)*dd(2)*d(3) + a(1)*a(2)*ddd(3) - &
      3.d0*(ddd(1)*a(2)*a(3) + d(1)*dd(2)*a(3) + &
             d(1)*a(2)*dd(3))

   curl_z_laplacian = &
      2.d0*(ddd(1)*a(2)*a(3) + d(1)*dd(2)*a(3) + &
             d(1)*a(2)*dd(3)) - &
      (dd(1)*d(2)*a(3) + a(1)*ddd(2)*a(3) + a(1)*d(2)*dd(3))

   value = decay*(/curl_x_laplacian, curl_y_laplacian, &
                   curl_z_laplacian/)

end function transient_velocity_laplacian

!> Analytic divergence of the curl field (identically zero).
pure function transient_velocity_divergence(X, time) result(value)
   implicit none
   real(kind=8), intent(in) :: X(3), time
   real(kind=8) :: value
   real(kind=8) :: gradient(3, 3)

   gradient = transient_velocity_gradient(X, time)
   value = gradient(1, 1) + gradient(2, 2) + gradient(3, 3)

end function transient_velocity_divergence

!> Exact mean-zero pressure used by the projection formulation.
pure function transient_pressure(X, time) result(value)
   implicit none
   real(kind=8), intent(in) :: X(3), time
   real(kind=8) :: value

   value = exp(-time)*(X(1)*(1.d0 - X(1)) - 1.d0/6.d0)

end function transient_pressure

!> Exact pressure gradient.
pure function transient_pressure_gradient(X, time) result(value)
   implicit none
   real(kind=8), intent(in) :: X(3), time
   real(kind=8) :: value(3)

   value = (/exp(-time)*(1.d0 - 2.d0*X(1)), 0.d0, 0.d0/)

end function transient_pressure_gradient

!> Spatial mean of the projection-normalized exact pressure on the unit cube.
pure function transient_pressure_mean(time) result(value)
   implicit none
   real(kind=8), intent(in) :: time
   real(kind=8) :: value

   value = 0.d0

end function transient_pressure_mean

!> Manufactured force f=u_t-nu*Laplacian(u)+grad(p), with nu=1.
pure function transient_body_force(X, time) result(value)
   implicit none
   real(kind=8), intent(in) :: X(3), time
   real(kind=8) :: value(3)

   value = transient_velocity_time_derivative(X, time) - &
      TRANSIENT_STOKES_VISCOSITY*transient_velocity_laplacian(X, time) + &
      transient_pressure_gradient(X, time)

end function transient_body_force

!> Auxiliary point-normalized pressure with coupling in all three directions.
pure function auxiliary_pressure(X, time) result(value)
   implicit none
   real(kind=8), intent(in) :: X(3), time
   real(kind=8) :: value

   value = exp(-time)*(X(1) + 2.d0*X(2) + 3.d0*X(3))

end function auxiliary_pressure

!> Gradient of the auxiliary pressure; every component is nonzero.
pure function auxiliary_pressure_gradient(X, time) result(value)
   implicit none
   real(kind=8), intent(in) :: X(3), time
   real(kind=8) :: value(3)

   value = exp(-time)*(/1.d0, 2.d0, 3.d0/)

end function auxiliary_pressure_gradient

end module igrm_stokes_transient_model
