!-----------------------------------------------------------------------------
!> Transient three-dimensional iGRM Stokes projection coordinator.
!>
!> This is deliberately a problem-layer composition of existing ADS kernels.
!> Three scalar velocity states, pressure, its correction, and its predictor
!> each use an ADS_compute_data instance.  No coupled global solve is formed.
!-----------------------------------------------------------------------------
module igrm_stokes_projection_solver

   use Setup, only: ADS_compute_data, ADS_Setup

   implicit none
   private

   integer(kind=4), parameter :: VX = 1, VY = 2, VZ = 3
   integer(kind=4), parameter :: PRESSURE = 4, PHI = 5, PREDICTOR = 6
   integer(kind=4), parameter :: FIELD_COUNT = 6

   type :: LocalSnapshot
      real(kind=8), allocatable :: coefficients(:, :)
   end type LocalSnapshot

   type, public :: StokesProjectionDiagnostics
      real(kind=8) :: velocity_time = 0.d0
      real(kind=8) :: pressure_time = 0.d0
      real(kind=8) :: velocity_l2_error = 0.d0
      real(kind=8) :: velocity_gradient_l2_error = 0.d0
      real(kind=8) :: pressure_l2_error = 0.d0
      real(kind=8) :: pressure_gradient_l2_error = 0.d0
      real(kind=8) :: divergence_l2 = 0.d0
      real(kind=8) :: pressure_mean = 0.d0
      real(kind=8) :: boundary_maximum = 0.d0
      real(kind=8) :: maximum_scaled_residual = 0.d0
   end type StokesProjectionDiagnostics

   type(ADS_Setup), target, save :: test_space, trial_space
   type(ADS_compute_data), target, save :: field_data(FIELD_COUNT)
   logical, save :: initialized = .false.
   real(kind=8), save :: configured_dt = 0.d0
   real(kind=8), save :: velocity_time = 0.d0
   real(kind=8), save :: pressure_time = 0.d0
   real(kind=8), save :: source_time = 0.d0
   integer(kind=4), save :: completed_steps = 0
   integer(kind=4), save :: active_projection = 0
   integer(kind=4), save :: active_velocity = VX
   integer(kind=4), save :: active_component = 1
   integer(kind=4), save :: active_stage = 1
   real(kind=8), save :: accumulated_scaled_residual = 0.d0
   integer(kind=8), allocatable, save :: thread_callbacks(:)

   type(LocalSnapshot), save :: initial_snapshot(5)
   type(LocalSnapshot), save :: velocity_stage_snapshot(3, 3)
   type(LocalSnapshot), save :: pressure_stage_snapshot(3)

   public :: InitializeStokesProjection
   public :: AdvanceStokesProjection
   public :: ComputeStokesProjectionDiagnostics
   public :: ReportStokesProjectionDiagnostics
   public :: ReportStokesParallelActivity
   public :: WriteStokesCoefficientDump
   public :: WriteStokesProjectionVTI
   public :: CleanupStokesProjection

contains

! The state-bearing declarations must be visible to callbacks, while their
! allocation remains confined to initialization and cleanup.
subroutine InitializeStokesProjection(nelem, p_test, c_test, p_trial, c_trial, &
                                      dt, ierr)
   use ADSS, only: AllocateADSdata, Initialize_igrm, Step
   use Setup, only: ADS_compute_data, ADS_Setup
   use time_scheme, only: ValidateSpaces
   use my_mpi, only: DistributeSpline
   use omp_lib, only: omp_get_max_threads
   implicit none
   integer(kind=4), intent(in) :: nelem(3), p_test(3), c_test(3)
   integer(kind=4), intent(in) :: p_trial(3), c_trial(3)
   real(kind=8), intent(in) :: dt
   integer(kind=4), intent(out) :: ierr
   integer(kind=4) :: field

      call Initialize_igrm(nelem, p_test, c_test, p_trial, c_trial, &
                        test_space, trial_space, &
                        field_data(VX), ierr)
   if (ierr /= 0) return
   call ValidateSpaces(test_space, trial_space)
   do field = 2, FIELD_COUNT
      call AllocateADSdata(test_space, trial_space, &
                           field_data(field), ierr)
      if (ierr /= 0) return
   end do

   test_space%tau = dt
   trial_space%tau = dt
   configured_dt = dt
   velocity_time = 0.d0
   pressure_time = 0.d0
   completed_steps = 0
   accumulated_scaled_residual = 0.d0
   if (allocated(thread_callbacks)) deallocate (thread_callbacks)
   allocate (thread_callbacks(max(1, omp_get_max_threads())))
   thread_callbacks = 0_8

   do field = VX, VZ
      active_projection = field
      call Step(0, ZeroForcing, trial_space, field_data(field), &
                ierr, InitialProjectionRHS)
      if (ierr /= 0) return
      call ZeroBoundaryCoefficients(field_data(field)%FF)
      call DistributeSpline(field_data(field)%FF, trial_space, &
                            field_data(field), ierr)
      if (ierr /= 0) return
      call SaveSnapshot(initial_snapshot(field), field_data(field)%FF)
   end do

   active_projection = PRESSURE
   call Step(0, ZeroForcing, trial_space, field_data(PRESSURE), &
             ierr, InitialProjectionRHS)
   if (ierr /= 0) return
   call NormalizePressure(field_data(PRESSURE)%FF, ierr)
   if (ierr /= 0) return
   call DistributeSpline(field_data(PRESSURE)%FF, trial_space, &
                         field_data(PRESSURE), ierr)
   if (ierr /= 0) return
   call SaveSnapshot(initial_snapshot(PRESSURE), field_data(PRESSURE)%FF)

   active_projection = PHI
   call Step(0, ZeroForcing, trial_space, field_data(PHI), ierr, &
             InitialProjectionRHS)
   if (ierr /= 0) return
   call SaveSnapshot(initial_snapshot(PHI), field_data(PHI)%FF)
   call BuildPressurePredictor(ierr)
   if (ierr /= 0) return

   thread_callbacks = 0_8
   initialized = .true.

end subroutine InitializeStokesProjection

subroutine AdvanceStokesProjection(step_number, diagnostics, ierr)
   use mpi
   use projection_engine, only: FormUn
   implicit none
   integer(kind=4), intent(in) :: step_number
   type(StokesProjectionDiagnostics), intent(out) :: diagnostics
   integer(kind=4), intent(out) :: ierr
   integer(kind=4) :: field, mpi_ierr
   real(kind=8) :: local_residual, global_residual

   ierr = 0
   if (.not. initialized) then
      ierr = -7810
      return
   end if
   source_time = velocity_time + 0.5d0*configured_dt
   call BuildPressurePredictor(ierr)
   if (ierr /= 0) return
   call FormUn(1, trial_space, field_data(PREDICTOR))

   local_residual = 0.d0
   do field = VX, VZ
      active_velocity = field
      active_component = field
      call AdvanceVelocityComponent(step_number, field, ierr, global_residual)
      local_residual = max(local_residual, global_residual)
      if (ierr /= 0) return
   end do

   do field = VX, VZ
      call FormUn(1, trial_space, field_data(field))
   end do
   call AdvancePressureCorrection(step_number, ierr, global_residual)
   local_residual = max(local_residual, global_residual)
   if (ierr /= 0) return

   velocity_time = real(step_number, kind=8)*configured_dt
   pressure_time = velocity_time - 0.5d0*configured_dt
   completed_steps = step_number
   call MPI_Allreduce(local_residual, global_residual, 1, &
                      MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, mpi_ierr)
   if (mpi_ierr /= MPI_SUCCESS) then
      ierr = mpi_ierr
      return
   end if
   accumulated_scaled_residual = max(accumulated_scaled_residual, global_residual)
   call ComputeStokesProjectionDiagnostics(diagnostics, ierr)
   diagnostics%maximum_scaled_residual = global_residual

end subroutine AdvanceStokesProjection

subroutine AdvanceVelocityComponent(iter, field, ierr, maximum_residual)
   use igrm_stokes_directional, only: ConstrainedIGRMStage
   use my_mpi, only: DistributeSpline
   implicit none
   integer(kind=4), intent(in) :: iter, field
   integer(kind=4), intent(out) :: ierr
   real(kind=8), intent(out) :: maximum_residual
   real(kind=8), allocatable :: old_coefficients(:, :)
   real(kind=8) :: alpha, alpha_step(7, 3), lhs_mix(4, 3)
   real(kind=8) :: norm_mix(4, 3), stage_residual
   integer(kind=4) :: stage

   allocate (old_coefficients(size(field_data(field)%FF, 1), &
                              size(field_data(field)%FF, 2)))
   old_coefficients = field_data(field)%FF
   alpha = 0.5d0*configured_dt
   alpha_step = 0.d0
   maximum_residual = 0.d0

   do stage = 1, 3
      active_stage = stage
      lhs_mix = 0.d0
      lhs_mix(1, :) = 1.d0
      lhs_mix(2, stage) = alpha
      norm_mix = lhs_mix
      call ConstrainedIGRMStage(iter, stage, test_space, &
           trial_space, field_data(field), alpha_step, ZeroForcing, &
           VelocityRHS, lhs_mix, norm_mix, ierr, stage_residual, .true.)
      maximum_residual = max(maximum_residual, stage_residual)
      if (ierr /= 0) then
         deallocate (old_coefficients)
         return
      end if
      call SaveSnapshot(velocity_stage_snapshot(field, stage), &
                        field_data(field)%FF)
   end do

   field_data(field)%FF = field_data(field)%FF + old_coefficients
   call ZeroBoundaryCoefficients(field_data(field)%FF)
   call DistributeSpline(field_data(field)%FF, trial_space, &
                         field_data(field), ierr)
   deallocate (old_coefficients)

end subroutine AdvanceVelocityComponent

subroutine AdvancePressureCorrection(iter, ierr, maximum_residual)
   use igrm_stokes_directional, only: ConstrainedIGRMStage
   use my_mpi, only: DistributeSpline
   implicit none
   integer(kind=4), intent(in) :: iter
   integer(kind=4), intent(out) :: ierr
   real(kind=8), intent(out) :: maximum_residual
   real(kind=8) :: alpha_step(7, 3), lhs_mix(4, 3)
   real(kind=8) :: norm_mix(4, 3), stage_residual
   integer(kind=4) :: stage

   alpha_step = 0.d0
   maximum_residual = 0.d0
   do stage = 1, 3
      active_stage = stage
      lhs_mix = 0.d0
      lhs_mix(1, :) = 1.d0
      lhs_mix(2, stage) = 1.d0
      norm_mix = 0.d0
      norm_mix(1, :) = 1.d0
      call ConstrainedIGRMStage(iter, stage, test_space, &
           trial_space, field_data(PHI), alpha_step, ZeroForcing, &
           PressureCorrectionRHS, lhs_mix, norm_mix, ierr, stage_residual, &
           .false.)
      maximum_residual = max(maximum_residual, stage_residual)
      if (ierr /= 0) return
      call SaveSnapshot(pressure_stage_snapshot(stage), field_data(PHI)%FF)
   end do

   field_data(PRESSURE)%FF = field_data(PRESSURE)%FF + &
                              field_data(PHI)%FF
   call NormalizePressure(field_data(PRESSURE)%FF, ierr)
   if (ierr /= 0) return
   call DistributeSpline(field_data(PRESSURE)%FF, trial_space, &
                         field_data(PRESSURE), ierr)

end subroutine AdvancePressureCorrection

subroutine InitialProjectionRHS(ads, X, k, e, a, du, n, un11, un13, un23, &
                                ads_data, J, W, direction, substep, &
                                alpha_step, forcing, ret)
   use Interfaces, only: forcing_fun
   use Setup, only: ADS_compute_data, ADS_Setup
   use igrm_stokes_transient_model, only: transient_pressure, &
                                           transient_velocity
   implicit none
   type(ADS_Setup), intent(in) :: ads
   real(kind=8), intent(in) :: X(3), du(3), un11, un13, un23, J, W
   integer(kind=4), intent(in) :: k(3), e(3), a(3), n, direction(3), substep
   type(ADS_compute_data), intent(in) :: ads_data
   real(kind=8), intent(in) :: alpha_step(7, 3)
   procedure(forcing_fun) :: forcing
   real(kind=8), intent(out) :: ret
   real(kind=8) :: value, test_value, velocity(3)

   call RecordCallback
   test_value = BasisValue(ads, e, k, a)
   select case (active_projection)
   case (VX:VZ)
      velocity = transient_velocity(X, 0.d0)
      value = velocity(active_projection)
   case (PRESSURE)
      value = transient_pressure(X, 0.d0)
   case (PHI)
      value = transient_pressure(X, 0.5d0*configured_dt) - &
              transient_pressure(X, 0.d0)
   case default
      value = 0.d0
   end select
   ret = J*W*value*test_value

end subroutine InitialProjectionRHS

subroutine VelocityRHS(ads, X, k, e, a, du, n, un11, un13, un23, &
                       ads_data, J, W, direction, substep, alpha_step, &
                       forcing, ret)
   use Interfaces, only: forcing_fun
   use Setup, only: ADS_compute_data, ADS_Setup
   use igrm_stokes_transient_model, only: transient_body_force, &
                                           TRANSIENT_STOKES_VISCOSITY
   implicit none
   type(ADS_Setup), intent(in) :: ads
   real(kind=8), intent(in) :: X(3), du(3), un11, un13, un23, J, W
   integer(kind=4), intent(in) :: k(3), e(3), a(3), n, direction(3), substep
   type(ADS_compute_data), intent(in) :: ads_data
   real(kind=8), intent(in) :: alpha_step(7, 3)
   procedure(forcing_fun) :: forcing
   real(kind=8), intent(out) :: ret
   real(kind=8) :: v, dv(3), dxyz, state_value, pressure_value
   real(kind=8) :: force(3), mixed_derivative, integrand
   integer(kind=4) :: sx, sy, sz

   call RecordCallback
   if (IsBoundaryBasis(ads, e, a)) then
      ret = 0.d0
      return
   end if
   v = BasisValue(ads, e, k, a)
   dv = BasisGradient(ads, e, k, a)

   select case (substep)
   case (1)
      sx = e(1) - field_data(PREDICTOR)%state_mine(1) + 1
      sy = e(2) - field_data(PREDICTOR)%state_mine(2) + 1
      sz = e(3) - field_data(PREDICTOR)%state_mine(3) + 1
      pressure_value = field_data(PREDICTOR)%Un(sx, sy, sz, k(1), k(2), k(3))
      force = transient_body_force(X, source_time)
      dxyz = ads%NNx(1, a(1), k(1), e(1))* &
              ads%NNy(1, a(2), k(2), e(2))* &
              ads%NNz(1, a(3), k(3), e(3))
      mixed_derivative = ReconstructMixedDerivative(field_data(active_velocity), &
                                                     e, k)
      integrand = configured_dt*(force(active_component)*v + &
                  pressure_value*dv(active_component) - &
                  TRANSIENT_STOKES_VISCOSITY*sum(du*dv)) - &
                  0.25d0*configured_dt**3*TRANSIENT_STOKES_VISCOSITY**3* &
                  mixed_derivative*dxyz
   case (2)
      state_value = un13
      integrand = state_value*v
   case (3)
      state_value = un23
      integrand = state_value*v
   case default
      integrand = 0.d0
   end select
   ret = J*W*integrand

end subroutine VelocityRHS

subroutine PressureCorrectionRHS(ads, X, k, e, a, du, n, un11, un13, &
                                 un23, ads_data, J, W, direction, substep, &
                                 alpha_step, forcing, ret)
   use Interfaces, only: forcing_fun
   use Setup, only: ADS_compute_data, ADS_Setup
   implicit none
   type(ADS_Setup), intent(in) :: ads
   real(kind=8), intent(in) :: X(3), du(3), un11, un13, un23, J, W
   integer(kind=4), intent(in) :: k(3), e(3), a(3), n, direction(3), substep
   type(ADS_compute_data), intent(in) :: ads_data
   real(kind=8), intent(in) :: alpha_step(7, 3)
   procedure(forcing_fun) :: forcing
   real(kind=8), intent(out) :: ret
   real(kind=8) :: v, divergence, state_value
   integer(kind=4) :: sx, sy, sz

   call RecordCallback
   v = BasisValue(ads, e, k, a)
   select case (substep)
   case (1)
      sx = e(1) - field_data(VX)%state_mine(1) + 1
      sy = e(2) - field_data(VX)%state_mine(2) + 1
      sz = e(3) - field_data(VX)%state_mine(3) + 1
      divergence = &
         field_data(VX)%dUn0(sx, sy, sz, k(1), k(2), k(3), 1) + &
         field_data(VY)%dUn0(sx, sy, sz, k(1), k(2), k(3), 2) + &
         field_data(VZ)%dUn0(sx, sy, sz, k(1), k(2), k(3), 3)
      ret = -J*W*divergence*v/configured_dt
   case (2)
      state_value = un13
      ret = J*W*state_value*v
   case (3)
      state_value = un23
      ret = J*W*state_value*v
   case default
      ret = 0.d0
   end select

end subroutine PressureCorrectionRHS

subroutine BuildPressurePredictor(ierr)
   use my_mpi, only: DistributeSpline
   implicit none
   integer(kind=4), intent(out) :: ierr
   integer(kind=4) :: n1, n2

   n1 = trial_space%s(1)
   n2 = trial_space%s(2)*trial_space%s(3)
   if (.not. allocated(field_data(PREDICTOR)%FF)) then
      allocate (field_data(PREDICTOR)%FF(n1, n2))
   end if
   field_data(PREDICTOR)%FF = field_data(PRESSURE)%FF + field_data(PHI)%FF
   call DistributeSpline(field_data(PREDICTOR)%FF, trial_space, &
                         field_data(PREDICTOR), ierr)

end subroutine BuildPressurePredictor

subroutine NormalizePressure(coefficients, ierr)
   use mpi
   implicit none
   real(kind=8), intent(inout) :: coefficients(:, :)
   integer(kind=4), intent(out) :: ierr
   real(kind=8), allocatable :: ix(:), iy(:), iz(:)
   real(kind=8) :: local_mean, global_mean
   integer(kind=4) :: x, y, z, gx, gy, gz, column

   call BasisIntegrals(trial_space, 1, ix)
   call BasisIntegrals(trial_space, 2, iy)
   call BasisIntegrals(trial_space, 3, iz)
   local_mean = 0.d0
   do z = 1, trial_space%s(3)
      gz = trial_space%ibeg(3) - 1 + z - 1
      do y = 1, trial_space%s(2)
         gy = trial_space%ibeg(2) - 1 + y - 1
         column = y + (z - 1)*trial_space%s(2)
         do x = 1, trial_space%s(1)
            gx = trial_space%ibeg(1) - 1 + x - 1
            local_mean = local_mean + coefficients(x, column)* &
                         ix(gx)*iy(gy)*iz(gz)
         end do
      end do
   end do
   call MPI_Allreduce(local_mean, global_mean, 1, MPI_DOUBLE_PRECISION, &
                      MPI_SUM, MPI_COMM_WORLD, ierr)
   if (ierr == MPI_SUCCESS) coefficients = coefficients - global_mean
   deallocate (ix, iy, iz)

end subroutine NormalizePressure

subroutine BasisIntegrals(ads, axis, values)
   use Setup, only: ADS_Setup
   implicit none
   type(ADS_Setup), intent(in) :: ads
   integer(kind=4), intent(in) :: axis
   real(kind=8), allocatable, intent(out) :: values(:)
   integer(kind=4) :: element, q, a, global_index

   allocate (values(0:ads%n(axis)))
   values = 0.d0
   select case (axis)
   case (1)
      do element = 1, ads%nelem(1)
         do q = 1, ads%ng(1)
            do a = 0, ads%p(1)
               global_index = ads%Ox(element) + a
               values(global_index) = values(global_index) + &
                  ads%NNx(0, a, q, element)*ads%Jx(element)*ads%Wx(q)
            end do
         end do
      end do
   case (2)
      do element = 1, ads%nelem(2)
         do q = 1, ads%ng(2)
            do a = 0, ads%p(2)
               global_index = ads%Oy(element) + a
               values(global_index) = values(global_index) + &
                  ads%NNy(0, a, q, element)*ads%Jy(element)*ads%Wy(q)
            end do
         end do
      end do
   case (3)
      do element = 1, ads%nelem(3)
         do q = 1, ads%ng(3)
            do a = 0, ads%p(3)
               global_index = ads%Oz(element) + a
               values(global_index) = values(global_index) + &
                  ads%NNz(0, a, q, element)*ads%Jz(element)*ads%Wz(q)
            end do
         end do
      end do
   end select

end subroutine BasisIntegrals

subroutine ZeroBoundaryCoefficients(coefficients)
   implicit none
   real(kind=8), intent(inout) :: coefficients(:, :)
   integer(kind=4) :: x, y, z, gx, gy, gz, column

   do z = 1, trial_space%s(3)
      gz = trial_space%ibeg(3) - 1 + z - 1
      do y = 1, trial_space%s(2)
         gy = trial_space%ibeg(2) - 1 + y - 1
         column = y + (z - 1)*trial_space%s(2)
         do x = 1, trial_space%s(1)
            gx = trial_space%ibeg(1) - 1 + x - 1
            if (gx == 0 .or. gx == trial_space%n(1) .or. &
                gy == 0 .or. gy == trial_space%n(2) .or. &
                gz == 0 .or. gz == trial_space%n(3)) then
               coefficients(x, column) = 0.d0
            end if
         end do
      end do
   end do

end subroutine ZeroBoundaryCoefficients

logical function IsBoundaryBasis(ads, e, a) result(boundary)
   use Setup, only: ADS_Setup
   implicit none
   type(ADS_Setup), intent(in) :: ads
   integer(kind=4), intent(in) :: e(3), a(3)
   integer(kind=4) :: index_value(3)

   index_value = (/ads%Ox(e(1)) + a(1), ads%Oy(e(2)) + a(2), &
                   ads%Oz(e(3)) + a(3)/)
   boundary = any(index_value == 0) .or. any(index_value == ads%n)

end function IsBoundaryBasis

real(kind=8) function BasisValue(ads, e, k, a) result(value)
   use Setup, only: ADS_Setup
   implicit none
   type(ADS_Setup), intent(in) :: ads
   integer(kind=4), intent(in) :: e(3), k(3), a(3)

   value = ads%NNx(0, a(1), k(1), e(1))* &
           ads%NNy(0, a(2), k(2), e(2))* &
           ads%NNz(0, a(3), k(3), e(3))

end function BasisValue

function BasisGradient(ads, e, k, a) result(value)
   use Setup, only: ADS_Setup
   implicit none
   type(ADS_Setup), intent(in) :: ads
   integer(kind=4), intent(in) :: e(3), k(3), a(3)
   real(kind=8) :: value(3)

   value(1) = ads%NNx(1, a(1), k(1), e(1))* &
              ads%NNy(0, a(2), k(2), e(2))* &
              ads%NNz(0, a(3), k(3), e(3))
   value(2) = ads%NNx(0, a(1), k(1), e(1))* &
              ads%NNy(1, a(2), k(2), e(2))* &
              ads%NNz(0, a(3), k(3), e(3))
   value(3) = ads%NNx(0, a(1), k(1), e(1))* &
              ads%NNy(0, a(2), k(2), e(2))* &
              ads%NNz(1, a(3), k(3), e(3))

end function BasisGradient

real(kind=8) function ReconstructMixedDerivative(data, e, k) result(value)
   use Setup, only: ADS_compute_data
   implicit none
   type(ADS_compute_data), intent(in) :: data
   integer(kind=4), intent(in) :: e(3), k(3)
   integer(kind=4) :: bx, by, bz, gx, gy, gz, ix, iy, iz

   value = 0.d0
   do bz = 0, trial_space%p(3)
      gz = trial_space%Oz(e(3)) + bz
      iz = gz - data%halo_begin(3) + 1
      do by = 0, trial_space%p(2)
         gy = trial_space%Oy(e(2)) + by
         iy = gy - data%halo_begin(2) + 1
         do bx = 0, trial_space%p(1)
            gx = trial_space%Ox(e(1)) + bx
            ix = gx - data%halo_begin(1) + 1
            value = value + data%R(ix, iy, iz, 1)* &
               trial_space%NNx(1, bx, k(1), e(1))* &
               trial_space%NNy(1, by, k(2), e(2))* &
               trial_space%NNz(1, bz, k(3), e(3))
         end do
      end do
   end do

end function ReconstructMixedDerivative

real(kind=8) function ZeroForcing(un, du, X) result(value)
   implicit none
   real(kind=8), intent(in) :: un, du(3), X(3)
   value = 0.d0
end function ZeroForcing

subroutine RecordCallback
   use omp_lib, only: omp_get_thread_num
   implicit none
   integer(kind=4) :: index_value

   index_value = omp_get_thread_num() + 1
   if (index_value >= 1 .and. index_value <= size(thread_callbacks)) then
!$OMP ATOMIC UPDATE
      thread_callbacks(index_value) = thread_callbacks(index_value) + 1_8
   end if

end subroutine RecordCallback

subroutine SaveSnapshot(snapshot, coefficients)
   implicit none
   type(LocalSnapshot), intent(inout) :: snapshot
   real(kind=8), intent(in) :: coefficients(:, :)

   if (allocated(snapshot%coefficients)) deallocate (snapshot%coefficients)
   allocate (snapshot%coefficients(size(coefficients, 1), size(coefficients, 2)))
   snapshot%coefficients = coefficients

end subroutine SaveSnapshot

subroutine ComputeStokesProjectionDiagnostics(diagnostics, ierr)
   use gauss, only: GaussRule, MAX_GAUSS_POINTS
   use igrm_stokes_solver, only: CleanupIGRMStokesSolution, &
      EvaluateIGRMStokes, IGRMStokesSolution
   use igrm_stokes_transient_model, only: transient_pressure, &
      transient_pressure_gradient, transient_velocity, &
      transient_velocity_gradient
   use mpi
   use parallelism, only: MYRANK
   implicit none
   type(StokesProjectionDiagnostics), intent(out) :: diagnostics
   integer(kind=4), intent(out) :: ierr
   type(IGRMStokesSolution) :: solution
   real(kind=8), allocatable :: points(:), weights(:)
   real(kind=8) :: X(3), numerical_velocity(3), exact_velocity(3)
   real(kind=8) :: numerical_pressure, exact_pressure, divergence
   real(kind=8) :: numerical_gradient(3, 3), exact_gradient(3, 3)
   real(kind=8) :: numerical_pressure_gradient(3), exact_pressure_gradient(3)
   real(kind=8) :: scale, values(9)
   integer(kind=4) :: ng, ex, ey, ez, qx, qy, qz, mpi_ierr
   integer(kind=4) :: ix, iy, iz, coefficient_index, field

   diagnostics = StokesProjectionDiagnostics()
   diagnostics%velocity_time = velocity_time
   diagnostics%pressure_time = pressure_time
   diagnostics%maximum_scaled_residual = accumulated_scaled_residual
   call BuildGlobalSolution(solution, ierr)
   if (ierr /= 0) return

   if (MYRANK == 0) then
      ng = min(MAX_GAUSS_POINTS, max(5, maxval(trial_space%p) + 2))
      allocate (points(ng), weights(ng))
      call GaussRule(ng, points, weights)
      do ez = 1, trial_space%nelem(3)
         do ey = 1, trial_space%nelem(2)
            do ex = 1, trial_space%nelem(1)
               do qz = 1, ng
                  X(3) = (real(ez - 1, kind=8) + 0.5d0*(points(qz) + 1.d0))/ &
                         real(trial_space%nelem(3), kind=8)
                  do qy = 1, ng
                     X(2) = (real(ey - 1, kind=8) + 0.5d0*(points(qy) + 1.d0))/ &
                            real(trial_space%nelem(2), kind=8)
                     do qx = 1, ng
                        X(1) = (real(ex - 1, kind=8) + &
                                0.5d0*(points(qx) + 1.d0))/ &
                               real(trial_space%nelem(1), kind=8)
                        scale = weights(qx)*weights(qy)*weights(qz)/ &
                           (8.d0*real(product(trial_space%nelem), kind=8))
                        call EvaluateIGRMStokes(solution, X, numerical_velocity, &
                             numerical_pressure, divergence, numerical_gradient, &
                             numerical_pressure_gradient)
                        exact_velocity = transient_velocity(X, velocity_time)
                        exact_gradient = transient_velocity_gradient(X, velocity_time)
                        exact_pressure = transient_pressure(X, pressure_time)
                        exact_pressure_gradient = &
                           transient_pressure_gradient(X, pressure_time)
                        diagnostics%velocity_l2_error = &
                           diagnostics%velocity_l2_error + &
                           sum((numerical_velocity - exact_velocity)**2)*scale
                        diagnostics%velocity_gradient_l2_error = &
                           diagnostics%velocity_gradient_l2_error + &
                           sum((numerical_gradient - exact_gradient)**2)*scale
                        diagnostics%pressure_l2_error = &
                           diagnostics%pressure_l2_error + &
                           (numerical_pressure - exact_pressure)**2*scale
                        diagnostics%pressure_gradient_l2_error = &
                           diagnostics%pressure_gradient_l2_error + &
                           sum((numerical_pressure_gradient - &
                                exact_pressure_gradient)**2)*scale
                        diagnostics%divergence_l2 = diagnostics%divergence_l2 + &
                                                   divergence**2*scale
                        diagnostics%pressure_mean = diagnostics%pressure_mean + &
                                                    numerical_pressure*scale
                     end do
                  end do
               end do
            end do
         end do
      end do
      diagnostics%velocity_l2_error = sqrt(max(0.d0, diagnostics%velocity_l2_error))
      diagnostics%velocity_gradient_l2_error = &
         sqrt(max(0.d0, diagnostics%velocity_gradient_l2_error))
      diagnostics%pressure_l2_error = sqrt(max(0.d0, diagnostics%pressure_l2_error))
      diagnostics%pressure_gradient_l2_error = &
         sqrt(max(0.d0, diagnostics%pressure_gradient_l2_error))
      diagnostics%divergence_l2 = sqrt(max(0.d0, diagnostics%divergence_l2))
      diagnostics%boundary_maximum = 0.d0
      do iz = 0, solution%n(3)
         do iy = 0, solution%n(2)
            do ix = 0, solution%n(1)
               if (ix /= 0 .and. ix /= solution%n(1) .and. &
                   iy /= 0 .and. iy /= solution%n(2) .and. &
                   iz /= 0 .and. iz /= solution%n(3)) cycle
               coefficient_index = ix + (solution%n(1) + 1)* &
                  (iy + (solution%n(2) + 1)*iz) + 1
               do field = VX, VZ
                  diagnostics%boundary_maximum = max( &
                     diagnostics%boundary_maximum, &
                     abs(solution%coefficients(coefficient_index, field)))
               end do
            end do
         end do
      end do
      deallocate (points, weights)
   end if

   values = (/diagnostics%velocity_time, diagnostics%pressure_time, &
      diagnostics%velocity_l2_error, diagnostics%velocity_gradient_l2_error, &
      diagnostics%pressure_l2_error, diagnostics%pressure_gradient_l2_error, &
      diagnostics%divergence_l2, diagnostics%pressure_mean, &
      diagnostics%boundary_maximum/)
   call MPI_Bcast(values, size(values), MPI_DOUBLE_PRECISION, 0, &
                  MPI_COMM_WORLD, mpi_ierr)
   if (mpi_ierr /= MPI_SUCCESS) ierr = mpi_ierr
   diagnostics%velocity_time = values(1)
   diagnostics%pressure_time = values(2)
   diagnostics%velocity_l2_error = values(3)
   diagnostics%velocity_gradient_l2_error = values(4)
   diagnostics%pressure_l2_error = values(5)
   diagnostics%pressure_gradient_l2_error = values(6)
   diagnostics%divergence_l2 = values(7)
   diagnostics%pressure_mean = values(8)
   diagnostics%boundary_maximum = values(9)
   diagnostics%maximum_scaled_residual = accumulated_scaled_residual
   call CleanupIGRMStokesSolution(solution)

end subroutine ComputeStokesProjectionDiagnostics

subroutine ReportStokesProjectionDiagnostics(step, diagnostics)
   use parallelism, only: MYRANK
   implicit none
   integer(kind=4), intent(in) :: step
   type(StokesProjectionDiagnostics), intent(in) :: diagnostics

   if (MYRANK /= 0) return
   write (*, '(A,1X,I0,1X,ES25.16E3)') 'STOKES_VELOCITY_TIME', step, diagnostics%velocity_time
   write (*, '(A,1X,I0,1X,ES25.16E3)') 'STOKES_PRESSURE_TIME', step, diagnostics%pressure_time
   write (*, '(A,1X,I0,1X,ES25.16E3)') 'STOKES_VELOCITY_L2_ERROR', step, diagnostics%velocity_l2_error
   write (*, '(A,1X,I0,1X,ES25.16E3)') 'STOKES_VELOCITY_GRADIENT_L2_ERROR', step, &
      diagnostics%velocity_gradient_l2_error
   write (*, '(A,1X,I0,1X,ES25.16E3)') 'STOKES_PRESSURE_L2_ERROR', step, diagnostics%pressure_l2_error
   write (*, '(A,1X,I0,1X,ES25.16E3)') 'STOKES_PRESSURE_GRADIENT_L2_ERROR', step, &
      diagnostics%pressure_gradient_l2_error
   write (*, '(A,1X,I0,1X,ES25.16E3)') 'STOKES_DIVERGENCE_L2', step, diagnostics%divergence_l2
   write (*, '(A,1X,I0,1X,ES25.16E3)') 'STOKES_PRESSURE_MEAN', step, diagnostics%pressure_mean
   write (*, '(A,1X,I0,1X,ES25.16E3)') 'STOKES_BOUNDARY_MAX', step, diagnostics%boundary_maximum
   write (*, '(A,1X,I0,1X,ES25.16E3)') 'STOKES_MUMPS_SCALED_RESIDUAL', step, &
      diagnostics%maximum_scaled_residual

end subroutine ReportStokesProjectionDiagnostics

subroutine ReportStokesParallelActivity(ierr)
   use mpi
   use omp_lib, only: omp_get_max_threads
   use parallelism, only: MYRANK, NRPROC
   implicit none
   integer(kind=4), intent(out) :: ierr
   integer(kind=8) :: local_callbacks
   integer(kind=8), allocatable :: callbacks(:)
   integer(kind=4) :: local_used, local_available, rank
   integer(kind=4), allocatable :: used(:), available(:)

   local_callbacks = sum(thread_callbacks)
   local_used = count(thread_callbacks > 0_8)
   local_available = omp_get_max_threads()
   if (MYRANK == 0) then
      allocate (callbacks(NRPROC), used(NRPROC), available(NRPROC))
   else
      allocate (callbacks(1), used(1), available(1))
   end if
   call MPI_Gather(local_callbacks, 1, MPI_INTEGER8, callbacks, 1, &
                   MPI_INTEGER8, 0, MPI_COMM_WORLD, ierr)
   if (ierr /= MPI_SUCCESS) return
   call MPI_Gather(local_used, 1, MPI_INTEGER, used, 1, MPI_INTEGER, 0, &
                   MPI_COMM_WORLD, ierr)
   if (ierr /= MPI_SUCCESS) return
   call MPI_Gather(local_available, 1, MPI_INTEGER, available, 1, MPI_INTEGER, &
                   0, MPI_COMM_WORLD, ierr)
   if (ierr /= MPI_SUCCESS) return
   if (MYRANK == 0) then
      do rank = 0, NRPROC - 1
         write (*, '(A,1X,I0,1X,I0)') 'STOKES_RANK_CALLBACKS', rank, callbacks(rank + 1)
         write (*, '(A,1X,I0,1X,I0,1X,I0)') 'STOKES_THREAD_ACTIVITY', rank, &
            used(rank + 1), available(rank + 1)
      end do
   end if
   deallocate (callbacks, used, available)

end subroutine ReportStokesParallelActivity

subroutine WriteStokesProjectionVTI(path, ierr)
   use igrm_stokes_solver, only: CleanupIGRMStokesSolution, &
      IGRMStokesSolution, WriteIGRMStokesVTI
   implicit none
   character(len=*), intent(in) :: path
   integer(kind=4), intent(out) :: ierr
   type(IGRMStokesSolution) :: solution

   call BuildGlobalSolution(solution, ierr)
   if (ierr == 0) call WriteIGRMStokesVTI(solution, path, ierr)
   call CleanupIGRMStokesSolution(solution)

end subroutine WriteStokesProjectionVTI

subroutine BuildGlobalSolution(solution, ierr)
   use igrm_stokes_solver, only: IGRMStokesSolution
   use my_mpi, only: GatherFullSolution
   use mpi
   use parallelism, only: MYRANK
   implicit none
   type(IGRMStokesSolution), intent(out) :: solution
   integer(kind=4), intent(out) :: ierr
   real(kind=8), allocatable :: full(:, :, :)
   integer(kind=4) :: field, ix, iy, iz, index_value, mpi_ierr

   ierr = 0
   solution%n = trial_space%n
   solution%p = trial_space%p
   solution%nelem = trial_space%nelem
   if (MYRANK == 0) then
      allocate (solution%Ux(size(trial_space%Ux)))
      allocate (solution%Uy(size(trial_space%Uy)))
      allocate (solution%Uz(size(trial_space%Uz)))
      solution%Ux = trial_space%Ux
      solution%Uy = trial_space%Uy
      solution%Uz = trial_space%Uz
      allocate (solution%coefficients(product(solution%n + 1), 4))
   end if
   do field = VX, PRESSURE
      call GatherFullSolution(0, field_data(field)%FF, full, &
                              trial_space%n, trial_space%p, &
                              trial_space%s)
      if (MYRANK == 0) then
         do iz = 0, solution%n(3)
            do iy = 0, solution%n(2)
               do ix = 0, solution%n(1)
                  index_value = ix + (solution%n(1) + 1)* &
                     (iy + (solution%n(2) + 1)*iz) + 1
                  solution%coefficients(index_value, field) = full(ix, iy, iz)
               end do
            end do
         end do
      end if
      if (allocated(full)) deallocate (full)
   end do
   call MPI_Barrier(MPI_COMM_WORLD, mpi_ierr)
   if (mpi_ierr /= MPI_SUCCESS) ierr = mpi_ierr

end subroutine BuildGlobalSolution

subroutine WriteStokesCoefficientDump(path, ierr)
   use parallelism, only: MYRANK
   implicit none
   character(len=*), intent(in) :: path
   integer(kind=4), intent(out) :: ierr
   integer(kind=4) :: unit_number, io_status, field, stage

   ierr = 0
   unit_number = 77
   if (MYRANK == 0) then
      open (unit=unit_number, file=path, status='replace', action='write', &
            iostat=io_status)
      if (io_status /= 0) then
         ierr = io_status
      else
         write (unit_number, '(A)') 'STOKES_COEFFICIENT_DUMP 1'
         write (unit_number, '(A,1X,3(I0,1X))') 'DIMS', trial_space%n + 1
         write (unit_number, '(A,1X,I0)') 'STEPS', completed_steps
         write (unit_number, '(A,1X,ES25.16E3)') 'VELOCITY_TIME', velocity_time
         write (unit_number, '(A,1X,ES25.16E3)') 'PRESSURE_TIME', pressure_time
      end if
   end if
   call SynchronizeIOStatus(ierr)
   if (ierr /= 0) return

   call DumpSnapshot(unit_number, 'initial_vx', initial_snapshot(VX), ierr)
   call DumpSnapshot(unit_number, 'initial_vy', initial_snapshot(VY), ierr)
   call DumpSnapshot(unit_number, 'initial_vz', initial_snapshot(VZ), ierr)
   call DumpSnapshot(unit_number, 'initial_p', initial_snapshot(PRESSURE), ierr)
   call DumpSnapshot(unit_number, 'initial_phi', initial_snapshot(PHI), ierr)
   call DumpCurrentField(unit_number, 'predictor', PREDICTOR, ierr)
   call DumpCurrentField(unit_number, 'vx', VX, ierr)
   call DumpCurrentField(unit_number, 'vy', VY, ierr)
   call DumpCurrentField(unit_number, 'vz', VZ, ierr)
   call DumpCurrentField(unit_number, 'p', PRESSURE, ierr)
   call DumpCurrentField(unit_number, 'phi', PHI, ierr)
   do field = VX, VZ
      do stage = 1, 3
         call DumpSnapshot(unit_number, VelocityStageName(field, stage), &
                           velocity_stage_snapshot(field, stage), ierr)
      end do
   end do
   do stage = 1, 3
      call DumpSnapshot(unit_number, PressureStageName(stage), &
                        pressure_stage_snapshot(stage), ierr)
   end do
   if (MYRANK == 0) close (unit_number, iostat=io_status)
   if (MYRANK == 0 .and. io_status /= 0 .and. ierr == 0) ierr = io_status
   call SynchronizeIOStatus(ierr)

end subroutine WriteStokesCoefficientDump

subroutine DumpCurrentField(unit_number, name, field, ierr)
   implicit none
   integer(kind=4), intent(in) :: unit_number, field
   character(len=*), intent(in) :: name
   integer(kind=4), intent(inout) :: ierr
   type(LocalSnapshot) :: snapshot

   call SaveSnapshot(snapshot, field_data(field)%FF)
   call DumpSnapshot(unit_number, name, snapshot, ierr)
   if (allocated(snapshot%coefficients)) deallocate (snapshot%coefficients)

end subroutine DumpCurrentField

subroutine DumpSnapshot(unit_number, name, snapshot, ierr)
   use my_mpi, only: GatherFullSolution
   use parallelism, only: MYRANK
   implicit none
   integer(kind=4), intent(in) :: unit_number
   character(len=*), intent(in) :: name
   type(LocalSnapshot), intent(in) :: snapshot
   integer(kind=4), intent(inout) :: ierr
   real(kind=8), allocatable :: full(:, :, :)
   integer(kind=4) :: ix, iy, iz, index_value, io_status

   if (ierr /= 0) return
   if (.not. allocated(snapshot%coefficients)) then
      ierr = -7811
      call SynchronizeIOStatus(ierr)
      return
   end if
   call GatherFullSolution(0, snapshot%coefficients, full, &
                           trial_space%n, trial_space%p, &
                           trial_space%s)
   if (MYRANK == 0) then
      write (unit_number, '(A,1X,A,1X,I0)', iostat=io_status) &
         'FIELD', trim(name), product(trial_space%n + 1)
      if (io_status == 0) then
         do iz = 0, trial_space%n(3)
            do iy = 0, trial_space%n(2)
               do ix = 0, trial_space%n(1)
                  index_value = ix + (trial_space%n(1) + 1)* &
                     (iy + (trial_space%n(2) + 1)*iz)
                  write (unit_number, '(I0,1X,ES25.16E3)', iostat=io_status) &
                     index_value, full(ix, iy, iz)
                  if (io_status /= 0) exit
               end do
               if (io_status /= 0) exit
            end do
            if (io_status /= 0) exit
         end do
      end if
      if (io_status /= 0) ierr = io_status
   end if
   call SynchronizeIOStatus(ierr)
   if (allocated(full)) deallocate (full)

end subroutine DumpSnapshot

subroutine SynchronizeIOStatus(ierr)
   use mpi
   implicit none
   integer(kind=4), intent(inout) :: ierr
   integer(kind=4) :: mpi_ierr

   call MPI_Bcast(ierr, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_ierr)
   if (mpi_ierr /= MPI_SUCCESS) ierr = mpi_ierr

end subroutine SynchronizeIOStatus

function VelocityStageName(field, stage) result(name)
   implicit none
   integer(kind=4), intent(in) :: field, stage
   character(len=24) :: name
   character(len=2), parameter :: component(3) = (/'vx', 'vy', 'vz'/)
   write (name, '(A,A,I0)') trim(component(field)), '_stage', stage
end function VelocityStageName

function PressureStageName(stage) result(name)
   implicit none
   integer(kind=4), intent(in) :: stage
   character(len=24) :: name
   write (name, '(A,I0)') 'phi_stage', stage
end function PressureStageName

subroutine CleanupStokesProjection(ierr)
   use ADSS, only: Cleanup_ADS, Cleanup_data
   implicit none
   integer(kind=4), intent(out) :: ierr
   integer(kind=4) :: candidate, field, stage

   ierr = 0
   if (.not. initialized) return
   do field = 1, FIELD_COUNT
      call Cleanup_data(field_data(field), candidate)
      if (ierr == 0 .and. candidate /= 0) ierr = candidate
   end do
   call Cleanup_ADS(test_space, candidate)
   if (ierr == 0 .and. candidate /= 0) ierr = candidate
   call Cleanup_ADS(trial_space, candidate)
   if (ierr == 0 .and. candidate /= 0) ierr = candidate
   do field = 1, 5
      if (allocated(initial_snapshot(field)%coefficients)) &
         deallocate (initial_snapshot(field)%coefficients)
   end do
   do field = 1, 3
      do stage = 1, 3
         if (allocated(velocity_stage_snapshot(field, stage)%coefficients)) &
            deallocate (velocity_stage_snapshot(field, stage)%coefficients)
      end do
   end do
   do stage = 1, 3
      if (allocated(pressure_stage_snapshot(stage)%coefficients)) &
         deallocate (pressure_stage_snapshot(stage)%coefficients)
   end do
   if (allocated(thread_callbacks)) deallocate (thread_callbacks)
   initialized = .false.

end subroutine CleanupStokesProjection

end module igrm_stokes_projection_solver
