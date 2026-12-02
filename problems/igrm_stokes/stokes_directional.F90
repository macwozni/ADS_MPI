!-----------------------------------------------------------------------------
!> Problem-level coordinator for homogeneous-Dirichlet directional iGRM stages.
!>
!> The numerical kernels remain in src/: this module calls the public RHS
!> assembler, one-dimensional operator builder, MPI gather/scatter/reorder
!> helpers, coefficient-halo exchange, and the MUMPS wrapper configured with
!> MPI_COMM_SELF.  Its only
!> Stokes-specific addition is elimination of endpoint trial/test unknowns in
!> each one-dimensional factor before the existing solver is called.
!-----------------------------------------------------------------------------
module igrm_stokes_directional

   implicit none
   private

   public :: ConstrainedIGRMStage

contains

subroutine ConstrainedIGRMStage(iter, substep, ads_test, ads_trial, ads_data, &
                                alpha_step, rhs_fun, rhs_point, lhs_mix, &
                                test_norm_mix, ierr, maximum_scaled_residual, &
                                impose_boundary)
   use ADSS, only: CleanupDirectionalWorkBuffers
   use Interfaces, only: forcing_fun, rhs_point_fun
   use Setup, only: ADS_compute_data, ADS_Setup
   use my_mpi, only: DistributeSpline
   use projection_engine, only: Form3DRHS, FormUn
   use reorderRHS, only: NormalizeTrialBufferToXYZ
   implicit none

   integer(kind=4), intent(in) :: iter, substep
   type(ADS_Setup), intent(in) :: ads_test, ads_trial
   type(ADS_compute_data), intent(inout) :: ads_data
   real(kind=8), intent(in) :: alpha_step(7, 3)
   procedure(forcing_fun) :: rhs_fun
   procedure(rhs_point_fun) :: rhs_point
   real(kind=8), intent(in) :: lhs_mix(4, 3)
   real(kind=8), intent(in) :: test_norm_mix(4, 3)
   integer(kind=4), intent(out) :: ierr
   real(kind=8), intent(out) :: maximum_scaled_residual
   logical, intent(in), optional :: impose_boundary

   integer(kind=4) :: abc(3, 3), direction(3), axis
   real(kind=8) :: stage_residual
   logical :: igrm, constrain_endpoints

   ierr = 0
   maximum_scaled_residual = 0.d0
   constrain_endpoints = .true.
   if (present(impose_boundary)) constrain_endpoints = impose_boundary
   direction = 0
   direction(substep) = 1

   select case (substep)
   case (1)
      abc(:, 1) = (/1, 2, 3/)
      abc(:, 2) = (/2, 1, 3/)
      abc(:, 3) = (/3, 1, 2/)
   case (2)
      abc(:, 1) = (/2, 1, 3/)
      abc(:, 2) = (/3, 1, 2/)
      abc(:, 3) = (/1, 2, 3/)
   case (3)
      abc(:, 1) = (/3, 1, 2/)
      abc(:, 2) = (/1, 2, 3/)
      abc(:, 3) = (/2, 1, 3/)
   case default
      ierr = -7801
      return
   end select

   call AllocateStageBuffers(substep, ads_test, ads_trial, ads_data)
   call FormUn(substep, ads_trial, ads_data)
   ads_data%F = 0.d0
   ads_data%Ft = 0.d0
   call Form3DRHS(ads_test, ads_trial, ads_data, direction, 1, substep, &
                  alpha_step, rhs_fun, igrm, rhs_point)
   if (.not. igrm) then
      ierr = -7802
      call CleanupDirectionalWorkBuffers(ads_data)
      return
   end if

   do axis = 1, 3
      call SolveConstrainedDirection(ads_test, ads_trial, abc(1, axis), &
           abc(2, axis), abc(3, axis), lhs_mix, test_norm_mix, direction, &
           ads_data, axis, constrain_endpoints, ierr, stage_residual)
      maximum_scaled_residual = max(maximum_scaled_residual, stage_residual)
      if (ierr /= 0) then
         call CleanupDirectionalWorkBuffers(ads_data)
         return
      end if
   end do

   call NormalizeTrialBufferToXYZ(ads_trial, abc(:, 1), ads_data%F)
   call DistributeSpline(ads_data%F, ads_trial, ads_data, ierr)
   call SynchronizeStatus(ierr)
   if (ierr /= 0) then
      call CleanupDirectionalWorkBuffers(ads_data)
      return
   end if

   if (allocated(ads_data%FF)) deallocate (ads_data%FF)
   if (allocated(ads_data%FFt)) deallocate (ads_data%FFt)
   call move_alloc(ads_data%F, ads_data%FF)
   call move_alloc(ads_data%Ft, ads_data%FFt)
   if (allocated(ads_data%F2)) deallocate (ads_data%F2)
   if (allocated(ads_data%F3)) deallocate (ads_data%F3)
   if (allocated(ads_data%Ft2)) deallocate (ads_data%Ft2)
   if (allocated(ads_data%Ft3)) deallocate (ads_data%Ft3)

end subroutine ConstrainedIGRMStage

subroutine AllocateStageBuffers(substep, ads_test, ads_trial, data)
   use Setup, only: ADS_compute_data, ADS_Setup
   implicit none
   integer(kind=4), intent(in) :: substep
   type(ADS_Setup), intent(in) :: ads_test, ads_trial
   type(ADS_compute_data), intent(inout) :: data

   select case (substep)
   case (1)
      allocate (data%F(ads_trial%s(1), ads_trial%s(2)*ads_trial%s(3)))
      allocate (data%F2(ads_trial%s(2), ads_trial%s(3)*ads_trial%s(1)))
      allocate (data%F3(ads_trial%s(3), ads_trial%s(1)*ads_trial%s(2)))
      allocate (data%Ft(ads_test%s(1), ads_trial%s(2)*ads_trial%s(3)))
      allocate (data%Ft2(ads_trial%s(2), ads_trial%s(3)*ads_test%s(1)))
      allocate (data%Ft3(ads_trial%s(3), ads_test%s(1)*ads_trial%s(2)))
   case (2)
      allocate (data%F(ads_trial%s(2), ads_trial%s(1)*ads_trial%s(3)))
      allocate (data%F2(ads_trial%s(3), ads_trial%s(1)*ads_trial%s(2)))
      allocate (data%F3(ads_trial%s(1), ads_trial%s(2)*ads_trial%s(3)))
      allocate (data%Ft(ads_test%s(2), ads_trial%s(1)*ads_trial%s(3)))
      allocate (data%Ft2(ads_trial%s(3), ads_trial%s(1)*ads_test%s(2)))
      allocate (data%Ft3(ads_trial%s(1), ads_test%s(2)*ads_trial%s(3)))
   case (3)
      allocate (data%F(ads_trial%s(3), ads_trial%s(1)*ads_trial%s(2)))
      allocate (data%F2(ads_trial%s(1), ads_trial%s(2)*ads_trial%s(3)))
      allocate (data%F3(ads_trial%s(2), ads_trial%s(3)*ads_trial%s(1)))
      allocate (data%Ft(ads_test%s(3), ads_trial%s(1)*ads_trial%s(2)))
      allocate (data%Ft2(ads_trial%s(1), ads_trial%s(2)*ads_test%s(3)))
      allocate (data%Ft3(ads_trial%s(2), ads_test%s(3)*ads_trial%s(1)))
   end select

end subroutine AllocateStageBuffers

subroutine SolveConstrainedDirection(ads_test, ads_trial, a, b, c, &
                                     solve_mix, norm_mix, direction, data, &
                                     solve_number, impose_boundary, ierr, &
                                     scaled_residual)
   use Setup, only: ADS_compute_data, ADS_Setup
   implicit none
   type(ADS_Setup), intent(in) :: ads_test, ads_trial
   integer(kind=4), intent(in) :: a, b, c, direction(3), solve_number
   logical, intent(in) :: impose_boundary
   real(kind=8), intent(in) :: solve_mix(4, 3), norm_mix(4, 3)
   type(ADS_compute_data), intent(inout) :: data
   integer(kind=4), intent(out) :: ierr
   real(kind=8), intent(out) :: scaled_residual

   real(kind=8) :: mix_a(4), mix_b(4), mix_bt(4)

   if (direction(a) == 1) then
      mix_a = norm_mix(:, a)
      mix_b = (/solve_mix(1, a), solve_mix(2, a), &
                solve_mix(4, a), solve_mix(3, a)/)
   else
      mix_a = solve_mix(:, a)
      mix_b = solve_mix(:, a)
   end if
   mix_bt = solve_mix(:, a)

   select case (solve_number)
   case (1)
      call GatherSolveScatter(ads_test, ads_trial, a, b, c, mix_a, mix_b, &
           mix_bt, direction, data%F, data%F2, data%Ft, data%Ft2, ierr, &
           scaled_residual, impose_boundary)
   case (2)
      call GatherSolveScatter(ads_test, ads_trial, a, b, c, mix_a, mix_b, &
           mix_bt, direction, data%F2, data%F3, data%Ft2, data%Ft3, ierr, &
           scaled_residual, impose_boundary)
   case (3)
      call GatherSolveScatter(ads_test, ads_trial, a, b, c, mix_a, mix_b, &
           mix_bt, direction, data%F3, data%F, data%Ft3, data%Ft, ierr, &
           scaled_residual, impose_boundary)
   end select

end subroutine SolveConstrainedDirection

subroutine GatherSolveScatter(ads_test, ads_trial, a, b, c, mix_a, mix_b, &
                              mix_bt, direction, f, f_next, ft, ft_next, &
                              ierr, scaled_residual, impose_boundary)
   use communicators, only: COMMX, COMMY, COMMZ
   use mumps_solver, only: SolveOneDirection
   use my_mpi, only: Gather, Scatter
   use parallelism, only: FillDimVector, MYRANKX, MYRANKY, MYRANKZ, &
                          NRPROCX, NRPROCY, NRPROCZ
   use projection_engine, only: ComputeMatrix
   use reorderRHS, only: ReorderRHSForX, ReorderRHSForY, ReorderRHSForZ
   use Setup, only: ADS_Setup
   use sparse, only: add, clear_matrix, sparse_matrix
   implicit none

   type(ADS_Setup), intent(in) :: ads_test, ads_trial
   integer(kind=4), intent(in) :: a, b, c, direction(3)
   real(kind=8), intent(in) :: mix_a(4), mix_b(4), mix_bt(4)
   real(kind=8), allocatable, intent(inout) :: f(:, :), f_next(:, :)
   real(kind=8), allocatable, intent(inout) :: ft(:, :), ft_next(:, :)
   integer(kind=4), intent(out) :: ierr
   real(kind=8), intent(out) :: scaled_residual
   logical, intent(in) :: impose_boundary

   integer(kind=4), allocatable :: dims_test(:), dims_trial(:)
   integer(kind=4), allocatable :: shifts_test(:), shifts_trial(:)
   real(kind=8), allocatable :: fs(:, :), f_full(:, :), f_piece(:, :)
   real(kind=8), allocatable :: ft_full(:, :), ft_piece(:, :)
   real(kind=8), allocatable :: u_test(:), u_trial(:)
   type(sparse_matrix), pointer :: matrix
   integer(kind=4) :: comm, coord, nproc_axis, mpi_ierr, solver_ierr
   integer(kind=4) :: mixed_owned, trial_owned, ibeg(3), iend(3)
   integer(kind=4) :: transverse_trial, transverse_mixed, transverse_total
   integer(kind=4) :: system_n
   logical :: equ

   nullify (matrix)
   ierr = 0
   scaled_residual = 0.d0
   equ = direction(a) == 0

   select case (a)
   case (1)
      comm = COMMX
      coord = MYRANKX
      nproc_axis = NRPROCX
      u_trial = ads_trial%Ux
      u_test = ads_test%Ux
      dims_trial = ads_trial%dimensionsX
      shifts_trial = ads_trial%shiftsX
      dims_test = ads_test%dimensionsX
      shifts_test = ads_test%shiftsX
   case (2)
      comm = COMMY
      coord = MYRANKY
      nproc_axis = NRPROCY
      u_trial = ads_trial%Uy
      u_test = ads_test%Uy
      dims_trial = ads_trial%dimensionsY
      shifts_trial = ads_trial%shiftsY
      dims_test = ads_test%dimensionsY
      shifts_test = ads_test%shiftsY
   case default
      comm = COMMZ
      coord = MYRANKZ
      nproc_axis = NRPROCZ
      u_trial = ads_trial%Uz
      u_test = ads_test%Uz
      dims_trial = ads_trial%dimensionsZ
      shifts_trial = ads_trial%shiftsZ
      dims_test = ads_test%dimensionsZ
      shifts_test = ads_test%shiftsZ
   end select

   transverse_trial = ads_trial%s(b)*ads_trial%s(c)
   transverse_mixed = ((1 - direction(b))*ads_trial%s(b) + &
                       direction(b)*ads_test%s(b))* &
                      ((1 - direction(c))*ads_trial%s(c) + &
                       direction(c)*ads_test%s(c))
   transverse_total = (ads_trial%s(b) + direction(b)*ads_test%s(b))* &
                      (ads_trial%s(c) + direction(c)*ads_test%s(c))
   call FillDimVector(dims_test, shifts_test, &
        (1 - direction(a))*ads_trial%nrcpp(a) + direction(a)*ads_test%nrcpp(a), &
        transverse_mixed, &
        direction(a)*ads_test%n(a) + (1 - direction(a))*ads_trial%n(a), &
        nproc_axis)

   trial_owned = ads_trial%s(a)
   mixed_owned = (1 - direction(a))*ads_trial%s(a) + &
                 direction(a)*ads_test%s(a)
   allocate (f_full(ads_trial%n(a) + 1, transverse_trial))
   call Gather(f, f_full, ads_trial%n(a), ads_trial%s(a), &
               transverse_trial, dims_trial, shifts_trial, comm, mpi_ierr)
   ierr = mpi_ierr
   call SynchronizeStatus(ierr)
   if (ierr /= 0) go to 900

   allocate (ft_full((1 - direction(a))*ads_trial%n(a) + &
                     direction(a)*ads_test%n(a) + 1, transverse_mixed))
   call Gather(ft, ft_full, (1 - direction(a))*ads_trial%n(a) + &
               direction(a)*ads_test%n(a), mixed_owned, transverse_mixed, &
               dims_test, shifts_test, comm, mpi_ierr)
   ierr = mpi_ierr
   call SynchronizeStatus(ierr)
   if (ierr /= 0) go to 900

   allocate (fs(ads_trial%n(a) + 1 + direction(a)*(ads_test%n(a) + 1), &
                transverse_total))
   if (equ) then
      fs(:, 1:transverse_trial) = f_full
      fs(:, transverse_trial + 1:transverse_total) = ft_full
   else
      fs(1:ads_test%n(a) + 1, :) = ft_full
      fs(ads_test%n(a) + 2:, :) = f_full
   end if

   solver_ierr = 0
   if (coord == 0) then
      call ComputeMatrix(u_test, ads_test%p(a), ads_test%n(a), &
           ads_test%nelem(a), u_trial, ads_trial%p(a), ads_trial%n(a), &
           ads_trial%nelem(a), mix_a, mix_b, mix_bt, equ, matrix)
      if (impose_boundary) then
         call ImposeZeroEndpointConstraints(matrix, fs, equ, ads_test%n(a), &
                                            ads_trial%n(a))
      end if
      system_n = size(fs, 1) - 1
      call SolveOneDirection(fs, size(fs, 2), system_n, system_n, matrix, &
                             solver_ierr, scaled_residual)
      call clear_matrix(matrix)
   end if
   call SynchronizeStatus(solver_ierr)
   ierr = solver_ierr
   if (ierr /= 0) go to 900

   if (equ) then
      f_full = fs(:, 1:transverse_trial)
      ft_full = fs(:, transverse_trial + 1:transverse_total)
   else
      ft_full = fs(1:ads_test%n(a) + 1, :)
      f_full = fs(ads_test%n(a) + 2:, :)
   end if

   allocate (f_piece(trial_owned, transverse_trial))
   call Scatter(f_full, f_piece, ads_trial%n(a), trial_owned, &
                transverse_trial, dims_trial, shifts_trial, comm, mpi_ierr)
   ierr = mpi_ierr
   call SynchronizeStatus(ierr)
   if (ierr /= 0) go to 900

   allocate (ft_piece(mixed_owned, transverse_mixed))
   call Scatter(ft_full, ft_piece, (1 - direction(a))*ads_trial%n(a) + &
                direction(a)*ads_test%n(a), mixed_owned, transverse_mixed, &
                dims_test, shifts_test, comm, mpi_ierr)
   ierr = mpi_ierr
   call SynchronizeStatus(ierr)
   if (ierr /= 0) go to 900

   ibeg = ads_trial%ibeg
   iend = ads_trial%iend
   where (direction == 1)
      ibeg = ads_test%ibeg
      iend = ads_test%iend
   end where
   select case (a)
   case (1)
      call ReorderRHSForY(ads_trial%ibeg, ads_trial%iend, f_piece, f_next)
      call ReorderRHSForY(ibeg, iend, ft_piece, ft_next)
   case (2)
      call ReorderRHSForZ(ads_trial%ibeg, ads_trial%iend, f_piece, f_next)
      call ReorderRHSForZ(ibeg, iend, ft_piece, ft_next)
   case (3)
      call ReorderRHSForX(ads_trial%ibeg, ads_trial%iend, f_piece, f_next)
      call ReorderRHSForX(ibeg, iend, ft_piece, ft_next)
   end select

900 continue
   if (associated(matrix)) call clear_matrix(matrix)
   if (allocated(fs)) deallocate (fs)
   if (allocated(f_full)) deallocate (f_full)
   if (allocated(ft_full)) deallocate (ft_full)
   if (allocated(f_piece)) deallocate (f_piece)
   if (allocated(ft_piece)) deallocate (ft_piece)

end subroutine GatherSolveScatter

subroutine ImposeZeroEndpointConstraints(matrix, rhs, equ, n_test, n_trial)
   use sparse, only: add, sparse_matrix
   implicit none
   type(sparse_matrix), pointer, intent(inout) :: matrix
   real(kind=8), intent(inout) :: rhs(:, :)
   logical, intent(in) :: equ
   integer(kind=4), intent(in) :: n_test, n_trial
   integer(kind=4) :: fixed(4), fixed_count, i, j, row, entry

   if (equ) then
      fixed_count = 2
      fixed(1:2) = (/0, n_trial/)
   else
      fixed_count = 4
      fixed = (/0, n_test, n_test + 1, n_test + n_trial + 1/)
   end if

   do i = 1, fixed_count
      rhs(fixed(i) + 1, :) = 0.d0
   end do
   do row = 0, matrix%x - 1
      do entry = 1, matrix%rows(row)%nnz
         do j = 1, fixed_count
            if (row == fixed(j) .or. matrix%rows(row)%col(entry) == fixed(j)) then
               matrix%rows(row)%val(entry) = 0.d0
               exit
            end if
         end do
      end do
   end do
   do i = 1, fixed_count
      call add(matrix, fixed(i), fixed(i), 1.d0)
   end do

end subroutine ImposeZeroEndpointConstraints

subroutine SynchronizeStatus(status)
   use mpi
   implicit none
   integer(kind=4), intent(inout) :: status
   integer(kind=4) :: local_negative, global_negative
   integer(kind=4) :: local_positive, global_positive, mpi_ierr

   local_negative = min(status, 0)
   local_positive = max(status, 0)
   call MPI_Allreduce(local_negative, global_negative, 1, MPI_INTEGER, &
                      MPI_MIN, MPI_COMM_WORLD, mpi_ierr)
   if (mpi_ierr /= MPI_SUCCESS) then
      status = mpi_ierr
      return
   end if
   call MPI_Allreduce(local_positive, global_positive, 1, MPI_INTEGER, &
                      MPI_MAX, MPI_COMM_WORLD, mpi_ierr)
   if (mpi_ierr /= MPI_SUCCESS) then
      status = mpi_ierr
   else if (global_negative /= 0) then
      status = global_negative
   else
      status = global_positive
   end if

end subroutine SynchronizeStatus

end module igrm_stokes_directional
