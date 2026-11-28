program solution_output_mpi_probe
   use ISO_FORTRAN_ENV, only: ERROR_UNIT
   use Setup, only: ADS_Setup
   use mpi, only: MPI_COMM_WORLD, MPI_INTEGER, MPI_MAX, MPI_MIN, MPI_SUCCESS, &
                  MPI_Allreduce
   use parallelism, only: MYRANK, MYRANKX, MYRANKY, MYRANKZ, NRPROCX, &
                          NRPROCY, NRPROCZ, Cleanup_Parallelism, &
                          ComputeEndpoints, InitializeParallelism
   use solution_output, only: PrintSolution
   implicit none

   integer(kind=4), parameter :: N_DIRECTIONS = 3
   integer(kind=4), parameter :: STATE_COUNT = 3
   integer(kind=4), parameter :: N_BASIS_MINUS_ONE(N_DIRECTIONS) = (/7, 6, 5/)
   integer(kind=4), parameter :: ITERATIONS(STATE_COUNT) = (/0, 7, 42/)
   character(len=*), parameter :: SUCCESS_MODE = 'success'
   character(len=*), parameter :: FAILURE_MODE = 'write-failure'

   type(ADS_Setup) :: ads
   real(kind=8), allocatable :: part(:, :)
   integer(kind=4) :: process_grid(N_DIRECTIONS)
   integer(kind=4) :: failures, ierr, selected_degree, state
   character(len=32) :: mode

   call read_arguments(process_grid, mode, selected_degree)
   call validate_process_grid(process_grid)
   call InitializeParallelism(process_grid(1), process_grid(2), &
                              process_grid(3), ierr)

   call prepare_space(ads, selected_degree)
   call prepare_local_ownership(ads)
   allocate (part(ads%s(1), ads%s(2)*ads%s(3)))

   failures = 0
   select case (trim(mode))
   case (SUCCESS_MODE)
      do state = 1, STATE_COUNT
         call fill_local_coefficients(ads, state - 1, part)
         call exercise_output(ITERATIONS(state), ads, part, .true., failures)
      end do
   case (FAILURE_MODE)
      call fill_local_coefficients(ads, 0, part)
      call exercise_output(99, ads, part, .false., failures)
   case default
      if (MYRANK == 0) write (ERROR_UNIT, '(A,A)') &
         'unknown solution-output probe mode: ', trim(mode)
      failures = failures + 1
   end select

   if (MYRANK == 0) then
      if (failures == 0) then
         write (*, '(A,A,A,I0,A,I0,A)') 'OK (solution-output ', trim(mode), &
            ' on ', process_grid(1)*process_grid(2)*process_grid(3), &
            ' rank(s), degree ', selected_degree, ')'
      else
         write (ERROR_UNIT, '(A,I0,A,A,A)') 'FAILED (', failures, &
            ' solution-output ', trim(mode), ' checks)'
      end if
   end if

   call Cleanup_Parallelism(ierr)
   if (failures /= 0) stop 1

contains

   subroutine read_arguments(grid, selected_mode, degree)
      integer(kind=4), intent(out) :: grid(N_DIRECTIONS)
      character(len=*), intent(out) :: selected_mode
      integer(kind=4), intent(out) :: degree
      character(len=64) :: argument
      integer :: axis, ios

      if (command_argument_count() < 4 .or. command_argument_count() > 5) then
         write (ERROR_UNIT, '(A)') &
            'usage: solution_output_mpi_probe <procx> <procy> <procz> '// &
            '<success|write-failure> [degree: 1, 2, or 4]'
         stop 2
      end if

      do axis = 1, N_DIRECTIONS
         call get_command_argument(axis, argument)
         read (argument, *, iostat=ios) grid(axis)
         if (ios /= 0) then
            write (ERROR_UNIT, '(A,I0,A,A)') 'invalid process-grid argument ', &
               axis, ': ', trim(argument)
            stop 2
         end if
      end do
      call get_command_argument(4, selected_mode)
      degree = 2
      if (command_argument_count() == 5) then
         call get_command_argument(5, argument)
         read (argument, *, iostat=ios) degree
         if (ios /= 0) then
            write (ERROR_UNIT, '(A,A)') 'invalid spline degree: ', &
               trim(argument)
            stop 2
         end if
      end if
      if (degree /= 1 .and. degree /= 2 .and. degree /= 4) then
         write (ERROR_UNIT, '(A,I0)') &
            'spline degree must be 1, 2, or 4; got ', degree
         stop 2
      end if
   end subroutine read_arguments


   subroutine validate_process_grid(grid)
      integer(kind=4), intent(in) :: grid(N_DIRECTIONS)

      if (any(grid <= 0)) then
         write (ERROR_UNIT, '(A,3(1X,I0))') &
            'process-grid dimensions must be positive:', grid
         stop 2
      end if
      if (any(grid > N_BASIS_MINUS_ONE + 1)) then
         write (ERROR_UNIT, '(A,3(1X,I0),A,3(1X,I0))') &
            'process grid exceeds coefficient extents:', grid, ' extents:', &
            N_BASIS_MINUS_ONE + 1
         stop 2
      end if
   end subroutine validate_process_grid


   subroutine prepare_space(space, degree)
      type(ADS_Setup), intent(out) :: space
      integer(kind=4), intent(in) :: degree
      real(kind=8) :: x_interior(6), y_interior(5), z_interior(4)

      space%n = N_BASIS_MINUS_ONE
      space%p = degree
      space%nelem = space%n - space%p + 1
      space%m = space%n + space%p + 1

      allocate (space%Ux(0:space%m(1)))
      allocate (space%Uy(0:space%m(2)))
      allocate (space%Uz(0:space%m(3)))

      ! Every supported degree uses open, nonuniform knot vectors over the
      ! same unequal shifted domains.  The coefficient extents remain 8x7x6.
      select case (degree)
      case (1)
         x_interior = (/-2.1d0, -1.2d0, -0.1d0, 1.3d0, 2.8d0, 3.5d0/)
         y_interior = (/1.8d0, 3.d0, 4.5d0, 6.8d0, 7.7d0/)
         z_interior = (/-4.4d0, -2.d0, -0.25d0, 1.1d0/)
      case (2)
         x_interior(1:5) = (/-1.7d0, -0.4d0, 0.35d0, 2.1d0, 3.25d0/)
         y_interior(1:4) = (/2.d0, 3.8d0, 6.4d0, 7.1d0/)
         z_interior(1:3) = (/-4.d0, -2.75d0, 0.5d0/)
      case (4)
         x_interior(1:3) = (/-1.4d0, 0.6d0, 2.7d0/)
         y_interior(1:2) = (/3.1d0, 6.9d0/)
         z_interior(1:1) = (/-1.8d0/)
      end select

      call fill_open_knots(space%Ux, degree, -2.5d0, 4.d0, &
         x_interior(1:space%n(1) - degree))
      call fill_open_knots(space%Uy, degree, 1.25d0, 8.75d0, &
         y_interior(1:space%n(2) - degree))
      call fill_open_knots(space%Uz, degree, -5.5d0, 1.75d0, &
         z_interior(1:space%n(3) - degree))
   end subroutine prepare_space


   subroutine fill_open_knots(knots, degree, first, last, interior)
      real(kind=8), intent(out) :: knots(0:)
      integer(kind=4), intent(in) :: degree
      real(kind=8), intent(in) :: first, last, interior(:)
      integer(kind=4) :: last_index

      last_index = ubound(knots, 1)
      knots(0:degree) = first
      knots(degree + 1:last_index - degree - 1) = interior
      knots(last_index - degree:last_index) = last
   end subroutine fill_open_knots


   subroutine prepare_local_ownership(space)
      type(ADS_Setup), intent(inout) :: space
      integer(kind=4) :: axis_rank(N_DIRECTIONS), axis_count(N_DIRECTIONS)
      integer :: axis

      axis_rank = (/MYRANKX, MYRANKY, MYRANKZ/)
      axis_count = (/NRPROCX, NRPROCY, NRPROCZ/)
      do axis = 1, N_DIRECTIONS
         call ComputeEndpoints(axis_rank(axis), axis_count(axis), &
            space%n(axis), space%p(axis), space%nrcpp(axis), &
            space%ibeg(axis), space%iend(axis), space%mine(axis), &
            space%maxe(axis))
      end do
      space%s = space%iend - space%ibeg + 1
   end subroutine prepare_local_ownership


   subroutine fill_local_coefficients(space, state_index, local_part)
      type(ADS_Setup), intent(in) :: space
      integer(kind=4), intent(in) :: state_index
      real(kind=8), intent(out) :: local_part(:, :)
      integer(kind=4) :: gx, gy, gz, lx, ly, lz, column
      real(kind=8) :: x, y, z

      ! A spline of degree at least one reproduces affine functions when its
      ! control coefficients are the affine values at the Greville abscissae.
      ! This constructs the coefficients analytically, independently of the
      ! reconstruction and sampling routines exercised by PrintSolution.
      do gz = space%ibeg(3) - 1, space%iend(3) - 1
         lz = gz - space%ibeg(3) + 2
         z = greville(space%Uz, space%p(3), gz)
         do gy = space%ibeg(2) - 1, space%iend(2) - 1
            ly = gy - space%ibeg(2) + 2
            y = greville(space%Uy, space%p(2), gy)
            column = (lz - 1)*space%s(2) + ly
            do gx = space%ibeg(1) - 1, space%iend(1) - 1
               lx = gx - space%ibeg(1) + 2
               x = greville(space%Ux, space%p(1), gx)
               local_part(lx, column) = affine_field(x, y, z, state_index)
            end do
         end do
      end do
   end subroutine fill_local_coefficients


   real(kind=8) function greville(knots, degree, basis_index) result(value)
      real(kind=8), intent(in) :: knots(0:)
      integer(kind=4), intent(in) :: degree, basis_index

      value = sum(knots(basis_index + 1:basis_index + degree))/dble(degree)
   end function greville


   real(kind=8) function affine_field(x, y, z, state_index) result(value)
      real(kind=8), intent(in) :: x, y, z
      integer(kind=4), intent(in) :: state_index

      value = 1.d0 + 2.d0*x + 3.d0*y + 5.d0*z + &
              11.d0*dble(state_index)
   end function affine_field


   subroutine exercise_output(iteration, space, local_part, expect_success, &
                              failure_count)
      integer(kind=4), intent(in) :: iteration
      type(ADS_Setup), intent(in) :: space
      real(kind=8), intent(in) :: local_part(:, :)
      logical, intent(in) :: expect_success
      integer(kind=4), intent(inout) :: failure_count
      integer(kind=4) :: status, minimum_status, maximum_status
      integer(kind=4) :: local_ok, global_ok, collective_status

      status = -huge(status)
      call PrintSolution(iteration, space, local_part, status)

      call MPI_Allreduce(status, minimum_status, 1, MPI_INTEGER, MPI_MIN, &
                         MPI_COMM_WORLD, collective_status)
      call MPI_Allreduce(status, maximum_status, 1, MPI_INTEGER, MPI_MAX, &
                         MPI_COMM_WORLD, collective_status)

      local_ok = 0
      if (minimum_status == maximum_status) then
         if (expect_success .and. status == MPI_SUCCESS) local_ok = 1
         if (.not. expect_success .and. status /= MPI_SUCCESS) local_ok = 1
      end if
      call MPI_Allreduce(local_ok, global_ok, 1, MPI_INTEGER, MPI_MIN, &
                         MPI_COMM_WORLD, collective_status)
      if (global_ok /= 1) then
         failure_count = failure_count + 1
         if (MYRANK == 0) then
            write (ERROR_UNIT, '(A,I0,A,L1,A,I0,A,I0)') &
               'PrintSolution iteration ', iteration, ' expected success=', &
               expect_success, ' but status range was ', minimum_status, &
               ' through ', maximum_status
         end if
      end if
   end subroutine exercise_output

end program solution_output_mpi_probe
