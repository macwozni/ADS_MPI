! A controlled, solver-independent regression probe for WritePollutionDPGVTI.
program pollution_vti_analytic_probe
   use mpi
   use parallelism, only: MYRANK, InitializeParallelism, Cleanup_Parallelism
   use pollution_dpg_solver, only: PollutionDPGSolution, &
      POLLUTION_DPG_SUCCESS, POLLUTION_DPG_IO_ERROR, POLLUTION_DPG_MPI_ERROR, &
      WritePollutionDPGVTI, CleanupPollutionDPGSolution

   implicit none

   integer(kind=4), parameter :: OUTPUT_RESOLUTION = 4
   type(PollutionDPGSolution) :: solution
   integer(kind=4) :: process_grid(3), ierr, write_ierr, mpi_ierr
   integer(kind=4) :: cleanup_ierr, step
   character(len=480) :: output_prefix
   character(len=512) :: output_path
   character(len=16) :: step_text

   call parse_arguments(process_grid, output_prefix)
   call InitializeParallelism(process_grid(1), process_grid(2), &
                              process_grid(3), ierr)
   if (ierr /= 0) stop 3

   call initialize_analytic_solution(solution)
   ierr = POLLUTION_DPG_SUCCESS
   do step = 0, 2
      call set_analytic_state(solution, step)
      write (step_text, '(I0)') step
      output_path = trim(output_prefix)//'_'//trim(step_text)//'.vti'
      write_ierr = POLLUTION_DPG_IO_ERROR
      if (MYRANK == 0) then
         call WritePollutionDPGVTI(solution, trim(output_path), &
                                   OUTPUT_RESOLUTION, write_ierr)
      end if
      call MPI_Bcast(write_ierr, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_ierr)
      if (mpi_ierr /= MPI_SUCCESS) then
         ierr = POLLUTION_DPG_MPI_ERROR
         exit
      end if
      if (write_ierr /= POLLUTION_DPG_SUCCESS) then
         ierr = write_ierr
         exit
      end if
      if (MYRANK == 0) write (*, '(A)') 'WROTE: '//trim(output_path)
   end do

   call CleanupPollutionDPGSolution(solution)
   call Cleanup_Parallelism(cleanup_ierr)
   if (ierr /= POLLUTION_DPG_SUCCESS .or. cleanup_ierr /= 0) stop 1

contains

   subroutine parse_arguments(grid, prefix)
      integer(kind=4), intent(out) :: grid(3)
      character(len=*), intent(out) :: prefix
      character(len=64) :: argument
      integer(kind=4) :: axis, parse_ierr

      grid = (/1, 1, 1/)
      prefix = 'pollution_analytic'
      if (command_argument_count() == 0) return
      if (command_argument_count() /= 4) then
         write (*, '(A)') 'Usage: pollution_vti_analytic_probe ' // &
            '[procx procy procz output-prefix]'
         stop 2
      end if
      do axis = 1, 3
         call get_command_argument(axis, argument)
         read (argument, *, iostat=parse_ierr) grid(axis)
         if (parse_ierr /= 0 .or. grid(axis) <= 0) then
            write (*, '(A,I0)') 'Invalid process-grid argument ', axis
            stop 2
         end if
      end do
      call get_command_argument(4, prefix)
      if (len_trim(prefix) == 0) then
         write (*, '(A)') 'The output prefix must not be empty'
         stop 2
      end if
   end subroutine parse_arguments

   subroutine initialize_analytic_solution(result)
      type(PollutionDPGSolution), intent(out) :: result

      result%n = (/3, 3, 3/)
      result%p = (/2, 2, 2/)
      result%nelem = (/2, 2, 2/)
      result%domain_length = 4.d0
      allocate (result%Ux(7), result%Uy(7), result%Uz(7))
      result%Ux = (/0.d0, 0.d0, 0.d0, 0.8d0, 4.d0, 4.d0, 4.d0/)
      result%Uy = (/0.d0, 0.d0, 0.d0, 2.5d0, 4.d0, 4.d0, 4.d0/)
      result%Uz = (/0.d0, 0.d0, 0.d0, 1.2d0, 4.d0, 4.d0, 4.d0/)
      allocate (result%coefficients(4, 4, 4))
      result%coefficients = 0.d0
   end subroutine initialize_analytic_solution

   subroutine set_analytic_state(result, time_step)
      type(PollutionDPGSolution), intent(inout) :: result
      integer(kind=4), intent(in) :: time_step
      integer(kind=4) :: ix, iy, iz
      real(kind=8) :: x, y, z

      do iz = 0, result%n(3)
         z = greville(result%Uz, result%p(3), iz)
         do iy = 0, result%n(2)
            y = greville(result%Uy, result%p(2), iy)
            do ix = 0, result%n(1)
               x = greville(result%Ux, result%p(1), ix)
               result%coefficients(ix + 1, iy + 1, iz + 1) = &
                  1.d0 + 2.d0*x + 3.d0*y + 5.d0*z + &
                  11.d0*real(time_step, kind=8)
            end do
         end do
      end do
   end subroutine set_analytic_state

   pure real(kind=8) function greville(knots, degree, index_value) result(x)
      real(kind=8), intent(in) :: knots(:)
      integer(kind=4), intent(in) :: degree, index_value

      x = sum(knots(index_value + 2:index_value + degree + 1))/ &
          real(degree, kind=8)
   end function greville

end program pollution_vti_analytic_probe
