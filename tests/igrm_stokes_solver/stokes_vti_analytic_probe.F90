! A controlled, solver-independent regression probe for WriteIGRMStokesVTI.
program stokes_vti_analytic_probe
   use parallelism, only: MYRANK, InitializeParallelism, Cleanup_Parallelism
   use igrm_stokes_solver, only: IGRMStokesSolution, IGRM_STOKES_SUCCESS, &
      WriteIGRMStokesVTI, CleanupIGRMStokesSolution

   implicit none

   type(IGRMStokesSolution) :: solution
   integer(kind=4) :: process_grid(3), ierr, cleanup_ierr
   character(len=512) :: output_path

   call parse_arguments(process_grid, output_path)
   call InitializeParallelism(process_grid(1), process_grid(2), &
                              process_grid(3), ierr)
   if (ierr /= 0) stop 3

   call initialize_analytic_solution(solution)
   call WriteIGRMStokesVTI(solution, trim(output_path), ierr)
   call CleanupIGRMStokesSolution(solution)

   if (MYRANK == 0 .and. ierr == IGRM_STOKES_SUCCESS) then
      write (*, '(A)') 'WROTE: '//trim(output_path)
   end if

   call Cleanup_Parallelism(cleanup_ierr)
   if (ierr /= IGRM_STOKES_SUCCESS .or. cleanup_ierr /= 0) stop 1

contains

   subroutine parse_arguments(grid, path)
      integer(kind=4), intent(out) :: grid(3)
      character(len=*), intent(out) :: path
      character(len=64) :: argument
      integer(kind=4) :: axis, parse_ierr

      grid = (/1, 1, 1/)
      path = 'stokes_analytic.vti'
      if (command_argument_count() == 0) return
      if (command_argument_count() /= 4) then
         write (*, '(A)') 'Usage: stokes_vti_analytic_probe ' // &
            '[procx procy procz output.vti]'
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
      call get_command_argument(4, path)
      if (len_trim(path) == 0) then
         write (*, '(A)') 'The output path must not be empty'
         stop 2
      end if
   end subroutine parse_arguments

   subroutine initialize_analytic_solution(result)
      type(IGRMStokesSolution), intent(out) :: result
      integer(kind=4) :: ix, iy, iz, coefficient
      real(kind=8) :: x, y, z

      result%n = (/3, 3, 3/)
      result%p = (/2, 2, 2/)
      result%nelem = (/2, 2, 2/)
      allocate (result%Ux(7), result%Uy(7), result%Uz(7))
      result%Ux = (/0.d0, 0.d0, 0.d0, 0.3d0, 1.d0, 1.d0, 1.d0/)
      result%Uy = (/0.d0, 0.d0, 0.d0, 0.6d0, 1.d0, 1.d0, 1.d0/)
      result%Uz = (/0.d0, 0.d0, 0.d0, 0.4d0, 1.d0, 1.d0, 1.d0/)
      allocate (result%coefficients(64, 4))

      do iz = 0, result%n(3)
         z = greville(result%Uz, result%p(3), iz)
         do iy = 0, result%n(2)
            y = greville(result%Uy, result%p(2), iy)
            do ix = 0, result%n(1)
               x = greville(result%Ux, result%p(1), ix)
               coefficient = ix + 1 + (result%n(1) + 1)* &
                  (iy + (result%n(2) + 1)*iz)
               result%coefficients(coefficient, 1) = x + 2.d0*y
               result%coefficients(coefficient, 2) = 3.d0*y - z
               result%coefficients(coefficient, 3) = 5.d0*z + 7.d0*x
               result%coefficients(coefficient, 4) = &
                  11.d0 + x - 2.d0*y + 3.d0*z
            end do
         end do
      end do
   end subroutine initialize_analytic_solution

   pure real(kind=8) function greville(knots, degree, index_value) result(x)
      real(kind=8), intent(in) :: knots(:)
      integer(kind=4), intent(in) :: degree, index_value

      x = sum(knots(index_value + 2:index_value + degree + 1))/ &
          real(degree, kind=8)
   end function greville

end program stokes_vti_analytic_probe
