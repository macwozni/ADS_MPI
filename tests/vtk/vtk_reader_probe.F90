! Generates deterministic VTI/VTS files for validation with a real VTK reader.
program vtk_reader_probe
   use plot, only: PlotParams
   use vtk, only: VtkOutputStatus, VtkStructuredGridOutputStatus
   implicit none

   type(PlotParams) :: params
   real(kind=8) :: regular(3, 2, 4)
   real(kind=8) :: singleton_x(1, 3, 4)
   real(kind=8) :: singleton_y(3, 1, 4)
   real(kind=8) :: singleton_z(3, 4, 1)
   real(kind=8) :: singleton_all(1, 1, 1)
   real(kind=8) :: structured(3, 2, 4)
   real(kind=8) :: x(3, 2, 4), y(3, 2, 4), z(3, 2, 4)
   integer :: ierr

   params = PlotParams(-2.d0, 3.d0, 1.d0, 4.d0, -1.d0, 2.d0, 3, 2, 4)
   call fill_image_values(regular, params)
   call VtkOutputStatus('reader_image', regular, params, ierr)
   call require_success('reader_image.vti', ierr)

   params = PlotParams(-2.5d0, 8.5d0, 1.25d0, 2.25d0, -5.5d0, 0.5d0, &
                       1, 3, 4)
   call fill_image_values(singleton_x, params)
   call VtkOutputStatus('reader_singleton_x', singleton_x, params, ierr)
   call require_success('reader_singleton_x.vti', ierr)

   params = PlotParams(-4.5d0, -1.d0, 2.75d0, 12.d0, -3.d0, 1.5d0, &
                       3, 1, 4)
   call fill_image_values(singleton_y, params)
   call VtkOutputStatus('reader_singleton_y', singleton_y, params, ierr)
   call require_success('reader_singleton_y.vti', ierr)

   params = PlotParams(0.5d0, 5.5d0, -7.25d0, -5.75d0, 9.d0, -9.d0, &
                       3, 4, 1)
   call fill_image_values(singleton_z, params)
   call VtkOutputStatus('reader_singleton_z', singleton_z, params, ierr)
   call require_success('reader_singleton_z.vti', ierr)

   params = PlotParams(-3.d0, 7.d0, 2.d0, 11.d0, 5.d0, 13.d0, 1, 1, 1)
   call fill_image_values(singleton_all, params)
   call VtkOutputStatus('reader_singleton_all', singleton_all, params, ierr)
   call require_success('reader_singleton_all.vti', ierr)

   call fill_structured_values(structured, x, y, z)
   params = PlotParams(0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 3, 2, 4)
   call VtkStructuredGridOutputStatus('reader_structured', structured, x, y, z, &
                                      params, ierr)
   call require_success('reader_structured.vts', ierr)

contains

   subroutine fill_image_values(values, image_params)
      real(kind=8), intent(out) :: values(:, :, :)
      type(PlotParams), intent(in) :: image_params
      real(kind=8) :: px, py, pz
      integer :: ix, iy, iz

      do iz = 1, size(values, 3)
         pz = axis_coordinate(image_params%startz, image_params%endz, &
                              size(values, 3), iz)
         do iy = 1, size(values, 2)
            py = axis_coordinate(image_params%starty, image_params%endy, &
                                 size(values, 2), iy)
            do ix = 1, size(values, 1)
               px = axis_coordinate(image_params%startx, image_params%endx, &
                                    size(values, 1), ix)
               values(ix, iy, iz) = controlled_value(px, py, pz)
            end do
         end do
      end do
   end subroutine fill_image_values


   subroutine fill_structured_values(values, x_values, y_values, z_values)
      real(kind=8), intent(out) :: values(3, 2, 4)
      real(kind=8), intent(out) :: x_values(3, 2, 4)
      real(kind=8), intent(out) :: y_values(3, 2, 4)
      real(kind=8), intent(out) :: z_values(3, 2, 4)
      real(kind=8), parameter :: z_axis(4) = (/-1.d0, -0.75d0, 0.5d0, 2.d0/)
      integer :: ix, iy, iz

      do iz = 1, 4
         do iy = 1, 2
            do ix = 1, 3
               x_values(ix, iy, iz) = -2.d0 + 1.4d0*dble(ix - 1) + &
                                       0.05d0*dble(iy - 1)
               y_values(ix, iy, iz) = 1.d0 + 0.6d0*dble(iy - 1)**2 + &
                                       0.02d0*dble(iz - 1)
               z_values(ix, iy, iz) = z_axis(iz) + 0.03d0*dble(ix - 1)
               values(ix, iy, iz) = controlled_value(x_values(ix, iy, iz), &
                                                      y_values(ix, iy, iz), &
                                                      z_values(ix, iy, iz))
            end do
         end do
      end do
   end subroutine fill_structured_values


   real(kind=8) function axis_coordinate(first, last, count, index_value) &
      result(value)
      real(kind=8), intent(in) :: first, last
      integer, intent(in) :: count, index_value

      value = first
      if (count > 1) then
         value = first + dble(index_value - 1)*(last - first)/dble(count - 1)
      end if
   end function axis_coordinate


   real(kind=8) function controlled_value(px, py, pz) result(value)
      real(kind=8), intent(in) :: px, py, pz

      value = 17.d0 + 2.d0*px - 3.d0*py + 5.d0*pz
   end function controlled_value


   subroutine require_success(path, status)
      character(len=*), intent(in) :: path
      integer, intent(in) :: status

      if (status /= 0) then
         write (*, '(A,1X,A,1X,I0)') 'FAIL write', trim(path), status
         stop 1
      end if
   end subroutine require_success

end program vtk_reader_probe
