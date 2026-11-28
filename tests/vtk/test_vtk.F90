program test_vtk
   use plot, only: PlotParams
   use vtk, only: VtkOutput, VtkOutputStatus, VtkStructuredGridOutput, &
                  VtkStructuredGridOutputStatus
   implicit none

   integer(kind=4) :: checks, failures

   checks = 0
   failures = 0

   call test_image_data_order()
   call test_image_data_singleton()
   call test_structured_grid_order()
   call test_extreme_exponents()
   call test_large_extent()
   call test_io_error_status()

   if (failures == 0) then
      write (*, '(A,I0,A)') 'OK (', checks, ' VTK checks)'
   else
      write (*, '(A,I0,A,I0,A)') 'FAILED (', failures, ' of ', checks, &
                                 ' VTK checks)'
      stop 1
   end if

contains

   subroutine test_image_data_order()
      type(PlotParams) :: params
      real(kind=8) :: vals(2, 2, 2)
      character(len=256) :: line, extent, origin, spacing
      integer :: unit, ios, ix, iy, iz, output_ierr
      logical :: matches

      params = PlotParams(1.d0, 3.d0, -2.d0, 2.d0, 4.d0, 10.d0, 2, 2, 2)
      do iz = 1, 2
         do iy = 1, 2
            do ix = 1, 2
               vals(ix, iy, iz) = real(100*iz + 10*iy + ix, kind=8)
            end do
         end do
      end do

      call delete_file('vtk_image.vti')
      call VtkOutput('vtk_image', vals, params)
      call assert_file_exists('VtkOutput appends the .vti extension', &
                              'vtk_image.vti')
      call VtkOutputStatus('vtk_image', vals, params, output_ierr)
      call assert_true('VtkOutputStatus reports a successful image write', &
                       output_ierr == 0)

      unit = 81
      open (unit=unit, file='vtk_image.vti', status='old', action='read', &
            form='formatted')
      matches = .true.
      call expect_line(unit, '<?xml version="1.0"?>', matches)
      call expect_line(unit, '<VTKFile type="ImageData" version="0.1" '// &
                       'byte_order="LittleEndian">', matches)
      write (extent, '("0 ",I0," 0 ",I0," 0 ",I0)') 1, 1, 1
      write (origin, '(3(ES25.16E3,1X))') 1.d0, -2.d0, 4.d0
      write (spacing, '(3(ES25.16E3,1X))') 2.d0, 4.d0, 6.d0
      call expect_line(unit, '  <ImageData WholeExtent="'//trim(extent)// &
                       '" Origin="'//trim(adjustl(origin))//'" Spacing="'// &
                       trim(adjustl(spacing))//'">', matches)
      call expect_line(unit, '    <Piece Extent="'//trim(extent)//'">', matches)
      call expect_line(unit, '      <PointData Scalars="Result">', matches)
      call expect_line(unit, &
                       '        <DataArray Name="Result" type="Float64" format="ascii">', &
                       matches)
      do iz = 1, 2
         do iy = 1, 2
            do ix = 1, 2
               write (line, '(ES25.16E3)') vals(ix, iy, iz)
               call expect_line(unit, '          '//trim(adjustl(line)), matches)
            end do
         end do
      end do
      call expect_line(unit, '        </DataArray>', matches)
      call expect_line(unit, '      </PointData>', matches)
      call expect_line(unit, '    </Piece>', matches)
      call expect_line(unit, '  </ImageData>', matches)
      call expect_line(unit, '</VTKFile>', matches)
      read (unit, '(A)', iostat=ios) line
      matches = matches .and. ios < 0
      close (unit)

      call assert_true('VtkOutput emits exact XML and X-fastest point order', matches)
      call delete_file('vtk_image.vti')
   end subroutine test_image_data_order


   subroutine test_image_data_singleton()
      type(PlotParams) :: params
      real(kind=8) :: vals(1, 1, 1)
      character(len=256) :: line, extent, origin, spacing
      integer :: unit, ios, record
      logical :: matches

      params = PlotParams(-1.d0, 8.d0, 2.d0, 9.d0, 5.d0, 12.d0, 1, 1, 1)
      vals = -3.5d0
      call delete_file('vtk_single.vti')
      call VtkOutput('vtk_single', vals, params)

      write (extent, '("0 ",I0," 0 ",I0," 0 ",I0)') 0, 0, 0
      write (origin, '(3(ES25.16E3,1X))') -1.d0, 2.d0, 5.d0
      write (spacing, '(3(ES25.16E3,1X))') 1.d0, 1.d0, 1.d0
      unit = 82
      open (unit=unit, file='vtk_single.vti', status='old', action='read', &
            form='formatted')
      matches = .true.
      do record = 1, 2
         read (unit, '(A)', iostat=ios) line
         matches = matches .and. ios == 0
      end do
      call expect_line(unit, '  <ImageData WholeExtent="'//trim(extent)// &
                       '" Origin="'//trim(adjustl(origin))//'" Spacing="'// &
                       trim(adjustl(spacing))//'">', matches)
      close (unit)

      call assert_true('VtkOutput represents singleton axes with unit spacing', &
                       matches)
      call delete_file('vtk_single.vti')
   end subroutine test_image_data_singleton


   subroutine test_structured_grid_order()
      type(PlotParams) :: params
      integer, parameter :: nx = 2, ny = 3, nz = 4
      real(kind=8) :: vals(nx, ny, nz)
      real(kind=8) :: x(nx, ny, nz), y(nx, ny, nz), z(nx, ny, nz)
      character(len=256) :: line, extent
      integer :: unit, ios, ix, iy, iz, output_ierr
      logical :: matches

      params = PlotParams(0.d0, 1.d0, 0.d0, 1.d0, 0.d0, 1.d0, nx, ny, nz)
      do iz = 1, nz
         do iy = 1, ny
            do ix = 1, nx
               vals(ix, iy, iz) = real(10000*iz + 100*iy + ix, kind=8) + &
                                   0.1234567890123456d0
               x(ix, iy, iz) = real(ix, kind=8) + 0.1d0*iy + 0.01d0*iz
               y(ix, iy, iz) = real(iy, kind=8) + 0.2d0*iz + 0.02d0*ix
               z(ix, iy, iz) = real(iz, kind=8) + 0.3d0*ix + 0.03d0*iy
            end do
         end do
      end do

      call delete_file('vtk_structured.vts')
      call VtkStructuredGridOutput('vtk_structured', vals, x, y, z, params)
      call assert_file_exists('VtkStructuredGridOutput appends the .vts extension', &
                              'vtk_structured.vts')
      call VtkStructuredGridOutputStatus('vtk_structured', vals, x, y, z, &
                                         params, output_ierr)
      call assert_true('VtkStructuredGridOutputStatus reports a successful write', &
                       output_ierr == 0)

      unit = 83
      open (unit=unit, file='vtk_structured.vts', status='old', &
            action='read', form='formatted')
      matches = .true.
      call expect_line(unit, '<?xml version="1.0"?>', matches)
      call expect_line(unit, '<VTKFile type="StructuredGrid" version="0.1" '// &
                       'byte_order="LittleEndian">', matches)
      write (extent, '("0 ",I0," 0 ",I0," 0 ",I0)') &
         nx - 1, ny - 1, nz - 1
      call expect_line(unit, &
                       '  <StructuredGrid WholeExtent="'//trim(extent)//'">', &
                       matches)
      call expect_line(unit, '    <Piece Extent="'//trim(extent)//'">', matches)
      call expect_line(unit, '      <PointData Scalars="Result">', matches)
      call expect_line(unit, &
                       '        <DataArray Name="Result" type="Float64" format="ascii">', &
                       matches)
      do iz = 1, nz
         do iy = 1, ny
            do ix = 1, nx
               write (line, '(ES25.16E3)') vals(ix, iy, iz)
               call expect_line(unit, '          '//trim(adjustl(line)), matches)
            end do
         end do
      end do
      call expect_line(unit, '        </DataArray>', matches)
      call expect_line(unit, '      </PointData>', matches)
      call expect_line(unit, '      <Points>', matches)
      call expect_line(unit, &
                       '        <DataArray type="Float64" NumberOfComponents="3" '// &
                       'format="ascii">', &
                       matches)
      do iz = 1, nz
         do iy = 1, ny
            do ix = 1, nx
               write (line, '(3(ES25.16E3,1X))') &
                  x(ix, iy, iz), y(ix, iy, iz), z(ix, iy, iz)
               call expect_line(unit, '          '//trim(adjustl(line)), matches)
            end do
         end do
      end do
      call expect_line(unit, '        </DataArray>', matches)
      call expect_line(unit, '      </Points>', matches)
      call expect_line(unit, '    </Piece>', matches)
      call expect_line(unit, '  </StructuredGrid>', matches)
      call expect_line(unit, '</VTKFile>', matches)
      read (unit, '(A)', iostat=ios) line
      matches = matches .and. ios < 0
      close (unit)

      call assert_true('structured VTK data and coordinates use X-fastest order', &
                       matches)
      call delete_file('vtk_structured.vts')
   end subroutine test_structured_grid_order


   subroutine test_extreme_exponents()
      type(PlotParams) :: image_params, structured_params
      real(kind=8) :: image_values(3, 1, 1)
      real(kind=8) :: values(3, 1, 1), x(3, 1, 1)
      real(kind=8) :: y(3, 1, 1), z(3, 1, 1)
      integer :: image_ierr, structured_ierr
      logical :: image_exponents_ok, structured_exponents_ok

      image_params = PlotParams(-1.d100, 1.d100, 1.d-100, 1.d-100, &
                                -huge(1.d0), -huge(1.d0), 3, 1, 1)
      image_values(:, 1, 1) = (/huge(1.d0), tiny(1.d0), -1.d100/)
      call VtkOutputStatus('vtk_extreme', image_values, image_params, image_ierr)
      image_exponents_ok = file_has_exponents('vtk_extreme.vti')

      structured_params = PlotParams(0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, &
                                     3, 1, 1)
      values(:, 1, 1) = (/huge(1.d0), tiny(1.d0), -1.d100/)
      x(:, 1, 1) = (/huge(1.d0), tiny(1.d0), -1.d100/)
      y(:, 1, 1) = (/-huge(1.d0), -1.d-100, 1.d100/)
      z(:, 1, 1) = (/1.d100, -1.d100, tiny(1.d0)/)
      call VtkStructuredGridOutputStatus('vtk_extreme', values, x, y, z, &
                                         structured_params, structured_ierr)
      structured_exponents_ok = file_has_exponents('vtk_extreme.vts')

      call assert_true('three-digit exponents retain E in VTI values and geometry', &
         image_ierr == 0 .and. image_exponents_ok)
      call assert_true('three-digit exponents retain E in VTS values and points', &
         structured_ierr == 0 .and. structured_exponents_ok)
      call delete_file('vtk_extreme.vti')
      call delete_file('vtk_extreme.vts')
   end subroutine test_extreme_exponents


   subroutine test_large_extent()
      integer, parameter :: nx = 100001
      type(PlotParams) :: params
      real(kind=8), allocatable :: vals(:, :, :), x(:, :, :), y(:, :, :), z(:, :, :)
      integer :: image_ierr, structured_ierr
      logical :: image_extent_ok, structured_extent_ok

      allocate (vals(nx, 1, 1), x(nx, 1, 1), y(nx, 1, 1), z(nx, 1, 1))
      vals = 7.d0
      x = 0.d0
      y = 0.d0
      z = 0.d0
      params = PlotParams(0.d0, 1.d0, 0.d0, 0.d0, 0.d0, 0.d0, nx, 1, 1)

      call VtkOutputStatus('vtk_large_extent', vals, params, image_ierr)
      image_extent_ok = file_contains( &
         'vtk_large_extent.vti', 'WholeExtent="0 100000 0 0 0 0"')
      call VtkStructuredGridOutputStatus('vtk_large_extent', vals, x, y, z, &
                                         params, structured_ierr)
      structured_extent_ok = file_contains( &
         'vtk_large_extent.vts', 'WholeExtent="0 100000 0 0 0 0"')

      call assert_true('VTI extent supports more than five decimal digits', &
         image_ierr == 0 .and. image_extent_ok)
      call assert_true('VTS extent supports more than five decimal digits', &
         structured_ierr == 0 .and. structured_extent_ok)
      call delete_file('vtk_large_extent.vti')
      call delete_file('vtk_large_extent.vts')
      deallocate (vals, x, y, z)
   end subroutine test_large_extent


   subroutine test_io_error_status()
      type(PlotParams) :: params
      real(kind=8) :: vals(1, 1, 1), x(1, 1, 1), y(1, 1, 1), z(1, 1, 1)
      integer :: image_ierr, structured_ierr

      params = PlotParams(0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 1, 1, 1)
      vals = 1.d0
      x = 0.d0
      y = 0.d0
      z = 0.d0

      ! A regular source file cannot be used as a parent directory, so both
      ! OPEN statements fail deterministically without creating an artifact.
      call VtkOutputStatus('test_vtk.F90/vtk_io_failure', vals, params, &
                           image_ierr)
      call VtkStructuredGridOutputStatus('test_vtk.F90/vtk_io_failure', &
                                         vals, x, y, z, params, structured_ierr)

      call assert_true('status APIs report output-file open failures', &
                       image_ierr /= 0 .and. structured_ierr /= 0)
   end subroutine test_io_error_status


   function file_has_exponents(filename) result(matches)
      character(len=*), intent(in) :: filename
      logical :: matches, has_positive_100, has_negative_100
      logical :: has_positive_308, has_negative_308
      character(len=512) :: line
      integer :: unit, ios

      has_positive_100 = .false.
      has_negative_100 = .false.
      has_positive_308 = .false.
      has_negative_308 = .false.
      unit = 87
      open (unit=unit, file=filename, status='old', action='read', iostat=ios)
      if (ios /= 0) then
         matches = .false.
         return
      end if
      do
         read (unit, '(A)', iostat=ios) line
         if (ios /= 0) exit
         has_positive_100 = has_positive_100 .or. index(line, 'E+100') > 0
         has_negative_100 = has_negative_100 .or. index(line, 'E-100') > 0
         has_positive_308 = has_positive_308 .or. index(line, 'E+308') > 0
         has_negative_308 = has_negative_308 .or. index(line, 'E-308') > 0
      end do
      close (unit)
      matches = has_positive_100 .and. has_negative_100 .and. &
                has_positive_308 .and. has_negative_308
   end function file_has_exponents


   function file_contains(filename, fragment) result(found)
      character(len=*), intent(in) :: filename, fragment
      logical :: found
      character(len=512) :: line
      integer :: unit, ios

      found = .false.
      unit = 88
      open (unit=unit, file=filename, status='old', action='read', iostat=ios)
      if (ios /= 0) return
      do
         read (unit, '(A)', iostat=ios) line
         if (ios /= 0) exit
         if (index(line, fragment) > 0) then
            found = .true.
            exit
         end if
      end do
      close (unit)
   end function file_contains


   subroutine expect_line(unit, expected, matches)
      integer, intent(in) :: unit
      character(len=*), intent(in) :: expected
      logical, intent(inout) :: matches
      character(len=512) :: actual
      integer :: ios

      read (unit, '(A)', iostat=ios) actual
      matches = matches .and. ios == 0 .and. trim(actual) == trim(expected)
   end subroutine expect_line


   subroutine assert_file_exists(label, filename)
      character(len=*), intent(in) :: label, filename
      logical :: exists

      inquire (file=filename, exist=exists)
      call assert_true(label, exists)
   end subroutine assert_file_exists


   subroutine assert_true(label, condition)
      character(len=*), intent(in) :: label
      logical, intent(in) :: condition

      checks = checks + 1
      if (condition) then
         write (*, '(A)') 'PASS '//trim(label)
      else
         failures = failures + 1
         write (*, '(A)') 'FAIL '//trim(label)
      end if
   end subroutine assert_true


   subroutine delete_file(filename)
      character(len=*), intent(in) :: filename
      logical :: exists
      integer :: unit, ios

      inquire (file=filename, exist=exists)
      if (.not. exists) return
      unit = 89
      open (unit=unit, file=filename, status='old', iostat=ios)
      if (ios == 0) close (unit, status='delete')
   end subroutine delete_file

end program test_vtk
