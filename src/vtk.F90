!------------------------------------------------------------------------------
!
! MODULE: vtk
!
! DESCRIPTION:
!> @file vtk.F90
!> @brief Module providing routines for exporting scalar data to VTK XML
!> formats.
!>
!> @details
!> This module groups output procedures used to write numerical results
!> in VTK-compatible XML files for later visualization.
!>
!> The provided functionality includes:
!> - export to image-data format through \ref VtkOutput,
!> - export to structured-grid format through
!>   \ref VtkStructuredGridOutput.
!>
!> The routines serialize scalar fields sampled on regular or structured
!> three-dimensional grids and store them in files that can be processed
!> by standard visualization tools supporting VTK XML formats.
!
!------------------------------------------------------------------------------
module vtk

   implicit none

   integer, parameter, private :: VTK_NO_FREE_UNIT = 1001
   private :: get_free_unit, open_output_file, write_xml_line

contains

!---------------------------------------------------------------------------
!
! DESCRIPTION:
!> @brief Writes a scalar field to a VTK XML image-data file.
!>
!> @details
!> This procedure exports the array \p vals to a file in VTK XML image
!> format with extension `.vti`. The output is interpreted as point data
!> on a regular Cartesian grid whose dimensions are specified by the
!> plotting-parameter object \p params.
!>
!> The routine:
!> - opens an output file named `filename.vti`,
!> - constructs the VTK `WholeExtent` descriptor from the grid
!>   resolutions,
!> - writes the scalar field under the `PointData` section using the
!>   array name `Result`,
!> - closes all XML nodes and the file handle.
!>
!> The coordinate origin and spacing are derived from the sampling bounds
!> and resolution stored in \p params.
!
! Input:
! ------
!> @param[in] filename
!> Base name of the output file, without extension.
!>
!> @param[in] vals
!> Scalar values to be written as VTK point data.
!>
!> @param[in] params
!> Plot-parameter structure defining the grid resolution.
!
! Notes:
! ------
!> @note
!> The file is written in ASCII formatted XML form.
!
!> @note
!> The VTK data type is declared as `Float64`, matching the
!> `real(kind=8)` input data written in ASCII form.
!
!---------------------------------------------------------------------------
subroutine VtkOutput(filename, vals, params)
   use ISO_FORTRAN_ENV, ONLY: ERROR_UNIT
   use plot, ONLY: PlotParams
   implicit none
!> @brief Base name of the output file.
   character(len=*), intent(in) :: filename
!> @brief Plot parameters defining the grid resolution.
   type(PlotParams), intent(in) :: params
!> @brief Scalar field values written to the VTK file.
   real(kind=8), intent(in) :: vals(params%resx, params%resy, params%resz)
   integer :: ierr

   call VtkOutputStatus(filename, vals, params, ierr)
   if (ierr /= 0) then
      write (ERROR_UNIT, '(A,1X,A,1X,A,I0)') &
         'VTK output failed:', trim(filename)//'.vti', 'IOSTAT=', ierr
   end if

end subroutine VtkOutput


!---------------------------------------------------------------------------
!> @brief Status-returning implementation of \ref VtkOutput.
!>
!> @param[out] ierr Zero on success; otherwise the first Fortran I/O status.
!---------------------------------------------------------------------------
subroutine VtkOutputStatus(filename, vals, params, ierr)
   use plot, ONLY: PlotParams
   implicit none
   character(len=*), intent(in) :: filename
   type(PlotParams), intent(in) :: params
   real(kind=8), intent(in) :: vals(params%resx, params%resy, params%resz)
   integer, intent(out) :: ierr
!> @brief Loop counters over the grid directions.
   integer(kind=4) :: ix, iy, iz
!> @brief Temporary buffers for formatted numeric and extent strings.
   character(len=200) :: temp, extent, origin, spacing
!> @brief Physical grid spacing in each coordinate direction.
   real(kind=8) :: hx, hy, hz

!> @brief Output unit number used for file writing.
   integer :: outFile, close_ierr

#ifdef IPRINT
   write (*, *) 'Starting VTK output...'
#endif

   ierr = 0
   call open_output_file(trim(filename)//'.vti', outFile, ierr)
   if (ierr /= 0) return

   ! XML version/root
   call write_xml_line(outFile, '<?xml version="1.0"?>', ierr)
   call write_xml_line(outFile, &
                       '<VTKFile type="ImageData" version="0.1" '// &
                       'byte_order="LittleEndian">', ierr)

   ! Prepare extent (count of parts in each dimension) for later use
   ! Format: "x1 x2 y1 y2 z1 z2"
   write (extent, '("0 ",I0," 0 ",I0," 0 ",I0)') &
      params%resx - 1, params%resy - 1, params%resz - 1
   ! VTK image data needs an invertible index-to-physical transform.  A
   ! singleton extent never advances along its axis, so a positive unit
   ! spacing preserves every point coordinate while keeping FindPoint and
   ! physical-point-to-index conversion well-defined in VTK readers.
   hx = 1.d0
   hy = 1.d0
   hz = 1.d0
   if (params%resx > 1) hx = (params%endx - params%startx)/dble(params%resx - 1)
   if (params%resy > 1) hy = (params%endy - params%starty)/dble(params%resy - 1)
   if (params%resz > 1) hz = (params%endz - params%startz)/dble(params%resz - 1)
   write (origin, '(3(ES25.16E3,1X))') &
      params%startx, params%starty, params%startz
   write (spacing, '(3(ES25.16E3,1X))') hx, hy, hz

   ! Init ImageData structure for whole region
   temp = '  <ImageData WholeExtent="'//trim(extent)
   call write_xml_line(outFile, trim(temp)//'" Origin="'//trim(adjustl(origin))// &
                       '" Spacing="'//trim(adjustl(spacing))//'">', ierr)

   ! Region consists of one piece in one file
   call write_xml_line(outFile, '    <Piece Extent="'//trim(extent)//'">', ierr)
   call write_xml_line(outFile, '      <PointData Scalars="Result">', ierr)
   call write_xml_line(outFile, &
                       '        <DataArray Name="Result" type="Float64" format="ascii">', &
                       ierr)

   ! outFile result values by X, Y and Z axis
#ifdef IPRINT
   write (*, *) 'Printing data'
#endif

image_values: do iz = 1, params%resz
      do iy = 1, params%resy
         do ix = 1, params%resx
            write (temp, '(ES25.16E3)') vals(ix, iy, iz)
            call write_xml_line(outFile, '          '//trim(adjustl(temp)), ierr)
            if (ierr /= 0) exit image_values
         end do
      end do
   end do image_values

   ! Close all XML nodes
   call write_xml_line(outFile, '        </DataArray>', ierr)
   call write_xml_line(outFile, '      </PointData>', ierr)
   call write_xml_line(outFile, '    </Piece>', ierr)
   call write_xml_line(outFile, '  </ImageData>', ierr)
   call write_xml_line(outFile, '</VTKFile>', ierr)

   close (outFile, iostat=close_ierr)
   if (ierr == 0) ierr = close_ierr
#ifdef IPRINT
   if (ierr == 0) write (*, *) 'Done with output.'
#endif

end subroutine VtkOutputStatus

!---------------------------------------------------------------------------
!
! DESCRIPTION:
!> @brief Writes a scalar field and point coordinates to a VTK XML
!> structured-grid file.
!>
!> @details
!> This procedure exports the array \p vals together with the point
!> coordinates \p X, \p Y, and \p Z to a VTK XML structured-grid file
!> with extension `.vts`.
!>
!> The routine:
!> - opens an output file named `filename.vts`,
!> - constructs the VTK `WholeExtent` descriptor from the grid
!>   resolutions,
!> - writes the scalar field under the `PointData` section using the
!>   array name `Result`,
!> - writes the physical coordinates of all grid points under the
!>   `Points` section as a three-component data array,
!> - closes all XML nodes and the file handle.
!>
!> This format is suitable for grids whose topology is Cartesian but
!> whose point coordinates are not necessarily uniformly spaced.
!
! Input:
! ------
!> @param[in] filename
!> Base name of the output file, without extension.
!>
!> @param[in] vals
!> Scalar values to be written as VTK point data.
!>
!> @param[in] X
!> First Cartesian coordinates of the structured-grid points.
!>
!> @param[in] Y
!> Second Cartesian coordinates of the structured-grid points.
!>
!> @param[in] Z
!> Third Cartesian coordinates of the structured-grid points.
!>
!> @param[in] params
!> Plot-parameter structure defining the grid resolution.
!
! Notes:
! ------
!> @note
!> The file is written in ASCII formatted XML form.
!
!> @note
!> Scalar values and point coordinates are declared as `Float64` and are
!> written with sufficient decimal precision for `real(kind=8)` input.
!
!---------------------------------------------------------------------------
subroutine VtkStructuredGridOutput(filename, vals, X, Y, Z, params)
   use ISO_FORTRAN_ENV, ONLY: ERROR_UNIT
   use plot, ONLY: PlotParams
   implicit none
   !> @brief Base name of the output file.
   character(len=*), intent(in) :: filename
   !> @brief Plot parameters defining the grid resolution.
   type(PlotParams), intent(in) :: params
   !> @brief Structured-grid coordinates and scalar values.
   real(kind=8), dimension(params%resx, params%resy, params%resz), &
      intent(in) :: X, Y, Z, vals
   integer :: ierr

   call VtkStructuredGridOutputStatus(filename, vals, X, Y, Z, params, ierr)
   if (ierr /= 0) then
      write (ERROR_UNIT, '(A,1X,A,1X,A,I0)') &
         'VTK output failed:', trim(filename)//'.vts', 'IOSTAT=', ierr
   end if

end subroutine VtkStructuredGridOutput


!---------------------------------------------------------------------------
!> @brief Status-returning implementation of \ref VtkStructuredGridOutput.
!>
!> @param[out] ierr Zero on success; otherwise the first Fortran I/O status.
!---------------------------------------------------------------------------
subroutine VtkStructuredGridOutputStatus(filename, vals, X, Y, Z, params, ierr)
   use plot, ONLY: PlotParams
   implicit none
   character(len=*), intent(in) :: filename
   type(PlotParams), intent(in) :: params
   real(kind=8), dimension(params%resx, params%resy, params%resz), &
      intent(in) :: X, Y, Z, vals
   integer, intent(out) :: ierr
   !> @brief Loop counters over the grid directions.
   integer(kind=4) :: ix, iy, iz
   !> @brief Temporary buffers for formatted numeric and extent strings.
   character(len=200) :: temp, extent

   !> @brief Output unit number used for file writing.
   integer :: outFile, close_ierr

#ifdef IPRINT
   write (*, *) 'Starting VTK output...'
#endif

   ierr = 0
   call open_output_file(trim(filename)//'.vts', outFile, ierr)
   if (ierr /= 0) return

   ! XML version/root
   call write_xml_line(outFile, '<?xml version="1.0"?>', ierr)
   call write_xml_line(outFile, &
                       '<VTKFile type="StructuredGrid" version="0.1" '// &
                       'byte_order="LittleEndian">', ierr)

   ! Prepare extent (count of parts in each dimension) for later use
   ! Rormat: "x1 x2 y1 y2 z1 z2"
   write (extent, '("0 ",I0," 0 ",I0," 0 ",I0)') &
      params%resx - 1, params%resy - 1, params%resz - 1

   ! Initialize the structured grid for the whole region.  Coordinates are
   ! supplied explicitly in the Points element below.
   temp = '  <StructuredGrid WholeExtent="'//trim(extent)
   call write_xml_line(outFile, trim(temp)//'">', ierr)

   ! Region consists of one piece in one file
   call write_xml_line(outFile, '    <Piece Extent="'//trim(extent)//'">', ierr)
   call write_xml_line(outFile, '      <PointData Scalars="Result">', ierr)
   call write_xml_line(outFile, &
                       '        <DataArray Name="Result" type="Float64" format="ascii">', &
                       ierr)

   ! output result values by X, Y and Z axis
#ifdef IPRINT
   write (*, *) 'Printing data'
#endif

structured_values: do iz = 1, params%resz
      do iy = 1, params%resy
         do ix = 1, params%resx
            write (temp, '(ES25.16E3)') vals(ix, iy, iz)
            call write_xml_line(outFile, '          '//trim(adjustl(temp)), ierr)
            if (ierr /= 0) exit structured_values
         end do
      end do
   end do structured_values

   call write_xml_line(outFile, '        </DataArray>', ierr)
   call write_xml_line(outFile, '      </PointData>', ierr)
   call write_xml_line(outFile, '      <Points>', ierr)
   call write_xml_line(outFile, &
                       '        <DataArray type="Float64" NumberOfComponents="3" '// &
                       'format="ascii">', ierr)

   ! outFile result values by X, Y and Z axis
structured_points: do iz = 1, params%resz
      do iy = 1, params%resy
         do ix = 1, params%resx
            write (temp, '(3(ES25.16E3,1X))') &
               X(ix, iy, iz), Y(ix, iy, iz), Z(ix, iy, iz)
            call write_xml_line(outFile, '          '//trim(adjustl(temp)), ierr)
            if (ierr /= 0) exit structured_points
         end do
      end do
   end do structured_points

   call write_xml_line(outFile, '        </DataArray>', ierr)
   call write_xml_line(outFile, '      </Points>', ierr)
   call write_xml_line(outFile, '    </Piece>', ierr)
   call write_xml_line(outFile, '  </StructuredGrid>', ierr)
   call write_xml_line(outFile, '</VTKFile>', ierr)

   close (outFile, iostat=close_ierr)
   if (ierr == 0) ierr = close_ierr
#ifdef IPRINT
   if (ierr == 0) write (*, *) 'Done with output.'
#endif

end subroutine VtkStructuredGridOutputStatus


!---------------------------------------------------------------------------
!> @brief Returns an unused formatted-I/O unit compatible with Fortran 2003.
!---------------------------------------------------------------------------
integer function get_free_unit() result(unit_number)
   implicit none
   integer :: candidate, inquire_ierr
   logical :: opened

   unit_number = -1
   do candidate = 10, 999
      inquire (unit=candidate, opened=opened, iostat=inquire_ierr)
      if (inquire_ierr == 0 .and. .not. opened) then
         unit_number = candidate
         return
      end if
   end do
end function get_free_unit


!---------------------------------------------------------------------------
!> @brief Atomically selects a free unit and opens a replacement output file.
!---------------------------------------------------------------------------
subroutine open_output_file(path, unit_number, ierr)
   implicit none
   character(len=*), intent(in) :: path
   integer, intent(out) :: unit_number, ierr

   ierr = 0
!$OMP CRITICAL(vtk_open_file)
   unit_number = get_free_unit()
   if (unit_number < 0) then
      ierr = VTK_NO_FREE_UNIT
   else
      open (unit=unit_number, file=path, form='formatted', &
            access='sequential', status='replace', action='write', iostat=ierr)
   end if
!$OMP END CRITICAL(vtk_open_file)
end subroutine open_output_file


!---------------------------------------------------------------------------
!> @brief Writes one XML record while retaining the first I/O error status.
!---------------------------------------------------------------------------
subroutine write_xml_line(unit_number, line, ierr)
   implicit none
   integer, intent(in) :: unit_number
   character(len=*), intent(in) :: line
   integer, intent(inout) :: ierr
   integer :: write_ierr

   if (ierr /= 0) return
   write (unit_number, '(A)', iostat=write_ierr) trim(line)
   if (write_ierr /= 0) ierr = write_ierr
end subroutine write_xml_line

end module vtk
