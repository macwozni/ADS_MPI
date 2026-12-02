!-----------------------------------------------------------------------------
!> Public transient 3D iGRM Stokes projection driver.
!-----------------------------------------------------------------------------
program main

   use communicators, only: Cleanup_Communicators, CreateCommunicators
   use igrm_stokes_projection_solver, only: AdvanceStokesProjection, &
      CleanupStokesProjection, ComputeStokesProjectionDiagnostics, &
      InitializeStokesProjection, ReportStokesParallelActivity, &
      ReportStokesProjectionDiagnostics, StokesProjectionDiagnostics, &
      WriteStokesCoefficientDump, WriteStokesProjectionVTI
   use input_data, only: c_test, c_trial, dt, InitializeParameters, nelem, &
      procx, procy, procz, p_test, p_trial, steps, time_scheme
   use parallelism, only: AbortOnError, Cleanup_Parallelism, &
      InitializeParallelism, MYRANK, NRPROC
   use, intrinsic :: iso_fortran_env, only: error_unit

   implicit none

   type(StokesProjectionDiagnostics) :: diagnostics
   integer(kind=4) :: ierr, cleanup_ierr, step
   character(len=512) :: dump_path
   integer(kind=4) :: dump_length, dump_status
   logical :: was_root, write_vtk

   call InitializeParameters
   call InitializeParallelism(procx, procy, procz, ierr)
   call AbortOnError(ierr, 'parallel initialization')
   was_root = (MYRANK == 0)
   call CreateCommunicators(ierr)
   call AbortOnError(ierr, 'directional communicator initialization')

   call InitializeStokesProjection(nelem, p_test, c_test, p_trial, c_trial, &
                                   dt, ierr)
   call AbortOnError(ierr, 'Stokes projection initialization')

   if (was_root) then
      write (*, '(A)') 'igrm_stokes transient 3D'
      write (*, '(A,1X,A)') 'STOKES_ALGORITHM', &
         'stokes_projection exact-product CN extension'
      write (*, '(A,1X,A)') 'STOKES_SCHEME', trim(time_scheme)
      write (*, '(A,1X,I0)') 'STOKES_MPI_RANKS', NRPROC
      write (*, '(A,1X,3(I0,1X))') 'STOKES_PROCESS_GRID', procx, procy, procz
      write (*, '(A,1X,3(I0,1X))') 'STOKES_NELEM', nelem
      write (*, '(A,1X,3(I0,1X))') 'STOKES_TEST_DEGREE', p_test
      write (*, '(A,1X,3(I0,1X))') 'STOKES_TEST_CONTINUITY', c_test
      write (*, '(A,1X,3(I0,1X))') 'STOKES_TRIAL_DEGREE', p_trial
      write (*, '(A,1X,3(I0,1X))') 'STOKES_TRIAL_CONTINUITY', c_trial
      write (*, '(A,1X,I0)') 'STOKES_REQUESTED_STEPS', steps
      write (*, '(A,1X,ES25.16E3)') 'STOKES_DT', dt
      write (*, '(A)') 'STOKES_MUMPS_MODE local-wrapper MPI_COMM_SELF'
      write (*, '(A)') &
         'STOKES_MUMPS_LIBRARY_TARGET sequential link-fix-deferred'
   end if

   call ComputeStokesProjectionDiagnostics(diagnostics, ierr)
   call AbortOnError(ierr, 'initial Stokes diagnostics')
   call ReportStokesProjectionDiagnostics(0, diagnostics)

   do step = 1, steps
      call AdvanceStokesProjection(step, diagnostics, ierr)
      call AbortOnError(ierr, 'Stokes projection full step')
      call ReportStokesProjectionDiagnostics(step, diagnostics)
   end do

   call ReportStokesParallelActivity(ierr)
   call AbortOnError(ierr, 'Stokes parallel activity diagnostics')

   dump_path = ''
   call get_environment_variable('ADS_STOKES_DUMP', dump_path, &
                                 length=dump_length, status=dump_status)
   if (dump_status == 0 .and. dump_length > 0) then
      call WriteStokesCoefficientDump(dump_path(1:dump_length), ierr)
      call AbortOnError(ierr, 'Stokes coefficient dump')
   end if

   write_vtk = EnvironmentFlag('ADS_STOKES_WRITE_VTK', .false.)
   if (write_vtk) then
      call WriteStokesProjectionVTI('igrm_stokes_transient.vti', ierr)
      call AbortOnError(ierr, 'Stokes vector/pressure VTK output')
   end if

   if (was_root) then
      write (*, '(A,1X,I0)') 'STOKES_COMPLETED_STEPS', steps
      write (*, '(A,1X,ES25.16E3)') 'STOKES_FINAL_VELOCITY_TIME', &
         real(steps, kind=8)*dt
      write (*, '(A,1X,ES25.16E3)') 'STOKES_FINAL_PRESSURE_TIME', &
         (real(steps, kind=8) - 0.5d0)*dt
   end if

   call CleanupStokesProjection(ierr)
   call Cleanup_Communicators(cleanup_ierr)
   if (ierr == 0 .and. cleanup_ierr /= 0) ierr = cleanup_ierr
   call Cleanup_Parallelism(cleanup_ierr)
   if (ierr == 0 .and. cleanup_ierr /= 0) ierr = cleanup_ierr
   if (ierr /= 0) then
      write (error_unit, '(A,I0)') 'igrm_stokes cleanup failed, status=', ierr
      stop 6
   end if
   if (was_root) write (*, '(A)') 'STOKES_STATUS PASS'

contains

logical function EnvironmentFlag(name, default_value) result(enabled)
   implicit none
   character(len=*), intent(in) :: name
   logical, intent(in) :: default_value
   character(len=32) :: value
   integer(kind=4) :: length, status

   enabled = default_value
   value = ''
   call get_environment_variable(name, value, length=length, status=status)
   if (status /= 0 .or. length <= 0) return
   select case (value(1:length))
   case ('1', 'true', 'TRUE', 'yes', 'YES', 'on', 'ON')
      enabled = .true.
   case ('0', 'false', 'FALSE', 'no', 'NO', 'off', 'OFF')
      enabled = .false.
   end select

end function EnvironmentFlag

end program main
