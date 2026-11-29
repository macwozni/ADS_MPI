!------------------------------------------------------------------------------
!> @file main.F90
!> @brief Transient three-dimensional igrm_eirksson driver.
!------------------------------------------------------------------------------
program main

   use, intrinsic :: iso_fortran_env, only: error_unit
   use ADSS, only: Cleanup_ADS, Cleanup_data, Initialize_igrm, PrintSolution
   use communicators, only: Cleanup_Communicators, CreateCommunicators
   use eriksson_diagnostics, only: EnvironmentFlag, ReportParallelActivity, &
                                   ReportSolutionDiagnostics
   use input_data, only: BETA, EPSILON_VALUE, InitializeParameters, &
                         SetExactTime, SetSourceTime, c_test, c_trial, dt, &
                         exact_solution, nelem, p_test, p_trial, procx, &
                         procy, procz, selected_time_scheme, steps, time_scheme
   use parallelism, only: AbortOnError, Cleanup_Parallelism, &
                          InitializeParallelism, MYRANK, NRPROC
   use RHS_fun, only: ConfigureForcingInstrumentation, &
                      ResetForcingInstrumentation
   use Setup, only: ADS_compute_data, ADS_Setup
   use time_scheme, only: TimeScheme3D, ValidateSpaces
   use transient_scheme, only: AdvanceErikssonStep, &
                               ConfigureErikssonTimeScheme, &
                               ForcingEvaluationTime, SchemeDescription
   use utils, only: NormL2

   implicit none

   type(ADS_Setup) :: ads_test, ads_trial
   type(ADS_compute_data) :: ads_data
   type(TimeScheme3D) :: scheme
   real(kind=8), allocatable :: initial_solution(:, :)
   real(kind=8) :: boundary_maximum, current_time, exact_norm
   real(kind=8) :: l2_error, l2_solution, maximum_scaled_residual
   real(kind=8) :: relative_error, source_evaluation_time
   integer(kind=4) :: cleanup_ierr, ierr, step
   logical :: allow_blocked_dirichlet, diagnostics_enabled, write_vtk

   call InitializeParameters
   diagnostics_enabled = &
      EnvironmentFlag('ADS_ERIKSSON_DIAGNOSTICS', .false.)
   write_vtk = EnvironmentFlag('ADS_ERIKSSON_WRITE_VTK', .true.)
   allow_blocked_dirichlet = &
      EnvironmentFlag('ADS_ERIKSSON_ALLOW_BLOCKED_DIRICHLET', .false.)

   call InitializeParallelism(procx, procy, procz, ierr)
   call AbortOnError(ierr, 'parallel initialization')
   call CreateCommunicators(ierr)
   call AbortOnError(ierr, 'directional communicator initialization')

   call Initialize_igrm(nelem, p_test, c_test, p_trial, c_trial, &
                        ads_test, ads_trial, ads_data, ierr)
   call AbortOnError(ierr, 'iGRM space initialization')
   call ValidateSpaces(ads_test, ads_trial)

   ads_test%tau = dt
   ads_trial%tau = dt
   call ConfigureErikssonTimeScheme(selected_time_scheme, dt, scheme)
   call ConfigureForcingInstrumentation(diagnostics_enabled)

   allocate (initial_solution(ads_trial%s(1), &
                              ads_trial%s(2)*ads_trial%s(3)))
   initial_solution = 0.d0
   ads_data%t = 0.d0

   if (MYRANK == 0) then
      write (*, '(A)') 'igrm_eirksson transient 3D'
      write (*, '(A,1X,A)') 'scheme:', trim(time_scheme)
      write (*, '(A,1X,A)') 'actual method:', &
         trim(SchemeDescription(selected_time_scheme))
      write (*, '(A,1X,ES24.16)') 'epsilon:', EPSILON_VALUE
      write (*, '(A,1X,3(ES24.16,1X))') 'beta:', BETA
      write (*, '(A,1X,I0)') 'full steps:', steps
      write (*, '(A,1X,ES24.16)') 'dt:', dt
      write (*, '(A,1X,I0)') 'MPI ranks:', NRPROC
      write (*, '(A,1X,3(I0,1X))') 'ERIKSSON_NELEM', nelem
      write (*, '(A,1X,3(I0,1X))') 'ERIKSSON_TEST_DEGREE', p_test
      write (*, '(A,1X,3(I0,1X))') 'ERIKSSON_TEST_CONTINUITY', c_test
      write (*, '(A,1X,3(I0,1X))') 'ERIKSSON_TRIAL_DEGREE', p_trial
      write (*, '(A,1X,3(I0,1X))') 'ERIKSSON_TRIAL_CONTINUITY', c_trial
      write (*, '(A,1X,3(I0,1X))') &
         'ERIKSSON_PROCESS_GRID', procx, procy, procz
      write (*, '(A)') &
         'Dirichlet enforcement: BLOCKED - public directional engine has no boundary API'
   end if

   current_time = 0.d0
   call SetExactTime(current_time)
   call NormL2(ads_trial, initial_solution, l2_solution)
   call NormL2(ads_trial, initial_solution, l2_error, exact_solution)
   call ReportErrors(0, current_time, l2_solution, l2_error)
   if (write_vtk) then
      call PrintSolution(0, ads_trial, initial_solution, ierr)
      call AbortOnError(ierr, 'initial VTK output')
   end if
   if (diagnostics_enabled) then
      call ReportSolutionDiagnostics(0, current_time, ads_trial, &
                                     initial_solution, boundary_maximum, ierr)
      call AbortOnError(ierr, 'initial diagnostics')
   end if

   do step = 1, steps
      ads_data%t = current_time
      source_evaluation_time = ForcingEvaluationTime( &
         selected_time_scheme, current_time, dt)
      call SetSourceTime(source_evaluation_time)
      call ResetForcingInstrumentation

      call AdvanceErikssonStep(scheme, step, ads_test, ads_trial, ads_data, &
                               ierr, maximum_scaled_residual)
      call AbortOnError(ierr, 'iGRM transient full step')

      current_time = real(step, kind=8)*dt
      ads_data%t = current_time
      call SetExactTime(current_time)
      call NormL2(ads_trial, ads_data%FF, l2_solution)
      call NormL2(ads_trial, ads_data%FF, l2_error, exact_solution)
      call ReportErrors(step, current_time, l2_solution, l2_error)
      if (MYRANK == 0) then
         write (*, '(A,1X,I0,1X,ES25.16E3)') &
            'ERIKSSON_SOURCE_TIME', step, source_evaluation_time
         write (*, '(A,1X,I0,1X,ES25.16E3)') &
            'ERIKSSON_MUMPS_SCALED_RESIDUAL', step, &
            maximum_scaled_residual
      end if

      if (write_vtk) then
         call PrintSolution(step, ads_trial, ads_data%FF, ierr)
         call AbortOnError(ierr, 'transient VTK output')
      end if
      if (diagnostics_enabled) then
         call ReportParallelActivity(step, ierr)
         call AbortOnError(ierr, 'parallel activity diagnostics')
         call ReportSolutionDiagnostics(step, current_time, ads_trial, &
                                        ads_data%FF, boundary_maximum, ierr)
         call AbortOnError(ierr, 'solution diagnostics')
      end if
   end do

   if (MYRANK == 0) then
      write (*, '(A,1X,I0)') 'ERIKSSON_COMPLETED_STEPS', steps
      write (*, '(A,1X,ES25.16E3)') 'ERIKSSON_FINAL_TIME', current_time
      write (*, '(A)') 'ERIKSSON_CONTRACT_STATUS BLOCKED_DIRICHLET_API'
      write (*, '(A,1X,I0)') &
         'ERIKSSON_BLOCKED_DIRICHLET_ACKNOWLEDGED', &
         merge(1, 0, allow_blocked_dirichlet)
   end if

   if (allocated(initial_solution)) deallocate (initial_solution)
   ierr = 0
   call Cleanup_ADS(ads_test, cleanup_ierr)
   call AccumulateCleanupError(cleanup_ierr, ierr)
   call Cleanup_ADS(ads_trial, cleanup_ierr)
   call AccumulateCleanupError(cleanup_ierr, ierr)
   call Cleanup_data(ads_data, cleanup_ierr)
   call AccumulateCleanupError(cleanup_ierr, ierr)
   call Cleanup_Communicators(cleanup_ierr)
   call AccumulateCleanupError(cleanup_ierr, ierr)
   call Cleanup_Parallelism(cleanup_ierr)
   call AccumulateCleanupError(cleanup_ierr, ierr)
   if (ierr /= 0) then
      write (error_unit, '(A,I0)') 'igrm_eirksson cleanup failed, status=', ierr
      stop 6
   end if
   if (.not. allow_blocked_dirichlet) stop 2

contains

subroutine ReportErrors(step_number, physical_time, solution_norm, error_norm)
   implicit none

   integer(kind=4), intent(in) :: step_number
   real(kind=8), intent(in) :: physical_time, solution_norm, error_norm
   real(kind=8) :: amplitude, integer_time, zero_time_tolerance

   integer_time = anint(physical_time)
   zero_time_tolerance = 128.d0*epsilon(1.d0)* &
                         max(1.d0, abs(physical_time))
   if (abs(physical_time - integer_time) <= zero_time_tolerance) then
      amplitude = 0.d0
   else
      amplitude = sin(acos(-1.d0)*physical_time)
   end if
   exact_norm = abs(amplitude)/sqrt(8.d0)
   if (exact_norm > 0.d0) then
      relative_error = error_norm/exact_norm
   else if (error_norm <= 64.d0*epsilon(1.d0)) then
      relative_error = 0.d0
   else
      relative_error = huge(0.d0)
   end if

   if (MYRANK == 0) then
      write (*, '(A,1X,I0,1X,ES25.16E3)') &
         'ERIKSSON_TIME', step_number, physical_time
      write (*, '(A,1X,I0,1X,ES25.16E3)') &
         'ERIKSSON_SOLUTION_L2', step_number, solution_norm
      write (*, '(A,1X,I0,1X,ES25.16E3)') &
         'ERIKSSON_EXACT_L2', step_number, exact_norm
      write (*, '(A,1X,I0,1X,ES25.16E3)') &
         'ERIKSSON_ERROR_L2', step_number, error_norm
      write (*, '(A,1X,I0,1X,ES25.16E3)') &
         'ERIKSSON_RELATIVE_ERROR_L2', step_number, relative_error
   end if

end subroutine ReportErrors

subroutine AccumulateCleanupError(candidate, aggregate)
   implicit none

   integer(kind=4), intent(in) :: candidate
   integer(kind=4), intent(inout) :: aggregate

   if (aggregate == 0 .and. candidate /= 0) aggregate = candidate

end subroutine AccumulateCleanupError

end program main
