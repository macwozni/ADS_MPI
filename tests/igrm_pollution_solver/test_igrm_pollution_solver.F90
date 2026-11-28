module igrm_pollution_solver_test_data

   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use omp_lib, only: omp_get_thread_num

   implicit none
   private

   real(kind=8), parameter, public :: POLLUTION_CENTER(3) = &
      (/3000.d0, 2000.d0, 2000.d0/)
   real(kind=8), parameter, public :: POLLUTION_RADIUS = 25.d0

   public :: constant_source, affine_source, zero_source, pollution_source
   public :: zero_wind, fixed_wind, physical_wind, nan_wind
   public :: recording_wind, reset_wind_history
   public :: reset_source_thread_history
   integer(kind=4), public, save :: wind_call_count = 0
   real(kind=8), public, save :: wind_call_times(16) = 0.d0
   logical, public, save :: source_threads_seen(0:63) = .false.

contains

   function constant_source(un, du, point) result(value)
      real(kind=8), intent(in) :: un, du(3), point(3)
      real(kind=8) :: value
      integer(kind=4) :: thread_number

      thread_number = omp_get_thread_num()
      if (thread_number >= lbound(source_threads_seen, 1) .and. &
          thread_number <= ubound(source_threads_seen, 1)) &
         source_threads_seen(thread_number) = .true.
      value = 1.d0 + 0.d0*(un + sum(du) + sum(point))
   end function constant_source

   function affine_source(un, du, point) result(value)
      real(kind=8), intent(in) :: un, du(3), point(3)
      real(kind=8) :: value
      integer(kind=4) :: thread_number

      thread_number = omp_get_thread_num()
      if (thread_number >= lbound(source_threads_seen, 1) .and. &
          thread_number <= ubound(source_threads_seen, 1)) &
         source_threads_seen(thread_number) = .true.
      value = 1.d0 + point(1) + 2.d0*point(2) + 3.d0*point(3) + &
              0.d0*(un + sum(du))
   end function affine_source

   function zero_source(un, du, point) result(value)
      real(kind=8), intent(in) :: un, du(3), point(3)
      real(kind=8) :: value

      value = 0.d0*(un + sum(du) + sum(point))
   end function zero_source

   function pollution_source(un, du, point) result(value)
      real(kind=8), intent(in) :: un, du(3), point(3)
      real(kind=8) :: value, normalized(3), radius_squared

      normalized = (point - POLLUTION_CENTER)/POLLUTION_RADIUS
      radius_squared = min(sum(normalized*normalized), 1.d0)
      value = (radius_squared - 1.d0)**2*(radius_squared + 1.d0)**2
      value = value + 0.d0*(un + sum(du))
   end function pollution_source

   function zero_wind(time) result(value)
      real(kind=8), intent(in) :: time
      real(kind=8) :: value(3)

      value = 0.d0*time
   end function zero_wind

   function fixed_wind(time) result(value)
      real(kind=8), intent(in) :: time
      real(kind=8) :: value(3)

      value = (/0.4d0, -0.5d0, 0.6d0/) + 0.d0*time
   end function fixed_wind

   function physical_wind(time) result(value)
      real(kind=8), intent(in) :: time
      real(kind=8) :: value(3), angle, phase, scaled_time
      real(kind=8), parameter :: PI = &
         3.141592653589793238462643383279502884197d0

      scaled_time = time/150.d0
      phase = sin(scaled_time) + 0.5d0*sin(2.3d0*scaled_time)
      angle = PI/3.d0*phase + 3.d0*PI/8.d0
      value(1) = 5.d0*cos(angle)
      value(2) = 5.d0*sin(angle)
      value(3) = 5.d0/3.d0*sin(scaled_time)
   end function physical_wind

   function nan_wind(time) result(value)
      real(kind=8), intent(in) :: time
      real(kind=8) :: value(3)

      value = 0.d0*time
      value(2) = ieee_value(0.d0, ieee_quiet_nan)
   end function nan_wind

   subroutine reset_wind_history
      wind_call_count = 0
      wind_call_times = 0.d0
   end subroutine reset_wind_history

   subroutine reset_source_thread_history
      source_threads_seen = .false.
   end subroutine reset_source_thread_history

   function recording_wind(time) result(value)
      real(kind=8), intent(in) :: time
      real(kind=8) :: value(3)

      wind_call_count = wind_call_count + 1
      if (wind_call_count <= size(wind_call_times)) &
         wind_call_times(wind_call_count) = time
      value = physical_wind(time)
   end function recording_wind

end module igrm_pollution_solver_test_data


program test_igrm_pollution_solver
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, &
      ieee_quiet_nan
   use mpi
   use parallelism, only: MYRANK, NRPROC, InitializeParallelism, &
      Cleanup_Parallelism
   use communicators, only: CreateCommunicators, Cleanup_Communicators
   use omp_lib, only: omp_get_num_threads
   use pollution_dpg_solver, only: PollutionDPGSolution, PollutionDPGStats, &
      POLLUTION_DPG_SUCCESS, POLLUTION_DPG_INVALID_CONFIGURATION, &
      POLLUTION_DPG_SYSTEM_TOO_LARGE, POLLUTION_DPG_IO_ERROR, &
      SolvePollutionDPG3D, EvaluatePollutionDPG, &
      EvaluatePollutionDPGWithGradient, WritePollutionDPGVTI, &
      CleanupPollutionDPGSolution
   use igrm_pollution_solver_test_data, only: POLLUTION_CENTER, &
      POLLUTION_RADIUS, constant_source, affine_source, zero_source, &
      pollution_source, zero_wind, fixed_wind, physical_wind, nan_wind, &
      recording_wind, reset_wind_history, wind_call_count, wind_call_times
   use igrm_pollution_solver_test_data, only: reset_source_thread_history, &
      source_threads_seen

   implicit none

   real(kind=8), parameter :: UNIT_MIN(3) = (/0.d0, 0.d0, 0.d0/)
   real(kind=8), parameter :: UNIT_MAX(3) = (/1.d0, 1.d0, 1.d0/)
   real(kind=8), parameter :: ZERO_DIFFUSION(3) = (/0.d0, 0.d0, 0.d0/)
   real(kind=8), parameter :: PHYSICAL_DIFFUSION(3) = &
      (/50.d0, 50.d0, 0.5d0/)
   real(kind=8), parameter :: REFERENCE_INITIAL_WIND(3) = &
      (/0.d0, 5.d0, 0.d0/)
   real(kind=8), parameter :: ROUND_OFF_TOLERANCE = 2.d-10
   real(kind=8), parameter :: ENRICHED_ORACLE_TOLERANCE = 5.d-11
   real(kind=8), parameter :: ENRICHED_ORACLE(3, 3, 3) = reshape((/ &
      0.89438532442975358d0, 1.07405478536552496d0, 1.25391098234542179d0, &
      1.18500229904669934d0, 1.36467175998247072d0, 1.54452795696236755d0, &
      1.48133262501551637d0, 1.66100208595128775d0, 1.84085828293118458d0, &
      1.25153483246327149d0, 1.43120429339904287d0, 1.61106049037893970d0, &
      1.54215180708021726d0, 1.72182126801598863d0, 1.90167746499588546d0, &
      1.83848213304903428d0, 2.01815159398480566d0, 2.19800779096470249d0, &
      1.63512230871305296d0, 1.81479176964882434d0, 1.99464796662872117d0, &
      1.92573928332999872d0, 2.10540874426577010d0, 2.28526494124566693d0, &
      2.22206960929881575d0, 2.40173907023458713d0, 2.58159526721448396d0 &
      /), (/3, 3, 3/))

   integer(kind=4) :: checks, failures, global_failures
   integer(kind=4) :: ierr, cleanup_ierr, reduce_ierr
   integer(kind=4) :: process_grid(3), expected_threads
   character(len=512) :: snapshot_path, enriched_snapshot_path
   logical :: communicators_ready

   checks = 0
   failures = 0
   communicators_ready = .false.
   call parse_arguments(process_grid, expected_threads, snapshot_path, &
                        enriched_snapshot_path)
   call InitializeParallelism(process_grid(1), process_grid(2), &
                              process_grid(3), ierr)
   call check('MPI initialization succeeds', ierr == 0)
   if (ierr == 0) then
      call CreateCommunicators(ierr)
      communicators_ready = ierr == 0
      call check('directional MPI communicators initialize', &
                 communicators_ready)
      if (communicators_ready) then
         call check('MPI executes the requested process-grid size', &
                    NRPROC == product(process_grid))
         call check_openmp_team(expected_threads)
         if (MYRANK == 0) then
            write (*, '(A,3(I0,1X),A,I0,A,I0)') &
               'PARALLEL CONFIG grid=', process_grid, 'ranks=', NRPROC, &
               ' threads=', expected_threads
         end if
         call test_invalid_configuration_and_errors
         call test_zero_fixed_point
         call test_dt_half_directional_oracle
         call test_affine_operator_oracle
         call test_broken_cminus_one_space
         call test_enriched_test_space
         call test_enriched_affine_operator_oracle(enriched_snapshot_path)
         call test_initial_wind_schedule
         call test_gradient_evaluator
         call test_physical_pollution_source
         call test_adapted_mesh
         if (len_trim(snapshot_path) > 0) &
            call write_parallel_snapshot(trim(snapshot_path))
      end if
      if (communicators_ready) then
         call Cleanup_Communicators(cleanup_ierr)
         call check('directional MPI communicators clean up', &
                    cleanup_ierr == 0)
      end if
   end if

   call MPI_Allreduce(failures, global_failures, 1, MPI_INTEGER, MPI_SUM, &
                      MPI_COMM_WORLD, reduce_ierr)
   if (reduce_ierr /= MPI_SUCCESS) global_failures = failures + 1
   if (MYRANK == 0) then
      if (global_failures == 0) then
         write (*, '(A,I0,A)') &
            'OK (', checks, ' iGRM pollution solver checks per rank)'
      else
         write (*, '(A,I0,A)') &
            'FAILED (', global_failures, ' iGRM pollution solver failures)'
      end if
   end if

   call Cleanup_Parallelism(cleanup_ierr)
   if (global_failures /= 0) stop 1

contains

   subroutine parse_arguments(grid, threads, output_snapshot_path, &
                              enriched_output_snapshot_path)
      integer(kind=4), intent(out) :: grid(3), threads
      character(len=*), intent(out) :: output_snapshot_path
      character(len=*), intent(out) :: enriched_output_snapshot_path
      character(len=32) :: argument
      integer(kind=4) :: argument_count, index_value, parse_status

      grid = (/1, 1, 1/)
      threads = 1
      output_snapshot_path = ''
      enriched_output_snapshot_path = ''
      argument_count = command_argument_count()
      if (argument_count == 0) return
      if (argument_count == 1) then
         call get_command_argument(1, argument)
         read (argument, *, iostat=parse_status) grid(1)
         if (parse_status == 0 .and. grid(1) > 0) return
      else if (argument_count >= 4 .and. argument_count <= 6) then
         do index_value = 1, 3
            call get_command_argument(index_value, argument)
            read (argument, *, iostat=parse_status) grid(index_value)
            if (parse_status /= 0 .or. grid(index_value) <= 0) exit
         end do
         if (parse_status == 0) then
            call get_command_argument(4, argument)
            read (argument, *, iostat=parse_status) threads
         end if
         if (parse_status == 0 .and. threads > 0 .and. &
             argument_count >= 5) then
            call get_command_argument(5, output_snapshot_path)
            if (len_trim(output_snapshot_path) == 0) parse_status = 1
         end if
         if (parse_status == 0 .and. threads > 0 .and. &
             argument_count == 6) then
            call get_command_argument(6, enriched_output_snapshot_path)
            if (len_trim(enriched_output_snapshot_path) == 0) &
               parse_status = 1
         end if
         if (parse_status == 0 .and. threads > 0) return
      end if

      write (*, '(A)') 'Usage: test_igrm_pollution_solver ' // &
         '[procx procy procz expected-omp-threads ' // &
         '[snapshot-path [enriched-snapshot-path]]]'
      stop 2
   end subroutine parse_arguments


   subroutine check_openmp_team(expected_threads)
      integer(kind=4), intent(in) :: expected_threads
      integer(kind=4) :: actual_threads

      actual_threads = 0
!$OMP PARALLEL DEFAULT(SHARED)
!$OMP SINGLE
      actual_threads = omp_get_num_threads()
!$OMP END SINGLE
!$OMP END PARALLEL
      call check('OpenMP executes the requested production team size', &
                 actual_threads == expected_threads)
   end subroutine check_openmp_team

   subroutine test_invalid_configuration_and_errors
      type(PollutionDPGSolution) :: solution
      type(PollutionDPGStats) :: stats
      real(kind=8) :: reversed_min(3), reversed_max(3), invalid_diffusion(3)
      real(kind=8) :: invalid_source_min(3), nan_value
      integer(kind=4) :: status

      nan_value = ieee_value(0.d0, ieee_quiet_nan)

      call SolvePollutionDPG3D(1, .false., 1, 0, 1, 0, 0, 0.3d0, &
         1.d0, ZERO_DIFFUSION, zero_wind, constant_source, UNIT_MIN, &
         UNIT_MAX, 2, .false., solution, stats, status)
      call check('zero time steps are rejected before solution allocation', &
         status == POLLUTION_DPG_INVALID_CONFIGURATION .and. &
         .not. allocated(solution%coefficients))

      call SolvePollutionDPG3D(2, .false., 2, 0, 1, 0, 1, 0.3d0, &
         1.d0, ZERO_DIFFUSION, zero_wind, constant_source, UNIT_MIN, &
         UNIT_MAX, 2, .false., solution, stats, status)
      call check('a smaller test space is rejected before allocation', &
         status == POLLUTION_DPG_INVALID_CONFIGURATION .and. &
         .not. allocated(solution%coefficients))

      call SolvePollutionDPG3D(2, .false., 1, -2, 2, 1, 1, 0.3d0, &
         1.d0, ZERO_DIFFUSION, zero_wind, constant_source, UNIT_MIN, &
         UNIT_MAX, 2, .false., solution, stats, status)
      call check('trial continuity below C=-1 is rejected', &
         status == POLLUTION_DPG_INVALID_CONFIGURATION .and. &
         .not. allocated(solution%coefficients))

      call SolvePollutionDPG3D(2, .false., 1, 0, 2, -2, 1, 0.3d0, &
         1.d0, ZERO_DIFFUSION, zero_wind, constant_source, UNIT_MIN, &
         UNIT_MAX, 2, .false., solution, stats, status)
      call check('test continuity below C=-1 is rejected', &
         status == POLLUTION_DPG_INVALID_CONFIGURATION .and. &
         .not. allocated(solution%coefficients))

      call SolvePollutionDPG3D(1, .false., 1, 0, 1, 0, 1, nan_value, &
         1.d0, ZERO_DIFFUSION, zero_wind, constant_source, UNIT_MIN, &
         UNIT_MAX, 2, .false., solution, stats, status)
      call check('a NaN time step is rejected before allocation', &
         status == POLLUTION_DPG_INVALID_CONFIGURATION .and. &
         .not. allocated(solution%coefficients))

      invalid_diffusion = ZERO_DIFFUSION
      invalid_diffusion(2) = nan_value
      call SolvePollutionDPG3D(1, .false., 1, 0, 1, 0, 1, 0.3d0, &
         1.d0, invalid_diffusion, zero_wind, constant_source, UNIT_MIN, &
         UNIT_MAX, 2, .false., solution, stats, status)
      call check('a NaN diffusion coefficient is rejected before allocation', &
         status == POLLUTION_DPG_INVALID_CONFIGURATION .and. &
         .not. allocated(solution%coefficients))

      call SolvePollutionDPG3D(400, .false., 1, 0, 1, 0, 1, 0.3d0, &
         1.d0, ZERO_DIFFUSION, zero_wind, constant_source, UNIT_MIN, &
         UNIT_MAX, 2, .false., solution, stats, status)
      call check('an oversized tensor problem is rejected without allocation', &
         status == POLLUTION_DPG_SYSTEM_TOO_LARGE .and. &
         .not. allocated(solution%coefficients))

      call SolvePollutionDPG3D(1, .false., 1, 0, 1, 0, 1, 0.3d0, &
         1.d0, ZERO_DIFFUSION, zero_wind, constant_source, UNIT_MIN, &
         UNIT_MAX, 1000, .false., solution, stats, status)
      call check('oversized output grid is rejected without allocation', &
         status == POLLUTION_DPG_SYSTEM_TOO_LARGE .and. &
         .not. allocated(solution%coefficients))

      reversed_min = (/0.8d0, 0.d0, 0.d0/)
      reversed_max = (/0.2d0, 1.d0, 1.d0/)
      call SolvePollutionDPG3D(1, .false., 1, 0, 1, 0, 1, 0.3d0, &
         1.d0, ZERO_DIFFUSION, zero_wind, constant_source, reversed_min, &
         reversed_max, 2, .false., solution, stats, status)
      call check('reversed source bounds are rejected as configuration', &
         status == POLLUTION_DPG_INVALID_CONFIGURATION)
      call CleanupPollutionDPGSolution(solution)

      invalid_source_min = UNIT_MIN
      invalid_source_min(3) = nan_value
      call SolvePollutionDPG3D(1, .false., 1, 0, 1, 0, 1, 0.3d0, &
         1.d0, ZERO_DIFFUSION, zero_wind, constant_source, &
         invalid_source_min, UNIT_MAX, 2, .false., solution, stats, status)
      call check('a NaN source bound is rejected before space allocation', &
         status == POLLUTION_DPG_INVALID_CONFIGURATION .and. &
         .not. allocated(solution%coefficients))

      call SolvePollutionDPG3D(1, .false., 1, 0, 1, 0, 1, 0.3d0, &
         1.d0, ZERO_DIFFUSION, nan_wind, constant_source, UNIT_MIN, &
         UNIT_MAX, 2, .false., solution, stats, status)
      call check('a non-finite wind is rejected collectively', &
         status == POLLUTION_DPG_INVALID_CONFIGURATION)
      call CleanupPollutionDPGSolution(solution)

      call WritePollutionDPGVTI(solution, 'unused.vti', 2, status)
      call check('VTI output rejects an unallocated solution', &
         status == POLLUTION_DPG_IO_ERROR)
   end subroutine test_invalid_configuration_and_errors


   subroutine test_zero_fixed_point
      type(PollutionDPGSolution) :: solution
      type(PollutionDPGStats) :: stats
      real(kind=8), parameter :: diffusion(3) = (/0.1d0, 0.2d0, 0.3d0/)
      integer(kind=4) :: status

      call SolvePollutionDPG3D(2, .false., 1, 0, 2, 1, 3, 0.2d0, &
         1.d0, diffusion, fixed_wind, zero_source, UNIT_MIN, UNIT_MAX, &
         2, .false., solution, stats, status)
      call check('zero source is a valid distributed solve', &
         status == POLLUTION_DPG_SUCCESS)
      if (status == POLLUTION_DPG_SUCCESS) then
         call check('zero state is an exact fixed point through every phase', &
            all(solution%coefficients == 0.d0) .and. &
            all(stats%directional_l2 == 0.d0))
         call check('zero-state diagnostics remain exact and finite', &
            stats%source_integral == 0.d0 .and. stats%l2_norm == 0.d0 .and. &
            stats%total_mass == 0.d0 .and. stats%maximum_abs == 0.d0 .and. &
            stats%maximum_relative_residual == 0.d0 .and. &
            all(ieee_is_finite(solution%coefficients)))
         call check_rank_invariant(solution, &
            'zero fixed point has identical coefficients on all ranks')
      end if
      call CleanupPollutionDPGSolution(solution)
   end subroutine test_zero_fixed_point


   subroutine test_dt_half_directional_oracle
      type(PollutionDPGSolution) :: solution
      type(PollutionDPGStats) :: stats
      real(kind=8) :: expected, point(3), value
      real(kind=8), parameter :: expected_phases(3) = &
         (/0.6d0, 0.75d0, 0.9d0/)
      integer(kind=4) :: status

      call reset_source_thread_history
      call SolvePollutionDPG3D(2, .false., 1, 0, 1, 0, 2, 0.3d0, &
         1.d0, ZERO_DIFFUSION, zero_wind, constant_source, UNIT_MIN, &
         UNIT_MAX, 4, .false., solution, stats, status)
      call check('equal-space constant-source solve succeeds', &
         status == POLLUTION_DPG_SUCCESS)
      if (status /= POLLUTION_DPG_SUCCESS) return

      expected = 0.9d0
      call check('three directional phases each advance by dt/2', &
         maxval(abs(solution%coefficients - expected)) <= &
         ROUND_OFF_TOLERANCE)
      call check('phase diagnostics expose the final X/Y/Z states', &
         maxval(abs(stats%directional_l2 - expected_phases)) <= &
         ROUND_OFF_TOLERANCE)
      call check('every requested thread assembles production source terms', &
         count(source_threads_seen) == expected_threads)
      call check('constant-source diagnostics preserve exact mass and L2', &
         abs(stats%l2_norm - expected) <= ROUND_OFF_TOLERANCE .and. &
         abs(stats%total_mass - expected) <= ROUND_OFF_TOLERANCE .and. &
         abs(stats%maximum_abs - expected) <= ROUND_OFF_TOLERANCE)
      call check('constant-source run reports exact step, time and integral', &
         stats%completed_steps == 2 .and. &
         abs(stats%time - 0.6d0) <= ROUND_OFF_TOLERANCE .and. &
         abs(stats%source_integral - 1.d0) <= ROUND_OFF_TOLERANCE)
      call check('directional normal solves have a small residual', &
         ieee_is_finite(stats%maximum_relative_residual) .and. &
         stats%maximum_relative_residual <= 1.d-10)

      point = (/-1.d0, 2.d0, 0.37d0/)
      call EvaluatePollutionDPG(solution, point, value)
      call check('evaluation clamps coordinates and preserves constants', &
         abs(value - expected) <= ROUND_OFF_TOLERANCE)
      call check_rank_invariant(solution, &
         'dt/2 oracle has identical full coefficients on every MPI rank')
      call test_vti_output(solution, expected)
      call test_vti_axis_order(solution)
      call test_vti_direct_validation(solution)

      call CleanupPollutionDPGSolution(solution)
      call check('solution cleanup releases fields and resets metadata', &
         .not. allocated(solution%coefficients) .and. &
         .not. allocated(solution%Ux) .and. &
         .not. allocated(solution%Uy) .and. &
         .not. allocated(solution%Uz) .and. all(solution%n == -1))
   end subroutine test_dt_half_directional_oracle


   subroutine test_affine_operator_oracle
      type(PollutionDPGSolution) :: solution
      type(PollutionDPGStats) :: stats
      real(kind=8), parameter :: ORACLE_DIFFUSION(3) = &
         (/0.1d0, 0.2d0, 0.3d0/)
      real(kind=8) :: expected(2, 2, 2), maximum_error
      integer(kind=4) :: status

      ! Independent p=1 oracle obtained from the exact one-element matrices
      ! M=[[1/3,1/6],[1/6,1/3]], K=[[1,-1],[-1,1]] and
      ! A=[[-1/2,1/2],[-1/2,1/2]] for source 1+x+2y+3z.
      ! These numbers use the reference h=dt/2 in all three phases.
      expected(1, 1, 1) = 0.90064384767774697d0
      expected(2, 1, 1) = 1.2591184239489333d0
      expected(1, 2, 1) = 1.4829967888542162d0
      expected(2, 2, 1) = 1.8414713651254013d0
      expected(1, 1, 2) = 1.6194750165089156d0
      expected(2, 1, 2) = 1.9779495927801012d0
      expected(1, 2, 2) = 2.2018279576853832d0
      expected(2, 2, 2) = 2.5603025339565733d0

      call SolvePollutionDPG3D(1, .false., 1, 0, 1, 0, 1, 0.3d0, &
         1.d0, ORACLE_DIFFUSION, fixed_wind, affine_source, UNIT_MIN, &
         UNIT_MAX, 2, .false., solution, stats, status)
      call check('affine advection-diffusion oracle solve succeeds', &
         status == POLLUTION_DPG_SUCCESS)
      if (status == POLLUTION_DPG_SUCCESS) then
         maximum_error = maxval(abs(solution%coefficients - expected))
         call check('affine oracle verifies signs and XYZ directional sweeps', &
            maximum_error <= 5.d-10)
         call check('affine oracle preserves its exact source integral', &
            abs(stats%source_integral - 4.d0) <= ROUND_OFF_TOLERANCE)
         call check('affine oracle records the fixed wind used by the step', &
            maxval(abs(stats%wind - fixed_wind(0.d0))) <= &
            ROUND_OFF_TOLERANCE)
         call check('affine phase diagnostics are finite and nonzero', &
            all(ieee_is_finite(stats%directional_l2)) .and. &
            all(stats%directional_l2 > 0.d0))
         call check_rank_invariant(solution, &
            'affine oracle has identical full coefficients on every rank')
         if (MYRANK == 0) then
            write (*, '(A,ES24.16)') &
               'PARALLEL ORACLE affine max_abs_error=', maximum_error
         end if
      end if
      call CleanupPollutionDPGSolution(solution)
   end subroutine test_affine_operator_oracle


   subroutine test_broken_cminus_one_space
      type(PollutionDPGSolution) :: solution
      type(PollutionDPGStats) :: stats
      integer(kind=4) :: status

      call SolvePollutionDPG3D(2, .false., 1, -1, 2, -1, 1, 0.3d0, &
         1.d0, ZERO_DIFFUSION, zero_wind, constant_source, UNIT_MIN, &
         UNIT_MAX, 2, .false., solution, stats, status)
      call check('C=-1 trial and test spaces are accepted', &
         status == POLLUTION_DPG_SUCCESS)
      if (status == POLLUTION_DPG_SUCCESS) then
         call check('C=-1 produces the reference repeated internal knots', &
            all(solution%n == (/3, 3, 3/)) .and. &
            size(solution%Ux) == 6 .and. &
            abs(solution%Ux(3) - 0.5d0) <= ROUND_OFF_TOLERANCE .and. &
            abs(solution%Ux(4) - 0.5d0) <= ROUND_OFF_TOLERANCE)
         call check('broken-space constant oracle uses three dt/2 phases', &
            maxval(abs(solution%coefficients - 0.45d0)) <= &
            ROUND_OFF_TOLERANCE)
         call check_rank_invariant(solution, &
            'C=-1 solve has identical full coefficients on every rank')
      end if
      call CleanupPollutionDPGSolution(solution)
   end subroutine test_broken_cminus_one_space


   subroutine test_enriched_test_space
      type(PollutionDPGSolution) :: solution
      type(PollutionDPGStats) :: stats
      integer(kind=4) :: status

      call SolvePollutionDPG3D(2, .false., 1, 0, 2, 1, 1, 0.3d0, &
         1.d0, ZERO_DIFFUSION, zero_wind, constant_source, UNIT_MIN, &
         UNIT_MAX, 2, .false., solution, stats, status)
      call check('genuinely enriched p2/C1 test-space solve succeeds', &
         status == POLLUTION_DPG_SUCCESS)
      if (status == POLLUTION_DPG_SUCCESS) then
         call check('enriched DPG projection exactly reproduces a constant', &
            maxval(abs(solution%coefficients - 0.45d0)) <= &
            ROUND_OFF_TOLERANCE)
         call check('enriched solve returns the trial-space dimensions', &
            all(solution%n == (/2, 2, 2/)) .and. &
            all(shape(solution%coefficients) == (/3, 3, 3/)))
         call check_rank_invariant(solution, &
            'enriched solve has identical full coefficients on every rank')
      end if
      call CleanupPollutionDPGSolution(solution)
   end subroutine test_enriched_test_space


   subroutine test_enriched_affine_operator_oracle(snapshot_output_path)
      character(len=*), intent(in) :: snapshot_output_path
      type(PollutionDPGSolution) :: solution
      type(PollutionDPGStats) :: stats
      real(kind=8), parameter :: diffusion(3) = (/0.1d0, 0.2d0, 0.3d0/)
      real(kind=8), parameter :: expected_samples(3) = &
         (/1.66925521251883957d0, 1.58844500600334682d0, &
           1.65242556574971156d0/)
      real(kind=8) :: sample_points(3, 3), sample_values(3)
      real(kind=8) :: maximum_error
      integer(kind=4) :: status, sample, io_status, mpi_status

      ! This fixed 3x3x3 oracle was obtained from exact p1/p2 B-spline
      ! integrals and an independent tensor-algebra implementation using
      ! the active H1 Gram M+S.  Replacing it by M changes the tensor by
      ! about 1.082513962e-1, well above the preselected 5e-11 tolerance.
      call reset_source_thread_history
      call SolvePollutionDPG3D(2, .false., 1, 0, 2, 1, 1, 0.3d0, &
         1.d0, diffusion, fixed_wind, affine_source, UNIT_MIN, UNIT_MAX, &
         2, .false., solution, stats, status)
      call check('enriched affine H1-oracle solve succeeds', &
                 status == POLLUTION_DPG_SUCCESS)
      if (status /= POLLUTION_DPG_SUCCESS) then
         call CleanupPollutionDPGSolution(solution)
         return
      end if

      call check('enriched affine oracle returns the complete 3x3x3 trial tensor', &
         all(shape(solution%coefficients) == (/3, 3, 3/)))
      maximum_error = maxval(abs(solution%coefficients - ENRICHED_ORACLE))
      call check('enriched affine oracle verifies every H1-DPG coefficient', &
         maximum_error <= ENRICHED_ORACLE_TOLERANCE)
      call check('enriched affine oracle is finite with successful diagnostics', &
         all(ieee_is_finite(solution%coefficients)) .and. &
         all(ieee_is_finite(stats%directional_l2)) .and. &
         all(stats%directional_l2 > 0.d0) .and. &
         ieee_is_finite(stats%maximum_relative_residual) .and. &
         stats%maximum_relative_residual <= 1.d-8)
      call check('enriched affine oracle records step, time, source and wind', &
         stats%completed_steps == 1 .and. &
         abs(stats%time - 0.3d0) <= ROUND_OFF_TOLERANCE .and. &
         abs(stats%source_integral - 4.d0) <= ROUND_OFF_TOLERANCE .and. &
         maxval(abs(stats%wind - fixed_wind(0.d0))) <= &
            ROUND_OFF_TOLERANCE)
      call check('every requested thread assembles the enriched affine source', &
         count(source_threads_seen) == expected_threads)
      call check('multi-rank enriched case requests an uneven three-DOF partition', &
         NRPROC == 1 .or. any(process_grid > 1 .and. &
                              mod(3, process_grid) /= 0))
      call check_rank_invariant(solution, &
         'enriched affine oracle has identical full coefficients on every rank')

      sample_points(:, 1) = (/0.17d0, 0.31d0, 0.73d0/)
      sample_points(:, 2) = (/0.62d0, 0.27d0, 0.44d0/)
      sample_points(:, 3) = (/0.91d0, 0.58d0, 0.13d0/)
      do sample = 1, size(sample_values)
         call EvaluatePollutionDPG(solution, sample_points(:, sample), &
                                   sample_values(sample))
      end do
      call check('enriched affine field matches independent asymmetric samples', &
         maxval(abs(sample_values - expected_samples)) <= &
            ENRICHED_ORACLE_TOLERANCE)

      if (MYRANK == 0) then
         write (*, '(A,ES24.16)') &
            'PARALLEL ORACLE enriched_h1 max_abs_error=', maximum_error
      end if

      if (len_trim(snapshot_output_path) > 0) then
         io_status = 0
         if (MYRANK == 0) then
            call write_snapshot_file(snapshot_output_path, solution, &
               sample_points, sample_values, stats%directional_l2, io_status)
         end if
         call MPI_Bcast(io_status, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, &
                        mpi_status)
         call check('rank zero writes the enriched parallel snapshot', &
            mpi_status == MPI_SUCCESS .and. io_status == 0)
      end if
      call CleanupPollutionDPGSolution(solution)
   end subroutine test_enriched_affine_operator_oracle


   subroutine test_initial_wind_schedule
      type(PollutionDPGSolution) :: solution
      type(PollutionDPGStats) :: stats
      real(kind=8) :: expected_wind(3)
      integer(kind=4) :: status

      call reset_wind_history
      call SolvePollutionDPG3D(1, .false., 1, 0, 1, 0, 1, 1.8d0, &
         1.d0, ZERO_DIFFUSION, recording_wind, affine_source, UNIT_MIN, &
         UNIT_MAX, 2, .false., solution, stats, status, &
         initial_wind=REFERENCE_INITIAL_WIND)
      call check('explicit C++ initial wind solve succeeds', &
         status == POLLUTION_DPG_SUCCESS)
      if (status == POLLUTION_DPG_SUCCESS) then
         call check('first complete step uses the explicit initial wind', &
            maxval(abs(stats%wind - REFERENCE_INITIAL_WIND)) <= &
            ROUND_OFF_TOLERANCE)
         call check('dynamic wind is first requested after step one at t=0', &
            wind_call_count == 1 .and. &
            abs(wind_call_times(1)) <= ROUND_OFF_TOLERANCE)
      end if
      call CleanupPollutionDPGSolution(solution)

      call reset_wind_history
      call SolvePollutionDPG3D(1, .false., 1, 0, 1, 0, 3, 1.8d0, &
         1.d0, ZERO_DIFFUSION, recording_wind, affine_source, UNIT_MIN, &
         UNIT_MAX, 2, .false., solution, stats, status, &
         initial_wind=REFERENCE_INITIAL_WIND)
      call check('three-step wind-history solve succeeds', &
         status == POLLUTION_DPG_SUCCESS)
      if (status == POLLUTION_DPG_SUCCESS) then
         expected_wind = physical_wind(1.8d0)
         call check('wind updates retain the reference one-step lag', &
            wind_call_count == 3 .and. &
            maxval(abs(wind_call_times(1:3) - &
               (/0.d0, 1.8d0, 3.6d0/))) <= ROUND_OFF_TOLERANCE .and. &
            maxval(abs(stats%wind - expected_wind)) <= &
               ROUND_OFF_TOLERANCE)
         call check('multi-step phase diagnostics stay finite and nonzero', &
            all(ieee_is_finite(stats%directional_l2)) .and. &
            all(stats%directional_l2 > 0.d0))
         call check_rank_invariant(solution, &
            'wind-history solve has identical coefficients on every rank')
      end if
      call CleanupPollutionDPGSolution(solution)
   end subroutine test_initial_wind_schedule


   subroutine test_gradient_evaluator
      type(PollutionDPGSolution) :: solution
      real(kind=8) :: point(3), value, value_only, gradient(3)
      real(kind=8) :: expected_value, expected_gradient(3), x, y, z
      integer(kind=4) :: ix, iy, iz

      solution%n = (/1, 1, 1/)
      solution%p = (/1, 1, 1/)
      solution%nelem = (/1, 1, 1/)
      solution%domain_length = 1.d0
      allocate (solution%Ux(4), solution%Uy(4), solution%Uz(4))
      solution%Ux = (/0.d0, 0.d0, 1.d0, 1.d0/)
      solution%Uy = solution%Ux
      solution%Uz = solution%Ux
      allocate (solution%coefficients(2, 2, 2))
      do iz = 1, 2
         z = real(iz - 1, kind=8)
         do iy = 1, 2
            y = real(iy - 1, kind=8)
            do ix = 1, 2
               x = real(ix - 1, kind=8)
               solution%coefficients(ix, iy, iz) = &
                  control_field(x, y, z)
            end do
         end do
      end do

      point = (/0.2d0, 0.35d0, 0.7d0/)
      expected_value = control_field(point(1), point(2), point(3))
      expected_gradient(1) = 2.d0 + 7.d0*point(2) + 11.d0*point(3) + &
         17.d0*point(2)*point(3)
      expected_gradient(2) = 3.d0 + 7.d0*point(1) + 13.d0*point(3) + &
         17.d0*point(1)*point(3)
      expected_gradient(3) = 5.d0 + 11.d0*point(1) + 13.d0*point(2) + &
         17.d0*point(1)*point(2)
      call EvaluatePollutionDPG(solution, point, value_only)
      call EvaluatePollutionDPGWithGradient(solution, point, value, gradient)
      call check('value evaluator reproduces a nonsymmetric trilinear field', &
         abs(value_only - expected_value) <= 2.d-12 .and. &
         abs(value - expected_value) <= 2.d-12)
      call check('gradient evaluator preserves distinct X/Y/Z derivatives', &
         maxval(abs(gradient - expected_gradient)) <= 2.d-12)
      call CleanupPollutionDPGSolution(solution)
   end subroutine test_gradient_evaluator


   real(kind=8) function control_field(x, y, z) result(value)
      real(kind=8), intent(in) :: x, y, z

      value = 1.d0 + 2.d0*x + 3.d0*y + 5.d0*z + 7.d0*x*y + &
              11.d0*x*z + 13.d0*y*z + 17.d0*x*y*z
   end function control_field


   subroutine test_physical_pollution_source
      type(PollutionDPGSolution) :: solution
      type(PollutionDPGStats) :: stats
      real(kind=8), parameter :: EXPECTED_N7_Q2_SOURCE = &
         3.7009365672877073d7
      real(kind=8), parameter :: SOURCE_QUADRATURE_REL_TOL = 5.d-14
      real(kind=8) :: source_min(3), source_max(3), value
      integer(kind=4) :: status

      source_min = POLLUTION_CENTER - POLLUTION_RADIUS
      source_max = POLLUTION_CENTER + POLLUTION_RADIUS
      ! N=7 with two Gauss points per axis has a point inside the radius-25
      ! emission.  Coarser N=2/N=4 reference quadrature misses it completely.
      call SolvePollutionDPG3D(7, .false., 1, 0, 1, 0, 1, 1.8d0, &
         5000.d0, PHYSICAL_DIFFUSION, physical_wind, pollution_source, &
         source_min, source_max, 2, .false., solution, stats, status, &
         initial_wind=REFERENCE_INITIAL_WIND)
      call check('physical compact-source pollution solve succeeds', &
         status == POLLUTION_DPG_SUCCESS)
      if (status /= POLLUTION_DPG_SUCCESS) return

      call check('reference element quadrature samples nonzero emission', &
         ieee_is_finite(stats%source_integral) .and. &
         stats%source_integral > 0.d0)
      call check('N=7 q=2 source diagnostic matches independent Gauss sum', &
         abs(stats%source_integral/EXPECTED_N7_Q2_SOURCE - 1.d0) <= &
            SOURCE_QUADRATURE_REL_TOL)
      call check('physical run reports finite nonzero diagnostics', &
         ieee_is_finite(stats%l2_norm) .and. stats%l2_norm > 0.d0 .and. &
         ieee_is_finite(stats%total_mass) .and. &
         abs(stats%total_mass) > 0.d0 .and. &
         ieee_is_finite(stats%maximum_abs) .and. &
         stats%maximum_abs > 0.d0 .and. &
         all(ieee_is_finite(solution%coefficients)))
      call check('physical run records the wind used at the first step', &
         maxval(abs(stats%wind - REFERENCE_INITIAL_WIND)) <= &
         ROUND_OFF_TOLERANCE)
      call check('physical solve residual remains below solver tolerance', &
         ieee_is_finite(stats%maximum_relative_residual) .and. &
         stats%maximum_relative_residual <= 1.d-8)
      call EvaluatePollutionDPG(solution, POLLUTION_CENTER, value)
      call check('physical solution is finite and nonzero at source center', &
         ieee_is_finite(value) .and. abs(value) > 0.d0)
      call check_rank_invariant(solution, &
         'physical solve has identical full coefficients on every MPI rank')
      call CleanupPollutionDPGSolution(solution)
   end subroutine test_physical_pollution_source


   subroutine test_adapted_mesh
      type(PollutionDPGSolution) :: solution
      type(PollutionDPGStats) :: stats
      real(kind=8), parameter :: DOMAIN = 5000.d0
      real(kind=8) :: source_min(3), source_max(3), expected_knots(3)
      integer(kind=4) :: status

      source_min = 0.d0
      source_max = DOMAIN
      call SolvePollutionDPG3D(4, .true., 1, 0, 2, 1, 1, 0.1d0, &
         DOMAIN, ZERO_DIFFUSION, zero_wind, constant_source, source_min, &
         source_max, 2, .false., solution, stats, status)
      call check('adapted x-mesh solve succeeds', &
         status == POLLUTION_DPG_SUCCESS)
      if (status /= POLLUTION_DPG_SUCCESS) return

      expected_knots = (/2475.d0, 4950.d0, 4975.d0/)
      call check('x knots use the upstream 99/1 percent adaptation', &
         maxval(abs(solution%Ux(3:5) - expected_knots)) <= 1.d-10)
      expected_knots = (/1250.d0, 2500.d0, 3750.d0/)
      call check('y and z meshes remain uniform', &
         maxval(abs(solution%Uy(3:5) - expected_knots)) <= 1.d-10 .and. &
         maxval(abs(solution%Uz(3:5) - expected_knots)) <= 1.d-10)
      call check('adaptation preserves the constant-source oracle', &
         maxval(abs(solution%coefficients - 0.15d0)) <= 5.d-10)
      call check_rank_invariant(solution, &
         'adapted solve has identical full coefficients on every MPI rank')
      call CleanupPollutionDPGSolution(solution)
   end subroutine test_adapted_mesh


   subroutine write_parallel_snapshot(path)
      character(len=*), intent(in) :: path
      type(PollutionDPGSolution) :: solution
      type(PollutionDPGStats) :: stats
      real(kind=8), parameter :: diffusion(3) = (/0.1d0, 0.2d0, 0.3d0/)
      real(kind=8) :: sample_points(3, 3), sample_values(3)
      integer(kind=4) :: status, sample, io_status, mpi_status

      ! N=2, p=1, C=0 gives three degrees of freedom per axis.  A two-rank
      ! topology therefore exercises the deliberately uneven 2+1 partition.
      call SolvePollutionDPG3D(2, .false., 1, 0, 1, 0, 2, 0.3d0, &
         1.d0, diffusion, fixed_wind, affine_source, UNIT_MIN, UNIT_MAX, &
         2, .false., solution, stats, status)
      call check('parallel-comparison snapshot solve succeeds', &
                 status == POLLUTION_DPG_SUCCESS)
      if (status /= POLLUTION_DPG_SUCCESS) then
         call CleanupPollutionDPGSolution(solution)
         return
      end if

      call check('parallel-comparison snapshot has three DOFs on every axis', &
         all(shape(solution%coefficients) == (/3, 3, 3/)))
      call check_rank_invariant(solution, &
         'parallel-comparison snapshot is rank-invariant within one run')

      sample_points(:, 1) = (/0.17d0, 0.31d0, 0.73d0/)
      sample_points(:, 2) = (/0.62d0, 0.27d0, 0.44d0/)
      sample_points(:, 3) = (/0.91d0, 0.58d0, 0.13d0/)
      do sample = 1, size(sample_values)
         call EvaluatePollutionDPG(solution, sample_points(:, sample), &
                                   sample_values(sample))
      end do
      call check('parallel-comparison snapshot diagnostics are finite', &
         all(ieee_is_finite(sample_values)) .and. &
         all(ieee_is_finite(stats%directional_l2)))

      io_status = 0
      if (MYRANK == 0) then
         call write_snapshot_file(path, solution, sample_points, &
                                  sample_values, stats%directional_l2, &
                                  io_status)
      end if
      call MPI_Bcast(io_status, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_status)
      call check('rank zero writes the parallel-comparison snapshot', &
                 mpi_status == MPI_SUCCESS .and. io_status == 0)
      call CleanupPollutionDPGSolution(solution)
   end subroutine write_parallel_snapshot


   subroutine write_snapshot_file(path, solution, sample_points, &
                                  sample_values, phase_l2, io_status)
      character(len=*), intent(in) :: path
      type(PollutionDPGSolution), intent(in) :: solution
      real(kind=8), intent(in) :: sample_points(:, :), sample_values(:)
      real(kind=8), intent(in) :: phase_l2(:)
      integer(kind=4), intent(out) :: io_status
      integer(kind=4), parameter :: SNAPSHOT_UNIT = 93
      integer(kind=4) :: close_status, ix, iy, iz, sample, phase

      io_status = 0
      open (unit=SNAPSHOT_UNIT, file=path, status='replace', action='write', &
            iostat=io_status)
      if (io_status /= 0) return

      write (SNAPSHOT_UNIT, '(A)', iostat=io_status) &
         'pollution_dpg_snapshot_v1'
      if (io_status /= 0) go to 900
      write (SNAPSHOT_UNIT, '(A,3(1X,I0))', iostat=io_status) 'shape', &
         shape(solution%coefficients)
      if (io_status /= 0) go to 900
      write (SNAPSHOT_UNIT, '(A,1X,I0)', iostat=io_status) &
         'coefficient_count', size(solution%coefficients)
      if (io_status /= 0) go to 900
      write (SNAPSHOT_UNIT, '(A)', iostat=io_status) 'coefficients'
      if (io_status /= 0) go to 900
      do iz = 1, size(solution%coefficients, 3)
         do iy = 1, size(solution%coefficients, 2)
            do ix = 1, size(solution%coefficients, 1)
               write (SNAPSHOT_UNIT, '(ES26.17E3)', iostat=io_status) &
                  solution%coefficients(ix, iy, iz)
               if (io_status /= 0) go to 900
            end do
         end do
      end do

      write (SNAPSHOT_UNIT, '(A,1X,I0)', iostat=io_status) &
         'sample_count', size(sample_values)
      if (io_status /= 0) go to 900
      write (SNAPSHOT_UNIT, '(A)', iostat=io_status) 'samples'
      if (io_status /= 0) go to 900
      do sample = 1, size(sample_values)
         write (SNAPSHOT_UNIT, '(4(ES26.17E3,1X))', iostat=io_status) &
            sample_points(:, sample), sample_values(sample)
         if (io_status /= 0) go to 900
      end do

      write (SNAPSHOT_UNIT, '(A,1X,I0)', iostat=io_status) &
         'phase_count', size(phase_l2)
      if (io_status /= 0) go to 900
      write (SNAPSHOT_UNIT, '(A)', iostat=io_status) 'phase_l2'
      if (io_status /= 0) go to 900
      do phase = 1, size(phase_l2)
         write (SNAPSHOT_UNIT, '(ES26.17E3)', iostat=io_status) &
            phase_l2(phase)
         if (io_status /= 0) go to 900
      end do
      write (SNAPSHOT_UNIT, '(A)', iostat=io_status) 'end'

900   continue
      close (SNAPSHOT_UNIT, iostat=close_status)
      if (io_status == 0) io_status = close_status
   end subroutine write_snapshot_file


   subroutine test_vti_output(solution, expected_value)
      type(PollutionDPGSolution), intent(in) :: solution
      real(kind=8), intent(in) :: expected_value
      integer(kind=4) :: status
      logical :: metadata_ok, values_ok

      if (MYRANK /= 0) then
         call check('VTI file ownership is restricted to rank zero', .true.)
         return
      end if

      call WritePollutionDPGVTI(solution, 'test_igrm_pollution_result.vti', &
                                4, status)
      call check('VTI output succeeds for the gathered distributed solution', &
         status == POLLUTION_DPG_SUCCESS)
      if (status == POLLUTION_DPG_SUCCESS) then
         call inspect_vti('test_igrm_pollution_result.vti', expected_value, &
                          metadata_ok, values_ok)
         call check('VTI metadata uses the requested extent and spacing', &
            metadata_ok)
         call check('VTI stores exactly 5 cubed evaluated point values', &
            values_ok)
      end if

      call WritePollutionDPGVTI(solution, 'unused.vti', 0, status)
      call check('VTI output rejects a non-positive resolution', &
         status == POLLUTION_DPG_IO_ERROR)
      call WritePollutionDPGVTI(solution, &
         'missing_igrm_pollution_directory/result.vti', 2, status)
      call check('VTI output reports an open failure', &
         status == POLLUTION_DPG_IO_ERROR)
   end subroutine test_vti_output


   subroutine test_vti_axis_order(solution)
      type(PollutionDPGSolution), intent(in) :: solution
      type(PollutionDPGSolution) :: linear_solution
      integer(kind=4) :: ix, iy, iz, status, mpi_status
      logical :: local_order_ok, global_order_ok

      linear_solution = solution
      do iz = 1, linear_solution%n(3) + 1
         do iy = 1, linear_solution%n(2) + 1
            do ix = 1, linear_solution%n(1) + 1
               linear_solution%coefficients(ix, iy, iz) = &
                  real(ix - 1, kind=8)/real(linear_solution%n(1), kind=8) + &
                  10.d0*real(iy - 1, kind=8)/ &
                     real(linear_solution%n(2), kind=8) + &
                  100.d0*real(iz - 1, kind=8)/ &
                     real(linear_solution%n(3), kind=8)
            end do
         end do
      end do

      local_order_ok = .true.
      if (MYRANK == 0) then
         call WritePollutionDPGVTI(linear_solution, &
            'test_igrm_pollution_axes.vti', 4, status)
         local_order_ok = status == POLLUTION_DPG_SUCCESS
         if (local_order_ok) then
            call inspect_vti_axis_order('test_igrm_pollution_axes.vti', &
                                        local_order_ok)
         end if
      end if
      call MPI_Bcast(local_order_ok, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, &
                     mpi_status)
      global_order_ok = local_order_ok .and. mpi_status == MPI_SUCCESS
      call check('VTI values preserve the X-fastest XYZ axis order', &
                 global_order_ok)
      call CleanupPollutionDPGSolution(linear_solution)
   end subroutine test_vti_axis_order


   subroutine test_vti_direct_validation(solution)
      type(PollutionDPGSolution), intent(in) :: solution
      type(PollutionDPGSolution) :: invalid_solution
      integer(kind=4) :: status

      call WritePollutionDPGVTI(solution, 'unused.vti', 1000, status)
      call check('direct VTI output enforces its output-point limit', &
         status == POLLUTION_DPG_IO_ERROR)

      invalid_solution = solution
      invalid_solution%domain_length = &
         ieee_value(0.d0, ieee_quiet_nan)
      call WritePollutionDPGVTI(invalid_solution, 'unused.vti', 2, status)
      call check('direct VTI output rejects a non-finite domain', &
         status == POLLUTION_DPG_IO_ERROR)
      call CleanupPollutionDPGSolution(invalid_solution)
   end subroutine test_vti_direct_validation


   subroutine inspect_vti_axis_order(path, order_ok)
      character(len=*), intent(in) :: path
      logical, intent(out) :: order_ok
      character(len=512) :: line
      integer(kind=4), parameter :: RESOLUTION = 4
      integer(kind=4) :: unit_number, open_status, read_status, value_status
      integer(kind=4) :: value_count, ix, iy, iz
      real(kind=8) :: value, expected
      logical :: in_array

      order_ok = .false.
      in_array = .false.
      value_count = 0
      unit_number = 92
      open (unit=unit_number, file=path, status='old', action='read', &
            iostat=open_status)
      if (open_status /= 0) return

      do
         read (unit_number, '(A)', iostat=read_status) line
         if (read_status /= 0) exit
         if (index(line, '<DataArray Name="Result"') > 0) then
            in_array = .true.
         else if (index(line, '</DataArray>') > 0) then
            in_array = .false.
         else if (in_array) then
            read (line, *, iostat=value_status) value
            if (value_status /= 0) exit
            ix = mod(value_count, RESOLUTION + 1)
            iy = mod(value_count/(RESOLUTION + 1), RESOLUTION + 1)
            iz = value_count/((RESOLUTION + 1)*(RESOLUTION + 1))
            expected = real(ix, kind=8)/real(RESOLUTION, kind=8) + &
               10.d0*real(iy, kind=8)/real(RESOLUTION, kind=8) + &
               100.d0*real(iz, kind=8)/real(RESOLUTION, kind=8)
            if (abs(value - expected) > ROUND_OFF_TOLERANCE) exit
            value_count = value_count + 1
         end if
      end do
      close (unit_number, status='delete')
      order_ok = value_count == (RESOLUTION + 1)**3
   end subroutine inspect_vti_axis_order


   subroutine inspect_vti(path, expected_value, metadata_ok, values_ok)
      character(len=*), intent(in) :: path
      real(kind=8), intent(in) :: expected_value
      logical, intent(out) :: metadata_ok, values_ok
      character(len=512) :: line
      integer(kind=4) :: unit_number, open_status, read_status, value_status
      integer(kind=4) :: value_count
      real(kind=8) :: value
      logical :: extent_found, origin_found, spacing_found
      logical :: array_found, in_array, all_values_match

      metadata_ok = .false.
      values_ok = .false.
      extent_found = .false.
      origin_found = .false.
      spacing_found = .false.
      array_found = .false.
      in_array = .false.
      all_values_match = .true.
      value_count = 0
      unit_number = 91
      open (unit=unit_number, file=path, status='old', action='read', &
            iostat=open_status)
      if (open_status /= 0) return

      do
         read (unit_number, '(A)', iostat=read_status) line
         if (read_status /= 0) exit
         if (index(line, 'WholeExtent="0 4 0 4 0 4"') > 0) &
            extent_found = .true.
         if (index(line, 'Origin="0 0 0"') > 0) origin_found = .true.
         if (index(line, '2.5000000000000000E-001') > 0) &
            spacing_found = .true.
         if (index(line, '<DataArray Name="Result"') > 0) then
            array_found = .true.
            in_array = .true.
         else if (index(line, '</DataArray>') > 0) then
            in_array = .false.
         else if (in_array) then
            read (line, *, iostat=value_status) value
            if (value_status /= 0) then
               all_values_match = .false.
            else
               value_count = value_count + 1
               all_values_match = all_values_match .and. &
                  abs(value - expected_value) <= ROUND_OFF_TOLERANCE
            end if
         end if
      end do
      close (unit_number, status='delete')

      metadata_ok = extent_found .and. origin_found .and. spacing_found .and. &
                    array_found
      values_ok = value_count == 125 .and. all_values_match
   end subroutine inspect_vti


   subroutine check_rank_invariant(solution, label)
      type(PollutionDPGSolution), intent(in) :: solution
      character(len=*), intent(in) :: label
      real(kind=8), allocatable :: minimum_values(:, :, :)
      real(kind=8), allocatable :: maximum_values(:, :, :)
      integer(kind=4) :: mpi_status_min, mpi_status_max

      if (.not. allocated(solution%coefficients)) then
         call check(label, .false.)
         return
      end if
      allocate (minimum_values(size(solution%coefficients, 1), &
                               size(solution%coefficients, 2), &
                               size(solution%coefficients, 3)))
      allocate (maximum_values(size(solution%coefficients, 1), &
                               size(solution%coefficients, 2), &
                               size(solution%coefficients, 3)))
      call MPI_Allreduce(solution%coefficients, minimum_values, &
         size(solution%coefficients), MPI_DOUBLE_PRECISION, MPI_MIN, &
         MPI_COMM_WORLD, mpi_status_min)
      call MPI_Allreduce(solution%coefficients, maximum_values, &
         size(solution%coefficients), MPI_DOUBLE_PRECISION, MPI_MAX, &
         MPI_COMM_WORLD, mpi_status_max)
      call check(label, mpi_status_min == MPI_SUCCESS .and. &
         mpi_status_max == MPI_SUCCESS .and. &
         maxval(abs(maximum_values - minimum_values)) == 0.d0)
      deallocate (minimum_values, maximum_values)
   end subroutine check_rank_invariant


   subroutine check(label, condition)
      character(len=*), intent(in) :: label
      logical, intent(in) :: condition

      checks = checks + 1
      if (.not. condition) then
         failures = failures + 1
         write (*, '(A,I0,2A)') 'rank ', MYRANK, ': FAIL: ', trim(label)
      end if
   end subroutine check

end program test_igrm_pollution_solver
