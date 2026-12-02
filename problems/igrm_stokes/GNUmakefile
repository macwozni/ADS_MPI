EXEC_NAME := igrm_stokes
SOURCES := input_data.F90 RHS_fun.F90 transient_model.F90 \
	igrm_stokes_solver.F90 stokes_directional.F90 projection_solver.F90 main.F90
PROBLEM_MODULES := input_data rhs_fun igrm_stokes_transient_model \
	igrm_stokes_solver igrm_stokes_directional igrm_stokes_projection_solver
DEFAULT_ARGS := 2 3 2 5 5 5 4 4 4 2 0.05 projection 1 1 1
USAGE := <nelem_x> <nelem_y> <nelem_z> <ptest_x> <ptest_y> <ptest_z> <ptrial_x> <ptrial_y> <ptrial_z> <steps> <dt> projection <procx> <procy> <procz>

include ../problem.mk
