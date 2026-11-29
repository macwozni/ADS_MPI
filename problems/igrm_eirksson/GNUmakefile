EXEC_NAME := igrm_eirksson
SOURCES := input_data.F90 RHS_fun.F90 transient_scheme.F90 diagnostics.F90 main.F90
PROBLEM_MODULES := input_data rhs_fun transient_scheme eriksson_diagnostics
DEFAULT_ARGS := 3 2 2 3 3 3 1 1 1 2 2 2 1 1 1 1 1 1 2 0.025 dg
USAGE := <nelem_x> <nelem_y> <nelem_z> <ptest_x> <ptest_y> <ptest_z> <ctest_x> <ctest_y> <ctest_z> <ptrial_x> <ptrial_y> <ptrial_z> <ctrial_x> <ctrial_y> <ctrial_z> <procx> <procy> <procz> <steps> <dt> <dg|pr|be>

include ../problem.mk
