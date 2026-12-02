TEST_GROUP_NAME := problems

# These suites deliberately have separate build directories because several
# problems use identical Fortran module names (input_data and RHS_fun).
SUITES := \
	l2_input_data \
	l2_rhs_fun \
	heat_input_data \
	heat_rhs_fun \
	eriksson_input_data \
	eriksson_rhs_fun \
	pure_diffusion_igrm_input_data \
	pure_diffusion_igrm_rhs_fun \
	oil_input_data \
	oil_rhs_fun \
	igrm_l2_input_data \
	igrm_l2_rhs_fun \
	igrm_heat_input_data \
	igrm_heat_rhs_fun \
	igrm_eirksson_input_data \
	igrm_eirksson_rhs_fun \
	igrm_eirksson_solver \
	igrm_eirksson_diagnostics \
	igrm_stokes_input_data \
	igrm_stokes_rhs_fun \
	igrm_stokes_transient_model \
	igrm_stokes_solver \
	igrm_pollution_input_data \
	igrm_pollution_rhs_fun \
	igrm_pollution_solver

include ../make/group.mk
