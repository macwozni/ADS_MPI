.DEFAULT_GOAL := all

.PHONY: all tests run run-positive run-mpi-failure real-integration \
	run-real-integration run-real-integration-vtk run-integration real-library clean

SRC_DIR   ?= ../../src
FC        := gfortran
OBJ_DIR   := _OBJ
TEST_NAME := test_solution_output
ERROR_CONTRACT_NAME := solution_output_error_contract_probe
ERROR_CONTRACT_OBJ := $(OBJ_DIR)/solution_output_error_contract_probe.o
TIMEOUT   ?= timeout 10s

# The real integration probe is deliberately separate from the fast stubbed
# unit tests above.  It reuses the production library and can be placed in an
# isolated build root by overriding BUILD_ROOT, REAL_OBJ_DIR, and REAL_PROBE.
ROOT_DIR := $(abspath ../..)
REAL_OBJ_DIR ?= _REAL_OBJ
REAL_OBJ_DIR_PATH := $(abspath $(REAL_OBJ_DIR))
REAL_PROBE ?= solution_output_mpi_probe
REAL_PROBE_OBJ := $(REAL_OBJ_DIR_PATH)/solution_output_mpi_probe.o
REAL_INTEGRATION_GOALS := real-integration run-real-integration \
	run-real-integration-vtk run-integration real-library $(REAL_PROBE)

# Keep plain `make`, `make run`, and the stub-only targets independent of the
# production build configuration and third-party numerical libraries.
ifneq ($(filter $(REAL_INTEGRATION_GOALS),$(MAKECMDGOALS)),)
REAL_INTEGRATION_ENABLED := 1
CONFIG ?= $(ROOT_DIR)/m_options
CONFIG_PATH := $(abspath $(CONFIG))
include $(CONFIG_PATH)

BUILD_ROOT ?= $(ROOT_DIR)/mymake
BUILD_ROOT_PATH := $(abspath $(BUILD_ROOT))
CORE_LIBRARY := $(BUILD_ROOT_PATH)/LIB/libads.a
MPIFC ?= $(COMPILER)
MPIEXEC ?= $(if $(findstring /,$(MPIFC)),$(dir $(MPIFC))mpiexec,mpiexec)
MPIEXEC_FLAGS ?=
MPI_NP_FLAG ?= -n
PYTHON ?= python3

SOLUTION_OUTPUT_CASES ?= 1x1x1:1 1x1x1:4 2x1x1:1 1x2x2:1 2x1x1:2
SOLUTION_OUTPUT_DEGREES ?= 1 4
SOLUTION_OUTPUT_DEGREE_CASES ?= 1x1x1:1 2x1x1:2
SOLUTION_OUTPUT_FAILURE_GRID ?= 2x1x1
SOLUTION_OUTPUT_FAILURE_OMP_THREADS ?= 2
SOLUTION_OUTPUT_TIMEOUT ?= 60s
SOLUTION_OUTPUT_ARTIFACT_ROOT ?=
VTK_PYTHON ?=
VTK_VERIFIER ?= $(ROOT_DIR)/tests/vtk/verify_analytic_vtk.py

MODULE_OUTPUT ?= -J.
ifneq ($(filter -J.%,$(MODULE_OUTPUT)),)
REAL_MODULE_FLAGS := -J$(REAL_OBJ_DIR_PATH)
else ifneq ($(filter -module,$(MODULE_OUTPUT)),)
REAL_MODULE_FLAGS := -module $(REAL_OBJ_DIR_PATH)
else
REAL_MODULE_FLAGS := $(MODULE_OUTPUT)
endif

REAL_FFLAGS := $(DIALECT) $(BUILD_OPTS) $(INCLUDE) $(REAL_MODULE_FLAGS) \
	-I$(REAL_OBJ_DIR_PATH) -I$(BUILD_ROOT_PATH)
REAL_LDFLAGS := $(DIALECT) $(BUILD_OPTS)
endif

FFLAGS += -std=f2003 -fimplicit-none -pedantic -O0 -g
FFLAGS += -fcheck=all -fbounds-check -finit-real=snan
FFLAGS += -cpp -J$(OBJ_DIR) -I$(OBJ_DIR) -I$(SRC_DIR)

OBJS := \
	$(OBJ_DIR)/setup_stub.o \
	$(OBJ_DIR)/parallelism_stub.o \
	$(OBJ_DIR)/mpi_stub.o \
	$(OBJ_DIR)/plot_stub.o \
	$(OBJ_DIR)/vtk_stub.o \
	$(OBJ_DIR)/my_mpi_stub.o \
	$(OBJ_DIR)/solution_output.o \
	$(OBJ_DIR)/test_solution_output.o

$(OBJ_DIR):
	mkdir -p $@

$(OBJ_DIR)/setup_stub.o: setup_stub.F90 | $(OBJ_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/parallelism_stub.o: parallelism_stub.F90 | $(OBJ_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/mpi_stub.o: mpi_stub.F90 $(OBJ_DIR)/parallelism_stub.o
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/plot_stub.o: plot_stub.F90 $(OBJ_DIR)/parallelism_stub.o
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/vtk_stub.o: vtk_stub.F90 $(OBJ_DIR)/plot_stub.o
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/my_mpi_stub.o: my_mpi_stub.F90 $(OBJ_DIR)/setup_stub.o \
		$(OBJ_DIR)/parallelism_stub.o
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/solution_output.o: $(SRC_DIR)/solution_output.F90 \
		$(OBJ_DIR)/setup_stub.o $(OBJ_DIR)/parallelism_stub.o \
		$(OBJ_DIR)/mpi_stub.o $(OBJ_DIR)/plot_stub.o $(OBJ_DIR)/vtk_stub.o \
		$(OBJ_DIR)/my_mpi_stub.o
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/test_solution_output.o: test_solution_output.F90 \
		$(OBJ_DIR)/solution_output.o
	$(FC) $(FFLAGS) -c $< -o $@

$(ERROR_CONTRACT_OBJ): solution_output_error_contract_probe.F90 \
		$(OBJ_DIR)/solution_output.o
	$(FC) $(FFLAGS) -c $< -o $@

$(TEST_NAME): $(OBJS)
	$(FC) $(FFLAGS) -o $@ $^

$(ERROR_CONTRACT_NAME): \
		$(filter-out $(OBJ_DIR)/test_solution_output.o,$(OBJS)) \
		$(ERROR_CONTRACT_OBJ)
	$(FC) $(FFLAGS) -o $@ $^

all: $(TEST_NAME)

tests: all

run-positive: $(TEST_NAME)
	$(TIMEOUT) ./$(TEST_NAME) positive

run-mpi-failure: $(TEST_NAME)
	FAULT_TIMEOUT=10s bash ./run_solution_output_failures.sh \
		./$(TEST_NAME) $(ERROR_CONTRACT_NAME)

run: run-positive run-mpi-failure

ifdef REAL_INTEGRATION_ENABLED
real-library:
	+$(MAKE) --no-print-directory -j1 -C $(SRC_DIR) \
		CONFIG='$(CONFIG_PATH)' BUILD_ROOT='$(BUILD_ROOT_PATH)' \
		COMPILER='$(MPIFC)' MPIFC='$(MPIFC)' library

$(REAL_OBJ_DIR_PATH):
	mkdir -p $@

$(REAL_PROBE_OBJ): solution_output_mpi_probe.F90 GNUmakefile real-library \
		| $(REAL_OBJ_DIR_PATH)
	$(MPIFC) $(REAL_FFLAGS) -c $< -o $@

$(REAL_PROBE): $(REAL_PROBE_OBJ) real-library
	$(MPIFC) $(REAL_LDFLAGS) -o $@ $(REAL_PROBE_OBJ) \
		$(CORE_LIBRARY) $(USER_LIB)

real-integration: $(REAL_PROBE)

run-real-integration-vtk: REQUIRE_VTK_READER := 1

run-real-integration run-real-integration-vtk run-integration: $(REAL_PROBE)
	MPIEXEC='$(MPIEXEC)' MPIEXEC_FLAGS='$(MPIEXEC_FLAGS)' \
	MPI_NP_FLAG='$(MPI_NP_FLAG)' PYTHON='$(PYTHON)' \
	REQUIRE_VTK_READER='$(REQUIRE_VTK_READER)' \
	VTK_PYTHON='$(VTK_PYTHON)' VTK_VERIFIER='$(abspath $(VTK_VERIFIER))' \
	PROBE='$(abspath $(REAL_PROBE))' \
	VERIFIER='$(abspath verify_solution_output_vti.py)' \
	SOLUTION_OUTPUT_CASES='$(SOLUTION_OUTPUT_CASES)' \
	SOLUTION_OUTPUT_DEGREES='$(SOLUTION_OUTPUT_DEGREES)' \
	SOLUTION_OUTPUT_DEGREE_CASES='$(SOLUTION_OUTPUT_DEGREE_CASES)' \
	SOLUTION_OUTPUT_FAILURE_GRID='$(SOLUTION_OUTPUT_FAILURE_GRID)' \
	SOLUTION_OUTPUT_FAILURE_OMP_THREADS='$(SOLUTION_OUTPUT_FAILURE_OMP_THREADS)' \
	SOLUTION_OUTPUT_TIMEOUT='$(SOLUTION_OUTPUT_TIMEOUT)' \
	SOLUTION_OUTPUT_ARTIFACT_ROOT='$(SOLUTION_OUTPUT_ARTIFACT_ROOT)' \
	bash ./run_solution_output_integration.sh
endif

clean:
	$(RM) $(OBJS) $(ERROR_CONTRACT_OBJ) $(OBJ_DIR)/*.mod \
		$(TEST_NAME) $(ERROR_CONTRACT_NAME) $(REAL_PROBE_OBJ) \
		$(REAL_PROBE)
	@rmdir -- '$(REAL_OBJ_DIR_PATH)' 2>/dev/null || :
