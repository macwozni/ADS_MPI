.DEFAULT_GOAL := all

.NOTPARALLEL:

.PHONY: all tests real-library driver run run-source-balance \
	run-driver-matrix run-driver-matrix-acknowledge-boundary-blocker clean

ROOT_DIR      := $(abspath ../..)
CONFIG        ?= $(ROOT_DIR)/m_options
CONFIG_PATH   := $(abspath $(CONFIG))
include $(CONFIG_PATH)

SRC_DIR       ?= $(ROOT_DIR)/src
PROBLEM_DIR   ?= $(ROOT_DIR)/problems/igrm_eirksson
SCHEME_SOURCE := ../../problems/igrm_eirksson/transient_scheme.F90
BUILD_ROOT    ?= /tmp/mpi-ads-eriksson-test-build
BUILD_PATH    := $(abspath $(BUILD_ROOT))
TEST_BUILD    ?= /tmp/mpi-ads-eriksson-direct-tests
TEST_PATH     := $(abspath $(TEST_BUILD))
OBJ_DIR       := $(TEST_PATH)/obj
CORE_LIBRARY  := $(BUILD_PATH)/LIB/libads.a
DRIVER        := $(BUILD_PATH)/EXEC/igrm_eirksson
TEST_NAME     := $(TEST_PATH)/test_igrm_eirksson_solver
MPIEXEC       ?= /opt/lib/mpich-5.0.0/bin/mpiexec
MPIFC         ?= /opt/lib/mpich-5.0.0/bin/mpif90
MPIEXEC_FLAGS ?=
MPI_NP_FLAG   ?= -n
TIMEOUT       ?= timeout 240s
PYTHON        ?= python3

MODULE_OUTPUT ?= -J.
ifneq ($(filter -J.%,$(MODULE_OUTPUT)),)
MODULE_FLAGS := -J$(OBJ_DIR)
else ifneq ($(filter -module,$(MODULE_OUTPUT)),)
MODULE_FLAGS := -module $(OBJ_DIR)
else
MODULE_FLAGS := $(MODULE_OUTPUT)
endif

TEST_FFLAGS := $(DIALECT) $(BUILD_OPTS) $(INCLUDE) $(COVERAGE_FLAGS) \
	$(MODULE_FLAGS) -I$(OBJ_DIR) -I$(BUILD_PATH) -I$(SRC_DIR) \
	-I$(PROBLEM_DIR)
TEST_LDFLAGS := $(DIALECT) $(BUILD_OPTS) $(COVERAGE_FLAGS)

INPUT_OBJ     := $(OBJ_DIR)/input_data.o
RHS_OBJ       := $(OBJ_DIR)/RHS_fun.o
SCHEME_OBJ    := $(OBJ_DIR)/transient_scheme.o
TEST_OBJ      := $(OBJ_DIR)/test_igrm_eirksson_solver.o

$(OBJ_DIR):
	mkdir -p $@

real-library:
	+$(MAKE) --no-print-directory -j1 -C $(SRC_DIR) \
		CONFIG='$(CONFIG_PATH)' BUILD_ROOT='$(BUILD_PATH)' \
		COMPILER='$(MPIFC)' MPIFC='$(MPIFC)' library

$(INPUT_OBJ): $(PROBLEM_DIR)/input_data.F90 real-library | $(OBJ_DIR)
	$(MPIFC) $(TEST_FFLAGS) -c $< -o $@

$(RHS_OBJ): $(PROBLEM_DIR)/RHS_fun.F90 $(INPUT_OBJ)
	$(MPIFC) $(TEST_FFLAGS) -c $< -o $@

$(SCHEME_OBJ): $(SCHEME_SOURCE) $(INPUT_OBJ) $(RHS_OBJ)
	$(MPIFC) $(TEST_FFLAGS) -c $< -o $@

$(TEST_OBJ): test_igrm_eirksson_solver.F90 $(SCHEME_OBJ)
	$(MPIFC) $(TEST_FFLAGS) -c $< -o $@

$(TEST_NAME): $(INPUT_OBJ) $(RHS_OBJ) $(SCHEME_OBJ) $(TEST_OBJ)
	$(MPIFC) $(TEST_LDFLAGS) -o $@ $^ $(CORE_LIBRARY) $(USER_LIB)

driver: real-library
	+$(MAKE) --no-print-directory -j1 -C $(PROBLEM_DIR) \
		CONFIG='$(CONFIG_PATH)' BUILD_ROOT='$(BUILD_PATH)' \
		EXEC_DIR='$(BUILD_PATH)/EXEC' \
		PROBLEM_OBJ_DIR='$(BUILD_PATH)/igrm-eirksson-obj' \
		COMPILER='$(MPIFC)' MPIFC='$(MPIFC)' build

all: $(TEST_NAME) driver

tests: all

run-source-balance: $(TEST_NAME)
	env ASAN_OPTIONS=detect_leaks=0 OMP_DYNAMIC=FALSE OMP_NUM_THREADS=1 \
		$(TIMEOUT) $(MPIEXEC) $(MPIEXEC_FLAGS) $(MPI_NP_FLAG) 1 \
		$(TEST_NAME)

run-driver-matrix: driver verify_eriksson_transient.py
	$(PYTHON) -B verify_eriksson_transient.py \
		--driver '$(DRIVER)' --mpiexec '$(MPIEXEC)' \
		--timeout-seconds 240

run-driver-matrix-acknowledge-boundary-blocker: driver verify_eriksson_transient.py
	$(PYTHON) -B verify_eriksson_transient.py \
		--driver '$(DRIVER)' --mpiexec '$(MPIEXEC)' \
		--timeout-seconds 240 --allow-known-boundary-blocker

run: run-source-balance run-driver-matrix

clean:
	$(RM) $(INPUT_OBJ) $(RHS_OBJ) $(SCHEME_OBJ) $(TEST_OBJ) $(TEST_NAME)
