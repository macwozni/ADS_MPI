.DEFAULT_GOAL := all

.NOTPARALLEL:

.PHONY: all tests real-library run clean

ROOT_DIR      := $(abspath ../..)
CONFIG        ?= $(ROOT_DIR)/m_options
CONFIG_PATH   := $(abspath $(CONFIG))
include $(CONFIG_PATH)

SRC_DIR       ?= $(ROOT_DIR)/src
PROBLEM_DIR   ?= $(ROOT_DIR)/problems/igrm_eirksson
DIAGNOSTICS_SOURCE := ../../problems/igrm_eirksson/diagnostics.F90
BUILD_ROOT    ?= /tmp/mpi-ads-eriksson-test-build
BUILD_PATH    := $(abspath $(BUILD_ROOT))
TEST_BUILD    ?= /tmp/mpi-ads-eriksson-diagnostics-tests
TEST_PATH     := $(abspath $(TEST_BUILD))
OBJ_DIR       := $(TEST_PATH)/obj
CORE_LIBRARY  := $(BUILD_PATH)/LIB/libads.a
TEST_NAME     := $(TEST_PATH)/test_igrm_eirksson_diagnostics
MPIFC         ?= /opt/lib/mpich-5.0.0/bin/mpif90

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

INPUT_OBJ       := $(OBJ_DIR)/input_data.o
RHS_OBJ         := $(OBJ_DIR)/RHS_fun.o
DIAGNOSTICS_OBJ := $(OBJ_DIR)/diagnostics.o
TEST_OBJ        := $(OBJ_DIR)/test_igrm_eirksson_diagnostics.o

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

$(DIAGNOSTICS_OBJ): $(DIAGNOSTICS_SOURCE) $(INPUT_OBJ) $(RHS_OBJ)
	$(MPIFC) $(TEST_FFLAGS) -c $< -o $@

$(TEST_OBJ): test_igrm_eirksson_diagnostics.F90 $(DIAGNOSTICS_OBJ)
	$(MPIFC) $(TEST_FFLAGS) -c $< -o $@

$(TEST_NAME): $(INPUT_OBJ) $(RHS_OBJ) $(DIAGNOSTICS_OBJ) $(TEST_OBJ)
	$(MPIFC) $(TEST_LDFLAGS) -o $@ $^ $(CORE_LIBRARY) $(USER_LIB)

all: $(TEST_NAME)

tests: all

run: $(TEST_NAME)
	env ASAN_OPTIONS=detect_leaks=0 \
		ADS_ERIKSSON_TEST_TRUE=1 ADS_ERIKSSON_TEST_FALSE=0 \
		ADS_ERIKSSON_TEST_INVALID=invalid $(TEST_NAME)

clean:
	$(RM) $(INPUT_OBJ) $(RHS_OBJ) $(DIAGNOSTICS_OBJ) $(TEST_OBJ) $(TEST_NAME)
