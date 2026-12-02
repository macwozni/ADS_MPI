.DEFAULT_GOAL := all

.NOTPARALLEL:

.PHONY: all tests run clean

ROOT_DIR    := $(abspath ../..)
CONFIG      ?= $(ROOT_DIR)/m_options
CONFIG_PATH := $(abspath $(CONFIG))
include $(CONFIG_PATH)

PROBLEM_DIR ?= $(ROOT_DIR)/problems/igrm_stokes
MODEL_SOURCE := ../../problems/igrm_stokes/transient_model.F90
TEST_BUILD  ?= /tmp/mpi-ads-stokes-transient-model-tests
TEST_PATH   := $(abspath $(TEST_BUILD))
OBJ_DIR     := $(TEST_PATH)/obj
TEST_NAME   := $(TEST_PATH)/test_igrm_stokes_transient_model
PYTHON      ?= python3

MODULE_OUTPUT ?= -J.
ifneq ($(filter -J.%,$(MODULE_OUTPUT)),)
MODULE_FLAGS := -J$(OBJ_DIR)
else ifneq ($(filter -module,$(MODULE_OUTPUT)),)
MODULE_FLAGS := -module $(OBJ_DIR)
else
MODULE_FLAGS := $(MODULE_OUTPUT)
endif

TEST_FFLAGS := $(DIALECT) $(BUILD_OPTS) $(COVERAGE_FLAGS) \
	$(MODULE_FLAGS) -I$(OBJ_DIR) -I$(PROBLEM_DIR)
TEST_LDFLAGS := $(DIALECT) $(BUILD_OPTS) $(COVERAGE_FLAGS)

MODEL_OBJ := $(OBJ_DIR)/transient_model.o
TEST_OBJ  := $(OBJ_DIR)/test_igrm_stokes_transient_model.o

$(OBJ_DIR):
	mkdir -p $@

$(MODEL_OBJ): $(MODEL_SOURCE) | $(OBJ_DIR)
	$(MPIFC) $(TEST_FFLAGS) -c $< -o $@

$(TEST_OBJ): test_igrm_stokes_transient_model.F90 $(MODEL_OBJ) | $(OBJ_DIR)
	$(MPIFC) $(TEST_FFLAGS) -c $< -o $@

$(TEST_NAME): $(MODEL_OBJ) $(TEST_OBJ)
	$(MPIFC) $(TEST_LDFLAGS) -o $@ $^

all: $(TEST_NAME)

tests: all

run: $(TEST_NAME)
	env ASAN_OPTIONS=detect_leaks=0 $(TEST_NAME)
	$(PYTHON) -B verify_transient_oracle.py

clean:
	$(RM) $(MODEL_OBJ) $(TEST_OBJ) $(TEST_NAME)
	$(RM) $(OBJ_DIR)/*.mod $(OBJ_DIR)/*.smod
