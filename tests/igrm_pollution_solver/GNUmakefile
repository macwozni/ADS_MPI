.DEFAULT_GOAL := all

.NOTPARALLEL:

.PHONY: all tests real-library run run-parallel-matrix run-analytic \
	run-analytic-vtk clean

ROOT_DIR    := $(abspath ../..)
CONFIG      ?= $(ROOT_DIR)/m_options
CONFIG_PATH := $(abspath $(CONFIG))
include $(CONFIG_PATH)

SRC_DIR        ?= $(ROOT_DIR)/src
PROBLEM_DIR    ?= $(ROOT_DIR)/problems/igrm_pollution
BUILD_ROOT     ?= $(ROOT_DIR)/mymake
BUILD_ROOT_PATH := $(abspath $(BUILD_ROOT))
CORE_LIBRARY   := $(BUILD_ROOT_PATH)/LIB/libads.a
MPIEXEC        ?= /opt/lib/mpich-5.0.0/bin/mpiexec
MPIFC          ?= /opt/lib/mpich-5.0.0/bin/mpif90
MPIEXEC_FLAGS  ?=
MPI_NP_FLAG    ?= -n
TIMEOUT        ?= timeout 180s
SKIP_MPI_CASES ?= 0
OMP_PROC_BIND  ?= close
OMP_PLACES     ?= cores
PYTHON         ?= python3
VTK_PYTHON     ?=
VTK_VERIFIER   ?= ../vtk/verify_analytic_vtk.py

ANALYTIC_NP          ?= 1
ANALYTIC_OMP_THREADS ?= 1
ANALYTIC_PROCX       ?= $(ANALYTIC_NP)
ANALYTIC_PROCY       ?= 1
ANALYTIC_PROCZ       ?= 1
ANALYTIC_PREFIX      ?= pollution_analytic

SNAPSHOT_PREFIX      ?= pollution_parallel_snapshot
ENRICHED_SNAPSHOT_PREFIX ?= pollution_enriched_snapshot
SNAPSHOT_ABS_TOL     ?= 1e-12
SNAPSHOT_REL_TOL     ?= 1e-12
SNAPSHOT_COMPARATOR  := compare_pollution_snapshots.py
SNAPSHOT_MPI1_OMP1   := $(SNAPSHOT_PREFIX)_mpi1_omp1.txt
SNAPSHOT_MPI1_OMP4   := $(SNAPSHOT_PREFIX)_mpi1_omp4.txt
SNAPSHOT_MPI2_OMP1   := $(SNAPSHOT_PREFIX)_mpi2_omp1.txt
SNAPSHOT_MPI4_OMP1   := $(SNAPSHOT_PREFIX)_mpi4_omp1.txt
SNAPSHOT_MPI2_OMP2   := $(SNAPSHOT_PREFIX)_mpi2_omp2.txt
SNAPSHOT_FILES       := $(SNAPSHOT_MPI1_OMP1) $(SNAPSHOT_MPI1_OMP4) \
	$(SNAPSHOT_MPI2_OMP1) $(SNAPSHOT_MPI4_OMP1) $(SNAPSHOT_MPI2_OMP2)
ENRICHED_MPI1_OMP1   := $(ENRICHED_SNAPSHOT_PREFIX)_mpi1_omp1.txt
ENRICHED_MPI1_OMP4   := $(ENRICHED_SNAPSHOT_PREFIX)_mpi1_omp4.txt
ENRICHED_MPI2_OMP1   := $(ENRICHED_SNAPSHOT_PREFIX)_mpi2_omp1.txt
ENRICHED_MPI4_OMP1   := $(ENRICHED_SNAPSHOT_PREFIX)_mpi4_omp1.txt
ENRICHED_MPI2_OMP2   := $(ENRICHED_SNAPSHOT_PREFIX)_mpi2_omp2.txt
ENRICHED_SNAPSHOT_FILES := $(ENRICHED_MPI1_OMP1) $(ENRICHED_MPI1_OMP4) \
	$(ENRICHED_MPI2_OMP1) $(ENRICHED_MPI4_OMP1) $(ENRICHED_MPI2_OMP2)
ALL_SNAPSHOT_FILES   := $(SNAPSHOT_FILES) $(ENRICHED_SNAPSHOT_FILES)

OBJ_DIR       := _OBJ
TEST_NAME     := test_igrm_pollution_solver
ANALYTIC_NAME := pollution_vti_analytic_probe
SOLVER_OBJ    := $(OBJ_DIR)/pollution_dpg_solver.o
TEST_OBJ      := $(OBJ_DIR)/test_igrm_pollution_solver.o
ANALYTIC_OBJ  := $(OBJ_DIR)/pollution_vti_analytic_probe.o

MODULE_OUTPUT ?= -J.
ifneq ($(filter -J.%,$(MODULE_OUTPUT)),)
MODULE_FLAGS := -J$(OBJ_DIR)
else ifneq ($(filter -module,$(MODULE_OUTPUT)),)
MODULE_FLAGS := -module $(OBJ_DIR)
else
MODULE_FLAGS := $(MODULE_OUTPUT)
endif

TEST_FFLAGS := $(DIALECT) $(BUILD_OPTS) $(INCLUDE) $(COVERAGE_FLAGS) \
	$(MODULE_FLAGS) -I$(OBJ_DIR) -I$(BUILD_ROOT_PATH) \
	-I$(SRC_DIR) -I$(PROBLEM_DIR)
TEST_LDFLAGS := $(DIALECT) $(BUILD_OPTS) $(COVERAGE_FLAGS)

$(OBJ_DIR):
	mkdir -p $@

# The distributed solver exercises the production ADS/MUMPS path.  Building
# a hand-picked subset of core objects would hide module and link regressions.
real-library:
	+$(MAKE) --no-print-directory -j1 -C $(SRC_DIR) \
		CONFIG='$(CONFIG_PATH)' BUILD_ROOT='$(BUILD_ROOT_PATH)' \
		COMPILER='$(MPIFC)' MPIFC='$(MPIFC)' library

$(SOLVER_OBJ): $(PROBLEM_DIR)/pollution_dpg_solver.F90 real-library \
		| $(OBJ_DIR)
	$(MPIFC) $(TEST_FFLAGS) -c $< -o $@

$(TEST_OBJ): test_igrm_pollution_solver.F90 $(SOLVER_OBJ)
	$(MPIFC) $(TEST_FFLAGS) -c $< -o $@

$(ANALYTIC_OBJ): pollution_vti_analytic_probe.F90 $(SOLVER_OBJ)
	$(MPIFC) $(TEST_FFLAGS) -c $< -o $@

$(TEST_NAME): $(SOLVER_OBJ) $(TEST_OBJ)
	$(MPIFC) $(TEST_LDFLAGS) -o $@ $^ \
		$(CORE_LIBRARY) $(USER_LIB)

$(ANALYTIC_NAME): $(SOLVER_OBJ) $(ANALYTIC_OBJ)
	$(MPIFC) $(TEST_LDFLAGS) -o $@ $^ \
		$(CORE_LIBRARY) $(USER_LIB)

all: $(TEST_NAME) $(ANALYTIC_NAME)

tests: all

# Every row executes the independent hard-coded oracles and writes one v1
# snapshot for both the equal-space and enriched H1-DPG cases.  The explicit
# comparisons below check each complete final tensor and sampled field against
# MPI=1/OMP=1.  The three phase_l2 entries are diagnostic norms only; they are
# not snapshots of the three complete intermediate tensors.  A 1e-12
# mixed tolerance is about 4500 binary64 epsilons: strict enough to expose
# solver drift while permitting harmless MPI/OpenMP reduction reordering.
run-parallel-matrix: $(TEST_NAME) $(SNAPSHOT_COMPARATOR)
	$(RM) $(ALL_SNAPSHOT_FILES)
	env ASAN_OPTIONS=detect_leaks=0 OMP_DYNAMIC=FALSE OMP_NUM_THREADS=1 \
		OMP_PROC_BIND='$(OMP_PROC_BIND)' OMP_PLACES='$(OMP_PLACES)' \
		$(TIMEOUT) $(MPIEXEC) $(MPIEXEC_FLAGS) $(MPI_NP_FLAG) 1 \
		./$(TEST_NAME) 1 1 1 1 "$(SNAPSHOT_MPI1_OMP1)" \
		"$(ENRICHED_MPI1_OMP1)"
	env ASAN_OPTIONS=detect_leaks=0 OMP_DYNAMIC=FALSE OMP_NUM_THREADS=4 \
		OMP_PROC_BIND='$(OMP_PROC_BIND)' OMP_PLACES='$(OMP_PLACES)' \
		$(TIMEOUT) $(MPIEXEC) $(MPIEXEC_FLAGS) $(MPI_NP_FLAG) 1 \
		./$(TEST_NAME) 1 1 1 4 "$(SNAPSHOT_MPI1_OMP4)" \
		"$(ENRICHED_MPI1_OMP4)"
	@set -eu; if [ "$(SKIP_MPI_CASES)" != "1" ]; then \
		env ASAN_OPTIONS=detect_leaks=0 OMP_DYNAMIC=FALSE OMP_NUM_THREADS=1 \
			OMP_PROC_BIND='$(OMP_PROC_BIND)' OMP_PLACES='$(OMP_PLACES)' \
			$(TIMEOUT) $(MPIEXEC) $(MPIEXEC_FLAGS) $(MPI_NP_FLAG) 2 \
			./$(TEST_NAME) 2 1 1 1 "$(SNAPSHOT_MPI2_OMP1)" \
			"$(ENRICHED_MPI2_OMP1)"; \
		env ASAN_OPTIONS=detect_leaks=0 OMP_DYNAMIC=FALSE OMP_NUM_THREADS=1 \
			OMP_PROC_BIND='$(OMP_PROC_BIND)' OMP_PLACES='$(OMP_PLACES)' \
			$(TIMEOUT) $(MPIEXEC) $(MPIEXEC_FLAGS) $(MPI_NP_FLAG) 4 \
			./$(TEST_NAME) 1 2 2 1 "$(SNAPSHOT_MPI4_OMP1)" \
			"$(ENRICHED_MPI4_OMP1)"; \
		env ASAN_OPTIONS=detect_leaks=0 OMP_DYNAMIC=FALSE OMP_NUM_THREADS=2 \
			OMP_PROC_BIND='$(OMP_PROC_BIND)' OMP_PLACES='$(OMP_PLACES)' \
			$(TIMEOUT) $(MPIEXEC) $(MPIEXEC_FLAGS) $(MPI_NP_FLAG) 2 \
			./$(TEST_NAME) 2 1 1 2 "$(SNAPSHOT_MPI2_OMP2)" \
			"$(ENRICHED_MPI2_OMP2)"; \
		$(PYTHON) -B $(SNAPSHOT_COMPARATOR) \
			--abs-tol $(SNAPSHOT_ABS_TOL) --rel-tol $(SNAPSHOT_REL_TOL) \
			"$(SNAPSHOT_MPI1_OMP1)" "$(SNAPSHOT_MPI1_OMP4)" \
			"$(SNAPSHOT_MPI2_OMP1)" "$(SNAPSHOT_MPI4_OMP1)" \
			"$(SNAPSHOT_MPI2_OMP2)"; \
		$(PYTHON) -B $(SNAPSHOT_COMPARATOR) \
			--abs-tol $(SNAPSHOT_ABS_TOL) --rel-tol $(SNAPSHOT_REL_TOL) \
			"$(ENRICHED_MPI1_OMP1)" "$(ENRICHED_MPI1_OMP4)" \
			"$(ENRICHED_MPI2_OMP1)" "$(ENRICHED_MPI4_OMP1)" \
			"$(ENRICHED_MPI2_OMP2)"; \
	else \
		printf '%s\n' 'SKIP: iGRM pollution multi-rank matrix cases'; \
		$(PYTHON) -B $(SNAPSHOT_COMPARATOR) \
			--abs-tol $(SNAPSHOT_ABS_TOL) --rel-tol $(SNAPSHOT_REL_TOL) \
			"$(SNAPSHOT_MPI1_OMP1)" "$(SNAPSHOT_MPI1_OMP4)"; \
		$(PYTHON) -B $(SNAPSHOT_COMPARATOR) \
			--abs-tol $(SNAPSHOT_ABS_TOL) --rel-tol $(SNAPSHOT_REL_TOL) \
			"$(ENRICHED_MPI1_OMP1)" "$(ENRICHED_MPI1_OMP4)"; \
	fi

run: run-parallel-matrix run-analytic

run-analytic: $(ANALYTIC_NAME)
	env ASAN_OPTIONS=detect_leaks=0 OMP_DYNAMIC=FALSE \
		OMP_NUM_THREADS=$(ANALYTIC_OMP_THREADS) \
		OMP_PROC_BIND='$(OMP_PROC_BIND)' OMP_PLACES='$(OMP_PLACES)' \
		$(TIMEOUT) $(MPIEXEC) $(MPIEXEC_FLAGS) $(MPI_NP_FLAG) \
		$(ANALYTIC_NP) ./$(ANALYTIC_NAME) \
		$(ANALYTIC_PROCX) $(ANALYTIC_PROCY) $(ANALYTIC_PROCZ) \
		"$(ANALYTIC_PREFIX)"
	$(PYTHON) verify_pollution_vti.py "$(ANALYTIC_PREFIX)_0.vti" \
		"$(ANALYTIC_PREFIX)_1.vti" "$(ANALYTIC_PREFIX)_2.vti"

run-analytic-vtk:
	@if [ -z "$(VTK_PYTHON)" ]; then \
		printf '%s\n' 'NOT RUN: set VTK_PYTHON to a Python interpreter with vtkmodules' >&2; \
		exit 2; \
	fi
	@if ! "$(VTK_PYTHON)" -B -c 'import vtkmodules.vtkIOXML' >/dev/null 2>&1; then \
		printf '%s\n' 'NOT RUN: VTK_PYTHON cannot import vtkmodules.vtkIOXML' >&2; \
		exit 2; \
	fi
	$(MAKE) --no-print-directory run-analytic
	PYTHONDONTWRITEBYTECODE=1 "$(VTK_PYTHON)" -B "$(VTK_VERIFIER)" \
		pollution "$(ANALYTIC_PREFIX)"

clean:
	$(RM) $(SOLVER_OBJ) $(TEST_OBJ) $(ANALYTIC_OBJ)
	$(RM) $(OBJ_DIR)/*.mod $(OBJ_DIR)/*.smod
	$(RM) $(TEST_NAME) $(ANALYTIC_NAME)
	$(RM) test_igrm_pollution_result.vti test_igrm_pollution_axes.vti
	$(RM) $(ALL_SNAPSHOT_FILES)
	$(RM) "$(ANALYTIC_PREFIX)_0.vti" "$(ANALYTIC_PREFIX)_1.vti"
	$(RM) "$(ANALYTIC_PREFIX)_2.vti"
	@rmdir -- '$(OBJ_DIR)' 2>/dev/null || :
