.DEFAULT_GOAL := all

.PHONY: all tests run run-analytic run-analytic-vtk clean

CONFIG      ?= ../../m_options
CONFIG_PATH := $(abspath $(CONFIG))
include $(CONFIG_PATH)

SRC_DIR     ?= ../../src
PROBLEM_DIR ?= ../../problems/igrm_pollution
MPIEXEC     ?= /opt/lib/mpich-5.0.0/bin/mpiexec
MPIFC       ?= /opt/lib/mpich-5.0.0/bin/mpif90
TIMEOUT     ?= timeout 120s
SKIP_MPI_CASES ?= 0
PYTHON      ?= python3
VTK_PYTHON  ?=
VTK_VERIFIER ?= ../vtk/verify_analytic_vtk.py

ANALYTIC_NP          ?= 1
ANALYTIC_OMP_THREADS ?= 1
ANALYTIC_PROCX       ?= $(ANALYTIC_NP)
ANALYTIC_PROCY       ?= 1
ANALYTIC_PROCZ       ?= 1
ANALYTIC_PREFIX      ?= pollution_analytic

FC        := $(MPIFC)
OBJ_DIR   := _OBJ
TEST_NAME := test_igrm_pollution_solver
ANALYTIC_NAME := pollution_vti_analytic_probe
ANALYTIC_OBJ  := $(OBJ_DIR)/pollution_vti_analytic_probe.o

FFLAGS += -std=f2003 -fimplicit-none -pedantic -cpp -pthread -O0 -g
FFLAGS += -fcheck=all -fbounds-check -fopenmp -finit-real=snan
FFLAGS += -J$(OBJ_DIR) -I$(OBJ_DIR) -I$(SRC_DIR) -I$(PROBLEM_DIR)

OBJS := \
	$(OBJ_DIR)/Setup.o \
	$(OBJ_DIR)/Interfaces.o \
	$(OBJ_DIR)/knot_vector.o \
	$(OBJ_DIR)/parallelism.o \
	$(OBJ_DIR)/gauss.o \
	$(OBJ_DIR)/basis.o \
	$(OBJ_DIR)/pollution_dpg_solver.o \
	$(OBJ_DIR)/test_igrm_pollution_solver.o

$(OBJ_DIR):
	mkdir -p $@

$(OBJ_DIR)/Setup.o: $(SRC_DIR)/Setup.F90 | $(OBJ_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/Interfaces.o: $(SRC_DIR)/Interfaces.F90 $(OBJ_DIR)/Setup.o
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/knot_vector.o: $(SRC_DIR)/knot_vector.F90 | $(OBJ_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/parallelism.o: $(SRC_DIR)/parallelism.F90 | $(OBJ_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/gauss.o: $(SRC_DIR)/gauss.F90 | $(OBJ_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/basis.o: $(SRC_DIR)/basis.F90 $(OBJ_DIR)/gauss.o
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/pollution_dpg_solver.o: $(PROBLEM_DIR)/pollution_dpg_solver.F90 \
		$(OBJ_DIR)/Interfaces.o $(OBJ_DIR)/knot_vector.o \
		$(OBJ_DIR)/parallelism.o $(OBJ_DIR)/basis.o
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/test_igrm_pollution_solver.o: test_igrm_pollution_solver.F90 \
		$(OBJ_DIR)/parallelism.o $(OBJ_DIR)/pollution_dpg_solver.o
	$(FC) $(FFLAGS) -c $< -o $@

$(ANALYTIC_OBJ): pollution_vti_analytic_probe.F90 \
		$(OBJ_DIR)/parallelism.o $(OBJ_DIR)/pollution_dpg_solver.o
	$(FC) $(FFLAGS) -c $< -o $@

$(TEST_NAME): $(OBJS)
	$(FC) $(FFLAGS) -o $@ $^ $(LAPACK_LIB) $(BLAS_LIB)

$(ANALYTIC_NAME): $(filter-out $(OBJ_DIR)/test_igrm_pollution_solver.o,$(OBJS)) \
		$(ANALYTIC_OBJ)
	$(FC) $(FFLAGS) -o $@ $^ $(LAPACK_LIB) $(BLAS_LIB)

all: $(TEST_NAME) $(ANALYTIC_NAME)

tests: all

run: all
	OMP_DYNAMIC=FALSE OMP_NUM_THREADS=1 $(TIMEOUT) \
		$(MPIEXEC) -n 1 ./$(TEST_NAME) 1
	@if [ "$(SKIP_MPI_CASES)" != "1" ]; then \
		OMP_DYNAMIC=FALSE OMP_NUM_THREADS=1 $(TIMEOUT) \
			$(MPIEXEC) -n 2 ./$(TEST_NAME) 2; \
	else \
		printf '%s\n' 'SKIP: iGRM pollution two-rank solver case'; \
	fi
	$(MAKE) --no-print-directory run-analytic

run-analytic: $(ANALYTIC_NAME)
	OMP_DYNAMIC=FALSE OMP_NUM_THREADS=$(ANALYTIC_OMP_THREADS) $(TIMEOUT) \
		$(MPIEXEC) -n $(ANALYTIC_NP) ./$(ANALYTIC_NAME) \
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
	$(RM) $(OBJS) $(ANALYTIC_OBJ) $(OBJ_DIR)/*.mod $(OBJ_DIR)/*.smod
	$(RM) $(TEST_NAME) $(ANALYTIC_NAME)
	$(RM) test_igrm_pollution_result.vti test_igrm_pollution_axes.vti
	$(RM) "$(ANALYTIC_PREFIX)_0.vti" "$(ANALYTIC_PREFIX)_1.vti"
	$(RM) "$(ANALYTIC_PREFIX)_2.vti"
