.DEFAULT_GOAL := all

.PHONY: all tests run run-analytic run-analytic-vtk clean

CONFIG      ?= ../../m_options
CONFIG_PATH := $(abspath $(CONFIG))
include $(CONFIG_PATH)

SRC_DIR     ?= ../../src
PROBLEM_DIR ?= ../../problems/igrm_stokes
MUMPS_DIR   ?= /opt/lib/MUMPS_5.8.2
MPIEXEC     ?= /opt/lib/mpich-5.0.0/bin/mpiexec
MPIFC       ?= /opt/lib/mpich-5.0.0/bin/mpif90
TIMEOUT     ?= timeout 120s
PYTHON      ?= python3
VTK_PYTHON  ?=
VTK_VERIFIER ?= ../vtk/verify_analytic_vtk.py

ANALYTIC_NP          ?= 1
ANALYTIC_OMP_THREADS ?= 1
ANALYTIC_PROCX       ?= $(ANALYTIC_NP)
ANALYTIC_PROCY       ?= 1
ANALYTIC_PROCZ       ?= 1
ANALYTIC_OUTPUT      ?= stokes_analytic.vti

FC        := $(MPIFC)
OBJ_DIR   := _OBJ
TEST_NAME := test_igrm_stokes_solver
ANALYTIC_NAME := stokes_vti_analytic_probe
ANALYTIC_OBJ  := $(OBJ_DIR)/stokes_vti_analytic_probe.o

FFLAGS += -std=f2003 -fimplicit-none -pedantic -cpp -O0 -g
FFLAGS += -fcheck=all -fbounds-check -fopenmp -finit-real=snan
FFLAGS += -J$(OBJ_DIR) -I$(OBJ_DIR) -I$(SRC_DIR) -I$(PROBLEM_DIR)
FFLAGS += -I$(MUMPS_DIR)/include

OBJS := \
	$(OBJ_DIR)/Setup.o \
	$(OBJ_DIR)/Interfaces.o \
	$(OBJ_DIR)/knot_vector.o \
	$(OBJ_DIR)/parallelism.o \
	$(OBJ_DIR)/gauss.o \
	$(OBJ_DIR)/basis.o \
	$(OBJ_DIR)/sparse.o \
	$(OBJ_DIR)/mumps_solver.o \
	$(OBJ_DIR)/igrm_stokes_solver.o \
	$(OBJ_DIR)/test_igrm_stokes_solver.o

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

$(OBJ_DIR)/sparse.o: $(SRC_DIR)/sparse.F90 \
		$(MUMPS_DIR)/include/dmumps_struc.h | $(OBJ_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/mumps_solver.o: $(SRC_DIR)/mumps_solver.F90 \
		$(OBJ_DIR)/sparse.o $(MUMPS_DIR)/include/dmumps_struc.h
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/igrm_stokes_solver.o: $(PROBLEM_DIR)/igrm_stokes_solver.F90 \
		$(OBJ_DIR)/Setup.o $(OBJ_DIR)/Interfaces.o \
		$(OBJ_DIR)/knot_vector.o $(OBJ_DIR)/parallelism.o \
		$(OBJ_DIR)/basis.o $(OBJ_DIR)/sparse.o $(OBJ_DIR)/mumps_solver.o
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/test_igrm_stokes_solver.o: test_igrm_stokes_solver.F90 \
		$(OBJ_DIR)/parallelism.o $(OBJ_DIR)/sparse.o \
		$(OBJ_DIR)/igrm_stokes_solver.o
	$(FC) $(FFLAGS) -c $< -o $@

$(ANALYTIC_OBJ): stokes_vti_analytic_probe.F90 \
		$(OBJ_DIR)/parallelism.o $(OBJ_DIR)/igrm_stokes_solver.o
	$(FC) $(FFLAGS) -c $< -o $@

$(TEST_NAME): $(OBJS)
	$(FC) $(FFLAGS) -o $@ $^ $(USER_LIB)

$(ANALYTIC_NAME): $(filter-out $(OBJ_DIR)/test_igrm_stokes_solver.o,$(OBJS)) \
		$(ANALYTIC_OBJ)
	$(FC) $(FFLAGS) -o $@ $^ $(USER_LIB)

all: $(TEST_NAME) $(ANALYTIC_NAME)

tests: all

run: all
	OMP_DYNAMIC=FALSE OMP_NUM_THREADS=1 $(TIMEOUT) \
		$(MPIEXEC) -n 1 ./$(TEST_NAME) 1
	OMP_DYNAMIC=FALSE OMP_NUM_THREADS=1 $(TIMEOUT) \
		$(MPIEXEC) -n 2 ./$(TEST_NAME) 2
	$(MAKE) --no-print-directory run-analytic

run-analytic: $(ANALYTIC_NAME)
	OMP_DYNAMIC=FALSE OMP_NUM_THREADS=$(ANALYTIC_OMP_THREADS) $(TIMEOUT) \
		$(MPIEXEC) -n $(ANALYTIC_NP) ./$(ANALYTIC_NAME) \
		$(ANALYTIC_PROCX) $(ANALYTIC_PROCY) $(ANALYTIC_PROCZ) \
		"$(ANALYTIC_OUTPUT)"
	$(PYTHON) verify_stokes_vti.py "$(ANALYTIC_OUTPUT)"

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
		stokes "$(ANALYTIC_OUTPUT)"

clean:
	$(RM) $(OBJS) $(ANALYTIC_OBJ) $(OBJ_DIR)/*.mod $(OBJ_DIR)/*.smod
	$(RM) $(TEST_NAME) $(ANALYTIC_NAME)
	$(RM) test_igrm_stokes_result.vti "$(ANALYTIC_OUTPUT)"
