# -------------------------------------------------------------------
# vicfsi Makefile (adapted to use libaztec.a and Intel oneAPI MKL)
# -------------------------------------------------------------------

VERSION          = 5.07_e   # 5.03 bug fixed (res2 in solve_ad)

EXE =  vicfsi_${VERSION}

SOLID_DIR    = simplex
AZLIBDIR = /home/sarkan3/apps/aztec/lib
AZINCDIR = /home/sarkan3/apps/aztec/lib
FINC = -I$(AZINCDIR)
FFLAGS = -O3 $(FINC)

OBJ= AMODULES.o			\
	PMODULES.o			\
	MAIN.o                          \
	CORE_GRID.o                     \
	BOUNDARY_MARKER_INIT.o		\
	GCM_MEMORY_ALLOCATE.o		\
	CORE_MEMORY_ALLOCATE.o          \
	BOUNDARY_SET_ARCLENGTH_NORM.o   \
	BOUNDARY_IBLANK_FAST.o          \
	GCM_SET_BOUNDARY.o              \
	GCM_INTERCEPT_KERNELS_UNSTRUC.o        \
	BOUNDARY_MARKER_VEL.o           \
	BOUNDARY_MOVE.o                 \
	CORE_TIME_STEP.o                \
	CORE_FRAC_STEP_ROUTINES.o       \
	CORE_SET_SOLVERS.o              \
	CORE_SOLVE_AD.o                 \
	CORE_AD_AZTEC.o                 \
	CORE_PO_AZTEC.o                 \
	CORE_TDMA.o                     \
	GCM_BODYINTERCEPT_VALUES.o      \
	CORE_SET_OUTER_BC.o             \
	GCM_GHOSTCELL_UPDATE.o          \
        UTIL_GENERAL.o                  \
	UTIL_DRAG_LIFT.o                \
	UTIL_PROBE.o					\
	CORE_AZ.o						\
	PARALLEL_INIT.o					\
	FSI_INTERFACE.o					\
	POSE_BODIES_INIT.o

SOLID_OBJS   = $(SOLID_DIR)/*.o

# -------------------------------------------------------------------
# Compilers / flags
# -------------------------------------------------------------------
# Use Intel MPI Fortran wrapper for compiling Fortran
FC              = mpiifx

# optimization flags for compile and link
FFLAGS          = -O3
LDFLAGS2        = -O3

# -------------------------------------------------------------------
# Aztec and MKL library settings
# -------------------------------------------------------------------
# Aztec library / include
AZLIBDIR ?= /home/sarkan3/apps/aztec/lib
AZINCDIR ?= /home/sarkan3/apps/aztec/lib
FINC = -I$(AZINCDIR)
FFLAGS = -O3 $(FINC)

# Link against the built libaztec.a (canonical name: libaztec.a -> -laztec)
AZLIBS       = -I$(AZINCDIR) -L$(AZLIBDIR) -laztec

# MKL (Intel oneAPI)
# Make sure to run: source /opt/intel/oneapi/setvars.sh  (or your oneAPI install path)
MKLROOT ?= $(ONEAPI_ROOT)/mkl/latest

# LP64 sequential MKL linking (simple & portable). If you prefer threaded MKL,
# swap *_sequential with _intel_thread and add -liomp5 and compile with -qopenmp.
MKLLIBS = -Wl,--start-group \
         -L$(MKLROOT)/lib/intel64 -lmkl_intel_lp64 -lmkl_core -lmkl_sequential \
         -Wl,--end-group -lpthread -lm -ldl

GEN_LIBS     = $(AZLIBS) $(MKLLIBS)
LDFLAGS      = $(LDFLAGS2) $(GEN_LIBS)

# -------------------------------------------------------------------
# Build rules
# -------------------------------------------------------------------

all: $(EXE)

# Rules to build Fortran source files (.F90 -> .o)
# Use FC wrapper for Fortran compilation.
%.o: %.F90
	$(FC) $(FFLAGS) -c $< -o $@

# Build the 'solid' subdirectory
solid:
	(cd $(SOLID_DIR); make)

# Link the final executable
${EXE}: $(OBJ) solid
	$(FC) $(OBJ) $(SOLID_OBJS) $(LDFLAGS) -o ${EXE}

# Clean
clean:
	@echo "cleaning ..."
	-rm -f $(OBJ) *.mod $(EXE)
	(cd $(SOLID_DIR); make clean)

.PHONY: all clean solid

