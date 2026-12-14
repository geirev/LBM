# ============================================================
# Default action: show build options unless CASE is specified.
# Explicit targets (e.g. clean, depend, tags) still work.
# ============================================================
ifeq ($(filter command line,$(origin CASE)),command line)
.DEFAULT_GOAL := all
else
.DEFAULT_GOAL := help
endif

.PHONY: help
help:
	@echo ""
	@echo "LBM compilation options"
	@echo "=================================================="
	@echo "Usage: make -j8 CASE=<number> [OPTION=1 ...]"
	@echo ""
	@echo "Available simulation cases (read from mod_dimensions.F90):"
	@awk -f ../bin/list_cases.awk $(SRC_DIR)/mod_dimensions.F90
	@echo ""
	@echo "Build options (defined in this Makefile):"
	@echo "  CASE=N               Select simulation case (default in source: 12, City2)"
	@echo "  CUDA=1               Enable NVIDIA CUDA Fortran (default)"
	@echo "  CUDA=0               Disable NVIDIA CUDA Fortran compilation"
	@echo "  GPU_ARCH=ccnative    Detect GPU architecture (default when CUDA enabled)"
	@echo "  GPU_ARCH=cc80        Compile for NVIDIA A100"
	@echo "  GPU_ARCH=cc120       Compile for NVIDIA RTX 5090"
	@echo "  GPU_ARCH=cc80,cc120  Compile for both architectures"
	@echo "  MPI=1                Enable MPI (mpif90 and -DMPI)"
	@echo "  MP=1                 Enable OpenMP (default)"
	@echo "  MP=0                 Disable OpenMP"
	@echo "  DP=1                 Enable double precision"
	@echo "  GFORTRAN=1           Use gfortran (automatically disables CUDA)"
	@echo "  D3Q19=1              Define D3Q19 (otherwise lattice selected by source)"
	@echo "  NETCDF=1             Enable NetCDF (-DNETCDF and library linkage)"
	@echo "  NCFDIR=PATH          NetCDF installation prefix (default: HOME)"
	@echo "  BINDIR=PATH          Installation directory (default: HOME/bin)"
	@echo ""
	@echo "Examples:"
	@echo "  make -j8 CASE=12"
	@echo "  make -j8 CASE=12 CUDA=0"
	@echo "  make -j8 CASE=12 GFORTRAN=1"
	@echo "  make -j8 CASE=2 MPI=1 GPU_ARCH=cc80"
	@echo "  make -j8 CASE=9 GPU_ARCH=cc120 DP=1"
	@echo "  make help             Show this help"
	@echo "  make clean            Remove compiled files"
	@echo ""

# Do not regenerate included makefiles when only displaying help.
# Otherwise GNU Make can rebuild source.files/depends.file before help runs.
ifeq ($(strip $(MAKECMDGOALS)),help)
SKIP_AUTO_INCLUDES := 1
else ifeq ($(strip $(MAKECMDGOALS)),)
ifneq ($(filter command line,$(origin CASE)),command line)
SKIP_AUTO_INCLUDES := 1
endif
endif

SRC_DIR := ../src
BUILD   := ../build
VPATH   := $(SRC_DIR):$(BUILD)
HOME    := $(HOME)
BINDIR  := $(HOME)/bin
NCFDIR  := $(HOME)

DEP_FILE := depends.file
SRC_FILE := source.files

.SUFFIXES:
.SUFFIXES: .o .F90 .f90 .F .f .c


##################################################################
# Determine CASE to compile
CASE ?= 12

# Enable OpenMP by default; use MP=0 to disable.
MP ?= 1

# Enable CUDA by default; use CUDA=0 to disable.
CUDA ?= 1


# Detect platform before selecting compiler and flags.
UNAME_S := $(shell uname -s)
UNAME_M := $(shell uname -m)
GFORTRAN ?= 0

# NVIDIA HPC SDK is not supported on macOS.
ifeq ($(UNAME_S),Darwin)
    override GFORTRAN = 1
endif

# GNU Fortran does not support CUDA Fortran.
ifeq ($(GFORTRAN),1)
    override CUDA = 0
endif

################################# COMPILER
ifeq ($(GFORTRAN),1)
LD  = gfortran
F90 = gfortran
F77 = gfortran
else
LD  = nvfortran
F90 = nvfortran
F77 = nvfortran
endif

ifdef MPI
LD  = mpif90
F90 = mpif90
F77 = mpif90
endif

##################################################################
# Detect NVIDIA GPU compute capability
# make -j8 CASE=12                 # Native GPU
# make -j8 CASE=12 GPU_ARCH=cc80           # A100
# make -j8 CASE=12 GPU_ARCH=cc120          # RTX 5090
# make -j8 CASE=12 GPU_ARCH=cc80,cc120     # Both architectures
GPU_ARCH ?= ccnative

##################################################################
# 2. COMPILER FLAG LOGIC
ifeq ($(GFORTRAN),1)
    # Base flags supported by all gfortran versions
    # Note: We use -cpp instead of -Mpreprocess for gfortran
    BASE_FLAGS = -c -Ofast -std=gnu -fimplicit-none -frecursive -Wno-tabs -fno-protect-parens -ffast-math -cpp

    ifeq ($(UNAME_S), Darwin)
        # --- MACOS SPECIFIC ---

        # 1. Fix Architecture Flag
        # Apple Silicon (arm64) needs -mcpu=native. Intel needs -march=native.
        ifeq ($(UNAME_M), arm64)
             ARCH_FLAG = -mcpu=native
        else
             ARCH_FLAG = -march=native
        endif

        # 3. Construct Final Flags
        # -fallow-argument-mismatch is CRITICAL for gfortran >= 10
        FFLAGS = $(BASE_FLAGS) $(ARCH_FLAG) -fallow-argument-mismatch -mtune=native #$(NC_FLAGS)
    else
        # --- LINUX SPECIFIC ---
        FFLAGS = $(BASE_FLAGS) -march=native -mcmodel=large
    endif

else
    # --- nvfortran and CUDA flags
    ifeq ($(CUDA),1)

        FFLAGS = -c -O2 -g -lineinfo -Mpreprocess -Mcache_align -Mlfs -mcmodel=medium \
                 -Mlarge_arrays -Mfma -traceback -Ktrap=divz,inv,ovf \
                 -gpu=lineinfo -gpu=$(GPU_ARCH),unroll,ptxinfo -Minfo=accel -cuda
    else
        FFLAGS = -c -Ofast -Mpreprocess -Mcache_align -Mlfs -mcmodel=medium -Mlarge_arrays -Mfma -fast
    endif
endif


ifdef DP
ifeq ($(GFORTRAN),1)
FFLAGS+= -DDOUBLE_PRECISION -fdefault-real-8
else
FFLAGS+= -DDOUBLE_PRECISION -r8
endif
endif

ifeq ($(GFORTRAN),1)
FFLAGS+= -DGFORTRAN
endif

ifeq ($(MP),1)
ifeq ($(GFORTRAN),1)
FFLAGS+= -fopenmp -DOPEN_MP
else
FFLAGS+= -mp  -DOPEN_MP
endif
endif

ifdef MPI
FFLAGS+= -DMPI
endif

ifdef D3Q19
FFLAGS+= -DD3Q19
endif

ifdef NETCDF
FFLAGS+= -DNETCDF
FFLAGS+= -I$(NCFDIR)/include
endif

FFLAGS += -DCASE=$(CASE)

################################# LINKFLAGS
LINKFLAGS =
ifeq ($(CUDA),1)
LINKFLAGS+= -cuda -mcmodel=medium -Mlarge_arrays -gpu=$(GPU_ARCH)
endif

ifeq ($(MP),1)
ifeq ($(GFORTRAN),1)
LINKFLAGS+= -fopenmp
else
LINKFLAGS+= -mp
endif
endif

ifdef MPI
LINKFLAGS+=
endif

F77FLG =
F90FLG =


LIBS =
ifdef DP
LIBS+= -lfftw3
else
LIBS+= -lfftw3f
endif

ifdef NETCDF
LIBS+= -L$(NCFDIR)/lib -lnetcdff
endif



# Rules for running cpp and updating files in $(BUILD) directory
.F90.o:
	@mkdir -p $(BUILD)
	@rm -f ./$(BUILD)/$*.*
	@echo
	cd $(BUILD) ; $(F90) $(FFLAGS) $(F90FLG) -o $*.o ../src/$*.F90

.F.o:
	@mkdir -p $(BUILD)
	@rm -f ./$(BUILD)/$*.*
	@echo
	cd $(BUILD) ; $(F77) $(FFLAGS) $(F77FLG) -o $*.o ../src/$*.F

.c.o:
	@mkdir -p $(BUILD)
	@rm -f ./$(BUILD)/$*.*
	@echo
	cd $(BUILD) ; gcc -c ../src/$*.c


ifeq ($(SKIP_AUTO_INCLUDES),)
-include $(SRC_FILE)
-include target.mk
endif

INCFILES =$(INCSOURCE:.H=.h)
F90FILES =$(F90SOURCE:.F90=.f90)
F77FILES =$(F77SOURCE:.F=.f)
OBJECTS = $(F90SOURCE:.F90=.o) $(F77SOURCE:.F=.o)

.PHONY: all install clean new source depend all touch

all: $(SRC_FILE) $(DEP_FILE) new install

$(TARGET): $(INCFILES) $(OBJECTS)  timer.o
	@mkdir -p $(BUILD)
	echo
	cd ./$(BUILD) ; $(LD) $(LINKFLAGS) -o $(TARGET) $(OBJECTS) timer.o $(LIBDIR) $(LIBS)

install: $(TARGET)
	@mkdir -p $(BINDIR)
	cp $(BUILD)/$(TARGET) $(BINDIR)

clean:
	cd $(BUILD) ; rm -rf *.o *.mod *.f90 *.cf90 rii_files lib*.a *.bc  $(SRC_FILE) $(TARGET)

new: depend source tags

timer.o: timer.c
	@mkdir -p $(BUILD)
	gcc -c $(SRC_DIR)/timer.c -o $(BUILD)/timer.o

################################# Automatic dependency generation
$(SRC_FILE): $(wildcard $(SRC_DIR)/*.F90) $(wildcard $(SRC_DIR)/*.F)
	@echo ">>> Updating source.files"
	../bin/mksource.sh > $@

$(DEP_FILE): $(SRC_FILE) $(wildcard $(SRC_DIR)/*.F90) $(wildcard $(SRC_DIR)/*.F)
	@echo ">>> Checking dependencies..."
	@../bin/mkdepend.pl | sort -u > $@.tmp
	@if ! cmp -s $@.tmp $@; then \
	    mv $@.tmp $@; \
	    echo ">>> Dependencies updated"; \
	else \
	    rm -f $@.tmp; \
	fi

stop-deps:
	$(error Stopping because depends.file was regenerated)

touch:
	touch makefile

tags: source.files
	../bin/tags.sh

ifeq ($(SKIP_AUTO_INCLUDES),)
-include $(DEP_FILE)
endif
