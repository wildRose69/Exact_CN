# Makefile for Crank-Nicolson Wavepacket Propagation in Fortran

# Compiler
FC = gfortran

# Compiler flags
# -O3 for optimization
# -Wall -Wextra for warnings
# -fcheck=bounds for array bounds checking (good for development, can remove for production speed)
# -fopenmp for OpenMP parallelization
# -march=native to optimize for the specific CPU architecture (optional)
FFLAGS = -O3 -Wall -Wextra -fopenmp -march=native
# For debugging, consider:
# FFLAGS_DEBUG = -g -Wall -Wextra -fcheck=all -fopenmp -Og -fbacktrace

# LAPACK and BLAS libraries
# This is a common setting for gfortran on Linux systems with standard LAPACK/BLAS.
# You might need to adjust this depending on your system and LAPACK installation.
# For example, if using Intel MKL, flags would be different.
LAPACK_LIBS = -llapack -lblas

# Source files for modules, in order of compilation (dependencies)
MODULE_SRC = \
    constants_module.f90 \
    linalg_utils_module.f90 \
    fft_custom_module.f90 \
    io_module.f90 \
    potentials_module.f90 \
    grid_module.f90 \
    hamiltonian_module.f90 \
    cap_module.f90 \
    berry_curvature_module.f90 \
    wavepacket_init_module.f90 \
    propagator_module.f90 \
    observables_module.f90 \
    flux_module.f90 \
    simulation_runner_module.f90

# Main program source file
MAIN_SRC = main_crank_prop.f90

# Object files derived from source files
MODULE_OBJS = $(MODULE_SRC:.f90=.o)
MAIN_OBJ = $(MAIN_SRC:.f90=.o)
OBJS = $(MODULE_OBJS) $(MAIN_OBJ)

# Executable name
EXEC = crank_prop_fortran

# Default target: build the executable
all: $(EXEC)

# Rule to link the executable
$(EXEC): $(OBJS)
	$(FC) $(FFLAGS) -o $@ $(OBJS) $(LAPACK_LIBS)
	@echo "Executable '$(EXEC)' built successfully."

# Rule to compile Fortran source files (.f90) to object files (.o)
# This rule also creates the module files (.mod)
%.o: %.f90
	$(FC) $(FFLAGS) -c $< -o $@

# Phony targets (targets that are not files)
.PHONY: all clean debug_build

# Clean rule: remove object files, module files, and the executable
clean:
	rm -f *.o *.mod $(EXEC)
	rm -rf $(shell cat constants_module.f90 | grep 'output_dir_base_name' | cut -d'"' -f2) # Attempts to read output dir from constants
	@echo "Cleaned up compiled files and output directory."

# Optional debug build target
debug_build: FFLAGS = -g -Wall -Wextra -fcheck=all -fopenmp -Og -fbacktrace
debug_build: clean $(EXEC)
	@echo "Executable '$(EXEC)' built with debug flags."

# Note on module dependencies:
# For simple Makefiles and gfortran, compiling sources in the correct order
# (as listed in MODULE_SRC) is often sufficient for .mod file generation.
# More complex projects might require explicit dependencies for each .o file
# on the .mod files it needs. For example:
# grid_module.o: grid_module.f90 constants_module.mod fft_custom_module.mod
# However, for this project structure, the ordered list should work.

