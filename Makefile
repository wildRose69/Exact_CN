##--------------------------------------------------------------------
##  Usage:
##     make            # build executable "ctqc_sim"
##     make run        # build and run
##     make clean      # remove objects & executable
##--------------------------------------------------------------------
FC = gfortran
FFLAGS = -O3 -std=f2008 -fopenmp
LDFLAGS = -lblas -llapack

SRC = kinds_mod.f90 parameters_mod.f90 grid_mod.f90 potential_mod.f90 \
      hamiltonian_mod.f90 cap_mod.f90 fft_mod.f90 wavepacket_mod.f90  \
      propagation_mod.f90 observables_mod.f90 flux_mod.f90 berry_mod.f90 \
      io_mod.f90 simulation_mod.f90 main.f90
OBJ = $(SRC:.f90=.o)
TARGET = ctqc_sim

all: $(TARGET)

$(TARGET): $(OBJ)
	$(FC) $(FFLAGS) -o $@ $(OBJ) $(LDFLAGS)

%.o: %.f90
	$(FC) $(FFLAGS) -c $<

run: $(TARGET)
	./$(TARGET)

clean:
	rm -f $(OBJ) $(TARGET) *.mod
        