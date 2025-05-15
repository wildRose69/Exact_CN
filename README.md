# A Continuous-Time Quantum-Chemistry Wave-Packet Solver

**Author:** Spondon Sarma

This repository is a Fortran 2008 re-implementation of the Python implementation of the Crank-Nicolson propagation scheme to solve any n-dimensional Hamiltonian in a time-dependent schema.

This particular implementation solves 2-state non-adiabatic quantum dynamics on a 2-D grid described by the Y. Wu et. al. (2020) model using a split-operator propagator. It computes observables (population, flux), Berry curvature, and sweeps the incoming energy.

The code is fully modular, OpenMP-parallel, writes all data as human-readable CSV, and compiles with gfortran + BLAS/LAPACK.

## 1. Directory / File Layout

| File | Purpose |
|------|---------|
| `kinds_mod.f90` | Kind parameters (dp, cp) |
| `parameters_mod.f90` | Physical constants, grid size, energy sweep limits |
| `grid_mod.f90` | Builds the real-space mesh (x,y) |
| `potential_mod.f90` | Diabatic potentials and couplings |
| `hamiltonian_mod.f90` | 2×2 diabatic Hamiltonian grid |
| `cap_mod.f90` | Complex absorbing potential (CAP) |
| `fft_mod.f90` | Pure-Fortran 1-D / 2-D FFT (Cooley–Tukey + fallback DFT) |
| `propagation_mod.f90` | Split-operator: ½K – V – ½K with Crank–Nicolson |
| `observables_mod.f90` | Population-based observables |
| `flux_mod.f90` | Probability-flux observables |
| `berry_mod.f90` | Berry curvature on the lower adiabatic surface |
| `io_mod.f90` | CSV helpers (write_csv_table, write_csv_grid) |
| `simulation_mod.f90` | Full driver: builds static objects, runs the energy sweep, writes all output |
| `main.f90` | Tiny wrapper that just calls run_simulation() |
| `Makefile` | Portable build script |
| `README.md` | This file |

After a run, a sub-directory appears:
```
Output/
├─ berry_curvature.csv
├─ potential_surface_lower.csv
├─ potential_surface_upper.csv
├─ energy_sweep_summary.csv
└─ energy_<value>/
   ├─ population_vs_time.csv
   └─ flux_vs_time.csv
```

## 2. Building

### Prerequisites

- GNU Fortran ≥ 10 (tested with 12.x)
- OpenMP (comes with gfortran)
- BLAS + LAPACK (libblas / liblapack)
- GNU Make

### On Debian/Ubuntu:

```bash
sudo apt-get install gfortran libopenblas-dev liblapack-dev make
```

### Compile

```bash
make          # builds the executable "ctqc_sim"
```

Add `FC=<compiler>` or edit `FFLAGS` in the Makefile to use ifort, nvfortran, etc.

### Clean

```bash
make clean
```

## 3. Running

```bash
./ctqc_sim
```

- Creates `Output/` directory
- Computes the energy sweep defined in `parameters_mod.f90`
- Writes all CSV files

Large grids take minutes–hours; the default `nx=ny=2600, num_steps=15000` is computationally intensive. Start smaller if you just want a smoke test:

```fortran
! parameters_mod.f90
integer, parameter :: nx = 512, ny = 512
integer, parameter :: num_steps = 2000
```

Re-compile and run again.

## 4. Changing the Energy Sweep

Open `parameters_mod.f90`:

```fortran
real(dp), parameter :: E_MIN  = 0.7_dp * omega   ! lower bound
real(dp), parameter :: E_MAX  = 1.0_dp * omega   ! upper bound
real(dp), parameter :: E_STEP = 0.05_dp * omega  ! increment
```

Edit these three constants, save, make, and run `./ctqc_sim`.

## 5. Output File Formats

### 2-D Grids (`surface.csv`, `berry_curvature.csv`)

```
[optional title line]
y\x,   x0,   x1,   x2, ...             ← header row (x-axis)
y0 ,  A00, A01, A02, ...
y1 ,  A10, A11, A12, ...
...
```

Values are written in scientific notation (1PE15.8).

Load in Python:
```python
import pandas as pd, numpy as np
df = pd.read_csv('Output/potential_surface_lower.csv', index_col=0)
x  = df.columns.astype(float).to_numpy()
y  = df.index.astype(float).to_numpy()
Z  = df.to_numpy(float)      # shape (ny, nx)
```

### 1-D Time Traces (`population_vs_time.csv`, `flux_vs_time.csv`)

```
time,pop_left,pop_right,spin,norm
0.000000e+00, ...
3.000000e+00, ...
...
```

### Sweep Summary (`energy_sweep_summary.csv`)

```
energy,pop_L,pop_R,spin,flux_L,flux_R,spin_flux
7.000000e-01, ...
...
```

## 6. Parallelism

OpenMP is enabled in `FFLAGS` (`-fopenmp`).
Most heavy loops are inside `fft_mod`, `hamiltonian_mod`, and `propagation_mod`. Set threads with `export OMP_NUM_THREADS=N`.

## 7. Limitations / TODO

- Berry curvature currently uses a simple tolerance to avoid divisions by zero. A more robust gauge-invariant discretization (e.g., Fukui plaquette) would remove the heuristic.
- `fft_mod` has an O(n²) fallback for large prime factors; for production, linking to FFTW would be ideal.
- No checkpoint/restart yet.
- Plotting scripts are not included; use your favorite tool with the CSV files ;)

## 8. Quick Plotting Example (Python)

```python
import matplotlib.pyplot as plt
import pandas as pd

df = pd.read_csv('Output/energy_0.750000/population_vs_time.csv')
plt.plot(df['time'], df['spin'])
plt.xlabel('t (a.u.)')
plt.ylabel('spin selectivity')
plt.show()
```
