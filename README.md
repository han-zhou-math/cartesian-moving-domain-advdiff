# Cartesian moving-domain advection–diffusion solvers

Solve advection–diffusion equations on moving domains with Robin interface conditions. The two-dimensional solvers use a fixed Cartesian grid, track the interface with Lagrangian markers, and apply jump corrections where the finite-difference stencil crosses the interface.

| Problem | Implementation | What it computes |
| --- | --- | --- |
| Moving interval | [Python solver](solvers/interval.py) | A manufactured solution and its error on a moving one-dimensional domain. |
| Interior of a moving circle | [Fortran and C++](solvers/interior/) | An interior concentration with a known solution and boundary trace. |
| Exterior of a moving starfish | [Fortran and C++](solvers/exterior/) | An exterior concentration with a known solution and boundary trace. |
| Two coupled concentrations | [Fortran and C++](solvers/coupled/) | Interior and exterior concentrations with membrane exchange and zero total flux at the box walls. |

## Run your first simulation

On Linux, install Python 3.9 or newer, GNU Make, GNU Fortran and GNU C++ with OpenMP. Run the following from the repository root. The two-dimensional launcher requires only the Python standard library.

```bash
ulimit -s unlimited
export OMP_NUM_THREADS=4
python3 -m solvers circle --grid 64 --dt 0.025 --steps 4 --save-every 2 --output runs/circle
```

This builds the solver and advances a 64 × 64 grid to time 0.1. In `runs/circle/`, the files ending in `0002` and `0004` contain the fields and marker geometry at times 0.05 and 0.1. Read `solver.log` for errors and GMRES iteration counts. The launcher records the settings and completion status in `timing.json`.

Choose `starfish` or `coupled` in the same command to run the other two-dimensional problems. Use a fresh output directory for each run. The grid size is the number of cells per axis and must be a power of two. The supplied convergence studies use 64 to 1024 cells per axis for the manufactured problems and 64 to 512 for the coupled problem. The save interval counts solver steps. All three cases use parallel multigrid by default. On a cluster, request four cores per process for the default thread count.

## Work with the solution in Python

Install the Python dependencies to read fields, use the interval solver, or generate plots.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

For the circle run above, extract the physical concentration at the last saved step. The mask is +1 inside the interface and −1 outside.

```python
from solvers.fields import read_eulerian_field

field, side = read_eulerian_field("runs/circle/eulerian_field_0004.bin")
interior = field[side == 1]
print(interior.min(), interior.max())
```

The starfish uses the same reader with the `frun_` filename prefix and the exterior mask. For a coupled run, use `read_volume("runs/coupled/u_in_step4.bin", 64)` from the same module. Add 1 to the stored field to recover physical concentration, then select the appropriate side. The matching `u_out_step4.bin` contains the exterior field.

The moving-interval solver can be called directly.

```python
from solvers.interval import solve_1d

x, numerical, exact, max_error = solve_1d(N=80, dt=0.005, T=0.5)
print(max_error)
```

## Adapt a problem

The two-dimensional command controls the discretization and output schedule. The physical problem is defined in each solver directory. Start with the [circle driver](solvers/interior/test_spacetime.f90), [starfish driver](solvers/exterior/test_spacetime_exterior.f90), or [coupled driver](solvers/coupled/coupled_chemicals.f90) for the initial interface and boundary data. Each directory contains `simulation_utils.f90` for the velocity, `geometry_mod.f90` for the interface geometry, and `parameters.f90` for problem constants. For the coupled problem, the membrane pump is defined by `jmp_func` in [linear_solver_mod.f90](solvers/coupled/linear_solver_mod.f90). Running the launcher in a fresh output directory builds from the current sources.

## Manuscript examples

The convergence studies, reference tables and figure-generation commands for *A Cartesian Grid Method for Advection-Diffusion Equations with Robin Boundary Conditions on Moving Domains* are collected in the [manuscript reproduction guide](examples/manuscript/). The solvers derive from the [original M2AN implementation](https://github.com/YaoLingxing/M2AN_26).
