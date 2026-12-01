# A Cartesian Grid Method for Advection-Diffusion Equations with Robin Boundary Conditions on Moving Domains

Numerical experiments for the manuscript revision by Han Zhou, Yoichiro Mori, and Lingxing Yao. The table and figure numbers below follow the revision with two numerical tables and seven figures.

| Manuscript result | Code | Calculation |
|---|---|---|
| Section 5.1, Table 1 | [1D manufactured solution](section5_1/) | Parabolic, spatial, and temporal refinement for a moving Robin boundary. |
| Section 5.2, Figures 2–3 | [Manufactured circle](section5_2/) | Interior concentration snapshots on the 256² grid, bulk and trace convergence, and interface GMRES counts. |
| Section 5.2, Figures 4–5 | [Manufactured starfish](section5_2/) | Exterior concentration snapshots on the 256² grid and the same diagnostics. |
| Section 5.3, Table 2 and Figures 6–7 | [Coupled concentrations](section5_3/) | Same-side grid comparisons at times 1 and 3, 512² concentration snapshots, GMRES counts, and conservation. |

Figure 1 illustrates the discretization. The computed figures start at Figure 2. Compact [reference CSV files](reference/) give the expected numerical results.

## Installation and quick check

Use a Linux environment with GNU Fortran, GNU C++, GNU Make, and Python 3.9 or newer. The two-dimensional solvers use OpenMP. The optional figure assembly step uses pdfLaTeX with the standard graphics package. From the repository root:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
ulimit -s unlimited
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1
python section5_2/run.py circle 64
```

The circle driver builds in its own directory and writes fields, markers and a solver log under `section5_2/runs/circle/N64/`. Each run command expects a fresh output directory. A completed quick check supplies the circle 64 case for the full study.

## Reproduce the tables and figures

Run these commands from the repository root, with the environment settings above. The full two-dimensional studies require a compute node and disk space for the saved fields. Independent shape/grid cases can run concurrently in separate processes.

```bash
python section5_1/main.py
for n in 64 128 256 512 1024; do
    if [ ! -f "section5_2/runs/circle/N$n/timing.json" ]; then
        python section5_2/run.py circle "$n"
    fi
    python section5_2/run.py star "$n"
done
python section5_2/summarize.py
python section5_2/figures.py

for n in 64 128 256 512; do python section5_3/run.py "$n"; done
python section5_3/table2.py
python section5_3/figures.py
python assemble_figures.py
```

The loop reuses the circle quick check if present. Table 1 is printed to the terminal. Table 2 is written to `section5_3/results/table2.csv`. The individual plot panels are in each section's `figures/` directory. The assembly script writes `figures/Figure_2.pdf` through `figures/Figure_7.pdf`. Captions belong in the manuscript.

## Numerical settings

**Manufactured interfaces.** Both shapes use the box `[-1,1]²`, velocity `(0.25(1−y²),0)`, mesh spacing `h=2/N`, and `5N/2` interface markers. The time step is `0.1(64/N)²` and the final time is 2. The circle uses the positive manufactured concentration in Eq. (5.6) and the starfish uses the negative sign in Eq. (5.8). Snapshots use times 0.2, 0.8, 1.4 and 2. For the error curves the original postprocessing selects the last solver step strictly within 0.01 of each of ten nominal times from 0.2 to 2, then takes the largest spatial maximum. GMRES counts use every time step. The 1024² circle run uses its original smoother through step 3711, then the archived red–black bulk solver through step 5120. The runner recreates this handoff by saving the full field, material markers, previous correction coefficients and time.

**Coupled interface.** The default uses the fourth-power pump of Eq. (5.14) and zero total flux on physical concentration at the box walls. The solver stores the concentration shift `c−1` and accounts for the reference concentration in its discrete operator. The four grid sizes use 60, 240, 960 and 3840 steps to time 3, respectively. The time step is `0.05(64/N)²`. Figure 6 uses the 512² solution at times 0.5, 1, 2 and 3. Figure 7 samples every 0.05; the cumulative mass diagnostic is integrated at every solver step before sampling.

**Table 2.** Each row is labeled by the coarser grid. For each side, the four fine-cell values are averaged at a coarse cell center when all four belong to that side. At a mixed stencil, a quadratic fitted to the nearest 16 fine centers on the same physical side is evaluated at the coarse center. The bulk norm includes every physical coarse center. Traces use coincident material labels, comparing the interior and exterior values separately. The order is the base-two logarithm of the preceding coarse–fine difference divided by the current one.

**Boundary reconstruction in the production code.** Polygonal side classification uses the transported markers, and the geometry uses a periodic cubic spline. Boundary extraction uses the target marker's correction polynomial at all six stencil centers. The off-marker density uses a local three-marker quadratic and the collocation offset is 0.10. The revision describes a cubic density interpolant and an offset of 0.5 in its general method description. The sources here preserve the production choices used for the reported experiments.

## Provenance

The experiment solvers derive from [YaoLingxing/M2AN_26](https://github.com/YaoLingxing/M2AN_26) and the subsequent revision runs. The 2D revisions started from commit `60f31080deb21423da79b19530254fa374597067`. The revision PDF used to identify these runs has SHA-256 `0518e2df8a4d884b0117fd748031c632757c88cf11ce0f421d35b0c3ece1c0fc`. The public run and postprocessing commands use repository-relative paths. Numerical arrays and build products are generated locally.

## Verification

The packaged one-dimensional driver reproduced all 12 Table 1 errors at the displayed precision. Fresh 64² circle, starfish and coupled runs were checked against their archived diagnostics. A short circle restart reproduced the continuous-run diagnostics within numerical tolerance. Full-resolution postprocessing used the original production fields and logs: all 24 Table 2 errors and 16 reported orders matched the revision at the printed precision, and all ten regenerated plot panels matched the archived panels when rasterized at 90 dpi.
