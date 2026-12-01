"""Build and run the supplied two-dimensional problems in isolated directories."""
import json
import math
import os
from pathlib import Path
import subprocess

SOURCE = Path(__file__).resolve().parent
CASES = {
    "circle": ("interior", "test_spacetime"),
    "starfish": ("exterior", "test_spacetime_exterior"),
    "coupled": ("coupled", "coupled_chemicals"),
}


def run_case(case, grid, dt, steps, save_every, output, *,
             legacy_circle=False, switch_step=None):
    """Run one problem. An optional circle handoff preserves historical studies."""
    source, target = CASES[case]
    if grid < 8 or grid & (grid - 1):
        raise ValueError("grid must be a power of two of at least 8")
    if not math.isfinite(dt) or dt <= 0 or steps < 1 or save_every < 1:
        raise ValueError("dt, steps and save-every must be positive")
    if legacy_circle and case != "circle":
        raise ValueError("the legacy smoother applies only to the circle")
    if switch_step is not None and not (legacy_circle and 0 < switch_step < steps):
        raise ValueError("a handoff requires a legacy circle run and an intermediate step")

    run = Path(output).resolve()
    run.mkdir(parents=True, exist_ok=False)
    env = os.environ.copy()
    env.setdefault("OMP_NUM_THREADS", "4")
    checkpoint = None
    if switch_step is not None:
        checkpoint = run / "checkpoint"
        checkpoint.mkdir()

    def advance(build, executable, last_step, parallel_circle, log):
        build.mkdir()
        make = ["make", "-j2", "-f", str(SOURCE / source / "Makefile"),
                f"N={grid}", "FC=gfortran", "CXX=g++"]
        if case == "coupled":
            make += ["FFLAGS=-O3 -g -fbacktrace -ffpe-trap=invalid,zero,overflow",
                     "CXXFLAGS=-O3 -fopenmp", "LDFLAGS=-fopenmp"]
        if parallel_circle:
            make += [f"mg_dir={SOURCE / 'exterior' / 'advec-diff-mg'}",
                     "CXXFLAGS=-O3 -march=native -funroll-loops -g"]
        subprocess.run(make + [executable], cwd=build, env=env, check=True)
        command = [str(build / executable), str(dt), str(last_step), str(save_every)]
        if checkpoint is not None:
            command.append(str(checkpoint))
        subprocess.run(command, cwd=run, env=env, stdout=log,
                       stderr=subprocess.STDOUT, check=True)

    log_path = run / "solver.log"
    with log_path.open("w") as log:
        advance(run / "build", target, switch_step or steps,
                case == "circle" and not legacy_circle, log)
        if switch_step is not None:
            advance(run / "continuation", "resume", steps, True, log)
    completed = False
    iterations = 0
    marker = "Coupled solver completed." if case == "coupled" else "Time Loop Completed"
    with log_path.open() as log:
        for line in log:
            completed |= marker in line
            iterations += "GMRES Iterations:" in line
    if not completed or (case != "coupled" and iterations != steps):
        raise RuntimeError(f"Incomplete run. See {log_path}")
    metadata = dict(case=case, N=grid, dt=dt, steps=steps, save_every=save_every,
                    omp_num_threads=env["OMP_NUM_THREADS"], complete=True)
    if case == "circle":
        metadata.update(initial_smoother="lexicographic" if legacy_circle else "red-black",
                        switch_after_step=switch_step)
    (run / "timing.json").write_text(json.dumps(metadata, indent=2) + "\n")
    return run
