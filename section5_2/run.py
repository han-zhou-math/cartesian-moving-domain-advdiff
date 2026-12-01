"""Build and run one manufactured case from the revision."""
import argparse
import json
import os
from pathlib import Path
import subprocess

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("shape", choices=("circle", "star"))
parser.add_argument("grid", type=int, choices=(64, 128, 256, 512, 1024))
args = parser.parse_args()
root = Path(__file__).resolve().parent
n = args.grid
circle = args.shape == "circle"
suite = root / "source" / ("fixCircleIn" if circle else "fixStarOut")
run = root / "runs" / args.shape / f"N{n}"
run.mkdir(parents=True, exist_ok=False)
dt = 0.1*(64/n)**2
steps = round(2/dt)
interval = round(0.2/dt)
env = os.environ.copy()
env.setdefault("OMP_NUM_THREADS", "4")

def build_and_run(directory, target, last_step, log, checkpoint=None, parallel_bulk=False):
    directory.mkdir()
    make = ["make", "-j2", "-f", str(suite/"Makefile"), f"N={n}", "FC=gfortran", "CXX=g++"]
    if parallel_bulk:
        make += [f"mg_dir={root/'source/fixStarOut/advec-diff-mg'}", "CXXFLAGS=-O3 -march=native -funroll-loops -g"]
    subprocess.run(make + [target], cwd=directory, env=env, check=True)
    command = [str(directory/target), str(dt), str(last_step), str(interval)]
    if checkpoint is not None:
        command.append(str(checkpoint))
    subprocess.run(command, cwd=run, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)

with (run/"solver.log").open("w") as log:
    if circle and n == 1024:
        checkpoint = run/"checkpoint"
        checkpoint.mkdir()
        build_and_run(run/"build", "test_spacetime", 3711, log, checkpoint)
        build_and_run(run/"continuation", "resume", steps, log, checkpoint, parallel_bulk=True)
    else:
        target = "test_spacetime" if circle else "test_spacetime_exterior"
        build_and_run(run/"build", target, steps, log)
text = (run/"solver.log").read_text()
if "Time Loop Completed" not in text or text.count("GMRES Iterations:") != steps:
    raise RuntimeError(f"Incomplete run: {run}")
(run/"timing.json").write_text(json.dumps(dict(N=n, dt=dt, steps=steps, complete=True))+"\n")
print(run)
