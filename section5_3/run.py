"""Run the Section 5.3 coupled model with the printed fourth-power pump."""
import argparse
import os
from pathlib import Path
import subprocess

from config import LEVELS, SAVE_DT, T_FINAL

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("grid", type=int, choices=sorted(LEVELS))
n = parser.parse_args().grid
root = Path(__file__).resolve().parent
run = root/"runs"/f"Data_Manual_{n}"
run.mkdir(parents=True, exist_ok=False)
build = run/"build"
build.mkdir()
env = os.environ.copy()
env.setdefault("OMP_NUM_THREADS", "4")
subprocess.run(["make","-j2","-f",str(root/"source/Makefile"),f"N={n}",
                "FC=gfortran","CXX=g++","FFLAGS=-O3 -g -fbacktrace -ffpe-trap=invalid,zero,overflow",
                "CXXFLAGS=-O3 -fopenmp","LDFLAGS=-fopenmp"],cwd=build,check=True)
dt = LEVELS[n]
with (run/"solver.log").open("w") as log:
    subprocess.run([str(build/"coupled_chemicals"),str(dt),str(round(T_FINAL/dt)),
                    str(round(SAVE_DT/dt))],cwd=run,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
if "Coupled solver completed." not in (run/"solver.log").read_text():
    raise RuntimeError(f"Incomplete run: {run}")
print(run)
