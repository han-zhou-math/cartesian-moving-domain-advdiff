"""Extract every GMRES count and the ten-target error maxima used in Figures 3 and 5."""
import csv
from pathlib import Path
import re
import numpy as np


def summarize(log, n):
    text = log.read_text()
    steps = re.findall(r"^\s*Step\s+(\d+)\s+Time\s*=\s*(\S+)", text, re.M)
    ids, times = np.asarray(steps, dtype=float).T
    dt = 0.1*(64/n)**2
    np.testing.assert_array_equal(ids, np.arange(1, round(2/dt)+1))
    np.testing.assert_allclose(times, ids*dt, atol=2e-11, rtol=0)
    def errors(prefix):
        return np.array(re.findall(r"^\s*"+prefix+r" Error:.*? Max=\s*(\S+)", text, re.M), dtype=float)
    bulk = errors("(?:Interior|Exterior)")
    trace = errors("Lagrangian Value")
    counts = np.array(re.findall(r"^\s*GMRES Iterations:\s*(\d+)", text, re.M), dtype=int)
    assert len(times)==len(bulk)==len(trace)==len(counts) and counts.min()>0
    indices = [np.flatnonzero(abs(times-j/5)<0.01)[-1] for j in range(1,11)]
    return bulk[indices].max(), trace[indices].max(), times, counts


def main():
    root = Path(__file__).resolve().parent
    stats, history = [], []
    for shape in ("circle", "star"):
        for n in (64, 128, 256, 512, 1024):
            bulk, trace, times, counts = summarize(root/"runs"/shape/f"N{n}"/"solver.log", n)
            stats.append((shape,n,2/n,bulk,trace,counts.mean(),counts.max()))
            history.extend((shape,n,t,k) for t,k in zip(times,counts))
    dest = root/"results"
    dest.mkdir(exist_ok=True)
    for filename, header, rows in [
        ("case_summary.csv", ("shape","N","physical_h","sampled_bulk","sampled_trace","gmres_mean","gmres_max"), stats),
        ("every_step.csv", ("shape","N","time","gmres_iterations"), history)]:
        with (dest/filename).open("w",newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(header)
            writer.writerows(rows)

if __name__=="__main__":
    main()
