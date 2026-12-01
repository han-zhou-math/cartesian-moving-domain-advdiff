"""Run a two-dimensional Cartesian-grid advection–diffusion problem."""
import argparse
from pathlib import Path

from .runner import CASES, run_case


def main():
    parser = argparse.ArgumentParser(prog="python -m solvers", description=__doc__)
    parser.add_argument("case", choices=CASES)
    parser.add_argument("--grid", type=int, required=True, metavar="N",
                        help="number of cells per axis (power of two)")
    parser.add_argument("--dt", type=float, required=True, help="solver time step")
    parser.add_argument("--steps", type=int, required=True, help="number of time steps")
    parser.add_argument("--save-every", type=int, default=1, metavar="K",
                        help="write fields every K steps (default 1)")
    parser.add_argument("--output", type=Path, required=True, help="new run directory")
    args = parser.parse_args()
    try:
        run = run_case(args.case, args.grid, args.dt, args.steps, args.save_every, args.output)
    except FileExistsError as exc:
        parser.exit(1, f"Output already exists: {exc.filename}\n")
    except ValueError as exc:
        parser.error(str(exc))
    print(run)


if __name__ == "__main__":
    main()
