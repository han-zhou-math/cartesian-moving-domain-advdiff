"""Reproduce one mesh of the manufactured circle or starfish study."""
import argparse
from pathlib import Path

from solvers.runner import run_case


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shape", choices=("circle", "star"))
    parser.add_argument("grid", type=int, choices=(64, 128, 256, 512, 1024))
    args = parser.parse_args()
    circle = args.shape == "circle"
    dt = 0.1 * (64 / args.grid)**2
    output = Path(__file__).resolve().parent / "runs" / args.shape / f"N{args.grid}"
    print(run_case("circle" if circle else "starfish", args.grid, dt,
                   round(2 / dt), round(0.2 / dt), output, legacy_circle=circle,
                   switch_step=3711 if circle and args.grid == 1024 else None))


if __name__ == "__main__":
    main()
