"""Reproduce one mesh of the coupled concentration study."""
import argparse
from pathlib import Path

from solvers.runner import run_case
from .config import LEVELS, SAVE_DT, T_FINAL


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("grid", type=int, choices=sorted(LEVELS))
    n = parser.parse_args().grid
    output = Path(__file__).resolve().parent / "runs" / f"Data_Manual_{n}"
    dt = LEVELS[n]
    print(run_case("coupled", n, dt, round(T_FINAL / dt), round(SAVE_DT / dt), output))


if __name__ == "__main__":
    main()
