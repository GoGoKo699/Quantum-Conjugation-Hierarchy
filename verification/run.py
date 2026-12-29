"""Run offline exact checks, optionally adding the NumPy circuit and operator tests."""

import argparse
import importlib.util
import os
from pathlib import Path
import subprocess
import sys


EXACT = ("finite", "weingarten", "batch", "gaussian", "transfer", "zero",
         "threshold", "branching", "sharing", "memory")
NUMERICAL = ("flow", "harmonics", "derivatives", "window", "unbalanced", "records",
             "memory_operators")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true",
                        help="run all exact and numerical checks (requires NumPy)")
    args = parser.parse_args()
    if args.full and importlib.util.find_spec("numpy") is None:
        parser.error("--full requires NumPy in the active Python environment")

    directory = Path(__file__).resolve().parent
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    for name in EXACT + (NUMERICAL if args.full else ()):
        print(f"\n--- {name} ---", flush=True)
        # Keep the exact runs isolated. Leave user-installed NumPy available
        # for numerical runs and enable assertions even under PYTHONOPTIMIZE.
        flags = ["-B", "-E"]
        if name in EXACT:
            flags.append("-s")
        subprocess.run([sys.executable, *flags, str(directory / f"{name}.py")],
                       env=env, check=True)
    print("\nAll checks passed.")


if __name__ == "__main__":
    main()
