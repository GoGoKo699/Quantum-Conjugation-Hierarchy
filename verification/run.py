"""Run all exact checks in isolated Python processes. No installation needed."""

from pathlib import Path
import subprocess
import sys


def main():
    directory = Path(__file__).resolve().parent
    for name in ("finite", "weingarten", "batch", "gaussian", "transfer", "zero"):
        print(f"\n--- {name} ---", flush=True)
        subprocess.run(
            [sys.executable, "-B", "-E", "-s", str(directory / f"{name}.py")],
            check=True,
        )
    print("\nAll checks passed.")


if __name__ == "__main__":
    main()
