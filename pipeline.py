#!/usr/bin/env python3
"""Run every pipeline step in sequence."""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def run(script: Path) -> None:
    subprocess.run([sys.executable, str(script)], cwd=ROOT, check=True)


if __name__ == "__main__":
    run(ROOT / "load_data.py")
    run(ROOT / "src" / "analysis.py")
    run(ROOT / "src" / "plots.py")
    print("Complete pipeline finished successfully.")
