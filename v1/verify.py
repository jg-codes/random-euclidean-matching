"""Run the archived verifier with its original working directory."""

import os
from pathlib import Path
import sys


if __name__ == "__main__":
    os.chdir(Path(__file__).resolve().parent / "source")
    os.execv(sys.executable, [sys.executable, "-B", "verify.py", *sys.argv[1:]])
