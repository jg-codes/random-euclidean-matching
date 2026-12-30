"""Recompute the two directed triple outputs and compare every JSON field."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import subprocess
import sys
import tempfile


def cmd(args):
    return subprocess.check_output(args, text=True).strip()


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smoke",action="store_true",help="Run small controls only")
    parser.add_argument("--float",action="store_true",help="Also run the full floating check of saved layer files")
    args=parser.parse_args()
    root=Path(__file__).resolve().parent
    os.chdir(root)
    for entry in Path("SHA256SUMS").read_text().splitlines():
        digest,name=entry.split("  ",1)
        if hashlib.sha256(Path(name).read_bytes()).hexdigest()!=digest:
            raise ValueError(f"Digest mismatch for {name}")
    print("PASS local manifest")
    for test in ("constants.py","controls.py"):
        print(cmd([sys.executable,"-B",test]))
    with tempfile.TemporaryDirectory() as tmp:
        for d in (2,3):
            binary=Path(tmp)/f"layer_{d}"
            build=[os.environ.get("CXX","g++"),"-std=c++20","-O3","-Wall","-Wextra",f"-DDIM={d}","bound.cpp","-o",str(binary)]
            subprocess.run(build,check=True)
            for label,grid in [("smoke",[8,8,2,3]),("layer",[48,36,3,8])]:
                if label=="layer" and args.smoke:
                    continue
                actual=json.loads(cmd([str(binary),*map(str,grid)]))
                expected=json.loads(Path(f"{label}{d}.json").read_text())
                if actual!=expected:
                    raise ValueError(f"{label} {d}D output mismatch: {actual!r}")
                print(f"PASS {label} {d}D {actual['cells']} cells {actual['floor']}/{actual['denominator']}",flush=True)
    if args.float:
        print(cmd([sys.executable,"-B","crosscheck.py"]))
