"""Replay the pair-transfer correction, including independent small checks."""
import argparse

from pathlib import Path
import tempfile
import shutil
import subprocess as sp
import sys

ROOT=Path(__file__).resolve().parent
FILES=('layers.py','layers.cpp','turn.hpp')


def solve(n,sanitize):
    with tempfile.TemporaryDirectory() as d:
        wd=Path(d)
        (wd/'tmp').mkdir()
        for f in FILES:
            shutil.copyfile(ROOT/f,wd/f)
        flags=['-O3','-Wall','-Wextra','-std=c++20','-fno-fast-math']
        if sanitize: flags+=['-fsanitize=undefined','-fno-sanitize-recover=all']
        if sys.platform=='darwin': flags+=['-fno-modules']
        sp.run(['c++',*flags,'layers.cpp','-o','tmp/layers'],cwd=wd,check=True)
        return [sp.check_output([sys.executable,'-IB','layers.py',str(i),str(n)],
                               cwd=wd,text=True) for i in [2,3]]


def same(got,expected):
    if got!=expected:raise ArithmeticError("replay mismatch")


def main():
    if not __debug__:raise ValueError("assertions required")
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group()
    group.add_argument("--full",action="store_true")
    group.add_argument("--small",action="store_true")
    p.add_argument("--ubsan",action="store_true")
    args=p.parse_args()
    print(sp.check_output([sys.executable,"-IB",ROOT/"finite.py"],text=True),end="")
    small=solve(10,args.ubsan)
    for d,entry in zip((2,3),small,strict=True):
        print(sp.check_output([sys.executable,"-IB",ROOT/"audit.py",str(d),"10"],
                              input=entry,text=True),end="")
    if args.full:
        full=solve(198,args.ubsan)
        expected=[(ROOT/f).read_text(encoding="ascii") for f in ("planar.txt","spatial.txt")]
        same(full,expected)
        for i in [0,1]:
            for j in [1,2,3]:
                rows=full[i].splitlines(keepends=True)
                payload=rows[j].split(" floor ")[0].split()[-1]
                rows[j]=rows[j].replace(payload,str(int(payload)+1))
                changed=list(full)
                changed[i]="".join(rows)
                try:same(changed,expected)
                except ArithmeticError:continue
                raise ArithmeticError("accepted corruption")
        print("Matched the full inputs in both dimensions and rejected six altered sums.")


if __name__=="__main__":
    main()
