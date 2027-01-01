"""Recompute the new integrals. Run with --small first.

A complete checkout, python-flint 0.9.0 and a C++20 compiler supporting
128-bit integers are needed. NumPy is optional for --compare. The earlier
v2 vertex and strip estimates and Gupta's planar sums are separate premises.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import runpy
import subprocess as sp
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
ver = runpy.run_path(str(ROOT / "verify.py"))
OLD = ver["OLD"]
require = ver["require"]
D = 10**17


def run_python(source, *args):
    return sp.check_output([sys.executable, "-IB", str(source), *map(str, args)], text=True)


def pairs(d, settings, small, sanitizer):
    names = settings["patched_sha256"]
    sources = {}
    for name in names:
        text = (OLD / name).read_bytes()
        if name == "geometry2.hpp":
            line = b"Ball K=max(l,min(2*l-R,7*l/5));"
            require(text.count(line) == 1, "planar patch")
            text = text.replace(line, line + b"\n            if(y.l<X.h)K=max(l,min(K,max((1+a)*l-a*R,1+2*y-X)));")
        if name == "spatial.cpp":
            line = b"if(kind)D=1+X*min(Z,1-a)*(g+1)/count;"
            require(text.count(line) == 1, "spatial patch")
            text = text.replace(line, b"// Both marked endpoints pass at D = 1.")
        require(sha256(text).hexdigest() == names[name], name + " after patch")
        sources[name] = text
    grid, expected = settings["grid"], settings["events"]
    if small:
        grid, expected = SMALL[d]
    cpp = "planar.cpp" if d == 2 else "spatial.cpp"
    lines = cpp_run(sources, cpp, grid, sanitizer).splitlines()
    result = []
    for line in lines:
        match = re.fullmatch(r"kind (\d+) lower (\d+) / (\d+) cpu [0-9eE+.\-]+", line)
        require(match and int(match[1]) == len(result) and int(match[3]) == D, "event order")
        result.append(int(match[2]))
    require(len(result) == 3 and result == expected, f"pair numerators {result}")
    return result


def cpp_run(sources, cpp, grid, sanitizer):
    with tempfile.TemporaryDirectory() as work:
        for name, text in sources.items():
            (Path(work) / name).write_bytes(text)
        flags = ["-O3", "-fno-fast-math"]
        if sanitizer:
            flags += ["-fsanitize=undefined", "-fno-sanitize-recover=all"]
        sp.run(["c++", "-std=c++20", *flags, cpp, "-o", "solve"], cwd=work, check=True)
        return sp.check_output(["./solve", *map(str,grid)], cwd=work, text=True)


def triples(settings, small, sanitizer):
    code = ROOT / "triple"
    gamma = runpy.run_path(str(code / "intervals.py"))["verify"]()
    require(list(map(list, gamma)) == settings["gamma"], "gamma table")
    sources = {f: (code / f).read_bytes() for f in ("spatial.cpp", "directed.hpp")}
    keys = ("n", "m", "q", "b")
    grid = [settings[k] for k in keys] if not small else [32, 28, 4, 8]
    out = json.loads(cpp_run(sources, "spatial.cpp", grid, sanitizer))
    n = grid[0]
    cells = (3*n - 1) * (2*n + 2*n//3 + n//3 + n//5)
    want = dict(zip(keys, grid))
    want.update(cells=cells, dimension=3, denominator=D,
                floor=339283713543636 if small else settings["floor"])
    require(out == want, f"spatial strata {out}")
    return out


def repeat(settings, small):
    f = runpy.run_path(str(OLD / "tilted3.py"))["pair3"]
    grid, expected = settings["grid"], settings["iterations"]
    if small:
        grid, expected = SMALL["repeat"]
    vals = f(*grid)
    floors = [int((v * D).floor().unique_fmpz()) for v in vals]
    require(floors == expected, f"repeat numerators {floors}")
    return floors


def confirm(lines, settings, bits):
    from flint import ctx, arb
    ctx.prec = bits + 64
    grid = settings["grid"]
    count = (5 * grid[0] - 1) * grid[1]
    require(len(lines) == 2 and settings["denominator"] == D, "contact data")
    for d, (row, want) in enumerate(zip(lines, settings["values"], strict=True), 2):
        require(row["d"] == want["d"] == d and row["prec"] == bits, "precision")
        require(row["grid"] == grid[:-1] and row["y"] == grid[-1], "contact grid")
        require(row["boxes"] == want["boxes"] == count, "shape boxes")
        for key, n in zip(("ordered", "joint"), row["floors"], strict=True):
            require(n == want[key], f"{d}D {key} contact numerator")
            if d == 3 and key == "joint":
                require(n is None and row[key] is None, "no spatial joint quantity")
                continue
            value = arb(row[key]) * D
            require(type(n) is int and value.is_finite() and n <= value < n+1,
                    "ambiguous or wrong contact floor")
    return [r["floors"] for r in lines]


def contacts(settings, small, compare):
    if small:
        settings = dict(grid=[4,5,6,3,7,2,4], denominator=D, bits=128,
                        values=[dict(d=2,boxes=95,ordered=3989291401573,joint=3688755065370),
                                dict(d=3,boxes=95,ordered=1119978130946,joint=None)])
    grid = settings["grid"]
    reports = {}
    for bits in (settings["bits"], 224):
        raw = run_python(ROOT / "contacts.py", "--grid", *grid[:-1], "--y", grid[-1],
                         "--prec", bits)
        reports[str(bits)] = confirm([json.loads(s) for s in raw.splitlines()], settings, bits)
    if compare:
        f = runpy.run_path(str(ROOT / "checks/level_replay.py"))["repeat"]
        for d, want in enumerate(settings["values"], 2):
            v, w = f(d, grid[:-1], grid[-1])
            require(abs(v * D - want["ordered"]) < 10, "NumPy ordered comparison")
            if d == 2:
                require(abs(w * D - want["joint"]) < 10, "NumPy joint comparison")
        reports["numpy"] = "passed"
    return reports


def components():
    path = ROOT / "components"
    out = json.loads(run_python(path / "certify.py"))
    require(out == json.loads((path / "certificate.json").read_bytes()), "component ledger")
    return json.loads(run_python(path / "audit.py"))


SMALL = {
    2: ([9,3,12,4,5,8,3,2,6], [36398515875291, 24668340567088, 10864684549535]),
    3: ([16,6,16,5,4,8,4,3,6], [50274375284262, 47377254945234, 13844019012854]),
    "repeat": ([20,20,20,4,6,2,75,32,3], [661485190294478, 662353723708996, 662369616303925]),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--small", action="store_true", help="smaller grids with known results")
    mode.add_argument("--full", action="store_true", help="use the published grids")
    choices = ("planar", "spatial", "repeat", "strata", "contacts", "components", "examples")
    parser.add_argument("--part", action="append", choices=choices, help="select one or more parts")
    parser.add_argument("--ubsan", action="store_true", help="add C++ undefined behavior checks")
    parser.add_argument("--compare", action="store_true", help="also use the numerical contact check")
    args = parser.parse_args()
    ver["check_files"]()
    data, _, _ = ver["read"]()
    import flint
    require(flint.__version__ == "0.9.0", "python-flint version")
    jobs = {
        "planar": lambda: pairs(2, data["planar_pairs"], args.small, args.ubsan),
        "spatial": lambda: pairs(3, data["spatial_pairs"], args.small, args.ubsan),
        "repeat": lambda: repeat(data["spatial_repeat"], args.small),
        "strata": lambda: triples(data["spatial_triples"], args.small, args.ubsan),
        "contacts": lambda: contacts(data["contacts"], args.small, args.compare),
        "components": components,
        "examples": lambda: [json.loads(run_python(ROOT / "checks" / name))
                             for name in ("scene.py", "guard_check.py")],
    }
    for key in args.part or choices:
        print(json.dumps({key: jobs[key]()}), flush=True)


if __name__ == "__main__":
    main()
