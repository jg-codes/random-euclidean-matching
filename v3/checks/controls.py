"""Adversarial checks on the two integer ledgers, without editing any file."""
from copy import deepcopy
import json
from pathlib import Path
import runpy

root = Path(__file__).resolve().parents[1]
worker = runpy.run_path(str(root / "recompute.py"))
program = worker["ver"]
data, old, baseline = program["read"]()
require = program["require"]


def rejects(f, *args):
    try:
        f(*args)
    except ArithmeticError:
        return 1
    raise ArithmeticError("accepted a control")


def check():
    n = 0
    contacts = data["contacts"]
    # Exercise the production comparator on the short example.
    args = ["--grid", 4,5,6,3,7,2, "--y", 4, "--prec", 224]
    lines = [json.loads(x) for x in worker["run_python"](root / "contacts.py", *args).splitlines()]
    sample = dict(grid=[4,5,6,3,7,2,4], denominator=10**17, bits=128,
                  values=[dict(d=2,boxes=95,ordered=3989291401573,joint=3688755065370),
                          dict(d=3,boxes=95,ordered=1119978130946,joint=None)])
    confirm = worker["confirm"]
    confirm(lines, sample, 224)
    for i, key, j in ((0,"ordered",0),(0,"joint",1),(1,"ordered",0)):
        wrong = deepcopy(sample)
        wrong["values"][i][key] += 1
        n += rejects(confirm, lines, wrong, 224)
        # Even two matching claims must agree with the actual interval.
        other = deepcopy(lines)
        other[i]["floors"][j] += 1
        n += rejects(confirm, other, wrong, 224)
    n += rejects(confirm, lines[::-1], sample, 224)
    n += rejects(confirm, lines, sample, 128)
    example = deepcopy(sample)
    example["grid"][-1] += 1
    n += rejects(confirm, lines, example, 224)
    cert = json.loads((root / "components/certificate.json").read_bytes())
    for d in ("2","3"):
        altered = deepcopy(cert)
        altered["results"][d]["rows"][0]["terms"][0] += 1
        n += rejects(program["check_components"], data["components"], altered)
    wrong = deepcopy(old)
    wrong[1]["strip_numerator"] *= 2
    n += rejects(program["add"], data, wrong)
    wrong = deepcopy(data)
    wrong["contacts"]["values"][0]["joint"] = contacts["values"][0]["ordered"]
    n += rejects(program["add"], wrong, old)
    wrong = deepcopy(data)
    wrong["spatial_pairs"]["events"].append(sum(old[1]["band_numerators"]))
    n += rejects(program["add"], wrong, old)
    require(n == 14, "number of controls")
    return n


if __name__ == "__main__":
    print("altered inputs rejected", check())
