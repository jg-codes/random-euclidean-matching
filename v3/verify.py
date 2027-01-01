"""Exact accounting for the two conditional lower bounds. Python 3.10+.

This is the short check. For fresh integrations see recompute.py.
"""
import argparse
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent / "v2" / "source"

INPUT = "08b29d4e207213c81316992fe8204f3da53e8e369c503b50d1235c9c503f9140"
SHELLS = "8dfebc6f5a86b7949a6bfd0ef7274b6ea9187e65d66f7b164346ee0b03b36f27"


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def pinned(path, digest):
    raw = path.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == digest, path.name + " file changed")
    return raw


def check_files():
    seen = set()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, name = line.split("  ")
        p = ROOT / name
        require(re.fullmatch(r"[a-zA-Z0-9_][a-zA-Z0-9_./-]*", name) and
                p.resolve() == p and p.is_relative_to(ROOT) and name not in seen,
                "manifest path")
        pinned(p, digest)
        seen.add(name)
    for p in ROOT.rglob("*"):
        if p.is_file() and p.suffix in (".py", ".cpp", ".hpp", ".json"):
            require(p.relative_to(ROOT).as_posix() in seen, "unlisted program or data")
    return len(seen)


def floor(value, places=12):
    require(0 < value < 1, "probable unit error")
    return "0." + str(int(value * 10**places)).zfill(places)


def exact(value):
    """Decimal expansion for denominators with factors 2 and 5 only."""
    a, b = value.numerator, value.denominator
    require(0 <= a < b, "range")
    text = "0."
    while a:
        digit, a = divmod(10 * a, b)
        text += str(digit)
        require(len(text) <= 64, "unexpected denominator")
    return text if value else "0"


def witness_increment(d, base):
    """Check individual and joint floors before charging the joint sum once."""
    filename, digest, factor = {
        2: ("planar.txt", "c33ebdf4901c124d617edabae4a454fc1c8a4017f7d83c0476e6e5f4cb0380a3", Q(105, 128)),
        3: ("spatial.txt", "a569563819ed6b6856e6610c29a056cb91e4951a58147273e452180cacff1045", Q(478731104759, 10**12)),
    }[d]
    records = pinned(ROOT / "transfer" / filename, digest).decode("ascii").splitlines()
    den = 2**117
    require(len(records)==5 and records[0]==
            f"dimension {d} subdivisions 198 coefficient {factor} denominator {den}",
            "witness integral")
    vals = []
    for label, line in zip(["outer","inner","combined"],records[1:4],strict=True):
        parts = line.split()
        require(parts[0] == label and parts[-2] == "floor","row")
        if label != "combined":
            require(len(parts)==6 and int(parts[1])>=int(parts[2])>0,"boxes")
        raw = int(parts[-3])
        vals.append(raw)
        require(Q(parts[-1])==Q(floor(raw*factor/den,17)), "integral floor")
    require(vals[0]+vals[1]==vals[2],"witness total")
    result = Q(floor(vals[2]*factor/den,17))
    require(records[4]=="conditional plus base floor "+floor(base+result),"witness floor")
    return result


def check_components(data, cert):
    require(cert["denominator"] == data["denominator"] == 10**23, "component units")
    for d, total in zip((2, 3), data["values"], strict=True):
        report = cert["results"][str(d)]
        require([row["sites"] for row in report["rows"]] == [5, 7, 9], "sizes")
        for row in report["rows"]:
            terms = row["terms"]
            require(len(terms) == 3 * cert["mesh"] - row["first"] and
                    all(type(x) is int and x >= 0 for x in terms) and
                    sum(terms) == row["total"], "component terms")
        require(sum(row["total"] for row in report["rows"]) == report["total"] == total,
                "component total")


def add(data, old):
    plane, space = old
    require([p["dimension"] for p in old] == [2, 3], "old dimensions")
    D = 10**17
    for name in ("contacts", "spatial_repeat", "planar_pairs", "spatial_pairs", "spatial_triples"):
        require(data[name]["denominator"] == D, name + " units")
    require(plane["strip_numerator"] == 1713937564918 and
            space["strip_numerator"] == 2613858699358, "one strip per dimension")
    first = Q("0.27698013918254510235")
    fixed = 1 + Q("0.09926038871729") - Q("0.03945733582574") + Q("0.00107575577122367")
    require(floor(first * (fixed + Q("0.00738126068228431")), 20) == space["vertex_floor"],
            "old spatial vertex check")
    repeat = data["spatial_repeat"]["iterations"]
    require(len(repeat) == 3 and repeat[0] < repeat[1] < repeat[2], "repeat sequence")
    prices = [Q(plane["vertex_floor"]), first * (fixed + Q(repeat[-1], D))]
    jt = data["planar_triples"]
    first_program = sum(map(Q, jt["program1"]))
    other_program = sum(map(Q, jt["program2"]))
    triples = [first_program, Q(data["spatial_triples"]["floor"], D)]
    flat, solid = data["contacts"]["values"]
    require(flat["d"] == 2 and solid["d"] == 3 and solid["joint"] is None, "corrections")
    gains = [Q(flat["joint"], D), Q(solid["ordered"], D)]
    alt = other_program + Q(flat["ordered"], D)
    require(first_program + gains[0] > alt, "compare the two complete alternatives")
    totals = []
    for i, key in enumerate(("planar_pairs", "spatial_pairs")):
        m = [Q(1, 4), first][i]
        events = data[key]["events"]
        require(len(events) == 3, "three pair events")
        # In space the wider band is already included in the event numerators.
        pair = m * Q(sum(events) + old[i]["strip_numerator"], D)
        more = data["components"]
        odd = Q(more["values"][i], more["denominator"])
        row = dict(vertex=prices[i], pairs_and_strip=pair, triple=triples[i],
                   contact=gains[i], larger_components=odd)
        base = sum(row.values())
        require(floor(base) == data["lower_bounds"][i], "before transfer")
        row["transfer"] = witness_increment(i+2,base)
        total = sum(row.values())
        lower = floor(total)
        require(lower == ("0.282688689585","0.300257616236")[i], "final floor")
        report = dict(dimension=i + 2, terms={k: exact(v) for k, v in row.items()},
                      sum=exact(total), lower=lower,
                      before_transfer=floor(base),
                      before_transfer_without_larger_components=floor(base - odd),
                      before_transfer_without_contact=floor(base - gains[i]),
                      before_transfer_without_either=floor(base - gains[i] - odd))
        if i == 0:
            report["alternative_program_2"] = floor(total - first_program - gains[0] + alt)
        totals.append(report)
    return totals


def read():
    data = json.loads(pinned(ROOT / "data/inputs.json", INPUT))
    for name, digest in data["v2"]["sha256"].items():
        pinned(OLD / name, digest)
    old = json.loads((OLD / "bounds.json").read_bytes())
    cert = json.loads(pinned(ROOT / "components/certificate.json", SHELLS))
    check_components(data["components"], cert)
    return data, old, add(data, old)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true", help="check the saved sums (default)")
    parser.add_argument("--gupta", type=Path, help="check three files from the pinned planar_ordered directory")
    args = parser.parse_args()
    count = check_files()
    data, _, totals = read()
    if args.gupta:
        for name, digest in data["planar_triples"]["sha256"].items():
            pinned(args.gupta / name, digest)
    print(json.dumps(dict(files=count, conditional=totals, external_files_checked=bool(args.gupta)),
                     indent=2))


if __name__ == "__main__":
    main()
