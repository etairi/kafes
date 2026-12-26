"""Writes kafes-hachi's list of costed Module-SIS instances (`docs/parameters.md`, "The costed
instances"), without Sage or the estimator.

The inputs are the outputs of the costing, all in this directory:

- `sis_probe.txt`: the PROBE lines that were costed, `PROBE <case> <step> <matrix> <rows> <bound>
  <columns> <q>`, each instance (rows, bound, columns, q) of a Module-SIS check of the rules, from
  the loop that builds the list (`docs/testing.md`),
- `sis_costs.jsonl`: the lines that `lgsa_actual.py` printed for them, one per instance, with the
  least log2 cost over a grid of the number of columns m (ratio 1.2) and the m and block size
  where it lies, under the GSA ("gsa", m up to min(columns, 16 * rows)) and under the LGSA
  ("lgsa", m up to the columns),
- `sis_euclidean.jsonl`: the lines that `sis_euclidean.py` printed, one per instance whose costs
  are both infinite: the cost of Euclidean SIS at the bound beta sqrt(columns).

An instance meets a level of lambda bits when the lower of its two costs is at least lambda. An
infinite cost is not counted, and with both infinite the Euclidean cost decides. A cost of -inf
(an exception or not a number at some m) fails every level.

    python3 hachi/tools/sis_costed.py [--jsonl hachi/tools/sis_costed.jsonl] [--rust hachi/src/security/sis_costed.rs]
    python3 hachi/tools/sis_costed.py --euclidean-todo FILE

writes the list as JSON lines ordered by modulus, rows, bound and columns, one instance per line,
and the Rust list from it, or the instances that still need a Euclidean cost, one per line as
`rows bound columns q`. It checks that every line of `sis_costs.jsonl` matches one instance of
the probe, and prints what it found: the instances, those that meet each level, those whose cost
lies within a hundredth of a bit of a level (where the rounding of the costs to hundredths could
decide), and the pairs of a passing and a failing instance whose costs contradict the reductions
(a passing instance with at most the failing one's rows, at least its bound and at least its
columns).
"""

import argparse
import json
import math
import os
import sys

ESTIMATOR = "6876cd014402e136663b93143283fae37c455ff7"
LEVELS = (100, 128)
HERE = os.path.dirname(os.path.abspath(__file__))


def finite_or(value):
    """The JSON form of a cost: the number, or the string "inf" or "-inf"."""
    if isinstance(value, float) and math.isinf(value):
        return "inf" if value > 0 else "-inf"
    return value


def load_probe(path):
    """(rows, bound, columns) -> the set of moduli of the probe's instances with them."""
    moduli = {}
    for line in open(path):
        p = line.split()
        if len(p) != 8 or p[0] != "PROBE":
            continue
        rows, bound, cols, q = int(p[4]), int(p[5]), int(p[6]), int(p[7])
        moduli.setdefault((rows, bound, cols), set()).add(q)
    return moduli


def modulus(moduli, rows, bound, cols, log2q):
    """The probe's modulus of an output line, matched by its rows, bound, columns and log2 q."""
    found = [q for q in moduli.get((rows, bound, cols), ()) if round(math.log2(q), 2) == log2q]
    if len(found) != 1:
        sys.exit(f"no single modulus of the probe for {rows} {bound} {cols} at log2 q = {log2q}: {found}")
    return found[0]


def load(directory):
    """The instances, keyed by (q, rows, bound, columns), with their costs."""
    moduli = load_probe(os.path.join(directory, "sis_probe.txt"))
    instances = {}
    path = os.path.join(directory, "sis_costs.jsonl")
    for line in open(path):
        if not line.strip():
            continue
        r = json.loads(line)
        q = modulus(moduli, r["rows"], r["bound"], r["cols"], r["log2q"])
        key = (q, r["rows"], r["bound"], r["cols"])
        entry = {"gsa": r["gsa"], "lgsa": r["lgsa"]}
        if key in instances and instances[key] != entry:
            sys.exit(f"two different costs of {key}: {instances[key]} and {entry}")
        instances[key] = entry
    path = os.path.join(directory, "sis_euclidean.jsonl")
    if os.path.exists(path):
        for line in open(path):
            if not line.strip():
                continue
            r = json.loads(line)
            key = (r["q"], r["rows"], r["bound"], r["cols"])
            if key not in instances:
                sys.exit(f"a Euclidean cost of {key}, which sis_costs.jsonl does not cost")
            instances[key]["euclidean"] = r
    return instances


def cost(entry):
    """The cost that decides, or None if none is finite."""
    g, l = entry["gsa"][1], entry["lgsa"][1]
    if g == -math.inf or l == -math.inf:
        return -math.inf
    finite = [c for c in (g, l) if not math.isinf(c)]
    if finite:
        return min(finite)
    e = entry.get("euclidean")
    if e is None or math.isinf(e["cost"]):
        return None if e is None or e["cost"] > 0 else -math.inf
    return e["cost"]


def lines(instances):
    """The JSON lines of the list."""
    out = []
    for key in sorted(instances):
        q, rows, bound, cols = key
        entry = instances[key]
        c = cost(entry)
        line = {
            "q": q,
            "rows": rows,
            "bound": bound,
            "columns": cols,
            "gsa": [finite_or(x) for x in entry["gsa"]],
            "lgsa": [finite_or(x) for x in entry["lgsa"]],
        }
        e = entry.get("euclidean")
        if e is not None:
            line["norm"] = "euclidean"
            line["euclidean_bound"] = e["euclidean_bound"]
            line["euclidean"] = [e["d"], finite_or(e["cost"]), e["beta"]]
        else:
            line["norm"] = "infinity"
        line["cost"] = finite_or(c) if c is not None else None
        line["meets"] = [lam for lam in LEVELS if c is not None and c >= lam]
        out.append(line)
    return out


def bits(value):
    """The Rust `Bits` of a cost."""
    if value == "inf":
        return "Bits::Infinite"
    if value == "-inf" or (isinstance(value, float) and math.isnan(value)):
        return "Bits::Failed"
    return f"Bits::Finite({round(value * 100)})"


def covers(f, e):
    """Whether the instance f covers the instance e: the same modulus, at most its rows, at least
    its bound and at least its columns."""
    return (f["q"] == e["q"] and f["rows"] <= e["rows"] and f["bound"] >= e["bound"]
            and f["columns"] >= e["columns"])


def frontier(listed, lam):
    """The indices of the instances that meet lam bits and that no other instance meeting lam
    bits covers: an instance covered by one that meets the level adds nothing to the rule."""
    meeting = [i for i, l in enumerate(listed) if lam in l["meets"]]
    return [i for i in meeting
            if not any(j != i and covers(listed[j], listed[i]) for j in meeting)]


def rust(listed):
    """The Rust list."""
    out = [
        "// Generated by hachi/tools/sis_costed.py from tools/sis_costed.jsonl: do not edit.",
        f"// The Lattice Estimator at commit {ESTIMATOR}: tools/lgsa_actual.py for the costs in the",
        "// infinity norm under the GSA and the LGSA, tools/sis_euclidean.py for the Euclidean ones.",
        "",
        "use super::{Bits, Costed};",
        "",
        "/// The costed Module-SIS instances, ordered by modulus, rows, bound and columns: the costs in",
        "/// hundredths of a bit.",
        f"pub(crate) static SIS_COSTED: [Costed; {len(listed)}] = [",
    ]
    for line in listed:
        euclidean = "None"
        if line["norm"] == "euclidean":
            euclidean = f"Some({bits(line['euclidean'][1])})"
        out.append(
            f"    Costed {{ q: {line['q']}, rows: {line['rows']}, bound: {line['bound']}, "
            f"width: {line['columns']}, gsa: {bits(line['gsa'][1])}, lgsa: {bits(line['lgsa'][1])}, "
            f"euclidean: {euclidean} }},"
        )
    out.append("];")
    for lam in LEVELS:
        front = frontier(listed, lam)
        out += [
            "",
            f"/// The indices in [`SIS_COSTED`] of the instances that meet {lam} bits and that no other",
            f"/// instance meeting {lam} bits covers, in order: the ones that the rule reads at {lam} bits.",
            f"pub(crate) const SIS_FRONTIER_{lam}: [u16; {len(front)}] = {front};",
        ]
    return "\n".join(out) + "\n"


def report(listed):
    """Prints the counts, the costs near a level and the contradictions of the reductions."""
    print(f"{len(listed)} instances", file=sys.stderr)
    for lam in LEVELS:
        print(f"  {sum(lam in l['meets'] for l in listed)} meet {lam} bits", file=sys.stderr)
    for l in listed:
        c = l["cost"]
        if isinstance(c, (int, float)) and any(lam <= c < lam + 0.01 for lam in LEVELS):
            print(f"  within a hundredth of a level: {l}", file=sys.stderr)
        if l["cost"] is None:
            print(f"  no finite cost: {l}", file=sys.stderr)
    for lam in LEVELS:
        passing = [l for l in listed if lam in l["meets"]]
        failing = [l for l in listed if lam not in l["meets"]]
        for f in failing:
            for p in passing:
                if (p["q"] == f["q"] and p["rows"] <= f["rows"] and p["bound"] >= f["bound"]
                        and p["columns"] >= f["columns"]):
                    print(f"  at {lam} bits, {p} passes and {f} fails", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dir", default=HERE)
    parser.add_argument("--jsonl")
    parser.add_argument("--rust")
    parser.add_argument("--euclidean-todo")
    args = parser.parse_args()
    instances = load(args.dir)
    if args.euclidean_todo:
        with open(args.euclidean_todo, "w") as f:
            for (q, rows, bound, cols), entry in sorted(instances.items()):
                both = math.isinf(entry["gsa"][1]) and math.isinf(entry["lgsa"][1])
                if both and entry["gsa"][1] > 0 and entry["lgsa"][1] > 0 and "euclidean" not in entry:
                    f.write(f"{rows} {bound} {cols} {q}\n")
        return
    listed = lines(instances)
    report(listed)
    if args.jsonl:
        with open(args.jsonl, "w") as f:
            for line in listed:
                f.write(json.dumps(line) + "\n")
    if args.rust:
        with open(args.rust, "w") as f:
            f.write(rust(listed))


if __name__ == "__main__":
    main()
