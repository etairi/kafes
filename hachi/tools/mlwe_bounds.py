"""Module-LWE bounds from the Lattice Estimator, for the masks of kafes-hachi's levels.

A masked commitment adds A' rho to every inner commitment, with A' = [A'_1 | I] and the
coefficients of rho = (rho_1, rho_2) uniform in the b digits [-floor(b/2), ceil(b/2) - 1]. So
(A'_1, A'_1 rho_1 + rho_2) is a Module-LWE sample of rank nu, whose secret rho_1 and error rho_2
have that distribution, and the commitments hide under Module-LWE in dimension n = nu d.

For each level lambda, base b and bit length k, this finds the least n, in steps of 64 up to
8192, such that the Lattice Estimator's lattice attacks on LWE (primal uSVP, BDD and its two
hybrids, the dual attack and its hybrid) cost at least 2^lambda:

- the cost model is ADPS16 in its classical mode, core-SVP 2^(0.292 b), as for the costed
  Module-SIS instances (`lgsa_actual.py`),
- the modulus is q = 2^k, above every modulus of k bits: for a given noise a larger modulus only
  makes the attacks cheaper, so an entry holds for every modulus of k bits,
- the attacker has as many samples as it wants (m = oo): the commitments of all chunks share
  A'_1.

Run with Sage:

    sage -python hachi/tools/mlwe_bounds.py <lattice-estimator checkout> --jobs 8 --rust FILE > mlwe_table.jsonl

Write the table again from a saved run with `--from-jsonl mlwe_table.jsonl --rust FILE`, and check
a saved run with `--check mlwe_table.jsonl`: every attack's cost at each entry's n and at n - 64,
with no exception of the estimator caught. An attack that fails or is missing counts as insecure.
`--skip FILE` leaves out the entries that an earlier run's file holds, to finish a run in parts.
"""

import argparse
import json
import math
import multiprocessing
import subprocess
import sys
import time

LEVELS = (100, 128)
BASES = (3, 4, 8, 16, 32)
BITS = (24, 28, 32, 36, 40, 44, 48, 52, 56, 60, 64)
STEP = 64
MAX_DIM = 8192
# Attacks that are not lattice reduction, far more expensive for these noises.
DENY = ("arora-gb", "bkw")


# The estimator's lattice attacks on LWE that `LWE.estimate` runs once DENY is left out.
ATTACKS = ("usvp", "bdd", "bdd_hybrid", "bdd_mitm_hybrid", "dual", "dual_hybrid")


def attack_costs(n, k, b):
    """log2 of the core-SVP cost of each of the estimator's lattice attacks, with every exception
    raised rather than skipped."""
    from estimator import LWE, ND, RC
    from sage.all import log, oo

    lo = -(b // 2)
    hi = (b + 1) // 2 - 1
    dist = ND.Uniform(lo, hi)
    params = LWE.Parameters(n=n, q=2**k, Xs=dist, Xe=dist, m=oo)
    results = LWE.estimate(
        params,
        red_cost_model=RC.ADPS16,
        deny_list=DENY,
        jobs=1,
        quiet=True,
        catch_exceptions=False,
    )
    return {name: float(log(cost["rop"], 2)) for name, cost in results.items()}


def log2_cost(n, k, b):
    """log2 of the least core-SVP cost of the estimator's lattice attacks, or -inf (insecure) if
    an attack fails or is missing."""
    try:
        costs = attack_costs(n, k, b)
    except Exception as e:  # noqa: BLE001
        print(f"failure n={n} k={k} b={b}: {type(e).__name__}: {e}", file=sys.stderr, flush=True)
        return -math.inf
    if set(costs) != set(ATTACKS) or any(math.isnan(c) for c in costs.values()):
        print(f"missing n={n} k={k} b={b}: {sorted(costs)}", file=sys.stderr, flush=True)
        return -math.inf
    return min(costs.values())


def check(args):
    """The check of one entry: every attack's cost at n and at n - 64."""
    path, k, b, lam, n = args
    sys.path.insert(0, path)
    out = {"bits": k, "base": b, "level": lam, "n": n}
    for m in (n, n - STEP):
        if m < STEP:
            continue
        try:
            out[str(m)] = {a: round(c, 2) for a, c in attack_costs(m, k, b).items()}
        except Exception as e:  # noqa: BLE001
            out[str(m)] = f"{type(e).__name__}: {e}"
    above = out.get(str(n))
    below = out.get(str(n - STEP))
    out["holds"] = (
        isinstance(above, dict)
        and set(above) == set(ATTACKS)
        and min(above.values()) >= lam
        and (below is None or (isinstance(below, dict) and min(below.values()) < lam))
    )
    return out


def least_dimension(k, b, lam, cache, start):
    """The least n (a multiple of STEP, at most MAX_DIM) with a cost of at least 2^lam, or None,
    for a cost that grows with n: a bracket [lo, hi] of a failing and a passing number of steps,
    narrowed by the secant through its ends (the cost is close to linear in n) or, when that does
    not halve it, by bisection, until hi = lo + 1. The search starts at `start`."""
    top = MAX_DIM // STEP

    def cost(steps):
        n = steps * STEP
        if n not in cache:
            cache[n] = log2_cost(n, k, b)
        return cache[n]

    lo, hi = 0, None  # 0: no failing step known
    s = min(max(round(start / STEP), 1), top)
    width = top
    bisect = False
    while True:
        c = cost(s)
        if c >= lam:
            hi = s if hi is None else min(hi, s)
        else:
            lo = max(lo, s)
        if hi is None:
            if s == top:
                return None
            g = math.ceil(s * lam / c) if math.isfinite(c) and c > 0 else 2 * s
            s = min(max(g, s + 1), 4 * s, top)
            continue
        if hi - lo <= 1:
            return hi * STEP
        c_hi = cost(hi)
        c_lo = cost(lo) if lo > 0 else -math.inf
        if not bisect and math.isfinite(c_lo) and c_hi > c_lo:
            g = math.ceil(lo + (lam - c_lo) * (hi - lo) / (c_hi - c_lo))
        elif not bisect and lo == 0 and math.isfinite(c_hi) and c_hi > 0:
            g = math.ceil(hi * lam / c_hi)
        else:
            g = (lo + hi) // 2
        s = min(max(g, lo + 1), hi - 1)
        # Bisect next when this step did not halve the bracket.
        bisect = (hi - lo) * 2 > width
        width = hi - lo


def entry(args):
    path, k, b = args
    sys.path.insert(0, path)
    start = time.time()
    cache = {}
    out = {"bits": k, "base": b}
    first = 1024
    for lam in LEVELS:
        found = least_dimension(k, b, lam, cache, first)
        out[str(lam)] = found
        # The next level needs more: start from this one's answer, scaled.
        first = found * LEVELS[-1] / lam if found else MAX_DIM
    out["costs"] = {str(n): round(c, 2) for n, c in sorted(cache.items())}
    out["seconds"] = round(time.time() - start, 1)
    return out


def write_rust(path, commit, results):
    bits = list(BITS)
    bases = list(BASES)
    by = {(r["bits"], r["base"]): r for r in results}
    lines = [
        "// Generated by hachi/tools/mlwe_bounds.py from the Lattice Estimator at commit",
        f"// {commit}: do not edit.",
        "",
        "/// The bit lengths $k$ of the table.",
        f"pub(crate) const MLWE_BITS: [u32; {len(bits)}] = {bits};",
        "/// The bases $b$ of the table.",
        f"pub(crate) const MLWE_BASES: [u64; {len(bases)}] = {bases};",
    ]
    for lam in LEVELS:
        lines.append(
            f"/// At {lam} bits: the least Module-LWE dimension $\\nu d$ for the masks, or 0."
        )
        lines.append(
            f"pub(crate) const MLWE_DIM_{lam}: [[u16; {len(bases)}]; {len(bits)}] = ["
        )
        for k in bits:
            vals = [by.get((k, b), {}).get(str(lam)) or 0 for b in bases]
            lines.append("    [" + ", ".join(str(v) for v in vals) + "],")
        lines.append("];")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("estimator", nargs="?", help="a checkout of the Lattice Estimator")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--rust", help="write the table as Rust to this file")
    ap.add_argument("--from-jsonl", help="read the entries of an earlier run")
    ap.add_argument(
        "--check",
        help="check the entries of an earlier run: every attack at n and n - 64, no exception caught",
    )
    ap.add_argument(
        "--skip", help="leave out the entries (bit length and base) of an earlier run's file"
    )
    a = ap.parse_args()
    if a.check:
        lines = [json.loads(line) for line in open(a.check)][1:]
        work = [
            (a.estimator, r["bits"], r["base"], lam, r[str(lam)])
            for r in lines
            for lam in LEVELS
            if r[str(lam)]
        ]
        with multiprocessing.Pool(a.jobs) as pool:
            for r in pool.imap_unordered(check, work):
                print(json.dumps(r), flush=True)
        return
    if a.from_jsonl:
        lines = [json.loads(line) for line in open(a.from_jsonl)]
        if a.rust:
            write_rust(a.rust, lines[0]["estimator"], lines[1:])
        return
    if not a.estimator:
        ap.error("the estimator checkout is needed unless --from-jsonl is given")
    commit = subprocess.run(
        ["git", "-C", a.estimator, "rev-parse", "HEAD"], capture_output=True, text=True
    ).stdout.strip()
    print(json.dumps({"estimator": commit, "levels": LEVELS, "step": STEP}), flush=True)
    done = set()
    if a.skip:
        done = {(r["bits"], r["base"]) for r in map(json.loads, list(open(a.skip))[1:])}
    work = [(a.estimator, k, b) for k in BITS for b in BASES if (k, b) not in done]
    results = []
    with multiprocessing.Pool(a.jobs) as pool:
        for r in pool.imap_unordered(entry, work):
            print(json.dumps(r), flush=True)
            results.append(r)
    if a.rust:
        write_rust(a.rust, commit, results)


if __name__ == "__main__":
    main()
