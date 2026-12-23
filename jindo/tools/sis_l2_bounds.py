"""Euclidean Module-SIS from the Lattice Estimator, for kafes-jindo's levels (100 and 128 bits).

Jindo's binding (Theorem 1 of ePrint 2026/044, Definition 3) is Module-SIS in the Euclidean norm:
MSIS_{q, mu, beta} asks for x != 0 with [A | I_mu] x = 0 (mod q) and ||x||_2 < beta. With n = mu d
rows of Z_q this is the estimator's SIS with norm=2.

The estimator (github.com/malb/lattice-estimator, commit 6876cd0) costs Euclidean SIS by one
lattice reduction (`SISLattice.cost_euclidean`): for an attack on d of the columns, the root
Hermite factor delta(d) = 2^((log2 beta - (n/d) log2 q)/(d - 1)) is needed, the block size is the
least b with Chen's delta(b) <= delta(d) (`reduction.beta`), and the cost under ADPS16 in its
classical mode is 2^(0.292 b) (core-SVP, the model of kafes' levels). Left to itself it takes d =
min(floor(sqrt(n log q / log delta)), m), the optimum of the Micciancio-Regev approximation.

This script minimises over d instead, as kafes-hachi's `tools/sis_bounds.py` minimises over the
columns: log2 delta(d) = (L_beta - n L_q / d)/(d - 1) (L = log2) is unimodal in d (its derivative
changes sign once, at d* = (n L_q + sqrt(n L_q (n L_q - L_beta)))/L_beta), so the least block size
over the integers d in (n, m] is at an integer next to d*, or at m if d* > m. It costs, with
`cost_euclidean(params, d=...)`, every integer d within 4 of d* (clipped to (n, m]) and the
estimator's own choice, and keeps the cheapest.

Modes:

- table (default): for rows N and bit lengths k, with q = 2^(k-1) (the smallest k-bit modulus, at
  which the attack is cheapest for a given bound, so an entry holds for every modulus of k bits)
  and unlimited columns, the largest t in sixteenths such that every bound up to 2^(t/16) costs at
  least 2^lambda. A bound must stay below q (the estimator refuses beta >= q, which has the
  trivial solution q e_1). Same layout as kafes-hachi's `SIS_BOUND_*` tables.
- --instances FILE: JSON lines {"id", "n", "q", "bound", "m", "d_ring"} with q and bound exact
  integers (strings), costed at their q, bound and m, with the least rank (a multiple of d_ring
  rows) that reaches each level at that q and bound.

Run with Sage's Python:

    sage -python sis_l2_bounds.py ESTIMATOR --jobs 7 > sis_l2_table.jsonl
    sage -python sis_l2_bounds.py ESTIMATOR --instances instances_sis.jsonl > sis_l2_instances.jsonl
"""

import argparse
import json
import math
import multiprocessing
import subprocess
import sys
import time

LEVELS = (100, 128)
STEP = 16  # sixteenths of a bit
ROWS = tuple([256 * i for i in range(1, 17)] + [4096 + 512 * i for i in range(1, 17)])
BITS = tuple(range(30, 191))
WINDOW = 4
UNLIMITED = 1 << 40  # columns available to the attacker in table mode


def setup(path):
    sys.path.insert(0, path)


def d_star(n, lq, lb):
    """The real maximiser of (lb - n lq / d)/(d - 1)."""
    c = n * lq
    disc = c * (c - lb)
    if disc <= 0:
        return None
    return (c + math.sqrt(disc)) / lb


def cost_at(n, q, bound, m, d):
    """(log2 rop, block size) of `cost_euclidean` with d columns."""
    from estimator import RC, SIS
    from estimator.sis_lattice import SISLattice
    from sage.all import log, oo

    params = SIS.Parameters(n=n, q=q, m=m, length_bound=bound, norm=2)
    c = SISLattice.cost_euclidean(params, d=d, red_cost_model=RC.ADPS16)
    rop = c["rop"]
    if rop == oo:
        return math.inf, None
    return float(log(rop, 2)), int(c["beta"])


def estimator_default(n, q, bound, m):
    """The estimator's own answer (`SIS.lattice`, its choice of d)."""
    from estimator import RC, SIS
    from sage.all import log, oo

    params = SIS.Parameters(n=n, q=q, m=m, length_bound=bound, norm=2)
    c = SIS.lattice(params, red_cost_model=RC.ADPS16)
    rop = c["rop"]
    return (math.inf if rop == oo else float(log(rop, 2))), int(c["beta"]), int(c["d"])


def least_cost(n, q, bound, m):
    """(log2 cost, block size, d) of the cheapest attack over the columns d in (n, m]."""
    from estimator.sis_lattice import SISLattice
    from estimator import SIS

    lq = math.log2(q)
    lb = math.log2(bound)
    cands = set()
    ds = d_star(n, lq, lb)
    if ds is not None:
        centre = min(int(ds), m)
        cands.update(range(centre - WINDOW, centre + WINDOW + 1))
    cands.add(m)
    params = SIS.Parameters(n=n, q=q, m=m, length_bound=bound, norm=2)
    cands.add(min(int(SISLattice._opt_sis_d(params)), m))
    best = (math.inf, None, None)
    for d in sorted(cands):
        if d <= n or d > m:
            continue
        c, b = cost_at(n, q, bound, m, d)
        if c < best[0]:
            best = (c, b, d)
    return best


def threshold(n, k, lam, cache):
    """Largest t (sixteenths) with every bound up to 2^(t/16) costing >= 2^lam at q = 2^(k-1)."""
    q = 2 ** (k - 1)

    def cost(steps):
        if steps not in cache:
            cache[steps] = least_cost(n, q, 2.0 ** (steps / STEP), UNLIMITED)[0]
        return cache[steps]

    lo, hi = STEP, (k - 1) * STEP - 1  # bounds 2 .. just below q
    if cost(lo) < lam:
        return None
    if cost(hi) >= lam:
        return hi
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if cost(mid) >= lam:
            lo = mid
        else:
            hi = mid
    return lo


def entry(args):
    path, n, k = args
    setup(path)
    start = time.time()
    cache = {}
    out = {"rows": n, "bits": k}
    for lam in LEVELS:
        out[str(lam)] = threshold(n, k, lam, cache)
    out["evaluations"] = len(cache)
    out["seconds"] = round(time.time() - start, 1)
    return out


def instance(args):
    path, r = args
    setup(path)
    n, q, bound, m, d_ring = int(r["n"]), int(r["q"]), int(r["bound"]), int(r["m"]), int(r["d_ring"])
    out = dict(r)
    out["log2_q"] = round(math.log2(q), 4)
    out["log2_bound"] = round(math.log2(bound), 4)
    if bound >= q:
        out["error"] = "bound >= q: trivial solution q e_1"
        return out
    c, b, d = least_cost(n, q, bound, m)
    out["least"] = {"log2_cost": round(c, 2), "beta": b, "d": d}
    try:
        dc, db, dd = estimator_default(n, q, bound, m)
        out["estimator_default"] = {"log2_cost": round(dc, 2), "beta": db, "d": dd}
    except Exception as e:  # noqa: BLE001
        out["estimator_default"] = f"{type(e).__name__}: {e}"
    # The least rank (rows a multiple of d_ring) reaching each level at this q, bound and the
    # instance's columns per row unchanged (m grows with the rank by d_ring per rank).
    extra = m - n  # columns beyond the identity block
    for lam in LEVELS:
        rank = None
        for mu in range(1, 65):
            rows = mu * d_ring
            cc = least_cost(rows, q, bound, extra + rows)[0]
            if cc >= lam:
                rank = mu
                break
        out[f"least_rank_{lam}"] = rank
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("estimator")
    ap.add_argument("--rows", type=int, nargs="*", default=list(ROWS))
    ap.add_argument("--bits", type=int, nargs="*", default=list(BITS))
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--instances", help="JSON lines of instances to cost")
    a = ap.parse_args()
    commit = subprocess.run(
        ["git", "-C", a.estimator, "rev-parse", "HEAD"], capture_output=True, text=True
    ).stdout.strip()
    head = {"estimator": commit, "levels": LEVELS, "step": STEP, "model": "RC.ADPS16 classical",
            "norm": 2}
    if a.instances:
        rows = [json.loads(line) for line in open(a.instances) if line.strip()]
        head["mode"] = "instances"
        print(json.dumps(head), flush=True)
        with multiprocessing.Pool(a.jobs) as pool:
            for r in pool.imap(instance, [(a.estimator, r) for r in rows]):
                print(json.dumps(r), flush=True)
        return
    head["mode"] = "table"
    head["q"] = "2^(bits-1)"
    print(json.dumps(head), flush=True)
    work = [(a.estimator, n, k) for n in a.rows for k in a.bits]
    with multiprocessing.Pool(a.jobs, maxtasksperchild=64) as pool:
        for r in pool.imap_unordered(entry, work, chunksize=4):
            print(json.dumps(r), flush=True)


if __name__ == "__main__":
    main()
