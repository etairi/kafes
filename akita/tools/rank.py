"""rank.py <estimator checkout> <queries.jsonl> [--jobs J]: least ranks for presets.py.

For each query {"d", "m", "bound", "guess"[, "target", "lo", "hi"]}, the least rank n whose
n d by m d instance costs at least the target (100 by default) under the estimator calls of
lgsa_actual.py (ADPS16 classical, no ignored columns, infinity norm): LGSA at the full width m d,
GSA at 2, 3 and 4 times n d columns within the width, the lesser of them. The walk starts at the
guess (presets.py's model) and moves down while the level holds and up while it does not. This is a
quick stand-in for lgsa_actual.py, whose grids are finer, for choosing ranks (ranks.jsonl): the
presets are costed by lgsa_actual.py itself, and presets.py takes the larger of this rank and its
model's, as LGSA's least need not lie at the full width."""
import json
import math
import sys
from multiprocessing import Pool

EST, QUERIES = sys.argv[1], sys.argv[2]
JOBS = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else 8
Q = 4294967197


def init():
    sys.path.insert(0, EST)


def call(n, m, bound, shape):
    from estimator import RC, SIS
    from sage.all import log, oo
    try:
        c = SIS.lattice.cost_zeta(zeta=0, params=SIS.Parameters(n=n, q=Q, m=m, length_bound=bound, norm=oo),
                                  red_cost_model=RC.ADPS16, red_shape_model=shape)
        v = float(log(c["rop"], 2))
        return v if not math.isnan(v) else -math.inf
    except OverflowError:
        return math.inf
    except Exception:
        return -math.inf


def cost(n, cols, bound):
    out = {"lgsa": call(n, cols, bound, "lgsa")}
    g = [(k * n, call(n, k * n, bound, "gsa")) for k in (2, 3, 4) if n + 2 <= k * n <= cols]
    if not g and cols >= n + 2:
        g = [(cols, call(n, cols, bound, "gsa"))]
    out["gsa"] = min(g, key=lambda x: x[1]) if g else None
    out["min"] = min([out["lgsa"]] + ([out["gsa"][1]] if g else []))
    return out


def least(q):
    d, m, bound = q["d"], q["m"], q["bound"]
    target = q.get("target", 100)
    lo, hi = q.get("lo", 1), q.get("hi", 64)
    seen = {}

    def ok(n):
        if n not in seen:
            seen[n] = cost(n * d, m * d, bound)
        return seen[n]["min"] >= target

    n = max(lo, q["guess"])
    if ok(n):
        while n > lo and ok(n - 1):
            n -= 1
    else:
        while not ok(n):
            if n >= hi:
                return dict(q, least=None, seen={str(k): v for k, v in sorted(seen.items())})
            n += 1
    return dict(q, least=n, seen={str(k): v for k, v in sorted(seen.items())})


if __name__ == "__main__":
    qs = [json.loads(line) for line in open(QUERIES) if line.strip()]
    with Pool(JOBS, initializer=init) as pool:
        for r in pool.imap_unordered(least, qs):
            print(json.dumps(r), flush=True)
