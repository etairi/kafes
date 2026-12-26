"""sis_grid_check.py <estimator checkout> <sis_costed.jsonl> [--jobs J]: a check of the grid of
column counts over which tools/lgsa_actual.py takes the LGSA's least. For each instance of the
list that meets a level, at a cost within 3 bits of the highest level it meets, the LGSA cost of
lgsa_actual.py (the same call) at every count of ratio 1.005 between the two neighbours, in
lgsa_actual.py's grid of ratio 1.2, of the count where the least lies, and at every count within
16 of it, and for the instances within 2 bits also at every count of ratio 1.02 from N + 2 to the
instance's columns. One JSON line per instance: the grid's least, the least over these counts
(the count, the cost, the block size), the number of counts, the change, and with the lower of the
GSA's least and this least, its margin over the highest level that the instance meets and the
levels that it still meets. Run with Sage's Python."""
import json, math, sys
from multiprocessing import Pool

EST, COSTED = sys.argv[1], sys.argv[2]
JOBS = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else 4

def init():
    sys.path.insert(0, EST)

def cost_at(t):
    n, q, bound, m = t
    from estimator import RC, SIS
    from sage.all import log, oo
    try:
        c = SIS.lattice.cost_zeta(zeta=0, params=SIS.Parameters(n=n, q=q, m=m, length_bound=bound, norm=oo),
                                  red_cost_model=RC.ADPS16, red_shape_model="lgsa")
        v = float(log(c["rop"], 2))
        return (t, v if not math.isnan(v) else -math.inf, int(c.get("beta", 0)))
    except OverflowError:
        return (t, math.inf, 0)
    except Exception:
        return (t, -math.inf, 0)

def geometric(lo, hi, ratio):
    """The counts of lgsa_actual.py's grid, at this ratio, from lo to hi."""
    ms, m = [], lo
    while m < hi:
        ms.append(int(m)); m = max(m + 1, m * ratio)
    ms.append(hi)
    return ms

def counts(r):
    """The counts at which an instance is costed, or None if it is not checked."""
    if not r["meets"]:
        return None
    n, cols, mstar = r["rows"], r["columns"], r["lgsa"][0]
    margin = r["cost"] - max(r["meets"])
    if margin >= 3:
        return None
    g = geometric(n + 2, cols, 1.2)
    k = g.index(mstar)
    ms = set(geometric(g[max(k - 1, 0)], g[min(k + 1, len(g) - 1)], 1.005))
    ms |= set(range(max(n + 2, mstar - 16), min(cols, mstar + 16) + 1))
    if margin < 2:
        ms |= set(geometric(n + 2, cols, 1.02))
    return sorted(m for m in ms if n + 2 <= m <= cols)

if __name__ == "__main__":
    todo = []
    for line in open(COSTED):
        r = json.loads(line)
        ms = counts(r)
        if ms is not None:
            todo.append((r, ms))
    # Every count of every instance in one pool, the widest first, so that no worker waits for
    # the others between instances. The cost does not depend on the instance's columns, so
    # instances that differ only there share their counts.
    tasks = sorted({(r["rows"], r["q"], r["bound"], m) for r, ms in todo for m in ms}, key=lambda t: -t[3])
    with Pool(JOBS, initializer=init) as pool:
        cost = {t: (v, beta) for t, v, beta in pool.imap_unordered(cost_at, tasks)}
    for r, ms in todo:
        n, q, bound, cols = r["rows"], r["q"], r["bound"], r["columns"]
        best = min(((m,) + cost[(n, q, bound, m)] for m in ms), key=lambda x: x[1])
        least = min(r["gsa"][1], best[1])
        # Differences of the rounded costs, so that they print as hundredths (+ 0.0 drops a -0.0).
        print(json.dumps({"rows": n, "log2q": round(math.log2(q), 2), "bound": bound, "columns": cols,
                          "meets": r["meets"], "grid_least": r["lgsa"],
                          "least": [best[0], round(best[1], 2), best[2]], "counts": len(ms),
                          "change": round(round(best[1], 2) - r["lgsa"][1], 2) + 0.0,
                          "margin": round(round(least, 2) - max(r["meets"]), 2) + 0.0,
                          "still_meets": [lv for lv in r["meets"] if least >= lv]}), flush=True)
