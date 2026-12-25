"""sis_euclid.py <estimator checkout> <rows> <bound> <cols> [--jobs J]: a Euclidean lower bound on
the cost of one Module-SIS instance in the infinity norm, for the instances where the estimator's
infinity-norm calls of lgsa_actual.py overflow at some widths of its grids (sis_small.py records
each call).

A nonzero kernel vector of infinity norm at most `bound` with m columns has Euclidean norm at most
bound * sqrt(m), and m is at most the matrix's width `cols`, so the cost of SIS in the Euclidean
norm at the bound bound * sqrt(cols) is at most the cost of the instance: an attack on the
infinity-norm instance solves this Euclidean one. The script asks the estimator for that cost
under the classical core-SVP model ADPS16 (`SIS.lattice.cost_euclidean`), at every width of
lgsa_actual.py's grid (from rows + 2 up to `cols` by factors of 1.2) and at the estimator's own
optimal width, and writes one JSON line per width, then one with the least cost."""
import json, math, sys
from multiprocessing import Pool

EST = sys.argv[1]
ROWS, BOUND, COLS = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
JOBS = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else 4
Q = 4294967197


def init():
    sys.path.insert(0, EST)


def call(d):
    from estimator import RC, SIS
    from sage.all import log, sqrt
    params = SIS.Parameters(n=ROWS, q=Q, m=COLS, length_bound=BOUND * sqrt(COLS), norm=2)
    try:
        if d is None:
            c = SIS.lattice(params, red_cost_model=RC.ADPS16)
        else:
            c = SIS.lattice.cost_euclidean(params, d=d, red_cost_model=RC.ADPS16)
        v = float(log(c["rop"], 2))
        return dict(d=None if d is None else int(d), cost=None if math.isnan(v) else round(v, 2),
                    beta=int(c.get("beta", 0)))
    except Exception as e:
        return dict(d=None if d is None else int(d), cost=None, error=type(e).__name__ + ": " + str(e))


def grid(n, cap):
    # lgsa_actual.py's grid
    ms, m = [], n + 2
    while m < cap:
        ms.append(int(m))
        m = max(m + 1, m * 1.2)
    ms.append(cap)
    return ms


if __name__ == "__main__":
    tasks = grid(ROWS, COLS) + [None]
    with Pool(JOBS, initializer=init) as pool:
        rows = pool.map(call, tasks)
    for r in rows:
        print(json.dumps(dict(rows=ROWS, bound=BOUND, cols=COLS, l2_bound=round(BOUND * math.sqrt(COLS), 2), **r)),
              flush=True)
    costs = [r["cost"] for r in rows if r["cost"] is not None and r["cost"] != math.inf]
    print(json.dumps(dict(rows=ROWS, bound=BOUND, cols=COLS, least=min(costs) if costs else None)), flush=True)
