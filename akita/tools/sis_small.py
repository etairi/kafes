"""sis_small.py <estimator checkout> <rows> <bound> <cols> [--jobs J]: the estimator calls of
lgsa_actual.py for one instance, at every width of its two grids, with each call's exception
reported instead of counted as a cost of minus infinity.

lgsa_actual.py prices an instance by the least cost over a grid of widths m: from rows + 2 up to
16 rows (GSA) or up to the matrix's own width (LGSA), in steps of a factor 1.2, under the classical
core-SVP model ADPS16 with no ignored columns. A call that raises counts as minus infinity there,
so an instance with one failing width gets no cost. For the compression maps of 32 rows the
estimator raises at the narrowest widths of the grid, with the errors that the output records.
This script makes the same calls at the same widths, with
the same estimator, and writes one JSON line per call: the width, the shape, the cost and the
block size, or the exception. The least cost over the widths where the estimator answers is the
cost that lgsa_actual.py would report if it skipped the failing widths."""
import json, math, sys
from multiprocessing import Pool

EST = sys.argv[1]
ROWS, BOUND, COLS = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
JOBS = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else 4
Q = 4294967197


def init():
    sys.path.insert(0, EST)


def call(args):
    m, shape = args
    from estimator import RC, SIS
    from sage.all import log, oo
    try:
        c = SIS.lattice.cost_zeta(zeta=0, params=SIS.Parameters(n=ROWS, q=Q, m=m, length_bound=BOUND, norm=oo),
                                  red_cost_model=RC.ADPS16, red_shape_model=shape)
        v = float(log(c["rop"], 2))
        return dict(m=m, shape=shape, cost=None if math.isnan(v) else round(v, 2), beta=int(c.get("beta", 0)))
    except Exception as e:
        return dict(m=m, shape=shape, cost=None, error=type(e).__name__ + ": " + str(e))


def grid(n, cap):
    # lgsa_actual.py's grid
    ms, m = [], n + 2
    while m < cap:
        ms.append(int(m))
        m = max(m + 1, m * 1.2)
    ms.append(cap)
    return ms


if __name__ == "__main__":
    tasks = [(m, "gsa") for m in grid(ROWS, min(COLS, 16 * ROWS))] + [(m, "lgsa") for m in grid(ROWS, COLS)]
    with Pool(JOBS, initializer=init) as pool:
        for r in pool.map(call, tasks):
            print(json.dumps(dict(rows=ROWS, bound=BOUND, cols=COLS, **r)), flush=True)
