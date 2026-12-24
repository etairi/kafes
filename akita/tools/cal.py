"""cal.py <estimator checkout> <points.jsonl> [--jobs J]: the estimator calls of lgsa_actual.py
(ADPS16 classical, no ignored columns, infinity norm) at single widths, for presets.py's model of
the costs: for each point {"n", "bound", "cols"}, LGSA at m = cols and GSA at m = min(cols, 3 n),
one JSON line per call with the cost and the block size, or the exception. cal_a.jsonl holds the
points of rows 256 to 2048, bounds 2^14 to 2^26 by factors of 4 and widths 2^13 to 2^19 by factors
of 4, cal_small.jsonl those of rows 64, 128 and 256, bounds 3 to 63 and widths 2^14 to 2^22."""
import json
import math
import sys
from multiprocessing import Pool

EST, PTS = sys.argv[1], sys.argv[2]
JOBS = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else 8
Q = 4294967197


def init():
    sys.path.insert(0, EST)


def call(args):
    n, m, bound, shape = args
    from estimator import RC, SIS
    from sage.all import log, oo
    try:
        c = SIS.lattice.cost_zeta(zeta=0, params=SIS.Parameters(n=n, q=Q, m=m, length_bound=bound, norm=oo),
                                  red_cost_model=RC.ADPS16, red_shape_model=shape)
        v = float(log(c["rop"], 2))
        return dict(n=n, m=m, bound=bound, shape=shape, cost=None if math.isnan(v) else v, beta=int(c.get("beta", 0)))
    except Exception as e:
        return dict(n=n, m=m, bound=bound, shape=shape, cost=None, error=type(e).__name__ + ": " + str(e)[:80])


if __name__ == "__main__":
    tasks = []
    for line in open(PTS):
        p = json.loads(line)
        tasks.append((p["n"], p["cols"], p["bound"], "lgsa"))
        tasks.append((p["n"], min(p["cols"], 3 * p["n"]), p["bound"], "gsa"))
    with Pool(JOBS, initializer=init) as pool:
        for r in pool.imap_unordered(call, tasks):
            print(json.dumps(r), flush=True)
