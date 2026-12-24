"""lgsa_actual.py <estimator checkout> <probe.txt> [--jobs J]: the Module-SIS instances (infinity
norm) of kafes-hachi's benchmarked choices, as the probe test printed them (rows, bound, columns,
q), costed with ADPS16 classical and no ignored columns, least over the number of columns m up to
the matrix's own width: under the GSA (m up to 16 rows, where its least lies) and the LGSA (a
geometric grid up to the width). One JSON line per instance, with the cases that use it."""
import json, math, sys
from collections import defaultdict
from multiprocessing import Pool

EST, PROBE = sys.argv[1], sys.argv[2]
JOBS = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else 4

def init():
    sys.path.insert(0, EST)

def cost_at(args):
    n, q, m, bound, shape = args
    from estimator import RC, SIS
    from sage.all import log, oo
    try:
        c = SIS.lattice.cost_zeta(zeta=0, params=SIS.Parameters(n=n, q=q, m=m, length_bound=bound, norm=oo),
                                  red_cost_model=RC.ADPS16, red_shape_model=shape)
        v = float(log(c["rop"], 2))
        return (m, v if not math.isnan(v) else -math.inf, int(c.get("beta", 0)))
    except OverflowError:
        return (m, math.inf, 0)
    except Exception:
        return (m, -math.inf, 0)

def grid(n, cap):
    ms, m = [], n + 2
    while m < cap:
        ms.append(int(m)); m = max(m + 1, m * 1.2)
    ms.append(cap)
    return ms

uses = defaultdict(list)
for line in open(PROBE):
    p = line.split()
    if len(p) != 8 or p[0] != "PROBE":
        continue
    _, case, step, mat, rows, bound, cols, q = p
    uses[(int(rows), int(bound), int(cols), int(q))].append(f"{case}:{step}:{mat}")

with Pool(JOBS, initializer=init) as pool:
    for (n, bound, cols, q), who in sorted(uses.items()):
        g = pool.map(cost_at, [(n, q, m, bound, "gsa") for m in grid(n, min(cols, 16 * n))])
        l = pool.map(cost_at, [(n, q, m, bound, "lgsa") for m in grid(n, cols)])
        bg, bl = min(g, key=lambda x: x[1]), min(l, key=lambda x: x[1])
        level = min(int(w.split("-")[0]) for w in who)
        print(json.dumps({"rows": n, "bound": bound, "cols": cols, "log2q": round(math.log2(q), 2),
                          "level": level, "gsa": [bg[0], round(bg[1], 2), bg[2]],
                          "lgsa": [bl[0], round(bl[1], 2), bl[2]],
                          "below_level_lgsa": bl[1] < level, "uses": who}), flush=True)
