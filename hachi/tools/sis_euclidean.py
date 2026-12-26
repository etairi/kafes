"""sis_euclidean.py <estimator checkout> <instances.txt>: the Euclidean stand-in for the Module-SIS
instances whose costs in the infinity norm `lgsa_actual.py` finds infinite under both the GSA and
the LGSA (`docs/parameters.md`, "The costed instances").

A solution of infinity norm at most beta in m columns has Euclidean norm at most beta sqrt(m), so
an attack on the instance is an attack on Euclidean SIS with the same rows, modulus and columns at
the bound beta sqrt(m), and the cost of the latter is a lower estimate of the cost of the former.
For each instance, one line `rows bound columns q` of <instances.txt> (as `sis_costed.py
--euclidean-todo` writes them), this prints one JSON line with the cost of the estimator's
`SIS.lattice` with its default norm (2) at that bound, under the core-SVP model of the levels
(`RC.ADPS16` in its classical mode): log2 of the cost, the block size and the number of columns d
that the estimator reports, and the bound. Run with Sage:

    sage -python hachi/tools/sis_euclidean.py <lattice-estimator checkout> todo.txt >> hachi/tools/sis_euclidean.jsonl
"""

import json
import math
import sys

sys.path.insert(0, sys.argv[1])

from estimator import RC, SIS  # noqa: E402
from sage.all import RR, log, sqrt  # noqa: E402


def main():
    for line in open(sys.argv[2]):
        if not line.strip():
            continue
        rows, bound, cols, q = (int(x) for x in line.split())
        length = bound * sqrt(RR(cols))
        params = SIS.Parameters(n=rows, q=q, m=cols, length_bound=length)
        cost = SIS.lattice(params, red_cost_model=RC.ADPS16)
        value = float(log(cost["rop"], 2))
        print(json.dumps({
            "rows": rows, "bound": bound, "cols": cols, "q": q, "norm": int(params.norm),
            "euclidean_bound": round(float(length), 2), "d": int(cost.get("d", 0)),
            "cost": value if math.isinf(value) else round(value, 2),
            "beta": int(cost.get("beta", 0)),
        }), flush=True)


if __name__ == "__main__":
    main()
