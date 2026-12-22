"""Module-SIS bounds in the infinity norm from the Lattice Estimator, for kafes-hachi's levels.

For N rows over Z_q (n rows of R_q of degree d: N = n d), a modulus of k bits and a level of lambda
bits, the largest t (in sixteenths) such that the Lattice Estimator's lattice attack on SIS in the
infinity norm (`SIS.lattice` with `norm=oo`) costs at least 2^lambda for every bound up to 2^t:

- the cost model is ADPS16 in its classical mode, core-SVP 2^(0.292 b), the model of
  kafes-greyhound's levels, and the basis shape is the estimator's default (GSA);
- the modulus is q = 2^(k - 1), the smallest with k bits, at which the attack is cheapest for a
  given bound, so an entry holds for every modulus of k bits;
- the attack may use any number of columns m: the cost is the least over m, found by a coarse
  sweep and a golden-section search around its best point, each m costed by the estimator with no
  ignored columns (`SIS.lattice.cost_zeta` with `zeta=0`, which optimizes the block size). The
  estimator's own search over ignored columns is local, and its result depends on the m it is
  given by several bits;
- a bound so small that the estimator overflows (it sizes the sieve as 2^(0.2075 b) in floating
  point, so only for block sizes far above any level) counts as secure.

Run with Sage, from any directory:

    sage -python hachi/tools/sis_bounds.py <lattice-estimator checkout> [--rows 1024 --bits 32] [--jobs 4]

It prints JSON lines, one per entry, and with `--rust FILE` writes the table as Rust. The run of
`src/security/sis_table.rs` is saved in `tools/sis_table.jsonl`, from which

    python3 hachi/tools/sis_bounds.py --from-jsonl hachi/tools/sis_table.jsonl --rust hachi/src/security/sis_table.rs

writes the table again without Sage or the estimator.
"""

import argparse
import json
import math
import multiprocessing
import subprocess
import sys
import time

LEVELS = (100, 128)
ROWS = (64, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048, 3072, 4096)
BITS = tuple(range(20, 64))
SWEEP = (1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 5.0, 6.5, 8.0)
STEP = 16  # sixteenths of a bit


def setup(path):
    sys.path.insert(0, path)


def cost_at(n_rows, q, m, bound):
    """log2 of the core-SVP cost of the attack with m columns and none ignored.

    An overflow means the estimator tried a block size whose sieve size 2^(0.2075 b) overflows a
    float, far above any level: secure (+inf). Any other failure counts as insecure (-inf) and is
    reported on stderr. In particular the estimator fails when its Euclidean baseline needs a
    block size below 40 and its search range is empty: that instance is easy, since a Euclidean
    solution within the bound also meets the infinity-norm bound."""
    from estimator import SIS, RC
    from sage.all import log

    params = SIS.Parameters(n=n_rows, q=q, m=m, length_bound=bound, norm=oo_())
    try:
        cost = SIS.lattice.cost_zeta(zeta=0, params=params, red_cost_model=RC.ADPS16)
        value = float(log(cost["rop"], 2))
    except OverflowError:
        return math.inf
    except Exception as e:  # noqa: BLE001
        print(f"insecure by failure: N={n_rows} q=2^{q.bit_length() - 1} m={m} bound={bound}: "
              f"{type(e).__name__}: {e}", file=sys.stderr, flush=True)
        return -math.inf
    return value if not math.isnan(value) else -math.inf


def oo_():
    from sage.all import oo

    return oo


def log2_cost(n_rows, k, t):
    """The least log2 core-SVP cost over the number of columns, for the bound 2^t at q = 2^(k-1)."""
    q = 2 ** (k - 1)
    bound = math.floor(2.0**t)
    if bound >= (q - 1) / 2 or bound < 1:
        return -math.inf
    seen = {}

    def f(m):
        m = max(n_rows + 1, int(m))
        if m not in seen:
            seen[m] = cost_at(n_rows, q, m, bound)
        return seen[m]

    grid = [int(c * n_rows) for c in SWEEP]
    values = [f(m) for m in grid]
    i = min(range(len(grid)), key=lambda j: values[j])
    lo = grid[max(i - 1, 0)]
    hi = grid[min(i + 1, len(grid) - 1)]
    # Golden-section search on [lo, hi] for the least cost (unimodal in m near its minimum).
    g = (math.sqrt(5) - 1) / 2
    a, b = lo, hi
    c1, c2 = b - g * (b - a), a + g * (b - a)
    while b - a > max(8, n_rows // 64):
        if f(c1) <= f(c2):
            b, c2 = c2, c1
            c1 = b - g * (b - a)
        else:
            a, c1 = c1, c2
            c2 = a + g * (b - a)
    return min(seen.values())


def threshold(n_rows, k, lam, cache):
    """The largest t in sixteenths with a cost of at least 2^lam up to the bound 2^t, by
    bisection on the monotone cost, or None if even the bound 2 is cheaper."""

    def cost(steps):
        if steps not in cache:
            cache[steps] = log2_cost(n_rows, k, steps / STEP)
        return cache[steps]

    lo, hi = STEP, (k - 2) * STEP - 1  # bounds 2 .. just below (q - 1)/2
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
    path, n_rows, k = args
    setup(path)
    start = time.time()
    cache = {}
    out = {"rows": n_rows, "bits": k}
    for lam in LEVELS:
        out[str(lam)] = threshold(n_rows, k, lam, cache)
    out["evaluations"] = len(cache)
    out["seconds"] = round(time.time() - start, 1)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("estimator", nargs="?", help="a checkout of the Lattice Estimator")
    ap.add_argument("--rows", type=int, nargs="*", default=list(ROWS))
    ap.add_argument("--bits", type=int, nargs="*", default=list(BITS))
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--rust", help="write the table as Rust to this file")
    ap.add_argument(
        "--from-jsonl",
        help="read the entries from the JSON lines of an earlier run instead of computing them",
    )
    a = ap.parse_args()
    if a.from_jsonl:
        lines = [json.loads(line) for line in open(a.from_jsonl)]
        head, results = lines[0], lines[1:]
        rows = sorted({r["rows"] for r in results})
        bits = sorted({r["bits"] for r in results})
        if a.rust:
            write_rust(a.rust, head["estimator"], results, rows, bits)
        return
    if not a.estimator:
        ap.error("the estimator checkout is needed unless --from-jsonl is given")
    commit = subprocess.run(
        ["git", "-C", a.estimator, "rev-parse", "HEAD"], capture_output=True, text=True
    ).stdout.strip()
    print(json.dumps({"estimator": commit, "levels": LEVELS, "step": STEP}), flush=True)
    work = [(a.estimator, n, k) for n in a.rows for k in a.bits]
    results = []
    with multiprocessing.Pool(a.jobs) as pool:
        for r in pool.imap_unordered(entry, work):
            print(json.dumps(r), flush=True)
            results.append(r)
    if a.rust:
        write_rust(a.rust, commit, results, a.rows, a.bits)


def write_rust(path, commit, results, rows, bits):
    by = {(r["rows"], r["bits"]): r for r in results}
    lines = [
        "// Generated by hachi/tools/sis_bounds.py from the Lattice Estimator at commit",
        f"// {commit}: do not edit.",
        "",
        "/// The rows $N$ of the table.",
        f"pub(crate) const SIS_ROWS: [usize; {len(rows)}] = {list(rows)};",
        "/// The modulus bit lengths $k$ of the table.",
        f"pub(crate) const SIS_BITS: [u32; {len(bits)}] = {list(bits)};",
    ]
    for lam in LEVELS:
        lines.append(f"/// At {lam} bits: the largest $\\log_2$ of a secure bound in sixteenths, or -1.")
        lines.append(f"pub(crate) const SIS_BOUND_{lam}: [[i16; {len(bits)}]; {len(rows)}] = [")
        for n in rows:
            vals = [by[(n, k)][str(lam)] for k in bits]
            cells = ["-1" if v is None else str(v) for v in vals]
            lines.append("    [")
            for i in range(0, len(cells), 16):
                lines.append("        " + ", ".join(cells[i:i + 16]) + ",")
            lines.append("    ],")
        lines.append("];")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
