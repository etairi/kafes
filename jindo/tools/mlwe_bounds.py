"""Module-LWE with wide uniform noise from the Lattice Estimator, for kafes-jindo's hiding.

Jindo's commitments hide under MLWE_{q, nu, chi} (Theorem 2 of ePrint 2026/044): each inner
commitment is t_k = A f_k + B' r_{k,1} + r_{k,2} (mod q) with B' uniform in R_q^{mu x nu} and every
coefficient of r_k = (r_{k,1}, r_{k,2}) drawn from chi, uniform on [-b, b] (b the field's digit
base, about 2^32 or 2^16). So (B', B' r_{k,1} + r_{k,2}) is a Module-LWE sample of rank nu, with
secret and error from chi, and every commitment of the scheme shares B': the attacker has as many
samples as it wants (m = oo), as kafes-hachi's `tools/mlwe_bounds.py` assumes. A module instance
counts as an LWE instance of dimension n = nu d.

Attacks (estimator commit 6876cd0, cost model RC.ADPS16 classical, core-SVP 2^(0.292 beta)): the
six lattice attacks that `LWE.estimate` runs once Arora-GB and BKW are left out:

- usvp (`primal_usvp`), bdd (`primal_bdd`), bdd_hybrid and bdd_mitm_hybrid (`primal_hybrid` with
  mitm=False, babai=False and mitm=True, babai=True), dual (`dual`), each called on its own on the
  normalised parameters, as `LWE.estimate` calls them,
- dual_hybrid (`lwe_dual.matzov`, MATZOV's dual attack). At this commit it cannot be evaluated for
  a secret of standard deviation above about 2^26.5: its guessing cost carries the factor
  1/(1 - exp(-1/(2 sigma_s^2))), which is +infinity in 53-bit floating point once 1/(2 sigma_s^2) <
  2^-54, so every cost it computes is infinite and its search over FFT moduli p runs up to 8 sigma_s
  (about 2^34). A run at b = 2^31, n = 2048, q = 2^100 used 64 GB of memory after 6 minutes and was
  stopped. For such b this script records it as not evaluable and computes instead
  `dual_hybrid_noguess`: MATZOV's cost (`MATZOV.cost`, Theorem 7.6 of MATZOV22) with no guessed
  and no FFT coordinates (k_enum = k_fft = 0, where the attack is a plain dual attack with MATZOV's
  distinguisher) and m = n samples, as `MATZOV.__call__` uses, from the estimator's own `MATZOV.Nf`
  and `RC.ADPS16.short_vectors`, with that one factor computed in 256-bit precision, minimised over
  the block size. Guessing coordinates of a secret drawn from 2^33 values cannot help, and k_fft > 0
  needs an FFT modulus p of about pi sigma_s or more, at a cost above p^(k_fft+1): this is a reading
  of the formulas, not an estimator output.

Modes:

- table (default): for bit lengths k (q = 2^k, above every modulus of k bits: for the same noise a
  larger modulus only makes the attacks cheaper) and bases b, the least n (a multiple of 64, at most
  16384) whose cheapest attack costs at least 2^lambda. The search uses the three quick attacks
  (usvp, bdd, dual). The result is then checked with all six at n (if an attack left out of the
  search is cheaper there, n grows by 64 until all six hold) and with the quick ones at n - 64,
  where one attack below 2^lambda shows that n - 64 does not reach the level.
- --instances FILE: JSON lines {"id", "n", "q", "b", "d_ring"} (q exact), costed with all six
  attacks, with the least n, a multiple of d_ring, that reaches each level at that q and b.

Run with Sage's Python:

    sage -python mlwe_bounds.py ESTIMATOR --jobs 7 > mlwe_table.jsonl
    sage -python mlwe_bounds.py ESTIMATOR --instances instances_mlwe.jsonl > mlwe_instances.jsonl
"""

import argparse
import json
import math
import multiprocessing
import resource
import subprocess
import sys
import time

LEVELS = (100, 128)
BITS = tuple(range(64, 177, 8))
BASES = (60256, 3611623616)
STEP = 64
MAX_DIM = 16384
QUICK = ("usvp", "bdd", "dual")
ALL = ("usvp", "bdd", "bdd_hybrid", "bdd_mitm_hybrid", "dual", "dual_hybrid")
MATZOV_MAX_SIGMA_LOG2 = 26.0  # above this, MATZOV's coefficient overflows (module docstring)
MEMORY = 24 << 30
DUAL_HYBRID_SECONDS = 1800


def setup(path):
    sys.path.insert(0, path)
    try:
        resource.setrlimit(resource.RLIMIT_AS, (MEMORY, MEMORY))
    except (ValueError, OSError):
        pass


def params(n, q, b):
    from estimator import LWE, ND
    from sage.all import oo

    dist = ND.Uniform(-b, b)
    return LWE.Parameters(n=n, q=q, Xs=dist, Xe=dist, m=oo).normalize()


def log2rop(c):
    from sage.all import log, oo

    rop = c["rop"]
    if rop == oo:
        return math.inf
    v = float(log(rop, 2))
    return v if not math.isnan(v) else -math.inf


def matzov_noguess(prm):
    """MATZOV's cost with k_enum = k_fft = 0 and m = n (module docstring), least over beta."""
    from estimator import RC
    from estimator.lwe_dual import MATZOV
    from sage.all import RealField, exp

    big = RealField(256)
    s2 = big(prm.Xs.stddev) ** 2
    coeff = 1 / (1 - exp(-1 / (2 * s2)))
    m = prm.n
    best = (math.inf, None)
    for beta in range(40, min(m + prm.n, 4000)):
        try:
            n_samples = MATZOV.Nf(prm, m, beta, beta, 0, 0, 2)
            _, t_sample, _, _ = RC.ADPS16.short_vectors(
                beta, N=n_samples, d=prm.n + m, sieve_dim=beta
            )
            t_guess = coeff * 4 * MATZOV.C_add * big(n_samples)  # T_fft(0, p) = 0
            v = float((big(t_sample) + t_guess).log2())
        except (ArithmeticError, ValueError, TypeError, OverflowError):
            v = math.inf
        if math.isnan(v):
            v = math.inf
        if v < best[0]:
            best = (v, beta)
        elif best[1] is not None and beta > best[1] + 200:
            break
    return best


def attack(name, n, q, b):
    """log2 cost of one attack, or a string saying why there is none."""
    from estimator import LWE, RC
    from estimator.lwe_dual import matzov

    prm = params(n, q, b)
    if name == "usvp":
        return log2rop(LWE.primal_usvp(prm, red_cost_model=RC.ADPS16))
    if name == "bdd":
        return log2rop(LWE.primal_bdd(prm, red_cost_model=RC.ADPS16))
    if name == "bdd_hybrid":
        return log2rop(LWE.primal_hybrid(prm, mitm=False, babai=False, red_cost_model=RC.ADPS16))
    if name == "bdd_mitm_hybrid":
        return log2rop(LWE.primal_hybrid(prm, mitm=True, babai=True, red_cost_model=RC.ADPS16))
    if name == "dual":
        return log2rop(LWE.dual(prm, red_cost_model=RC.ADPS16))
    if name == "dual_hybrid":
        if math.log2(float(prm.Xs.stddev)) > MATZOV_MAX_SIGMA_LOG2:
            return "not evaluable at this commit (coefficient overflow), see dual_hybrid_noguess"
        from cysignals.alarm import alarm, cancel_alarm

        alarm(DUAL_HYBRID_SECONDS)
        try:
            return log2rop(matzov(prm, red_cost_model=RC.ADPS16))
        finally:
            cancel_alarm()
    if name == "dual_hybrid_noguess":
        return round(matzov_noguess(prm)[0], 2)
    raise ValueError(name)


def costs(n, q, b, names):
    out = {}
    for name in names:
        t = time.time()
        try:
            v = attack(name, n, q, b)
        except BaseException as e:  # noqa: BLE001 (AlarmInterrupt is a BaseException)
            v = f"{type(e).__name__}: {str(e)[:120]}"
        out[name] = round(v, 2) if isinstance(v, float) and math.isfinite(v) else (
            v if isinstance(v, str) else str(v))
        out[name + "_s"] = round(time.time() - t, 1)
    if isinstance(out.get("dual_hybrid"), str) and "dual_hybrid" in names:
        t = time.time()
        try:
            out["dual_hybrid_noguess"] = attack("dual_hybrid_noguess", n, q, b)
        except BaseException as e:  # noqa: BLE001
            out["dual_hybrid_noguess"] = f"{type(e).__name__}: {str(e)[:120]}"
        out["dual_hybrid_noguess_s"] = round(time.time() - t, 1)
    return out


def least(cs):
    """The least numeric cost among the attacks (strings, i.e. failures, count as insecure unless
    they are the documented non-evaluable dual_hybrid, replaced by dual_hybrid_noguess)."""
    vals = []
    for k, v in cs.items():
        if k.endswith("_s"):
            continue
        if isinstance(v, (int, float)):
            vals.append(float(v))
        elif isinstance(v, str):
            if k == "dual_hybrid":
                # not evaluable or failed: dual_hybrid_noguess stands in, and the output says so
                continue
            try:
                vals.append(float(v))
            except ValueError:
                return -math.inf
    return min(vals) if vals else -math.inf


def least_dimension(q, b, lam, cache, start, step=STEP, top=MAX_DIM):
    """Least n (multiple of step, at most top) with the quick attacks' least cost >= lam."""
    tops = top // step

    def cost(steps):
        n = steps * step
        if n not in cache:
            cache[n] = least(costs(n, q, b, QUICK))
        return cache[n]

    lo, hi = 0, None
    s = min(max(round(start / step), 1), tops)
    while True:
        c = cost(s)
        if c >= lam:
            hi = s if hi is None else min(hi, s)
        else:
            lo = max(lo, s)
        if hi is None:
            if s == tops:
                return None
            g = math.ceil(s * lam / c) if math.isfinite(c) and c > 0 else 2 * s
            s = min(max(g, s + 1), 4 * s, tops)
            continue
        if hi - lo <= 1:
            return hi * step
        c_hi, c_lo = cost(hi), (cost(lo) if lo > 0 else -math.inf)
        if math.isfinite(c_lo) and c_hi > c_lo:
            g = math.ceil(lo + (lam - c_lo) * (hi - lo) / (c_hi - c_lo))
        else:
            g = (lo + hi) // 2
        s = min(max(g, lo + 1), hi - 1)


def entry(args):
    path, k, b = args
    setup(path)
    start = time.time()
    q = 2**k
    out = {"bits": k, "base": b, "log2_sigma": round(math.log2(math.sqrt(b * (b + 1) / 3)), 3)}
    cache = {}
    guess = 1024
    for lam in LEVELS:
        n = least_dimension(q, b, lam, cache, guess)
        checks = {}
        while n is not None:
            full = costs(n, q, b, ALL)
            checks[str(n)] = full
            if least(full) >= lam:
                break
            n += STEP
            if n > MAX_DIM:
                n = None
        if n is not None and n - STEP >= STEP:
            # one attack below lam shows n - 64 insecure: the quick ones suffice
            checks[str(n - STEP)] = costs(n - STEP, q, b, QUICK)
        out[str(lam)] = n
        out[f"check_{lam}"] = checks
        guess = n * LEVELS[-1] / lam if n else MAX_DIM
    out["quick_costs"] = {str(n): round(c, 2) for n, c in sorted(cache.items())}
    out["seconds"] = round(time.time() - start, 1)
    return out


def instance(args):
    path, r = args
    setup(path)
    start = time.time()
    n, q, b, d_ring = int(r["n"]), int(r["q"]), int(r["b"]), int(r["d_ring"])
    out = dict(r)
    out["log2_q"] = round(math.log2(q), 4)
    out["costs"] = costs(n, q, b, ALL)
    out["least_cost"] = round(least(out["costs"]), 2)
    for lam in LEVELS:
        cache = {}
        nn = least_dimension(q, b, lam, cache, n, step=d_ring, top=MAX_DIM)
        out[f"least_n_quick_{lam}"] = nn
    out["seconds"] = round(time.time() - start, 1)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("estimator")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--bits", type=int, nargs="*", default=list(BITS))
    ap.add_argument("--bases", type=int, nargs="*", default=list(BASES))
    ap.add_argument("--instances", help="JSON lines of instances to cost")
    a = ap.parse_args()
    commit = subprocess.run(
        ["git", "-C", a.estimator, "rev-parse", "HEAD"], capture_output=True, text=True
    ).stdout.strip()
    head = {"estimator": commit, "levels": LEVELS, "step": STEP, "model": "RC.ADPS16 classical",
            "noise": "uniform on [-b, b], secret and error", "samples": "oo"}
    if a.instances:
        rows = [json.loads(line) for line in open(a.instances) if line.strip()]
        head["mode"] = "instances"
        print(json.dumps(head), flush=True)
        with multiprocessing.Pool(a.jobs, maxtasksperchild=1) as pool:
            for r in pool.imap_unordered(instance, [(a.estimator, r) for r in rows]):
                print(json.dumps(r), flush=True)
        return
    head["mode"] = "table"
    head["q"] = "2^bits"
    print(json.dumps(head), flush=True)
    work = [(a.estimator, k, b) for b in a.bases for k in a.bits]
    with multiprocessing.Pool(a.jobs, maxtasksperchild=1) as pool:
        for r in pool.imap_unordered(entry, work):
            print(json.dumps(r), flush=True)


if __name__ == "__main__":
    main()
