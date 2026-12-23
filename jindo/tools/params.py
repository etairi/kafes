"""The parameter sets of kafes-jindo's levels (`JindoParams::preset`), and their Rust table.

For each field, level and size, the rule picks the parameters of the smallest commitment plus proof
(`JindoParams::commitment_bytes` + `JindoParams::proof_bytes(1)`, then the smaller commitment)
whose instances the Lattice Estimator's tables allow, with the bounds that kafes-jindo's verifier
checks (`src/params.rs`), so that every set satisfies every relation of `JindoParams::new`:

- the fields: f128 (b = 2^32 - 80, k = 4, 128 bits), ref128 (b = 60256, k = 8, 128 bits, the field
  of the example of the paper's reference implementation), ref255 (b = 3611623616, k = 8, 255 bits,
  the reference's field) and f512 (b = 2^32 - 50, k = 16, 512 bits). f128 and f512 are the largest
  b below 2^32 with b^k + 1 prime and 2^12 dividing b^k (X^d + 1 splits into linear factors modulo
  p for d up to 2048, as the heuristic for eta assumes). 100 bits for every field, 128 bits for the
  fields of 255 bits and more (for p of 128 bits the knowledge error stays above (A + 1) 2d/p).
- N = 2^16, 2^18, 2^20, 2^22 coefficients, one polynomial at a time (L = 1).
- the ring degree d in {512, 1024, 2048}, gamma = d/k slots, and the split N = m0 m1 n0 gamma with
  m0, m1, n0 powers of two.
- phi = 16: ln M = 14/16 + 1/(2 16^2) = 449/512 (Lemma 2.14 of Lyubashevsky, Nguyen and Plancon,
  ePrint 2022/284, with the tail parameter 14), M = 2.4036, at most A = ceil(lambda M) + 1
  attempts of Pi_Agg (242 at 100 bits, 309 at 128 bits), and sigma the least multiple of 16 with
  ln M >= 14 T/sigma + T^2/(2 sigma^2) (`Choices::least_sigma`), at most 2^58 (kafes-sampling's
  `WideGaussian`).
- the challenge weight w: the least with a knowledge error 1/(p - 1) + (A + 1) 2 d eta of at most
  2^-lambda, eta from the heuristic of `src/security.rs`, computed exactly in rationals.
- the bounds of the paper's Theorems 3, 5 and 6 as the crate computes them, each term x sqrt(n)
  rounded up on its own: Bbar = n0 w (m0 w B + sigma (sqrt(2 (m1+1) d) + sqrt(2 (mu+nu) d)) +
  B_t sqrt(mu d)) with B = b sqrt((m1+1) d) + B_chi sqrt((mu+nu) d) + B_t sqrt(mu d), Bbar_o =
  (m0 w + 1) ((q/B_t) sqrt(mu n0 d) + B_u sqrt(kappa d)), and the Module-SIS bounds of the
  extracted relation 128 w^4 Bbar (inner) and 8 w Bbar_o (outer). B_chi = b.
- the rounding divisors B_t = 2^e_t and B_u = 2^e_u searched around the point where the rounding
  term equals the others.
- q: the least modulus (to 1/64 bit) above the inner bound that the Module-SIS table allows at mu d
  rows, realised as the fewest distinct primes p = 1 (mod 2d) below 2^62, each the next such prime
  above 2^(log2 q / count). q_o likewise for the outer bound at the realised q, at kappa d rows.
- nu: the least rank whose nu d reaches the Module-LWE table's dimension for q and b. mu, kappa and
  nu up to 32.

The tables are the estimator's (commit 6876cd014402e136663b93143283fae37c455ff7, ADPS16 classical,
core-SVP 2^(0.292 beta)): `sis_l2_table.jsonl` from `sis_l2_bounds.py` (Euclidean Module-SIS, for
rows N and q = 2^(k-1), the largest secure bound in sixteenths of a bit, read with linear
interpolation in log2 q less 1/16 bit, as kafes-hachi reads its table) and `mlwe_table.jsonl` from
`mlwe_bounds.py` (Module-LWE with secret and error uniform on [-b, b], the least dimension for q =
2^k, read at the least tabulated bit length that holds q and the largest base up to b). The
tables only steer the search: every instance of every chosen set is then costed by the estimator
at its own modulus, bound and columns (`instances_*.jsonl`, `sis_costs.jsonl`,
`mlwe_costs.jsonl`).

Run (plain Python 3, in this directory):

    python3 params.py --jobs 6 --out sets.jsonl --instances-prefix instances
    sage -python sis_l2_bounds.py ESTIMATOR --instances instances_sis.jsonl --jobs 6 > sis_costs.jsonl
    sage -python mlwe_bounds.py ESTIMATOR --instances instances_mlwe.jsonl --jobs 6 > mlwe_costs.jsonl
    python3 params.py --check sets.jsonl sis_costs.jsonl mlwe_costs.jsonl
    python3 params.py --rust ../src/security/presets.rs sets.jsonl

The rule takes a few minutes with 6 jobs, the Module-SIS costs a minute and the Module-LWE costs
about 20 minutes.
"""

import argparse
import bisect
import functools
import json
import math
import multiprocessing
from fractions import Fraction
from math import isqrt

LEVELS = (100, 128)
STEP = 16  # sixteenths of a bit in the Module-SIS table
PRIME_BITS = 62  # NTT primes below 2^62 (kafes-math's NttPlan)
WIDE_TABLE_LEN = 259  # kafes-sampling's GAUSS_SIGMA_16: WideGaussian's bound is 260 sigma / 16
MAX_WIDE_SIGMA = 1 << 58
MAX_RANGE_BITS = 125
LN_M = {8: (225, 128), 16: (449, 512), 32: (897, 2048)}  # ln M = 14/phi + 1/(2 phi^2)
# kafes-math's first eight NTT primes (math/src/ntt.rs), the basis of the exact products of line 9.
NTT_PRIMES_TOP8 = (
    4611686018427322369, 4611686018427289601, 4611686018427215873, 4611686018427199489,
    4611686018426953729, 4611686018426658817, 4611686018426454017, 4611686018426265601,
)
FIELDS = {
    "f128": (4294967216, 4),
    "ref128": (60256, 8),
    "ref255": (3611623616, 8),
    "f512": (4294967246, 16),
}
# The names of the fields in the crate (`PresetField`).
RUST_NAMES = {"f128": "P128K4", "ref128": "P128K8", "ref255": "P255K8", "f512": "P512K16"}


# ----------------------------------------------------------------------------- tables


class SisTable:
    """The Euclidean Module-SIS table: rows x bits -> largest secure log2 bound in sixteenths at
    q = 2^(bits - 1), read as kafes-hachi's `Security::sis_bound`."""

    def __init__(self, path):
        lines = [json.loads(x) for x in open(path) if x.strip()]
        self.head = lines[0]
        self.rows = sorted({r["rows"] for r in lines[1:]})
        self.bits = sorted({r["bits"] for r in lines[1:]})
        self.bits_minus_one = [k - 1 for k in self.bits]
        self.t = {lam: {} for lam in LEVELS}
        for r in lines[1:]:
            for lam in LEVELS:
                self.t[lam][(r["rows"], r["bits"])] = r[str(lam)]

    def max_log_bound(self, lam, rows, lq):
        """log2 of the largest bound the table allows, or None."""
        ii = bisect.bisect_right(self.rows, rows) - 1
        if ii < 0:
            return None
        i = self.rows[ii]
        jj = bisect.bisect_right(self.bits_minus_one, lq) - 1
        if jj < 0:
            return None
        j = self.bits[jj]
        lo = self.t[lam][(i, j)]
        if lo is None:
            return None
        hi = self.t[lam].get((i, j + 1))
        if hi is not None and hi >= lo:
            frac = lq - (j - 1)
            t = math.floor(lo + frac * (hi - lo)) - 1
        else:
            t = lo
        return t / STEP if t >= 0 else None

    @functools.lru_cache(maxsize=None)
    def least_lq(self, lam, rows, lb64):
        """The least log2 q (to 1/64 bit) with q > bound and the bound allowed, or None.
        lb64: the bound's log2 times 64, rounded up."""
        lb = lb64 / 64
        top = self.bits[-1] - 1 + 0.999

        def ok(x):
            return x > lb and (self.max_log_bound(lam, rows, x) or -1) >= lb

        if not ok(top):
            return None
        lo, hi = lb, top
        for _ in range(40):
            mid = (lo + hi) / 2
            if ok(mid):
                hi = mid
            else:
                lo = mid
        return math.ceil(hi * 64) / 64


class MlweTable:
    def __init__(self, path):
        lines = [json.loads(x) for x in open(path) if x.strip()]
        self.head = lines[0]
        self.n = {}
        for r in lines[1:]:
            for lam in LEVELS:
                self.n[(lam, r["bits"], r["base"])] = r[str(lam)]
        self.bits = sorted({k for (_, k, _) in self.n})
        self.bases = sorted({b for (_, _, b) in self.n})

    def dimension(self, lam, lq, b):
        """Least nu d for a modulus of log2 q = lq (bit length floor(lq) + 1) and base b."""
        need = math.floor(lq) + 1
        ks = [k for k in self.bits if k >= need]
        bs = [x for x in self.bases if x <= b]
        if not ks or not bs:
            return None
        return self.n.get((lam, ks[0], bs[-1]))


# ----------------------------------------------------------------------------- primes


def is_prime64(n):
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small:  # deterministic below 3.3e24
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def ntt_primes(lq, d, avoid=()):
    """Distinct primes p = 1 (mod 2d), p < 2^62, the fewest whose product is at least 2^lq, each
    the next such prime above 2^(lq/count)."""
    count = max(1, math.ceil(lq / (PRIME_BITS - 0.01)))
    while True:
        start = math.ceil(2 ** (lq / count))
        p = start + ((1 - start) % (2 * d))
        out = []
        while len(out) < count and p < (1 << PRIME_BITS):
            if p not in avoid and is_prime64(p):
                out.append(p)
            p += 2 * d
        prod = math.prod(out)
        if len(out) == count and prod >= 2**lq:
            return out
        count += 1


# ----------------------------------------------------------------------------- the crate's values


def ceil_sqrt(n):
    r = isqrt(n)
    return r if r * r == n else r + 1


def times_root(x, n):
    return ceil_sqrt(x * x * n)


def round_bound(q, k):
    half = (q - 1) >> 1
    return half if k == 0 else (half + (1 << (k - 1))) >> k


def width(bound):
    """The bits of a packed value of range `bound`: the bit length of 2B (`bits::width`)."""
    return (2 * bound).bit_length()


def packed_len(count, bound):
    return (count * width(bound) + 7) // 8


def rejection_sq(b, chi, d, m0, m1, n0, mu, nu, w, batch=1):
    spread = m0 * batch * w
    return n0 * spread * spread * ((m1 + 1) * d * b * b + (mu + nu) * d * chi * chi)


def least_sigma(t_sq, a, c):
    """`Choices::least_sigma`."""
    t = ceil_sqrt(t_sq)
    linear = 28 * c * t
    disc = linear * linear + 8 * a * c * t_sq
    four_a = 4 * a
    est = (linear + ceil_sqrt(disc) + four_a - 1) // four_a
    sigma = max(1, -(-est // 16)) * 16

    def allows(s):
        return 2 * a * s * s >= c * (28 * t * s + t_sq)

    while sigma > 16 and allows(sigma - 16):
        sigma -= 16
    while not allows(sigma):
        sigma += 16
    return sigma


def inner_quad(b, chi, d, m0, m1, n0, mu, nu, w, sigma, e_t, batch=1):
    """Bbar (`Bounds::quad`)."""
    spread = m0 * batch * w
    bt = 1 << e_t
    commit = times_root(b, (m1 + 1) * d) + times_root(chi, (mu + nu) * d) + times_root(bt, mu * d)
    agg = (spread * commit + times_root(sigma, 2 * (m1 + 1) * d)
           + times_root(sigma, 2 * (mu + nu) * d) + times_root(bt, mu * d))
    return n0 * w * agg


def outer_quad(q, d, m0, n0, mu, kappa, w, e_t, e_u, batch=1):
    """Bbar_o (`Bounds::quad_o`)."""
    spread = m0 * batch * w
    bt, bu = 1 << e_t, 1 << e_u
    qt = (ceil_sqrt(q * q * (mu * n0 * d)) + bt - 1) // bt
    commit_o = qt + times_root(bu, kappa * d)
    return spread * commit_o + times_root(bu, kappa * d) + qt


def crate_check(s, batch=1):
    """The relations of `JindoParams::new` that a set of the rule could miss, and the crate's
    sizes and bounds: (failures, values)."""
    b, k, d = s["b"], s["k"], s["d"]
    m0, m1, n0 = s["m0"], s["m1"], s["n0"]
    mu, kappa, nu = s["mu"], s["kappa"], s["nu"]
    w, sigma, e_t, e_u = s["w"], s["sigma"], s["e_t"], s["e_u"]
    chi = b
    q = math.prod(s["q_primes"])
    qo = math.prod(s["qo_primes"])
    a, c = LN_M[s["phi"]]
    spread = m0 * batch * w
    bad = []
    t_sq = rejection_sq(b, chi, d, m0, m1, n0, mu, nu, w, batch)
    t = ceil_sqrt(t_sq)
    if not 2 * a * sigma * sigma >= c * (28 * t * sigma + t_sq):
        bad.append("sigma too small for M")
    if sigma % 16 or sigma > MAX_WIDE_SIGMA:
        bad.append("sigma not a multiple of 16 up to 2^58")
    quad = inner_quad(b, chi, d, m0, m1, n0, mu, nu, w, sigma, e_t, batch)
    quad_o = outer_quad(q, d, m0, n0, mu, kappa, w, e_t, e_u, batch)
    sis_inner = 128 * w**4 * quad
    sis_outer = 8 * w * quad_o
    if (spread + 1) * n0 * w * (1 << e_t) >= q:
        bad.append("h wraps")
    if (spread + 1) * (1 << e_u) >= qo:
        bad.append("s wraps")
    t_range = round_bound(q, e_t)
    if qo <= 2 * t_range:
        bad.append("q_o <= 2 t_range")
    if sis_inner >= q:
        bad.append("sis_inner >= q")
    if sis_outer >= qo:
        bad.append("sis_outer >= q_o")
    mask = (WIDE_TABLE_LEN + 1) * (sigma // 16) - 1
    f_entry = spread * b + mask
    r_entry = spread * chi + mask
    if f_entry.bit_length() > 63 or r_entry.bit_length() > 63:
        bad.append("masked entries above 2^63")
    e1 = k * (b - 1)
    z = (m1 + 1) * e1 * f_entry
    f = n0 * w * f_entry
    r = n0 * w * r_entry
    t_agg = (spread + 1) * t_range
    u_range = round_bound(qo, e_u)
    for name, v in (("u", u_range), ("t", t_range), ("t_agg", t_agg), ("z", z), ("f", f),
                    ("r", r)):
        if v.bit_length() > MAX_RANGE_BITS:
            bad.append(f"range {name} above 2^125")
    secret = spread * max(b, chi)
    if secret * mask * d >= 1 << 126 or secret * secret * d >= 1 << 127:
        bad.append("rejection sums leave 128 bits")
    consistency = (m1 + 1) * e1 * f
    if math.prod(NTT_PRIMES_TOP8) <= 2 * consistency:
        bad.append("line 9 basis")
    gamma = d // k
    p = b**k + 1
    fe = (p.bit_length() + 7) // 8
    com_bytes = 1 + packed_len(m0 * kappa * d, u_range)
    proof_bytes = (5 + fe * (batch + batch * m0 * gamma + gamma)
                   + packed_len(kappa * d, u_range)
                   + packed_len(mu * n0 * d, t_agg)
                   + packed_len(n0 * d, z)
                   + packed_len((m1 + 1) * d, f)
                   + packed_len((mu + nu) * d, r))
    values = {"q": q, "qo": qo, "quad": quad, "quad_o": quad_o, "sis_inner": sis_inner,
              "sis_outer": sis_outer, "commitment_bytes": com_bytes, "proof_bytes": proof_bytes,
              "t_sq": t_sq, "consistency_bits": consistency.bit_length()}
    return bad, values


# ----------------------------------------------------------------------------- errors


def eta_exact(w, d, p):
    """An upper bound on the heuristic eta (`src/security.rs`) as a Fraction: beta_w (1/p +
    E|N(0, 1/(2d))|^w), at least max(1/p, 1/|S_w|)."""
    beta = Fraction(d**w)
    for i in range(w):
        beta /= d - i
    if w % 2 == 0:
        n = w // 2
        dfact = 1
        for j in range(1, 2 * n, 2):
            dfact *= j
        moment = Fraction(dfact, (2 * d) ** n)
    else:
        n = (w - 1) // 2
        # n!/d^n / sqrt(pi d), with 1/sqrt(pi d) <= u/2^64 through pi > 314159265/10^8
        scale = 1 << 64
        need = -(-(scale * scale * 10**8) // (314159265 * d))
        u = ceil_sqrt(need)
        moment = Fraction(math.factorial(n), d**n) * Fraction(u, scale)
    heur = beta * (Fraction(1, p) + moment)
    size = math.comb(d, w) * 2**w
    return max(heur, Fraction(1, p), Fraction(1, size))


def knowledge_error_exact(w, d, p, attempts):
    """1/(p - 1) + (A + 1) 2 d eta."""
    return Fraction(1, p - 1) + (attempts + 1) * 2 * d * eta_exact(w, d, p)


def frac_log2(x):
    return math.log2(x.numerator) - math.log2(x.denominator)


@functools.lru_cache(maxsize=None)
def least_weight(d, p, lam, attempts):
    for w in range(1, min(d, 256)):
        if knowledge_error_exact(w, d, p, attempts) * 2**lam <= 1:
            return w
    return None


def rejection(phi, lam):
    """M and the attempts ceil(lambda M) + 1 (kafes-hachi's `Hiding::attempts`)."""
    m = math.exp(14 / phi + 1 / (2 * phi * phi))
    return m, math.ceil(lam * m) + 1


def lg(x):
    return math.log2(x)


# ----------------------------------------------------------------------------- the rule


class Rule:
    def __init__(self, sis, mlwe, ds, phis, mus=range(1, 33), kappas=range(1, 33),
                 max_sigma=None):
        self.sis, self.mlwe = sis, mlwe
        self.max_sigma = max_sigma
        self.ds, self.phis, self.mus, self.kappas = ds, phis, mus, kappas

    @functools.lru_cache(maxsize=None)
    def outer(self, lam, d, n0, mu, t_agg, w, m0, tau64):
        """Best (kappa, e_u, lq_o) for log2(q/B_t) = tau64/64: the least commitment plus u_m0."""
        tau = tau64 / 64
        k1 = 1 + t_agg * w
        that2 = math.sqrt(n0 * mu * d) * 2**tau * k1  # (m0 L w + 1) (q/B_t) sqrt(mu n0 d)
        best = None
        for kappa in self.kappas:
            base = math.sqrt(kappa * d) * k1  # (m0 L w + 1) B_u sqrt(kappa d), per unit of B_u
            e_bal = math.floor(lg(that2 / base))
            for e_u in range(max(0, e_bal - 10), e_bal + 3):
                bo = that2 + base * 2**e_u
                lbo = lg(8 * w * bo)
                lqo = self.sis.least_lq(lam, kappa * d, math.ceil(lbo * 64) + 1)
                if lqo is None:
                    continue
                per = math.floor(lqo - e_u) + 1  # about the width of u
                bits = (m0 + 1) * kappa * d * per
                if best is None or bits < best[0]:
                    best = (bits, kappa, e_u, lqo, that2, base * 2**e_u, bo, lbo)
        return best

    def candidates(self, field, n_coeffs, lam, L=1):
        b, k = field["b"], field["k"]
        for d in self.ds:
            if d % k or (d // k) & (d // k - 1):
                continue
            gamma = d // k
            if n_coeffs % gamma:
                continue
            for phi in self.phis:
                m_rej, attempts = rejection(phi, lam)
                w = least_weight(d, field["p"], lam, attempts)
                if w is None:
                    continue
                rows_total = n_coeffs // gamma
                m0 = 1
                while m0 <= rows_total:
                    n0 = 1
                    while m0 * n0 <= rows_total:
                        m1 = rows_total // (m0 * n0)
                        if m1 >= 1:
                            yield from self.split(field, lam, d, gamma, phi, m_rej, attempts, w,
                                                  m0, m1, n0, L)
                        n0 *= 2
                    m0 *= 2

    def split(self, field, lam, d, gamma, phi, m_rej, attempts, w, m0, m1, n0, L):
        b = field["b"]
        chi = b
        a_m, c_m = LN_M[phi]
        t_agg = m0 * L
        k1 = 1 + t_agg * w
        for mu in self.mus:
            for e_off in range(-14, 3):
                for nu in range(1, 33):
                    t_sq = rejection_sq(b, chi, d, m0, m1, n0, mu, nu, w, L)
                    sigma = least_sigma(t_sq, a_m, c_m)
                    if self.max_sigma is not None and sigma > self.max_sigma:
                        break
                    # The part of Bbar without B_t, and its B_t part per unit of B_t.
                    free = n0 * w * (t_agg * w * (times_root(b, (m1 + 1) * d)
                                                  + times_root(chi, (mu + nu) * d))
                                     + times_root(sigma, 2 * (m1 + 1) * d)
                                     + times_root(sigma, 2 * (mu + nu) * d))
                    hbase = n0 * w * k1 * math.sqrt(mu * d)
                    e_bal = math.floor(lg(free / hbase))
                    e_t = e_bal + e_off
                    if e_t < 0:
                        break
                    quad = inner_quad(b, chi, d, m0, m1, n0, mu, nu, w, sigma, e_t, L)
                    beta_in = 128 * w**4 * quad
                    lbi = math.log2(beta_in)
                    lq = self.sis.least_lq(lam, mu * d, math.ceil(lbi * 64) + 1)
                    if lq is None:
                        break
                    need = self.mlwe.dimension(lam, lq, b)
                    if need is None:
                        break
                    if nu * d < need:
                        continue
                    tau = lq - e_t
                    out = self.outer(lam, d, n0, mu, t_agg, w, m0, math.ceil(tau * 64))
                    if out is None:
                        break
                    ob, kappa, e_u, lqo, that2, s2, bo, lbo = out
                    est = estimate_sizes(field, d, gamma, m0, m1, n0, mu, nu, kappa, w, sigma,
                                         lq, e_t, lqo, e_u, L)
                    yield {
                        "d": d, "gamma": gamma, "n1": gamma, "m0": m0, "m1": m1, "n0": n0,
                        "mu": mu, "kappa": kappa, "nu": nu, "w": w, "phi": phi,
                        "M": m_rej, "attempts": attempts, "sigma": sigma,
                        "T": math.sqrt(t_sq), "log2_q": lq, "log2_qo": lqo,
                        "e_t": e_t, "e_u": e_u, "log2_beta_in": lbi, "log2_beta_out": lbo,
                        "mlwe_need": need, "est_bytes": est,
                    }
                    break

    def best(self, field, n_coeffs, lam, L=1):
        best = None
        for c in self.candidates(field, n_coeffs, lam, L):
            key = (c["est_bytes"]["total"], c["est_bytes"]["commitment"])
            if best is None or key < best[0]:
                best = (key, c)
        return best[1] if best else None


def estimate_sizes(field, d, gamma, m0, m1, n0, mu, nu, kappa, w, sigma, lq, e_t, lqo, e_u, L):
    """The crate's sizes with q = 2^lq and q_o = 2^lqo (the search's moduli)."""
    b, k = field["b"], field["k"]
    q = int(2**lq) | 1
    qo = int(2**lqo) | 1
    spread = m0 * L * w
    t_range = round_bound(q, e_t)
    u_range = round_bound(qo, e_u)
    mask = (WIDE_TABLE_LEN + 1) * (sigma // 16) - 1
    f_entry = spread * b + mask
    z = (m1 + 1) * k * (b - 1) * f_entry
    f = n0 * w * f_entry
    t_agg = (spread + 1) * t_range
    fe = (field["pbits"] + 7) // 8
    com = 1 + packed_len(m0 * kappa * d, u_range)
    proof = (5 + fe * (L + L * m0 * gamma + gamma) + packed_len(kappa * d, u_range)
             + packed_len(mu * n0 * d, t_agg) + packed_len(n0 * d, z)
             + packed_len((m1 + 1) * d, f) + packed_len((mu + nu) * d, f))
    return {"commitment": com, "proof": proof, "total": com + proof}


def finish(c, field, lam, sis, mlwe, L=1):
    """The NTT primes of q, then the least q_o above the exact outer bound at the realised q, and
    the crate's checks."""
    d = c["d"]
    q_primes = ntt_primes(c["log2_q"], d)
    q = math.prod(q_primes)
    out = dict(c)
    s = dict(c)
    s.update({"b": field["b"], "k": field["k"], "q_primes": q_primes})
    beta_in = 128 * c["w"] ** 4 * inner_quad(field["b"], field["b"], d, c["m0"], c["m1"], c["n0"],
                                             c["mu"], c["nu"], c["w"], c["sigma"], c["e_t"], L)
    quad_o = outer_quad(q, d, c["m0"], c["n0"], c["mu"], c["kappa"], c["w"], c["e_t"], c["e_u"], L)
    beta_out = 8 * c["w"] * quad_o
    lqo = c["log2_qo"]
    while True:
        qo_primes = ntt_primes(lqo, d)
        qo = math.prod(qo_primes)
        allowed = (sis.max_log_bound(lam, c["kappa"] * d, math.log2(qo)) or -1) >= math.log2(
            beta_out)
        if qo > beta_out and allowed:
            break
        lqo += 1 / 64
    s["qo_primes"] = qo_primes
    bad, values = crate_check(s, L)
    out.update({"q_primes": q_primes, "qo_primes": qo_primes, "q": str(q), "qo": str(qo),
                "log2_q_exact": math.log2(q), "log2_qo_exact": math.log2(qo),
                "beta_in": str(beta_in), "beta_out": str(beta_out),
                "log2_beta_in": math.log2(beta_in), "log2_beta_out": math.log2(beta_out)})
    out["checks"] = {
        "crate": not bad,
        "crate_failures": bad,
        "sis_inner_table": (sis.max_log_bound(lam, c["mu"] * d, math.log2(q)) or -1)
        >= math.log2(beta_in),
        "sis_outer_table": (sis.max_log_bound(lam, c["kappa"] * d, math.log2(qo)) or -1)
        >= math.log2(beta_out),
        "mlwe_table": (mlwe.dimension(lam, math.log2(q), field["b"]) or 1 << 30) <= c["nu"] * d,
    }
    out["commitment_bytes"] = values["commitment_bytes"]
    out["proof_bytes"] = values["proof_bytes"]
    out["consistency_bits"] = values["consistency_bits"]
    ke = knowledge_error_exact(c["w"], d, field["p"], c["attempts"])
    out["knowledge_error_log2"] = frac_log2(ke)
    out["knowledge_ok"] = ke * 2**lam <= 1
    ln = (c["m1"] + 1 + c["mu"] + c["nu"]) * d
    out["statistical_log2"] = {
        "rej_eps_per_attempt": 1 - 98 / math.log(2),
        "rejection_and_index": math.log2(c["attempts"] + 1) + 1 - 98 / math.log(2),
        "all_attempts_reject": c["attempts"] * math.log2(1 - 1 / c["M"]),
        "sampler": math.log2(c["attempts"] * ln * c["n0"]) - 186.5,
    }
    return out


def instances(sets):
    sis, mlwe = [], []
    for s in sets:
        tag = f"{s['field']}-N2^{s['log2N']}-{s['level']}"
        d = s["d"]
        sis.append({"id": tag + "-inner", "n": s["mu"] * d, "q": s["q"], "bound": s["beta_in"],
                    "m": (s["m1"] + 1 + s["nu"] + s["mu"]) * d, "d_ring": d})
        sis.append({"id": tag + "-outer", "n": s["kappa"] * d, "q": s["qo"],
                    "bound": s["beta_out"], "m": (s["mu"] * s["n0"] + s["kappa"]) * d,
                    "d_ring": d})
        mlwe.append({"id": tag + "-mlwe", "n": s["nu"] * d, "q": s["q"], "b": s["b"],
                     "d_ring": d})
    return sis, mlwe


# ----------------------------------------------------------------------------- outputs


def check(sets_path, sis_path, mlwe_path):
    """Every instance of every set costed by the estimator at its level, at least, and every set's
    rank at least the least rank that the costs file finds."""
    sets = [json.loads(x) for x in open(sets_path) if x.strip()]
    sis = {r["id"]: r for r in map(json.loads, open(sis_path)) if "id" in r}
    mlwe = {r["id"]: r for r in map(json.loads, open(mlwe_path)) if "id" in r}
    failures = 0
    for s in sets:
        tag = f"{s['field']}-N2^{s['log2N']}-{s['level']}"
        lam = s["level"]
        line = [tag]
        for part, rank in (("inner", s["mu"]), ("outer", s["kappa"])):
            r = sis[f"{tag}-{part}"]
            cost = r["least"]["log2_cost"]
            least = r[f"least_rank_{lam}"]
            ok = cost >= lam and least is not None and rank >= least
            failures += not ok
            line.append(f"{part} 2^{cost} (block {r['least']['beta']}){'' if ok else ' FAIL'}")
        r = mlwe[f"{tag}-mlwe"]
        cost = r["least_cost"]
        ok = cost >= lam
        failures += not ok
        cheapest = min((v, k) for k, v in r["costs"].items()
                       if not k.endswith("_s") and isinstance(v, (int, float)))
        line.append(f"MLWE 2^{cost} ({cheapest[1]}){'' if ok else ' FAIL'}")
        print(", ".join(line))
    print(json.dumps({"sets": len(sets), "failures": failures}))
    return failures


def rust(sets_path, out_path):
    sets = [json.loads(x) for x in open(sets_path) if x.strip()]
    lines = [
        "// Generated by jindo/tools/params.py from tools/sets.jsonl: do not edit. Every Module-SIS",
        "// and Module-LWE instance of these sets is costed by the Lattice Estimator at commit",
        "// 6876cd014402e136663b93143283fae37c455ff7 (tools/sis_costs.jsonl, tools/mlwe_costs.jsonl).",
        "",
        "use super::{Preset, PresetField};",
        "",
        "/// $\\ln M = 449/512 = 14/\\phi + 1/(2\\phi^2)$ for $\\phi = 16$.",
        "pub(crate) const LOG_M: (u64, u64) = (449, 512);",
        "",
        "/// The sets, by field, level and number of variables.",
        f"pub(crate) const PRESETS: [Preset; {len(sets)}] = [",
    ]
    for s in sets:
        q = ", ".join(str(p) for p in s["q_primes"])
        qo = ", ".join(str(p) for p in s["qo_primes"])
        assert s["phi"] == 16 and LN_M[16] == (449, 512)
        lines += [
            "    Preset {",
            f"        field: PresetField::{RUST_NAMES[s['field']]},",
            f"        lambda: {s['level']},",
            f"        vars: {s['log2N']},",
            f"        d: {s['d']},",
            f"        m0: {s['m0']},",
            f"        m1: {s['m1']},",
            f"        n0: {s['n0']},",
            f"        mu: {s['mu']},",
            f"        kappa: {s['kappa']},",
            f"        nu: {s['nu']},",
            f"        q: &[{q}],",
            f"        q_o: &[{qo}],",
            f"        log_bt: {s['e_t']},",
            f"        log_bu: {s['e_u']},",
            f"        weight: {s['w']},",
            f"        sigma: {s['sigma']},",
            f"        attempts: {s['attempts']},",
            "    },",
        ]
    lines.append("];")
    with open(out_path, "w") as f:
        f.write("\n".join(lines) + "\n")


_STATE = {}


def _task(args):
    name, lam, logn = args
    rule, sis, mlwe, fields = _STATE["rule"], _STATE["sis"], _STATE["mlwe"], _STATE["fields"]
    field = fields[name]
    c = rule.best(field, 1 << logn, lam)
    if c is None:
        return {"field": name, "log2N": logn, "level": lam, "error": "no set"}
    rec = finish(c, field, lam, sis, mlwe)
    rec.update({"field": name, "log2N": logn, "level": lam, "b": field["b"], "k": field["k"],
                "p_bits": field["pbits"]})
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sis", default="sis_l2_table.jsonl")
    ap.add_argument("--mlwe", default="mlwe_table.jsonl")
    ap.add_argument("--names", nargs="*", default=list(FIELDS))
    ap.add_argument("--logn", type=int, nargs="*", default=[16, 18, 20, 22])
    ap.add_argument("--ds", type=int, nargs="*", default=[512, 1024, 2048])
    ap.add_argument("--phis", type=int, nargs="*", default=[16])
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--max-sigma-log2", type=int, default=58)
    ap.add_argument("--out", default="sets.jsonl")
    ap.add_argument("--instances-prefix", default="instances")
    ap.add_argument("--check", nargs=3, metavar=("SETS", "SIS_COSTS", "MLWE_COSTS"))
    ap.add_argument("--rust", nargs=2, metavar=("OUT", "SETS"))
    a = ap.parse_args()
    if a.check:
        raise SystemExit(1 if check(*a.check) else 0)
    if a.rust:
        rust(a.rust[1], a.rust[0])
        return
    sis = SisTable(a.sis)
    mlwe = MlweTable(a.mlwe)
    fields = {}
    for name, (b, k) in FIELDS.items():
        p = b**k + 1
        fields[name] = {"name": name, "b": b, "k": k, "p": p, "log2p": math.log2(p),
                        "pbits": p.bit_length()}
    cap = None if a.max_sigma_log2 is None else 1 << a.max_sigma_log2
    _STATE.update(rule=Rule(sis, mlwe, tuple(a.ds), tuple(a.phis), max_sigma=cap), sis=sis,
                  mlwe=mlwe, fields=fields)
    tasks = []
    for name in a.names:
        levels = [100] + ([128] if fields[name]["pbits"] >= 255 else [])
        for lam in levels:
            for logn in a.logn:
                tasks.append((name, lam, logn))
    with multiprocessing.Pool(a.jobs) as pool:
        sets = list(pool.imap(_task, tasks))
    with open(a.out, "w") as f:
        for rec in sets:
            f.write(json.dumps(rec) + "\n")
            print(json.dumps({key: rec.get(key) for key in (
                "field", "log2N", "level", "d", "m0", "m1", "n0", "mu", "kappa", "nu", "w",
                "log2_q", "log2_qo", "e_t", "e_u", "commitment_bytes", "proof_bytes", "checks",
                "knowledge_error_log2", "error")}), flush=True)
    good = [s for s in sets if "error" not in s]
    si, mi = instances(good)
    with open(a.instances_prefix + "_sis.jsonl", "w") as f:
        for r in si:
            f.write(json.dumps(r) + "\n")
    with open(a.instances_prefix + "_mlwe.jsonl", "w") as f:
        for r in mi:
            f.write(json.dumps(r) + "\n")


if __name__ == "__main__":
    main()
