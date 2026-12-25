"""presets.py [--target BITS] [--json FILE]: how the presets of kafes-akita were chosen.

A model of the crate's geometry (`Schedule::plan`), proof size (`encode::proof_bytes`),
Module-SIS instances (`Plan::sis_instances`) and knowledge error (`Plan::error_terms`), the
completeness bound of the presets' response digits and terminal bound, and a search over
schedules by dynamic programming over the levels, each level's ranks the least whose instances
reach 100 bits under a model of the Lattice Estimator's costs. The crate is the source of truth:
its test `explore` prints the plan, sizes and instances of the schedules this script writes with
--json, and the presets' instances are costed by lgsa_actual.py itself (sis_instances.jsonl).

The cost model, for a matrix of `rows` by `cols` over Z_q and an infinity-norm bound:
- bounds from 2^14 up (the inner matrices A): cal_a.jsonl, the estimator's calls of lgsa_actual.py
  at single widths (cal.py), LGSA at 2^13, 2^15, 2^17 and 2^19 columns and GSA at 3 rows, for rows
  from 256 to 2048 and bounds from 2^14 to 2^26 in steps of a factor 4. The model interpolates
  log2 of the cost linearly in log2 rows, log2 bound and log2 width and takes the least over the
  sampled widths up to the matrix's, then the lesser of the two shapes. Where ranks.jsonl (rank.py)
  has the least rank of a shape, the search takes the larger of the two ranks, and it skips the
  instances that lgsa_actual.py found below the level after the model had put them above it
  (rejected.jsonl).
- bounds of 7 to 63 (B and D): cal_small.jsonl, LGSA at single widths from 2^14 to 2^22 for 64, 128
  and 256 rows (384 and 512 rows taken as 1.84 and 2.83 times 256's, from cost roughly following
  rows^1.5), interpolated in log2 width. b* = 4 is left out (bound 3: the single-width calls
  overflow).
- the compression maps (64 and 32 rows, bound 1) are fixed by the crate and not searched.
The search asks 100.5 bits of the model by default (--target), and lgsa_actual.py has the last
word on the presets.

Completeness: the response of a fold is z = sum_i c_i s_i, each coefficient a sum of B times the
challenge weight independent symmetric terms of magnitude at most |c_j| s_max given the supports,
so P(|z_k| >= T) <= 2 exp(-T^2 / (2 V)) with V = B (n_1 + 4 n_2) s_max^2 (Hoeffding). The digits
delta_f of a fold are the least whose window holds every coefficient but with probability at most
2^-5 by a union bound over the coefficients, and the terminal's bound is the least with the same
failure, for any polynomial: with 32 nonces an honest prover fails a fold with probability at most
2^-160. s_max is b/2 at the root, b*/2 of the previous level under packing and b* under the trace.
"""
import functools
import json
import math
import os
import sys
from dataclasses import dataclass

HERE = os.path.dirname(os.path.abspath(__file__))
P32 = 2**32 - 99
K = 4
LOG2E = K * math.log2(P32)
FAIL = -5
NONCES = 32
TARGET = float(sys.argv[sys.argv.index("--target") + 1]) if "--target" in sys.argv else 100.5
ARITIES = {4: [2], 8: [4], 16: [2, 4], 32: [4, 4], 64: [2, 4, 4]}


def num_digits(q, b):
    d = 0
    while b**d < q:
        d += 1
    return d


def ceil_log2(n):
    return (n - 1).bit_length()


@dataclass(frozen=True)
class Fam:
    d: int
    ones: int
    twos: int

    @property
    def l1(self):
        return self.ones + 2 * self.twos

    @property
    def var(self):
        return self.ones + 4 * self.twos

    def log2size(self):
        s = self.ones + self.twos
        return math.log2(math.comb(self.d, s)) + math.log2(math.comb(s, self.twos)) + s


D64, D128, D256 = Fam(64, 31, 10), Fam(128, 31, 0), Fam(256, 23, 0)
D512, D1024, D2048 = Fam(512, 19, 0), Fam(1024, 16, 0), Fam(2048, 14, 0)
FAMS = {64: D64, 128: D128, 256: D256, 512: D512, 1024: D1024, 2048: D2048}


@dataclass
class Level:
    d_a: int
    d_car: int
    n_a: int
    block: int
    b_open: int
    d_b: int
    n_b: int
    slices: int
    family: Fam
    b_fold: int
    fold_digits: int
    d_d: int
    n_d: int
    b_quot: int
    b_range: int
    nonces: int
    compressed: bool


@dataclass
class Terminal:
    d_a: int
    n_a: int
    block: int
    family: Fam
    bound: int
    nonces: int


@dataclass
class Schedule:
    variables: int
    base: int
    levels: list
    terminal: Terminal


def chain(source):
    return [(source, 64, 1, (32 * source + 63) // 64), (64, 32, 1, 64)]


def fold_geometry(l, variables, h, base):
    """The geometry of one fold (Schedule::plan): blocks, widths and the successor's layout."""
    need = int(math.log2(l.d_a)) + int(math.log2(l.block))
    assert variables >= need
    blocks = 1 << (variables - need)
    delta_com = num_digits(P32, base) if h == 0 else 1
    width = l.block * delta_com
    d_op = K * l.d_car if l.d_car else l.d_a
    assert l.slices <= blocks
    delta_open = num_digits(P32, l.b_open)
    m_b = (blocks // l.slices) * l.n_a * (l.d_a // l.d_b) * delta_open
    delta_quot = num_digits(P32, l.b_quot)
    m_d = blocks * (d_op // l.d_d) * delta_open
    chains = None
    if l.compressed:
        outer, opening = l.slices * l.n_b * l.d_b, l.n_d * l.d_d
        assert outer <= 2048 and opening <= 2048
        chains = [chain(outer), chain(opening)]
    z_len = width * l.fold_digits * l.d_a
    e_len = blocks * d_op * delta_open
    t_len = blocks * l.n_a * l.d_a * delta_open
    rows = [(l.d_car, K) if l.d_car else (l.d_a, 1)]
    rows += [(l.d_a, 1)] * l.n_a + [(l.d_b, 1)] * (l.slices * l.n_b) + [(l.d_d, 1)] * l.n_d
    offset = z_len + e_len + t_len + sum(delta_quot * p * d for d, p in rows)
    degrees = [d for d, _ in rows]
    if chains:
        for j in range(2):
            for c in chains:
                offset += c[j][3] * c[j][1]
            for c in chains:
                offset += c[j][2] * delta_quot * c[j][1]
                degrees.append(c[j][1])
    nrows = len(rows) + (4 if chains else 0)
    env = (l.b_range // 2) * (l.b_fold**l.fold_digits - 1) // (l.b_fold - 1)
    assert 2 * env < P32
    return dict(h=h, l=l, variables=variables, blocks=blocks, width=width, d_op=d_op,
                m_b=m_b, m_d=m_d, chains=chains, len=offset, mu=ceil_log2(offset),
                rel_rows=nrows + 1, s_rel=ceil_log2(nrows + 1), d_max=max(degrees))


def plan(s):
    folds, variables, source = [], s.variables, s.base // 2
    for h, l in enumerate(s.levels):
        f = fold_geometry(l, variables, h, s.base)
        f["source"] = source
        folds.append(f)
        variables = f["mu"]
        nxt = s.levels[h + 1] if h + 1 < len(s.levels) else None
        source = l.b_range // 2 if (nxt is not None and nxt.d_car) else l.b_range
    t = s.terminal
    need = int(math.log2(t.d_a)) + int(math.log2(t.block))
    assert variables >= need and 2 * t.bound < P32
    return folds, dict(variables=variables, blocks=1 << (variables - need), source=source, t=t)


def fold_bits(l, ell, mu, own):
    """The bits of one fold's messages, with its own commitment's payload when `own`."""
    elements = 0 if l.d_car else K + (ell - 2) * 2
    nodes = 1
    for a in ARITIES[l.b_range][:-1]:
        nodes *= a
        elements += mu * a + nodes
    elements += mu * ARITIES[l.b_range][-1] + 1 + mu * 3 + 1
    opening = 32 if l.compressed else l.n_d * l.d_d
    payload = (32 if l.compressed else l.slices * l.n_b * l.d_b) if own else 0
    return elements * 128 + (opening + payload) * 32 + (l.nonces - 1).bit_length()


def terminal_bits(t, ell, blocks):
    """The terminal's messages and the inner state that the last fold sends."""
    return ((K + (ell - 2) * 2) * 128 + blocks * t.d_a * 32 + (t.nonces - 1).bit_length()
            + t.block * t.d_a * (2 * t.bound).bit_length() + blocks * t.n_a * t.d_a * 32)


def proof_bytes(s):
    folds, term = plan(s)
    bits = sum(fold_bits(f["l"], f["variables"], f["mu"], i > 0) for i, f in enumerate(folds))
    return (bits + terminal_bits(term["t"], term["variables"], term["blocks"]) + 7) // 8


def instances(s):
    """Plan::sis_instances: (level, matrix, rows, bound, cols)."""
    folds, term = plan(s)
    out = []
    for f in folds:
        l, h = f["l"], f["h"]
        delta = (l.b_range - 1) * ((l.b_fold**l.fold_digits - 1) // (l.b_fold - 1))
        out.append((h, "A", l.n_a * l.d_a, 4 * l.family.l1 * delta, f["width"] * l.d_a))
        out.append((h, "B", l.n_b * l.d_b, l.b_range - 1, f["m_b"] * l.d_b))
        out.append((h, "D", l.n_d * l.d_d, l.b_range - 1, f["m_d"] * l.d_d))
        if f["chains"]:
            for name, c in zip(("F", "H"), f["chains"]):
                for j, (_, deg, rank, width) in enumerate(c):
                    out.append((h, f"{name}{j + 1}", rank * deg, 1, width * deg))
    t = term["t"]
    out.append(("T", "A", t.n_a * t.d_a, 8 * t.family.l1 * t.bound, t.block * t.d_a))
    return out


def knowledge_error(s):
    """log2 of the paper's epsilon_int (Eq. (194)), as Plan::error_terms counts it."""
    folds, term = plan(s)
    num, cw = 0, 0.0
    for f in folds:
        l, mu = f["l"], f["mu"]
        beta = 1 if l.compressed else 0
        ar = ARITIES[l.b_range]
        nodes, front = 1, 0
        for a in ar[:-1]:
            nodes *= a
            front += nodes - 1
        num += (2 * f["d_max"] + f["s_rel"] + mu + beta * mu + sum(mu * (a + 1) for a in ar)
                + front + 1 + beta + 3 * mu)
        if not l.d_car:
            num += 2 * f["variables"] - 2
        cw += f["blocks"] * 2.0 ** -l.family.log2size()
    t = term["t"]
    num += 2 * term["variables"] - 2
    cw += term["blocks"] * 2.0 ** -t.family.log2size()
    return math.log2(num * 2.0 ** -LOG2E + cw)


def hoeffding(T, V, n):
    """log2 of n 2 exp(-T^2 / (2 V))."""
    return math.log2(n) + 1 - (T * T) / (2 * V) * math.log2(math.e)


def completeness(s):
    """log2 of the per-nonce failure bound of every fold and of the terminal."""
    folds, term = plan(s)
    out = []
    for f in folds:
        l = f["l"]
        S = (l.b_fold**l.fold_digits - 1) // (l.b_fold - 1)
        V = f["blocks"] * l.family.var * f["source"] ** 2
        out.append(hoeffding((l.b_fold // 2 - 1) * S, V, f["width"] * l.d_a))
    t = term["t"]
    V = term["blocks"] * t.family.var * term["source"] ** 2
    out.append(hoeffding(t.bound, V, t.block * t.d_a))
    return out


# The cost model.

def _load(name):
    return [json.loads(line) for line in open(os.path.join(HERE, name))]


ROWS, LBS, LCS = [256, 384, 512, 768, 1024, 1536, 2048], [14, 16, 18, 20, 22, 24, 26], [13, 15, 17, 19]
LG, GS, SMALL = {}, {}, {}
for r in _load("cal_a.jsonl"):
    c = r["cost"] if r["cost"] is not None else 0.0
    if r["shape"] == "lgsa":
        LG[(r["n"], r["bound"].bit_length() - 1, r["m"].bit_length() - 1)] = c
    else:
        GS[(r["n"], r["bound"].bit_length() - 1)] = c
for r in _load("cal_small.jsonl"):
    if r["shape"] == "lgsa":
        c = math.inf if r["cost"] is None and "Overflow" in r.get("error", "") else (r["cost"] or 0.0)
        SMALL[(r["n"], r["bound"], r["m"].bit_length() - 1)] = c
RANKS = {(r["d"], r["m"], r["bound"]): max(r["guess"], r["least"]) for r in _load("ranks.jsonl")
         if r["least"] is not None}
# Instances (rows, bound, columns) that lgsa_actual.py found below the level, which the model had
# put above it.
REJECTED = {(r["rows"], r["bound"], r["cols"]) for r in _load("rejected.jsonl")}


def _at(xs, x):
    """The segment of the axis `xs` that holds x (the end segments beyond the ends) and the weight."""
    if x <= xs[0]:
        i = 0
    elif x >= xs[-1]:
        i = len(xs) - 2
    else:
        i = max(j for j in range(len(xs) - 1) if xs[j] <= x)
    return i, (x - xs[i]) / (xs[i + 1] - xs[i])


LRS = [math.log2(r) for r in ROWS]


def _lgsa(lr, lb, lc):
    """log-linear interpolation of the LGSA table in log2 rows, log2 bound and log2 width."""
    (i, wi), (j, wj), (k, wk) = _at(LRS, lr), _at(LBS, lb), _at(LCS, max(lc, LCS[0]))
    acc = 0.0
    for a, wa in ((i, 1 - wi), (i + 1, wi)):
        for b, wb in ((j, 1 - wj), (j + 1, wj)):
            for c, wc in ((k, 1 - wk), (k + 1, wk)):
                acc += wa * wb * wc * math.log(max(LG.get((ROWS[a], LBS[b], LCS[c]), 0.0), 1e-3))
    return math.exp(acc)


def _gsa(lr, lb):
    (i, wi), (j, wj) = _at(LRS, lr), _at(LBS, lb)
    acc = 0.0
    for a, wa in ((i, 1 - wi), (i + 1, wi)):
        for b, wb in ((j, 1 - wj), (j + 1, wj)):
            acc += wa * wb * math.log(max(GS.get((ROWS[a], LBS[b]), 0.0), 1e-3))
    return math.exp(acc)


@functools.lru_cache(maxsize=None)
def cost_a(rows, bound, cols):
    if bound >= P32 // 2:
        return 0.0
    lr, lb, lc = math.log2(rows), math.log2(bound), math.log2(cols)
    widths = [c for c in LCS if c <= lc] + [lc]
    return min(min(_lgsa(lr, lb, c) for c in widths), _gsa(lr, lb))


@functools.lru_cache(maxsize=None)
def cost_small(rows, bound, cols):
    if bound == 3 or rows not in (64, 128, 256, 384, 512):
        return 0.0
    scale = {384: 1.84, 512: 2.83}.get(rows, 1.0)
    vals = [(c, SMALL.get((min(rows, 256), bound, c))) for c in (14, 16, 18, 20, 22)]
    if any(v == math.inf for _, v in vals):
        return 1000.0
    pts = [(c, v) for c, v in vals if v]
    if len(pts) < 2:
        return 0.0
    lc = max(math.log2(cols), 14)
    for (c0, v0), (c1, v1) in zip(pts, pts[1:]):
        if lc <= c1:
            break
    w = (lc - c0) / (c1 - c0)
    return scale * math.exp((1 - w) * math.log(v0) + w * math.log(v1))


@functools.lru_cache(maxsize=None)
def least_rank_a(d, m, bound):
    start = RANKS.get((d, m, bound), 1)
    for n in range(start, 65):
        if (n * d, bound, m * d) in REJECTED:
            continue
        if (d, m, bound) in RANKS or cost_a(n * d, bound, m * d) >= TARGET:
            return n
    return None


@functools.lru_cache(maxsize=None)
def least_rank_small(d, bound, cols):
    for n in range(1, 9):
        if cost_small(n * d, bound, cols) >= TARGET:
            return n
    return None


# The search.

def least_digits(bz, V, ncoef):
    for dl in range(1, 33):
        S = (bz**dl - 1) // (bz - 1)
        if hoeffding((bz // 2 - 1) * S, V, ncoef) <= FAIL:
            return dl if 2 * (bz // 2) * S < P32 else None
    return None


def make_level(ell, h, smax, base, d_a, d_car, bstar, lb, compressed, outer_shape=None):
    """One level: the least digits and ranks of the given shape. `outer_shape` = (d_B, d_D,
    slices) fixes the degrees of B and D and the slices (the reference's roots), else d_B and d_D
    are 128 at most and the slices the ones of the least outer image."""
    fam = FAMS[d_car if d_car else d_a]
    B = 2**lb
    M = 2**ell // (B * d_a)
    if M < 1:
        return None
    width = M * (num_digits(P32, base) if h == 0 else 1)
    dl = least_digits(bstar, B * fam.var * smax**2, width * d_a)
    if dl is None:
        return None
    n_a = least_rank_a(d_a, width, 4 * fam.l1 * (bstar**dl - 1))
    if n_a is None:
        return None
    d_op = K * d_car if d_car else d_a
    d_b, d_d, delta_open = min(128, d_a), min(128, d_op), num_digits(P32, bstar)
    slice_options = (1, 2, 4)
    if outer_shape is not None:
        d_b, d_d, fixed = outer_shape
        slice_options = (fixed,)
    outer = None
    for slices in slice_options:
        if slices <= B:
            n_b = least_rank_small(d_b, bstar - 1, (B // slices) * n_a * d_a * delta_open)
            if n_b is not None and (outer is None or slices * n_b < outer[0] * outer[1]):
                outer = (slices, n_b)
    n_d = least_rank_small(d_d, bstar - 1, B * d_op * delta_open)
    if outer is None or n_d is None:
        return None
    return Level(d_a, d_car, n_a, M, bstar, d_b, outer[1], outer[0], fam, bstar, dl, d_d, n_d,
                 bstar, bstar, NONCES, compressed)


def terminals(ell, smax):
    out = []
    for d_t in (64, 128, 256):
        fam = FAMS[d_t]
        for lb in range(0, ell - int(math.log2(d_t)) + 1):
            B, M = 2**lb, 2**ell // (2**lb * d_t)
            if M < 1:
                continue
            V = B * fam.var * smax**2
            beta = int(math.sqrt(2 * V * (math.log2(M * d_t) + 1 - FAIL) / math.log2(math.e))) + 1
            beta = min(beta, B * fam.l1 * smax)
            n_t = least_rank_a(d_t, M, 8 * fam.l1 * beta)
            if n_t is not None and 2 * beta < P32:
                t = Terminal(d_t, n_t, M, fam, beta, NONCES)
                out.append((terminal_bits(t, ell, B), t))
    return out


@functools.lru_cache(maxsize=None)
def best(ell, h, bprev, can_compress, depth):
    """(bits, levels, terminal): the cheapest continuation from a witness of 2^ell entries."""
    cands = [(bits, [], t) for bits, t in terminals(ell, bprev)]
    shapes = ((256, (64,)), (512, (64, 128)), (1024, (64, 128))) if h < 2 else ((64, (0,)), (128, (0,)), (256, (0,)))
    if depth < 9:
        for d_a, cars in shapes:
            for d_car in cars:
                for bstar in (8, 16, 32, 64):
                    for lb in range(0, ell - int(math.log2(d_a)) + 1):
                        for comp in ((True, False) if can_compress else (False,)):
                            l = make_level(ell, h, bprev // 2 if d_car else bprev, 2, d_a, d_car, bstar, lb, comp)
                            if l is None:
                                continue
                            try:
                                mu = fold_geometry(l, ell, h, 2)["mu"]
                            except AssertionError:
                                continue
                            if mu >= ell + (1 if h < 3 else 0):
                                continue
                            sub = best(mu, h + 1, bstar, comp, depth + 1)
                            if sub is not None:
                                cands.append((fold_bits(l, ell, mu, True) + sub[0], [l] + sub[1], sub[2]))
    return min(cands, key=lambda c: c[0]) if cands else None


def search(nv):
    out = []
    for k in (4, 5, 6, 7, 8, 11):
        base = 2**k
        for d_a in (512, 1024, 2048):
            for d_car in (64, 128):
                for bstar in (8, 16, 32):
                    for lb in range(0, nv - int(math.log2(d_a)) + 1):
                        l = make_level(nv, 0, base // 2, base, d_a, d_car, bstar, lb, True)
                        if l is None:
                            continue
                        try:
                            mu = fold_geometry(l, nv, 0, base)["mu"]
                        except AssertionError:
                            continue
                        sub = best(mu, 1, bstar, True, 1)
                        if sub is not None:
                            bits = fold_bits(l, nv, mu, False) + sub[0]
                            out.append((bits, Schedule(nv, base, [l] + sub[1], sub[2])))
    out.sort(key=lambda c: c[0])
    return out


# The reference's roots: the rows of its planner for p32, dense, at 2^16, 2^20, 2^22 and 2^24 (the
# reference implementation at commit c0cb822f, its `gen_schedule_artifacts` with these sizes added
# to FP32_DENSE_KEYS). Every one is of degree 2048 and rank 1 on four digits of base 2^8, with
# b* = 8, packing in the subring of degree 64 with the challenges (31, 10), and B and D of rank 1
# at degree 128 (2^16) or 256 (the others), B in 8 slices: here the ring elements M of one block
# and the degree of B and D at each size.
REFERENCE_ROOTS = {16: (4, 128), 20: (16, 256), 22: (32, 256), 24: (64, 256)}
# The sizes whose presets take the reference's root (0.2.0): at 2^16 and 2^20 its four digits of
# degree 2048 cost more transforms than 0.1.0's roots (44 levels of butterflies per coefficient
# against 36 and 27) and a successor witness twice as large, and a run on the EPYC Milan found
# commitments, proofs and verifications slower than 0.1.0's presets there (docs/performance.md), so
# those keep 0.1.0's.
REFERENCE_ROOT_SIZES = (22, 24)


def reference_root(nv):
    """The reference's root at 2^nv as a level of this crate, with the least digits of the
    presets' completeness and the least ranks of the model."""
    M, d_bd = REFERENCE_ROOTS[nv]
    lb = nv - 11 - int(math.log2(M))
    return make_level(nv, 0, 128, 256, 2048, 64, 8, lb, True, (d_bd, d_bd, 8))


# The reference's first fold after its root at each size, in the same rows: d_A, d_car, M, b* and
# (d_B, d_D, slices), its ranks and digits left to the model.
REFERENCE_FIRST_FOLDS = {16: (256, 64, 256, 32, (128, 128, 1)), 20: (1024, 256, 64, 8, (256, 256, 4)),
                         22: (512, 128, 256, 8, (256, 256, 4)), 24: (512, 64, 256, 8, (256, 256, 2))}


def successors(s):
    """The entries of every successor witness, 2^mu' for each fold: the prover's work grows with
    them."""
    return sum(2**f["mu"] for f in plan(s)[0])


def search_reference_root(nv):
    """The smallest proof whose root is the reference's (`reference_root`), the folds after it
    found by `best` as in `search`, unless the reference's first fold after its root, then the
    folds of `best`, gives a proof and successor witnesses no larger."""
    root = reference_root(nv)
    mu = fold_geometry(root, nv, 0, 256)["mu"]
    sub = best(mu, 1, root.b_range, True, 1)
    found = Schedule(nv, 256, [root] + sub[1], sub[2])
    d_a, d_car, M, bstar, outer = REFERENCE_FIRST_FOLDS[nv]
    lb = mu - int(math.log2(d_a)) - int(math.log2(M))
    first = make_level(mu, 1, root.b_range // 2 if d_car else root.b_range, 2, d_a, d_car, bstar, lb,
                       True, outer) if lb >= 0 and outer[2] <= 2**lb else None
    if first is not None:
        nxt = best(fold_geometry(first, mu, 1, 256)["mu"], 2, bstar, True, 2)
        if nxt is not None:
            other = Schedule(nv, 256, [root, first] + nxt[1], nxt[2])
            if proof_bytes(other) <= proof_bytes(found) and successors(other) <= successors(found):
                return other
    return found


def setup_size(s):
    """The coefficients of every matrix of the setup (n m d for a matrix of n by m over R_{q,d}),
    which the verifier evaluates at alpha in time linear in their number."""
    folds, term = plan(s)
    total = 0
    for f in folds:
        l = f["l"]
        total += l.n_a * f["width"] * l.d_a + l.n_b * f["m_b"] * l.d_b + l.n_d * f["m_d"] * l.d_d
        for c in f["chains"] or []:
            total += sum(rank * width * deg for _, deg, rank, width in c)
    t = term["t"]
    return total + t.n_a * t.block * t.d_a


def root_products(s):
    """The pointwise products of the root's commitment: n_A m_A d_A per block, for every block."""
    f = plan(s)[0][0]
    return f["l"].n_a * f["width"] * f["l"].d_a * f["blocks"]


def reference_scaled(nv):
    """The reference's decoded schedule for 2^30 (its ranks, ring degrees and ranges), scaled to
    2^nv with power-of-two blocks, every response's digits the least of the presets' completeness,
    and an infinity-norm terminal of rank 6 at degree 128: the smallest proof over the blocks of
    every level."""
    shapes = [(2048, 64, 1, 8, 256, 1, 8, 256, 1, True, D64), (256, 64, 5, 8, 256, 1, 8, 256, 1, True, D64),
              (128, 0, 8, 8, 128, 2, 1, 128, 1, True, D128), (128, 0, 7, 32, 128, 2, 1, 128, 2, True, D128),
              (128, 0, 8, 64, 128, 2, 1, 128, 2, True, D128), (128, 0, 6, 64, 128, 2, 1, 128, 2, False, D128)]

    @functools.lru_cache(maxsize=None)
    def rec(h, ell, src):
        """(bits, levels, terminal) of the cheapest continuation from level h."""
        if h == len(shapes):
            out = None
            for M in (64, 128, 256):
                B = 2**ell // (128 * M)
                if B < 1:
                    continue
                V = B * D128.var * src**2
                beta = min(int(math.sqrt(2 * V * (math.log2(M * 128) + 1 - FAIL) / math.log2(math.e))) + 1,
                           B * 31 * src)
                t = Terminal(128, 6, M, D128, beta, NONCES)
                bits = terminal_bits(t, ell, B)
                if out is None or bits < out[0]:
                    out = (bits, [], t)
            return out
        d_a, car, n_a, bstar, d_b, n_b, sl, d_d, n_d, comp, fam = shapes[h]
        out = None
        for lb in range(0, ell - int(math.log2(d_a)) + 1):
            B, M = 2**lb, 2**ell // (2**lb * d_a)
            if M < 1 or sl > B:
                continue
            width = M * (num_digits(P32, 128) if h == 0 else 1)
            dl = least_digits(bstar, B * fam.var * src**2, width * d_a)
            if dl is None:
                continue
            l = Level(d_a, car, n_a, M, bstar, d_b, n_b, sl, fam, bstar, dl, d_d, n_d, bstar, bstar, NONCES, comp)
            try:
                mu = fold_geometry(l, ell, h, 128)["mu"]
            except AssertionError:
                continue
            nxt = shapes[h + 1] if h + 1 < len(shapes) else None
            sub = rec(h + 1, mu, bstar // 2 if (nxt and nxt[1]) else bstar)
            if sub is not None:
                bits = fold_bits(l, ell, mu, h > 0) + sub[0]
                if out is None or bits < out[0]:
                    out = (bits, [l] + sub[1], sub[2])
        return out

    _, levels, t = rec(0, nv, 64)
    return Schedule(nv, 128, levels, t)


def to_json(s, name):
    fam = lambda f: [f.d, f.ones, f.twos]
    levels = [dict(l.__dict__, family=fam(l.family)) for l in s.levels]
    return json.dumps(dict(name=name, variables=s.variables, base=s.base, levels=levels,
                           terminal=dict(s.terminal.__dict__, family=fam(s.terminal.family))))


def show(s, name):
    folds, term = plan(s)
    print(f"{name}: base {s.base}, {proof_bytes(s)} bytes, epsilon_int 2^{knowledge_error(s):.2f}, completeness per "
          f"nonce 2^{max(completeness(s)):.1f} at most, setup {setup_size(s)} coefficients, root products "
          f"{root_products(s)}")
    for f in folds:
        l = f["l"]
        print(f"  fold {f['h']}: 2^{f['variables']} -> 2^{f['mu']}, d_A {l.d_a}, d_car {l.d_car}, n_A {l.n_a}, "
              f"M {l.block}, B {f['blocks']}, b* {l.b_range}, delta_f {l.fold_digits}, "
              f"(d_B, n_B, S_B) ({l.d_b}, {l.n_b}, {l.slices}), (d_D, n_D) ({l.d_d}, {l.n_d}), "
              f"compressed {l.compressed}")
    t = term["t"]
    print(f"  terminal: 2^{term['variables']}, d_A {t.d_a}, n_A {t.n_a}, M {t.block}, B {term['blocks']}, "
          f"beta {t.bound}")


if __name__ == "__main__":
    out = []
    for nv in (16, 20, 22, 24):
        if "--reference-roots" in sys.argv and nv in REFERENCE_ROOT_SIZES:
            s = search_reference_root(nv)
            show(s, f"the reference's root at 2^{nv}, then the smallest proof")
            out.append(to_json(s, f"100-v{nv}"))
            continue
        cands = search(nv)
        show(cands[0][1], f"best of 2^{nv}")
        out.append(to_json(cands[0][1], f"100-v{nv}"))
    if "--reference-roots" not in sys.argv:
        show(reference_scaled(24), "the reference's shapes scaled to 2^24")
    if "--json" in sys.argv:
        with open(sys.argv[sys.argv.index("--json") + 1], "w") as fh:
            fh.write("\n".join(out) + "\n")
