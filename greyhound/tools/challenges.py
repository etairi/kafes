"""The sizes of the challenge sets of `src/challenge.rs`, and the search behind the heavy set.

A challenge is a polynomial of Z[X]/(X^64 + 1) with a fixed number of coefficients of each
magnitude 0, 1, 2 and 3, at uniformly random positions and with uniformly random signs, kept
when its operator norm max |c(zeta)| over the primitive 128th roots of unity zeta is at most T.
The set's size is the number of such polynomials before the check times the probability p that
the check keeps one. The script counts the first exactly and estimates p by sampling (numpy, a
fixed seed), with its standard error.

    python3 tools/challenges.py              # both sets, 16,000,000 samples each
    python3 tools/challenges.py sizes N      # both sets, N samples each
    python3 tools/challenges.py search 140   # distributions of about 2^140 challenges
    python3 tools/challenges.py search 140 0.03

The search lists the distributions with at most 8 coefficients of magnitude 3 and at most 32 of
magnitude 2 whose count before the check is at least 2^(target + 1) and whose squared norm is at
most 140, takes for each the smallest T (in steps of 1/4) that keeps at least 2^target challenges
and a fraction of at least pmin of the draws (default 0.13, about the reference set's 0.139, so
that drawing a challenge costs about as much), and ranks them by T ||c||, the factor by which the
challenges enter the bounds of the commitments' binding: T in the inner commitments' bound,
||c|| in the norm of the amortized opening. Coarse estimates from 20,000 samples, the best 8
again from 1,000,000. With the defaults the heavy set is third, at T ||c|| = 175.9 against 175.0
for the first two, and the largest set of the three, 2^140.44 against 2^140.15 and 2^140.07.
"""
import math
import sys

import numpy as np

D = 64
SEED = 1


def log2_count(zeros, ones, twos, threes):
    """log2 of the number of polynomials with these counts of magnitudes, signs included."""
    lg = math.lgamma
    arrangements = lg(D + 1) - lg(zeros + 1) - lg(ones + 1) - lg(twos + 1) - lg(threes + 1)
    return arrangements / math.log(2) + (ones + twos + threes)


def operator_norms(counts, n, rng, batch=200_000):
    """The operator norms of n random polynomials with the magnitudes `counts`."""
    zeros, ones, twos, threes = counts
    base = np.array([0] * zeros + [1] * ones + [2] * twos + [3] * threes, dtype=np.float64)
    out = []
    for start in range(0, n, batch):
        k = min(batch, n - start)
        perm = np.argsort(rng.random((k, D)), axis=1)
        signs = np.where(rng.random((k, D)) < 0.5, -1.0, 1.0)
        padded = np.zeros((k, 2 * D))
        padded[:, :D] = base[perm] * signs
        # The values at exp(i pi (2j + 1) / 64), j < 64: the odd entries of the 128-point DFT.
        out.append(np.abs(np.fft.fft(padded, axis=1)[:, 1::2]).max(axis=1))
    return np.concatenate(out)


def size(counts, t, n, rng):
    """log2 of the count, the acceptance p and its standard error, and log2 |C|."""
    norms = operator_norms(counts, n, rng)
    p = float(np.mean(norms <= t))
    err = math.sqrt(p * (1 - p) / n)
    count = log2_count(*counts)
    return count, p, err, count + math.log2(p)


def sizes(n):
    rng = np.random.default_rng(SEED)
    sets = [
        ("reference", (24, 32, 8, 0), 14.0),
        ("heavy", (20, 30, 11, 3), 17.5),
    ]
    for name, counts, t in sets:
        count, p, err, total = size(counts, t, n, rng)
        lo, hi = count + math.log2(p - 2 * err), count + math.log2(p + 2 * err)
        print(
            f"{name}: (zeros, ones, twos, threes) = {counts}, T = {t}: log2 count {count:.3f}, "
            f"p = {p:.5f} +- {err:.5f} ({n} samples), log2 |C| = {total:.3f} "
            f"[{lo:.3f}, {hi:.3f}] at two standard errors"
        )


def smallest_t(counts, n, rng, target, pmin):
    norms = np.sort(operator_norms(counts, n, rng))
    count = log2_count(*counts)
    for t in np.arange(12.0, 30.0, 0.25):
        p = np.searchsorted(norms, t, side="right") / n
        if p >= pmin and count + math.log2(p) >= target:
            return t, p
    return None, None


def search(target, pmin=0.13):
    rng = np.random.default_rng(SEED)
    grid = []
    for threes in range(0, 9):
        for twos in range(0, 33):
            for ones in range(0, D + 1 - twos - threes):
                zeros = D - ones - twos - threes
                counts = (zeros, ones, twos, threes)
                norm_sq = ones + 4 * twos + 9 * threes
                if log2_count(*counts) >= target + 1 and norm_sq <= 140:
                    grid.append((norm_sq, counts))
    grid.sort()

    def rank(candidates, n):
        out = []
        for counts in candidates:
            t, p = smallest_t(counts, n, rng, target, pmin)
            if t is not None:
                norm_sq = counts[1] + 4 * counts[2] + 9 * counts[3]
                out.append((t * math.sqrt(norm_sq), t, norm_sq, counts, p))
        return sorted(out)

    coarse = rank([c for _, c in grid[:300]], 20_000)
    fine = rank([r[3] for r in coarse[:8]], 1_000_000)
    for label, rows in (("coarse (20,000 samples)", coarse[:8]), ("fine (1,000,000 samples)", fine)):
        print(label)
        for cost, t, norm_sq, counts, p in rows:
            total = log2_count(*counts) + math.log2(p)
            print(
                f"  T ||c|| = {cost:6.1f}: T = {t:5.2f}, ||c||^2 = {norm_sq:3d}, "
                f"(zeros, ones, twos, threes) = {counts}, p = {p:.4f}, log2 |C| = {total:.2f}"
            )


if __name__ == "__main__":
    args = sys.argv[1:]
    if args[:1] == ["search"]:
        search(
            float(args[1]) if len(args) > 1 else 140.0,
            float(args[2]) if len(args) > 2 else 0.13,
        )
    elif args[:1] == ["sizes"]:
        sizes(int(args[1]))
    else:
        sizes(16_000_000)
