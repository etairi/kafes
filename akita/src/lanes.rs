//! Elements of $E$ side by side, [`LANES`] at a time, for the loops of the prover's sum-check
//! rounds, bindings and equality tables: coordinate $t$ of lane $l$ at `.0[t][l]`, so that the
//! arithmetic of `crate::field` runs lane by lane in plain loops that the compiler vectorizes.
//! The kernels here run in `kafes_simd::vectorize`, compiled for AVX-512 or AVX2 where the
//! processor has them (the build's code otherwise, with NEON on AArch64), and every choice returns
//! the same elements, which the tests compare.
//!
//! **Products.** A product of canonical coordinates multiplies two values below $2^{32}$, written
//! as products of 32-bit values widened to 64 bits so that they compile to the vector
//! instructions' 32-bit multiplications (`vpmuludq`, `umull`), and the folds of `crate::field`
//! multiply the high halves by 99 the same way. Sums of canonical coordinates are kept unreduced
//! in 64-bit lanes while fewer than $2^{32}$ of them are added ([`Sums`]).
//!
//! **Alignment.** A [`Lanes`] is 64-byte aligned, a whole AVX-512 register per coordinate, so that
//! its loads and stores do not depend on where the allocator or the stack put it.

use crate::field::{DEGREE, E, P32};
use kafes_math::Ext;

/// The elements of $E$ that a [`Lanes`] holds.
pub(crate) const LANES: usize = 8;

/// The bits below $2^{32}$.
const LOW_32: u64 = 0xffff_ffff;

/// $128 q$, as in `crate::field::mul`.
const OFFSET: u64 = P32 << 7;

/// [`LANES`] elements of $E$ by coordinate (module documentation).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(C, align(64))]
pub(crate) struct Lanes(pub(crate) [[u64; LANES]; DEGREE]);

/// A 64-bit value below $2^{32}$ as the zero extension of its low half, which the vector
/// instructions multiply.
#[inline(always)]
fn low(x: u64) -> u64 {
    x & LOW_32
}

/// The folded product of two values below $2^{32}$ (`crate::field::fold`).
#[inline(always)]
fn product(a: u64, b: u64) -> u64 {
    let p = low(a) * low(b);
    low(p >> 32) * 99 + (p & LOW_32)
}

/// $x \bmod q$ for $x < 2^{42}$ (`crate::field::reduce42`).
#[inline(always)]
fn reduce42(x: u64) -> u64 {
    let t = low(x >> 32) * 99 + (x & LOW_32);
    if t >= P32 { t - P32 } else { t }
}

impl Lanes {
    /// Zero in every lane.
    #[inline(always)]
    pub(crate) fn zero() -> Self {
        Self([[0; LANES]; DEGREE])
    }

    /// `x` in every lane.
    #[inline(always)]
    pub(crate) fn splat(x: &E) -> Self {
        let mut out = Self::zero();
        for t in 0..DEGREE {
            for l in 0..LANES {
                out.0[t][l] = x.0[t];
            }
        }
        out
    }

    /// The entries `start`, `start + stride`, ... of a table, one per lane.
    #[inline(always)]
    pub(crate) fn gather(table: &[E], start: usize, stride: usize) -> Self {
        let mut out = Self::zero();
        for l in 0..LANES {
            let x = &table[start + stride * l];
            for t in 0..DEGREE {
                out.0[t][l] = x.0[t];
            }
        }
        out
    }

    /// The lanes as the consecutive entries of `out`.
    #[inline(always)]
    pub(crate) fn scatter(&self, out: &mut [E]) {
        for (l, x) in out.iter_mut().enumerate().take(LANES) {
            for t in 0..DEGREE {
                x.0[t] = self.0[t][l];
            }
        }
    }

    /// Lane `l`.
    #[cfg(test)]
    pub(crate) fn get(&self, l: usize) -> E {
        let mut out = [0u64; DEGREE];
        for t in 0..DEGREE {
            out[t] = self.0[t][l];
        }
        Ext(out)
    }

    /// The sums lane by lane (`crate::field::add`).
    #[inline(always)]
    pub(crate) fn add(&self, o: &Self) -> Self {
        let mut out = Self::zero();
        for t in 0..DEGREE {
            for l in 0..LANES {
                let s = self.0[t][l] + o.0[t][l];
                out.0[t][l] = if s >= P32 { s - P32 } else { s };
            }
        }
        out
    }

    /// The differences lane by lane (`crate::field::sub`).
    #[inline(always)]
    pub(crate) fn sub(&self, o: &Self) -> Self {
        let mut out = Self::zero();
        for t in 0..DEGREE {
            for l in 0..LANES {
                let s = self.0[t][l] + P32 - o.0[t][l];
                out.0[t][l] = if s >= P32 { s - P32 } else { s };
            }
        }
        out
    }

    /// The products lane by lane (`crate::field::mul`).
    #[inline(always)]
    pub(crate) fn mul(&self, o: &Self) -> Self {
        let mut out = Self::zero();
        let (x, y) = (&self.0, &o.0);
        for l in 0..LANES {
            let (a0, a1, a2, a3) = (x[0][l], x[1][l], x[2][l], x[3][l]);
            let (b0, b1, b2, b3) = (y[0][l], y[1][l], y[2][l], y[3][l]);
            let tail = product(a1, b1) + product(a2, b2) + product(a3, b3);
            let (p12, p21) = (product(a1, b2), product(a2, b1));
            let (p23, p32, p33) = (product(a2, b3), product(a3, b2), product(a3, b3));
            let z0 = product(a0, b0) + 2 * tail;
            let z1 = product(a0, b1) + product(a1, b0) + p12 + p21 + p23 + p32;
            let z2 = product(a0, b2)
                + product(a2, b0)
                + product(a1, b1)
                + product(a1, b3)
                + product(a3, b1)
                + (OFFSET - p33);
            let z3 =
                product(a0, b3) + product(a3, b0) + p12 + p21 + (OFFSET - p23) + (OFFSET - p32);
            out.0[0][l] = reduce42(z0);
            out.0[1][l] = reduce42(z1);
            out.0[2][l] = reduce42(z2);
            out.0[3][l] = reduce42(z3);
        }
        out
    }
}

/// `out[k]` $= \sum_i c_i p_i\[k\]$ for at most three coefficients $c_i$ and profiles $p_i$ of the
/// length of `out` (the windows of the batched row's table, `crate::relation::Public::table`), in
/// lanes.
pub(crate) struct Combination<'a> {
    pub(crate) terms: &'a [(E, &'a [E])],
    pub(crate) out: &'a mut [E],
}

impl kafes_simd::Vectorize for Combination<'_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        let n = self.out.len();
        let mut k = 0;
        while k + LANES <= n {
            let mut sum = Lanes::zero();
            for (c, profile) in self.terms {
                sum = sum.add(&Lanes::splat(c).mul(&Lanes::gather(profile, k, 1)));
            }
            sum.scatter(&mut self.out[k..k + LANES]);
            k += LANES;
        }
        while k < n {
            let mut sum = Ext([0u64; DEGREE]);
            for (c, profile) in self.terms {
                sum = crate::field::add(&sum, &crate::field::mul(c, &profile[k]));
            }
            self.out[k] = sum;
            k += 1;
        }
    }
}

/// Unreduced sums of canonical elements lane by lane: below $2^{64}$ while fewer than $2^{32}$
/// elements are added to a lane.
#[derive(Clone, Copy, Debug)]
#[repr(C, align(64))]
pub(crate) struct Sums(pub(crate) [[u64; LANES]; DEGREE]);

impl Sums {
    /// Empty sums.
    #[inline(always)]
    pub(crate) fn zero() -> Self {
        Self([[0; LANES]; DEGREE])
    }

    /// Adds `x` lane by lane.
    #[inline(always)]
    pub(crate) fn add(&mut self, x: &Lanes) {
        for t in 0..DEGREE {
            for l in 0..LANES {
                self.0[t][l] += x.0[t][l];
            }
        }
    }

    /// Adds a single element to lane 0.
    #[inline(always)]
    pub(crate) fn add_one(&mut self, x: &E) {
        for t in 0..DEGREE {
            self.0[t][0] += x.0[t];
        }
    }

    /// The sum of every lane, reduced: fewer than $2^{32}$ canonical elements in all.
    #[inline(always)]
    pub(crate) fn total(&self) -> E {
        let mut out = [0u64; DEGREE];
        for t in 0..DEGREE {
            let mut s = 0u64;
            for l in 0..LANES {
                s += self.0[t][l] % P32;
            }
            out[t] = s % P32;
        }
        Ext(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::{self, p32};
    use crate::testing::points;

    /// Lane by lane, the arithmetic of `crate::field`, for every choice of vector instructions.
    #[test]
    fn the_lanes_are_the_field() {
        let field = p32().unwrap();
        let q = field.modulus();
        let mut xs = points(1, 64);
        let mut ys = points(2, 64);
        xs[0] = Ext([q - 1; DEGREE]);
        ys[0] = Ext([q - 1; DEGREE]);
        xs[1] = Ext([0; DEGREE]);
        ys[2] = Ext([q - 1, 0, q - 1, 1]);
        for (cx, cy) in xs.chunks(LANES).zip(ys.chunks(LANES)) {
            let (a, b) = (Lanes::gather(cx, 0, 1), Lanes::gather(cy, 0, 1));
            for l in 0..LANES {
                assert_eq!(a.mul(&b).get(l), field::mul(&cx[l], &cy[l]));
                assert_eq!(a.add(&b).get(l), field::add(&cx[l], &cy[l]));
                assert_eq!(a.sub(&b).get(l), field::sub(&cx[l], &cy[l]));
            }
            let mut sums = Sums::zero();
            sums.add(&a);
            sums.add(&b);
            let want = (0..LANES).fold(field.zero(), |acc, l| {
                field.add(&acc, &field.add(&cx[l], &cy[l]))
            });
            assert_eq!(sums.total(), want);
        }
    }
}
