//! Exact arithmetic on integer polynomials of $\mathcal R = \mathbb Z\[X\]/(X^d + 1)$ held as
//! coefficient vectors: products by sparse ternary challenges and by encodings of scalars, exact
//! squared norms, and the lifts of residues to `i128`.
//!
//! The callers keep every value within the ranges that the parameters check
//! (`crate::params`), so the sums here stay within their types: the masked entries below
//! $2^{63}$, and every range of the protocol below $2^{125}$.

use crate::error::{Error, Result};
use crate::rns::{Poly, Ring};
use num_bigint::BigUint;

/// $\mathrm{acc} \leftarrow \mathrm{acc} + c\,a$ in $\mathcal R$ for $c = \sum_m s_m X^{t_m}$ given
/// by its terms $(t_m, s_m)$, $t_m < d$ and $s_m = \pm 1$, with $X^d = -1$.
pub(crate) fn sparse_acc_i64(acc: &mut [i64], terms: &[(usize, i8)], a: &[i64]) {
    let d = a.len();
    debug_assert_eq!(acc.len(), d);
    for &(t, s) in terms {
        let (low, high) = acc.split_at_mut(t);
        if s > 0 {
            for (o, x) in high.iter_mut().zip(&a[..d - t]) {
                *o += x;
            }
            for (o, x) in low.iter_mut().zip(&a[d - t..]) {
                *o -= x;
            }
        } else {
            for (o, x) in high.iter_mut().zip(&a[..d - t]) {
                *o -= x;
            }
            for (o, x) in low.iter_mut().zip(&a[d - t..]) {
                *o += x;
            }
        }
    }
}

/// [`sparse_acc_i64`] into a wider accumulator.
pub(crate) fn sparse_acc_wide(acc: &mut [i128], terms: &[(usize, i8)], a: &[i64]) {
    let d = a.len();
    debug_assert_eq!(acc.len(), d);
    for &(t, s) in terms {
        let s = i128::from(s);
        let (low, high) = acc.split_at_mut(t);
        for (o, x) in high.iter_mut().zip(&a[..d - t]) {
            *o += s * i128::from(*x);
        }
        for (o, x) in low.iter_mut().zip(&a[d - t..]) {
            *o -= s * i128::from(*x);
        }
    }
}

/// [`sparse_acc_i64`] on `i128` vectors.
pub(crate) fn sparse_acc_i128(acc: &mut [i128], terms: &[(usize, i8)], a: &[i128]) {
    let d = a.len();
    debug_assert_eq!(acc.len(), d);
    for &(t, s) in terms {
        let s = i128::from(s);
        let (low, high) = acc.split_at_mut(t);
        for (o, x) in high.iter_mut().zip(&a[..d - t]) {
            *o += s * x;
        }
        for (o, x) in low.iter_mut().zip(&a[d - t..]) {
            *o -= s * x;
        }
    }
}

/// $\mathrm{acc} \leftarrow \mathrm{acc} + e\,a$ in $\mathcal R$ for the encoding $e =
/// \mathrm{Ecd}(x) = \sum_{t<k} \delta_t X^{\gamma t}$ of a scalar, given by its digits
/// $\delta_t \in [0, b]$.
pub(crate) fn digits_acc(acc: &mut [i128], digits: &[u64], gamma: usize, a: &[i64]) {
    let d = a.len();
    debug_assert_eq!(acc.len(), d);
    for (t, &delta) in digits.iter().enumerate() {
        if delta == 0 {
            continue;
        }
        let delta = i128::from(delta);
        let shift = gamma * t;
        let (low, high) = acc.split_at_mut(shift);
        for (o, x) in high.iter_mut().zip(&a[..d - shift]) {
            *o += delta * i128::from(*x);
        }
        for (o, x) in low.iter_mut().zip(&a[d - shift..]) {
            *o -= delta * i128::from(*x);
        }
    }
}

/// The $k$ digits $\delta_t$ of an encoding of a scalar, the coefficients at $X^{\gamma t}$.
pub(crate) fn scalar_digits(encoding: &[u64], gamma: usize) -> Vec<u64> {
    encoding.iter().step_by(gamma).copied().collect()
}

/// The dense coefficients of a sparse ternary element of degree $d$.
pub(crate) fn dense(terms: &[(usize, i8)], d: usize) -> Vec<i64> {
    let mut out = vec![0i64; d];
    for &(t, s) in terms {
        out[t] += i64::from(s);
    }
    out
}

/// An exact sum of squares of integers below $2^{127}$ in absolute value, in five 64-bit limbs.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct SumSq([u64; 5]);

impl SumSq {
    /// Add `v` at limb `at`, carrying.
    fn add_at(&mut self, at: usize, v: u128) {
        let mut carry = v;
        for limb in &mut self.0[at..] {
            if carry == 0 {
                break;
            }
            let s = u128::from(*limb) + (carry & u128::from(u64::MAX));
            *limb = s as u64;
            carry = (carry >> 64) + (s >> 64);
        }
        debug_assert_eq!(carry, 0, "a sum of squares beyond 320 bits");
    }

    /// Add $x^2$.
    pub(crate) fn add(&mut self, x: u128) {
        let (lo, hi) = (u128::from(x as u64), x >> 64);
        self.add_at(0, lo * lo);
        self.add_at(1, lo * hi);
        self.add_at(1, lo * hi);
        self.add_at(2, hi * hi);
    }

    /// Add the squares of `values`.
    pub(crate) fn add_i64(&mut self, values: &[i64]) {
        for x in values {
            self.add(u128::from(x.unsigned_abs()));
        }
    }

    /// Add the squares of `values`.
    pub(crate) fn add_i128(&mut self, values: &[i128]) {
        for x in values {
            self.add(x.unsigned_abs());
        }
    }

    /// The sum.
    pub(crate) fn value(&self) -> BigUint {
        crate::zp::biguint_of(&self.0)
    }
}

/// The centered representatives of the coefficients of $a$ as `i128`.
///
/// # Errors
/// [`Error::Protocol`] if one leaves `i128` (the parameters keep every lifted value within its
/// range, below $2^{125}$).
pub(crate) fn lift_i128(ring: &Ring, a: &Poly) -> Result<Vec<i128>> {
    ring.lift(a)
        .iter()
        .map(|x| {
            i128::try_from(x).map_err(|_| Error::Protocol("a lifted value leaves i128".into()))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    //! The products against the schoolbook negacyclic product on random inputs, and the sums of
    //! squares against big integers.
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha20Rng;

    fn schoolbook(a: &[i128], b: &[i128]) -> Vec<i128> {
        let d = a.len();
        let mut c = vec![0i128; d];
        for (i, x) in a.iter().enumerate() {
            for (j, y) in b.iter().enumerate() {
                if i + j < d {
                    c[i + j] += x * y;
                } else {
                    c[i + j - d] -= x * y;
                }
            }
        }
        c
    }

    #[test]
    fn products_match_the_schoolbook_product() {
        let mut rng = ChaCha20Rng::seed_from_u64(1);
        for d in [1usize, 2, 8, 64] {
            for _ in 0..20 {
                let a: Vec<i64> = (0..d)
                    .map(|_| (rng.next_u64() >> 2) as i64 - (1 << 61))
                    .collect();
                let wide: Vec<i128> = a.iter().map(|x| i128::from(*x)).collect();
                let c: Vec<i64> = (0..d).map(|_| (rng.next_u64() % 3) as i64 - 1).collect();
                let terms: Vec<(usize, i8)> = c
                    .iter()
                    .enumerate()
                    .filter(|(_, x)| **x != 0)
                    .map(|(t, x)| (t, *x as i8))
                    .collect();
                let cw: Vec<i128> = c.iter().map(|x| i128::from(*x)).collect();
                let expected = schoolbook(&cw, &wide);
                let mut acc = vec![0i128; d];
                sparse_acc_wide(&mut acc, &terms, &a);
                assert_eq!(acc, expected);
                let mut acc = vec![0i128; d];
                sparse_acc_i128(&mut acc, &terms, &wide);
                assert_eq!(acc, expected);
                // Small entries for the i64 accumulator.
                let small: Vec<i64> = a.iter().map(|x| x >> 20).collect();
                let small_wide: Vec<i128> = small.iter().map(|x| i128::from(*x)).collect();
                let mut acc = vec![0i64; d];
                sparse_acc_i64(&mut acc, &terms, &small);
                let expected: Vec<i64> = schoolbook(&cw, &small_wide)
                    .iter()
                    .map(|x| *x as i64)
                    .collect();
                assert_eq!(acc, expected);
                assert_eq!(dense(&terms, d), c);
                // An encoding of a scalar: k digits at the multiples of gamma.
                for gamma in (1..=d).filter(|g| d.is_multiple_of(*g)) {
                    let k = d / gamma;
                    let digits: Vec<u64> = (0..k).map(|_| rng.next_u64() >> 32).collect();
                    let mut e = vec![0i128; d];
                    for (t, x) in digits.iter().enumerate() {
                        e[gamma * t] = i128::from(*x);
                    }
                    let mut acc = vec![0i128; d];
                    digits_acc(&mut acc, &digits, gamma, &small);
                    assert_eq!(acc, schoolbook(&e, &small_wide));
                    let encoding: Vec<u64> = e.iter().map(|x| *x as u64).collect();
                    assert_eq!(scalar_digits(&encoding, gamma), digits);
                }
            }
        }
    }

    #[test]
    fn sums_of_squares_are_exact() {
        let mut rng = ChaCha20Rng::seed_from_u64(2);
        let values: Vec<i128> = (0..1000)
            .map(|_| ((u128::from(rng.next_u64()) << 62) | u128::from(rng.next_u64())) as i128)
            .map(|x| if x & 1 == 0 { x } else { -x })
            .collect();
        let mut s = SumSq::default();
        s.add_i128(&values);
        let expected: BigUint = values
            .iter()
            .map(|x| BigUint::from(x.unsigned_abs()).pow(2))
            .sum();
        assert_eq!(s.value(), expected);
        let small: Vec<i64> = values.iter().map(|x| *x as i64).collect();
        let mut s = SumSq::default();
        s.add_i64(&small);
        let expected: BigUint = small
            .iter()
            .map(|x| BigUint::from(x.unsigned_abs()).pow(2))
            .sum();
        assert_eq!(s.value(), expected);
        // The largest square.
        let mut s = SumSq::default();
        s.add(u128::MAX);
        assert_eq!(s.value(), BigUint::from(u128::MAX).pow(2));
    }
}
