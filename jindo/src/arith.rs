//! Exact arithmetic on integer polynomials of $\mathcal R = \mathbb Z\[X\]/(X^d + 1)$ held as
//! coefficient vectors: products by sparse ternary challenges and by encodings of scalars, exact
//! squared norms, the exact comparison of sums of norms with a bound, and the lifts of residues
//! to `i128`.
//!
//! The callers keep every value within the ranges that the parameters check
//! (`crate::params`), so the sums here stay within their types: the masked entries below
//! $2^{63}$, and every range of the protocol below $2^{125}$.

use crate::error::{Error, Result};
use crate::rns::{Poly, Ring};
use num_bigint::{BigInt, BigUint, Sign};

/// $\mathrm{acc} \leftarrow \mathrm{acc} + c\,a$ in $\mathcal R$ for $c = \sum_m s_m X^{t_m}$ given
/// by its terms $(t_m, s_m)$, $t_m < d$ and $s_m = \pm 1$, with $X^d = -1$. The reference of the
/// prover's aggregates in the tests, which the prover computes by exact transforms.
#[cfg(test)]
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

/// $\mathrm{acc} \leftarrow \mathrm{acc} + c\,a$ in $\mathcal R$ for $c = \sum_m s_m X^{t_m}$ given
/// by its terms $(t_m, s_m)$, $t_m < d$ and $s_m = \pm 1$, with $X^d = -1$, into an accumulator of
/// `i128`: additions and subtractions, no products.
pub(crate) fn sparse_acc_wide(acc: &mut [i128], terms: &[(usize, i8)], a: &[i64]) {
    let d = a.len();
    debug_assert_eq!(acc.len(), d);
    for &(t, s) in terms {
        let (low, high) = acc.split_at_mut(t);
        if s > 0 {
            for (o, x) in high.iter_mut().zip(&a[..d - t]) {
                *o += i128::from(*x);
            }
            for (o, x) in low.iter_mut().zip(&a[d - t..]) {
                *o -= i128::from(*x);
            }
        } else {
            for (o, x) in high.iter_mut().zip(&a[..d - t]) {
                *o -= i128::from(*x);
            }
            for (o, x) in low.iter_mut().zip(&a[d - t..]) {
                *o += i128::from(*x);
            }
        }
    }
}

/// [`sparse_acc_wide`] on `i128` vectors: additions and subtractions, no products. A reference
/// of the tests, as `sparse_acc_i64`.
#[cfg(test)]
pub(crate) fn sparse_acc_i128(acc: &mut [i128], terms: &[(usize, i8)], a: &[i128]) {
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

/// Whether $\sqrt x + \sqrt y + \sqrt z \le B$ for integers $x, y, z, B \ge 0$, decided exactly:
/// the sums of norms $\lVert \mathbf f^* \rVert_2 + \lVert \mathbf r \rVert_2 + \lVert \mathbf h
/// \rVert_2 \le \bar B$ and $\lVert \mathbf s \rVert_2 + \lVert \hat{\mathbf t} \rVert_2 \le \bar
/// B_o$ of lines 7 and 8 of the paper's Fig. 7 (and of steps 4 and 6 of its Fig. 3), from the
/// exact squared norms, with $z = 0$ for two terms.
///
/// With $K = B^2 + z - x - y$ and $J = K^2 - 4xy - 4B^2 z$ it is equivalent to $z \le B^2$,
/// $K \ge 0$, $J \ge 0$ and $64 B^2 xyz \le J^2$. The inequality reads $\sqrt x + \sqrt y \le B -
/// \sqrt z$, which needs $\sqrt z \le B$ and then squares to $2 \sqrt{xy} + 2B \sqrt z \le K$,
/// which needs $K \ge 0$ and squares to $8B \sqrt{xyz} \le J$, which needs $J \ge 0$ and squares to
/// $64 B^2 xyz \le J^2$. Each squaring compares two nonnegative numbers, so each step is an
/// equivalence, and no square root is computed.
pub(crate) fn roots_at_most(x: &BigUint, y: &BigUint, z: &BigUint, bound: &BigUint) -> bool {
    let b2 = bound * bound;
    if *z > b2 {
        return false;
    }
    let k = BigInt::from(&b2 + z) - BigInt::from(x + y);
    if k.sign() == Sign::Minus {
        return false;
    }
    let xy = x * y;
    let j = &k * &k - BigInt::from(4u8 * (&xy + &b2 * z));
    if j.sign() == Sign::Minus {
        return false;
    }
    let j = j.magnitude();
    64u8 * b2 * xy * z <= j * j
}

/// The centered representatives of the coefficients of $a$ as `i128`.
///
/// # Errors
/// [`Error::Protocol`] if one leaves `i128` (the parameters keep every lifted value within its
/// range, below $2^{125}$).
pub(crate) fn lift_i128(ring: &Ring, a: &Poly) -> Result<Vec<i128>> {
    ring.lift_i128(a)
        .ok_or_else(|| Error::Protocol("a lifted value leaves i128".into()))
}

/// The centered representatives of the coefficients of $a$ as `i64`.
///
/// # Errors
/// [`Error::Protocol`] if one leaves `i64` (the parameters keep the aggregates of the prover
/// below $2^{63}$).
pub(crate) fn lift_i64(ring: &Ring, a: &Poly) -> Result<Vec<i64>> {
    lift_i128(ring, a)?
        .into_iter()
        .map(|x| i64::try_from(x).map_err(|_| Error::Protocol("a lifted value leaves i64".into())))
        .collect()
}

#[cfg(test)]
mod tests {
    //! The products against the schoolbook negacyclic product on random inputs, the sums of
    //! squares against big integers, and the comparison of sums of square roots against an
    //! oracle of fixed-point square roots, exhaustively for small integers and at random wide
    //! ones next to the boundary.
    use super::*;
    use num_traits::Zero;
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

    /// Fractional bits of the oracle's square roots.
    const P: u32 = 192;

    /// $\lfloor 2^P \sqrt v \rfloor$, so that $2^P \sqrt v$ lies in $[r, r + 1)$.
    fn fixed_root(v: &BigUint) -> BigUint {
        (v << (2 * P)).sqrt()
    }

    /// The oracle of [`roots_at_most`] from the fixed-point roots `r` of $x, y, z$: their sum $s$
    /// has $s \le 2^P (\sqrt x + \sqrt y + \sqrt z) < s + 3$, so the answer is true for $s + 3 \le
    /// 2^P B$ and false for $s > 2^P B$. In between, three perfect squares decide by their roots,
    /// and anything else is `None`.
    fn oracle(v: [&BigUint; 3], r: [&BigUint; 3], bound: &BigUint) -> Option<bool> {
        let s: BigUint = r.iter().copied().sum();
        let target = bound << P;
        if &s + 3u32 <= target {
            return Some(true);
        }
        if s > target {
            return Some(false);
        }
        let roots: Vec<BigUint> = v.iter().map(|x| x.sqrt()).collect();
        if roots.iter().zip(v).all(|(root, x)| &(root * root) == x) {
            return Some(roots.iter().sum::<BigUint>() <= *bound);
        }
        None
    }

    #[test]
    fn sums_of_roots_are_compared_exactly_for_small_integers() {
        let values: Vec<BigUint> = (0u32..=40).map(BigUint::from).collect();
        let roots: Vec<BigUint> = values.iter().map(fixed_root).collect();
        let mut decided_true = 0;
        for x in 0..values.len() {
            for y in 0..values.len() {
                for z in 0..values.len() {
                    for bound in 0u32..=20 {
                        let bound = BigUint::from(bound);
                        let v = [&values[x], &values[y], &values[z]];
                        let expected = oracle(v, [&roots[x], &roots[y], &roots[z]], &bound)
                            .unwrap_or_else(|| panic!("the oracle decides {x} {y} {z} {bound}"));
                        assert_eq!(
                            roots_at_most(v[0], v[1], v[2], &bound),
                            expected,
                            "sqrt {x} + sqrt {y} + sqrt {z} <= {bound}"
                        );
                        decided_true += usize::from(expected);
                    }
                }
            }
        }
        assert!(decided_true > 0);
        // The sum, not the concatenation: x + y + z <= B^2 does not suffice.
        let one = BigUint::from(1u32);
        assert!(!roots_at_most(&one, &one, &one, &BigUint::from(2u32)));
        assert!(roots_at_most(&one, &one, &one, &BigUint::from(3u32)));
    }

    #[test]
    fn sums_of_roots_are_compared_exactly_for_wide_integers() {
        let mut rng = ChaCha20Rng::seed_from_u64(3);
        // A uniform integer below 2^bits.
        let mut wide = |bits: u32| -> BigUint {
            let mut bytes = vec![0u8; bits.div_ceil(8) as usize];
            rng.fill_bytes(&mut bytes);
            BigUint::from_bytes_le(&bytes) >> (8 * bytes.len() as u32 - bits)
        };
        let mut undecided = 0;
        for t in 0..3000usize {
            // Squares of up to 320 bits, one of them zero now and then, and bounds at the floor
            // of the sum of the roots and next to it.
            let bits = 1 + (t * 37 % 320) as u32;
            let mut v: Vec<BigUint> = (0..3).map(|_| wide(bits)).collect();
            if t % 7 == 0 {
                v[t % 3] = BigUint::zero();
            }
            let r: Vec<BigUint> = v.iter().map(fixed_root).collect();
            let floor = r.iter().sum::<BigUint>() >> P;
            let mut bounds = vec![&floor + 2u32, &floor + 1u32, floor.clone()];
            if !floor.is_zero() {
                bounds.push(&floor - 1u32);
            }
            for bound in &bounds {
                for perm in [[0, 1, 2], [2, 0, 1], [1, 2, 0], [1, 0, 2]] {
                    let vv = [&v[perm[0]], &v[perm[1]], &v[perm[2]]];
                    let rr = [&r[perm[0]], &r[perm[1]], &r[perm[2]]];
                    match oracle(vv, rr, bound) {
                        Some(expected) => {
                            assert_eq!(roots_at_most(vv[0], vv[1], vv[2], bound), expected);
                        }
                        None => undecided += 1,
                    }
                }
            }
        }
        assert!(undecided < 40, "{undecided} undecided");
        // At the boundary: three squares of about 150 bits with B the sum of their roots, and each
        // square moved by one, which moves the sum by about 2^-151 either way.
        for _ in 0..200 {
            let roots: Vec<BigUint> = (0..3).map(|_| wide(150) + 1u32).collect();
            let squares: Vec<BigUint> = roots.iter().map(|x| x * x).collect();
            let sum: BigUint = roots.iter().sum();
            let [x, y, z] = [&squares[0], &squares[1], &squares[2]];
            assert!(roots_at_most(x, y, z, &sum));
            assert!(!roots_at_most(x, y, z, &(&sum - 1u32)));
            assert!(!roots_at_most(&(x + 1u32), y, z, &sum));
            assert!(roots_at_most(&(x - 1u32), y, z, &sum));
            assert!(!roots_at_most(x, &(y + 1u32), z, &sum));
            assert!(!roots_at_most(x, y, &(z + 1u32), &sum));
            assert!(roots_at_most(x, y, &(z - 1u32), &sum));
            // Two terms: z = 0.
            let two = &roots[0] + &roots[1];
            assert!(roots_at_most(x, y, &BigUint::zero(), &two));
            assert!(!roots_at_most(&(x + 1u32), y, &BigUint::zero(), &two));
            assert!(roots_at_most(x, &(y - 1u32), &BigUint::zero(), &two));
        }
    }
}
