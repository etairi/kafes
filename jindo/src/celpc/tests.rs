//! Ecd, Dcd and $\mathbb Z_p\[X\]/(X^\gamma - b)$ against big-integer oracles, at the twelve test
//! fields and ring degrees from $k$ to 1024:
//!
//! - the division by $b$ against `u128` and big-integer division, for divisors from 2 to
//!   $2^{64} - 2$,
//! - Ecd against the base-$b$ digits that big-integer division gives, at the place
//!   $i + \gamma j$, with every coefficient in $[0, b]$, and $\mathrm{Ecd}(p - 1) =
//!   b X^{(k-1)\gamma + i}$,
//! - $\mathrm{Dcd}(\mathrm{Ecd}(v)) = v$ at random vectors, at vectors of the edges, at shorter
//!   vectors and by proptest,
//! - Dcd against $\sum_j a_{i + \gamma j} b^j \bmod p$ in big integers for coefficients of every
//!   type, size and sign,
//! - Dcd as a ring homomorphism: on sums and on negacyclic products of integer polynomials
//!   (computed exactly in big integers), and Lemma 8 for encodings of scalars,
//! - the product of $\mathbb Z_p\[X\]/(X^\gamma - b)$ against the big-integer product modulo $p$ and
//!   $X^\gamma - b$, and the product by sparse ternary elements against it,
//! - the shapes and parameters that are refused.

use super::*;
use crate::zp::tests::{edges, fields};
use num_bigint::{BigInt, BigUint, Sign};
use num_traits::{One, Zero};
use proptest::prelude::*;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha20Rng;

/// The ring degrees of the tests for a field: $k$ (one slot), $2k$, and 64, 256 and 1024 when
/// they are at least $k$.
fn degrees(field: &Zp) -> Vec<usize> {
    let k = field.digits() as usize;
    let mut out = vec![k, 2 * k];
    out.extend([64, 256, 1024].into_iter().filter(|d| *d > 2 * k));
    out
}

fn random_vec(field: &Zp, len: usize, rng: &mut ChaCha20Rng) -> Vec<Fp> {
    (0..len).map(|_| field.random(rng).unwrap()).collect()
}

/// The base-$b$ digits of $v \le b^k$, $k$ of them, the last one $b$ for $v = b^k$.
fn digits_oracle(v: &BigUint, b: u64, k: usize) -> Vec<u64> {
    let mut x = v.clone();
    let mut out = Vec::with_capacity(k);
    for _ in 0..k - 1 {
        out.push((&x % b).iter_u64_digits().next().unwrap_or(0));
        x /= b;
    }
    assert!(x <= BigUint::from(b));
    out.push(x.iter_u64_digits().next().unwrap_or(0));
    out
}

/// $\sum_j a_{i + \gamma j} b^j \bmod p$ in big integers.
fn dcd_oracle(a: &[BigInt], field: &Zp, gamma: usize) -> Vec<BigUint> {
    let p = BigInt::from(field.modulus().clone());
    let k = field.digits() as usize;
    (0..gamma)
        .map(|i| {
            let mut s = BigInt::zero();
            let mut power = BigInt::one();
            for j in 0..k {
                s += &a[i + gamma * j] * &power;
                power *= field.base();
            }
            ((s % &p + &p) % &p).magnitude().clone()
        })
        .collect()
}

/// The negacyclic product in $\mathbb Z\[X\]/(X^d + 1)$, exactly.
fn negacyclic(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    let d = a.len();
    let mut c = vec![BigInt::zero(); d];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            let t = x * y;
            if i + j < d {
                c[i + j] += t;
            } else {
                c[i + j - d] -= t;
            }
        }
    }
    c
}

/// The product in $\mathbb Z_p\[X\]/(X^\gamma - b)$ in big integers: the full product, then
/// $X^{\gamma + s} = b X^s$.
fn quotient_mul_oracle(x: &[BigUint], y: &[BigUint], field: &Zp) -> Vec<BigUint> {
    let g = x.len();
    let p = field.modulus();
    let mut full = vec![BigUint::zero(); 2 * g];
    for (i, a) in x.iter().enumerate() {
        for (j, c) in y.iter().enumerate() {
            full[i + j] += a * c;
        }
    }
    (0..g)
        .map(|s| (&full[s] + &full[s + g] * field.base()) % p)
        .collect()
}

fn values(field: &Zp, v: &[Fp]) -> Vec<BigUint> {
    v.iter().map(|a| field.to_biguint(a)).collect()
}

/// A random integer of up to `bits` bits and a random sign.
fn random_bigint(rng: &mut ChaCha20Rng, bits: usize) -> BigInt {
    let words: Vec<u32> = (0..bits.div_ceil(32))
        .map(|_| rng.next_u64() as u32)
        .collect();
    let v = BigUint::new(words) >> (32 * bits.div_ceil(32) - bits);
    let sign = if rng.next_u64() & 1 == 1 {
        Sign::Minus
    } else {
        Sign::Plus
    };
    BigInt::from_biguint(sign, v)
}

#[test]
fn division_by_a_word_matches_big_integers() {
    let mut rng = ChaCha20Rng::seed_from_u64(10);
    let mut divisors = vec![2u64, 6, 60256, 3611623616, 1 << 32, (1 << 63) - 2];
    divisors.extend([1 << 63, u64::MAX - 1, 18446744073709551544]);
    divisors.extend((0..20).map(|_| (rng.next_u64() >> (rng.next_u64() % 62)) | 2));
    for b in divisors {
        let divisor = Divisor::new(b);
        // 2-by-1 divisions at the edges and at random.
        let normalized = b << b.leading_zeros();
        for (u1, u0) in [
            (0, 0),
            (0, u64::MAX),
            (normalized - 1, u64::MAX),
            (normalized - 1, 0),
            (rng.next_u64() % normalized, rng.next_u64()),
        ] {
            let u = (u128::from(u1) << 64) | u128::from(u0);
            let (q, r) = divisor.div_2by1(u1, u0);
            assert_eq!(u128::from(q), u / u128::from(normalized), "b = {b}");
            assert_eq!(u128::from(r), u % u128::from(normalized), "b = {b}");
        }
        // Multi-limb division.
        for len in [1usize, 2, 4, 16] {
            for _ in 0..8 {
                let mut x: Vec<u64> = (0..len).map(|_| rng.next_u64()).collect();
                let v = crate::zp::biguint_of(&x);
                let r = divisor.div_rem(&mut x);
                assert_eq!(crate::zp::biguint_of(&x), &v / b, "b = {b}");
                assert_eq!(BigUint::from(r), &v % b, "b = {b}");
            }
            let mut x = vec![u64::MAX; len];
            let v = crate::zp::biguint_of(&x);
            let r = divisor.div_rem(&mut x);
            assert_eq!(crate::zp::biguint_of(&x), &v / b);
            assert_eq!(BigUint::from(r), &v % b);
        }
    }
}

#[test]
fn ecd_places_the_base_b_digits() {
    let mut rng = ChaCha20Rng::seed_from_u64(11);
    for field in fields() {
        let (b, k) = (field.base(), field.digits() as usize);
        for d in degrees(field) {
            let enc = Encoding::new(field, d).unwrap();
            let gamma = d / k;
            assert_eq!((enc.slots(), enc.digits(), enc.degree()), (gamma, k, d));
            let mut v = random_vec(field, gamma, &mut rng);
            // The edges in the first slots.
            for (slot, e) in v.iter_mut().zip(edges(field)) {
                *slot = field.from_biguint(&e).unwrap();
            }
            let a = enc.ecd(&v).unwrap();
            assert_eq!(a.len(), d);
            assert!(a.iter().all(|c| *c <= b));
            for (i, x) in v.iter().enumerate() {
                let digits = digits_oracle(&field.to_biguint(x), b, k);
                for (j, digit) in digits.iter().enumerate() {
                    assert_eq!(a[i + gamma * j], *digit, "slot {i}, digit {j}");
                }
            }
        }
    }
}

#[test]
fn ecd_of_p_minus_1_is_b_at_the_top_digit() {
    for field in fields() {
        let (b, k) = (field.base(), field.digits() as usize);
        let minus_one = field.neg(&field.one());
        for d in degrees(field) {
            let enc = Encoding::new(field, d).unwrap();
            let gamma = d / k;
            let a = enc.ecd(&vec![minus_one; gamma]).unwrap();
            for (t, c) in a.iter().enumerate() {
                assert_eq!(*c, if t >= (k - 1) * gamma { b } else { 0 }, "d = {d}");
            }
            assert_eq!(enc.dcd(&a).unwrap(), vec![minus_one; gamma]);
            // One slot i alone: b X^((k-1) gamma + i).
            let i = gamma - 1;
            let mut v = vec![field.zero(); gamma];
            v[i] = minus_one;
            let a = enc.ecd(&v).unwrap();
            let mut expected = vec![0u64; d];
            expected[(k - 1) * gamma + i] = b;
            assert_eq!(a, expected);
        }
    }
}

#[test]
fn dcd_inverts_ecd() {
    let mut rng = ChaCha20Rng::seed_from_u64(12);
    for field in fields() {
        for d in degrees(field) {
            let enc = Encoding::new(field, d).unwrap();
            let gamma = enc.slots();
            for _ in 0..4 {
                let v = random_vec(field, gamma, &mut rng);
                assert_eq!(enc.dcd(&enc.ecd(&v).unwrap()).unwrap(), v);
            }
            for e in edges(field) {
                let v = vec![field.from_biguint(&e).unwrap(); gamma];
                assert_eq!(enc.dcd(&enc.ecd(&v).unwrap()).unwrap(), v);
            }
            // Shorter vectors fill the other slots with zeros, and a scalar takes slot 0.
            let short = random_vec(field, gamma.div_ceil(2), &mut rng);
            let mut padded = short.clone();
            padded.resize(gamma, field.zero());
            assert_eq!(enc.dcd(&enc.ecd(&short).unwrap()).unwrap(), padded);
            assert_eq!(enc.ecd(&short).unwrap(), enc.ecd(&padded).unwrap());
            let a = field.random(&mut rng).unwrap();
            assert_eq!(enc.ecd_scalar(&a), enc.ecd(&[a]).unwrap());
            assert_eq!(enc.ecd(&[]).unwrap(), vec![0; d]);
            // ecd_into overwrites what was there.
            let mut out = vec![7u64; d];
            enc.ecd_into(&short, &mut out).unwrap();
            assert_eq!(out, enc.ecd(&short).unwrap());
        }
    }
}

#[test]
fn dcd_matches_big_integers_for_any_coefficients() {
    let mut rng = ChaCha20Rng::seed_from_u64(13);
    for field in fields() {
        for d in degrees(field) {
            let enc = Encoding::new(field, d).unwrap();
            let gamma = enc.slots();
            // i64 coefficients, with the extremes.
            let mut a: Vec<i64> = (0..d).map(|_| rng.next_u64() as i64).collect();
            a[0] = i64::MIN;
            a[d - 1] = i64::MAX;
            let big: Vec<BigInt> = a.iter().map(|x| BigInt::from(*x)).collect();
            let expected = dcd_oracle(&big, field, gamma);
            assert_eq!(values(field, &enc.dcd(&a).unwrap()), expected);
            assert_eq!(values(field, &enc.dcd(&big).unwrap()), expected);
            // i128 and u64 coefficients.
            let mut a: Vec<i128> = (0..d)
                .map(|_| ((u128::from(rng.next_u64()) << 64) | u128::from(rng.next_u64())) as i128)
                .collect();
            a[0] = i128::MIN;
            let big: Vec<BigInt> = a.iter().map(|x| BigInt::from(*x)).collect();
            assert_eq!(
                values(field, &enc.dcd(&a).unwrap()),
                dcd_oracle(&big, field, gamma)
            );
            let a: Vec<u64> = (0..d).map(|_| rng.next_u64()).collect();
            let big: Vec<BigInt> = a.iter().map(|x| BigInt::from(*x)).collect();
            assert_eq!(
                values(field, &enc.dcd(&a).unwrap()),
                dcd_oracle(&big, field, gamma)
            );
            // Big integers far above p, of both signs, and multiples of p.
            let mut big: Vec<BigInt> = (0..d).map(|_| random_bigint(&mut rng, 2100)).collect();
            big[0] = BigInt::from(field.modulus().clone()) * 3;
            big[1] = -BigInt::from(field.modulus().clone());
            assert_eq!(
                values(field, &enc.dcd(&big).unwrap()),
                dcd_oracle(&big, field, gamma)
            );
        }
    }
}

#[test]
fn dcd_is_a_ring_homomorphism() {
    let mut rng = ChaCha20Rng::seed_from_u64(14);
    for field in fields() {
        for d in degrees(field).into_iter().filter(|d| *d <= 256) {
            let enc = Encoding::new(field, d).unwrap();
            for bits in [8usize, 70, 300] {
                let a: Vec<BigInt> = (0..d).map(|_| random_bigint(&mut rng, bits)).collect();
                let b: Vec<BigInt> = (0..d).map(|_| random_bigint(&mut rng, bits)).collect();
                let (da, db) = (enc.dcd(&a).unwrap(), enc.dcd(&b).unwrap());
                let sum: Vec<BigInt> = a.iter().zip(&b).map(|(x, y)| x + y).collect();
                assert_eq!(enc.dcd(&sum).unwrap(), enc.add(&da, &db));
                let diff: Vec<BigInt> = a.iter().zip(&b).map(|(x, y)| x - y).collect();
                assert_eq!(enc.dcd(&diff).unwrap(), enc.sub(&da, &db));
                let neg: Vec<BigInt> = a.iter().map(|x| -x).collect();
                assert_eq!(enc.dcd(&neg).unwrap(), enc.neg(&da));
                assert_eq!(
                    enc.dcd(&negacyclic(&a, &b)).unwrap(),
                    enc.mul(&da, &db),
                    "d = {d}, bits = {bits}"
                );
            }
            // X^(d-1) X = X^d = -1: the wrap of the ring agrees with X^gamma = b.
            let mut x_top = vec![BigInt::zero(); d];
            x_top[d - 1] = BigInt::one();
            let mut x = vec![BigInt::zero(); d];
            x[1 % d] = BigInt::one();
            let mut minus_one = vec![BigInt::zero(); d];
            minus_one[0] = -BigInt::one();
            if d > 1 {
                assert_eq!(
                    enc.mul(&enc.dcd(&x_top).unwrap(), &enc.dcd(&x).unwrap()),
                    enc.dcd(&minus_one).unwrap()
                );
            }
        }
    }
}

#[test]
fn encodings_of_scalars_act_slot_by_slot() {
    // Lemma 8: Ecd(alpha) Ecd(v) = Ecd(alpha v) modulo X^gamma - b, so Dcd of the integer product
    // is alpha v slot by slot.
    let mut rng = ChaCha20Rng::seed_from_u64(15);
    for field in fields() {
        for d in degrees(field).into_iter().filter(|d| *d <= 256) {
            let enc = Encoding::new(field, d).unwrap();
            let alpha = field.random(&mut rng).unwrap();
            let v = random_vec(field, enc.slots(), &mut rng);
            let to_big = |a: Vec<u64>| a.into_iter().map(BigInt::from).collect::<Vec<_>>();
            let product = negacyclic(
                &to_big(enc.ecd_scalar(&alpha)),
                &to_big(enc.ecd(&v).unwrap()),
            );
            assert_eq!(enc.dcd(&product).unwrap(), enc.scale(&v, &alpha));
        }
    }
}

#[test]
fn quotient_products_match_big_integers() {
    let mut rng = ChaCha20Rng::seed_from_u64(16);
    for field in fields() {
        for d in degrees(field).into_iter().filter(|d| *d <= 1024) {
            let enc = Encoding::new(field, d).unwrap();
            let g = enc.slots();
            if g > 128 && field.limbs() > 4 {
                continue;
            }
            let x = random_vec(field, g, &mut rng);
            let y = random_vec(field, g, &mut rng);
            let xy = enc.mul(&x, &y);
            assert_eq!(
                values(field, &xy),
                quotient_mul_oracle(&values(field, &x), &values(field, &y), field)
            );
            assert_eq!(xy, enc.mul(&y, &x));
            // One is the unit, and X^(gamma - 1) X = X^gamma = b.
            let mut one = vec![field.zero(); g];
            one[0] = field.one();
            assert_eq!(enc.mul(&x, &one), x);
            if g >= 2 {
                let mut x1 = vec![field.zero(); g];
                x1[1] = field.one();
                let mut top = vec![field.zero(); g];
                top[g - 1] = field.one();
                let mut b = vec![field.zero(); g];
                b[0] = field.base_elem();
                assert_eq!(enc.mul(&top, &x1), b);
            }
        }
    }
}

#[test]
fn sparse_products_match_dense_products() {
    let mut rng = ChaCha20Rng::seed_from_u64(17);
    for field in fields() {
        for d in degrees(field) {
            let enc = Encoding::new(field, d).unwrap();
            let x = random_vec(field, enc.slots(), &mut rng);
            for weight in [0usize, 1, 3, 35] {
                let mut terms: Vec<(usize, i8)> = (0..weight)
                    .map(|_| {
                        let t = (rng.next_u64() % d as u64) as usize;
                        (t, if rng.next_u64() & 1 == 1 { -1 } else { 1 })
                    })
                    .collect();
                // The extremes of the exponents.
                terms.push((0, 1));
                terms.push((d - 1, -1));
                let mut dense = vec![0i64; d];
                for (t, s) in &terms {
                    dense[*t] += i64::from(*s);
                }
                let expected = enc.mul(&x, &enc.dcd(&dense).unwrap());
                assert_eq!(enc.mul_sparse(&x, &terms).unwrap(), expected);
            }
            assert!(matches!(
                enc.mul_sparse(&x, &[(d, 1)]),
                Err(Error::Shape(_))
            ));
            assert!(matches!(
                enc.mul_sparse(&x, &[(0, 0)]),
                Err(Error::Shape(_))
            ));
            assert!(matches!(
                enc.mul_sparse(&x, &[(0, 2)]),
                Err(Error::Shape(_))
            ));
        }
    }
}

#[test]
fn bad_shapes_are_rejected() {
    let field = &fields()[7];
    for d in [0usize, 4, 12, 96] {
        assert!(matches!(Encoding::new(field, d), Err(Error::Parameter(_))));
    }
    let enc = Encoding::new(field, 64).unwrap();
    let too_long = vec![field.one(); enc.slots() + 1];
    assert!(matches!(enc.ecd(&too_long), Err(Error::Shape(_))));
    let mut out = vec![0u64; 63];
    assert!(matches!(enc.ecd_into(&[], &mut out), Err(Error::Shape(_))));
    assert!(matches!(enc.dcd(&[0i64; 63]), Err(Error::Shape(_))));
    assert!(matches!(enc.dcd(&[0i64; 65]), Err(Error::Shape(_))));
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(256))]

    /// Dcd inverts Ecd for any vector and any degree, and Ecd's coefficients lie in [0, b].
    #[test]
    fn ecd_round_trips(which in 0usize..12, log_d in 0u32..=9, seed in any::<u64>(), len in 0usize..=1024) {
        let field = &fields()[which];
        let d = (field.digits() as usize) << log_d;
        prop_assume!(d <= 1024);
        let enc = Encoding::new(field, d).unwrap();
        let mut rng = ChaCha20Rng::seed_from_u64(seed);
        let len = len % (enc.slots() + 1);
        let v: Vec<Fp> = (0..len).map(|_| {
            // One draw in four is p - 1, the edge case.
            if rng.next_u64() % 4 == 0 { field.neg(&field.one()) } else { field.random(&mut rng).unwrap() }
        }).collect();
        let a = enc.ecd(&v).unwrap();
        prop_assert!(a.iter().all(|c| *c <= field.base()));
        let mut padded = v.clone();
        padded.resize(enc.slots(), field.zero());
        prop_assert_eq!(enc.dcd(&a).unwrap(), padded);
    }
}
