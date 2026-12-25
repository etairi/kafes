//! The ring against big-integer arithmetic modulo $Q$, over bases of one to eight primes from
//! kafes-math's table and from [`ntt_primes`] (of 40, 50 and 62 bits), at degrees 64 to 4096:
//!
//! - the generated primes against a scan with the word primality test, and against kafes-math's
//!   table (the nine largest primes $\equiv 1 \pmod{2^{13}}$ below $2^{62}$),
//! - centered lifts against $x \bmod Q$ in $(-Q/2, Q/2]$ at $0$, $\pm 1$, $\pm (Q-1)/2$ and their
//!   neighbours, at multiples of $Q$ and at integers far outside the range, by proptest too,
//! - sums, differences, negations, products by integers, products (by the transforms, prepared,
//!   inner, matrix times vector) and products by sparse ternary elements against the negacyclic
//!   schoolbook product in big integers, reduced and centered,
//! - exact squared norms against sums of squares of the lifts, with every coefficient at
//!   $\pm (Q-1)/2$ for eight primes,
//! - the rounding $\lfloor x/2^k \rceil$ for $k$ from 0 to 63 into the same basis, into a basis of
//!   other primes and into one that shares primes, at random values and at the ties
//!   $x \equiv 2^{k-1} \pmod{2^k}$, against a big-integer rounding with ties down,
//! - exact integer products and inner products against the schoolbook product, in the smallest
//!   covering basis, with the bound at the edge of what a basis covers,
//! - the parameters and shapes that are refused.

use super::*;
use num_bigint::{BigInt, BigUint, Sign};
use num_traits::{One, Zero};
use proptest::prelude::*;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha20Rng;
use std::sync::OnceLock;

/// The rings of the tests, made once per test binary: the first $L$ table primes for $L = 1$ to 8
/// at $d = 64$, two at $d = 1024$, three at $d = 4096$, and generated primes of 40 bits at
/// $d = 256$, of 50 bits at $d = 1024$ and of 62 bits (not in the table) at $d = 64$.
fn rings() -> &'static [Ring] {
    static RINGS: OnceLock<Vec<Ring>> = OnceLock::new();
    RINGS.get_or_init(|| {
        let mut out: Vec<Ring> = (1..=8).map(|l| Ring::from_table(64, l).unwrap()).collect();
        out.push(Ring::from_table(1024, 2).unwrap());
        out.push(Ring::from_table(4096, 3).unwrap());
        out.push(Ring::new(256, &ntt_primes(256, 40, 3, &[]).unwrap()).unwrap());
        out.push(Ring::new(1024, &ntt_primes(1024, 50, 2, &[]).unwrap()).unwrap());
        let table: Vec<u64> = NTT_PRIMES.iter().map(|(p, _)| *p).collect();
        out.push(Ring::new(64, &ntt_primes(64, 62, 4, &table).unwrap()).unwrap());
        out
    })
}

/// The rings of small degree, for the schoolbook oracles.
fn small_rings() -> impl Iterator<Item = &'static Ring> {
    rings().iter().filter(|r| r.degree() <= 256)
}

/// The centered representative of $x$ modulo an odd $Q$, in $(-Q/2, Q/2]$.
fn centered(x: &BigInt, q: &BigUint) -> BigInt {
    let q = BigInt::from(q.clone());
    let mut r = ((x % &q) + &q) % &q;
    if r > (&q >> 1u32) {
        r -= &q;
    }
    r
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

/// $\lfloor x/2^k \rceil$ with ties down: the floor $q$ of $x/2^k$ and the remainder
/// $x - q 2^k \in [0, 2^k)$, plus one if the remainder exceeds $2^{k-1}$.
fn round_oracle(x: &BigInt, k: u32) -> BigInt {
    if k == 0 {
        return x.clone();
    }
    let q = x >> k;
    let rem = x - (&q << k);
    assert!(rem.sign() != Sign::Minus && rem < (BigInt::one() << k));
    if rem > (BigInt::one() << (k - 1)) {
        q + 1
    } else {
        q
    }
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

/// A uniform element: uniform residues.
fn random_poly(ring: &Ring, rng: &mut ChaCha20Rng) -> Poly {
    let data = ring
        .primes()
        .flat_map(|p| (0..ring.degree()).map(move |_| p))
        .map(|p| rng.next_u64() % p)
        .collect();
    ring.from_residues(data).unwrap()
}

/// The edges of the centered range: $0, \pm 1, \pm (Q-1)/2, \pm ((Q-1)/2 - 1)$, $(Q+1)/2$ (which
/// is $-(Q-1)/2$), $\pm Q$, $Q \pm 1$ and $5Q + 3$.
fn edges(q: &BigUint) -> Vec<BigInt> {
    let q = BigInt::from(q.clone());
    let half = &q >> 1u32;
    vec![
        BigInt::zero(),
        BigInt::one(),
        -BigInt::one(),
        half.clone(),
        -half.clone(),
        &half - 1,
        1 - &half,
        &half + 1,
        q.clone(),
        -q.clone(),
        &q + 1,
        &q - 1,
        &q * 5 + 3,
    ]
}

/// A polynomial whose coefficients run through `values` (repeated) and then random ones.
fn poly_of(ring: &Ring, values: &[BigInt], rng: &mut ChaCha20Rng) -> (Poly, Vec<BigInt>) {
    let bits = ring.modulus().bits() as usize + 8;
    let coefficients: Vec<BigInt> = (0..ring.degree())
        .map(|t| {
            values
                .get(t)
                .cloned()
                .unwrap_or_else(|| random_bigint(rng, bits))
        })
        .collect();
    (ring.from_bigint(&coefficients).unwrap(), coefficients)
}

#[test]
fn generated_primes_are_the_largest_ntt_primes() {
    for d in [64usize, 1024, 4096] {
        for bits in [30u32, 40, 50, 62] {
            let primes = ntt_primes(d, bits, 4, &[]).unwrap();
            assert!(primes.windows(2).all(|w| w[0] > w[1]));
            // A scan from 2^bits down: the primes = 1 mod 2d met are exactly these.
            let step = 2 * d as u64;
            let mut m = ((1u64 << bits) - 2) / step;
            let mut found = Vec::new();
            while found.len() < 4 {
                let p = 1 + m * step;
                if word::is_prime(p) {
                    found.push(p);
                }
                m -= 1;
            }
            assert_eq!(primes, found, "d = {d}, bits = {bits}");
            assert!(primes.iter().all(|p| *p < 1 << bits && p % step == 1));
            // Leaving some out gives the next ones.
            let rest = ntt_primes(d, bits, 2, &primes[..2]).unwrap();
            assert_eq!(rest, primes[2..]);
        }
    }
    // kafes-math's table is the nine largest primes = 1 mod 2^13 below 2^62.
    let table: Vec<u64> = NTT_PRIMES.iter().map(|(p, _)| *p).collect();
    assert_eq!(ntt_primes(4096, 62, 9, &[]).unwrap(), table);
    // Refused: more than 62 bits, a degree out of range, too few primes.
    assert!(matches!(
        ntt_primes(64, 63, 1, &[]),
        Err(Error::Parameter(_))
    ));
    assert!(matches!(
        ntt_primes(32, 40, 1, &[]),
        Err(Error::Parameter(_))
    ));
    assert!(matches!(
        ntt_primes(64, 8, 1, &[]),
        Err(Error::Parameter(_))
    ));
}

#[test]
fn roots_have_order_2d() {
    for ring in rings() {
        let d = ring.degree() as u64;
        for p in ring.primes() {
            let psi = root_of_unity(p, ring.degree());
            assert_eq!(word::pow_mod(psi, d, p), p - 1);
            assert_eq!(word::pow_mod(psi, 2 * d, p), 1);
        }
    }
}

#[test]
fn bad_bases_are_rejected() {
    let parameter = |r: Result<Ring>| matches!(r, Err(Error::Parameter(_)));
    let table: Vec<u64> = NTT_PRIMES.iter().map(|(p, _)| *p).collect();
    assert!(parameter(Ring::new(32, &table[..2])));
    assert!(parameter(Ring::new(8192, &table[..2])));
    assert!(parameter(Ring::new(96, &table[..2])));
    assert!(parameter(Ring::new(64, &[])));
    assert!(parameter(Ring::new(64, &table[..9])));
    assert!(parameter(Ring::from_table(64, 9)));
    assert!(parameter(Ring::from_table(64, 0)));
    assert!(parameter(Ring::new(64, &[table[0], table[1], table[0]])));
    // 129 = 3 43 is 1 mod 128 but composite, 2^61 - 1 is prime but not 1 mod 128, and the
    // last is a prime = 1 mod 128 above 2^62.
    assert!(parameter(Ring::new(64, &[129])));
    assert!(parameter(Ring::new(64, &[(1 << 61) - 1])));
    let above = (0..)
        .map(|m| (1u64 << 62) + 1 + 128 * m)
        .find(|p| word::is_prime(*p))
        .unwrap();
    assert!(parameter(Ring::new(64, &[above])));
    // A prime = 1 mod 128 that is not 1 mod 8192 serves d = 64 and not d = 4096.
    let small = ntt_primes(64, 40, 16, &[])
        .unwrap()
        .into_iter()
        .find(|p| p % 8192 != 1)
        .unwrap();
    assert!(Ring::new(64, &[small]).is_ok());
    assert!(parameter(Ring::new(4096, &[small])));
}

#[test]
fn lifts_are_centered_representatives() {
    let mut rng = ChaCha20Rng::seed_from_u64(20);
    for ring in rings() {
        let q = ring.modulus();
        assert_eq!(
            q,
            &ring.primes().fold(BigUint::one(), |acc, p| acc * p),
            "Q is the product of the primes"
        );
        let (a, values) = poly_of(ring, &edges(q), &mut rng);
        let lifted = ring.lift(&a);
        for (t, (x, v)) in lifted.iter().zip(&values).enumerate() {
            assert_eq!(x, &centered(v, q), "coefficient {t}");
            assert_eq!(&ring.lift_coeff(&a, t), x);
        }
        // Values in the range are their own representatives.
        let half = BigInt::from(q >> 1u32);
        assert!(lifted.iter().all(|x| x <= &half && x >= &-&half));
        assert_eq!(ring.from_bigint(&lifted).unwrap(), a);
        assert_eq!(ring.lift(&ring.zero()), vec![BigInt::zero(); ring.degree()]);
    }
}

#[test]
fn conversions_from_integers_agree() {
    let mut rng = ChaCha20Rng::seed_from_u64(21);
    for ring in rings() {
        let d = ring.degree();
        let mut small: Vec<i64> = (0..d).map(|_| rng.next_u64() as i64).collect();
        small[0] = i64::MIN;
        small[1] = i64::MAX;
        let big = |v: &[i64]| v.iter().map(|x| BigInt::from(*x)).collect::<Vec<_>>();
        assert_eq!(
            ring.from_i64(&small).unwrap(),
            ring.from_bigint(&big(&small)).unwrap()
        );
        let mut wide: Vec<i128> = (0..d)
            .map(|_| ((u128::from(rng.next_u64()) << 64) | u128::from(rng.next_u64())) as i128)
            .collect();
        wide[0] = i128::MIN;
        wide[1] = i128::MAX;
        let wide_big: Vec<BigInt> = wide.iter().map(|x| BigInt::from(*x)).collect();
        assert_eq!(
            ring.from_i128(&wide).unwrap(),
            ring.from_bigint(&wide_big).unwrap()
        );
        let unsigned: Vec<u64> = (0..d).map(|_| rng.next_u64()).collect();
        let unsigned_big: Vec<BigInt> = unsigned.iter().map(|x| BigInt::from(*x)).collect();
        assert_eq!(
            ring.from_u64(&unsigned).unwrap(),
            ring.from_bigint(&unsigned_big).unwrap()
        );
        // Shapes and ranges.
        assert!(matches!(ring.from_i64(&small[1..]), Err(Error::Shape(_))));
        assert!(matches!(ring.from_bigint(&[]), Err(Error::Shape(_))));
        let mut residues = ring.zero().residues().to_vec();
        residues.pop();
        assert!(matches!(ring.from_residues(residues), Err(Error::Shape(_))));
        let mut residues = ring.zero().residues().to_vec();
        let last = residues.len() - 1;
        residues[last] = ring.primes().last().unwrap();
        assert!(matches!(
            ring.from_residues(residues.clone()),
            Err(Error::Range(_))
        ));
        assert!(matches!(
            ring.eval_from_residues(residues),
            Err(Error::Range(_))
        ));
    }
}

#[test]
fn additive_operations_match_big_integers() {
    let mut rng = ChaCha20Rng::seed_from_u64(22);
    for ring in rings() {
        let q = ring.modulus();
        let (a, va) = poly_of(ring, &edges(q), &mut rng);
        let b = random_poly(ring, &mut rng);
        let vb = ring.lift(&b);
        let check = |x: &Poly, f: &dyn Fn(&BigInt, &BigInt) -> BigInt| {
            let expected: Vec<BigInt> = va
                .iter()
                .zip(&vb)
                .map(|(s, t)| centered(&f(s, t), q))
                .collect();
            assert_eq!(ring.lift(x), expected);
        };
        check(&ring.add(&a, &b), &|s, t| s + t);
        check(&ring.sub(&a, &b), &|s, t| s - t);
        check(&ring.neg(&a), &|s, _| -s);
        for c in [
            0i128,
            1,
            -1,
            1 << 62,
            i128::MIN,
            i128::MAX,
            rng.next_u64() as i128,
        ] {
            check(&ring.scale(&a, c), &|s, _| s * c);
        }
        // The same on evaluations, which are linear.
        let (ea, eb) = (ring.ntt(&a), ring.ntt(&b));
        assert_eq!(ring.intt(&ring.add(&ea, &eb)), ring.add(&a, &b));
        assert_eq!(ring.intt(&ring.sub(&ea, &eb)), ring.sub(&a, &b));
        assert_eq!(ring.intt(&ring.neg(&ea)), ring.neg(&a));
        assert_eq!(ring.intt(&ring.scale(&ea, -3)), ring.scale(&a, -3));
    }
}

#[test]
fn products_match_the_schoolbook_product() {
    let mut rng = ChaCha20Rng::seed_from_u64(23);
    for ring in small_rings() {
        let q = ring.modulus();
        let (a, _) = poly_of(ring, &edges(q), &mut rng);
        let b = random_poly(ring, &mut rng);
        let expected: Vec<BigInt> = negacyclic(&ring.lift(&a), &ring.lift(&b))
            .iter()
            .map(|x| centered(x, q))
            .collect();
        let product = ring.mul(&a, &b);
        assert_eq!(ring.lift(&product), expected);
        assert_eq!(ring.intt(&ring.ntt(&a)), a);
        let (ea, eb) = (ring.ntt(&a), ring.ntt(&b));
        assert_eq!(ring.mul_eval(&ea, &eb), ring.ntt(&product));
        assert_eq!(
            ring.mul_prepared(&ring.prepare(&a), &eb),
            ring.ntt(&product)
        );
        assert_eq!(
            ring.mul_prepared(&ring.prepare_eval(&ea), &eb),
            ring.ntt(&product)
        );
        assert_eq!(ring.mul(&b, &a), product);
        // The largest coefficients: +-(Q-1)/2 alternating, times themselves.
        let half = BigInt::from(q >> 1u32);
        let extreme: Vec<BigInt> = (0..ring.degree())
            .map(|t| {
                if t % 3 == 0 {
                    -half.clone()
                } else {
                    half.clone()
                }
            })
            .collect();
        let pe = ring.from_bigint(&extreme).unwrap();
        let expected: Vec<BigInt> = negacyclic(&extreme, &extreme)
            .iter()
            .map(|x| centered(x, q))
            .collect();
        assert_eq!(ring.lift(&ring.mul(&pe, &pe)), expected);
        // Inner products.
        let xs: Vec<Poly> = (0..3).map(|_| random_poly(ring, &mut rng)).collect();
        let ys: Vec<Poly> = (0..3).map(|_| random_poly(ring, &mut rng)).collect();
        let sum = xs
            .iter()
            .zip(&ys)
            .fold(ring.zero(), |acc, (x, y)| ring.add(&acc, &ring.mul(x, y)));
        assert_eq!(ring.inner(&xs, &ys).unwrap(), sum);
        assert!(matches!(ring.inner(&xs, &ys[..2]), Err(Error::Shape(_))));
        // The unit and X^d = -1.
        let mut one = vec![0i64; ring.degree()];
        one[0] = 1;
        assert_eq!(ring.mul(&a, &ring.from_i64(&one).unwrap()), a);
        let mut top = vec![0i64; ring.degree()];
        top[ring.degree() - 1] = 1;
        let mut x = vec![0i64; ring.degree()];
        x[1] = 1;
        let mut minus_one = vec![0i64; ring.degree()];
        minus_one[0] = -1;
        assert_eq!(
            ring.mul(&ring.from_i64(&top).unwrap(), &ring.from_i64(&x).unwrap()),
            ring.from_i64(&minus_one).unwrap()
        );
    }
}

#[test]
fn large_degree_products_match_the_schoolbook_product() {
    // One product at d = 1024 and one at d = 4096, on small coefficients so that the oracle
    // stays fast.
    let mut rng = ChaCha20Rng::seed_from_u64(24);
    for ring in rings().iter().filter(|r| r.degree() >= 1024).take(2) {
        let d = ring.degree();
        let a: Vec<i64> = (0..d)
            .map(|_| (rng.next_u64() % 2001) as i64 - 1000)
            .collect();
        let b: Vec<i64> = (0..d).map(|_| (rng.next_u64() >> 1) as i64).collect();
        let big = |v: &[i64]| v.iter().map(|x| BigInt::from(*x)).collect::<Vec<_>>();
        let expected = negacyclic(&big(&a), &big(&b));
        let product = ring.mul(&ring.from_i64(&a).unwrap(), &ring.from_i64(&b).unwrap());
        let q = ring.modulus();
        assert_eq!(
            ring.lift(&product),
            expected.iter().map(|x| centered(x, q)).collect::<Vec<_>>()
        );
    }
}

#[test]
fn matrix_products_match_the_schoolbook_product() {
    let mut rng = ChaCha20Rng::seed_from_u64(25);
    for ring in small_rings() {
        let (rows, cols) = (3, 4);
        let entries: Vec<Poly> = (0..rows * cols)
            .map(|_| random_poly(ring, &mut rng))
            .collect();
        let v: Vec<Poly> = (0..cols).map(|_| random_poly(ring, &mut rng)).collect();
        let m = ring.prepare_matrix(rows, cols, &entries).unwrap();
        assert_eq!((m.rows(), m.cols()), (rows, cols));
        let product = ring.mat_vec(&m, &v).unwrap();
        assert_eq!(product.len(), rows);
        for (i, row) in product.iter().enumerate() {
            let expected = (0..cols).fold(ring.zero(), |acc, j| {
                ring.add(&acc, &ring.mul(&entries[i * cols + j], &v[j]))
            });
            assert_eq!(row, &expected);
        }
        // From evaluations, as matrices sampled as evaluations are prepared.
        let evals: Vec<Eval> = entries.iter().map(|a| ring.ntt(a)).collect();
        let m_eval = ring.prepare_matrix_eval(rows, cols, &evals).unwrap();
        assert_eq!(ring.mat_vec(&m_eval, &v).unwrap(), product);
        // The schoolbook product of one row, in big integers.
        let q = ring.modulus();
        let mut expected = vec![BigInt::zero(); ring.degree()];
        for j in 0..cols {
            for (e, x) in expected
                .iter_mut()
                .zip(negacyclic(&ring.lift(&entries[j]), &ring.lift(&v[j])))
            {
                *e += x;
            }
        }
        let expected: Vec<BigInt> = expected.iter().map(|x| centered(x, q)).collect();
        assert_eq!(ring.lift(&product[0]), expected);
        // A matrix without columns maps to zeros, one without rows to nothing.
        let no_columns = ring.prepare_matrix(2, 0, &[]).unwrap();
        assert_eq!(
            ring.mat_vec(&no_columns, &[]).unwrap(),
            vec![ring.zero(); 2]
        );
        let no_rows = ring.prepare_matrix(0, cols, &[]).unwrap();
        assert!(ring.mat_vec(&no_rows, &v).unwrap().is_empty());
        // Shapes.
        assert!(matches!(ring.mat_vec(&m, &v[1..]), Err(Error::Shape(_))));
        assert!(matches!(
            ring.prepare_matrix(rows, cols, &entries[1..]),
            Err(Error::Shape(_))
        ));
        assert!(matches!(
            ring.prepare_matrix_eval(rows, cols + 1, &evals),
            Err(Error::Shape(_))
        ));
    }
}

#[test]
fn sparse_products_match_dense_products() {
    let mut rng = ChaCha20Rng::seed_from_u64(26);
    for ring in rings() {
        let d = ring.degree();
        let a = random_poly(ring, &mut rng);
        for weight in [0usize, 1, 35, 60] {
            let mut terms: Vec<(usize, i8)> = (0..weight)
                .map(|_| {
                    let t = (rng.next_u64() % d as u64) as usize;
                    (t, if rng.next_u64() & 1 == 1 { -1 } else { 1 })
                })
                .collect();
            terms.push((0, -1));
            terms.push((d - 1, 1));
            let mut dense = vec![0i64; d];
            for (t, s) in &terms {
                dense[*t] += i64::from(*s);
            }
            assert_eq!(
                ring.mul_sparse(&a, &terms).unwrap(),
                ring.mul(&a, &ring.from_i64(&dense).unwrap())
            );
        }
        assert!(matches!(
            ring.mul_sparse(&a, &[(d, 1)]),
            Err(Error::Shape(_))
        ));
        assert!(matches!(
            ring.mul_sparse(&a, &[(0, 0)]),
            Err(Error::Shape(_))
        ));
        assert_eq!(ring.mul_sparse(&a, &[]).unwrap(), ring.zero());
    }
}

#[test]
fn sampled_challenges_convert_to_terms() {
    // Challenges of weight 35 from kafes-sampling's sampler, given densely, as terms.
    let mut rng = ChaCha20Rng::seed_from_u64(31);
    for ring in rings() {
        let d = ring.degree();
        let a = random_poly(ring, &mut rng);
        let dense = kafes_sampling::l1ball::sample_sparse(&mut rng, d, 35).unwrap();
        let terms = sparse_terms(&dense).unwrap();
        assert_eq!(terms.len(), 35);
        assert!(terms.windows(2).all(|w| w[0].0 < w[1].0));
        assert_eq!(
            ring.mul_sparse(&a, &terms).unwrap(),
            ring.mul(&a, &ring.from_i64(&dense).unwrap())
        );
    }
    assert_eq!(sparse_terms(&[0, -1, 0, 1]).unwrap(), vec![(1, -1), (3, 1)]);
    assert!(sparse_terms(&[]).unwrap().is_empty());
    assert!(matches!(sparse_terms(&[0, 2]), Err(Error::Shape(_))));
    assert!(matches!(sparse_terms(&[i64::MIN]), Err(Error::Shape(_))));
}

#[test]
fn norms_match_sums_of_squares() {
    let mut rng = ChaCha20Rng::seed_from_u64(27);
    for ring in rings() {
        let q = ring.modulus();
        let squares = |a: &Poly| -> BigUint {
            ring.lift(a)
                .iter()
                .map(|x| x.magnitude() * x.magnitude())
                .sum()
        };
        let (a, _) = poly_of(ring, &edges(q), &mut rng);
        assert_eq!(ring.norm2_sq(&a), squares(&a));
        let xs: Vec<Poly> = (0..3).map(|_| random_poly(ring, &mut rng)).collect();
        let total: BigUint = xs.iter().map(squares).sum();
        assert_eq!(ring.norm2_sq_all(&xs), total);
        assert_eq!(ring.norm2_sq(&ring.zero()), BigUint::zero());
        // Every coefficient at +-(Q-1)/2, the largest magnitude.
        let half = BigInt::from(q >> 1u32);
        let extreme: Vec<BigInt> = (0..ring.degree())
            .map(|t| {
                if t % 2 == 0 {
                    half.clone()
                } else {
                    -half.clone()
                }
            })
            .collect();
        let extreme = ring.from_bigint(&extreme).unwrap();
        assert_eq!(
            ring.norm2_sq(&extreme),
            (q >> 1u32) * (q >> 1u32) * ring.degree()
        );
        // Small values: 0, 1, -1, 2, ...
        let small: Vec<i64> = (0..ring.degree() as i64).map(|t| t - 3).collect();
        let expected: i128 = small.iter().map(|x| i128::from(*x) * i128::from(*x)).sum();
        assert_eq!(
            ring.norm2_sq(&ring.from_i64(&small).unwrap()),
            BigUint::from(expected as u128)
        );
    }
}

#[test]
fn rounding_matches_big_integers() {
    let mut rng = ChaCha20Rng::seed_from_u64(28);
    for (s, source) in rings().iter().enumerate() {
        let d = source.degree();
        // Targets: the same ring, a ring of other primes of the same degree, and one that shares
        // the first prime of the source.
        let own: Vec<u64> = source.primes().collect();
        let others = Ring::new(d, &ntt_primes(d, 45, 2, &own).unwrap()).unwrap();
        let mut mixed_primes = vec![own[0]];
        mixed_primes.extend(ntt_primes(d, 61, 2, &own).unwrap());
        let mixed = Ring::new(d, &mixed_primes).unwrap();
        let q = source.modulus();
        let half = BigInt::from(q >> 1u32);
        for k in [0u32, 1, 2, 13, 31, 40, 49, 62, 63] {
            // Ties x = m 2^k + 2^(k-1) for random m and for m = 0, -1, the edges of the range,
            // then random values.
            let mut values = edges(q);
            if k > 0 {
                let tie = BigInt::one() << (k - 1);
                values.push(tie.clone());
                values.push(-tie.clone());
                let span = (q.bits() as usize).saturating_sub(k as usize);
                for _ in 0..8 {
                    let m = random_bigint(&mut rng, span);
                    let x = (m << k) + &tie;
                    if x <= half && x >= -&half {
                        values.push(x);
                    }
                }
            }
            let (a, _) = poly_of(source, &values, &mut rng);
            let lifted = source.lift(&a);
            let expected: Vec<BigInt> = lifted.iter().map(|x| round_oracle(x, k)).collect();
            for target in [source, &others, &mixed] {
                let rounded = source.round_pow2(&a, k, target).unwrap();
                assert_eq!(
                    rounded,
                    target.from_bigint(&expected).unwrap(),
                    "ring {s}, k = {k}"
                );
            }
            // In the same basis the result is its own representative: it lifts to the rounding.
            if k > 0 {
                assert_eq!(
                    source.lift(&source.round_pow2(&a, k, source).unwrap()),
                    expected
                );
            }
        }
        assert!(matches!(
            source.round_pow2(&source.zero(), 64, source),
            Err(Error::Parameter(_))
        ));
        let other_degree = Ring::from_table(if d == 64 { 128 } else { 64 }, 1).unwrap();
        assert!(matches!(
            source.round_pow2(&source.zero(), 3, &other_degree),
            Err(Error::Shape(_))
        ));
    }
}

#[test]
fn rounding_ties_go_down() {
    // x = 2^(k-1) rounds to 0, x = -2^(k-1) to -1, x = 3 2^(k-1) to 1 and x = 2^(k-1) + 1 to 1.
    let ring = Ring::from_table(64, 2).unwrap();
    for k in [1u32, 5, 40, 63] {
        let h = 1i128 << (k - 1);
        let values = [h, -h, 3 * h, h + 1, -h - 1, 0];
        let mut coefficients = vec![0i128; 64];
        coefficients[..values.len()].copy_from_slice(&values);
        let a = ring.from_i128(&coefficients).unwrap();
        let rounded = ring.lift(&ring.round_pow2(&a, k, &ring).unwrap());
        let expected = [0i64, -1, 1, 1, -1, 0];
        for (r, e) in rounded.iter().zip(expected) {
            assert_eq!(r, &BigInt::from(e), "k = {k}");
        }
    }
}

#[test]
fn conversion_writes_the_lift_in_another_basis() {
    let mut rng = ChaCha20Rng::seed_from_u64(29);
    for source in rings() {
        let d = source.degree();
        let own: Vec<u64> = source.primes().collect();
        let target = Ring::new(d, &ntt_primes(d, 55, 3, &own).unwrap()).unwrap();
        let (a, _) = poly_of(source, &edges(source.modulus()), &mut rng);
        assert_eq!(
            source.convert(&a, &target).unwrap(),
            target.from_bigint(&source.lift(&a)).unwrap()
        );
        assert_eq!(source.convert(&a, source).unwrap(), a);
    }
}

#[test]
fn exact_products_match_the_schoolbook_product() {
    let mut rng = ChaCha20Rng::seed_from_u64(30);
    for d in [64usize, 256] {
        for (bits_a, bits_b) in [(30usize, 30usize), (100, 60), (200, 200), (240, 240)] {
            let a: Vec<BigInt> = (0..d).map(|_| random_bigint(&mut rng, bits_a)).collect();
            let b: Vec<BigInt> = (0..d).map(|_| random_bigint(&mut rng, bits_b)).collect();
            // Every coefficient of the product is at most d 2^bits_a 2^bits_b.
            let bound = BigUint::from(d) << (bits_a + bits_b);
            let expected = negacyclic(&a, &b);
            let ring = Ring::covering(d, &bound).unwrap();
            assert!(ring.covers(&bound));
            // The fewest primes: one fewer does not cover the bound.
            if ring.len() > 1 {
                let smaller = Ring::from_table(d, ring.len() - 1).unwrap();
                assert!(!smaller.covers(&bound));
            }
            let product = ring
                .exact_mul(
                    &ring.from_bigint(&a).unwrap(),
                    &ring.from_bigint(&b).unwrap(),
                    &bound,
                )
                .unwrap();
            assert_eq!(product, expected, "d = {d}, bits {bits_a} and {bits_b}");
            assert_eq!(exact_product(d, &a, &b, &bound).unwrap(), expected);
            // Inner products of three pairs.
            let xs: Vec<Vec<BigInt>> = (0..3)
                .map(|_| (0..d).map(|_| random_bigint(&mut rng, bits_a)).collect())
                .collect();
            let ys: Vec<Vec<BigInt>> = (0..3)
                .map(|_| (0..d).map(|_| random_bigint(&mut rng, bits_b)).collect())
                .collect();
            let bound3 = &bound * 3u32;
            let ring = Ring::covering(d, &bound3).unwrap();
            let px: Vec<Poly> = xs.iter().map(|x| ring.from_bigint(x).unwrap()).collect();
            let py: Vec<Poly> = ys.iter().map(|y| ring.from_bigint(y).unwrap()).collect();
            let mut expected = vec![BigInt::zero(); d];
            for (x, y) in xs.iter().zip(&ys) {
                for (e, z) in expected.iter_mut().zip(negacyclic(x, y)) {
                    *e += z;
                }
            }
            assert_eq!(ring.exact_inner(&px, &py, &bound3).unwrap(), expected);
        }
    }
}

#[test]
fn exact_products_at_the_edge_of_the_bound() {
    let ring = Ring::from_table(64, 2).unwrap();
    let q = ring.modulus();
    let half = q >> 1u32;
    // (Q - 1)/2 is covered: Q > Q - 1. The product of (Q-1)/2 by -1 is exact.
    let mut a = vec![BigInt::zero(); 64];
    a[5] = BigInt::from(half.clone());
    let mut minus_one = vec![BigInt::zero(); 64];
    minus_one[0] = -BigInt::one();
    let (pa, pm) = (
        ring.from_bigint(&a).unwrap(),
        ring.from_bigint(&minus_one).unwrap(),
    );
    let product = ring.exact_mul(&pa, &pm, &half).unwrap();
    assert_eq!(product[5], -BigInt::from(half.clone()));
    // (Q + 1)/2 is not: Q = 2 (Q+1)/2 - 1.
    let above = &half + 1u32;
    assert!(!ring.covers(&above));
    assert!(matches!(
        ring.exact_mul(&pa, &pm, &above),
        Err(Error::Parameter(_))
    ));
    assert!(matches!(
        ring.exact_inner(&[pa], &[pm], &above),
        Err(Error::Parameter(_))
    ));
    // Eight table primes cover less than 2^495, so a bound of 2^495 has no basis.
    assert!(matches!(
        Ring::covering(64, &(BigUint::one() << 495u32)),
        Err(Error::Parameter(_))
    ));
    assert!(Ring::covering(64, &(BigUint::one() << 400u32)).is_ok());
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(256))]

    /// Any integers convert and lift to their centered representatives.
    #[test]
    fn integers_lift_to_their_representatives(which in 0usize..13, seed in any::<u64>(), bits in 1usize..600) {
        let ring = &rings()[which];
        let mut rng = ChaCha20Rng::seed_from_u64(seed);
        let values: Vec<BigInt> = (0..ring.degree()).map(|_| random_bigint(&mut rng, bits)).collect();
        let a = ring.from_bigint(&values).unwrap();
        let q = ring.modulus();
        let lifted = ring.lift(&a);
        for (x, v) in lifted.iter().zip(&values) {
            prop_assert_eq!(x, &centered(v, q));
        }
        prop_assert_eq!(ring.from_bigint(&lifted).unwrap(), a);
    }
}

/// The three sums of `split_sums` give the sums of products in 128 bits, for every choice of
/// vector instructions, at the largest residues below $2^{54}$ and the most pairs of one call
/// (where the middle sum comes closest to $2^{64}$), and at random ones.
#[test]
fn split_sums_are_the_sums_of_products_for_every_kernel() {
    let mut rng = ChaCha20Rng::seed_from_u64(31);
    let top = (1u64 << SPLIT_BITS) - 1;
    for d in [1usize, 7, 16, 23, 64, 512] {
        for count in [1usize, 2, 69, SPLIT_TERMS] {
            for round in 0..3 {
                let entry = |rng: &mut ChaCha20Rng| -> Vec<u64> {
                    (0..d)
                        .map(|_| match round {
                            0 => top,
                            1 => rng.next_u64() >> 10,
                            _ => [0, 1, top, top - 1, 1 << 27, (1 << 27) - 1]
                                [rng.next_u64() as usize % 6],
                        })
                        .collect()
                };
                let xs: Vec<Vec<u64>> = (0..count).map(|_| entry(&mut rng)).collect();
                let ys: Vec<Vec<u64>> = (0..count).map(|_| entry(&mut rng)).collect();
                let pairs: Vec<(&[u64], &[u64])> = xs
                    .iter()
                    .zip(&ys)
                    .map(|(x, y)| (x.as_slice(), y.as_slice()))
                    .collect();
                let expected: Vec<u128> = (0..d)
                    .map(|t| {
                        xs.iter()
                            .zip(&ys)
                            .map(|(x, y)| u128::from(x[t]) * u128::from(y[t]))
                            .sum()
                    })
                    .collect();
                for kernels in kafes_simd::vectorize_choices() {
                    let mut acc = Scratch::new(d);
                    let (low, middle, high) = split_sums_with(kernels, &pairs, &mut acc);
                    for t in 0..d {
                        let sum = (u128::from(high[t]) << (2 * HALF_BITS))
                            + (u128::from(middle[t]) << HALF_BITS)
                            + u128::from(low[t]);
                        assert_eq!(sum, expected[t], "d {d}, {count} pairs, round {round}");
                    }
                }
            }
        }
    }
}

/// The two sums of `ifma_sums` give the sums of products in 128 bits wherever the processor has
/// AVX-512 IFMA, at the largest residues below $2^{52}$ and the most pairs of one call, and at
/// random ones. Elsewhere it does not run, and `sum_products` takes the other kernels.
#[test]
fn ifma_sums_are_the_sums_of_products() {
    let mut rng = ChaCha20Rng::seed_from_u64(33);
    let top = (1u64 << IFMA_BITS) - 1;
    let mut ran = false;
    for d in [8usize, 32, 40, 64, 512] {
        for count in [1usize, 2, 69, IFMA_TERMS] {
            for round in 0..3 {
                let entry = |rng: &mut ChaCha20Rng| -> Vec<u64> {
                    (0..d)
                        .map(|_| match round {
                            0 => top,
                            1 => rng.next_u64() >> 12,
                            _ => [0, 1, top, top - 1, 1 << 51][rng.next_u64() as usize % 5],
                        })
                        .collect()
                };
                let xs: Vec<Vec<u64>> = (0..count).map(|_| entry(&mut rng)).collect();
                let ys: Vec<Vec<u64>> = (0..count).map(|_| entry(&mut rng)).collect();
                let pairs: Vec<(&[u64], &[u64])> = xs
                    .iter()
                    .zip(&ys)
                    .map(|(x, y)| (x.as_slice(), y.as_slice()))
                    .collect();
                let expected: Vec<u128> = (0..d)
                    .map(|t| {
                        xs.iter()
                            .zip(&ys)
                            .map(|(x, y)| u128::from(x[t]) * u128::from(y[t]))
                            .sum()
                    })
                    .collect();
                let mut acc = Scratch::new(d);
                if let Some((low, high)) = ifma_sums_with(kafes_simd::kernels(), &pairs, &mut acc) {
                    ran = true;
                    for t in 0..d {
                        let sum = (u128::from(high[t]) << IFMA_BITS) + u128::from(low[t]);
                        assert_eq!(sum, expected[t], "d {d}, {count} pairs, round {round}");
                    }
                }
            }
        }
    }
    // Where the process uses IFMA, the kernel ran.
    assert_eq!(
        ran,
        kafes_simd::kernels().ifma && std::env::var_os("KAFES_SCALAR").is_none()
    );
}
