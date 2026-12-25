//! The field against num-bigint arithmetic modulo $p$, at twelve fields of 128 to 1024 bits with
//! $k = 2$ to $32$: sums, differences, negations, products, powers and inverses at random
//! elements and at the edges ($0$, $1$, $2$, $b$, $(p \pm 1)/2$, $p - 2$, $p - 1$), the
//! conversions from words, signed words and big integers of any size and sign, the canonical
//! bytes (round trips, the rejection of other lengths and of values $\ge p$, by proptest on any
//! bytes), the uniform sampler against kafes-sampling's, and the rejection of every parameter the
//! constructors refuse, composite $p$ among them.

use super::*;
use num_bigint::BigInt;
use proptest::prelude::*;
use rand::SeedableRng;
use rand_chacha::ChaCha20Rng;
use std::sync::OnceLock;

/// The fields of the tests, $p = b^k + 1$, each proven prime by SageMath 10.10's `is_prime`
/// (which proves primality), with the factorization of $b$ that Sage gives:
pub(crate) const FIELDS: [(u64, u32); 12] = [
    // 128 bits, the reference implementation's example field, b = 2^5 7 269.
    (60256, 8),
    // 128 bits, k = 4, b = 2^2 3 17 467 45083.
    (4294967244, 4),
    // 128 bits, k = 2, b near 2^64, b = 2^3 7 47 8627903 812322689, which only rho splits.
    (18446744073709551544, 2),
    // 128 bits, k = 2, b = 2 2761795051 2827344217, which only rho splits.
    (15617090531968140134, 2),
    // 131 bits, k = 4, b = 2 50111 63473.
    (6361391006, 4),
    // 220 bits, b = 2^4 7 1554103.
    (174059536, 8),
    // 240 bits, k = 16, b = 2^3 3929.
    (31432, 16),
    // 255 bits, the reference implementation's Jindo field, b = 2^6 17 1549 2143.
    (3611623616, 8),
    // 256 bits, b = 2^2 2969 361651.
    (4294967276, 8),
    // 440 bits, k = 16, b = 2^2 45441287.
    (181765148, 16),
    // 512 bits, k = 16, b = 2 79 967 28111.
    (4294967246, 16),
    // 1024 bits, k = 32, b = 2 167 12859183.
    (4294967122, 32),
];

/// The fields of [`FIELDS`], made once per test binary.
pub(crate) fn fields() -> &'static [Zp] {
    static FIELDS_BUILT: OnceLock<Vec<Zp>> = OnceLock::new();
    FIELDS_BUILT.get_or_init(|| {
        FIELDS
            .iter()
            .map(|(b, k)| Zp::new(*b, *k).expect("a proven prime"))
            .collect()
    })
}

/// A random element and its value, from the field's sampler.
fn random(field: &Zp, rng: &mut ChaCha20Rng) -> (Fp, BigUint) {
    let a = field.random(rng).unwrap();
    let v = field.to_biguint(&a);
    (a, v)
}

/// The edge values: $0, 1, 2, b, (p-1)/2, (p+1)/2, p-2, p-1$.
pub(crate) fn edges(field: &Zp) -> Vec<BigUint> {
    let p = field.modulus();
    vec![
        BigUint::ZERO,
        BigUint::one(),
        BigUint::from(2u32),
        BigUint::from(field.base()),
        (p - 1u32) >> 1,
        (p + 1u32) >> 1,
        p - 2u32,
        p - 1u32,
    ]
}

/// Random elements and the edges, with their values.
fn samples(field: &Zp, rng: &mut ChaCha20Rng, count: usize) -> Vec<(Fp, BigUint)> {
    let mut out: Vec<(Fp, BigUint)> = edges(field)
        .into_iter()
        .map(|v| (field.from_biguint(&v).unwrap(), v))
        .collect();
    out.extend((0..count).map(|_| random(field, rng)));
    out
}

#[test]
fn fields_have_their_sizes() {
    let bits = [128, 128, 128, 128, 131, 220, 240, 255, 256, 440, 512, 1024];
    for ((field, (b, k)), bits) in fields().iter().zip(FIELDS).zip(bits) {
        let p = BigUint::from(b).pow(k) + 1u32;
        assert_eq!(field.modulus(), &p);
        assert_eq!((field.base(), field.digits()), (b, k));
        assert_eq!(field.bits(), bits);
        assert_eq!(field.byte_len(), bits.div_ceil(8) as usize);
        assert_eq!(field.limbs(), bits.div_ceil(64) as usize);
        assert_eq!(field.to_biguint(&field.base_elem()), BigUint::from(b));
        // None of these b is a square, so the largest k is the given one.
        let again = Zp::from_modulus(&p).unwrap();
        assert_eq!((again.base(), again.digits()), (b, k));
    }
}

#[test]
fn from_modulus_takes_the_largest_k() {
    // p - 1 = 60256^8 = (60256^2)^4 = (60256^4)^2: given as a square, the largest k is 8.
    let p = BigUint::from(60256u32).pow(8) + 1u32;
    let field = Zp::new(60256 * 60256, 4).unwrap();
    assert_eq!(field.modulus(), &p);
    let field = Zp::from_modulus(&p).unwrap();
    assert_eq!((field.base(), field.digits()), (60256, 8));
}

#[test]
fn bad_parameters_are_rejected() {
    let parameter = |r: Result<Zp>| matches!(r, Err(Error::Parameter(_)));
    // b odd, zero or one, and k zero, with an odd factor or too large.
    assert!(parameter(Zp::new(3611623617, 8)));
    assert!(parameter(Zp::new(0, 8)));
    assert!(parameter(Zp::new(1, 8)));
    assert!(parameter(Zp::new(3611623616, 0)));
    assert!(parameter(Zp::new(1 << 63, 3)));
    assert!(parameter(Zp::new(2, 1025)));
    assert!(parameter(Zp::new(2, u32::MAX)));
    // Too small: 110 bits (a prime, the reference's buckler field) and 64 bits. Too large: 1280
    // bits.
    assert!(parameter(Zp::new(159613696, 4)));
    assert!(parameter(Zp::new(60256, 4)));
    assert!(parameter(Zp::new(1 << 40, 32)));
    // Composite: (2^32 - 2)^k + 1 for k = 8 and 16 (Sage).
    assert!(parameter(Zp::new(4294967294, 8)));
    assert!(parameter(Zp::new(4294967294, 16)));
    // from_modulus: too small, too large, p - 1 not a power of a word (2^130 + 2 is not a
    // square, so k = 1 and b = p - 1), an even p, a composite b^k + 1.
    assert!(parameter(Zp::from_modulus(&BigUint::from(u64::MAX))));
    assert!(parameter(Zp::from_modulus(&(BigUint::one() << 1024u32))));
    assert!(parameter(Zp::from_modulus(
        &((BigUint::one() << 130u32) + 3u32)
    )));
    assert!(parameter(Zp::from_modulus(&(BigUint::one() << 200u32))));
    assert!(parameter(Zp::from_modulus(
        &(BigUint::from(4294967294u64).pow(8) + 1u32)
    )));
}

#[test]
fn arithmetic_matches_big_integers() {
    let mut rng = ChaCha20Rng::seed_from_u64(1);
    for field in fields() {
        let p = field.modulus();
        let xs = samples(field, &mut rng, 24);
        for (a, va) in &xs {
            assert_eq!(field.to_biguint(&field.neg(a)), (p - va) % p);
            assert_eq!(field.is_zero(a), va.is_zero());
            for (b, vb) in &xs {
                assert_eq!(field.to_biguint(&field.add(a, b)), (va + vb) % p);
                assert_eq!(field.to_biguint(&field.sub(a, b)), (va + p - vb) % p);
                assert_eq!(field.to_biguint(&field.mul(a, b)), (va * vb) % p);
                assert_eq!(a == b, va == vb);
            }
        }
    }
}

/// [`Zp::combine`] and [`Zp::combine_i64`] against big integers, with the edges among the
/// elements and the extreme words among the factors, for every width of the fields: the sums
/// whose reductions carry the most.
#[test]
fn combinations_match_big_integers() {
    let mut rng = ChaCha20Rng::seed_from_u64(4);
    for field in fields() {
        let p = field.modulus();
        let xs = samples(field, &mut rng, 8);
        let len = xs.len();
        let words = [i64::MIN, i64::MAX, -1, 0, 1, i64::MIN + 1];
        for terms in [1usize, 2, 3, 5, 9, 17] {
            let c: Vec<&(Fp, BigUint)> = (0..terms).map(|j| &xs[(3 * j + 7) % len]).collect();
            let cs: Vec<Fp> = c.iter().map(|x| x.0).collect();
            let rows: Vec<Vec<Fp>> = (0..terms)
                .map(|j| (0..len).map(|u| xs[(u + j) % len].0).collect())
                .collect();
            let refs: Vec<&[Fp]> = rows.iter().map(Vec::as_slice).collect();
            let got = field.combine(&cs, &refs);
            let signed: Vec<Vec<i64>> = (0..terms)
                .map(|j| (0..len).map(|u| words[(u + 2 * j) % words.len()]).collect())
                .collect();
            let signed_refs: Vec<&[i64]> = signed.iter().map(Vec::as_slice).collect();
            let got_signed = field.combine_i64(&cs, &signed_refs);
            for u in 0..len {
                let want = (0..terms)
                    .fold(BigUint::ZERO, |acc, j| acc + &c[j].1 * &xs[(u + j) % len].1)
                    % p;
                assert_eq!(field.to_biguint(&got[u]), want, "{terms} terms, index {u}");
                let want_signed = (0..terms).fold(BigInt::ZERO, |acc, j| {
                    acc + BigInt::from(c[j].1.clone()) * BigInt::from(signed[j][u])
                });
                let p_signed = BigInt::from(p.clone());
                let want_signed = ((want_signed % &p_signed) + &p_signed) % &p_signed;
                assert_eq!(
                    BigInt::from(field.to_biguint(&got_signed[u])),
                    want_signed,
                    "{terms} terms of words, index {u}"
                );
            }
        }
    }
}

#[test]
fn powers_and_inverses_match_big_integers() {
    let mut rng = ChaCha20Rng::seed_from_u64(2);
    for field in fields() {
        let p = field.modulus();
        let one = BigUint::one();
        for (a, va) in samples(field, &mut rng, 6) {
            for e in [0u64, 1, 2, 3, 65537, u64::MAX] {
                assert_eq!(
                    field.to_biguint(&field.pow_u64(&a, e)),
                    va.modpow(&BigUint::from(e), p)
                );
            }
            let e = field.to_biguint(&field.random(&mut rng).unwrap()) * 3u32;
            assert_eq!(field.to_biguint(&field.pow(&a, &e)), va.modpow(&e, p));
            match field.inv(&a) {
                None => assert!(va.is_zero()),
                Some(inverse) => {
                    assert_eq!(field.mul(&a, &inverse), field.one());
                    assert_eq!((field.to_biguint(&inverse) * &va) % p, one);
                }
            }
        }
        // Fermat: a^(p-1) = 1 for a != 0.
        let a = field.random_nonzero(&mut rng).unwrap();
        assert_eq!(field.pow(&a, &(p - 1u32)), field.one());
    }
}

#[test]
fn conversions_match_big_integers() {
    let mut rng = ChaCha20Rng::seed_from_u64(3);
    for field in fields() {
        let p = BigInt::from(field.modulus().clone());
        let reduce = |v: BigInt| -> BigUint { ((v % &p + &p) % &p).magnitude().clone() };
        assert_eq!(field.from_u64(0), Fp::ZERO);
        assert_eq!(field.zero(), Fp::ZERO);
        assert_eq!(field.from_u64(1), field.one());
        for v in [0u64, 1, 2, field.base(), u64::MAX, rng.next_u64()] {
            assert_eq!(field.to_biguint(&field.from_u64(v)), BigUint::from(v));
            assert_eq!(field.to_biguint(&v.to_field(field)), BigUint::from(v));
        }
        for v in [0i64, 1, -1, i64::MAX, i64::MIN, rng.next_u64() as i64] {
            assert_eq!(
                field.to_biguint(&field.from_i64(v)),
                reduce(BigInt::from(v))
            );
            assert_eq!(
                field.to_biguint(&v.to_field(field)),
                reduce(BigInt::from(v))
            );
        }
        let wide = (u128::from(rng.next_u64()) << 64) | u128::from(rng.next_u64());
        for v in [0i128, 1, -1, i128::MAX, i128::MIN, wide as i128] {
            assert_eq!(
                field.to_biguint(&field.from_i128(v)),
                reduce(BigInt::from(v))
            );
            assert_eq!(
                field.to_biguint(&v.to_field(field)),
                reduce(BigInt::from(v))
            );
        }
        for v in [0u128, u128::MAX, wide] {
            assert_eq!(
                field.to_biguint(&field.from_u128(v)),
                reduce(BigInt::from(v))
            );
        }
        // Integers of any size and sign: multiples of p and their neighbours, and 3000-bit
        // values.
        let mut big: Vec<BigInt> = vec![
            p.clone(),
            -p.clone(),
            &p * 5u32 + 1u32,
            -(&p * 5u32) - 1u32,
            &p - 1u32,
            BigInt::from(1u32) - &p,
        ];
        for _ in 0..8 {
            let words: Vec<u32> = (0..94).map(|_| rng.next_u64() as u32).collect();
            let v = BigInt::from_biguint(Sign::Plus, BigUint::new(words));
            big.push(v.clone());
            big.push(-v);
        }
        for v in big {
            assert_eq!(
                field.to_biguint(&field.reduce_bigint(&v)),
                reduce(v.clone())
            );
            assert_eq!(field.to_biguint(&v.to_field(field)), reduce(v.clone()));
            if v.sign() != Sign::Minus {
                let u = v.magnitude();
                assert_eq!(
                    field.to_biguint(&field.reduce_biguint(u)),
                    reduce(v.clone())
                );
                assert_eq!(field.from_biguint(u).is_ok(), u < field.modulus());
            }
        }
        // Canonical limbs.
        for (a, va) in samples(field, &mut rng, 4) {
            let limbs = field.canonical(&a);
            assert_eq!(biguint_of(&limbs), va);
            assert!(limbs[field.limbs()..].iter().all(|l| *l == 0));
        }
    }
}

#[test]
fn bytes_round_trip_and_reject_noncanonical_values() {
    let mut rng = ChaCha20Rng::seed_from_u64(4);
    for field in fields() {
        let n = field.byte_len();
        for (a, va) in samples(field, &mut rng, 16) {
            let bytes = field.to_bytes(&a);
            assert_eq!(bytes.len(), n);
            assert_eq!(BigUint::from_bytes_le(&bytes), va);
            assert_eq!(field.from_bytes(&bytes).unwrap(), a);
        }
        let p = field.modulus();
        let le = |v: &BigUint| {
            let mut bytes = v.to_bytes_le();
            bytes.resize(n, 0);
            bytes
        };
        for v in [p.clone(), p + 1u32, (BigUint::one() << (8 * n)) - 1u32] {
            assert!(matches!(field.from_bytes(&le(&v)), Err(Error::Range(_))));
        }
        for len in [0, n - 1, n + 1] {
            assert!(matches!(
                field.from_bytes(&vec![0u8; len]),
                Err(Error::Shape(_))
            ));
        }
    }
}

#[test]
fn sampling_is_kafes_samplings_uniform_below_p() {
    for (i, field) in fields().iter().enumerate() {
        let seed = 100 + i as u64;
        let mut ours = ChaCha20Rng::seed_from_u64(seed);
        let mut theirs = ChaCha20Rng::seed_from_u64(seed);
        for _ in 0..32 {
            let a = field.random(&mut ours).unwrap();
            let v =
                kafes_sampling::uniform::uniform_below_big(&mut theirs, field.modulus()).unwrap();
            assert_eq!(field.to_biguint(&a), v);
            let a = field.random_nonzero(&mut ours).unwrap();
            let v =
                kafes_sampling::uniform::uniform_below_big(&mut theirs, &(field.modulus() - 1u32))
                    .unwrap();
            assert_eq!(field.to_biguint(&a), v + 1u32);
            assert!(!field.is_zero(&a));
        }
    }
}

#[test]
fn sampling_takes_kafes_samplings_prg() {
    // The protocol draws its field elements from a ShakePrg stream: the same stream gives the
    // same elements, below p.
    let field = &fields()[7];
    let draw = |index: u64| -> Vec<Fp> {
        let mut prg = kafes_sampling::ShakePrg::new(&[7; 32], b"kafes-jindo zp test", index);
        (0..64).map(|_| field.random(&mut prg).unwrap()).collect()
    };
    let (a, b, c) = (draw(0), draw(0), draw(1));
    assert_eq!(a, b);
    assert_ne!(a, c);
    assert!(a.iter().all(|x| field.to_biguint(x) < *field.modulus()));
}

#[test]
fn sampled_halves_are_balanced() {
    // A uniform element lies below (p - 1)/2 with probability 1/2 - 1/(2p): 4096 draws give
    // 2048 within 4 standard deviations (4 times 32), at every field.
    for (i, field) in fields().iter().enumerate() {
        let mut rng = ChaCha20Rng::seed_from_u64(5 + i as u64);
        let half = (field.modulus() - 1u32) >> 1;
        let low = (0..4096)
            .filter(|_| field.to_biguint(&field.random(&mut rng).unwrap()) < half)
            .count();
        assert!((2048 - 128..=2048 + 128).contains(&low), "{low}");
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(512))]

    /// Any bytes of the field's length: they decode exactly when their value is below $p$, and
    /// then encode back to the same bytes.
    #[test]
    fn any_bytes_decode_iff_canonical(which in 0usize..12, seed in any::<u64>(), top in any::<u8>()) {
        let field = &fields()[which];
        let mut rng = ChaCha20Rng::seed_from_u64(seed);
        let mut bytes: Vec<u8> = (0..field.byte_len()).map(|_| rng.next_u64() as u8).collect();
        // The top byte is often decisive: draw it on its own.
        *bytes.last_mut().unwrap() = top;
        let value = BigUint::from_bytes_le(&bytes);
        match field.from_bytes(&bytes) {
            Ok(a) => {
                prop_assert!(&value < field.modulus());
                prop_assert_eq!(field.to_bytes(&a), bytes);
            }
            Err(e) => {
                prop_assert!(&value >= field.modulus());
                prop_assert!(matches!(e, Error::Range(_)));
            }
        }
    }

    /// Elements from any big integers convert back to their residues.
    #[test]
    fn big_integers_round_trip(which in 0usize..12, words in proptest::collection::vec(any::<u32>(), 0..40), negative in any::<bool>()) {
        let field = &fields()[which];
        let v = BigUint::new(words);
        let r = &v % field.modulus();
        let a = field.reduce_bigint(&BigInt::from_biguint(if negative { Sign::Minus } else { Sign::Plus }, v));
        let expected = if negative && !r.is_zero() { field.modulus() - &r } else { r };
        prop_assert_eq!(field.to_biguint(&a), expected.clone());
        prop_assert_eq!(field.from_biguint(&expected).unwrap(), a);
    }
}
