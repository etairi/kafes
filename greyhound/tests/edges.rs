//! The edges of the supported ranges and the expected failure boundary: moduli at both ends of
//! (2^16, 2^62) and just outside, moduli of the wrong class, the smallest moduli for which the
//! rule finds ranks, lengths at the ends of [1, 2^40], jali's limits on the layout, and
//! commitments and proofs built by hand with values that no decoder returns.
use kafes_greyhound::{
    Commitment, Error, Layout, Params, Proof, PublicParams, Security, commit, evaluate, prove,
    verify,
};
use kafes_math::{Poly, zq::is_prime};

/// $2^{62} - 171$, the largest prime $\equiv 5 \pmod 8$ below $2^{62}$.
const Q_MAX: u64 = 4_611_686_018_427_387_733;
/// $2^{16} + 21$, the smallest prime $\equiv 5 \pmod 8$ above $2^{16}$.
const Q_MIN: u64 = 65_557;
/// $2^{20} + 13$, the smallest prime $\equiv 5 \pmod 8$ above $2^{20}$: the rule finds parameters
/// for one ring element here at both levels, and for 16 at 100 bits.
const Q21: u64 = 1_048_589;
/// $2^{21} + 77$, the smallest prime $\equiv 5 \pmod 8$ above $2^{21}$: the rule finds parameters
/// for 16 ring elements here at 128 bits.
const Q22: u64 = 2_097_229;
/// $2^{32} - 99$.
const Q32: u64 = 4_294_967_197;

/// The first prime of the class `class` modulo 8 from `start` on.
fn prime_from(start: u64, class: u64) -> u64 {
    (start..)
        .find(|q| q % 8 == class && is_prime(*q))
        .expect("a prime")
}

fn round_trip(q: u64, len: usize, security: Security) -> Result<(), Error> {
    let pp = PublicParams::new(len, q, security, [4; 32])?;
    let pk = pp.prover_key()?;
    let f: Vec<u64> = (0..len as u64 * 64).map(|i| (i * i + 11) % q).collect();
    let (com, opening) = commit(&pp, &pk, &f)?;
    let (y, proof) = prove(&pp, &com, &opening, &f, 43)?;
    assert_eq!(y, evaluate(q, &f, 43)?);
    verify(&pp, &com, 43, y, &proof)?;
    assert!(verify(&pp, &com, 43, (y + 1) % q, &proof).is_err());
    let p = pp.params();
    let proof = Proof::from_bytes(p, &proof.to_bytes(p))?;
    verify(&pp, &com, 43, y, &proof)
}

/// The constants are what their documentation says.
#[test]
fn the_moduli_are_the_ends_of_the_range() {
    assert_eq!(prime_from(1 << 16, 5), Q_MIN);
    assert_eq!(prime_from(1 << 20, 5), Q21);
    assert_eq!(prime_from(1 << 21, 5), Q22);
    assert!(is_prime(Q_MAX) && Q_MAX % 8 == 5 && Q_MAX < 1 << 62);
    assert_eq!(
        ((Q_MAX + 1)..(1 << 62)).find(|q| q % 8 == 5 && is_prime(*q)),
        None
    );
}

/// Proofs at the largest modulus and at the smallest for which the rule finds parameters.
#[test]
fn proofs_at_both_ends_of_the_modulus_range() {
    for security in [Security::bits128(), Security::bits100()] {
        round_trip(Q_MAX, 16, security).unwrap();
        round_trip(Q21, 1, security).unwrap();
    }
    round_trip(Q21, 16, Security::bits100()).unwrap();
    round_trip(Q22, 16, Security::bits128()).unwrap();
    assert!(matches!(
        Params::derive(16, Q21, Security::bits128()),
        Err(Error::Parameter(_))
    ));
}

/// At 17 to 19 bits the rule finds no parameters at either level, at any length: a parameter
/// error.
#[test]
fn small_moduli_have_no_parameters() {
    for bits in 17u32..=19 {
        let q = prime_from(1 << (bits - 1), 5);
        for len in [1usize, 16, 1 << 10] {
            for security in [Security::bits128(), Security::bits100()] {
                assert!(
                    matches!(Params::derive(len, q, security), Err(Error::Parameter(_))),
                    "q {q} len {len}"
                );
            }
        }
    }
    assert!(matches!(
        PublicParams::new(16, Q_MIN, Security::bits100(), [0; 32]),
        Err(Error::Parameter(_))
    ));
}

/// Moduli outside the range, of another class modulo 8, or composite, are refused.
#[test]
fn moduli_outside_the_range_are_refused() {
    let below = 65_533; // 2^16 - 3, 5 mod 8
    let above = prime_from(1 << 62, 5);
    let composite = 65_557 * 65_537; // 5 mod 8
    for q in [below, 1 << 16, above, u64::MAX] {
        assert!(Params::derive(16, q, Security::bits128()).is_err(), "q {q}");
        assert!(
            PublicParams::new(16, q, Security::bits128(), [0; 32]).is_err(),
            "q {q}"
        );
    }
    for class in [1, 3, 7] {
        let q = prime_from(1 << 32, class);
        assert!(Params::derive(16, q, Security::bits128()).is_err(), "q {q}");
    }
    // The rule tests primality (jali's planner needs the ring). The reference's rule and a
    // fixed factor do not, the public parameters do.
    assert!(matches!(
        Params::derive(16, composite, Security::bits128()),
        Err(Error::Parameter("the modulus must be prime"))
    ));
    let p = Params::derive_first(16, composite, Security::REFERENCE).unwrap();
    assert!(matches!(
        PublicParams::with_params(p, Security::REFERENCE, [0; 32]),
        Err(Error::Math(_))
    ));
}

/// Lengths: 0 and 2^40 + 1 are refused, 2^40 is not (the rule may find no ranks there). Where
/// `usize` has 32 bits, the longest length is `usize::MAX`, within the range.
#[test]
fn lengths_at_the_ends_of_the_range() {
    for q in [Q32, Q_MAX] {
        assert!(matches!(
            Params::derive(0, q, Security::bits128()),
            Err(Error::Parameter("the length must be in [1, 2^40]"))
        ));
        if let Ok(len) = usize::try_from((1u64 << 40) + 1) {
            assert!(matches!(
                Params::derive(len, q, Security::bits128()),
                Err(Error::Parameter("the length must be in [1, 2^40]"))
            ));
        }
        let longest = usize::try_from(1u64 << 40).unwrap_or(usize::MAX);
        if let Ok(p) = Params::derive(longest, q, Security::bits128()) {
            p.validate().unwrap();
        }
    }
}

/// jali takes at most 1024 vectors and 2^24 coefficients: other layouts are refused before any
/// proof, and a valid layout other than the default proves.
#[test]
fn layouts_at_jali_limits() {
    let len = 64;
    let pp = PublicParams::new(len, Q32, Security::bits128(), [4; 32]).unwrap();
    let total: usize = pp.params().witness_lengths().iter().sum();
    let refused = |layout: Layout| {
        matches!(
            pp.clone().with_layout(layout),
            Err(Error::Parameter("layout"))
        )
    };
    assert!(refused(Layout { r: 1025, n: 16 }));
    assert!(refused(Layout { r: 0, n: total }));
    assert!(refused(Layout { r: 1, n: 0 }));
    assert!(refused(Layout { r: 1, n: total - 1 }));
    let max_n = jali_labrador::MAX_WITNESS_COEFFICIENTS / 64;
    assert!(refused(Layout { r: 2, n: max_n }));
    assert!(!refused(Layout { r: 1, n: max_n }));
    // A layout of one vector: the same polynomial proves and verifies.
    let pp = pp
        .with_layout(Layout {
            r: 1,
            n: total.next_multiple_of(16),
        })
        .unwrap();
    let pk = pp.prover_key().unwrap();
    let f: Vec<u64> = (0..len as u64 * 64).map(|i| (i * 7 + 1) % Q32).collect();
    let (com, opening) = commit(&pp, &pk, &f).unwrap();
    let (y, proof) = prove(&pp, &com, &opening, &f, 43).unwrap();
    verify(&pp, &com, 43, y, &proof).unwrap();
}

/// Commitments and proofs built by hand with values that no decoder returns: residues of q or
/// more, ring elements of other lengths, points of q or more. The verifier returns a shape
/// error, and never panics (the test profile has debug assertions on).
#[test]
fn hand_built_values_are_refused() {
    let pp = PublicParams::new(16, Q32, Security::bits128(), [9; 32]).unwrap();
    let pk = pp.prover_key().unwrap();
    let f: Vec<u64> = (0..16 * 64u64).map(|i| (i * i + 11) % Q32).collect();
    let (com, opening) = commit(&pp, &pk, &f).unwrap();
    let (y, proof) = prove(&pp, &com, &opening, &f, 43).unwrap();
    let with_com = |change: &dyn Fn(&mut Commitment)| {
        let mut c = com.clone();
        change(&mut c);
        c
    };
    let with_u2 = |change: &dyn Fn(&mut Vec<Poly>)| {
        let mut p = proof.clone();
        change(&mut p.front.u2);
        p
    };
    let commitments = [
        with_com(&|c| c.u1[0].0[0] = Q32),
        with_com(&|c| c.u1[0].0[0] = 1 << 40),
        with_com(&|c| c.u1[0].0[0] = u64::MAX),
        with_com(&|c| {
            c.u1[0].0.pop();
        }),
        with_com(&|c| c.u1[0].0.push(0)),
        with_com(&|c| {
            c.u1.pop();
        }),
        with_com(&|c| c.u1.push(Poly(vec![0; 64]))),
    ];
    for c in &commitments {
        assert!(matches!(
            verify(&pp, c, 43, y, &proof),
            Err(Error::Shape(_))
        ));
        assert!(matches!(
            kafes_greyhound::prove_front(&pp, c, &opening, &f, 43),
            Err(Error::Shape(_))
        ));
    }
    let proofs = [
        with_u2(&|u2| u2[0].0[0] = Q32),
        with_u2(&|u2| u2[0].0[0] = 1 << 40),
        with_u2(&|u2| {
            u2[0].0.pop();
        }),
        with_u2(&|u2| u2[0] = Poly(vec![])),
        with_u2(&|u2| {
            u2.pop();
        }),
    ];
    for p in &proofs {
        assert!(matches!(verify(&pp, &com, 43, y, p), Err(Error::Shape(_))));
        assert!(matches!(
            kafes_greyhound::Relation::new(&pp, &com, 43, y, &p.front),
            Err(Error::Shape(_))
        ));
    }
    for (x, value) in [(Q32, y), (43, Q32), (u64::MAX, y)] {
        assert!(matches!(
            verify(&pp, &com, x, value, &proof),
            Err(Error::Shape(_))
        ));
    }
    // An attempt number of 64 or more, which the decoder refuses.
    for attempt in [64, 65, u8::MAX] {
        let mut late = proof.clone();
        late.front.attempt = attempt;
        assert!(matches!(
            verify(&pp, &com, 43, y, &late),
            Err(Error::Shape(_))
        ));
        assert!(matches!(
            kafes_greyhound::Relation::new(&pp, &com, 43, y, &late.front),
            Err(Error::Shape(_))
        ));
    }
    // The honest proof still verifies.
    verify(&pp, &com, 43, y, &proof).unwrap();
}
