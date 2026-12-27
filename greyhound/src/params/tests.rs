use super::*;

/// $2^{32} - 99$, the reference's modulus for `LOGQ = 32`.
const Q32: u64 = 4294967197;

/// $2^{56} - 27$, the reference's modulus for `LOGQ = 56`.
const Q56: u64 = 72057594037927909;

/// One parameter set that the reference prints (`print_polcomctx_pp`).
struct Printed {
    q: u64,
    len: usize,
    m: usize,
    n: usize,
    kappa: usize,
    kappa1: usize,
    base: u64,
    base_u: u64,
    f: usize,
    fu: usize,
    norm: f64,
}

/// The reference's prints for `len` = $2^{15}$, $2^{17}$ and $2^{19}$ at `LOGQ = 32` (copies of
/// `test_greyhound.c`) and `LOGQ = 56` (its front end alone, built with a stand-in for
/// `jlproj.c`).
const REFERENCE: [Printed; 6] = [
    Printed {
        q: Q32,
        len: 1 << 15,
        m: 572,
        n: 58,
        kappa: 19,
        kappa1: 7,
        base: 1 << 11,
        base_u: 1 << 8,
        f: 3,
        fu: 4,
        norm: 66300.87,
    },
    Printed {
        q: Q32,
        len: 1 << 17,
        m: 1086,
        n: 121,
        kappa: 17,
        kappa1: 6,
        base: 1 << 8,
        base_u: 1 << 7,
        f: 4,
        fu: 5,
        norm: 43144.83,
    },
    Printed {
        q: Q32,
        len: 1 << 19,
        m: 2232,
        n: 235,
        kappa: 18,
        kappa1: 7,
        base: 1 << 8,
        base_u: 1 << 7,
        f: 4,
        fu: 5,
        norm: 72190.34,
    },
    Printed {
        q: Q56,
        len: 1 << 15,
        m: 724,
        n: 46,
        kappa: 31,
        kappa1: 11,
        base: 1 << 28,
        base_u: 1 << 17,
        f: 2,
        fu: 3,
        norm: 372301181.24,
    },
    Printed {
        q: Q56,
        len: 1 << 17,
        m: 1471,
        n: 90,
        kappa: 32,
        kappa1: 11,
        base: 1 << 28,
        base_u: 1 << 17,
        f: 2,
        fu: 3,
        norm: 529011457.92,
    },
    Printed {
        q: Q56,
        len: 1 << 19,
        m: 2941,
        n: 179,
        kappa: 32,
        kappa1: 11,
        base: 1 << 28,
        base_u: 1 << 17,
        f: 2,
        fu: 3,
        norm: 746560781.95,
    },
];

/// The proof sizes the reference prints at `LOGQ = 32` ("Proof size", $u_1$ and $u_2$), in KB.
const REFERENCE_KB: [f64; 3] = [3.50, 3.00, 3.50];

#[test]
fn reference_rule_reproduces_the_reference_parameters() {
    for (i, r) in REFERENCE.iter().enumerate() {
        let (q, len) = (r.q, r.len);
        let p = Params::derive_first(len, q, Security::REFERENCE).unwrap();
        assert_eq!((p.m, p.n), (r.m, r.n), "q {q} len {len}");
        assert_eq!((p.kappa, p.kappa1), (r.kappa, r.kappa1), "q {q} len {len}");
        assert_eq!(
            (1u64 << p.b, 1u64 << p.bu),
            (r.base, r.base_u),
            "q {q} len {len}"
        );
        assert_eq!((p.f, p.fu), (r.f, r.fu), "q {q} len {len}");
        let predicted = (p.predicted_norm_sq(&ChallengeSet::REFERENCE) as f64).sqrt();
        assert!(
            (predicted - r.norm).abs() < 0.005,
            "q {q} len {len}: {predicted}"
        );
        if let Some(kb) = REFERENCE_KB.get(i) {
            assert_eq!(p.reference_proof_bytes() as f64 / 1024.0, *kb, "len {len}");
        }
    }
}

#[test]
fn labrador_slack_needs_at_least_the_reference_ranks() {
    for Printed { len, .. } in REFERENCE.iter().take(3) {
        let len = *len;
        let reference = Params::derive_first(len, Q32, Security::REFERENCE).unwrap();
        let level = Params::derive_first(len, Q32, Security::bits100()).unwrap();
        // A larger slack and a smaller delta with the same challenges only raise the bounds,
        // so the first secure rank cannot be smaller for the same expansion factor.
        if level.f == reference.f {
            assert!(level.kappa >= reference.kappa, "len {len}");
            assert!(level.kappa1 >= reference.kappa1, "len {len}");
        }
    }
}

#[test]
fn levels_have_their_block_sizes_and_challenges() {
    let d = Security::delta_for_block_size;
    let l128 = Security::bits128();
    assert_eq!(l128, Security::default());
    assert_eq!((l128.lambda, block_size(128)), (128, 439));
    assert_eq!(l128.delta, d(439));
    assert_eq!(l128.labrador, jali_labrador::Policy::default());
    assert_eq!(l128.challenges, ChallengeSet::HEAVY);
    let l100 = Security::bits100();
    assert_eq!((l100.lambda, block_size(100)), (100, 343));
    assert_eq!(l100.delta, d(343));
    assert_eq!(l100.labrador.min_block_size, LABRADOR_MIN_BLOCK_SIZE);
    assert_eq!(l100.challenges, ChallengeSet::REFERENCE);
    // The reference's challenges cover 2^12 columns up to 109 bits.
    assert_eq!(Security::bits(109).challenges, ChallengeSet::REFERENCE);
    assert_eq!(Security::bits(110).challenges, ChallengeSet::HEAVY);
    // 2^12 columns at 128 bits with the heavy set, not with the reference's.
    assert!(l128.challenges_suffice(1 << 12));
    assert!(!l128.challenges_suffice(1 << 13));
    assert!(
        !Security {
            challenges: ChallengeSet::REFERENCE,
            ..l128
        }
        .challenges_suffice(1)
    );
    // Distinct levels have distinct encodings.
    assert_ne!(l128.to_bytes(), l100.to_bytes());
    assert_ne!(l100.to_bytes(), Security::REFERENCE.to_bytes());
    assert_eq!(l128.to_bytes().len(), 35);
}

#[test]
fn sis_rule_matches_the_closed_form() {
    // maxlog = 2 sqrt(32 log2(1.00444) 64 k): rank 18 is hard up to 2^30.6993.
    let maxlog = 2.0 * (32.0 * 1.00444f64.log2() * 64.0 * 18.0).sqrt();
    assert!((maxlog - 30.6993).abs() < 0.0001);
    let q = 1u64 << 32;
    assert!(sis_secure(q, 18, 2f64.powf(maxlog - 1e-6), REFERENCE_DELTA));
    assert!(!sis_secure(
        q,
        18,
        2f64.powf(maxlog + 1e-6),
        REFERENCE_DELTA
    ));
    // The bound never exceeds q.
    assert!(!sis_secure(Q32, 64, Q32 as f64, REFERENCE_DELTA));
}

#[test]
fn the_reference_delta_is_about_block_size_342() {
    // delta_0(b) decreases in b; 1.00444 lies between block sizes 341 and 343.
    let d = Security::delta_for_block_size;
    assert!(d(341) > REFERENCE_DELTA && d(343) < REFERENCE_DELTA);
    // jali's default policy, block size 439.
    assert!((d(439) - 1.003732).abs() < 1e-6);
}

#[test]
fn parameters_for_other_moduli_and_lengths() {
    // C's LOGQ = 56 modulus and a 57-bit modulus, both 5 mod 8. Short polynomials at large
    // moduli take large factors f, whose small v_z would give f_u above 16 without the floor on
    // b_u.
    for q in [72057594037927909u64, 93266870910952069] {
        for len in [1usize, 2, 7, 64, 1000, 1 << 12, 1 << 19] {
            let p = Params::derive_first(len, q, Security::REFERENCE).unwrap();
            assert!(p.m * p.n >= len);
            assert!(p.kappa <= MAX_RANK && p.kappa1 <= MAX_RANK);
            let predicted = p.predicted_norm_sq(&ChallengeSet::REFERENCE);
            p.check_norm(u128::from(predicted), Security::REFERENCE)
                .unwrap();
            for security in [Security::bits100(), Security::bits128()] {
                let p = Params::derive(len, q, security).unwrap();
                assert!(p.m * p.n >= len);
                assert!(p.kappa <= MAX_RANK && p.kappa1 <= MAX_RANK);
                assert!(security.challenges_suffice(p.n));
                assert_eq!(p.b, bit_length(q).div_ceil(p.f as u32));
                let bound = p.norm_bound_sq(&security.challenges);
                p.check_norm((bound * BOUND_MARGIN * BOUND_MARGIN) as u128, security)
                    .unwrap();
            }
        }
    }
}

/// The rule takes the factor of the smallest predicted proof, which [`Params::with_expansion`]
/// reproduces, and no factor whose prediction is smaller. At $q = 2^{56} - 27$ the reference's
/// rule takes $f = 2$ at the largest rank, which the best factor improves on.
#[test]
fn the_rule_takes_the_smallest_predicted_proof() {
    for (q, len, security) in [
        (Q32, 1usize << 12, Security::bits128()),
        (Q32, 1 << 15, Security::bits100()),
        (Q56, 1 << 15, Security::bits128()),
    ] {
        let best = Params::derive(len, q, security).unwrap();
        assert_eq!(
            Params::with_expansion(len, q, security, best.f).unwrap(),
            best
        );
        let size = best.predicted_proof_bytes(&security).unwrap();
        for f in 2..=MAX_EXPANSION {
            if let Ok(p) = Params::with_expansion(len, q, security, f)
                && let Ok(other) = p.predicted_proof_bytes(&security)
            {
                assert!(
                    other >= size,
                    "q {q} len {len}: f {f} predicts {other} < {size}"
                );
            }
        }
    }
    let first = Params::derive_first(1 << 15, Q56, Security::REFERENCE).unwrap();
    let best = Params::derive(1 << 15, Q56, Security::bits100()).unwrap();
    assert_eq!((first.f, first.kappa), (2, 31));
    assert!(best.kappa < first.kappa);
    assert!(Params::with_expansion(1 << 15, Q56, Security::bits100(), 1).is_err());
    assert!(Params::with_expansion(1 << 15, Q56, Security::bits100(), 17).is_err());
}

/// The bound covers every polynomial: the squares of the digits of any coefficient of at most
/// $(q - 1)/2$ sum to at most the digits' [`Digits::square_bound`], and the top digit reaches
/// its bound.
#[test]
fn the_bound_covers_the_largest_digits() {
    for q in [Q32, Q56, 281_474_976_710_597, 4_611_686_018_427_387_733] {
        let half = (q - 1) / 2;
        for f in 2..=MAX_EXPANSION {
            let b = bit_length(q).div_ceil(f as u32);
            if (f - 1) * b as usize > 62 {
                continue;
            }
            let digits = Digits::new(b, f);
            let bound = digits.square_bound(half);
            let top = digits.top_bound(half);
            let mut reached = false;
            for x in [
                half,
                half - 1,
                1 << (b - 1),
                (1 << (b - 1)) - 1,
                12345 % half,
            ]
            .into_iter()
            .chain((0..64).map(|i| half >> i))
            {
                for x in [x as i64, -(x as i64)] {
                    let sum: f64 = (0..f).map(|j| (digits.digit(x, j) as f64).powi(2)).sum();
                    assert!(sum <= bound, "q {q} f {f} x {x}");
                    reached |= digits.digit(x, f - 1).unsigned_abs() == top;
                }
            }
            assert!(reached, "q {q} f {f}");
        }
    }
}

#[test]
fn encoding_round_trips_and_rejects_garbage() {
    let p = Params::derive(1 << 10, Q32, Security::bits128()).unwrap();
    assert_eq!(Params::from_bytes(&p.to_bytes()).unwrap(), p);
    assert!(Params::from_bytes(&p.to_bytes()[..79]).is_err());
    let mut bad = p;
    bad.m = 1;
    bad.n = 1;
    assert!(Params::from_bytes(&bad.to_bytes()).is_err());
    assert!(Params::derive(1 << 10, Q32 + 2, Security::bits128()).is_err());
    assert!(Params::derive(0, Q32, Security::bits128()).is_err());
    let weak = Security {
        labrador: jali_labrador::Policy {
            min_block_size: 300,
        },
        ..Security::bits128()
    };
    assert!(Params::derive(1 << 10, Q32, weak).is_err());
}

/// Long polynomials at large moduli: the predicted norm exceeds 2^64 from about 2^28.5 ring
/// elements at q = 2^62 - 171 and 2^37.1 at 2^48 - 59, where 64-bit arithmetic overflowed (a
/// panic with overflow checks, wrong ranks without). The rule must return parameters that hold
/// for their predicted norm, or no parameters. Where `usize` has 32 bits, the lengths beyond it
/// become `usize::MAX`, the longest there.
#[test]
fn long_polynomials_do_not_overflow() {
    let q48 = 281_474_976_710_597u64;
    let q62 = 4_611_686_018_427_387_733u64;
    for (q, len) in [
        (q62, 368_994_413u64),
        (q62, 1 << 30),
        (q62, 1 << 35),
        (q62, 1 << 40),
        (q48, 149_637_517_842),
        (q48, 1 << 40),
        (Q32, 1 << 40),
    ] {
        let len = usize::try_from(len).unwrap_or(usize::MAX);
        if let Ok(p) = Params::derive_first(len, q, Security::REFERENCE) {
            p.validate().unwrap();
            let norm_sq = predicted_norm_sq(
                bit_length(q),
                p.m,
                p.n,
                p.f,
                p.b,
                p.fu,
                p.bu,
                p.kappa,
                ChallengeSet::REFERENCE.norm_sq(),
            );
            p.check_norm(norm_sq, Security::REFERENCE)
                .unwrap_or_else(|e| panic!("q {q} len {len}: {e}"));
        }
        for security in [Security::bits100(), Security::bits128()] {
            for f in 2..=MAX_EXPANSION {
                if let Ok(p) = Params::with_expansion(len, q, security, f) {
                    p.validate().unwrap();
                    let bound = p.norm_bound_sq(&security.challenges);
                    assert!(bound.is_finite(), "q {q} len {len} f {f}");
                    p.check_norm(bound as u128, security)
                        .unwrap_or_else(|e| panic!("q {q} len {len} f {f}: {e}"));
                }
            }
        }
    }
    // The public method saturates where the exact value exceeds u64.
    let p = Params {
        q: q62,
        len: 1,
        m: 1,
        n: 1,
        f: 1,
        b: 62,
        fu: 1,
        bu: 62,
        kappa: 1,
        kappa1: 1,
    };
    p.validate().unwrap();
    assert_eq!(p.predicted_norm_sq(&ChallengeSet::REFERENCE), u64::MAX);
}
