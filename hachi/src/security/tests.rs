use super::*;
use crate::params::{HachiChoices, Hiding};
use kafes_math::Ext;

/// The paper's modulus (Section 5.1), $2^{32} - 99$.
const Q32: u64 = 4_294_967_197;

#[test]
fn the_table_is_ordered_and_monotone() {
    assert!(SIS_ROWS.windows(2).all(|w| w[0] < w[1]));
    assert!(SIS_BITS.windows(2).all(|w| w[0] < w[1]));
    for table in [&SIS_BOUND_100, &SIS_BOUND_128] {
        for (i, row) in table.iter().enumerate() {
            assert!(
                row.windows(2).all(|w| w[0] <= w[1]),
                "row {i} decreases in k"
            );
            if i > 0 {
                assert!(
                    row.iter().zip(&table[i - 1]).all(|(a, b)| a >= b),
                    "rows {i} and {} decrease in N",
                    i - 1
                );
            }
        }
    }
    for (a, b) in SIS_BOUND_100
        .iter()
        .flatten()
        .zip(SIS_BOUND_128.iter().flatten())
    {
        assert!(a >= b, "a 128-bit bound above the 100-bit one");
    }
}

/// The bound of entry `(rows, k)` of the 128-bit table, in sixteenths.
fn entry(rows: usize, k: u32) -> i64 {
    let i = SIS_ROWS.iter().position(|&n| n == rows).unwrap();
    let j = SIS_BITS.iter().position(|&b| b == k).unwrap();
    i64::from(SIS_BOUND_128[i][j])
}

#[test]
fn lookups_interpolate_below_the_table() {
    let level = Security::bits128();
    // At q = 2^31, entry k = 32 less the sixteenth of margin.
    let t = entry(1024, 32);
    assert_eq!(level.sis_bound(1024, 1 << 31), u32::try_from(t - 1).ok());
    // Between q = 2^31 and 2^32, between the two entries.
    let (lo, hi) = (entry(1024, 32), entry(1024, 33));
    let mid = i64::from(level.sis_bound(1024, 3 << 30).unwrap());
    assert!(lo - 1 <= mid && mid < hi, "{lo} {mid} {hi}");
    // Between row counts, the smaller row.
    assert_eq!(
        level.sis_bound(1100, 1 << 31),
        level.sis_bound(1024, 1 << 31)
    );
    // The bound itself: 2^((t - 1)/16) passes and twice that fails.
    let t = level.sis_bound(1024, 1 << 31).unwrap();
    let largest = BigUint::from(1u8) << t;
    let largest = u128::try_from(largest.nth_root(TABLE_STEP)).unwrap();
    assert!(level.sis_secure(1024, 1 << 31, largest));
    assert!(!level.sis_secure(1024, 1 << 31, 2 * largest + 1));
    // Below the smallest tabulated row count there is no bound, and the bound 0 always passes.
    assert!(!level.sis_secure(SIS_ROWS[0] - 1, Q32, 1));
    assert!(level.sis_secure(1024, Q32, 0));
}

#[test]
fn the_papers_set_reaches_100_bits_and_not_128() {
    // Section 5.1: d = 1024, b = 16, omega = 16, n_A = n_B = n_D = 1, r = 10, tau = 4, K = 4.
    let z = digits_max(16, 4);
    assert_eq!(
        z,
        8 * 4369,
        "four balanced digits of base 16 reach -8 * 4369"
    );
    let bound_a = 8 * 16 * z;
    assert!(Security::bits100().sis_secure(1024, Q32, bound_a));
    // The fold: 2^10 / D(1024, 16), about 2^-121.76.
    let ball = l1ball::count(1024, 16);
    assert!(Security::bits100().fold_secure(&ball, 10, 1));
    assert!(!Security::bits128().fold_secure(&ball, 10, 1));
    // F_(q^4) has 2^128 elements: the ring switching alone loses about 2^-117.
    let mut choices = HachiChoices {
        d: 1024,
        b: 16,
        omega: 16,
        security: Some(Security::bits128()),
        ..HachiChoices::toy(1024)
    };
    assert!(check_choices(&choices, Q32, 4).is_err());
    assert!(check_choices(&choices, Q32, 8).is_ok());
    choices.security = Some(Security::bits100());
    assert!(check_choices(&choices, Q32, 4).is_ok());
}

/// Masks at a level: refused below the level's Module-LWE dimension or its statistical lambda,
/// accepted at them, and the toy masks (nu = 1, lambda = 40) refused.
#[test]
fn levels_check_the_masks_and_refuse_non_invertible_challenges() {
    let mut masked = HachiChoices::toy_hiding(1024);
    masked.security = Some(Security::bits100());
    assert!(check_choices(&masked, Q32, 4).is_err());
    for level in [Security::bits100(), Security::bits128()] {
        let (q, k) = if level.lambda() == 100 {
            (Q32, 4)
        } else {
            (Q32, 8)
        };
        let need = level.mlwe_dimension(q, 16).unwrap();
        let with = |nu, lambda| HachiChoices {
            b: 16,
            hiding: Some(Hiding {
                nu,
                n_a: 2,
                lambda,
                phi: 16,
            }),
            security: Some(level),
            ..HachiChoices::toy(64)
        };
        let nu = need / 64;
        assert_eq!(need % 64, 0);
        check_choices(&with(nu, level.lambda()), q, k).unwrap();
        assert!(check_choices(&with(nu - 1, level.lambda()), q, k).is_err());
        assert!(check_choices(&with(nu, level.lambda() - 1), q, k).is_err());
    }
    let wide = HachiChoices {
        omega: 23_171, // 8 omega^2 >= q
        security: Some(Security::bits100()),
        ..HachiChoices::toy(1024)
    };
    assert!(check_choices(&wide, Q32, 4).is_err());
}

/// The attempts of a fold stay at `u32::MAX` where ceil(lambda M) + 1 does not fit, phi = 1 with
/// lambda >= 185, and `params::check` refuses those choices. 0.2.0 added 1 to the saturated
/// count: a debug build panicked (the fuzz target `choices` found it), and a release build counted
/// 0 attempts, so the prover gave up at once and `fold_secure` held for any challenge set.
#[test]
fn attempts_that_do_not_fit_a_word_are_refused() {
    let hiding = |lambda, phi| Hiding {
        nu: 1,
        n_a: 1,
        lambda,
        phi,
    };
    assert!((2_600_000_000..2_800_000_000).contains(&hiding(184, 1).attempts()));
    for (lambda, phi) in [(185, 1), (256, 1), (u32::MAX, 1), (u32::MAX, 0), (1, 0)] {
        assert_eq!(hiding(lambda, phi).attempts(), u32::MAX, "{lambda} {phi}");
    }
    // ln M = 449/512, lambda M = 307.65.
    assert_eq!(hiding(128, 16).attempts(), 309);
    let toy = HachiChoices::toy_hiding(1024);
    let with = |lambda, phi| HachiChoices {
        hiding: Some(Hiding {
            lambda,
            phi,
            ..toy.hiding.unwrap()
        }),
        ..toy.clone()
    };
    crate::params::check(&with(184, 1), Q32, 4).unwrap();
    let refused = crate::params::check(&with(185, 1), Q32, 4).unwrap_err();
    assert!(refused.to_string().contains("attempts"), "{refused}");
    crate::params::check(&with(256, 2), Q32, 4).unwrap();
}

#[test]
fn derived_choices_keep_to_their_level() {
    let level = Security::bits100();
    let choices = HachiChoices::derive::<4>(Q32, Shape::MultilinearExt(16), level).unwrap();
    assert_eq!(choices.security, Some(level));
    let pcs = HachiPcs::<4>::new(Q32, choices.clone()).unwrap();
    let schedule = pcs.multilinear_ext_schedule(16).unwrap();
    assert!(!schedule.iterations.is_empty());
    for it in &schedule.iterations {
        check_iteration(&choices, Q32, it).unwrap();
    }
    // The whole opening's knowledge error, the sum over its rounds, is within the level, and the
    // check agrees with the sum.
    check_schedule(&choices, Q32, 4, &schedule, 0).unwrap();
    let bits = knowledge_error_bits(&choices, Q32, 4, &schedule, 0);
    assert!(bits <= -100.0, "{bits}");
    let mut weak = choices.clone();
    weak.security = Some(Security::bits128());
    assert_eq!(
        check_schedule(&weak, Q32, 4, &schedule, 0).is_ok(),
        bits <= -128.0
    );
    // 128 bits need more than F_(q^4) at a 32-bit modulus.
    assert!(
        HachiChoices::derive::<4>(Q32, Shape::MultilinearExt(16), Security::bits128()).is_err()
    );
}

/// Commits to a multilinear polynomial over F_(q^K) in `vars` variables with choices derived at
/// `level`, and proves and verifies one opening.
fn opening<const K: usize>(level: Security, vars: usize) {
    let choices = HachiChoices::derive::<K>(Q32, Shape::MultilinearExt(vars), level).unwrap();
    let pcs = HachiPcs::<K>::new(Q32, choices).unwrap();
    let coeffs: Vec<Ext<K>> = (0..1u64 << vars)
        .map(|i| {
            let mut e = [0u64; K];
            e[0] = i % Q32;
            e[K - 1] = (i * i + 3) % Q32;
            Ext(e)
        })
        .collect();
    let point: Vec<Ext<K>> = (0..vars as u64)
        .map(|i| {
            let mut e = [1u64; K];
            e[0] = i + 2;
            Ext(e)
        })
        .collect();
    let (com, state) = pcs.commit_multilinear_ext(&coeffs, &[1u8; 32]).unwrap();
    let (y, proof) = pcs
        .prove_multilinear_ext(&state, &point, &[0u8; 32], &[2u8; 32])
        .unwrap();
    pcs.verify_multilinear_ext(&com, vars, &point, &y, &proof, &[0u8; 32])
        .unwrap();
}

#[test]
fn openings_at_100_bits_over_f_q4_verify() {
    opening::<4>(Security::bits100(), 14);
}

#[test]
fn openings_at_128_bits_over_f_q8_verify() {
    opening::<8>(Security::bits128(), 14);
}

/// The Module-LWE table: more bits of modulus need larger dimensions, larger bases smaller ones,
/// and 128 bits more than 100, and a lookup rounds the modulus up to the table's next bit length
/// and the base down to its previous base.
#[test]
fn the_mlwe_table_is_monotone_and_lookups_round_safely() {
    let (rows, cols) = (MLWE_BITS.len(), MLWE_BASES.len());
    let at = |t: &[[u16; MLWE_BASES.len()]; MLWE_BITS.len()], i: usize, j: usize| match t[i][j] {
        0 => u32::MAX,
        n => u32::from(n),
    };
    for t in [&MLWE_DIM_100, &MLWE_DIM_128] {
        for (i, bits) in MLWE_BITS.iter().enumerate() {
            for (j, base) in MLWE_BASES.iter().enumerate() {
                if i + 1 < rows {
                    assert!(at(t, i + 1, j) >= at(t, i, j), "bits {bits} base {base}");
                }
                if j + 1 < cols {
                    assert!(at(t, i, j + 1) <= at(t, i, j), "bits {bits} base {base}");
                }
            }
        }
    }
    for i in 0..rows {
        for j in 0..cols {
            assert!(at(&MLWE_DIM_128, i, j) >= at(&MLWE_DIM_100, i, j));
        }
    }
    let level = Security::bits128();
    let entry = |bits: u32, base: u64| {
        let i = MLWE_BITS.iter().position(|&k| k == bits).unwrap();
        let j = MLWE_BASES.iter().position(|&b| b == base).unwrap();
        match MLWE_DIM_128[i][j] {
            0 => None,
            n => Some(usize::from(n)),
        }
    };
    // q = 2^32 - 99 has 32 bits, 2^32 + 15 has 33 and takes the next row.
    assert_eq!(level.mlwe_dimension(Q32, 16), entry(32, 16));
    let next = MLWE_BITS.iter().copied().find(|&k| k >= 33).unwrap();
    assert_eq!(level.mlwe_dimension((1 << 32) + 15, 16), entry(next, 16));
    // b = 20 takes the base 16, b = 3 its own.
    assert_eq!(level.mlwe_dimension(Q32, 20), entry(32, 16));
    assert_eq!(level.mlwe_dimension(Q32, 3), entry(32, 3));
}

/// Masked openings at 100 bits over F_(q^4): the masked rule's choices keep to the level, the
/// knowledge error counts the masked fold's attempts and the coin x*, an opening verifies, and
/// merged commitments are refused.
#[test]
fn masked_openings_at_100_bits_keep_to_the_level() {
    let level = Security::bits100();
    let vars = 14;
    let choices =
        HachiChoices::derive_hiding::<4>(Q32, Shape::MultilinearExt(vars), level).unwrap();
    let hiding = choices.hiding.unwrap();
    assert_eq!(hiding.lambda, 100);
    assert!(hiding.nu * choices.d >= level.mlwe_dimension(Q32, choices.b).unwrap());
    let pcs = HachiPcs::<4>::new(Q32, choices.clone()).unwrap();
    let schedule = pcs.multilinear_ext_schedule(vars).unwrap();
    assert!(schedule.iterations[0].layout.masked);
    check_schedule(&choices, Q32, 4, &schedule, 0).unwrap();
    // The terms by hand: the masked fold a 2^r, the others 2^r, and 2 more over q^K for x*.
    let (folds, field) = error_terms(&choices, 4, &schedule, 0);
    let mut want_folds = BigUint::ZERO;
    let mut want_field = BigUint::from(2u8 + 2);
    for it in &schedule.iterations {
        let a = if it.layout.masked {
            hiding.attempts()
        } else {
            1
        };
        want_folds += BigUint::from(a) << it.layout.r;
        let l = it.table_vars as u64;
        let log_rows = u64::from(it.rows.next_power_of_two().trailing_zeros());
        want_field += 2 * choices.d as u64 - 1 + l + log_rows + l * (choices.b + 3);
    }
    assert_eq!((folds, field), (want_folds, want_field));
    assert!(hiding.attempts() > 100);
    let coeffs: Vec<Ext<4>> = (0..1u64 << vars)
        .map(|i| Ext([i % Q32, 1, 2, (i * i + 3) % Q32]))
        .collect();
    let point: Vec<Ext<4>> = (0..vars as u64).map(|i| Ext([i + 2, 1, 1, 1])).collect();
    let (com, state) = pcs.commit_multilinear_ext(&coeffs, &[1u8; 32]).unwrap();
    let (y, proof) = pcs
        .prove_multilinear_ext(&state, &point, &[0u8; 32], &[2u8; 32])
        .unwrap();
    pcs.verify_multilinear_ext(&com, vars, &point, &y, &proof, &[0u8; 32])
        .unwrap();
    assert!(pcs.merged_layout(vars, [8, 8]).is_err());
    assert!(HachiChoices::derive_hiding::<4>(Q32, Shape::Multilinear(vars), level).is_err());
}
