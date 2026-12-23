//! Completeness of [`JindoPcs`] at toy parameters (no security level) for fields of 128 and 256
//! bits, for one and several polynomials at one point, with one and several rows in every
//! matrix, and at the presets of $2^{16}$ coefficients: the values are the polynomials'
//! evaluations, the honest proofs verify, and the honest commitments open (the relaxed opening
//! with $\mathbf c = 1$, $\alpha = 1$). Edge cases: the zero polynomial, coefficients and points
//! of $p - 1$, points with zero coordinates, univariate points. Wrong values, points,
//! commitments, contexts and parameters are rejected. Proofs are deterministic in a seeded random
//! source and pinned, and differ with the system's.

mod common;

use common::{
    CONTEXT, FIELD_128, FIELD_128_SMALL_B, FIELD_256, Honest, Toy, elements, evaluate, rng,
};
use kafes_jindo::{Check, Error, Fp, JindoParams, JindoPcs, Opening, VerifyError};
use sha2::{Digest, Sha256};

#[test]
fn batches_verify_at_128_and_256_bits() {
    for field in [FIELD_128, FIELD_256, FIELD_128_SMALL_B] {
        for batch in 1..=3 {
            let h = Honest::new(Toy::small(field), batch, 10 + batch as u8);
            let f = h.pcs.field();
            for (coeffs, value) in h.coeffs.iter().zip(&h.values) {
                assert_eq!(*value, evaluate(f, coeffs, &h.point));
                assert_eq!(*value, h.pcs.evaluate(coeffs, &h.point).unwrap());
            }
            assert_eq!(h.verify(&h.proof), Ok(()), "field {field:?}, batch {batch}");
            for ((c, o), coeffs) in h.commitments.iter().zip(&h.openings).zip(&h.coeffs) {
                assert!(h.pcs.open(c, coeffs, o).unwrap());
            }
        }
    }
}

#[test]
fn several_rows_verify() {
    for field in [FIELD_128, FIELD_256] {
        for batch in 1..=2 {
            let h = Honest::new(Toy::ranks(field), batch, 20 + batch as u8);
            assert_eq!(h.verify(&h.proof), Ok(()), "field {field:?}, batch {batch}");
            for ((c, o), coeffs) in h.commitments.iter().zip(&h.openings).zip(&h.coeffs) {
                assert!(h.pcs.open(c, coeffs, o).unwrap());
            }
        }
    }
}

#[test]
fn the_relaxed_opening_rejects_other_openings() {
    let h = Honest::new(Toy::ranks(FIELD_256), 2, 30);
    let f = h.pcs.field();
    let (c0, c1) = (&h.commitments[0], &h.commitments[1]);
    let (o0, o1) = (&h.openings[0], &h.openings[1]);
    assert!(h.pcs.open(c0, &h.coeffs[0], o0).unwrap());
    // Another polynomial, the other commitment, the other opening.
    let mut other = h.coeffs[0].clone();
    other[17] = f.add(&other[17], &f.one());
    assert!(!h.pcs.open(c0, &other, o0).unwrap());
    assert!(!h.pcs.open(c1, &h.coeffs[0], o0).unwrap());
    assert!(!h.pcs.open(c0, &h.coeffs[0], o1).unwrap());
    // A commitment moved by one in one coefficient: still within the rounding, so it opens.
    let mut moved = c0.clone();
    moved.u[1][3] += if moved.u[1][3] > 0 { -1 } else { 1 };
    assert!(h.pcs.open(&moved, &h.coeffs[0], o0).unwrap());
    // Shapes of other parameters are errors.
    assert!(matches!(
        h.pcs.open(c0, &h.coeffs[0][1..], o0),
        Err(Error::Shape(_))
    ));
}

#[test]
fn edge_polynomials_and_points() {
    for toy in [Toy::small(FIELD_256), Toy::ranks(FIELD_128)] {
        let pcs = toy.pcs();
        let f = pcs.field().clone();
        let n = pcs.params().len();
        let vars = pcs.params().vars();
        let minus_one = f.neg(&f.one());
        let zero_poly = vec![f.zero(); n];
        let top_poly = vec![minus_one; n];
        let random = elements(&f, 40, 0, n);
        let points = [
            vec![f.zero(); vars],
            vec![minus_one; vars],
            (0..vars)
                .map(|i| {
                    if i.is_multiple_of(2) {
                        f.zero()
                    } else {
                        f.from_u64(i as u64)
                    }
                })
                .collect::<Vec<Fp>>(),
            elements(&f, 40, 1, vars),
        ];
        for (t, point) in points.iter().enumerate() {
            let polys = [zero_poly.clone(), top_poly.clone(), random.clone()];
            let h = Honest::with(
                toy.pcs(),
                polys[..toy.batch.min(3)].to_vec(),
                point.clone(),
                41 + t as u8,
            );
            assert_eq!(h.verify(&h.proof), Ok(()), "point {t}");
            for (coeffs, value) in h.coeffs.iter().zip(&h.values) {
                assert_eq!(*value, evaluate(&f, coeffs, point));
            }
            assert_eq!(h.values[0], f.zero());
            for ((c, o), coeffs) in h.commitments.iter().zip(&h.openings).zip(&h.coeffs) {
                assert!(h.pcs.open(c, coeffs, o).unwrap());
            }
        }
        // The value of the polynomial of p - 1 at the all-(p - 1) point, checked independently:
        // sum_i prod_k x_k^(i_k) = prod_k (1 + x_k) = 0 for x_k = -1.
        assert_eq!(pcs.evaluate(&top_poly, &points[1]).unwrap(), f.zero());
    }
}

#[test]
fn univariate_points_evaluate_by_powers() {
    // f(x) = sum_i f_i x^i is the multilinear polynomial at x_k = x^(2^k).
    let toy = Toy::small(FIELD_128);
    let pcs = toy.pcs();
    let f = pcs.field().clone();
    let n = pcs.params().len();
    let coeffs = elements(&f, 50, 0, n);
    let x = f.from_u64(123456789);
    let mut point = Vec::new();
    let mut power = x;
    for _ in 0..pcs.params().vars() {
        point.push(power);
        power = f.mul(&power, &power);
    }
    let horner = coeffs
        .iter()
        .rev()
        .fold(f.zero(), |acc, c| f.add(&f.mul(&acc, &x), c));
    let h = Honest::with(pcs, vec![coeffs], point, 51);
    assert_eq!(h.values[0], horner);
    assert_eq!(h.verify(&h.proof), Ok(()));
}

#[test]
fn wrong_statements_are_rejected() {
    let h = Honest::new(Toy::small(FIELD_256), 3, 60);
    let f = h.pcs.field();
    let split = |r: Result<(), VerifyError>| matches!(r, Err(VerifyError::Check(_)));
    // A value moved, for each polynomial.
    for i in 0..3 {
        let mut values = h.values.clone();
        values[i] = f.add(&values[i], &f.one());
        let r = h
            .pcs
            .verify(&h.commitments, &h.point, &values, &h.proof, &CONTEXT);
        assert!(split(r), "value {i}");
    }
    // The values in another order.
    let mut values = h.values.clone();
    values.swap(0, 2);
    assert!(split(h.pcs.verify(
        &h.commitments,
        &h.point,
        &values,
        &h.proof,
        &CONTEXT
    )));
    // Another point, coordinate by coordinate.
    for k in 0..h.point.len() {
        let mut point = h.point.clone();
        point[k] = f.add(&point[k], &f.one());
        assert!(split(h.pcs.verify(
            &h.commitments,
            &point,
            &h.values,
            &h.proof,
            &CONTEXT
        )));
    }
    // The commitments in another order, or of other polynomials.
    let mut commitments = h.commitments.clone();
    commitments.swap(1, 2);
    assert!(split(h.pcs.verify(
        &commitments,
        &h.point,
        &h.values,
        &h.proof,
        &CONTEXT
    )));
    let other = Honest::new(Toy::small(FIELD_256), 3, 61);
    assert!(split(h.pcs.verify(
        &other.commitments,
        &h.point,
        &h.values,
        &h.proof,
        &CONTEXT
    )));
    // Another context.
    let mut context = CONTEXT;
    context[31] ^= 1;
    assert!(split(h.pcs.verify(
        &h.commitments,
        &h.point,
        &h.values,
        &h.proof,
        &context
    )));
    // A batch of another size.
    assert!(matches!(
        h.pcs.verify(
            &h.commitments[..2],
            &h.point,
            &h.values[..2],
            &h.proof,
            &CONTEXT
        ),
        Err(VerifyError::Malformed(_))
    ));
    assert!(matches!(
        h.pcs.verify(&[], &h.point, &[], &h.proof, &CONTEXT),
        Err(VerifyError::Malformed(_))
    ));
    // A point of the wrong length, values of the wrong count.
    assert!(matches!(
        h.pcs
            .verify(&h.commitments, &h.point[1..], &h.values, &h.proof, &CONTEXT),
        Err(VerifyError::Malformed(_))
    ));
    assert!(matches!(
        h.pcs
            .verify(&h.commitments, &h.point, &h.values[1..], &h.proof, &CONTEXT),
        Err(VerifyError::Malformed(_))
    ));
}

#[test]
fn proofs_are_bound_to_the_parameters_and_the_matrices() {
    let h = Honest::new(Toy::small(FIELD_256), 1, 70);
    // Other public matrices.
    let other = JindoPcs::new(h.pcs.params().clone(), &[1; 32]).unwrap();
    assert!(
        other
            .verify(&h.commitments, &h.point, &h.values, &h.proof, &CONTEXT)
            .is_err()
    );
    // Other parameters of the same shapes: one more attempt allowed.
    let mut choices = h.pcs.params().choices().clone();
    choices.attempts += 1;
    let other = JindoPcs::new(JindoParams::new(choices).unwrap(), &[0; 32]).unwrap();
    assert!(matches!(
        other.verify(&h.commitments, &h.point, &h.values, &h.proof, &CONTEXT),
        Err(VerifyError::Check(Check::Split { polynomial: 0 }))
    ));
    // Openings of other parameters are refused by the prover, not mixed in.
    let big = Honest::new(Toy::ranks(FIELD_256), 1, 71);
    let refs: Vec<&Opening> = big.openings.iter().collect();
    assert!(
        h.pcs
            .prove(&refs, &h.point, &CONTEXT, &mut rng(1, 1))
            .is_err()
    );
}

#[test]
fn bad_prover_inputs_are_errors() {
    let toy = Toy::small(FIELD_128);
    let pcs = toy.pcs();
    let f = pcs.field().clone();
    let n = pcs.params().len();
    let coeffs = elements(&f, 80, 0, n);
    assert!(matches!(
        pcs.commit(&coeffs[1..], &mut rng(80, 0)),
        Err(Error::Shape(_))
    ));
    // An element of another field.
    let other = Toy::small(FIELD_256).pcs();
    let foreign = other.field().neg(&other.field().one());
    let mut bad = coeffs.clone();
    bad[0] = foreign;
    assert!(pcs.commit(&bad, &mut rng(80, 0)).is_err());
    let (_, opening) = pcs.commit(&coeffs, &mut rng(80, 0)).unwrap();
    let point = elements(&f, 80, 1, pcs.params().vars());
    assert!(matches!(
        pcs.prove(&[], &point, &CONTEXT, &mut rng(80, 1)),
        Err(Error::Shape(_))
    ));
    let four = [&opening, &opening, &opening, &opening];
    assert!(matches!(
        pcs.prove(&four, &point, &CONTEXT, &mut rng(80, 1)),
        Err(Error::Shape(_))
    ));
    assert!(matches!(
        pcs.prove(&[&opening], &point[1..], &CONTEXT, &mut rng(80, 1)),
        Err(Error::Shape(_))
    ));
}

#[test]
fn proofs_are_deterministic_in_a_seeded_source() {
    let h = Honest::new(Toy::small(FIELD_256), 2, 90);
    let refs: Vec<&Opening> = h.openings.iter().collect();
    let again = h
        .pcs
        .prove(&refs, &h.point, &CONTEXT, &mut rng(90, 999))
        .unwrap();
    assert_eq!(again.1, h.proof);
    let other = h
        .pcs
        .prove(&refs, &h.point, &CONTEXT, &mut rng(90, 998))
        .unwrap();
    assert_ne!(other.1, h.proof);
    assert_eq!(other.0, h.values);
    assert_eq!(h.verify(&other.1), Ok(()));
    // Commitments too: the same seed gives the same commitment, another seed another one.
    let (c, _) = h.pcs.commit(&h.coeffs[0], &mut rng(90, 0)).unwrap();
    assert_eq!(c, h.commitments[0]);
    let (c, _) = h.pcs.commit(&h.coeffs[0], &mut rng(90, 5)).unwrap();
    assert_ne!(c, h.commitments[0]);
}

/// The system's random source (`rand::rng()`) gives other commitments and proofs each time, all
/// of which open and verify. Two proofs of one statement under one context draw the same $x^*$
/// and show the same sub-evaluations, with other masks.
#[test]
fn the_system_source_randomizes_commitments_and_proofs() {
    let h = Honest::new(Toy::small(FIELD_128), 1, 95);
    let mut sys = rand::rng();
    let coeffs = &h.coeffs[0];
    let (c1, o1) = h.pcs.commit(coeffs, &mut sys).unwrap();
    let (c2, o2) = h.pcs.commit(coeffs, &mut sys).unwrap();
    assert_ne!(c1, c2);
    assert!(h.pcs.open(&c1, coeffs, &o1).unwrap());
    assert!(h.pcs.open(&c2, coeffs, &o2).unwrap());
    let (values, p1) = h.pcs.prove(&[&o1], &h.point, &CONTEXT, &mut sys).unwrap();
    let (again, p2) = h.pcs.prove(&[&o1], &h.point, &CONTEXT, &mut sys).unwrap();
    assert_eq!(values, again);
    assert_ne!(p1, p2);
    assert_eq!(p1.blinded, p2.blinded);
    assert_eq!(p1.sub_evaluations, p2.sub_evaluations);
    assert_ne!(p1.mask_commitment, p2.mask_commitment);
    let c1 = core::slice::from_ref(&c1);
    assert_eq!(h.pcs.verify(c1, &h.point, &values, &p1, &CONTEXT), Ok(()));
    assert_eq!(h.pcs.verify(c1, &h.point, &values, &p2, &CONTEXT), Ok(()));
}

#[test]
fn rejected_attempts_restart() {
    // Over a few seeds some proof needs a second attempt (each attempt is accepted with
    // probability near 1/M = 0.78), and with one attempt allowed that seed fails.
    let toy = Toy::small(FIELD_128);
    let pcs = toy.pcs();
    let f = pcs.field().clone();
    let coeffs = elements(&f, 100, 0, pcs.params().len());
    let (commitment, opening) = pcs.commit(&coeffs, &mut rng(100, 0)).unwrap();
    let point = elements(&f, 100, 1, pcs.params().vars());
    let mut later = None;
    for s in 0..40 {
        let (values, proof) = pcs
            .prove(&[&opening], &point, &CONTEXT, &mut rng(101, s))
            .unwrap();
        assert_eq!(
            pcs.verify(
                core::slice::from_ref(&commitment),
                &point,
                &values,
                &proof,
                &CONTEXT
            ),
            Ok(())
        );
        if proof.attempt > 0 && later.is_none() {
            later = Some(s);
        }
    }
    let s = later.expect("a seed whose first attempt is rejected");
    let mut choices = pcs.params().choices().clone();
    choices.attempts = 1;
    let strict = JindoPcs::new(JindoParams::new(choices).unwrap(), &[0; 32]).unwrap();
    let (_, strict_opening) = strict.commit(&coeffs, &mut rng(100, 0)).unwrap();
    // The first attempt depends on the transcript, which names the parameters, so look again.
    let failures = (0..40)
        .filter(|s| {
            matches!(
                strict.prove(&[&strict_opening], &point, &CONTEXT, &mut rng(102, *s)),
                Err(Error::Protocol(_))
            )
        })
        .count();
    assert!(failures > 0, "seed {s} needed a second attempt");
}

/// SHA-256 of bytes, in hexadecimal.
fn sha256_hex(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

#[test]
fn outputs_are_pinned() {
    let h = Honest::new(Toy::ranks(FIELD_256), 2, 110);
    let params = sha256_hex(&h.pcs.params().to_bytes());
    let commitment = sha256_hex(&h.pcs.commitment_to_bytes(&h.commitments[0]).unwrap());
    let proof = sha256_hex(&h.pcs.proof_to_bytes(&h.proof).unwrap());
    let digest: String = h
        .pcs
        .params()
        .digest()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    assert_eq!(
        (
            params.as_str(),
            digest.as_str(),
            commitment.as_str(),
            proof.as_str()
        ),
        (
            "381a31b48fa6d630fdab1b9df4e942c4614498fe8b2ea60b89882f74bafa5581",
            "c2e9d45e451aa370c33b835195601f777653d22b6e99b366412f3b8d14be9e6a",
            "027563ab29ec18f20784203e2b60559b84993cdf4efedca026746523d62469ad",
            "16a261115a102b2b41da5bc5caa90b0fde07a3e37770148e6be1de19f7b4b2dc",
        ),
    );
}

/// The number of attempts against $M$: the attempts of a proof are geometric with success
/// probability in $[(1 - \epsilon)/M, 1/M]$, so their mean is near $M = e^{1/4}$.
#[test]
#[ignore = "about 400 proofs"]
fn attempts_have_mean_m() {
    let toy = Toy::small(FIELD_128);
    let pcs = toy.pcs();
    let f = pcs.field().clone();
    let coeffs = elements(&f, 120, 0, pcs.params().len());
    let (_, opening) = pcs.commit(&coeffs, &mut rng(120, 0)).unwrap();
    let point = elements(&f, 120, 1, pcs.params().vars());
    let trials = 400;
    let total: u64 = (0..trials)
        .map(|s| {
            let (_, proof) = pcs
                .prove(&[&opening], &point, &CONTEXT, &mut rng(121, s))
                .unwrap();
            u64::from(proof.attempt) + 1
        })
        .sum();
    let mean = total as f64 / trials as f64;
    let m = 0.25f64.exp();
    // A geometric variable of success probability 1/M has variance (1 - 1/M) M^2.
    let sd = ((1.0 - 1.0 / m) * m * m / trials as f64).sqrt();
    assert!((mean - m).abs() <= 5.0 * sd, "{mean} against {m}");
}

/// A shape of the size of the paper's sets: $d = 1024$ ($\gamma = 128$ for the field of 256 bits),
/// $m_0 = n_0 = 4$, $m_1 = 8$, so $N = 2^{14}$, $\mu = \nu = 4$, $\kappa = 3$, $w = 35$, $q$ and
/// $q_o$ of two primes of 52 and 50 bits, a batch of two. Still no security level.
#[test]
#[ignore = "d = 1024"]
fn a_shape_of_real_size_verifies() {
    use kafes_jindo::Choices;
    use kafes_jindo::params::ntt_primes;
    use std::time::Instant;
    let (b, k) = FIELD_256;
    let mut choices = Choices {
        b,
        k,
        d: 1024,
        m0: 4,
        m1: 8,
        n0: 4,
        mu: 4,
        kappa: 3,
        nu: 4,
        q: ntt_primes(1024, 52, 2, &[]).unwrap(),
        q_o: ntt_primes(1024, 50, 2, &[]).unwrap(),
        log_bt: 40,
        log_bu: 40,
        chi: b,
        weight: 35,
        sigma: 16,
        log_m: (1, 4),
        attempts: 32,
        batch: 2,
    };
    choices.sigma = choices.least_sigma().unwrap();
    let pcs = JindoPcs::new(JindoParams::new(choices).unwrap(), &[0; 32]).unwrap();
    assert_eq!(pcs.params().len(), 1 << 14);
    let f = pcs.field().clone();
    let coeffs: Vec<Vec<Fp>> = (0..2)
        .map(|i| elements(&f, 150, i, pcs.params().len()))
        .collect();
    let point = elements(&f, 150, 9, pcs.params().vars());
    let start = Instant::now();
    let h = Honest::with(pcs, coeffs, point, 151);
    let proving = start.elapsed();
    let start = Instant::now();
    assert_eq!(h.verify(&h.proof), Ok(()));
    let verifying = start.elapsed();
    let bytes = h.pcs.proof_to_bytes(&h.proof).unwrap();
    println!(
        "commit 2 and prove: {proving:?}, verify: {verifying:?}, proof {} bytes, commitment {} \
         bytes, sigma 2^{:.1}",
        bytes.len(),
        h.pcs.params().commitment_bytes(),
        (h.pcs.params().choices().sigma as f64).log2()
    );
    for ((c, o), coeffs) in h.commitments.iter().zip(&h.openings).zip(&h.coeffs) {
        assert!(h.pcs.open(c, coeffs, o).unwrap());
    }
}

/// Commits, proves and verifies at a preset, and checks the sizes and the relaxed opening.
fn preset_verifies(field: kafes_jindo::PresetField, vars: usize, level: kafes_jindo::Security) {
    let params = JindoParams::preset(field, vars, level).unwrap();
    let (com_len, proof_len) = (params.commitment_bytes(), params.proof_bytes(1));
    let pcs = JindoPcs::new(params, &[0; 32]).unwrap();
    let f = pcs.field().clone();
    let coeffs = elements(&f, 160, vars as u64, pcs.params().len());
    let point = elements(&f, 161, vars as u64, vars);
    let h = Honest::with(pcs, vec![coeffs], point, 162);
    assert_eq!(h.values[0], h.pcs.evaluate(&h.coeffs[0], &h.point).unwrap());
    assert_eq!(h.verify(&h.proof), Ok(()), "{field:?} {vars} {level:?}");
    assert!(
        h.pcs
            .open(&h.commitments[0], &h.coeffs[0], &h.openings[0])
            .unwrap()
    );
    let com = h.pcs.commitment_to_bytes(&h.commitments[0]).unwrap();
    let proof = h.pcs.proof_to_bytes(&h.proof).unwrap();
    assert_eq!((com.len(), proof.len()), (com_len, proof_len));
    assert_eq!(h.pcs.proof_from_bytes(&proof).unwrap(), h.proof);
}

/// The smallest preset at 100 bits: $2^{16}$ coefficients of the field of 128 bits with $k = 4$.
#[test]
fn a_preset_verifies() {
    preset_verifies(
        kafes_jindo::PresetField::P128K4,
        16,
        kafes_jindo::Security::bits100(),
    );
}

/// Every field and level at $2^{16}$ coefficients.
#[test]
#[ignore = "five presets of 2^16 coefficients"]
fn the_presets_of_16_variables_verify() {
    use kafes_jindo::{PresetField, Security};
    for (field, level) in [
        (PresetField::P128K8, Security::bits100()),
        (PresetField::P255K8, Security::bits100()),
        (PresetField::P255K8, Security::bits128()),
        (PresetField::P512K16, Security::bits100()),
        (PresetField::P512K16, Security::bits128()),
    ] {
        preset_verifies(field, 16, level);
    }
}
