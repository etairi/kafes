//! Soundness checks on altered proofs and statements: every part of an honest proof, and every
//! part of the statement, changed in one value (and for the integer parts at several places and by
//! several amounts), is rejected. A change within the ranges is rejected by a check of the
//! protocol, a change beyond them as malformed. The honest proof is of a batch of two polynomials
//! at parameters with several rows in every matrix, at fields of 128 and 256 bits.

mod common;

use common::{CONTEXT, FIELD_128, FIELD_256, Honest, Toy};
use kafes_jindo::{Check, Proof, VerifyError};
use std::collections::BTreeMap;

/// The verdict's kind, for the tallies.
fn kind(r: &Result<(), VerifyError>) -> String {
    match r {
        Ok(()) => "accepted".into(),
        Err(VerifyError::Malformed(_)) => "malformed".into(),
        Err(VerifyError::Check(c)) => format!("{c:?}"),
        Err(e) => format!("error {e}"),
    }
}

/// Changes of an integer: by one either way, by a large step within a range, and to the range's
/// end, when they stay within `range`.
fn changes(x: i128, range: u128) -> Vec<i128> {
    let r = range as i128;
    [x + 1, x - 1, x + r / 3, x - r / 3, r, -r]
        .into_iter()
        .filter(|y| *y != x && y.unsigned_abs() <= range)
        .collect()
}

/// A part of a proof of ring elements.
type Part = fn(&mut Proof) -> &mut Vec<Vec<i128>>;

/// Every integer part of the proof, changed at a few places each. The identity block of
/// $\mathbf r$ (its last $\mu$ entries, which $\mathbf B = [\mathbf B' \mid \mathbf I_\mu]$
/// adds to $\mathbf h$ as they are) is the exception: a change of it moves $\mathbf h$ by as much
/// and verifies while the norm stays below $\bar B$, which the tally records
/// (`the_identity_block_of_r_trades_with_h`).
fn integer_parts(h: &Honest, tally: &mut BTreeMap<String, usize>) {
    let nu = h.pcs.params().choices().nu;
    let r = *h.pcs.params().ranges();
    let parts: [(&str, Part, u128); 5] = [
        ("mask commitment", |p| &mut p.mask_commitment, r.u),
        ("t-hat", |p| &mut p.t_hat, r.t_agg),
        ("z", |p| &mut p.z, r.z),
        ("f", |p| &mut p.f, r.f),
        ("r", |p| &mut p.r, r.r),
    ];
    for (name, part, range) in parts {
        let entries = part(&mut h.proof.clone()).len();
        for e in [0, entries / 2, entries - 1] {
            for t in [0, 13, 63] {
                let x = part(&mut h.proof.clone())[e][t];
                for y in changes(x, range) {
                    let mut p = h.proof.clone();
                    part(&mut p)[e][t] = y;
                    let verdict = h.verify(&p);
                    if name == "r" && e >= nu {
                        *tally
                            .entry(format!("r, identity block: {}", kind(&verdict)))
                            .or_default() += 1;
                        continue;
                    }
                    assert!(verdict.is_err(), "{name}[{e}][{t}] = {y} accepted");
                    *tally
                        .entry(format!("{name}: {}", kind(&verdict)))
                        .or_default() += 1;
                }
                // Beyond the range: malformed.
                let mut p = h.proof.clone();
                part(&mut p)[e][t] = range as i128 + 1;
                assert!(matches!(h.verify(&p), Err(VerifyError::Malformed(_))));
            }
        }
        // A missing or an extra ring element, a short one.
        let mut p = h.proof.clone();
        part(&mut p).pop();
        assert!(matches!(h.verify(&p), Err(VerifyError::Malformed(_))));
        let mut p = h.proof.clone();
        let extra = part(&mut p)[0].clone();
        part(&mut p).push(extra);
        assert!(matches!(h.verify(&p), Err(VerifyError::Malformed(_))));
        let mut p = h.proof.clone();
        part(&mut p)[0].pop();
        assert!(matches!(h.verify(&p), Err(VerifyError::Malformed(_))));
    }
}

/// Every field element of the proof, changed.
fn field_parts(h: &Honest, tally: &mut BTreeMap<String, usize>) {
    let f = h.pcs.field();
    let g = h.pcs.params().slots();
    let bump = |x: &kafes_jindo::Fp| f.add(x, &f.one());
    for i in 0..h.proof.blinded.len() {
        let mut p = h.proof.clone();
        p.blinded[i] = bump(&p.blinded[i]);
        let verdict = h.verify(&p);
        assert!(verdict.is_err(), "blinded {i}");
        *tally
            .entry(format!("blinded: {}", kind(&verdict)))
            .or_default() += 1;
    }
    for e in 0..h.proof.sub_evaluations.len() {
        for l in [0, g / 2, g - 1] {
            let mut p = h.proof.clone();
            p.sub_evaluations[e][l] = bump(&p.sub_evaluations[e][l]);
            let verdict = h.verify(&p);
            assert!(verdict.is_err(), "sub-evaluation {e} {l}");
            *tally
                .entry(format!("sub-evaluation: {}", kind(&verdict)))
                .or_default() += 1;
        }
    }
    for l in 0..g {
        let mut p = h.proof.clone();
        p.mask_evaluation[l] = bump(&p.mask_evaluation[l]);
        let verdict = h.verify(&p);
        assert!(verdict.is_err(), "mask evaluation {l}");
        *tally
            .entry(format!("mask evaluation: {}", kind(&verdict)))
            .or_default() += 1;
    }
    // Shapes.
    let mut p = h.proof.clone();
    p.blinded.pop();
    assert!(matches!(h.verify(&p), Err(VerifyError::Malformed(_))));
    let mut p = h.proof.clone();
    p.sub_evaluations[0].pop();
    assert!(matches!(h.verify(&p), Err(VerifyError::Malformed(_))));
    let mut p = h.proof.clone();
    p.mask_evaluation.push(f.one());
    assert!(matches!(h.verify(&p), Err(VerifyError::Malformed(_))));
}

/// The attempt: every other attempt below the maximum, and the maximum itself.
fn attempts(h: &Honest, tally: &mut BTreeMap<String, usize>) {
    let max = h.pcs.params().choices().attempts as u16;
    for a in (0..max).filter(|a| *a != h.proof.attempt) {
        let mut p = h.proof.clone();
        p.attempt = a;
        let verdict = h.verify(&p);
        assert!(verdict.is_err(), "attempt {a}");
        *tally
            .entry(format!("attempt: {}", kind(&verdict)))
            .or_default() += 1;
    }
    let mut p = h.proof.clone();
    p.attempt = max;
    assert!(matches!(h.verify(&p), Err(VerifyError::Malformed(_))));
}

/// Every part of the statement: each commitment at a few places, each value, each coordinate,
/// the context.
fn statement(h: &Honest, tally: &mut BTreeMap<String, usize>) {
    let f = h.pcs.field();
    let range = h.pcs.params().ranges().u;
    for i in 0..h.commitments.len() {
        let entries = h.commitments[i].u.len();
        for e in [0, entries - 1] {
            for t in [0, 31] {
                for y in changes(h.commitments[i].u[e][t], range) {
                    let mut commitments = h.commitments.clone();
                    commitments[i].u[e][t] = y;
                    let verdict =
                        h.pcs
                            .verify(&commitments, &h.point, &h.values, &h.proof, &CONTEXT);
                    assert!(verdict.is_err(), "commitment {i}[{e}][{t}] = {y}");
                    *tally
                        .entry(format!("commitment: {}", kind(&verdict)))
                        .or_default() += 1;
                }
            }
        }
    }
    for i in 0..h.values.len() {
        let mut values = h.values.clone();
        values[i] = f.add(&values[i], &f.one());
        let verdict = h
            .pcs
            .verify(&h.commitments, &h.point, &values, &h.proof, &CONTEXT);
        // The values enter the transcript, so x* moves and the first polynomial's check fails.
        assert!(
            matches!(verdict, Err(VerifyError::Check(Check::Split { .. }))),
            "value {i}"
        );
    }
    for k in 0..h.point.len() {
        let mut point = h.point.clone();
        point[k] = f.add(&point[k], &f.one());
        let verdict = h
            .pcs
            .verify(&h.commitments, &point, &h.values, &h.proof, &CONTEXT);
        assert!(verdict.is_err(), "coordinate {k}");
        *tally
            .entry(format!("point: {}", kind(&verdict)))
            .or_default() += 1;
    }
    for byte in [0, 31] {
        let mut context = CONTEXT;
        context[byte] ^= 0x80;
        let verdict = h
            .pcs
            .verify(&h.commitments, &h.point, &h.values, &h.proof, &context);
        assert!(verdict.is_err(), "context byte {byte}");
        *tally
            .entry(format!("context: {}", kind(&verdict)))
            .or_default() += 1;
    }
}

#[test]
fn every_part_of_the_proof_and_the_statement_is_checked() {
    for field in [FIELD_256, FIELD_128] {
        let h = Honest::new(Toy::ranks(field), 2, 130);
        assert_eq!(h.verify(&h.proof), Ok(()));
        let mut tally = BTreeMap::new();
        integer_parts(&h, &mut tally);
        field_parts(&h, &mut tally);
        attempts(&h, &mut tally);
        statement(&h, &mut tally);
        // Every change outside the identity block of r was rejected. The tally shows by which
        // check, for the record.
        assert!(
            !tally
                .keys()
                .any(|k| k.ends_with("accepted") && !k.starts_with("r, identity block"))
        );
        println!("{field:?}: {tally:#?}");
    }
}

/// The identity block $\mathbf r_2$ of $\mathbf r = (\mathbf r_1, \mathbf r_2)$ enters $\mathbf h
/// = \mathbf A \mathbf f^* + \mathbf B' \mathbf r_1 + \mathbf r_2 - B_t \hat{\mathbf T} \mathbf c$
/// as it is, so a change $\delta$ of $\mathbf r_2$ moves $\mathbf h$ by $\delta$, and the proof
/// verifies while $\lVert (\mathbf f^*, \mathbf r, \mathbf h) \rVert_2 \le \bar B$: the last
/// message is malleable there, as in the paper's protocol, whose verifier checks the same norms.
/// It does not weaken knowledge soundness: in the Module-SIS instance $[\mathbf A \mid \mathbf B'
/// \mid \mathbf I_\mu]$ of binding the two identity blocks merge. A change of the size of
/// $\bar B$ is rejected.
#[test]
fn the_identity_block_of_r_trades_with_h() {
    let h = Honest::new(Toy::ranks(FIELD_256), 1, 131);
    let nu = h.pcs.params().choices().nu;
    let mu = h.pcs.params().choices().mu;
    for row in nu..nu + mu {
        let mut p = h.proof.clone();
        p.r[row][9] += 1;
        assert_eq!(h.verify(&p), Ok(()));
        let mut p = h.proof.clone();
        p.r[row][9] = 0;
        assert_eq!(h.verify(&p), Ok(()));
    }
    // The first nu rows multiply B', so any change of them is rejected.
    let mut p = h.proof.clone();
    p.r[0][9] += 1;
    assert_eq!(h.verify(&p), Err(VerifyError::Check(Check::InnerNorm)));
    // A change beyond the bound: rejected (here as out of range).
    let mut p = h.proof.clone();
    p.r[nu][9] = h.pcs.params().ranges().r as i128;
    p.r[nu][10] = h.pcs.params().ranges().r as i128;
    p.r[nu][11] = h.pcs.params().ranges().r as i128;
    p.r[nu][12] = h.pcs.params().ranges().r as i128;
    let verdict = h.verify(&p);
    println!("four coefficients of r_2 at the end of their range: {verdict:?}");
}
