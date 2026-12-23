use super::*;
use crate::challenges::{D64, D128};
use crate::field::P32;
use crate::schedule::{Level, OpeningMethod, Path, Terminal};
use crate::testing::{SEED, four_levels, points, residues, terminal, three_levels, two_levels};

const CONTEXT: [u8; 32] = [7; 32];

/// A random polynomial, a random point and the value there.
struct Instance {
    akita: Akita,
    commitment: Commitment,
    opening: Opening,
    point: Vec<E>,
    value: E,
}

fn instance(schedule: &Schedule, seed: u8) -> Instance {
    instance_with(schedule, seed, Cheat::None)
}

/// [`instance`] with a commitment made with `cheat` ([`Akita::commit_with`]).
fn instance_with(schedule: &Schedule, seed: u8, cheat: Cheat) -> Instance {
    let akita = Akita::new(schedule, &SEED).unwrap();
    let f = residues(seed, 1 << schedule.variables);
    let point = points(seed + 100, schedule.variables);
    let value = akita.evaluate(&f, &point).unwrap();
    let (commitment, opening) = akita.commit_with(&f, cheat).unwrap();
    Instance {
        akita,
        commitment,
        opening,
        point,
        value,
    }
}

impl Instance {
    fn prove(&self, cheat: Cheat) -> Result<Proof> {
        self.akita.prove_with(
            &CONTEXT,
            &self.commitment,
            &self.opening,
            &self.point,
            &self.value,
            cheat,
        )
    }

    fn accepts(&self, proof: &Proof) -> bool {
        self.verdict(proof).is_ok()
    }

    fn verdict(&self, proof: &Proof) -> core::result::Result<(), VerifyError> {
        self.akita
            .verify(&CONTEXT, &self.commitment, &self.point, &self.value, proof)
    }
}

/// Whether `verdict` is a failed check whose message contains `what`.
fn fails_at(verdict: core::result::Result<(), VerifyError>, what: &str) -> bool {
    matches!(verdict, Err(VerifyError::Check(m)) if m.contains(what))
}

#[test]
fn the_test_schedules_have_the_documented_shapes() {
    let plan = two_levels().plan().unwrap();
    let fold = &plan.folds[0];
    // 8 blocks of 4 elements of degree 128, each of 8 digits of base 16, packed by coefficients
    // with d_car = 16: a partial has k d_car = 64 coordinates.
    assert_eq!((fold.input.blocks, fold.input.width), (8, 32));
    assert_eq!(fold.input.partial_width(), 64);
    // 4 blocks of 2 rows, 4 native blocks and 8 digits per slice.
    assert_eq!(fold.outer().width, 256);
    // 8 partials of 2 native blocks and 8 digits.
    assert_eq!(fold.d_width, 128);
    // z: 32 * 3 * 128, e: 8 * 64 * 8, t: 8 * 2 * 128 * 8, quotients: 8 * (4 * 16 + 2 * 128 + 4
    // * 32 + 2 * 32), the chains: 64 + 64 elements of digits for the outer image of 128
    // residues, 32 + 64 for the opening image of 64, and four rows with quotients of 8 digits.
    let [outer, opening] = fold.chains().unwrap();
    assert_eq!((outer.stages[0].width, outer.stages[1].width), (64, 64));
    assert_eq!((opening.stages[0].width, opening.stages[1].width), (32, 64));
    assert_eq!(
        fold.layout.len,
        12288 + 4096 + 16384 + 4096 + 4096 + 2048 + 2048 + 2048 + 8 * (2 * 64 + 2 * 32)
    );
    assert_eq!(fold.layout.variables, 16);
    assert_eq!(
        (fold.layout.relation_rows, fold.layout.row_variables),
        (14, 4)
    );
    assert_eq!(plan.terminal.input.blocks, 32);
    assert_eq!(plan.setup_len, 16384);
    for second in [false, true] {
        let plan = three_levels(second).plan().unwrap();
        assert_eq!(
            plan.folds[0].layout.len,
            12288 + 4096 + 8192 + 2304 + 2048 + 2048 + 1024 + 2048 + 1536
        );
        assert_eq!(plan.folds[1].input.blocks, 16);
        // z: 64 * 4 * 64, e and t: 16 * 64 * 11, quotients: 11 * (4 * 16 + 64 + 2 * 64 + 2 * 64),
        // and with compression the chains of two images of 128 residues.
        let chains = if second {
            4096 + 2048 + 4096 + 2048 + 11 * 192
        } else {
            0
        };
        assert_eq!(plan.folds[1].layout.len, 16384 + 2 * 11264 + 4224 + chains);
        assert_eq!(plan.folds[1].chains().is_some(), second);
        assert_eq!(plan.terminal.input.variables, 16);
        assert_eq!(plan.terminal.input.blocks, 32);
    }
    // The fold of the trace: z: 32 * 4 * 64, e and t: 32 * 64 * 8, quotients: 8 * 4 * 64.
    let plan = four_levels([false, false]).plan().unwrap();
    assert_eq!(plan.folds[2].input.blocks, 32);
    assert_eq!(plan.folds[2].input.method, OpeningMethod::Trace);
    assert_eq!(plan.folds[2].layout.len, 8192 + 2 * 16384 + 2048);
    assert_eq!(plan.terminal.input.blocks, 32);
}

#[test]
fn two_levels_prove_and_verify() {
    let i = instance(&two_levels(), 1);
    let proof = i.prove(Cheat::None).unwrap();
    i.akita
        .verify(&CONTEXT, &i.commitment, &i.point, &i.value, &proof)
        .unwrap();
    // Another value, context, point or commitment is rejected.
    let field = &i.akita.ctx.field;
    let other = field.add(&i.value, &field.one());
    assert!(
        i.akita
            .verify(&CONTEXT, &i.commitment, &i.point, &other, &proof)
            .is_err()
    );
    assert!(
        i.akita
            .verify(&[8; 32], &i.commitment, &i.point, &i.value, &proof)
            .is_err()
    );
    let mut point = i.point.clone();
    point[3] = field.add(&point[3], &field.one());
    assert!(
        i.akita
            .verify(&CONTEXT, &i.commitment, &point, &i.value, &proof)
            .is_err()
    );
    let (commitment, _) = i.akita.commit(&residues(2, 1 << 12)).unwrap();
    assert!(
        i.akita
            .verify(&CONTEXT, &commitment, &i.point, &i.value, &proof)
            .is_err()
    );
    // A false claim is refused by the prover.
    assert!(
        i.akita
            .prove(&CONTEXT, &i.commitment, &i.opening, &i.point, &other)
            .is_err()
    );
}

/// Two folds packed by coefficients, and then a third of the evaluation trace: the claim that a
/// packing fold leaves is opened by the next fold's method without a bridge (Section 8.1).
#[test]
fn three_and_four_levels_prove_and_verify() {
    for (schedule, folds) in [(three_levels(false), 2), (four_levels([false, false]), 3)] {
        let i = instance(&schedule, 3);
        let proof = i.prove(Cheat::None).unwrap();
        assert_eq!(proof.folds.len(), folds);
        for (h, fold) in proof.folds.iter().enumerate() {
            assert_eq!(fold.tensor.is_some(), h >= 2, "fold {h}");
        }
        assert!(i.accepts(&proof));
    }
}

#[test]
fn proofs_are_deterministic() {
    let i = instance(&two_levels(), 4);
    let a = i.prove(Cheat::None).unwrap();
    let b = i.prove(Cheat::None).unwrap();
    assert_eq!(a, b);
}

/// Adds one to coordinate 1 of an element of $E$.
fn bump(x: &mut E) {
    x.0[1] = (x.0[1] + 1) % P32;
}

/// Adds one to a residue.
fn bump_residue(x: &mut u64) {
    *x = (*x + 1) % P32;
}

/// Every message of every fold, changed in one coordinate, makes the verifier reject.
fn tamper_folds(i: &Instance, proof: &Proof) {
    for (h, fold) in proof.folds.iter().enumerate() {
        let mut cases: Vec<(String, Proof)> = Vec::new();
        let mut case = |name: String, change: &dyn Fn(&mut FoldProof)| {
            let mut bad = proof.clone();
            change(&mut bad.folds[h]);
            cases.push((name, bad));
        };
        if let Some(tensor) = &fold.tensor {
            for y in 0..DEGREE {
                case(format!("tensor partial {y}"), &|f| {
                    bump(&mut f.tensor.as_mut().unwrap().partials[y])
                });
            }
            for r in [0, tensor.sumcheck.rounds.len() - 1] {
                for c in 0..2 {
                    case(format!("tensor round {r}, element {c}"), &|f| {
                        bump(&mut f.tensor.as_mut().unwrap().sumcheck.rounds[r][c])
                    });
                }
            }
        }
        for at in [0, fold.opening.len() - 1] {
            case(format!("opening payload {at}"), &|f| {
                bump_residue(&mut f.opening[at])
            });
        }
        case("opening payload not canonical".into(), &|f| {
            f.opening[1] += P32
        });
        case("opening payload one short".into(), &|f| {
            f.opening.pop();
        });
        case("successor message one long".into(), &|f| f.next.push(0));
        case("successor message not canonical".into(), &|f| {
            f.next[0] = P32
        });
        case("nonce".into(), &|f| f.nonce = (f.nonce + 1) % 16);
        case("nonce outside the set".into(), &|f| f.nonce = 16);
        for at in [0, fold.next.len() / 2, fold.next.len() - 1] {
            case(format!("successor message {at}"), &|f| {
                bump_residue(&mut f.next[at])
            });
        }
        for (s, stage) in fold.range.stages.iter().enumerate() {
            for r in [0, stage.sumcheck.rounds.len() - 1] {
                case(format!("range stage {s}, round {r}"), &|f| {
                    bump(&mut f.range.stages[s].sumcheck.rounds[r][0])
                });
            }
            for c in 0..stage.children.len() {
                case(format!("range stage {s}, child {c}"), &|f| {
                    bump(&mut f.range.stages[s].children[c])
                });
            }
        }
        for r in [0, fold.range.leaf.rounds.len() - 1] {
            for c in 0..fold.range.leaf.rounds[r].len() {
                case(format!("range leaf round {r}, element {c}"), &|f| {
                    bump(&mut f.range.leaf.rounds[r][c])
                });
            }
        }
        case("range image".into(), &|f| bump(&mut f.range.image));
        for r in [
            0,
            fold.relation.rounds.len() / 2,
            fold.relation.rounds.len() - 1,
        ] {
            for c in 0..3 {
                case(format!("relation round {r}, element {c}"), &|f| {
                    bump(&mut f.relation.rounds[r][c])
                });
            }
        }
        case("witness value".into(), &|f| bump(&mut f.value));
        for (name, bad) in &cases {
            assert!(!i.accepts(bad), "fold {h}: {name}");
        }
    }
}

/// Every message of the terminal, changed in one coordinate, makes the verifier reject.
fn tamper_terminal(i: &Instance, proof: &Proof) {
    let t = &proof.terminal;
    let mut cases: Vec<(String, Proof)> = Vec::new();
    let mut case = |name: String, change: &dyn Fn(&mut TerminalProof)| {
        let mut bad = proof.clone();
        change(&mut bad.terminal);
        cases.push((name, bad));
    };
    for y in 0..DEGREE {
        case(format!("tensor partial {y}"), &|t| {
            bump(&mut t.tensor.partials[y])
        });
    }
    for r in [0, t.tensor.sumcheck.rounds.len() - 1] {
        case(format!("tensor round {r}"), &|t| {
            bump(&mut t.tensor.sumcheck.rounds[r][1])
        });
    }
    for at in [0, t.partials.len() / 3, t.partials.len() - 1] {
        case(format!("partial {at}"), &|t| {
            bump_residue(&mut t.partials[at])
        });
    }
    case("nonce".into(), &|t| t.nonce = (t.nonce + 1) % 16);
    case("nonce outside the set".into(), &|t| t.nonce = 16);
    for at in [0, t.response.len() / 2, t.response.len() - 1] {
        case(format!("response {at}"), &|t| t.response[at] += 1);
    }
    case("response above the bound".into(), &|t| {
        t.response[5] = i64::try_from(u64::MAX >> 40).unwrap()
    });
    case("short response".into(), &|t| {
        t.response.pop();
    });
    for (name, bad) in &cases {
        assert!(!i.accepts(bad), "terminal: {name}");
    }
}

#[test]
fn every_message_is_bound_on_two_levels() {
    let i = instance(&two_levels(), 5);
    let proof = i.prove(Cheat::None).unwrap();
    assert!(i.accepts(&proof));
    tamper_folds(&i, &proof);
    tamper_terminal(&i, &proof);
}

#[test]
fn proofs_of_another_shape_are_malformed() {
    let i = instance(&four_levels([false, false]), 11);
    let proof = i.prove(Cheat::None).unwrap();
    let malformed = |p: &Proof| matches!(i.verdict(p), Err(VerifyError::Malformed(_)));
    let mut bad = proof.clone();
    bad.folds.pop();
    assert!(malformed(&bad), "a fold missing");
    let mut bad = proof.clone();
    bad.folds[2].tensor.as_mut().unwrap().partials.pop();
    assert!(malformed(&bad), "three column partials");
    let mut bad = proof.clone();
    bad.folds[2].tensor = None;
    assert!(
        malformed(&bad),
        "no tensor reduction at the fold of the trace"
    );
    let mut bad = proof.clone();
    bad.folds[1].tensor = proof.folds[2].tensor.clone();
    assert!(malformed(&bad), "a tensor reduction at a packing fold");
    let mut bad = proof.clone();
    bad.folds[0].range.stages.pop();
    assert!(malformed(&bad), "a range stage missing");
    let mut bad = proof.clone();
    bad.folds[1].relation.rounds.pop();
    assert!(malformed(&bad), "a relation round missing");
    let mut bad = proof.clone();
    bad.folds[0].value.0[2] = P32;
    assert!(malformed(&bad), "a witness value not canonical");
    let mut bad = proof;
    bad.terminal.partials.push(1);
    assert!(malformed(&bad), "a terminal partial too many");
}

#[test]
fn every_message_is_bound_on_three_and_four_levels() {
    for schedule in [three_levels(false), four_levels([false, false])] {
        let i = instance(&schedule, 6);
        let proof = i.prove(Cheat::None).unwrap();
        assert!(i.accepts(&proof));
        tamper_folds(&i, &proof);
    }
}

/// A response digit out of the range, with the response unchanged: every relation holds, and
/// the range check of that fold rejects.
#[test]
fn the_range_check_rejects_an_out_of_range_digit() {
    for (schedule, levels) in [
        (two_levels(), 1),
        (three_levels(false), 2),
        (four_levels([false, false]), 3),
    ] {
        let i = instance(&schedule, 7);
        for h in 0..levels {
            let proof = i.prove(Cheat::Digit(h)).unwrap();
            let verdict = i.verdict(&proof);
            assert!(
                fails_at(verdict.clone(), &format!("fold {h}: a range stage"))
                    || fails_at(verdict.clone(), &format!("fold {h}: the last range stage")),
                "fold {h} of {levels}: {verdict:?}"
            );
        }
    }
}

/// A wrong quotient of the fold row, with its digits in range: the relation fails at alpha, and
/// the fused sum-check of that fold rejects.
#[test]
fn the_ring_relation_rejects_a_wrong_quotient() {
    for (schedule, levels) in [
        (two_levels(), 1),
        (three_levels(false), 2),
        (four_levels([false, false]), 3),
    ] {
        let i = instance(&schedule, 8);
        for h in 0..levels {
            let proof = i.prove(Cheat::Quotient(h)).unwrap();
            let verdict = i.verdict(&proof);
            assert!(
                fails_at(verdict.clone(), &format!("fold {h}: the fused sum-check")),
                "fold {h} of {levels}: {verdict:?}"
            );
        }
    }
}

/// A false value at the root, which packs by coefficients: the honest prover refuses it, and a
/// prover that keeps the partials of the polynomial fails the scalar row of Eq. (94), so the fused
/// sum-check of the root fold rejects.
#[test]
fn a_false_value_is_rejected_by_the_scalar_row() {
    for schedule in [two_levels(), three_levels(false)] {
        let mut i = instance(&schedule, 10);
        let field = &i.akita.ctx.field;
        i.value = field.add(&i.value, &field.one());
        assert!(i.prove(Cheat::None).is_err(), "the honest prover refuses");
        let proof = i.prove(Cheat::Value(0)).unwrap();
        let verdict = i.verdict(&proof);
        assert!(
            fails_at(verdict.clone(), "fold 0: the fused sum-check"),
            "{verdict:?}"
        );
    }
}

/// A false value at the root whose partials are moved so that their scalar opening gives it:
/// the scalar row holds, the opening payload binds the moved partials, and the carrier row of
/// Eq. (63), which ties them to the response, makes the fused sum-check reject.
#[test]
fn a_false_value_with_moved_partials_is_rejected_by_the_carrier_row() {
    for (schedule, h) in [(two_levels(), 0), (three_levels(false), 0)] {
        let mut i = instance(&schedule, 12);
        let field = &i.akita.ctx.field;
        i.value = field.add(&i.value, &field.one());
        let proof = i.prove(Cheat::Carrier(h)).unwrap();
        let verdict = i.verdict(&proof);
        assert!(
            fails_at(verdict.clone(), &format!("fold {h}: the fused sum-check")),
            "{verdict:?}"
        );
    }
}

/// One coordinate of a partial changed before its digits and the opening payload, at every fold
/// of both methods: the fold row and the scalar row fail, and the fused sum-check rejects.
#[test]
fn a_changed_partial_coordinate_is_rejected() {
    let i = instance(&four_levels([false, false]), 13);
    for h in 0..3 {
        let verdict = i.verdict(&i.prove(Cheat::Partial(h)).unwrap());
        assert!(
            fails_at(verdict.clone(), &format!("fold {h}: the fused sum-check")),
            "fold {h}: {verdict:?}"
        );
    }
}

/// A response folded at block 0 by $X \iota(c_0)$, a challenge of the same norms outside the
/// subring, at both packing folds: the carrier row and the rows of $\mathbf A$, which use the
/// verifier's $\iota(c_0)$, fail, and the fused sum-check rejects. At a fold of the trace the
/// cheat does not apply, and the prover refuses it.
#[test]
fn a_challenge_outside_the_subring_is_rejected() {
    let i = instance(&four_levels([false, false]), 14);
    for h in 0..2 {
        let verdict = i.verdict(&i.prove(Cheat::Subring(h)).unwrap());
        assert!(
            fails_at(verdict.clone(), &format!("fold {h}: the fused sum-check")),
            "fold {h}: {verdict:?}"
        );
    }
    assert!(i.prove(Cheat::Subring(2)).is_err());
}

#[test]
fn schedules_that_cannot_run_are_refused() {
    let base = two_levels();
    let mut bad = Vec::new();
    let mut with = |change: &dyn Fn(&mut Schedule)| {
        let mut s = base.clone();
        change(&mut s);
        bad.push(s);
    };
    with(&|s| s.levels.clear());
    with(&|s| s.levels[0].d_a = 48);
    with(&|s| s.levels[0].d_b = 256);
    with(&|s| s.levels[0].d_d = 3);
    // d_D = 128 divides d_A but not the width k d_car = 64 of a partial.
    with(&|s| s.levels[0].d_d = 128);
    with(&|s| s.levels[0].method = OpeningMethod::Packing { d_car: 64 });
    with(&|s| s.levels[0].block = 6);
    with(&|s| s.levels[0].block = 128);
    with(&|s| s.levels[0].slices = 3);
    with(&|s| s.levels[0].slices = 16);
    with(&|s| s.levels[0].family = D128);
    with(&|s| s.levels[0].b_range = 12);
    with(&|s| s.levels[0].b_fold = 32);
    with(&|s| s.levels[0].b_open = 6);
    with(&|s| s.levels[0].nonces = 0);
    with(&|s| s.variables = 8);
    with(&|s| s.base = 1);
    with(&|s| s.terminal.block = 2048);
    with(&|s| s.terminal.bound = P32);
    // A compressed outer image of 2 slices of 33 rows of degree 32: 2112 residues.
    with(&|s| s.levels[0].n_b = 33);
    // Outside the paper's family: the trace at the root (F1), a root sent as it is (F2).
    with(&|s| {
        s.levels[0].method = OpeningMethod::Trace;
        s.levels[0].family = D128;
    });
    with(&|s| s.levels[0].compressed = false);
    for (k, s) in bad.iter().enumerate() {
        assert!(s.plan().is_err(), "case {k}");
        assert!(Akita::new(s, &SEED).is_err(), "case {k}");
    }
}

#[test]
fn the_schedule_is_bound() {
    let i = instance(&two_levels(), 9);
    let proof = i.prove(Cheat::None).unwrap();
    // The same proof under a schedule that differs in a parameter that the folds do not read.
    let mut other = two_levels();
    other.levels[0].nonces = 17;
    let akita = Akita::new(&other, &SEED).unwrap();
    assert!(
        akita
            .verify(&CONTEXT, &i.commitment, &i.point, &i.value, &proof)
            .is_err()
    );
    // And under another subring: d_car = 32 with a family of degree 32, whose proofs have the
    // same shape.
    let mut other = two_levels();
    other.levels[0].method = OpeningMethod::Packing { d_car: 32 };
    other.levels[0].family = crate::challenges::Family::new(32, 8, 4).unwrap();
    let akita = Akita::new(&other, &SEED).unwrap();
    assert_eq!(akita.proof_bytes(), i.akita.proof_bytes());
    assert!(
        akita
            .verify(&CONTEXT, &i.commitment, &i.point, &i.value, &proof)
            .is_err()
    );
    // And under another setup seed.
    let akita = Akita::new(&two_levels(), &[43; 32]).unwrap();
    assert!(
        akita
            .verify(&CONTEXT, &i.commitment, &i.point, &i.value, &proof)
            .is_err()
    );
}

/// Openings at compressed levels: the root's commitment and every compressed payload take 32
/// residues, 128 bytes, and the proofs verify, with the compression stopping after the root, after
/// the second level, or not at all.
#[test]
fn compressed_levels_prove_and_verify() {
    for (schedule, seed) in [
        (two_levels(), 21),
        (three_levels(true), 22),
        (three_levels(false), 23),
        (four_levels([true, false]), 30),
        (four_levels([true, true]), 31),
    ] {
        let i = instance(&schedule, seed);
        assert_eq!(i.commitment.payload().len() * 4, 128);
        let proof = i.prove(Cheat::None).unwrap();
        i.akita
            .verify(&CONTEXT, &i.commitment, &i.point, &i.value, &proof)
            .unwrap();
        for (h, (level, fold)) in schedule.levels.iter().zip(&proof.folds).enumerate() {
            let opening = if level.compressed {
                32
            } else {
                level.n_d * level.d_d
            };
            assert_eq!(fold.opening.len(), opening, "fold {h}");
            match schedule.levels.get(h + 1) {
                Some(next) if next.compressed => assert_eq!(fold.next.len(), 32, "fold {h}"),
                Some(next) => assert_eq!(fold.next.len(), next.slices * next.n_b * next.d_b),
                None => {}
            }
        }
        // Another value or a commitment to another polynomial is rejected.
        let field = &i.akita.ctx.field;
        let other = field.add(&i.value, &field.one());
        assert!(
            i.akita
                .verify(&CONTEXT, &i.commitment, &i.point, &other, &proof)
                .is_err()
        );
        let (commitment, _) = i.akita.commit(&residues(seed + 1, 1 << 12)).unwrap();
        assert!(
            i.akita
                .verify(&CONTEXT, &commitment, &i.point, &i.value, &proof)
                .is_err()
        );
    }
}

#[test]
fn every_message_is_bound_on_compressed_levels() {
    for schedule in [three_levels(true), four_levels([true, true])] {
        let i = instance(&schedule, 25);
        let proof = i.prove(Cheat::None).unwrap();
        assert!(i.accepts(&proof));
        tamper_folds(&i, &proof);
    }
}

/// A changed coordinate of a compressed commitment is rejected, and so is a compressed payload
/// of another length.
#[test]
fn every_coordinate_of_a_compressed_commitment_is_bound() {
    let i = instance(&two_levels(), 26);
    let proof = i.prove(Cheat::None).unwrap();
    for at in [0, 13, 31] {
        let mut payload = i.commitment.payload.clone();
        bump_residue(&mut payload[at]);
        let commitment = Commitment { payload };
        assert!(
            i.akita
                .verify(&CONTEXT, &commitment, &i.point, &i.value, &proof)
                .is_err(),
            "coordinate {at}"
        );
    }
    let mut payload = i.commitment.payload.clone();
    payload.push(0);
    let verdict = i.akita.verify(
        &CONTEXT,
        &Commitment { payload },
        &i.point,
        &i.value,
        &proof,
    );
    assert!(matches!(verdict, Err(VerifyError::Malformed(_))));
}

/// The cheats of the earlier tests at levels compressed throughout: an out-of-range response
/// digit, a wrong quotient and a false value are rejected where they are made.
#[test]
fn the_checks_hold_at_compressed_levels() {
    for (schedule, levels) in [(three_levels(true), 2), (four_levels([true, true]), 3)] {
        let i = instance(&schedule, 27);
        for h in 0..levels {
            let verdict = i.verdict(&i.prove(Cheat::Digit(h)).unwrap());
            assert!(
                fails_at(verdict.clone(), &format!("fold {h}: a range stage"))
                    || fails_at(verdict.clone(), &format!("fold {h}: the last range stage")),
                "fold {h} of {levels}: {verdict:?}"
            );
            let verdict = i.verdict(&i.prove(Cheat::Quotient(h)).unwrap());
            assert!(
                fails_at(verdict.clone(), &format!("fold {h}: the fused sum-check")),
                "fold {h} of {levels}: {verdict:?}"
            );
        }
        let mut i = i;
        let field = &i.akita.ctx.field;
        i.value = field.add(&i.value, &field.one());
        let verdict = i.verdict(&i.prove(Cheat::Value(0)).unwrap());
        assert!(
            fails_at(verdict.clone(), "fold 0: the fused sum-check"),
            "{verdict:?}"
        );
    }
}

/// A chain whose first digits are not binary but recompose its image (`Cheat::Binary`), with
/// every relation row holding and every digit in the range: the binariness term of the fused
/// sum-check rejects it, for the root's commitment, a successor's commitment and the opening
/// chains.
#[test]
fn the_binariness_check_rejects_chain_digits_that_are_not_binary() {
    for (schedule, h, path) in [
        (two_levels(), 0, Path::Outer),
        (two_levels(), 0, Path::Opening),
        (three_levels(true), 1, Path::Outer),
        (three_levels(true), 1, Path::Opening),
        (four_levels([true, true]), 2, Path::Outer),
        (four_levels([true, true]), 2, Path::Opening),
    ] {
        let cheat = Cheat::Binary(h, path);
        let i = instance_with(&schedule, 28, cheat);
        let proof = i.prove(cheat).unwrap();
        let verdict = i.verdict(&proof);
        assert!(
            fails_at(verdict.clone(), &format!("fold {h}: the fused sum-check")),
            "fold {h}, {path:?}: {verdict:?}"
        );
    }
}

/// The root at the largest image of Table 10, packed by coefficients with the paper's subring
/// family [`D64`] at $d_{car} = 64$ and $d_A = 512$ ($h_{car} = 2$): the outer image has $S_B n_B
/// d_B = 8 \cdot 256 = 2048$ residues, 8 KiB, the first map of its chain takes $m_1 = 1024$
/// elements of degree 64, as in the paper's estimate, and the commitment is 128 bytes. The opening
/// verifies.
#[test]
fn a_commitment_takes_128_bytes_at_the_largest_image() {
    let level = Level {
        d_a: 512,
        method: OpeningMethod::Packing { d_car: 64 },
        n_a: 1,
        block: 1,
        b_open: 16,
        d_b: 256,
        n_b: 1,
        slices: 8,
        family: D64,
        b_fold: 16,
        fold_digits: 4,
        d_d: 256,
        n_d: 1,
        b_quot: 16,
        b_range: 16,
        nonces: 16,
        compressed: true,
    };
    // The successor witness has 2^18 entries, in 64 terminal blocks of 64 elements.
    let schedule = Schedule {
        variables: 12,
        base: 16,
        levels: vec![level],
        terminal: Terminal {
            block: 64,
            ..terminal(1, 64, 16)
        },
    };
    let plan = schedule.plan().unwrap();
    let [outer, _] = plan.folds[0].chains().unwrap();
    assert_eq!(outer.source(), 2048);
    assert_eq!(outer.stages[0].width, 1024);
    assert_eq!(plan.folds[0].input.partial_width(), 256);
    assert_eq!(plan.terminal.input.blocks, 64);
    let i = instance(&schedule, 29);
    assert_eq!(i.commitment.payload().len() * 4, 128);
    let proof = i.prove(Cheat::None).unwrap();
    assert!(i.accepts(&proof));
}
