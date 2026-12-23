use super::*;
use crate::field::P32;
use crate::testing::{SEED, points, residues, three_levels, two_levels};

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
    let akita = Akita::new(schedule, &SEED).unwrap();
    let f = residues(seed, 1 << schedule.variables);
    let point = points(seed + 100, schedule.variables);
    let value = akita.evaluate(&f, &point).unwrap();
    let (commitment, opening) = akita.commit(&f).unwrap();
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
    // 8 blocks of 8 elements, each of 8 digits of base 16.
    assert_eq!((fold.input.blocks, fold.input.width), (8, 64));
    // 4 blocks of 2 rows, 2 native blocks and 8 digits per slice.
    assert_eq!(fold.outer().width, 128);
    assert_eq!(fold.d_width, 128);
    // z: 64 * 4 * 64, e: 8 * 64 * 8, t: 8 * 2 * 64 * 8, quotients: 8 * (64 + 2 * 64 + 4 * 32 +
    // 2 * 32).
    assert_eq!(fold.layout.len, 16384 + 4096 + 8192 + 3072);
    assert_eq!(fold.layout.variables, 15);
    assert_eq!(
        (fold.layout.relation_rows, fold.layout.row_variables),
        (10, 4)
    );
    assert_eq!(plan.terminal.input.blocks, 16);
    assert_eq!(plan.setup_len, 8192);
    let plan = three_levels().plan().unwrap();
    assert_eq!(plan.folds[0].layout.len, 16384 + 4096 + 4096 + 8 * 224);
    assert_eq!(plan.folds[1].input.blocks, 32);
    // z: 16 * 6 * 64, e and t: 32 * 64 * 11, quotients: 11 * 6 * 64.
    assert_eq!(plan.folds[1].layout.len, 6144 + 2 * 22528 + 4224);
    assert_eq!(plan.terminal.input.variables, 16);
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

#[test]
fn three_levels_prove_and_verify() {
    let i = instance(&three_levels(), 3);
    let proof = i.prove(Cheat::None).unwrap();
    assert_eq!(proof.folds.len(), 2);
    assert!(i.accepts(&proof));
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
        for y in 0..DEGREE {
            case(format!("tensor partial {y}"), &|f| {
                bump(&mut f.tensor.partials[y])
            });
        }
        for r in [0, fold.tensor.sumcheck.rounds.len() - 1] {
            for c in 0..2 {
                case(format!("tensor round {r}, element {c}"), &|f| {
                    bump(&mut f.tensor.sumcheck.rounds[r][c])
                });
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
    let i = instance(&three_levels(), 11);
    let proof = i.prove(Cheat::None).unwrap();
    let malformed = |p: &Proof| matches!(i.verdict(p), Err(VerifyError::Malformed(_)));
    let mut bad = proof.clone();
    bad.folds.pop();
    assert!(malformed(&bad), "a fold missing");
    let mut bad = proof.clone();
    bad.folds[1].tensor.partials.pop();
    assert!(malformed(&bad), "three column partials");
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
fn every_message_is_bound_on_three_levels() {
    let i = instance(&three_levels(), 6);
    let proof = i.prove(Cheat::None).unwrap();
    assert!(i.accepts(&proof));
    tamper_folds(&i, &proof);
}

/// A response digit out of the range, with the response unchanged: every relation holds, and
/// the range check of that fold rejects.
#[test]
fn the_range_check_rejects_an_out_of_range_digit() {
    for (schedule, levels) in [(two_levels(), 1), (three_levels(), 2)] {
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
    for (schedule, levels) in [(two_levels(), 1), (three_levels(), 2)] {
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

/// A false value at the root with column partials that pass their check: the tensor
/// reduction's final value is then not theta times the packed polynomial, and the scalar row
/// makes the fused sum-check of the root fold reject.
#[test]
fn a_false_value_is_rejected_by_the_scalar_row() {
    for schedule in [two_levels(), three_levels()] {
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
    with(&|s| s.levels[0].d_b = 128);
    with(&|s| s.levels[0].d_d = 3);
    with(&|s| s.levels[0].block = 6);
    with(&|s| s.levels[0].block = 128);
    with(&|s| s.levels[0].slices = 3);
    with(&|s| s.levels[0].slices = 16);
    with(&|s| s.levels[0].family = crate::challenges::D128);
    with(&|s| s.levels[0].b_range = 12);
    with(&|s| s.levels[0].b_fold = 32);
    with(&|s| s.levels[0].b_open = 6);
    with(&|s| s.levels[0].nonces = 0);
    with(&|s| s.variables = 8);
    with(&|s| s.base = 1);
    with(&|s| s.terminal.block = 1024);
    with(&|s| s.terminal.bound = P32);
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
    // And under another setup seed.
    let akita = Akita::new(&two_levels(), &[43; 32]).unwrap();
    assert!(
        akita
            .verify(&CONTEXT, &i.commitment, &i.point, &i.value, &proof)
            .is_err()
    );
}
