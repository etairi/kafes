use super::*;
use crate::field::{DEGREE, E, p32};
use crate::fs::Fs;
use kafes_sampling::ShakePrg;
use kafes_sampling::uniform::{uniform_below, uniform_mod_q};

type F = Fqk<DEGREE>;

/// A stream of test randomness.
fn prg(seed: u64) -> ShakePrg {
    let mut key = [0u8; 32];
    key[..8].copy_from_slice(&seed.to_le_bytes());
    ShakePrg::new(&key, b"kafes-akita/test/sumcheck", 0)
}

fn elements(field: &F, rng: &mut ShakePrg, count: usize) -> Vec<E> {
    uniform_mod_q(rng, field.modulus(), count * DEGREE)
        .unwrap()
        .as_chunks::<DEGREE>()
        .0
        .iter()
        .map(|c| Ext(*c))
        .collect()
}

/// A random summand over `mu` variables of degree exactly `degree` (at least one term has
/// `degree` factors), with 1 to 4 tables and 1 to 4 terms, factors repeated at random.
fn summand(field: &F, rng: &mut ShakePrg, mu: usize, degree: usize) -> Summand<DEGREE> {
    let tables_count = 1 + uniform_below(rng, 4).unwrap() as usize;
    let tables = (0..tables_count)
        .map(|_| elements(field, rng, 1 << mu))
        .collect();
    let terms_count = 1 + uniform_below(rng, 4).unwrap() as usize;
    let terms = (0..terms_count)
        .map(|t| {
            let len = if t == 0 {
                degree
            } else {
                uniform_below(rng, degree as u64 + 1).unwrap() as usize
            };
            Term {
                coefficient: elements(field, rng, 1)[0],
                factors: (0..len)
                    .map(|_| uniform_below(rng, tables_count as u64).unwrap() as usize)
                    .collect(),
            }
        })
        .collect();
    Summand::new(tables, terms).unwrap()
}

/// $\widetilde{eq}(\tau, x)$ at the Boolean point of address $x$, bit by bit.
fn eq_at(field: &F, tau: &[E], x: usize) -> E {
    tau.iter().enumerate().fold(field.one(), |acc, (j, t)| {
        let factor = if (x >> j) & 1 == 1 {
            *t
        } else {
            field.sub(&field.one(), t)
        };
        field.mul(&acc, &factor)
    })
}

/// The claim by brute force: $\sum_x p(x)$, or $\sum_x \widetilde{eq}(\tau, x) p(x)$.
fn brute_force(field: &F, shape: &Shape<DEGREE>, s: &Summand<DEGREE>) -> E {
    (0..1usize << s.variables()).fold(field.zero(), |acc, x| {
        let p = s.value(field, x);
        let term = match &shape.eq {
            None => p,
            Some(tau) => field.mul(&eq_at(field, tau, x), &p),
        };
        field.add(&acc, &term)
    })
}

/// The values of the tables at a point, each by the inner product with the eq table (not by the
/// prover's folds).
fn direct(field: &F, s: &Summand<DEGREE>, point: &[E]) -> Vec<E> {
    let eq = mle::eq_table(field, point);
    s.tables()
        .iter()
        .map(|t| mle::inner(field, t, &eq))
        .collect()
}

/// The shape of `format` (0 standard, 1 equality-factored) over `mu` variables.
fn shape_of(field: &F, rng: &mut ShakePrg, format: u8, mu: usize, degree: usize) -> Shape<DEGREE> {
    match format {
        0 => Shape::standard(mu, degree),
        _ => Shape::eq_factored(elements(field, rng, mu), degree),
    }
}

/// Proves and verifies a random instance, checks the reduction against direct evaluation, and
/// returns it with the proof for further tampering.
struct Instance {
    shape: Shape<DEGREE>,
    summand: Summand<DEGREE>,
    claim: E,
    proof: Proof<DEGREE>,
    opening: Opening<DEGREE>,
}

fn instance(field: &F, seed: u64, format: u8, mu: usize, degree: usize) -> Instance {
    let mut rng = prg(seed);
    let shape = shape_of(field, &mut rng, format, mu, degree);
    let summand = summand(field, &mut rng, mu, shape.summand_degree());
    let claim = brute_force(field, &shape, &summand);
    let mut fs = Fs::new(&[7; 32]);
    let (proof, opening) = prove(field, &mut fs, &shape, &claim, summand.clone()).unwrap();
    Instance {
        shape,
        summand,
        claim,
        proof,
        opening,
    }
}

/// Whether the verifier, run on `proof` for `claim`, ends with a reduction that the summand's
/// tables satisfy at its point (the full check of a sum-check, with the tables known).
fn accepts(field: &F, i: &Instance, claim: &E, proof: &Proof<DEGREE>) -> bool {
    let mut fs = Fs::new(&[7; 32]);
    let Ok(reduction) = verify(field, &mut fs, &i.shape, claim, proof) else {
        return false;
    };
    let values = direct(field, &i.summand, &reduction.point);
    combine(field, i.summand.terms(), &values).unwrap() == reduction.value
}

#[test]
fn honest_proofs_verify_and_reduce_to_the_tables_at_the_point() {
    let field = p32().unwrap();
    let mut seed = 0;
    for format in [0u8, 1] {
        for degree in [1usize, 2, 3, 5] {
            for mu in [0usize, 1, 2, 3, 6, 9] {
                seed += 1;
                let i = instance(&field, seed, format, mu, degree);
                let what = format!("format {format}, degree {degree}, mu {mu}");
                assert_eq!(i.proof.rounds.len(), mu, "{what}");
                for message in &i.proof.rounds {
                    assert_eq!(message.len(), i.shape.message_len(), "{what}");
                }
                // The verifier finds the prover's point and value, from the same transcript.
                let mut prover_fs = Fs::new(&[7; 32]);
                prove(
                    &field,
                    &mut prover_fs,
                    &i.shape,
                    &i.claim,
                    i.summand.clone(),
                )
                .unwrap();
                let mut verifier_fs = Fs::new(&[7; 32]);
                let reduction =
                    verify(&field, &mut verifier_fs, &i.shape, &i.claim, &i.proof).unwrap();
                assert_eq!(reduction, i.opening.reduction, "{what}");
                assert_eq!(prover_fs.digest(), verifier_fs.digest(), "{what}");
                // The prover's table values are the tables' extensions at the point, and the
                // summand at them is the reduced claim.
                let values = direct(&field, &i.summand, &reduction.point);
                assert_eq!(i.opening.evaluations, values, "{what}");
                assert_eq!(
                    combine(&field, i.summand.terms(), &values).unwrap(),
                    reduction.value,
                    "{what}"
                );
            }
        }
    }
}

/// The round polynomial of round 0 by its definition, at a node $t$: $\sum_y p(t, y)$ or $\sum_y
/// \widetilde{eq}(\tau_{>0}, y) p(t, y)$, with every table extended linearly in variable 0.
fn first_round_at(field: &F, shape: &Shape<DEGREE>, s: &Summand<DEGREE>, t: u64) -> E {
    let t = field.from_base(t);
    let pairs = 1usize << (s.variables() - 1);
    (0..pairs).fold(field.zero(), |acc, y| {
        let values: Vec<E> = s
            .tables()
            .iter()
            .map(|f| {
                let (a, b) = (f[2 * y], f[2 * y + 1]);
                field.add(&a, &field.mul(&t, &field.sub(&b, &a)))
            })
            .collect();
        let p = combine(field, s.terms(), &values).unwrap();
        let term = match &shape.eq {
            None => p,
            Some(tau) => field.mul(&eq_at(field, &tau[1..], y), &p),
        };
        field.add(&acc, &term)
    })
}

/// $\sum_k c_k t^k$.
fn eval(field: &F, coefficients: &[E], t: u64) -> E {
    let t = field.from_base(t);
    coefficients
        .iter()
        .rev()
        .fold(field.zero(), |acc, c| field.add(&field.mul(&acc, &t), c))
}

#[test]
fn messages_are_the_papers_two_formats() {
    let field = p32().unwrap();
    for (format, degree) in [(0u8, 2usize), (0, 3), (0, 5), (1, 2), (1, 3), (1, 5)] {
        let i = instance(&field, 1000 + degree as u64, format, 5, degree);
        let message = &i.proof.rounds[0];
        let full: Vec<E> = match &i.shape.eq {
            // (s_0, s_2, ..., s_l): the linear coefficient is the one left out.
            None => {
                let rest = message[1..]
                    .iter()
                    .fold(field.zero(), |a, b| field.add(&a, b));
                let s1 = field.sub(
                    &field.sub(&i.claim, &field.add(&message[0], &message[0])),
                    &rest,
                );
                [vec![message[0], s1], message[1..].to_vec()].concat()
            }
            // (q_1, ..., q_{l-1}): the constant coefficient is the one left out.
            Some(tau) => {
                let rest = message.iter().fold(field.zero(), |a, b| field.add(&a, b));
                let q0 = field.sub(&i.claim, &field.mul(&tau[0], &rest));
                [vec![q0], message.clone()].concat()
            }
        };
        // The polynomial has the degree of the format and the values of the definition.
        let want_len = if format == 0 { degree + 1 } else { degree };
        assert_eq!(full.len(), want_len);
        for t in 0..=degree as u64 + 1 {
            assert_eq!(
                eval(&field, &full, t),
                first_round_at(&field, &i.shape, &i.summand, t),
                "format {format}, degree {degree}, node {t}"
            );
        }
    }
}

#[test]
fn variable_j_is_bit_j_of_the_address() {
    let field = p32().unwrap();
    let mu = 6;
    // f(x) = x, whose extension is sum_j 2^j r_j for little-endian addresses.
    let identity: Vec<E> = (0..1u64 << mu).map(|x| field.from_base(x)).collect();
    let s = Summand::new(
        vec![identity],
        vec![Term {
            coefficient: field.one(),
            factors: vec![0],
        }],
    )
    .unwrap();
    let claim = field.from_base((0..1u64 << mu).sum());
    let shape = Shape::standard(mu, 1);
    let (_, opening) = prove(&field, &mut Fs::new(&[1; 32]), &shape, &claim, s).unwrap();
    let want = opening
        .reduction
        .point
        .iter()
        .enumerate()
        .fold(field.zero(), |acc, (j, r)| {
            field.add(&acc, &field.scale(r, 1 << j))
        });
    assert_eq!(opening.evaluations[0], want);
    assert_eq!(opening.reduction.value, want);
    // The equality-factored format with p = 1 sums the eq table, which is 1.
    let mut rng = prg(5);
    let tau = elements(&field, &mut rng, mu);
    let one = Summand::new(
        vec![vec![field.zero(); 1 << mu]],
        vec![Term {
            coefficient: field.one(),
            factors: vec![],
        }],
    )
    .unwrap();
    let shape = Shape::eq_factored(tau, 1);
    let (proof, opening) =
        prove(&field, &mut Fs::new(&[1; 32]), &shape, &field.one(), one).unwrap();
    assert!(proof.rounds.iter().all(Vec::is_empty));
    assert_eq!(opening.reduction.value, field.one());
}

#[test]
fn every_tampered_message_is_caught() {
    let field = p32().unwrap();
    for (format, degree) in [(0u8, 2usize), (0, 3), (0, 5), (1, 3), (1, 5)] {
        let i = instance(&field, 2000 + degree as u64, format, 4, degree);
        assert!(accepts(&field, &i, &i.claim, &i.proof));
        // A false claim with the honest messages.
        let false_claim = field.add(&i.claim, &field.one());
        assert!(!accepts(&field, &i, &false_claim, &i.proof), "the claim");
        // Each coefficient of each round, in each coordinate.
        for j in 0..i.proof.rounds.len() {
            for c in 0..i.proof.rounds[j].len() {
                for coordinate in 0..DEGREE {
                    let mut proof = i.proof.clone();
                    let x = &mut proof.rounds[j][c];
                    x.0[coordinate] = (x.0[coordinate] + 1) % field.modulus();
                    assert!(
                        !accepts(&field, &i, &i.claim, &proof),
                        "format {format}, degree {degree}: round {j}, coefficient {c}, \
                         coordinate {coordinate}"
                    );
                }
            }
        }
    }
}

#[test]
fn malformed_proofs_are_rejected() {
    let field = p32().unwrap();
    let i = instance(&field, 3000, 0, 3, 3);
    let check = |proof: &Proof<DEGREE>| {
        let mut fs = Fs::new(&[7; 32]);
        verify(&field, &mut fs, &i.shape, &i.claim, proof)
    };
    let mut fewer = i.proof.clone();
    fewer.rounds.pop();
    assert!(matches!(check(&fewer), Err(VerifyError::Malformed(_))));
    let mut more = i.proof.clone();
    more.rounds.push(i.proof.rounds[0].clone());
    assert!(matches!(check(&more), Err(VerifyError::Malformed(_))));
    let mut short = i.proof.clone();
    short.rounds[1].pop();
    assert!(matches!(check(&short), Err(VerifyError::Malformed(_))));
    let mut long = i.proof.clone();
    long.rounds[2].push(field.one());
    assert!(matches!(check(&long), Err(VerifyError::Malformed(_))));
    let mut unreduced = i.proof.clone();
    unreduced.rounds[0][0].0[0] += field.modulus();
    assert!(matches!(check(&unreduced), Err(VerifyError::Malformed(_))));
    // A shape that the engine does not take.
    let mut fs = Fs::new(&[7; 32]);
    let zero = Shape::standard(3, 0);
    assert!(matches!(
        verify(&field, &mut fs, &zero, &i.claim, &i.proof),
        Err(VerifyError::Error(Error::Parameter(_)))
    ));
}

#[test]
fn the_prover_refuses_false_claims_and_wrong_shapes() {
    let field = p32().unwrap();
    for format in [0u8, 1] {
        for mu in [0usize, 3] {
            let i = instance(&field, 4000 + mu as u64, format, mu, 3);
            let false_claim = field.add(&i.claim, &field.one());
            let mut fs = Fs::new(&[7; 32]);
            assert!(matches!(
                prove(&field, &mut fs, &i.shape, &false_claim, i.summand.clone()),
                Err(Error::Protocol(_))
            ));
        }
    }
    let i = instance(&field, 4100, 0, 3, 3);
    let mut fs = Fs::new(&[7; 32]);
    // A summand of degree 3 for a shape of degree 2, and one over 3 variables for 4 rounds.
    assert!(matches!(
        prove(
            &field,
            &mut fs,
            &Shape::standard(3, 2),
            &i.claim,
            i.summand.clone()
        ),
        Err(Error::Parameter(_))
    ));
    assert!(matches!(
        prove(
            &field,
            &mut fs,
            &Shape::standard(4, 3),
            &i.claim,
            i.summand.clone()
        ),
        Err(Error::Shape(_))
    ));
    // The equality-factored format of degree 3 takes a summand of degree 2 at most.
    assert!(matches!(
        prove(
            &field,
            &mut fs,
            &Shape::eq_factored(vec![field.one(); 3], 3),
            &i.claim,
            i.summand.clone()
        ),
        Err(Error::Parameter(_))
    ));
    // Malformed summands.
    assert!(matches!(
        Summand::<DEGREE>::new(vec![], vec![]),
        Err(Error::Shape(_))
    ));
    assert!(matches!(
        Summand::new(vec![vec![field.one(); 4], vec![field.one(); 8]], vec![]),
        Err(Error::Shape(_))
    ));
    assert!(matches!(
        Summand::new(vec![vec![field.one(); 3]], vec![]),
        Err(Error::Shape(_))
    ));
    assert!(matches!(
        Summand::new(
            vec![vec![field.one(); 4]],
            vec![Term {
                coefficient: field.one(),
                factors: vec![1]
            }]
        ),
        Err(Error::Shape(_))
    ));
}

#[test]
fn a_lower_degree_summand_pads_its_messages_with_zeros() {
    let field = p32().unwrap();
    let mut rng = prg(77);
    let s = summand(&field, &mut rng, 4, 2);
    let shape = Shape::standard(4, 5);
    let claim = brute_force(&field, &shape, &s);
    let (proof, opening) = prove(&field, &mut Fs::new(&[3; 32]), &shape, &claim, s).unwrap();
    for message in &proof.rounds {
        // (s_0, s_2, s_3, s_4, s_5) of a quadratic: s_3 = s_4 = s_5 = 0.
        assert_eq!(message.len(), 5);
        assert!(message[2..].iter().all(|x| field.is_zero(x)));
    }
    let reduction = verify(&field, &mut Fs::new(&[3; 32]), &shape, &claim, &proof).unwrap();
    assert_eq!(reduction, opening.reduction);
}
