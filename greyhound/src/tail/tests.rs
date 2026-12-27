use super::*;
use kafes_math::Fqk;

/// A 53.3-bit prime, 5 mod 8.
const Q53: u64 = 10916536653611741;
/// A 56.4-bit prime (57 bits long), 5 mod 8.
const Q56: u64 = 93266870910952069;

fn digits(vars: usize, seed: u64) -> Vec<i8> {
    let mut prg = ShakePrg::new(&[seed as u8; 32], b"tail digits", seed);
    (0..1usize << vars)
        .map(|_| (prg.next_u32() % 16) as i8 - 8)
        .collect()
}

fn point<const K: usize>(field: &Fqk<K>, vars: usize, seed: u64) -> Vec<Ext<K>> {
    let mut prg = ShakePrg::new(&[seed as u8; 32], b"tail point", seed);
    let q = field.modulus();
    (0..vars)
        .map(|_| Ext(core::array::from_fn(|_| prg.next_u64() % q)))
        .collect()
}

/// $\sum_x d_x \widetilde{eq}(x, \mathbf a)$ directly.
fn value<const K: usize>(field: &Fqk<K>, digits: &[i8], point: &[Ext<K>]) -> Ext<K> {
    let eq = eq_table(field, point);
    let zq = field.zq();
    digits.iter().zip(&eq).fold(field.zero(), |acc, (d, e)| {
        field.add(&acc, &field.scale(e, zq.from_i64(i64::from(*d))))
    })
}

/// $\widetilde{eq}(x, \mathbf a) = \prod_j (a_j x_j + (1 - a_j)(1 - x_j))$ from the product
/// formula alone, with $x_1$ the most significant of the $n$ bits of `x`.
fn eq_at<const K: usize>(field: &Fqk<K>, x: usize, point: &[Ext<K>]) -> Ext<K> {
    let n = point.len();
    point.iter().enumerate().fold(field.one(), |acc, (j, a)| {
        let factor = if (x >> (n - 1 - j)) & 1 == 1 {
            *a
        } else {
            field.sub(&field.one(), a)
        };
        field.mul(&acc, &factor)
    })
}

/// The value by the split point, for a table $t$ of $2^n$ canonical residues:
/// $\sum_u r_u \sum_l c_l t_{uw + l}$ with $r_u = \widetilde{eq}(u, \cdot)$ at the first half of the
/// point (rows) and $c_l = \widetilde{eq}(l, \cdot)$ at the second half ($w$ columns), each from
/// [`eq_at`].
fn split_evaluation<const K: usize>(field: &Fqk<K>, table: &[u64], point: &[Ext<K>]) -> Ext<K> {
    assert_eq!(table.len(), 1 << point.len());
    let (a_u, a_l) = point.split_at(point.len() / 2);
    let rows: Vec<Ext<K>> = (0..1 << a_u.len()).map(|u| eq_at(field, u, a_u)).collect();
    let cols: Vec<Ext<K>> = (0..1 << a_l.len()).map(|l| eq_at(field, l, a_l)).collect();
    let width = cols.len();
    rows.iter().enumerate().fold(field.zero(), |acc, (u, eu)| {
        let row = cols.iter().enumerate().fold(field.zero(), |acc, (l, el)| {
            field.add(&acc, &field.scale(el, table[u * width + l]))
        });
        field.add(&acc, &field.mul(eu, &row))
    })
}

/// The value, by the tail's [`eq_table`], equals the evaluation by rows (the first half of the
/// point) and columns (the second half) with every $\widetilde{eq}$ factor from the product
/// formula. This checks the eq table and pins the bit order of the convention: the first
/// coordinate of the point goes with the most significant bit of the index.
#[test]
fn value_is_the_split_evaluation() {
    let field = Fqk::<4>::new(Q53).unwrap();
    for vars in [6, 7, 10, 13] {
        let d = digits(vars, vars as u64);
        let a = point(&field, vars, 100 + vars as u64);
        let table: Vec<u64> = d
            .iter()
            .map(|x| field.zq().from_i64(i64::from(*x)))
            .collect();
        let split = split_evaluation(&field, &table, &a);
        assert_eq!(value(&field, &d, &a), split, "vars {vars}");
    }
}

/// The tables, commitments, openings and claims of a batch over $\mathbb F_{q^K}$.
struct Batch<const K: usize> {
    vars: Vec<usize>,
    digits: Vec<Vec<i8>>,
    commitments: Vec<Vec<u64>>,
    openings: Vec<TailOpening>,
    points: Vec<Vec<Ext<K>>>,
    values: Vec<Ext<K>>,
}

impl<const K: usize> Batch<K> {
    fn new(params: &TailParams, field: &Fqk<K>, vars: &[usize], seed: u64) -> Self {
        let digits: Vec<Vec<i8>> = vars
            .iter()
            .enumerate()
            .map(|(t, v)| self::digits(*v, seed + t as u64))
            .collect();
        Self::with_tables(params, field, vars, digits, seed)
    }

    fn with_tables(
        params: &TailParams,
        field: &Fqk<K>,
        vars: &[usize],
        digits: Vec<Vec<i8>>,
        seed: u64,
    ) -> Self {
        let (commitments, openings): (Vec<_>, Vec<_>) = vars
            .iter()
            .zip(&digits)
            .map(|(v, d)| params.commit(*v, d).unwrap())
            .unzip();
        let points: Vec<Vec<Ext<K>>> = vars
            .iter()
            .enumerate()
            .map(|(t, v)| point(field, *v, 50 + seed + t as u64))
            .collect();
        let values = digits
            .iter()
            .zip(&points)
            .map(|(d, a)| value(field, d, a))
            .collect();
        Self {
            vars: vars.to_vec(),
            digits,
            commitments,
            openings,
            points,
            values,
        }
    }

    fn claims(&self) -> Vec<Claim<'_, K>> {
        (0..self.vars.len())
            .map(|t| Claim {
                vars: self.vars[t],
                commitment: &self.commitments[t],
                point: &self.points[t],
                value: self.values[t],
            })
            .collect()
    }

    fn prove(&self, params: &TailParams, field: &Fqk<K>, digits: &[Vec<i8>]) -> Result<Vec<u64>> {
        self.prove_in(params, field, digits, &[9u8; 32])
    }

    fn prove_in(
        &self,
        params: &TailParams,
        field: &Fqk<K>,
        digits: &[Vec<i8>],
        context: &[u8; 32],
    ) -> Result<Vec<u64>> {
        let claims = self.claims();
        let prover: Vec<ProverClaim<'_, K>> = (0..self.vars.len())
            .map(|t| ProverClaim {
                claim: claims[t],
                digits: &digits[t],
                opening: &self.openings[t],
            })
            .collect();
        params.prove(field, &prover, context)
    }
}

/// Tables whose columns are all equal: all -8, and -8, 7 alternating.
fn degenerate(vars: usize, alternating: bool) -> Vec<i8> {
    (0..1usize << vars)
        .map(|x| if alternating && x % 2 == 1 { 7 } else { -8 })
        .collect()
}

/// The restart path: with the first three attempts forced to restart, a batch of all -8
/// tables proves at attempt 3 and verifies. Another attempt number in the honest proof fails
/// verification, and a number of 64 or more, or any other high bit of the length word, is an
/// encoding error.
#[test]
fn restarts_and_the_attempt_number() {
    for q in [Q53, Q56] {
        let field = Fqk::<4>::new(q).unwrap();
        let vars = [13, 10, 8];
        let params = TailParams::new(q, &vars, 8, 100, [4u8; 32])
            .unwrap()
            .with_forced_restarts(3);
        let tables: Vec<Vec<i8>> = vars.iter().map(|v| degenerate(*v, false)).collect();
        let batch = Batch::with_tables(&params, &field, &vars, tables.clone(), 60);
        let proof = batch.prove(&params, &field, &tables).unwrap();
        let at = params.length_word();
        assert_eq!(proof[at] >> ATTEMPT_SHIFT, 3);
        let claims = batch.claims();
        params.verify(&field, &claims, &proof, &[9u8; 32]).unwrap();
        for attempt in [0u64, 2, 4, 63] {
            let mut p = proof.clone();
            p[at] = (p[at] & ((1 << ATTEMPT_SHIFT) - 1)) | (attempt << ATTEMPT_SHIFT);
            assert!(
                params.verify(&field, &claims, &p, &[9u8; 32]).is_err(),
                "attempt {attempt}"
            );
        }
        for high in [64u64 << ATTEMPT_SHIFT, 1 << 54, 1 << 63] {
            let mut p = proof.clone();
            p[at] |= high;
            assert!(
                matches!(
                    params.verify(&field, &claims, &p, &[9u8; 32]),
                    Err(Error::Encoding)
                ),
                "high bits {high:#x}"
            );
        }
    }
}

/// Degenerate tables (all -8, and -8, 7 alternating) prove and verify in several contexts.
#[test]
fn degenerate_tables_prove_and_verify() {
    let field = Fqk::<4>::new(Q53).unwrap();
    let vars = [14, 10, 8];
    let params = TailParams::new(Q53, &vars, 8, 100, [2u8; 32]).unwrap();
    for alternating in [false, true] {
        let tables: Vec<Vec<i8>> = vars.iter().map(|v| degenerate(*v, alternating)).collect();
        let batch = Batch::with_tables(&params, &field, &vars, tables.clone(), 70);
        for c in 0..4u8 {
            let context = [c; 32];
            let proof = batch.prove_in(&params, &field, &tables, &context).unwrap();
            assert!(proof[params.length_word()] >> ATTEMPT_SHIFT < u64::from(TAIL_ATTEMPTS));
            params
                .verify(&field, &batch.claims(), &proof, &context)
                .unwrap();
        }
    }
}

/// prove() returns an error, without panicking, when all 64 attempts fail: on the binding
/// checks (with a root Hermite factor that no norm passes) and on the reserve (one word).
#[test]
fn every_attempt_failing_is_an_error() {
    let field = Fqk::<4>::new(Q53).unwrap();
    let vars = [7];
    let params = TailParams::new(Q53, &vars, 8, 100, [3u8; 32])
        .unwrap()
        .with_check_delta(1.000_000_1);
    let batch = Batch::new(&params, &field, &vars, 80);
    assert!(matches!(
        batch.prove(&params, &field, &batch.digits),
        Err(Error::Parameter(why)) if why.contains("norm")
    ));
    let params = TailParams::new(Q53, &vars, 8, 100, [3u8; 32])
        .unwrap()
        .with_reserve_words(1);
    let batch = Batch::new(&params, &field, &vars, 80);
    assert!(matches!(
        batch.prove(&params, &field, &batch.digits),
        Err(Error::Parameter(why)) if why.contains("fixed length")
    ));
}

/// A batch of three claims on tables of different sizes, in one proof, at both moduli: it
/// verifies, and is rejected for a changed value, point, commitment word, proof word, context
/// or claim order; a changed digit cannot be proven.
#[test]
fn batch_of_three_and_its_rejections() {
    for q in [Q53, Q56] {
        let field = Fqk::<4>::new(q).unwrap();
        let vars = [13, 10, 8];
        let params = TailParams::new(q, &vars, 8, 100, [4u8; 32]).unwrap();
        let batch = Batch::new(&params, &field, &vars, 20);
        let proof = batch.prove(&params, &field, &batch.digits).unwrap();
        assert_eq!(proof.len(), params.proof_words());
        let claims = batch.claims();
        params.verify(&field, &claims, &proof, &[9u8; 32]).unwrap();
        assert!(params.verify(&field, &claims, &proof, &[8u8; 32]).is_err());
        for t in 0..3 {
            let mut c = claims.clone();
            c[t].value = field.add(&c[t].value, &field.one());
            assert!(
                params.verify(&field, &c, &proof, &[9u8; 32]).is_err(),
                "value {t}"
            );
            let mut point = batch.points[t].clone();
            point[0] = field.add(&point[0], &field.one());
            let mut c = claims.clone();
            c[t].point = &point;
            assert!(
                params.verify(&field, &c, &proof, &[9u8; 32]).is_err(),
                "point {t}"
            );
            for at in [0, batch.commitments[t].len() - 1] {
                let mut com = batch.commitments[t].clone();
                com[at] ^= 1;
                let mut c = claims.clone();
                c[t].commitment = &com;
                assert!(
                    params.verify(&field, &c, &proof, &[9u8; 32]).is_err(),
                    "commitment {t}"
                );
            }
        }
        // Every region of the proof: the u2 words, the norm, the length, jali's words and the
        // padding.
        let u2_words: usize = vars.iter().map(|v| params.commitment_words(*v)).sum();
        let jali_words = ((proof[u2_words + 2] & ((1 << ATTEMPT_SHIFT) - 1)) as usize).div_ceil(8);
        let regions = [
            0,
            u2_words - 1,
            u2_words,
            u2_words + 1,
            u2_words + 2,
            u2_words + 3,
            u2_words + 3 + jali_words / 2,
            u2_words + 2 + jali_words,
            proof.len() - 1,
        ];
        for at in regions {
            for bit in [0, 63] {
                let mut p = proof.clone();
                p[at] ^= 1 << bit;
                assert!(
                    params.verify(&field, &claims, &p, &[9u8; 32]).is_err(),
                    "proof word {at} bit {bit}"
                );
            }
        }
        assert!(
            params
                .verify(&field, &claims, &proof[..proof.len() - 1], &[9u8; 32])
                .is_err()
        );
        let mut swapped = claims.clone();
        swapped.swap(1, 2);
        assert!(params.verify(&field, &swapped, &proof, &[9u8; 32]).is_err());
        // A digit that is not the committed one: no proof.
        let mut changed = batch.digits.clone();
        changed[1][5] = if changed[1][5] == 7 {
            6
        } else {
            changed[1][5] + 1
        };
        assert!(batch.prove(&params, &field, &changed).is_err());
    }
}

/// Decoders never panic: random words of the right and wrong lengths are rejected.
#[test]
fn decoders_reject_garbage() {
    let field = Fqk::<4>::new(Q53).unwrap();
    let vars = [9, 8];
    let params = TailParams::new(Q53, &vars, 8, 100, [5u8; 32]).unwrap();
    let batch = Batch::new(&params, &field, &vars, 30);
    let claims = batch.claims();
    let mut prg = ShakePrg::new(&[6u8; 32], b"garbage", 0);
    for len in [
        0,
        1,
        params.proof_words() - 1,
        params.proof_words(),
        params.proof_words() + 1,
    ] {
        for _ in 0..3 {
            let words: Vec<u64> = (0..len).map(|_| prg.next_u64()).collect();
            assert!(params.verify(&field, &claims, &words, &[1u8; 32]).is_err());
        }
    }
    // A commitment of residues of q or more, and of the wrong length.
    let mut com = batch.commitments[0].clone();
    com[0] = u64::MAX;
    let mut c = claims.clone();
    c[0].commitment = &com;
    assert!(
        params
            .verify(&field, &c, &vec![0; params.proof_words()], &[1u8; 32])
            .is_err()
    );
    let short = &batch.commitments[0][1..];
    let mut c = claims.clone();
    c[0].commitment = short;
    assert!(
        params
            .verify(&field, &c, &vec![0; params.proof_words()], &[1u8; 32])
            .is_err()
    );
    // Words round trip through the packing.
    let values: Vec<u64> = (0..100u64)
        .map(|i| i.wrapping_mul(0x9e37_79b9) % Q53)
        .collect();
    let bits = 64 - (Q53 - 1).leading_zeros();
    assert_eq!(
        unpack_words(&pack_words(values.iter().copied(), bits), bits, 100, Q53).unwrap(),
        values
    );
    // Claims that do not match the parameters, and digits beyond the bound.
    assert!(params.commit(10, &digits(10, 1)).is_err());
    assert!(params.commit(9, &vec![9i8; 1 << 9]).is_err());
    assert!(params.commit(9, &vec![0i8; 1 << 8]).is_err());
}

/// Single claims at a 48.4-bit modulus and at three moduli beyond 2^48, which jali 0.3.1 takes
/// (53.3, 56.4 and 61.1 bits).
#[test]
fn single_claims_at_moduli_of_48_to_61_bits() {
    for q in [366142346648669, Q53, Q56, 2402958527344632421] {
        let field = Fqk::<4>::new(q).unwrap();
        let params = TailParams::new(q, &[11], 8, 100, [7u8; 32]).unwrap();
        let batch = Batch::new(&params, &field, &[11], 40);
        let proof = batch.prove(&params, &field, &batch.digits).unwrap();
        params
            .verify(&field, &batch.claims(), &proof, &[9u8; 32])
            .unwrap();
    }
}

/// The ranks of every claim of a batch hold for the batch's joint norm, at lambda 100 and 115,
/// for the degrees 4 and 8.
#[test]
fn ranks_hold_for_the_joint_norm() {
    for (lambda, degree) in [(100, 4), (115, 4), (100, 8), (128, 8)] {
        let params =
            TailParams::with_degree(Q53, &[24, 20, 18], 8, lambda, [8u8; 32], degree).unwrap();
        let joint = params.joint_norm_sq();
        for s in params.shapes() {
            let sec = params.security();
            let norm = joint.sqrt();
            assert!(sis_secure(
                Q53,
                s.kappa,
                6.0 * sec.challenges.t * sec.slack * 2f64.powi(s.bu as i32) * norm,
                sec.delta
            ));
            assert!(sis_secure(Q53, s.kappa1, 2.0 * sec.slack * norm, sec.delta));
            assert_eq!(s.m * s.n * N, 1 << s.vars);
        }
        assert!(params.policy().min_block_size >= block_size(lambda).max(346));
        // The level's challenges, which cover the columns of all claims.
        let sec = params.security();
        assert_eq!(sec, Security::bits(lambda));
        assert!(sec.challenges_suffice(params.shapes().iter().map(|s| s.n).sum()));
    }
}

#[test]
fn one_claim_round_trip() {
    for q in [Q53, Q56] {
        let field = Fqk::<4>::new(q).unwrap();
        let vars = 12;
        let params = TailParams::new(q, &[vars], 8, 100, [1u8; 32]).unwrap();
        let d = digits(vars, 1);
        let (commitment, opening) = params.commit(vars, &d).unwrap();
        assert_eq!(commitment.len(), params.commitment_words(vars));
        let a = point(&field, vars, 2);
        let claim = Claim {
            vars,
            commitment: &commitment,
            point: &a,
            value: value(&field, &d, &a),
        };
        let proof = params
            .prove(
                &field,
                &[ProverClaim {
                    claim,
                    digits: &d,
                    opening: &opening,
                }],
                &[3u8; 32],
            )
            .unwrap();
        assert_eq!(proof.len(), params.proof_words());
        params.verify(&field, &[claim], &proof, &[3u8; 32]).unwrap();
        let mut wrong = claim;
        wrong.value = field.add(&claim.value, &field.one());
        assert!(params.verify(&field, &[wrong], &proof, &[3u8; 32]).is_err());
    }
}

/// The SHA-256 of a batch's commitments and proof, words in little-endian bytes, after checking
/// that the proof verifies.
fn digest<const K: usize>(
    params: &TailParams,
    field: &Fqk<K>,
    vars: &[usize],
    seed: u64,
) -> String {
    use sha2::{Digest, Sha256};
    let batch = Batch::new(params, field, vars, seed);
    let proof = batch.prove(params, field, &batch.digits).unwrap();
    params
        .verify(field, &batch.claims(), &proof, &[9u8; 32])
        .unwrap();
    let mut h = Sha256::new();
    for w in batch.commitments.iter().flatten().chain(&proof) {
        h.update(w.to_le_bytes());
    }
    h.finalize().iter().map(|b| format!("{b:02x}")).collect()
}

/// Tail proofs at fixed inputs, pinned: the SHA-256 of the commitments and the proof of a batch
/// over $\mathbb F_{q^4}$ at 100 bits, of a claim over $\mathbb F_{q^4}$ at 128 bits, and of
/// claims over $\mathbb F_{q^2}$ and $\mathbb F_q$. Regression values of this implementation and
/// of jali's LaBRADOR, not independent known answers: computed with jali 0.4.1 by version 0.2.0,
/// before parameters of degree 8. A change of the parameter rule, the transcript, the encodings,
/// the relation or jali's proofs changes them, which must then be deliberate.
#[test]
fn proofs_are_pinned() {
    const Q48: u64 = (1 << 48) - 59;
    let p100 = TailParams::new(Q53, &[12, 9], 8, 100, [11u8; 32]).unwrap();
    let p128 = TailParams::new(Q48, &[11], 8, 128, [12u8; 32]).unwrap();
    let p1 = TailParams::new(Q53, &[10], 8, 100, [13u8; 32]).unwrap();
    let got = [
        digest(&p100, &Fqk::<4>::new(Q53).unwrap(), &[12, 9], 90),
        digest(&p128, &Fqk::<4>::new(Q48).unwrap(), &[11], 91),
        digest(&p1, &Fqk::<2>::new(Q53).unwrap(), &[10], 92),
        digest(&p1, &Fqk::<1>::new(Q53).unwrap(), &[10], 93),
    ];
    let want = [
        "c634fa6e9c78e50e8cd6175362c20fcd60a91e32c8dd79a40ce8f52aca624e1d",
        "f8852ddc33e2c0f153b7e42e224d62764fe3188a7a27ca7b41fe0ab788c9ec16",
        "f18d8a0b6a4910f238a42e678891a859c81df41f034d3c6fd5ce66c45aae8bca",
        "5a25ccb2bfdfd40393c0e22ff215a543ee0ee5793b2a83384119a5315d39be8c",
    ];
    assert_eq!(got, want);
}

/// Parameters of degree 8: a batch over $\mathbb F_{q^8}$ proves and verifies at a 32-bit modulus
/// at 128 bits and at a 53-bit one at 100 bits, and is rejected for a changed value. Claims over
/// $\mathbb F_{q^4}$ prove and verify with the same parameters, the parameters of degree 4 refuse
/// claims over $\mathbb F_{q^8}$, and a proof under the parameters of one degree does not verify
/// under the other's.
#[test]
fn degree_8_batches_prove_and_verify() {
    const Q32: u64 = (1 << 32) - 99;
    for (q, lambda) in [(Q32, 128), (Q53, 100)] {
        let vars = [12, 9];
        let p8 = TailParams::with_degree(q, &vars, 8, lambda, [14u8; 32], 8).unwrap();
        let p4 = TailParams::new(q, &vars, 8, lambda, [14u8; 32]).unwrap();
        assert_eq!((p8.degree(), p4.degree()), (8, 4));
        let f8 = Fqk::<8>::new(q).unwrap();
        let batch = Batch::new(&p8, &f8, &vars, 100);
        let proof = batch.prove(&p8, &f8, &batch.digits).unwrap();
        assert_eq!(proof.len(), p8.proof_words());
        let claims = batch.claims();
        p8.verify(&f8, &claims, &proof, &[9u8; 32]).unwrap();
        let mut wrong = claims.clone();
        wrong[1].value = f8.add(&wrong[1].value, &f8.one());
        assert!(p8.verify(&f8, &wrong, &proof, &[9u8; 32]).is_err());
        // Degree 4 refuses claims over F_{q^8}, on both sides.
        let b4 = Batch::new(&p4, &f8, &vars, 100);
        assert!(matches!(
            b4.prove(&p4, &f8, &b4.digits),
            Err(Error::Parameter(_))
        ));
        assert!(matches!(
            p4.verify(&f8, &b4.claims(), &vec![0; p4.proof_words()], &[9u8; 32]),
            Err(Error::Parameter(_))
        ));
        // Claims over F_{q^4} with the parameters of degree 8, and across the two degrees.
        let f4 = Fqk::<4>::new(q).unwrap();
        let batch = Batch::new(&p8, &f4, &vars, 101);
        let proof = batch.prove(&p8, &f4, &batch.digits).unwrap();
        p8.verify(&f4, &batch.claims(), &proof, &[9u8; 32]).unwrap();
        let other = Batch::new(&p4, &f4, &vars, 101);
        let proof4 = other.prove(&p4, &f4, &other.digits).unwrap();
        p4.verify(&f4, &other.claims(), &proof4, &[9u8; 32])
            .unwrap();
        assert!(
            p8.verify(&f4, &other.claims(), &proof4, &[9u8; 32])
                .is_err()
        );
        assert!(p4.verify(&f4, &batch.claims(), &proof, &[9u8; 32]).is_err());
    }
}

/// The degrees, 1, 2, 4 or 8, and the parameters of degrees 1, 2 and 4, which are those of
/// [`TailParams::new`]: the same fields, and the pinned proof of [`proofs_are_pinned`].
#[test]
fn degrees_up_to_4_are_the_parameters_of_new() {
    for degree in [0, 3, 5, 6, 7, 9, 16] {
        assert!(matches!(
            TailParams::with_degree(Q53, &[12, 9], 8, 100, [11u8; 32], degree),
            Err(Error::Parameter(_))
        ));
    }
    let new = TailParams::new(Q53, &[12, 9], 8, 100, [11u8; 32]).unwrap();
    for degree in [1, 2, 4] {
        let p = TailParams::with_degree(Q53, &[12, 9], 8, 100, [11u8; 32], degree).unwrap();
        assert_eq!(format!("{p:?}"), format!("{new:?}"), "degree {degree}");
        assert_eq!(p.proof_words(), new.proof_words());
    }
    let p2 = TailParams::with_degree(Q53, &[12, 9], 8, 100, [11u8; 32], 2).unwrap();
    assert_eq!(
        digest(&p2, &Fqk::<4>::new(Q53).unwrap(), &[12, 9], 90),
        "c634fa6e9c78e50e8cd6175362c20fcd60a91e32c8dd79a40ce8f52aca624e1d"
    );
}

/// The sizes from the rule alone are the parameters' own, at both degrees.
#[test]
fn sizes_are_those_of_the_parameters() {
    for (q, vars, lambda, degree) in [
        (Q53, vec![12, 9], 100, 4),
        (Q53, vec![20], 128, 8),
        (Q56, vec![16, 14, 10], 115, 2),
        ((1 << 32) - 99, vec![18], 128, 8),
    ] {
        let p = TailParams::with_degree(q, &vars, 8, lambda, [15u8; 32], degree).unwrap();
        let sizes = TailParams::sizes(q, &vars, 8, lambda, degree).unwrap();
        let words: Vec<usize> = vars.iter().map(|v| p.commitment_words(*v)).collect();
        assert_eq!(sizes.commitment_words, words);
        assert_eq!(sizes.proof_words, p.proof_words());
    }
    assert!(TailParams::sizes(Q53, &[5], 8, 100, 4).is_err());
    assert!(TailParams::sizes(Q53, &[12], 8, 100, 9).is_err());
}

/// Tables of 2^31 digits, where candidates far from the best one have more than 2^32 ring
/// elements: the rule counts them in u64 and takes the shapes found on x86-64 on every target
/// (where `usize` has 32 bits, version 0.3.1 panicked here with overflow checks).
#[test]
fn large_tables_have_the_shapes_of_64_bit_targets() {
    for (q, vars, bound, lambda, degree, (mbits, fu, bu, kappa, kappa1)) in [
        (Q53, 31, 8, 128, 4, (16, 9, 6, 13, 5)),
        (2402958527344632421, 31, 1, 128, 8, (16, 12, 5, 10, 4)),
        ((1 << 32) - 99, 30, 8, 100, 4, (15, 5, 6, 18, 7)),
    ] {
        let plan = Plan::new(q, &[vars], bound, lambda, degree).unwrap();
        let s = plan.shapes[0];
        assert_eq!(
            (s.mbits, s.m, s.n, s.fu, s.bu, s.kappa, s.kappa1),
            (
                mbits,
                1 << mbits,
                1 << (vars - 6 - mbits),
                fu,
                bu,
                kappa,
                kappa1
            ),
            "q {q}, 2^{vars} digits"
        );
    }
}

/// One statement of jali's holds at most 2^24 coefficients: the witnesses of claims beyond it
/// are refused, for one table and for several together, where version 0.3.1 gave parameters
/// that no proof could use.
#[test]
fn witnesses_beyond_jali_statements_are_refused() {
    let sizes = |vars: &[usize]| TailParams::sizes(Q53, vars, 8, 128, 4);
    let beyond = |vars: &[usize]| {
        matches!(
            sizes(vars),
            Err(Error::Parameter("the witness exceeds jali's statements"))
        )
    };
    // 2^31 digits: 209,408 ring elements of witness, within 2^18.
    assert!(sizes(&[31]).is_ok());
    assert!(sizes(&[30]).is_ok());
    // Two tables of 2^30 digits: 2 * 148,480 ring elements together.
    assert!(beyond(&[30, 30]));
    assert!(beyond(&[28, 28, 28, 28]));
    // 2^32 digits: beyond jali on 64-bit targets, and beyond usize on 32-bit ones.
    assert!(matches!(sizes(&[32]), Err(Error::Parameter(_))));
    #[cfg(target_pointer_width = "64")]
    assert!(beyond(&[32]));
    assert!(matches!(sizes(&[40]), Err(Error::Parameter(_))));
}

/// Where `usize` has 32 bits, tables of 2^32 digits or more are refused before the rule.
#[cfg(target_pointer_width = "32")]
#[test]
fn tables_beyond_a_32_bit_usize_are_refused() {
    for vars in 32..=40 {
        assert!(matches!(
            TailParams::sizes(Q53, &[vars], 8, 100, 4),
            Err(Error::Parameter(
                "tables of 2^32 digits or more on a target with a 32-bit usize"
            ))
        ));
    }
}
