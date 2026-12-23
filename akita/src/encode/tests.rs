//! Tests of the encodings, with proptest for the properties, as kafes-hachi's `tests/encodings.rs`:
//! commitments and proofs of any values round-trip with the lengths of the honest ones, the
//! decoders never panic on any bytes and accept only what the encoders write (so that no
//! commitment or proof has two encodings), and the verifier rejects every changed proof and
//! every changed commitment. The schedules have one and two folds, with and without
//! compression, with ranges of 8 and 16, and with nonce fields of 0, 4 and 5 bits.

use super::*;
use crate::field::P32;
use crate::schedule::Schedule;
use crate::testing::{
    SEED, points, residues, three_levels, three_levels_compressed, two_levels,
    two_levels_compressed,
};
use crate::{Commitment, Proof};
use proptest::prelude::*;
use std::sync::LazyLock;

const CONTEXT: [u8; 32] = [7; 32];

/// SplitMix64.
struct Mix(u64);

impl Mix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// A residue below $q$: 0 or $q - 1$ one time in four, uniform otherwise.
    fn residue(&mut self) -> u64 {
        match self.next() % 8 {
            0 => 0,
            1 => P32 - 1,
            _ => self.next() % P32,
        }
    }

    fn residues(&mut self, n: usize) -> Vec<u64> {
        (0..n).map(|_| self.residue()).collect()
    }

    fn element(&mut self) -> E {
        Ext(core::array::from_fn(|_| self.residue()))
    }

    fn elements(&mut self, n: usize) -> Vec<E> {
        (0..n).map(|_| self.element()).collect()
    }

    fn sumcheck(&mut self, rounds: Rounds) -> sumcheck::Proof<DEGREE> {
        sumcheck::Proof {
            rounds: (0..rounds.rounds)
                .map(|_| self.elements(rounds.message))
                .collect(),
        }
    }

    /// A value in $\[0, n)$: $0$ or $n - 1$ one time in four.
    fn below(&mut self, n: u64) -> u64 {
        match self.next() % 8 {
            0 => 0,
            1 => n - 1,
            _ => self.next() % n,
        }
    }

    fn tensor(&mut self, rounds: Rounds) -> TensorProof {
        TensorProof {
            partials: self.elements(DEGREE),
            sumcheck: self.sumcheck(rounds),
        }
    }
}

/// A proof of the shape of `akita`'s schedule with every value drawn from `rng`, canonical.
fn random_proof(akita: &Akita, rng: &mut Mix) -> Proof {
    let plan = &akita.plan;
    let folds = (0..plan.folds.len())
        .map(|h| {
            let c = fold_counts(plan, h).unwrap();
            FoldProof {
                tensor: rng.tensor(c.tensor),
                opening: rng.residues(c.opening),
                nonce: rng.below(u64::from(c.nonces)) as u32,
                next: rng.residues(c.next),
                range: RangeProof {
                    stages: c
                        .stages
                        .iter()
                        .map(|(rounds, children)| StageProof {
                            sumcheck: rng.sumcheck(*rounds),
                            children: rng.elements(*children),
                        })
                        .collect(),
                    leaf: rng.sumcheck(c.leaf),
                    image: rng.element(),
                },
                relation: rng.sumcheck(c.relation),
                value: rng.element(),
            }
        })
        .collect();
    let c = terminal_counts(plan);
    let bound = c.bound as i64;
    let terminal = TerminalProof {
        tensor: rng.tensor(c.tensor),
        partials: rng.residues(c.partials),
        nonce: rng.below(u64::from(c.nonces)) as u32,
        response: (0..c.response)
            .map(|_| rng.below(2 * c.bound + 1) as i64 - bound)
            .collect(),
    };
    Proof { folds, terminal }
}

/// A commitment of the shape of `akita`'s root with residues from `rng`.
fn random_commitment(akita: &Akita, rng: &mut Mix) -> Commitment {
    Commitment::from_payload(rng.residues(akita.plan.folds[0].outer().payload_len()))
}

/// The schedules of the decoders: those of the openings, and the two-level one with a single
/// nonce at the fold (a field of no bits) and 17 at the terminal (5 bits, values from 17 on
/// refused, and 3 bits of padding).
fn schedules() -> Vec<Schedule> {
    let mut nonces = two_levels();
    nonces.levels[0].nonces = 1;
    nonces.terminal.nonces = 17;
    vec![
        two_levels(),
        two_levels_compressed(),
        three_levels(),
        three_levels_compressed(true),
        nonces,
    ]
}

/// The schemes of [`schedules`], built once.
static SCHEMES: LazyLock<Vec<Akita>> = LazyLock::new(|| {
    schedules()
        .iter()
        .map(|s| Akita::new(s, &SEED).unwrap())
        .collect()
});

/// An honest opening and its encodings.
struct Opening {
    akita: Akita,
    commitment: Commitment,
    point: Vec<E>,
    value: E,
    proof: Proof,
    bytes: Vec<u8>,
    commitment_bytes: Vec<u8>,
}

impl Opening {
    fn new(schedule: &Schedule, seed: u8) -> Self {
        let akita = Akita::new(schedule, &SEED).unwrap();
        let f = residues(seed, 1 << schedule.variables);
        let point = points(seed + 100, schedule.variables);
        let value = akita.evaluate(&f, &point).unwrap();
        let (commitment, opening) = akita.commit(&f).unwrap();
        let proof = akita
            .prove(&CONTEXT, &commitment, &opening, &point, &value)
            .unwrap();
        let bytes = akita.proof_to_bytes(&proof);
        let commitment_bytes = akita.commitment_to_bytes(&commitment);
        Self {
            akita,
            commitment,
            point,
            value,
            proof,
            bytes,
            commitment_bytes,
        }
    }

    fn accepts(&self, commitment: &Commitment, proof: &Proof) -> bool {
        self.akita
            .verify(&CONTEXT, commitment, &self.point, &self.value, proof)
            .is_ok()
    }
}

/// The openings of the verifier's properties, built once: two folds and one, with and without
/// compression.
static OPENINGS: LazyLock<Vec<Opening>> = LazyLock::new(|| {
    vec![
        Opening::new(&two_levels(), 1),
        Opening::new(&two_levels_compressed(), 2),
        Opening::new(&three_levels(), 3),
    ]
});

/// The lengths of the encodings, by hand on the two-level schedule: per fold, 163 elements of
/// $E$ (the tensor reduction's $4 + 10 \cdot 2$, the range check's $15 \cdot 2 + 2$ and $15
/// \cdot 4 + 1$ with $b^\star = 16$, the fused sum-check's $15 \cdot 3$ and $v_W$), the 64
/// residues of $\mathbf v$ and the 2048 of the terminal's inner state, and 4 bits of nonce. At
/// the terminal, 30 elements, 1024 partials, 4 bits of nonce and 2048 coefficients of 15 bits
/// ($2 \beta = 26112$). Honest proofs and commitments have these lengths, and decode to
/// themselves.
#[test]
fn the_encodings_have_the_documented_lengths() {
    let akita = &SCHEMES[0];
    let bits = 163 * 128 + (64 + 2048) * 32 + 4 + 30 * 128 + 1024 * 32 + 4 + 2048 * 15;
    assert_eq!(akita.proof_bytes(), bits / 8);
    assert_eq!(akita.commitment_bytes(), 128 * 4);
    assert_eq!(SCHEMES[1].commitment_bytes(), 128);
    for o in OPENINGS.iter() {
        assert_eq!(o.bytes.len(), o.akita.proof_bytes());
        assert_eq!(o.akita.proof_from_bytes(&o.bytes).unwrap(), o.proof);
        assert_eq!(o.commitment_bytes.len(), o.akita.commitment_bytes());
        assert_eq!(
            o.akita.commitment_from_bytes(&o.commitment_bytes).unwrap(),
            o.commitment
        );
        // The commitment's bytes are its residues, 4 bytes little-endian each.
        let le: Vec<u8> = o
            .commitment
            .payload()
            .iter()
            .flat_map(|x| (*x as u32).to_le_bytes())
            .collect();
        assert_eq!(o.commitment_bytes, le);
    }
    // A compressed commitment is the 128 bytes of its chain's payload.
    assert_eq!(OPENINGS[1].commitment_bytes.len(), 128);
}

/// Every field the decoders read is checked: a residue at $q$, a nonce at $N_{try}$, a response
/// coefficient at $\beta + 1$, a padding bit, a byte more or less.
#[test]
fn the_decoders_refuse_what_is_not_canonical() {
    let shape = |r: Result<Proof>| matches!(r, Err(Error::Shape(_)));
    // The scheme with a fold nonce of no bits and a terminal nonce of 5.
    let akita = &SCHEMES[4];
    let proof = random_proof(akita, &mut Mix(1));
    let bytes = akita.proof_to_bytes(&proof);
    assert_eq!(akita.proof_from_bytes(&bytes).unwrap(), proof);
    let total = (0..akita.plan.folds.len())
        .map(|h| fold_bits(&fold_counts(&akita.plan, h).unwrap()))
        .sum::<usize>()
        + terminal_bits(&terminal_counts(&akita.plan));
    assert_ne!(total % 8, 0, "the scheme has padding");
    // Writes `value` into the field of `width` bits at bit `at`.
    let with = |at: usize, width: usize, value: u64| {
        let mut b = bytes.clone();
        for i in 0..width {
            let (byte, bit) = ((at + i) / 8, (at + i) % 8);
            b[byte] &= !(1 << bit);
            b[byte] |= (((value >> i) & 1) as u8) << bit;
        }
        b
    };
    // The first residue of the first column partial.
    assert!(shape(akita.proof_from_bytes(&with(0, 32, P32))));
    assert!(akita.proof_from_bytes(&with(0, 32, P32 - 1)).is_ok());
    // The terminal's nonce: after the fold and the terminal's tensor reduction and partials.
    let fold = fold_bits(&fold_counts(&akita.plan, 0).unwrap());
    let t = terminal_counts(&akita.plan);
    let nonce = fold + (DEGREE + t.tensor.elements()) * 128 + t.partials * 32;
    assert_eq!(nonce_bits(t.nonces), 5);
    assert!(shape(akita.proof_from_bytes(&with(nonce, 5, 17))));
    assert!(akita.proof_from_bytes(&with(nonce, 5, 16)).is_ok());
    // The last response coefficient: z + beta at 2 beta + 1 is beyond the bound.
    let width = response_bits(t.bound) as usize;
    let last = total - width;
    assert!(shape(akita.proof_from_bytes(&with(
        last,
        width,
        2 * t.bound + 1
    ))));
    assert!(
        akita
            .proof_from_bytes(&with(last, width, 2 * t.bound))
            .is_ok()
    );
    // A padding bit, and a byte more or less.
    assert!(shape(akita.proof_from_bytes(&with(total, 1, 1))));
    let mut longer = bytes.clone();
    longer.push(0);
    assert!(shape(akita.proof_from_bytes(&longer)));
    assert!(shape(akita.proof_from_bytes(&bytes[..bytes.len() - 1])));
    assert!(shape(akita.proof_from_bytes(&[])));
    // Commitments: another length, a residue at q.
    let commitment = akita.commitment_to_bytes(&random_commitment(akita, &mut Mix(2)));
    assert!(akita.commitment_from_bytes(&commitment).is_ok());
    assert!(akita.commitment_from_bytes(&commitment[1..]).is_err());
    let mut at_q = commitment.clone();
    at_q[..4].copy_from_slice(&(P32 as u32).to_le_bytes());
    assert!(akita.commitment_from_bytes(&at_q).is_err());
}

/// A decoded proof, encoded again, verifies: the encodings carry everything the verifier reads.
#[test]
fn decoded_proofs_verify() {
    for o in OPENINGS.iter() {
        let proof = o.akita.proof_from_bytes(&o.bytes).unwrap();
        let commitment = o.akita.commitment_from_bytes(&o.commitment_bytes).unwrap();
        assert!(o.accepts(&commitment, &proof));
    }
}

/// Bytes to decode: any bytes, or an encoding with bytes XORed and its length changed.
#[derive(Clone, Debug)]
enum Bytes {
    Any(Vec<u8>),
    Edited { xors: Vec<(usize, u8)>, resize: i8 },
}

impl Bytes {
    fn of(&self, honest: &[u8]) -> Vec<u8> {
        match self {
            Self::Any(bytes) => bytes.clone(),
            Self::Edited { xors, resize } => edited(honest, xors, *resize),
        }
    }
}

/// `honest` with each `(at, mask)` XORed into the byte at `at` modulo the length, then cut by
/// `-resize` bytes or extended by `resize` bytes of all ones.
fn edited(honest: &[u8], xors: &[(usize, u8)], resize: i8) -> Vec<u8> {
    let mut bytes = honest.to_vec();
    for (at, mask) in xors {
        let n = bytes.len();
        bytes[at % n] ^= mask;
    }
    let delta = usize::from(resize.unsigned_abs());
    if resize < 0 {
        bytes.truncate(bytes.len().saturating_sub(delta));
    } else {
        bytes.extend(std::iter::repeat_n(u8::MAX, delta));
    }
    bytes
}

/// A mask that flips one bit three times in four, and is any nonzero byte otherwise.
fn mask() -> impl Strategy<Value = u8> {
    prop_oneof![3 => (0u32..8).prop_map(|bit| 1u8 << bit), 1 => 1u8..=u8::MAX]
}

/// A change of length: none three times in four, and otherwise a cut or an extension by up to
/// three bytes.
fn resize() -> impl Strategy<Value = i8> {
    prop_oneof![3 => Just(0i8), 1 => -3i8..=3]
}

fn bytes() -> impl Strategy<Value = Bytes> {
    prop_oneof![
        1 => proptest::collection::vec(any::<u8>(), 0..160).prop_map(Bytes::Any),
        3 => (proptest::collection::vec((any::<usize>(), mask()), 1..6), resize())
            .prop_map(|(xors, resize)| Bytes::Edited { xors, resize }),
    ]
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(1024))]

    /// Proofs and commitments of any values in the shape of each schedule round-trip, with the
    /// lengths of the honest encodings, which depend only on the schedule.
    #[test]
    fn any_values_round_trip(which in 0usize..5, seed in any::<u64>()) {
        let akita = &SCHEMES[which];
        let mut rng = Mix(seed);
        let proof = random_proof(akita, &mut rng);
        let bytes = akita.proof_to_bytes(&proof);
        prop_assert_eq!(bytes.len(), akita.proof_bytes());
        prop_assert_eq!(akita.proof_from_bytes(&bytes).unwrap(), proof);
        let commitment = random_commitment(akita, &mut rng);
        let bytes = akita.commitment_to_bytes(&commitment);
        prop_assert_eq!(bytes.len(), akita.commitment_bytes());
        prop_assert_eq!(akita.commitment_from_bytes(&bytes).unwrap(), commitment);
    }

    /// Any bytes and edited encodings: the decoders never panic, and whatever decodes encodes
    /// back to the same bytes.
    #[test]
    fn whatever_decodes_reencodes_to_the_same_bytes(which in 0usize..5, seed in any::<u64>(), input in bytes(), commitment_input in bytes()) {
        let akita = &SCHEMES[which];
        let mut rng = Mix(seed);
        let honest = akita.proof_to_bytes(&random_proof(akita, &mut rng));
        let bytes = input.of(&honest);
        if let Ok(proof) = akita.proof_from_bytes(&bytes) {
            prop_assert_eq!(akita.proof_to_bytes(&proof), bytes);
        }
        let honest = akita.commitment_to_bytes(&random_commitment(akita, &mut rng));
        let bytes = commitment_input.of(&honest);
        if let Ok(commitment) = akita.commitment_from_bytes(&bytes) {
            prop_assert_eq!(akita.commitment_to_bytes(&commitment), bytes);
        }
    }
}

proptest! {
    // Each case may run the verifier.
    #![proptest_config(ProptestConfig::with_cases(256))]

    /// Honest proofs with bytes XORed (mostly single bits), and some cut or extended: decoding
    /// never panics, what decodes encodes back to the same bytes, and the verifier rejects every
    /// proof that differs from the honest one.
    #[test]
    fn changed_proofs_are_rejected(which in 0usize..3, xors in proptest::collection::vec((any::<usize>(), mask()), 1..4), resize in resize()) {
        let o = &OPENINGS[which];
        let bytes = edited(&o.bytes, &xors, resize);
        prop_assume!(bytes != o.bytes);
        if let Ok(proof) = o.akita.proof_from_bytes(&bytes) {
            prop_assert_eq!(&o.akita.proof_to_bytes(&proof), &bytes);
            prop_assert_ne!(&proof, &o.proof);
            prop_assert!(!o.accepts(&o.commitment, &proof));
        }
    }

    /// Honest commitments with bytes XORed: decoding never panics, what decodes encodes back to
    /// the same bytes, and no decoded commitment other than the honest one takes the honest
    /// proof.
    #[test]
    fn changed_commitments_are_rejected(which in 0usize..3, xors in proptest::collection::vec((any::<usize>(), mask()), 1..3)) {
        let o = &OPENINGS[which];
        let bytes = edited(&o.commitment_bytes, &xors, 0);
        prop_assume!(bytes != o.commitment_bytes);
        if let Ok(commitment) = o.akita.commitment_from_bytes(&bytes) {
            prop_assert_eq!(&o.akita.commitment_to_bytes(&commitment), &bytes);
            prop_assert_ne!(&commitment, &o.commitment);
            prop_assert!(!o.accepts(&commitment, &o.proof));
        }
    }
}
