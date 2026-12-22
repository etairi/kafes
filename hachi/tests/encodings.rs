//! Property tests of the encodings (`pcs`, "Encodings") with proptest, as kafes-greyhound's
//! `tests/encodings.rs`: commitments and proofs of any values round-trip with the lengths of the
//! honest ones, the decoders never panic on any words and accept only what the encoders write (so
//! that no commitment or proof has two encodings), and the verifier rejects every changed proof
//! and every changed commitment.
//!
//! The openings are of multilinear polynomials over $\mathbb F_{q^K}$
//! ([`HachiPcs::commit_multilinear_ext`]) and over $\mathbb Z_q$ ([`HachiPcs::commit_multilinear`])
//! and of vectors ([`HachiPcs::commit_vector`], inner products), without and with iterations, at
//! moduli of 24, 34 and 63 bits, other bases, heights and ring degrees, and with masks
//! ([`HachiChoices::toy_hiding`]). Two schemes with a tail, one in each mode, decode too, with a
//! tail that only gives the lengths of its words, on proofs of the shape that such a tail gives.
//! `tests/pcs.rs` and `tests/hiding.rs` change single words of fixed proofs, and these properties
//! change several words of any of these openings, with their lengths and headers.

use kafes_hachi::table::DigitTable;
use kafes_hachi::tail::{TailClaim, TailFinal, TailOpening, TailProverClaim};
use kafes_hachi::{
    Commitment, Error, FinalWitness, HachiChoices, HachiPcs, Proof, Tail, TailMode, VERSION,
    VerifyError,
};
use kafes_math::decompose::digit_range;
use kafes_math::{Ext, Poly};
use proptest::prelude::*;
use std::sync::{Arc, LazyLock};

const K: usize = 4;
/// A 24-bit modulus. All three are 5 mod 8.
const Q: u64 = 8_388_637;
/// A 34-bit modulus: residues straddle words.
const Q34: u64 = 8_589_934_621;
/// A 63-bit modulus.
const Q63: u64 = 6_618_259_129_420_972_141;

const SEED: [u8; 32] = [5u8; 32];
const OPEN_SEED: [u8; 32] = [6u8; 32];
const CONTEXT: [u8; 32] = [7u8; 32];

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

    /// A residue below `q`: 0 or $q - 1$ one time in four, uniform otherwise.
    fn residue(&mut self, q: u64) -> u64 {
        match self.next() % 8 {
            0 => 0,
            1 => q - 1,
            _ => self.next() % q,
        }
    }

    fn ext(&mut self, q: u64) -> Ext<K> {
        Ext(core::array::from_fn(|_| self.residue(q)))
    }

    fn exts(&mut self, q: u64, count: usize) -> Vec<Ext<K>> {
        (0..count).map(|_| self.ext(q)).collect()
    }

    fn poly(&mut self, q: u64, d: usize) -> Poly {
        Poly((0..d).map(|_| self.residue(q)).collect())
    }

    fn polys(&mut self, q: u64, d: usize, count: usize) -> Vec<Poly> {
        (0..count).map(|_| self.poly(q, d)).collect()
    }
}

/// What is committed and opened.
#[derive(Clone, Copy, Debug)]
enum Kind {
    /// A multilinear polynomial over $\mathbb F_{q^K}$ in this many variables.
    Ext(usize),
    /// A multilinear polynomial over $\mathbb Z_q$ in this many variables.
    Zq(usize),
    /// A vector of this many elements, opened as an inner product.
    Vector(usize),
}

/// An honest opening and its encodings.
struct Opening {
    pcs: HachiPcs<K>,
    kind: Kind,
    com: Commitment,
    /// The point, or the weights of a vector.
    at: Vec<Ext<K>>,
    value: Ext<K>,
    proof: Proof<K>,
    words: Vec<u64>,
    com_words: Vec<u64>,
}

impl Opening {
    /// Commits to an object of `kind` and opens it, from inputs drawn with the seed `seed`, and
    /// checks that the opening verifies and that its encodings round-trip with the lengths of the
    /// formulas.
    fn new(q: u64, choices: HachiChoices, kind: Kind, seed: u64) -> Self {
        let pcs = HachiPcs::<K>::new(q, choices).unwrap();
        let mut rng = Mix(seed);
        let (com, at, value, proof) = match kind {
            Kind::Ext(vars) => {
                let coeffs = rng.exts(q, 1 << vars);
                let (com, state) = pcs.commit_multilinear_ext(&coeffs, &SEED).unwrap();
                let at = rng.exts(q, vars);
                let (value, proof) = pcs
                    .prove_multilinear_ext(&state, &at, &CONTEXT, &OPEN_SEED)
                    .unwrap();
                (com, at, value, proof)
            }
            Kind::Zq(vars) => {
                let coeffs: Vec<u64> = (0..1 << vars).map(|_| rng.residue(q)).collect();
                let (com, state) = pcs.commit_multilinear(&coeffs, &SEED).unwrap();
                let at = rng.exts(q, vars);
                let (value, proof) = pcs
                    .prove_multilinear(&state, &at, &CONTEXT, &OPEN_SEED)
                    .unwrap();
                (com, at, value, proof)
            }
            Kind::Vector(len) => {
                let values = rng.exts(q, len);
                let (com, state) = pcs.commit_vector(&values, &SEED).unwrap();
                let at = rng.exts(q, len);
                let (value, proof) = pcs
                    .prove_inner_product(&state, &at, &CONTEXT, &OPEN_SEED)
                    .unwrap();
                (com, at, value, proof)
            }
        };
        let words = pcs.proof_to_words(&proof);
        let com_words = pcs.commitment_to_words(&com);
        let o = Self {
            pcs,
            kind,
            com,
            at,
            value,
            proof,
            words,
            com_words,
        };
        o.verify(&o.com, &o.proof)
            .unwrap_or_else(|e| panic!("{kind:?} at q {q}: {e}"));
        let expected = match kind {
            Kind::Ext(vars) => o.pcs.multilinear_ext_proof_words(vars),
            Kind::Zq(vars) => o.pcs.multilinear_proof_words(vars),
            Kind::Vector(len) => o.pcs.vector_proof_words(len),
        };
        assert_eq!(o.words.len(), expected.unwrap());
        assert_eq!(o.pcs.proof_from_words(&o.words).unwrap(), o.proof);
        assert_eq!(o.com_words.len(), o.pcs.commitment_words());
        assert_eq!(o.pcs.commitment_from_words(&o.com_words).unwrap(), o.com);
        o
    }

    /// The verdict on this opening's statement with another commitment and proof.
    fn verify(&self, com: &Commitment, proof: &Proof<K>) -> Result<(), VerifyError> {
        let (at, value) = (&self.at, &self.value);
        match self.kind {
            Kind::Ext(vars) => self
                .pcs
                .verify_multilinear_ext(com, vars, at, value, proof, &CONTEXT),
            Kind::Zq(vars) => self
                .pcs
                .verify_multilinear(com, vars, at, value, proof, &CONTEXT),
            Kind::Vector(len) => self
                .pcs
                .verify_inner_product(com, len, at, value, proof, &CONTEXT),
        }
    }
}

/// The openings, built once.
static OPENINGS: LazyLock<Vec<Opening>> = LazyLock::new(|| {
    let fixed = |n: usize| HachiChoices {
        fixed_iterations: Some(n),
        ..HachiChoices::toy(16)
    };
    let masked = |n: usize| HachiChoices {
        fixed_iterations: Some(n),
        ..HachiChoices::toy_hiding(16)
    };
    let cases = [
        (Q, fixed(0), Kind::Ext(6)),
        (Q34, HachiChoices { b: 6, ..fixed(1) }, Kind::Ext(6)),
        (Q63, fixed(2), Kind::Ext(8)),
        (
            Q,
            HachiChoices {
                fixed_iterations: Some(1),
                ..HachiChoices::toy(32)
            },
            Kind::Ext(6),
        ),
        (Q34, fixed(0), Kind::Zq(6)),
        (Q, fixed(1), Kind::Zq(8)),
        (Q63, fixed(0), Kind::Vector(37)),
        (Q, fixed(1), Kind::Vector(1)),
        (
            Q34,
            HachiChoices {
                n_a: 2,
                n_b: 2,
                n_d: 2,
                ..fixed(2)
            },
            Kind::Vector(37),
        ),
        (Q, masked(1), Kind::Ext(6)),
        (Q34, masked(2), Kind::Vector(37)),
    ];
    cases
        .into_iter()
        .enumerate()
        .map(|(i, (q, choices, kind))| Opening::new(q, choices, kind, i as u64))
        .collect()
});

/// A tail for the decoders only: commitments of 1 to 4 words, by the size of the table, and
/// proofs of 2 words per claim, for tables of at most $2^{20}$ digits. It commits, proves and
/// verifies nothing.
#[derive(Debug)]
struct SizesTail;

impl Tail<K> for SizesTail {
    fn max_vars(&self) -> usize {
        20
    }

    fn commitment_words(&self, vars: usize) -> usize {
        1 + vars % 4
    }

    fn proof_words(&self, vars: &[usize]) -> usize {
        2 * vars.len()
    }

    fn params_digest(&self) -> [u8; 32] {
        [0u8; 32]
    }

    fn commit(&self, _vars: usize, _digits: &[i8]) -> Result<(Vec<u64>, TailOpening), Error> {
        Err(Error::Protocol("this tail only decodes".into()))
    }

    fn prove(
        &self,
        _claims: &[TailProverClaim<'_, K>],
        _context: &[u8; 32],
    ) -> Result<Vec<u64>, Error> {
        Err(Error::Protocol("this tail only decodes".into()))
    }

    fn verify(
        &self,
        _claims: &[TailClaim<'_, K>],
        _proof: &[u64],
        _context: &[u8; 32],
    ) -> Result<(), String> {
        Err("this tail only decodes".into())
    }
}

/// `proof`, an opening with iterations by a scheme without a tail, in the shape of an opening by
/// the same scheme with `tail` in the mode `mode` (`pcs`, "Tail"): the last iteration sends the
/// tail's commitment in place of $\mathbf u'$, and the final step an empty table and, in single
/// mode, the tail's proof.
fn tail_shaped(
    pcs: &HachiPcs<K>,
    proof: &Proof<K>,
    tail: &dyn Tail<K>,
    mode: TailMode,
) -> Proof<K> {
    let mut p = proof.clone();
    let last = p.iterations.last_mut().expect("an iteration");
    let vars = last.rounds.len();
    last.next_commitment = Vec::new();
    last.tail_commitment = Some(vec![0; tail.commitment_words(vars)]);
    p.final_witness = FinalWitness::Digits(DigitTable::zeros(pcs.ctx().ring.zq(), 0));
    let words = match mode {
        TailMode::Single => tail.proof_words(&[vars]),
        TailMode::Batched => 0,
    };
    p.tail = Some(TailFinal {
        proof: vec![0; words],
        deferred: None,
    });
    p
}

/// A scheme and a proof of a shape it decodes.
struct Scheme {
    pcs: HachiPcs<K>,
    proof: Proof<K>,
    words: Vec<u64>,
    com_words: Vec<u64>,
}

/// The schemes of the openings, and two with a tail: the scheme of the opening of a polynomial
/// over $\mathbb Z_q$ with one iteration in single mode, and the masked scheme of the polynomial
/// over the field in batched mode.
static SCHEMES: LazyLock<Vec<Scheme>> = LazyLock::new(|| {
    let mut schemes: Vec<Scheme> = OPENINGS
        .iter()
        .map(|o| Scheme {
            pcs: o.pcs.clone(),
            proof: o.proof.clone(),
            words: o.words.clone(),
            com_words: o.com_words.clone(),
        })
        .collect();
    for (opening, mode) in [(5, TailMode::Single), (9, TailMode::Batched)] {
        let o = &OPENINGS[opening];
        let pcs = o.pcs.clone().with_tail(Arc::new(SizesTail), mode).unwrap();
        let proof = tail_shaped(&pcs, &o.proof, &SizesTail, mode);
        let words = pcs.proof_to_words(&proof);
        assert_eq!(pcs.proof_from_words(&words).unwrap(), proof);
        schemes.push(Scheme {
            com_words: pcs.commitment_to_words(&o.com),
            pcs,
            proof,
            words,
        });
    }
    schemes
});

/// `proof` with every value replaced from `rng`: residues below $q$, digits of the digit set and
/// tail words of any value, the shape kept.
fn random_values(pcs: &HachiPcs<K>, proof: &Proof<K>, rng: &mut Mix) -> Proof<K> {
    let (q, d, b) = (pcs.ctx().q, pcs.ctx().d(), pcs.ctx().choices.b);
    let mut p = proof.clone();
    p.partials = rng.exts(q, p.partials.len());
    p.vector_mask_evals = rng.exts(q, p.vector_mask_evals.len());
    for round in &mut p.batch_rounds {
        *round = [rng.ext(q), rng.ext(q)];
    }
    p.batch_eval = p.batch_eval.map(|_| rng.ext(q));
    p.mask_eval = p.mask_eval.map(|_| rng.ext(q));
    p.ring_value = rng.poly(q, d);
    p.vector_ring_values = rng.polys(q, d, p.vector_ring_values.len());
    for it in &mut p.iterations {
        it.v = rng.polys(q, d, it.v.len());
        it.next_commitment = rng.polys(q, d, it.next_commitment.len());
        for round in &mut it.rounds {
            round.h0 = rng.exts(q, round.h0.len());
            round.h_alpha = rng.exts(q, round.h_alpha.len());
        }
        it.final_eval = rng.ext(q);
        it.next_target = it.next_target.as_ref().map(|_| rng.poly(q, d));
        if let Some(words) = &mut it.tail_commitment {
            words.iter_mut().for_each(|w| *w = rng.next());
        }
    }
    match &mut p.final_witness {
        FinalWitness::Message(message) => *message = rng.polys(q, d, message.len()),
        FinalWitness::Digits(table) => {
            let (lo, hi) = digit_range(b);
            let span = (hi - lo + 1) as u64;
            let digits: Vec<i8> = table
                .values()
                .iter()
                .map(|_| match rng.next() % 8 {
                    0 => lo as i8,
                    1 => hi as i8,
                    _ => (lo + i128::from(rng.next() % span)) as i8,
                })
                .collect();
            table.set_values(0, &digits).unwrap();
        }
    }
    if let Some(ending) = &mut p.tail {
        ending.proof.iter_mut().for_each(|w| *w = rng.next());
    }
    p
}

/// Words to decode: any words, small counts after the version word followed by any words, or an
/// honest encoding with words XORed and its length changed.
#[derive(Clone, Debug)]
enum Words {
    Any(Vec<u64>),
    Header { counts: Vec<u64>, stream: Vec<u64> },
    Edited { xors: Vec<(usize, u64)>, resize: i8 },
}

impl Words {
    /// The words, the edits made to `honest`.
    fn of(&self, honest: &[u64]) -> Vec<u64> {
        match self {
            Self::Any(words) => words.clone(),
            Self::Header { counts, stream } => [&[VERSION][..], counts, stream].concat(),
            Self::Edited { xors, resize } => edited(honest, xors, *resize),
        }
    }
}

/// `honest` with each `(at, mask)` XORed into the word at `at` modulo the length, then cut by
/// `-resize` words or extended by `resize` words of all ones.
fn edited(honest: &[u64], xors: &[(usize, u64)], resize: i8) -> Vec<u64> {
    let mut words = honest.to_vec();
    for (at, mask) in xors {
        let n = words.len();
        words[at % n] ^= mask;
    }
    let delta = usize::from(resize.unsigned_abs());
    if resize < 0 {
        words.truncate(words.len().saturating_sub(delta));
    } else {
        words.extend(std::iter::repeat_n(u64::MAX, delta));
    }
    words
}

/// A mask that flips one bit three times in four, and is any nonzero word otherwise.
fn mask() -> impl Strategy<Value = u64> {
    prop_oneof![3 => (0u32..64).prop_map(|bit| 1u64 << bit), 1 => 1u64..=u64::MAX]
}

/// A change of length: none three times in four, and otherwise a cut or an extension by up to
/// three words.
fn resize() -> impl Strategy<Value = i8> {
    prop_oneof![3 => Just(0i8), 1 => -3i8..=3]
}

fn words() -> impl Strategy<Value = Words> {
    prop_oneof![
        proptest::collection::vec(any::<u64>(), 0..48).prop_map(Words::Any),
        (
            proptest::collection::vec(0u64..24, 0..10),
            proptest::collection::vec(any::<u64>(), 0..96)
        )
            .prop_map(|(counts, stream)| Words::Header { counts, stream }),
        (
            proptest::collection::vec((any::<usize>(), mask()), 1..5),
            resize()
        )
            .prop_map(|(xors, resize)| Words::Edited { xors, resize }),
    ]
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(1024))]

    /// Proofs and commitments of any values in the shape of each scheme's round-trip, with the
    /// lengths of the honest encodings, which depend only on the shape.
    #[test]
    fn any_values_round_trip(which in 0usize..13, seed in any::<u64>()) {
        let s = &SCHEMES[which];
        let mut rng = Mix(seed);
        let proof = random_values(&s.pcs, &s.proof, &mut rng);
        let words = s.pcs.proof_to_words(&proof);
        prop_assert_eq!(words.len(), s.words.len());
        prop_assert_eq!(s.pcs.proof_from_words(&words).unwrap(), proof);
        let (q, d) = (s.pcs.ctx().q, s.pcs.ctx().d());
        let com = Commitment {
            u: rng.polys(q, d, s.pcs.ctx().choices.n_b),
        };
        let words = s.pcs.commitment_to_words(&com);
        prop_assert_eq!(words.len(), s.com_words.len());
        prop_assert_eq!(s.pcs.commitment_from_words(&words).unwrap(), com);
    }

    /// Any words, headers of small counts and edited encodings: the decoders never panic, and
    /// whatever decodes encodes back to the same words.
    #[test]
    fn whatever_decodes_reencodes_to_the_same_words(which in 0usize..13, input in words(), com_input in words()) {
        let s = &SCHEMES[which];
        let words = input.of(&s.words);
        if let Ok(proof) = s.pcs.proof_from_words(&words) {
            prop_assert_eq!(s.pcs.proof_to_words(&proof), words);
        }
        let words = com_input.of(&s.com_words);
        if let Ok(com) = s.pcs.commitment_from_words(&words) {
            prop_assert_eq!(s.pcs.commitment_to_words(&com), words);
        }
    }
}

proptest! {
    // Each case may run the verifier.
    #![proptest_config(ProptestConfig::with_cases(768))]

    /// Honest proofs with words XORed (mostly single bits), and some cut or extended: decoding
    /// never panics, what decodes encodes back to the same words, and the verifier rejects every
    /// proof that differs from the honest one.
    #[test]
    fn changed_proofs_are_rejected(which in 0usize..11, xors in proptest::collection::vec((any::<usize>(), mask()), 1..4), resize in resize()) {
        let o = &OPENINGS[which];
        let words = edited(&o.words, &xors, resize);
        prop_assume!(words != o.words);
        if let Ok(proof) = o.pcs.proof_from_words(&words) {
            prop_assert_eq!(&o.pcs.proof_to_words(&proof), &words);
            prop_assert_ne!(&proof, &o.proof);
            prop_assert!(o.verify(&o.com, &proof).is_err());
        }
    }

    /// Honest commitments with words XORed: decoding never panics, what decodes encodes back to
    /// the same words, and no decoded commitment other than the honest one takes the honest
    /// proof.
    #[test]
    fn changed_commitments_are_rejected(which in 0usize..11, xors in proptest::collection::vec((any::<usize>(), mask()), 1..3)) {
        let o = &OPENINGS[which];
        let words = edited(&o.com_words, &xors, 0);
        prop_assume!(words != o.com_words);
        if let Ok(com) = o.pcs.commitment_from_words(&words) {
            prop_assert_eq!(&o.pcs.commitment_to_words(&com), &words);
            prop_assert_ne!(&com, &o.com);
            prop_assert!(o.verify(&com, &o.proof).is_err());
        }
    }
}

/// The number of schemes and openings that the properties draw from.
#[test]
fn the_properties_draw_every_scheme() {
    assert_eq!(OPENINGS.len(), 11);
    assert_eq!(SCHEMES.len(), 13);
    // Every kind, without and with iterations, with masks, and with a tail in each mode.
    let iterations: Vec<usize> = OPENINGS.iter().map(|o| o.proof.iterations.len()).collect();
    assert_eq!(iterations, [0, 1, 2, 1, 0, 1, 0, 1, 2, 1, 2]);
    assert!(OPENINGS[9].proof.mask_eval.is_some() && OPENINGS[10].proof.mask_eval.is_some());
    assert!(
        SCHEMES[11]
            .pcs
            .tail()
            .is_some_and(|(_, mode)| mode == TailMode::Single)
    );
    assert!(
        SCHEMES[12]
            .pcs
            .tail()
            .is_some_and(|(_, mode)| mode == TailMode::Batched)
    );
}
