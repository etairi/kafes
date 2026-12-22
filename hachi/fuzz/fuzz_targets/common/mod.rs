//! The honest openings and the schemes that the targets change and decode, each built once per
//! process at the insecure test choices with $K = 4$, and the edits that the targets make from
//! their inputs.

#![allow(dead_code)]

use kafes_hachi::table::DigitTable;
use kafes_hachi::tail::{TailClaim, TailFinal, TailOpening, TailProverClaim};
use kafes_hachi::{
    Commitment, Error, FinalWitness, HachiChoices, HachiPcs, Proof, Tail, TailMode, VerifyError,
};
use kafes_math::Ext;
use std::sync::{Arc, LazyLock};

pub const K: usize = 4;
/// A 24-bit modulus, 5 mod 8 as every modulus here.
pub const Q: u64 = 8_388_637;
/// A 34-bit modulus: residues straddle words.
pub const Q34: u64 = 8_589_934_621;
/// A 63-bit modulus.
pub const Q63: u64 = 6_618_259_129_420_972_141;

const SEED: [u8; 32] = [5u8; 32];
const OPEN_SEED: [u8; 32] = [6u8; 32];
const CONTEXT: [u8; 32] = [7u8; 32];

/// `count` elements of $\mathbb F_{q^K}$ from a seed (SplitMix64, reduced).
fn exts(q: u64, seed: u64, count: usize) -> Vec<Ext<K>> {
    let mut state = seed;
    let mut next = || {
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        (z ^ (z >> 31)) % q
    };
    (0..count)
        .map(|_| Ext(core::array::from_fn(|_| next())))
        .collect()
}

/// What is committed and opened.
#[derive(Clone, Copy, Debug)]
pub enum Kind {
    /// A multilinear polynomial over $\mathbb F_{q^K}$ in this many variables.
    Ext(usize),
    /// A multilinear polynomial over $\mathbb Z_q$ in this many variables.
    Zq(usize),
    /// A vector of this many elements, opened as an inner product.
    Vector(usize),
}

/// An honest opening and its encodings.
pub struct Opening {
    pub pcs: HachiPcs<K>,
    pub kind: Kind,
    pub com: Commitment,
    /// The point, or the weights of a vector.
    pub at: Vec<Ext<K>>,
    pub value: Ext<K>,
    pub proof: Proof<K>,
    pub words: Vec<u64>,
    pub com_words: Vec<u64>,
}

impl Opening {
    /// Commits to an object of `kind` and opens it, from inputs drawn with the seed `seed`.
    fn new(q: u64, choices: HachiChoices, kind: Kind, seed: u64) -> Self {
        let pcs = HachiPcs::<K>::new(q, choices).unwrap();
        let (com, at, value, proof) = match kind {
            Kind::Ext(vars) => {
                let coeffs = exts(q, seed, 1 << vars);
                let (com, state) = pcs.commit_multilinear_ext(&coeffs, &SEED).unwrap();
                let at = exts(q, seed + 1, vars);
                let (value, proof) = pcs
                    .prove_multilinear_ext(&state, &at, &CONTEXT, &OPEN_SEED)
                    .unwrap();
                (com, at, value, proof)
            }
            Kind::Zq(vars) => {
                let coeffs: Vec<u64> = exts(q, seed, 1 << vars).iter().map(|e| e.0[0]).collect();
                let (com, state) = pcs.commit_multilinear(&coeffs, &SEED).unwrap();
                let at = exts(q, seed + 1, vars);
                let (value, proof) = pcs
                    .prove_multilinear(&state, &at, &CONTEXT, &OPEN_SEED)
                    .unwrap();
                (com, at, value, proof)
            }
            Kind::Vector(len) => {
                let values = exts(q, seed, len);
                let (com, state) = pcs.commit_vector(&values, &SEED).unwrap();
                let at = exts(q, seed + 1, len);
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
        o.verify(&o.com, &o.proof).unwrap();
        assert_eq!(o.pcs.proof_from_words(&o.words).unwrap(), o.proof);
        assert_eq!(o.pcs.commitment_from_words(&o.com_words).unwrap(), o.com);
        o
    }

    /// The verdict on this opening's statement with another commitment and proof.
    pub fn verify(&self, com: &Commitment, proof: &Proof<K>) -> Result<(), VerifyError> {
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

/// Openings of every kind, small so that the verifier is fast: polynomials over the field without
/// iterations, with one iteration at $b = 6$ and a 34-bit modulus, and with two iterations, a
/// polynomial over $\mathbb Z_q$ and a vector at a 63-bit modulus with one iteration, and a
/// masked polynomial and a masked vector with one iteration.
pub static OPENINGS: LazyLock<Vec<Opening>> = LazyLock::new(|| {
    let fixed = |n: usize| HachiChoices {
        fixed_iterations: Some(n),
        ..HachiChoices::toy(16)
    };
    let masked = HachiChoices {
        fixed_iterations: Some(1),
        ..HachiChoices::toy_hiding(16)
    };
    let cases = [
        (Q, fixed(0), Kind::Ext(4)),
        (Q34, HachiChoices { b: 6, ..fixed(1) }, Kind::Ext(4)),
        (Q, fixed(2), Kind::Ext(6)),
        (Q, fixed(1), Kind::Zq(6)),
        (Q63, fixed(1), Kind::Vector(5)),
        (Q, masked.clone(), Kind::Ext(4)),
        (Q, masked, Kind::Vector(3)),
    ];
    cases
        .into_iter()
        .enumerate()
        .map(|(i, (q, choices, kind))| Opening::new(q, choices, kind, 10 * i as u64))
        .collect()
});

/// A tail for the decoders only: commitments of 1 to 4 words, by the size of the table, and
/// proofs of 2 words per claim, for tables of at most $2^{20}$ digits. It commits, proves and
/// verifies nothing.
#[derive(Debug)]
pub struct SizesTail;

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

/// A scheme, the encoding of a proof of a shape it decodes, the number of words of that
/// encoding's header, and the encoding of a commitment.
pub struct Scheme {
    pub pcs: HachiPcs<K>,
    pub words: Vec<u64>,
    pub header: usize,
    pub com_words: Vec<u64>,
}

/// The schemes of the openings, and two with a tail: the scheme of the polynomial over
/// $\mathbb Z_q$ in single mode, and the masked scheme of the polynomial over the field in batched
/// mode, with proofs of their openings in the shape that the tail gives (`pcs`, "Tail"): the last
/// iteration sends the tail's commitment in place of $\mathbf u'$, and the final step an empty
/// table and, in single mode, the tail's proof.
pub static SCHEMES: LazyLock<Vec<Scheme>> = LazyLock::new(|| {
    let header = |pcs: &HachiPcs<K>, proof: &Proof<K>| {
        5 + proof.iterations.len()
            + usize::from(pcs.ctx().hiding().is_some())
            + usize::from(pcs.tail().is_some())
    };
    let mut schemes: Vec<Scheme> = OPENINGS
        .iter()
        .map(|o| Scheme {
            pcs: o.pcs.clone(),
            words: o.words.clone(),
            header: header(&o.pcs, &o.proof),
            com_words: o.com_words.clone(),
        })
        .collect();
    for (opening, mode) in [(3, TailMode::Single), (5, TailMode::Batched)] {
        let o = &OPENINGS[opening];
        let pcs = o.pcs.clone().with_tail(Arc::new(SizesTail), mode).unwrap();
        let mut proof = o.proof.clone();
        let last = proof.iterations.last_mut().unwrap();
        let vars = last.rounds.len();
        last.next_commitment = Vec::new();
        last.tail_commitment =
            Some((0..Tail::<K>::commitment_words(&SizesTail, vars) as u64).collect());
        proof.final_witness = FinalWitness::Digits(DigitTable::zeros(pcs.ctx().ring.zq(), 0));
        let words = match mode {
            TailMode::Single => Tail::<K>::proof_words(&SizesTail, &[vars]),
            TailMode::Batched => 0,
        };
        proof.tail = Some(TailFinal {
            proof: (0..words as u64)
                .map(|w| w.wrapping_mul(u64::MAX / 3))
                .collect(),
            deferred: None,
        });
        let words = pcs.proof_to_words(&proof);
        assert_eq!(pcs.proof_from_words(&words).unwrap(), proof);
        schemes.push(Scheme {
            header: header(&pcs, &proof),
            com_words: pcs.commitment_to_words(&o.com),
            pcs,
            words,
        });
    }
    schemes
});

/// Apply edits to `words`: each 10-byte chunk XORs its last eight bytes (little-endian) into
/// the word at the position of its first two (modulo the length). Then a remainder of one byte
/// cuts that many words, and one of two bytes or more appends the second byte, as a word, as
/// many times as the first says.
pub fn edit_words(mut words: Vec<u64>, data: &[u8]) -> Vec<u64> {
    let (chunks, rest) = data.as_chunks::<10>();
    for c in chunks {
        if !words.is_empty() {
            let at = usize::from(u16::from_le_bytes([c[0], c[1]])) % words.len();
            words[at] ^= u64::from_le_bytes(c[2..10].try_into().unwrap());
        }
    }
    match rest {
        [] => {}
        [cut] => words.truncate(words.len().saturating_sub(usize::from(*cut))),
        [count, word, ..] => {
            words.extend(std::iter::repeat_n(u64::from(*word), usize::from(*count)))
        }
    }
    words
}

/// Little-endian words of `data`, the last zero-padded.
pub fn words_of(data: &[u8]) -> Vec<u64> {
    data.chunks(8)
        .map(|c| {
            let mut w = [0u8; 8];
            w[..c.len()].copy_from_slice(c);
            u64::from_le_bytes(w)
        })
        .collect()
}

/// `words` with the words of `data` after its first two bytes XORed into them, as many as both
/// have, from the position that those two bytes give (little-endian, modulo the number of words
/// after `skip`) on, the first `skip` words kept. No input but two bytes leaves them unchanged.
pub fn xor_words(mut words: Vec<u64>, skip: usize, data: &[u8]) -> Vec<u64> {
    let span = words.len().saturating_sub(skip);
    if span == 0 {
        return words;
    }
    let (at, rest) = match data {
        [lo, hi, rest @ ..] => (usize::from(u16::from_le_bytes([*lo, *hi])) % span, rest),
        _ => (0, data),
    };
    for (w, x) in words.iter_mut().skip(skip + at).zip(words_of(rest)) {
        *w ^= x;
    }
    words
}
