//! The honest statements the targets change: a Greyhound commitment and evaluation proof, and a
//! tail claim with its proof, each built once per process.

#![allow(dead_code)]

use kafes_greyhound::{
    Commitment, PublicParams, Security, commit, prove,
    tail::{Claim, ProverClaim, TailParams},
    verify,
};
use kafes_math::{Ext, Fqk};
use kafes_sampling::ShakePrg;
use rand::Rng;
use std::sync::LazyLock;

/// $2^{32} - 99$.
pub const Q32: u64 = 4_294_967_197;
/// The 54-bit modulus of `examples/tail.rs`.
pub const Q54: u64 = 10_916_536_653_611_741;

/// Greyhound at 16 ring elements (degree below $2^{10}$) and $q = 2^{32} - 99$: the commitment,
/// the point, the value and the encoded proof.
pub struct Greyhound {
    pub pp: PublicParams,
    pub com: Commitment,
    pub x: u64,
    pub y: u64,
    pub proof: Vec<u8>,
}

pub static GREYHOUND: LazyLock<Greyhound> = LazyLock::new(|| {
    let pp = PublicParams::new(16, Q32, Security::labrador(), [9; 32]).unwrap();
    let pk = pp.prover_key().unwrap();
    let f: Vec<u64> = (0..16 * 64u64).map(|i| (i * i + 11) % Q32).collect();
    let (com, opening) = commit(&pp, &pk, &f).unwrap();
    let x = 43;
    let (y, proof) = prove(&pp, &com, &opening, &f, x).unwrap();
    verify(&pp, &com, x, y, &proof).unwrap();
    let proof = proof.to_bytes(pp.params());
    Greyhound {
        pp,
        com,
        x,
        y,
        proof,
    }
});

/// The tail of one table of $2^8$ digits in $[-8, 7]$ at 100 bits: the parameters, the field,
/// the commitment, the point, the value, the context and the proof's words.
pub struct Tail {
    pub params: TailParams,
    pub field: Fqk<4>,
    pub commitment: Vec<u64>,
    pub point: Vec<Ext<4>>,
    pub value: Ext<4>,
    pub context: [u8; 32],
    pub proof: Vec<u64>,
}

impl Tail {
    pub const VARS: usize = 8;

    /// The claim, with another commitment if given.
    pub fn claim<'a>(&'a self, commitment: Option<&'a [u64]>) -> Claim<'a, 4> {
        Claim {
            vars: Self::VARS,
            commitment: commitment.unwrap_or(&self.commitment),
            point: &self.point,
            value: self.value,
        }
    }
}

pub static TAIL: LazyLock<Tail> = LazyLock::new(|| {
    let vars = Tail::VARS;
    let field = Fqk::<4>::new(Q54).unwrap();
    let mut prg = ShakePrg::new(&[1; 32], b"kafes-fuzz/v1/tail", 0);
    let digits: Vec<i8> = (0..1usize << vars)
        .map(|_| (prg.next_u32() % 16) as i8 - 8)
        .collect();
    let point: Vec<Ext<4>> = (0..vars)
        .map(|_| Ext(core::array::from_fn(|_| prg.next_u64() % Q54)))
        .collect();
    // The value: sum_x d_x eq(x, a), the first coordinate of a the most significant bit of x.
    let mut eq = vec![field.one()];
    for a in &point {
        let mut next = Vec::with_capacity(2 * eq.len());
        for v in &eq {
            let one = field.mul(v, a);
            next.push(field.sub(v, &one));
            next.push(one);
        }
        eq = next;
    }
    let zq = field.zq();
    let value = digits.iter().zip(&eq).fold(field.zero(), |acc, (d, e)| {
        field.add(&acc, &field.scale(e, zq.from_i64(i64::from(*d))))
    });
    let params = TailParams::new(Q54, &[vars], 8, 100, [2; 32]).unwrap();
    let (commitment, opening) = params.commit(vars, &digits).unwrap();
    let context = [3; 32];
    let claim = Claim {
        vars,
        commitment: &commitment,
        point: &point,
        value,
    };
    let proof = params
        .prove(
            &field,
            &[ProverClaim {
                claim,
                digits: &digits,
                opening: &opening,
            }],
            &context,
        )
        .unwrap();
    params.verify(&field, &[claim], &proof, &context).unwrap();
    Tail {
        params,
        field,
        commitment,
        point,
        value,
        context,
        proof,
    }
});

/// Apply edits to `bytes`: each 4-byte chunk XORs its last byte into the position of its first
/// three (little-endian, modulo the length). Then a remainder of one byte cuts that many bytes
/// from the end, and one of two bytes appends the second as many times as the first says.
pub fn edit_bytes(mut bytes: Vec<u8>, data: &[u8]) -> Vec<u8> {
    let (chunks, rest) = data.as_chunks::<4>();
    for c in chunks {
        if !bytes.is_empty() {
            let at = u32::from_le_bytes([c[0], c[1], c[2], 0]) as usize % bytes.len();
            bytes[at] ^= c[3];
        }
    }
    match rest {
        [cut] => bytes.truncate(bytes.len().saturating_sub(usize::from(*cut))),
        [count, byte] => bytes.extend(std::iter::repeat_n(*byte, usize::from(*count))),
        _ => {}
    }
    bytes
}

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
