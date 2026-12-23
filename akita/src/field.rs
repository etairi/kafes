//! The opening and challenge field $E = \mathbb F_{q^k}$ of Akita (paper, Sections 3.1 and 4.1)
//! at the 32-bit profile of its evaluation, $q = p_{32} = 2^{32} - 99$ and $k = 4$, on kafes-math's
//! `Fqk`.
//!
//! **Basis.** Akita writes an element of $E$ in the ring-subfield basis $(1, e_1, \dots, e_{k-1})$
//! with $e_j = X^{jm} + X^{-jm} = X^{jm} - X^{d-jm}$ in $\mathcal R_q = \mathbb Z_q\[X\]/(X^d + 1)$
//! and $m = d/(2k)$ (paper, Section 3.1, citing Hachi's Lemma 4). kafes-math's `Fqk` uses the same
//! basis (Hachi, Eq. (7)): with $t = X^{d/(2k)}$ its $e_m$ is $t^m + t^{-m}$, its coordinate $a_m$
//! is the coefficient of $e_m$ and $a_0$ is the constant. The coordinates of the two are therefore
//! equal, and no map between them is needed. Both multiply by the rule $e_a e_b = e_{a+b} +
//! e_{|a-b|}$ with $e_0 = 2$, $e_k = 0$ and $e_{2k-m} = -e_m$. The tests check this three ways:
//! - against the quartic product of the reference implementation's field crate (jolt-field at
//!   `72dc6451`, `ext4_mul_coeffs` in `src/schedules.rs`, the product of the `FpExt4` that the
//!   reference uses for $p_{32}$), ported into the tests,
//! - against the paper's definition: elements embedded in $\mathcal R_q$ by the formula above at
//!   $d = 8$, $64$ and $2048$ and multiplied there by schoolbook negacyclic convolution give
//!   elements of the subfield whose coordinates are those of the product in $E$,
//! - against the minimal polynomial: $e_1$ is a root of $x^4 - 4x^2 + 2$, with $e_2 = e_1^2 - 2$ and
//!   $e_3 = e_1^3 - 3 e_1$ (both from the multiplication rule), and Rabin's test ($x^{q^4} = x$ and
//!   $x^{q^2} - x$ a unit) shows that this polynomial is irreducible over $\mathbb F_q$, so that
//!   $E$ is the field of $q^4$ elements.
//!
//! **Encoding.** An element is its $k$ coordinates in basis order, each in $\lceil \log_{256} q
//! \rceil$ bytes little-endian (4 bytes for $p_{32}$, so 16 bytes per element): a fixed-width
//! canonical encoding, as the paper's App. L.1 asks for, with the reference's byte layout.
//! Decoding rejects a coordinate that is not below $q$. The tests check the reference's fixtures
//! of this encoding.

use crate::Result;
use kafes_math::{Ext, Fqk};

/// $p_{32} = 2^{32} - 99$, the base field of Akita's 32-bit profile (paper, App. M and N.1), a
/// prime with $p_{32} \equiv 5 \pmod 8$.
pub(crate) const P32: u64 = (1 << 32) - 99;

/// The extension degree $k = 4$ of $E$ over $\mathbb F_{p_{32}}$, so that $|E| = p_{32}^4 \approx
/// 2^{128}$ (paper, App. M).
pub(crate) const DEGREE: usize = 4;

/// An element of $E = \mathbb F_{p_{32}^4}$ by its coordinates in the ring-subfield basis.
pub(crate) type E = Ext<DEGREE>;

/// The field $E = \mathbb F_{p_{32}^4}$ in the ring-subfield basis (module documentation).
///
/// # Errors
/// None in practice: $p_{32}$ is a prime $\equiv 5 \pmod 8$, which kafes-math checks.
pub(crate) fn p32() -> Result<Fqk<DEGREE>> {
    Ok(Fqk::new(P32)?)
}

/// The bytes of one coordinate in the canonical encoding, $\lceil \log_{256} q \rceil$: the bytes
/// that hold $q - 1$.
pub(crate) fn coordinate_bytes(q: u64) -> usize {
    let bits = u64::BITS - q.saturating_sub(1).leading_zeros();
    bits.div_ceil(8).max(1) as usize
}

/// Appends the canonical encoding of `x` to `out`: its coordinates reduced modulo $q$, in basis
/// order, each in [`coordinate_bytes`] bytes little-endian.
pub(crate) fn encode_into<const K: usize>(field: &Fqk<K>, x: &Ext<K>, out: &mut Vec<u8>) {
    let width = coordinate_bytes(field.modulus());
    for c in field.reduce(x).0 {
        out.extend_from_slice(&c.to_le_bytes()[..width]);
    }
}

/// The canonical encoding of the elements `xs`, one after the other ([`encode_into`]).
pub(crate) fn encode<const K: usize>(field: &Fqk<K>, xs: &[Ext<K>]) -> Vec<u8> {
    let mut out = Vec::with_capacity(xs.len() * K * coordinate_bytes(field.modulus()));
    for x in xs {
        encode_into(field, x, &mut out);
    }
    out
}

/// The element with the canonical encoding `bytes`, or `None` unless `bytes` has the length of
/// one element and every coordinate is below $q$.
#[cfg(test)]
pub(crate) fn decode<const K: usize>(field: &Fqk<K>, bytes: &[u8]) -> Option<Ext<K>> {
    let width = coordinate_bytes(field.modulus());
    if bytes.len() != K * width {
        return None;
    }
    let mut out = [0u64; K];
    for (c, chunk) in out.iter_mut().zip(bytes.chunks_exact(width)) {
        let mut word = [0u8; 8];
        word[..width].copy_from_slice(chunk);
        *c = u64::from_le_bytes(word);
        if *c >= field.modulus() {
            return None;
        }
    }
    Some(Ext(out))
}

/// The base-field element with the signed value `x`, in $E$.
pub(crate) fn from_i64<const K: usize>(field: &Fqk<K>, x: i64) -> Ext<K> {
    field.from_base(field.zq().from_i64(x))
}

/// Whether every coordinate of `x` is below $q$, the form of the canonical encoding.
pub(crate) fn is_canonical<const K: usize>(field: &Fqk<K>, x: &Ext<K>) -> bool {
    x.0.iter().all(|c| *c < field.modulus())
}

#[cfg(test)]
mod tests;
