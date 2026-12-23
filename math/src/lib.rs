//! Modulus-generic arithmetic for lattice-based proofs.
//!
//! - [`zq`]: $\mathbb Z_q$ for a runtime prime $q < 2^{63}$, with `u128` reference products.
//! - [`ntt`] and [`crt`]: negacyclic transforms over NTT primes below $2^{62}$ (sizes up to 4096)
//!   and the exact CRT straight to $\bmod q$, ported from jali.
//! - [`fma`]: the faster transforms on doubles over primes below $2^{50}$, tested against [`ntt`],
//!   compiled for AVX-512 or AVX2 at run time ([`kafes_simd::vectorize`]).
//! - [`rns`]: exact products, inner products and matrix-vector products in
//!   $\mathbb Z_q\[X\]/(X^n + 1)$, on the transforms of [`fma`] and the CRT.
//! - [`ring`]: $\mathcal R_q = \mathbb Z_q\[X\]/(X^d + 1)$ with automorphisms and norms.
//! - [`decompose`]: the balanced decompositions $\mathbf G^{-1}$, $\mathbf J^{-1}$ and their
//!   gadgets.
//! - [`fqk`]: $\mathbb F_{q^k} \cong \mathcal R_q^H$ in Hachi's basis (Eq. (7)).
//! - [`montgomery`]: $\mathbb F_{q^k}$ in a working representation, canonical or Montgomery's, for
//!   a prover's inner loops.
//! - [`nodes`]: a range polynomial at the nodes of a sumcheck round's pair, by blocks of its
//!   factors and their differences, element by element or in [`lanes`].
//! - [`lanes`]: several elements of $\mathbb F_{q^k}$ side by side, in doubles for $q < 2^{50}$,
//!   whose loops [`kafes_simd::vectorize`] runs with the processor's widest instructions, or in
//!   words in Montgomery's form with AVX-512 IFMA ([`kafes_simd::vectorize_ifma`]).
//! - [`subfield`]: $\mathcal R_q^H$, $\mathrm{Tr}\_H$, $\psi$, $\psi^{-1}$ and $E$ (Hachi, Lemma 5
//!   and Theorem 2).
//! - [`par`]: the parallel iterators of the kafes crates, Rayon's with the feature `parallel` (on
//!   by default) and sequential stand-ins without it.
//!
//! **Conventions.** $q$ is a prime with $3 \le q < 2^{63}$ (and $q \equiv 5 \pmod 8$ for the
//! subfield); residues are `u64` values in $[0, q)$ and short signed values are `i64`. Every
//! function reads a `u64` residue argument modulo its modulus, so an unreduced argument stands for
//! its residue class, and every function returns reduced residues. Errors are values ([`Error`]);
//! they report invalid parameters and inputs of the wrong shape.
//!
//! References: "Hachi" is the polynomial commitment scheme of Nguyen, O'Rourke and Zhang (NOZ26,
//! ePrint 2026/156), cited by lemma, theorem and equation number.
#![forbid(unsafe_code)]
#![deny(missing_docs)]

mod arith;
pub mod crt;
pub mod decompose;
pub mod error;
pub mod fma;
pub mod fqk;
pub mod lanes;
pub mod montgomery;
pub mod nodes;
pub mod ntt;
pub mod par;
pub mod ring;
pub mod rns;
pub mod subfield;
pub mod zq;

pub use error::{Error, Result};
pub use fqk::{Ext, Fqk};
pub use ring::{Poly, Ring, Sparse};
pub use rns::Prepared;
pub use subfield::Subfield;
pub use zq::Zq;

// The README's examples, compiled and run as doctests, so that CI checks them.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
pub struct ReadmeDoctests;
