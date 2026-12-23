//! # Jindo
//!
//! **Jindo** is the lattice-based polynomial commitment scheme of Hwang, Lee, Seo and Song
//! (Cryptology ePrint Archive 2026/044, "the paper") for multilinear polynomials over large prime
//! fields $\mathbb Z_p$, $p = b^k + 1$ of 128 to 1024 bits. Field elements are encoded as their
//! digits of base $b$ in the ring $\mathcal R = \mathbb Z\[X\]/(X^d + 1)$, after CELPC (Cryptology
//! ePrint Archive 2024/306), committed with an inner and an outer Ajtai commitment compressed by
//! rounding, and opened by the three reductions $\Pi_{\mathrm{Split}}$, $\Pi_{\mathrm{Agg}}$ and
//! $\Pi_{\mathrm{Quad}}$ with masks for evaluation hiding.
//!
//! ## What exists so far
//!
//! This version holds the arithmetic that the scheme rests on, crate-private and tested against
//! big-integer arithmetic. The commitments, the proofs, the verifier, the parameters and the
//! encodings are not written yet, so the crate has no public API beyond its [`Error`] type.
//!
//! - `zp`: the field $\mathbb Z_p$ for $p = b^k + 1$ with $b$ an even word, of 128 to 1024 bits,
//!   with a runtime modulus: elements in Montgomery's form, canonical bytes, uniform sampling,
//!   and a proof of the primality of $p$ (Pocklington's criterion on $p - 1 = b^k$).
//! - `celpc`: the paper's Ecd and Dcd (Fig. 2, Lemma 5) between $\mathbb Z_p^\gamma$ and
//!   $\mathcal R$ for $\gamma = d/k$, with the edge case $p - 1 = b^k$, Dcd of integer
//!   polynomials of any size, and the ring $\mathbb Z_p\[X\]/(X^\gamma - b)$ in which the
//!   aggregated evaluations multiply.
//! - `rns`: the ring $\mathcal R_Q$ for $Q$ a product of one to eight NTT primes below $2^{62}$,
//!   on kafes-math's transforms: products, prepared matrices, sparse ternary challenges, centered
//!   lifts, exact squared norms, the rounding $\lfloor x/2^k \rceil$ into another basis, and exact
//!   integer products in a basis that covers a given bound.
//!
//! ## Conventions
//!
//! The integer of a residue modulo an odd $Q$ is its centered representative in $(-Q/2, Q/2]$,
//! the paper's Section 3.1. Rounding $\lfloor x/2^k \rceil$ subtracts the centered remainder of $x$
//! modulo $2^k$, in $(-2^{k-1}, 2^{k-1}]$, so that ties round down, as the reference
//! implementation rounds.
#![forbid(unsafe_code)]
#![deny(missing_docs)]

pub mod error;

pub use error::{Error, Result};

// The foundations serve the protocol modules, which are not written yet: until then most of their
// items are reached only by the unit tests.
#[allow(dead_code)]
mod celpc;
#[allow(dead_code)]
mod rns;
#[allow(dead_code)]
mod word;
#[allow(dead_code)]
mod zp;
