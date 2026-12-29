//! # Greyhound
//!
//! The polynomial commitment scheme Greyhound of Nguyen and Seiler (CRYPTO 2024, Cryptology
//! ePrint Archive 2024/1293), ported from the front end of the authors' C implementation
//! (`greyhound.c` of `lattice-dogs/labrador` at commit 8b6626b, "the reference"), with the
//! LaBRADOR proof of the reduced relation by jali (`jali_labrador`, BS23).
//!
//! A polynomial $f \in \mathbb Z_q\[X\]$ of degree below $64\ell$ is given by its coefficients,
//! read as $\ell$ ring elements of $\mathcal R_q = \mathbb Z_q\[X\]/(X^{64} + 1)$ (coefficient
//! $64i + j$ of $f$ is coefficient $j$ of ring element $i$). Then:
//!
//! - [`PublicParams::new`] chooses the parameters for a security level ([`Security`]: 128 bits
//!   by default, or 100) by the rule of [`params`], and expands the public matrices from a seed
//!   ([`key`]), and [`PublicParams::prover_key`] prepares the prover's transforms. jali's
//!   transforms of the matrices are made by the first proof or verification, or ahead of it by
//!   [`PublicParams::prepare`].
//! - [`commit()`] commits to $f$ ([`mod@commit`]): the commitment is $u_1 \in
//!   \mathcal R_q^{\kappa_1}$.
//! - [`prove`] proves $f(x) = y$: the front end of [`eval`] (the reference's `polcom_eval`)
//!   produces $u_2$, the challenges and a witness of the reduced relation of [`relation`] (the
//!   reference's `polcom_reduce`), retrying with new challenges while the witness's norm fails
//!   the ranks, and jali's LaBRADOR proves the relation.
//! - [`verify`] checks the reference's conditions on the stated norm, rebuilds the relation and
//!   verifies the LaBRADOR proof.
//!
//! The modulus is a runtime parameter: any prime $q \equiv 5 \pmod 8$ with $2^{16} < q < 2^{62}$.
//! jali takes such moduli from its release 0.3.1 on, while 0.3.0 took only $q < 2^{48}$.
//!
//! [`tail`] is a tail for Hachi's openings: commitments to Hachi's final tables of digits and
//! one LaBRADOR proof of several multilinear evaluation claims over $\mathbb F_{q^K}$.
//!
//! **Not zero knowledge**, as the reference and jali's LaBRADOR. **Variable time.**
//!
//! Deviations from the reference are documented where they occur: the public matrices
//! ([`key`]), the order of $\hat t$ ([`mod@commit`]), the decomposition of $w_i$, the hashing of
//! $x$ and $y$ and the computation of $w_i$ and $z$ ([`eval`]), the challenges' operator norm
//! ([`challenge`]), the parameter rule, its bound and the slack ([`params`]), the retries
//! ([`eval`]), the challenges at 128 bits ([`challenge`]) and the layout of jali's statement
//! ([`relation`]).
#![forbid(unsafe_code)]
#![deny(missing_docs)]

pub mod challenge;
pub mod commit;
pub mod digits;
pub mod encode;
pub mod error;
pub mod eval;
pub mod key;
pub mod params;
pub mod pcs;
pub mod relation;
pub mod tail;

pub use challenge::ChallengeSet;
pub use commit::{Commitment, Opening, commit};
pub use error::{Error, Result};
pub use eval::{FrontEnd, FrontProof, FrontWitness, evaluate, prove_front};
pub use params::{Params, Security};
pub use pcs::{Proof, ProverKey, PublicParams, prove, prove_labrador, verify};
pub use relation::{Layout, Relation};
pub use tail::{Claim, ProverClaim, TailOpening, TailParams, TailSizes};

// The README's examples, compiled and run as doctests, so that CI checks them.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
pub struct ReadmeDoctests;
