//! # Akita
//!
//! **Akita** is the lattice-based multilinear polynomial commitment scheme of Dao, Bodaghi,
//! Khajehpour, Vitto, Badakhshan, Georghiades, Liu, Zhang and Thaler (Cryptology ePrint Archive
//! 2026/1983, "the paper"): commitments to polynomials over $\mathbb F_q$ through their Boolean
//! evaluations, openings at points of $E = \mathbb F_{q^k}$, binding from Module-SIS, and Hachi's
//! fold run to completion. This crate implements it on the kafes crates, with kafes' own
//! Fiat-Shamir transcript and SHAKE128 streams. It follows the paper and is not byte-compatible
//! with the paper's reference implementation.
//!
//! ## What exists so far
//!
//! Version 0.1.0 holds the first parts of the protocol, all crate-private and tested, at the
//! 32-bit profile of the paper's evaluation, $q = p_{32} = 2^{32} - 99$ and $k = 4$:
//!
//! - **The field** (`field`): $E = \mathbb F_{p_{32}^4}$ on kafes-math's `Fqk<4>`, whose basis is
//!   the paper's ring-subfield basis $(1, e_1, e_2, e_3)$, $e_j = X^{jm} + X^{-jm}$, with the same
//!   coordinates and the same product, checked against the reference implementation's product,
//!   against products in $\mathcal R_q$ and against the minimal polynomial $x^4 - 4x^2 + 2$. It
//!   holds the canonical encoding (4 bytes per coordinate, little-endian).
//! - **Multilinear tables** (`mle`) in the paper's little-endian variable order: variable $j$ is
//!   bit $j$ of the address.
//! - **A sum-check engine** (`sumcheck`) over $E$ for sums over the Boolean hypercube of products
//!   of multilinear tables, in the paper's two round-message formats: the standard one, without
//!   the linear coefficient, and the equality-factored one, without the constant (Section 3.4 with
//!   Fig. 2, Section 3.5, Table 4). Any degree up to 64, so the paper's 2, 3 and 5. Prover and
//!   verifier drive a transcript through hooks, and the reduction ends with the point of the
//!   challenges, the value that the summand must take there, and the prover's values of its
//!   tables.
//! - **Fiat-Shamir** (`fs`) on kafes-transcript: labelled absorption, field challenges uniform
//!   in $E$, the sum-check's hooks, and the seeds of the fold challenges.
//! - **Fold challenges** (`challenges`): the sparse signed families of the paper and the reference
//!   ($n_1$ coefficients $\pm 1$ and $n_2$ coefficients $\pm 2$ at ring degrees 64 to 2048),
//!   uniform draws from kafes-sampling's streams with one stream per coordinate, the integer
//!   operator-norm filter of App. H.1 with its fixed-point tables (ported from the reference,
//!   which gives the same tables), and the exact sizes of the families with the certified floors
//!   of the two filtered ones, $2^{128.062}$ and $2^{128.563}$ (Table 12).
//!
//! Not yet: commitments, folds, range checks, ring relations, compression, the terminal,
//! parameters and their security levels, a public API.
//!
//! ## Errors
//!
//! [`Error`] for parameters, sampling and the prover, [`VerifyError`] for the verifier.
//!
//! ## Features
//!
//! - `parallel` (on by default): Rayon's threads for the sum-check rounds, the multilinear tables
//!   and the fold challenges. Without it everything runs on the calling thread, with the same
//!   results.
#![forbid(unsafe_code)]
#![deny(missing_docs)]

pub mod error;

// The modules below are the first parts of the protocol. Until the protocol that calls them is
// written, only their tests do, so their items would be dead code in the library.
#[allow(dead_code)]
mod challenges;
#[allow(dead_code)]
mod field;
#[allow(dead_code)]
mod fs;
#[allow(dead_code)]
mod mle;
#[allow(dead_code)]
mod sumcheck;

pub use error::{Error, Result, VerifyError};
