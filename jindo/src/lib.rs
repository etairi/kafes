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
//! ## What is implemented
//!
//! - **Commitments** ([`JindoPcs::commit`]) to multilinear polynomials of $N = 2^D$
//!   coefficients, the paper's Fig. 3 with the coefficient encoding, and the relaxed opening of
//!   honest commitments ([`JindoPcs::open`]).
//! - **Evaluation proofs** ([`JindoPcs::prove`], [`JindoPcs::verify`]) of $L' \le L$
//!   polynomials at one point (the paper's Figs. 5 to 7 and Appendix C), with exact discrete
//!   Gaussian masks, the exact rejection of Fig. 1 and a bounded number of attempts. The
//!   verifier checks the paper's sums of norms exactly over the integers.
//! - **Randomness** from a cryptographic random source (`rand::CryptoRng`) that the caller
//!   passes to [`JindoPcs::commit`] and [`JindoPcs::prove`], whose output must stay secret.
//! - **Fiat-Shamir** ([`fs`]) on kafes-transcript, absorbing the parameter digest, the seed of
//!   the public matrices, the statement and every prover message before the next challenge.
//! - **Canonical encodings** of commitments and proofs ([`JindoPcs::commitment_to_bytes`],
//!   [`JindoPcs::proof_to_bytes`]) and of the parameters ([`Choices::to_bytes`]).
//! - **Parameters** ([`JindoParams`]) from explicit values, with every relation between them
//!   checked and the bounds of the paper's theorems computed exactly.
//! - **Security levels** of 128 bits ([`Security::bits128`], the default) and 100 bits
//!   ([`Security::bits100`]): the parameter sets of [`JindoParams::preset`], for four fields of 128
//!   to 512 bits ([`PresetField`]) and polynomials of $2^{16}$ to $2^{22}$ coefficients, one at a
//!   time, whose Module-SIS and Module-LWE instances the Lattice Estimator costs at the level, with
//!   the knowledge error and the statistical errors of hiding checked against $2^{-\lambda}$. The
//!   challenge weights rest on a heuristic for the well-spreadness $\eta$ ([`security`]).
//!
//! The module [`pcs`] describes the protocol, the verifier's checks, the randomness, the
//! statistical errors of hiding, the encodings, where this crate departs from the paper and from
//! its reference implementation, and the limits: hiding for at most $n_0$ evaluations of a
//! commitment, and proofs that anyone can re-randomize.
//!
//! Parameters built with [`JindoParams::new`] have no security level, only checked relations, and
//! a batch of several polynomials at one point needs such parameters: the presets open one
//! polynomial at a time.
//!
//! ## Example
//!
//! ```
//! use kafes_jindo::params::ntt_primes;
//! use kafes_jindo::{Choices, JindoParams, JindoPcs};
//!
//! // A toy parameter set: a field of 256 bits, d = 64, N = 64 coefficients. No security level.
//! let b = 4294967276;
//! let mut choices = Choices {
//!     b,
//!     k: 8,
//!     d: 64,
//!     m0: 2,
//!     m1: 2,
//!     n0: 2,
//!     mu: 1,
//!     kappa: 1,
//!     nu: 1,
//!     q: ntt_primes(64, 50, 2, &[])?,
//!     q_o: ntt_primes(64, 49, 2, &[])?,
//!     log_bt: 40,
//!     log_bu: 40,
//!     chi: b,
//!     weight: 8,
//!     sigma: 16,
//!     log_m: (1, 4),
//!     attempts: 32,
//!     batch: 1,
//! };
//! choices.sigma = choices.least_sigma()?;
//! let pcs = JindoPcs::new(JindoParams::new(choices)?, &[0u8; 32])?; // matrices from the seed
//! let field = pcs.field();
//! let coeffs: Vec<_> = (0..pcs.params().len() as u64).map(|i| field.from_u64(i)).collect();
//!
//! // The blinders, the randomness and the masks come from a cryptographic random source.
//! let mut rng = rand::rng();
//! let (commitment, opening) = pcs.commit(&coeffs, &mut rng)?;
//! let point: Vec<_> = (0..pcs.params().vars() as u64).map(|i| field.from_u64(i + 2)).collect();
//! let context = [0u8; 32]; // binds the proof to the caller's transcript
//! let (values, proof) = pcs.prove(&[&opening], &point, &context, &mut rng)?;
//! assert_eq!(values[0], pcs.evaluate(&coeffs, &point)?);
//! pcs.verify(&[commitment], &point, &values, &proof, &context)?;
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! ## Conventions
//!
//! The integer of a residue modulo an odd $Q$ is its centered representative in $(-Q/2, Q/2]$,
//! the paper's Section 3.1. Rounding $\lfloor x/2^k \rceil$ subtracts the centered remainder of $x$
//! modulo $2^k$, in $(-2^{k-1}, 2^{k-1}]$, so that ties round down, as the reference
//! implementation rounds. Variable $X_0$ is the least significant bit of a coefficient's index.
#![forbid(unsafe_code)]
#![deny(missing_docs)]

pub mod error;
pub mod fs;
pub mod params;
pub mod pcs;
pub mod security;
pub mod setup;

mod arith;
mod bits;
mod commit;
mod mask;
mod ntt;
mod prove;
mod rej;
mod verify;

// The foundations: the field, the encoding, the rings and the arithmetic on words. Some of their
// items, tested against big integers, serve only their unit tests so far (the products of
// Z_p[X]/(X^gamma - b) and exact products of given bounds), for the optimizations to come.
#[allow(dead_code)]
mod celpc;
#[allow(dead_code)]
mod rns;
#[allow(dead_code)]
mod word;
#[allow(dead_code)]
mod zp;

pub use error::{Check, Error, Result, VerifyError};
pub use params::{Bounds, Choices, JindoParams, Ranges};
pub use pcs::{Commitment, JindoPcs, Opening, Proof, VERSION};
pub use security::{PRESET_VARS, PresetField, Security};
pub use zp::{Fp, Zp};

// The README's example, compiled and run as a doctest.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
pub struct ReadmeDoctests;
