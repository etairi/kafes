//! # Hachi
//!
//! **Hachi** is the lattice-based multilinear polynomial commitment scheme of Nguyen, O'Rourke and
//! Zhang (Cryptology ePrint Archive 2026/156, "the paper"). This crate implements it on the
//! modulus-generic arithmetic of the kafes crates. It started from the authors' public prototype
//! (github.com/georgeorourke/hachi-pcs, see the crate's NOTICE). That prototype ran one iteration
//! over $q = 2^{32} - 99$ with points in the base field. This crate generalises and completes
//! it, and contains none of its code.
//!
//! ## What is implemented
//!
//! - **Commitments** ([`HachiPcs::commit_multilinear_ext`], [`HachiPcs::commit_vector`],
//!   [`HachiPcs::commit_multilinear`]):
//!   - the inner-outer Ajtai commitment of Section 4.1,
//!   - inputs are multilinear polynomials over $\mathbb F_{q^K}$ (Section 3.1), vectors over
//!     $\mathbb F_{q^K}$, or multilinear polynomials with coefficients in $\mathbb Z_q$,
//!   - $q$ is any prime $\equiv 5 \pmod 8$ below $2^{63}$, and $\mathbb F_{q^K} =
//!     \mathcal R_q^H$ (Lemma 5).
//! - **Openings at points in $\mathbb F_{q^K}$:**
//!   - multilinear evaluations over $\mathbb F_{q^K}$, reduced to $\mathcal R_q$ by Section 3.1,
//!   - inner products with arbitrary public weights, by Theorem 2,
//!   - multilinear evaluations of polynomials over $\mathbb Z_q$ by Sections 3.2 and 3.1, with a
//!     ring-switching sumcheck that binds the partial evaluations of Section 3.2 to the committed
//!     polynomial ([`partials`]). **Deviation:** the paper's Section 3.2 checks the partial
//!     evaluations by two linear combinations, which do not bind them (Dao et al., Akita,
//!     Cryptology ePrint Archive 2026/1983, Appendix J.1).
//! - **The complete protocol** (Section 4.4):
//!   - iterations of Sections 4.2 and 4.3 (fold, ring switching, the range and linear sumchecks),
//!   - every iteration but the last commits its next witness, a table of digits, as Section 3.1
//!     commits a polynomial over $\mathbb F_{q^K}$ ($d/K$ digits per ring element, without
//!     re-decomposition), and reduces its claim exactly by Theorem 2, without partial evaluations
//!     ([`iteration`]). **Deviation:** the paper's Section 4.5 sends partial evaluations of the
//!     next witness and checks them by the same two linear combinations as its Section 3.2 (its
//!     Eq. (24) and (26)), which do not bind them: Akita's argument for Section 3.2 (Appendix
//!     J.1) applies to them unchanged, our reading,
//!   - the last witness is sent in the clear.
//! - **Fiat-Shamir** on a framed transcript that absorbs the parameters, the commitment, the
//!   point and the value, starting from a caller-supplied context.
//! - **The number of iterations** that gives the smallest proof, unless fixed by the choices
//!   (`pcs`, "Schedule").
//! - **Packed encodings**: $\lceil \log_2 q \rceil$ bits per residue and $\lceil \log_2 b
//!   \rceil$ bits per digit of the final witness, with exact word counts (`pcs`,
//!   "Encodings").
//! - **Masks**, optional ([`HachiChoices::hiding`], after Hwang, Lee, Seo and Song, Jindo,
//!   Cryptology ePrint Archive 2026/044, Section 2.4), for multilinear polynomials over the field
//!   and for vectors: randomized commitments with a masking row per chunk, a first claim mixed
//!   with the masks by a challenge, and a first iteration masked by discrete Gaussians with
//!   rejection sampling (`pcs`, "Hiding"). Not in the paper.
//! - **A tail**, optional ([`HachiPcs::with_tail`], [`tail`]), not in the paper. A scheme behind
//!   the [`Tail`] trait commits to the last table and proves its claim in place of the table sent
//!   in the clear, one opening at a time or several claims in one proof (`pcs`, "Tail").
//!   `greyhound_tail` (feature `greyhound`, on by default) puts kafes-greyhound's tail behind it.
//!
//! - **Security levels** ([`security`]): 128 bits ([`Security::bits128`], the default) and 100
//!   bits ([`Security::bits100`]). Choices with a level ([`HachiChoices::security`]) keep every
//!   schedule to it: Module-SIS of every matrix, covered by an instance that the Lattice
//!   Estimator costed, a knowledge error of at most $2^{-\lambda}$ for a whole opening, and with
//!   masks Module-LWE of their rank by the Lattice Estimator and their statistical errors. A
//!   level admits only the costed Module-SIS instances, which cover the parameter sets of
//!   `docs/parameters.md`. The rules pick the choices with the smallest
//!   proof at a level: [`HachiChoices::derive`] without a tail, `greyhound_tail::GreyhoundTail::derive`
//!   with the Greyhound tail (choices and tail together, proofs of 67 to 161 KB), and
//!   [`HachiChoices::derive_hiding`] with masks (`docs/parameters.md`).
//!   `greyhound_tail::GreyhoundTail::for_opening` gives the Greyhound tail of the smallest proof for
//!   given choices. [`HachiChoices::toy`] and [`HachiChoices::toy_hiding`] are test parameters with
//!   no level.
//!
//! ## Modules
//!
//! - [`params`]: the choices, layouts and the schedule of iterations.
//! - [`security`]: the security levels and the rule that derives choices at a level.
//! - [`commit`]: the context and the inner-outer commitment.
//! - [`relation`]: the linear relation of an iteration and its ring switching.
//! - [`sumcheck`]: the range and linear sumchecks.
//! - [`iteration`]: one iteration and the reduction to the next claim.
//! - [`partials`]: the sumcheck that binds the partial evaluations of a multilinear opening.
//! - [`pcs`]: the scheme and its encodings.
//! - [`tail`]: the optional tail of the openings.
//! - `greyhound_tail`: Greyhound as the tail (feature `greyhound`, on by default).
//! - [`mle`]: multilinear helpers.
//! - [`fs`]: the transcript.
#![forbid(unsafe_code)]
#![deny(missing_docs)]

pub mod commit;
pub mod error;
pub mod fs;
#[cfg(feature = "greyhound")]
pub mod greyhound_tail;
pub mod iteration;
pub mod mle;
pub mod params;
pub mod partials;
pub mod pcs;
pub mod relation;
pub mod security;
pub mod sumcheck;
pub mod table;
pub mod tail;

pub use error::{Error, Result, VerifyError};
pub use params::{HachiChoices, Hiding, Layout, Schedule};
pub use pcs::{BatchOpening, Commitment, FinalWitness, HachiPcs, Proof, State, VERSION};
pub use security::{Security, Shape};
pub use tail::{Tail, TailMode};

// The README's examples, compiled and run as doctests, so that CI checks them. One of them needs
// Greyhound's tail, so they run with the feature `greyhound` only.
#[cfg(all(doctest, feature = "greyhound"))]
#[doc = include_str!("../README.md")]
pub struct ReadmeDoctests;
