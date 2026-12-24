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
//! Version 0.1.0 proves and verifies openings end to end at the 32-bit profile of the paper's
//! evaluation, $q = p_{32} = 2^{32} - 99$ and $k = 4$, on schedules of one or more folds
//! ([`Schedule`], [`Akita`]):
//!
//! - **Setup**: the public matrices are prefix views of one flat stream of uniform residues,
//!   expanded from a 32-byte seed by kafes-sampling's SHAKE128 streams (Section 4.3).
//! - **Commitment**: the two-tier Ajtai commitment with a ring degree per matrix and a sliced
//!   outer commitment (Section 4.5), its outer image sent as it is or compressed.
//! - **Compression** (Sections 2.7 and 4.5, App. G, Table 10, [`Level::compressed`]): at a
//!   compressed level the outer image of the commitment that the fold opens and the fold's opening
//!   image each go through two binary maps of rank one, at ring degrees 64 and 32, so that a
//!   commitment and an opening payload take 32 residues, 128 bytes. The fold's relation checks
//!   both chains, and the fused sum-check restricts their digits to $\lbrace -1, 0 \rbrace$.
//! - **Opening methods** (Sections 5.3 and 8.1, [`OpeningMethod`]): the paper's analysed policy,
//!   its Eq. (127). The folds of levels 0 and 1 open their claims by direct coefficient packing:
//!   the commitment puts each run of $d_A$ evaluations in the monomials of one ring element, the
//!   partial evaluations lie in the carrier ring $E\[Y\]/(Y^{d_{car}} + 1)$, and the fold
//!   challenges lie in the subring $\mathbb F_q\[Y\]/(Y^{d_{car}} + 1)$, embedded in the ring of
//!   $\mathbf A$ by $Y \mapsto X^{k h_{car}}$. Every later fold and the terminal open theirs by
//!   the evaluation trace, after the tensor reduction (Section 5.2).
//! - **Folds** (Section 5, Fig. 4): the partial evaluations bound by one $\mathbf D$ commitment,
//!   the sparse fold challenges, the successor witness committed, the digit range check by a
//!   product tree on $s = w(w + 1)$ (Section 6.1), the ring relation by the quotient lift
//!   (Section 7.3), with the carrier row of a packing fold over $E$, and the fused relation
//!   sum-check of degree 3 (Section 7.4).
//! - **Terminal** (Section 8.2): the last fold binds the inner state of its successor, and the
//!   terminal reveals the partials and the response and checks them directly.
//! - **Encodings** (App. L.1 and L.2, [`Akita::proof_to_bytes`], [`Akita::commitment_to_bytes`]):
//!   canonical bytes whose every count and width the schedule fixes, without a header, which
//!   decode only from themselves.
//! - **The analysed family** ([`Schedule::check`]): schedules outside the paper's family (F1) to
//!   (F3) of its Section 9.3 are refused, as far as a [`Schedule`] can leave it: another opening
//!   method than Eq. (127)'s, a root that is not compressed, compression that resumes after it
//!   stopped.
//! - **Parameter sets** ([`Schedule::preset`], [`Security`]): schedules at 100 bits for
//!   polynomials of $2^{16}$, $2^{20}$, $2^{22}$ and $2^{24}$ evaluations ([`PRESET_VARS`]), whose
//!   Module-SIS instances the Lattice Estimator costs at the level and whose Fiat-Shamir error,
//!   the paper's Eq. (195), is at most $2^{-100}$ for [`QUERY_BUDGET`] $= 2^{15}$ queries to the
//!   random oracle, with the paper's knowledge error computed exactly
//!   ([`Schedule::knowledge_error_bits`], [`Schedule::fiat_shamir_bits`]). Their proofs take
//!   71,987 to 78,916 bytes and their commitments 128.
//!
//! The parts below them: the field $E$ on kafes-math's `Fqk<4>` in the paper's ring-subfield
//! basis, multilinear tables in the paper's little-endian variable order, a sum-check engine in
//! both of the paper's round formats, Fiat-Shamir on kafes-transcript, and the fold challenges
//! with the operator-norm filter of App. H.1 and the exact sizes of their families.
//!
//! **Not yet**: the quotient-free check, the exact $\ell_2$ route, setup offloading, batches of
//! several claims or groups, the terminal's last-block variant, a prefix code for the terminal's
//! response (App. L.2), a level of 128 bits, and a rule for schedules other than the presets.
//! **Only the presets carry a security claim**: for any other schedule nothing checks the
//! Module-SIS condition (S1) of the paper's Definition 9.2 (the crate's `docs/parameters.md`). The
//! verifier evaluates the relation's public weights from their structure (the paper's App. B and
//! C), in time linear in the matrices of the setup and in the ring elements of each witness, not
//! in its entries.
//!
//! ## Example
//!
//! A schedule with a security claim comes from [`Schedule::preset`], as in the README's example:
//! `Schedule::preset(16, Security::bits100())` for $2^{16}$ evaluations. The schedule below is a
//! caller's own, one compressed fold and the terminal on a polynomial of 12 variables, with
//! parameters chosen for speed (no security claim): the root's $2^{12}$ evaluations form 8
//! blocks of 2 ring elements of degree 256, packed by coefficients, with fold challenges in the
//! subring of degree 64 of the paper's family [`D64`], and the terminal opens the fold's witness
//! of $2^{16}$ entries in 32 blocks.
//!
//! ```
//! use kafes_akita::{Akita, D64, Ext, Level, MODULUS, OpeningMethod, Schedule, Terminal};
//!
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! let level = Level {
//!     d_a: 256,
//!     method: OpeningMethod::Packing { d_car: 64 },
//!     n_a: 1,
//!     block: 2,
//!     b_open: 16,
//!     d_b: 32,
//!     n_b: 1,
//!     slices: 2,
//!     family: D64,
//!     b_fold: 16,
//!     fold_digits: 4,
//!     d_d: 32,
//!     n_d: 1,
//!     b_quot: 16,
//!     b_range: 16,
//!     nonces: 16,
//!     compressed: true,
//! };
//! // The terminal's response is at most 32 blocks times |c|_1 = 51 times 16.
//! let terminal = Terminal { d_a: 64, n_a: 1, block: 32, family: D64, bound: 32 * 51 * 16, nonces: 16 };
//! let schedule = Schedule { variables: 12, base: 16, levels: vec![level], terminal };
//! let akita = Akita::new(&schedule, &[0; 32])?;
//!
//! let f: Vec<u64> = (0..1u64 << 12).map(|x| x * x % MODULUS).collect();
//! let point: Vec<Ext<4>> = (0..12u64).map(|j| Ext([j + 1, 2 * j, 3, j * j])).collect();
//! let value = akita.evaluate(&f, &point)?;
//! let (commitment, opening) = akita.commit(&f)?;
//! let proof = akita.prove(&[1; 32], &commitment, &opening, &point, &value)?;
//! akita.verify(&[1; 32], &commitment, &point, &value, &proof)?;
//!
//! // Commitments and proofs encode to bytes, and decode only from their own encodings.
//! let bytes = akita.proof_to_bytes(&proof);
//! assert_eq!(bytes.len(), akita.proof_bytes());
//! let proof = akita.proof_from_bytes(&bytes)?;
//! let commitment = akita.commitment_from_bytes(&akita.commitment_to_bytes(&commitment))?;
//! assert_eq!(akita.commitment_bytes(), 128);
//! akita.verify(&[1; 32], &commitment, &point, &value, &proof)?;
//! # Ok(())
//! # }
//! ```
//!
//! ## Errors
//!
//! [`Error`] for parameters, sampling and the prover, [`VerifyError`] for the verifier.
//!
//! ## Features
//!
//! - `parallel` (on by default): Rayon's threads for the sum-check rounds, the multilinear tables,
//!   the commitments and the fold challenges. Without it everything runs on the calling thread,
//!   with the same results.
#![forbid(unsafe_code)]
#![deny(missing_docs)]

pub mod error;

mod challenges;
mod commit;
mod compress;
mod ctx;
mod encode;
mod field;
mod fold;
mod fs;
mod fused;
mod lanes;
mod mle;
mod packing;
mod pcs;
mod range;
mod relation;
mod schedule;
mod security;
mod setup;
mod structured;
mod sumcheck;
mod tensor;
mod terminal;
#[cfg(test)]
mod testing;
mod trace;

pub use challenges::{D64, D64_L2, D128, D256, D512, D1024, D2048, Family};
pub use error::{Error, Result, VerifyError};
pub use kafes_math::Ext;
pub use pcs::{Akita, Commitment, EXTENSION_DEGREE, Opening, Proof};
pub use schedule::{Level, OpeningMethod, Schedule, Terminal};
pub use security::{PRESET_VARS, QUERY_BUDGET, Security};

/// The modulus $q = p_{32} = 2^{32} - 99$ of the base field.
pub const MODULUS: u64 = field::P32;

// The README's example, compiled and run as a doctest, so that CI checks it.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
pub struct ReadmeDoctests;
