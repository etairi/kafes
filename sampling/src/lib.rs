//! Samplers for lattice-based proofs: a SHAKE128 PRG, exact uniform and short samplers, uniform
//! challenges from the $\ell_1$ ball, public matrices from a seed, uniform rejection sampling, and
//! discrete Gaussians.
//!
//! | Module | Contents |
//! |---|---|
//! | [`prg`] | [`ShakePrg`], a framed SHAKE128 stream implementing [`rand::Rng`] |
//! | [`uniform`] | exact $[0, n)$, $[lo, hi]$, $\mathbb Z_q$, $[-\gamma, \gamma]^N$ and $S_\beta$ |
//! | [`l1ball`] | $\lvert C \rvert$ and exactly uniform $c \in C = \lbrace c : \lVert c \rVert_1 \le \omega \rbrace$ |
//! | [`matrix`] | public matrices, entry by entry from a seed |
//! | [`rej`] | $\mathsf{Rej}$, $\mathsf{SimRej}$, masks, the exact acceptance probability $1/M$ |
//! | [`gauss`] | $D_{\mathbb Z,\sigma}$ centred at 0 for $\sigma = 1, 2, 4, 8, 16$ from the certified tables of [`gauss_tables`], and for multiples of 16 from the last table ([`gauss::WideGaussian`]) |
//!
//! **Exactness.** Every uniform sampler is exactly uniform on its set given a uniform source, by
//! rejection on whole words (no modular reduction, no floating point). The Gaussian samplers are
//! exact up to their 192-bit tables (statistical distance below $2^{-186.5}$ per sample at every
//! width computed, [`gauss`]). A rejection loop that fails [`uniform::MAX_TRIES`] times in a row returns
//! [`Error::RejectionLimit`], which a uniform source triggers with probability below $2^{-256}$.
//!
//! **Reproducibility.** The byte-level rules (framing of the PRG input, word order, the order of
//! the draws inside each sampler) are part of each item's documentation, and
//! `tests/fixtures/gen_kat.py` reimplements them in Python on `hashlib.shake_128` to produce the
//! known-answer tests in `tests/fixtures/kat.json`.
//!
//! **Secrets.** Masks and commitment randomness must come from a cryptographic generator, such as
//! a [`ShakePrg`] with a secret uniform seed; [`rej::mask`] enforces this with a
//! [`rand::CryptoRng`] bound. In [`uniform::uniform_below`] and the samplers built on it, the
//! running time depends on the number of rejected words, which is independent of the values
//! returned. Beyond that and [`rej::rej`], whose checks avoid secret-dependent branches, nothing
//! here aims at constant time (the big-integer comparison of [`uniform::uniform_below_big`],
//! used for public challenges, is variable time).

#![forbid(unsafe_code)]
#![deny(missing_docs)]

mod draw;
#[cfg(test)]
mod enumerate;
pub mod error;
pub mod gauss;
pub mod gauss_tables;
pub mod l1ball;
pub mod matrix;
pub mod prg;
pub mod rej;
pub mod uniform;

pub use error::{Error, Result};
pub use prg::{ShakePrg, ShakePrgLanes};

// The README's examples, compiled and run as doctests, so that CI checks them.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
pub struct ReadmeDoctests;
