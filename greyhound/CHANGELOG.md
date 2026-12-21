# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [0.1.1] - 2026-12-21

### Added

- `docs/security.md` (what is guaranteed, under which assumptions, the security level, and the
  deviations from the reference that bear on security), `docs/parameters.md` (the parameter
  rule, the security levels and the parameter sets) and `docs/encodings.md` (the byte formats,
  the transcript and the expansion of the public matrices).
- Benchmarks (`benches/greyhound.rs`, criterion) of the setup, commitments, proofs and
  verification at five degrees and moduli and of the tail, and `docs/performance.md` with their
  numbers, the machine, the compiler and the commands.
- The example `params`, which prints the parameters and sizes of the rule at four moduli and
  seven degrees.
- Property tests of the encodings (`tests/encodings.rs`), tests at the edges of the supported
  moduli, lengths and layouts (`tests/edges.rs`), and fuzz targets of the decoders and the
  verifiers (`fuzz/`, for cargo-fuzz).

### Changed

- The README and `docs/testing.md` write their formulas with Unicode letters and HTML subscripts
  and superscripts, which GitHub and crates.io render, and the package's description names the
  objects in words.
- The README gives its usage, then short sections on security, performance and testing that
  link to the full texts in `docs/`. Its examples are compiled and run as doctests.

### Fixed

- `Params::derive` computes the predicted witness norm in 128 bits. In 64 bits it overflowed for
  polynomials of more than about 2<sup>28.5</sup> ring elements at *q* = 2<sup>62</sup> − 171 and
  2<sup>37</sup> at 2<sup>48</sup> − 59: with overflow checks the rule panicked, and without them it
  chose the ranks for a wrapped value of the norm. The parameters of shorter polynomials are
  unchanged, and so are commitments and proofs. `Params::predicted_norm_sq` saturates at
  `u64::MAX`.
- `verify`, `prove_front`, `Relation::new` and `Relation::with_challenges` return
  `Error::Shape` for a commitment or *u*<sub>2</sub> other than κ<sub>1</sub> ring elements of
  64 residues below *q*, and `verify` for a point or value of *q* or more. Commitments built by
  hand with a coefficient of 2<sup>*L*</sup> or more made the transcript's encoding panic under
  debug assertions, and other shapes reached jali, which refused them with a misleading
  error. Decoded commitments and proofs were not affected.

## [0.1.0] - 2026-12-20

First release.

### Added

- Greyhound (Nguyen and Seiler, CRYPTO 2024): commitments to polynomials over ℤ<sub>*q*</sub> for
  any prime *q* ≡ 5 (mod 8) with 2<sup>16</sup> < *q* < 2<sup>62</sup>, evaluation proofs reduced
  to LaBRADOR's principal relation, and the LaBRADOR proof of that relation by jali 0.4.1, ported
  from the front end of the authors' C implementation (`lattice-dogs/labrador` at commit 8b6626b)
  with its parameter rule.
- The module `tail`: commitments to tables of small digits and one LaBRADOR proof of several
  multilinear evaluation claims over 𝔽<sub>*q*<sup>*K*</sup></sub>, as a tail for Hachi's openings.
- The examples `greyhound` and `tail`, which print parameters, times and sizes.
