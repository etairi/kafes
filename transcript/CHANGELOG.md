# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [0.1.2] - 2026-12-23

Transcripts and challenges are those of 0.1.1, byte for byte.

### Changed

- It needs kafes-simd 0.2, as the other kafes crates now do, so that a build has one kafes-simd.
- The performance notes (`docs/performance.md`) measure five processors, x86-64 with AVX2 or
  AVX-512 and AArch64.

## [0.1.1] - 2026-12-21

### Added

- `docs/security.md`: domain separation, and what the transcript does not do.
- Benchmarks (`benches/transcript.rs`, criterion) and `docs/performance.md` with their numbers, the
  machine, the compiler and the commands.

### Changed

- `docs/testing.md` writes its formulas with Unicode letters and HTML superscripts, which GitHub
  renders.
- The README gives its usage, then short sections on security, performance and testing that
  link to the full texts in `docs/`. Its examples are compiled and run as doctests.

## [0.1.0] - 2026-12-20

First release.

### Added

- `Transcript`: a framed, domain-separated Fiat-Shamir transcript on SHAKE128 with operation
  names, an attempt counter, forks and ratcheting challenges, with known answers from an
  independent Python implementation.
