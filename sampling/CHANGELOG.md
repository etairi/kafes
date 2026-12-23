# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [0.1.2] - 2026-12-23

Samples are those of 0.1.1, bit for bit. It needs kafes-simd 0.2.

### Added

- `ShakePrgLanes`: the streams of `ShakePrg::new` for several indices of one seed and domain,
  squeezed in lockstep by `kafes_simd::Shake128Lanes`, several Keccak-f[1600] states at once:
  the bytes that `ShakePrg` reads, faster for many streams such as public matrices.

## [0.1.1] - 2026-12-21

### Added

- `docs/security.md`: the guarantees of the samplers, and for each function what its running time
  depends on.
- Benchmarks (`benches/sampling.rs`, criterion) and `docs/performance.md` with their numbers, the
  machine, the compiler and the commands.

### Changed

- The README and `docs/testing.md` write their formulas with Unicode letters and HTML subscripts
  and superscripts, which GitHub and crates.io render, and the package's description writes
  ℓ₁ for l1.
- The README gives its usage, then short sections on security, performance and testing that
  link to the full texts in `docs/`. Its examples are compiled and run as doctests.

## [0.1.0] - 2026-12-20

First release.

### Added

- `ShakePrg`, a SHAKE128 PRG with length-framed domain separation.
- Exact uniform samplers by rejection for ranges, ℤ<sub>*q*</sub>, boxes and short vectors (`uniform`).
- Exactly uniform challenges from the ℓ<sub>1</sub> ball, and the sparse challenge set of Hachi's
  implementation (`l1ball`).
- Public matrices over *R*<sub>*q*</sub> expanded from a seed, entry by entry (`matrix`).
- Rejection sampling, uniform variant, with the exact acceptance probability (`rej`).
- Discrete Gaussians over the integers from certified tables, and wide ones from the table of
  σ = 16 (`gauss`).
