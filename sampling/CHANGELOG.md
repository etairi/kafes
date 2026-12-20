# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [0.1.0] - 2026-12-20

First release.

### Added

- `ShakePrg`, a SHAKE128 PRG with length-framed domain separation.
- Exact uniform samplers by rejection for ranges, Z_q, boxes and short vectors (`uniform`).
- Exactly uniform challenges from the l1 ball, and the sparse challenge set of Hachi's
  implementation (`l1ball`).
- Public matrices over R_q expanded from a seed, entry by entry (`matrix`).
- Rejection sampling, uniform variant, with the exact acceptance probability (`rej`).
- Discrete Gaussians over the integers from certified tables, and wide ones from the table of
  σ = 16 (`gauss`).
