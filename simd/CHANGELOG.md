# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [0.1.0] - 2026-12-20

First release.

### Added

- Keccak-f[1600] on several states at once with AVX2 and AVX-512 on x86-64, and SHAKE128 of
  several messages in lockstep (`Shake128Lanes`), each returning what the portable code returns.
- `keep_below`: the words of a SHAKE128 block below a bound, with AVX-512F.
- `kernels()`, the kernels the processor has, and the environment variable `KAFES_SCALAR`, which
  keeps the portable code.
