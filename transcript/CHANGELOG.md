# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [Unreleased]

### Changed

- `docs/testing.md` writes its formulas with Unicode letters and HTML superscripts, which GitHub
  renders.

## [0.1.0] - 2026-12-20

First release.

### Added

- `Transcript`: a framed, domain-separated Fiat-Shamir transcript on SHAKE128 with operation
  names, an attempt counter, forks and ratcheting challenges, with known answers from an
  independent Python implementation.
