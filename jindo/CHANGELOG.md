# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [Unreleased]

The first release, 0.1.0. Its parameters have no security level: the levels of 128 and 100 bits,
and the rule that derives parameters at a level, await the Lattice Estimator's tables, and
`Security` and `JindoParams::derive` are a stub until then.

### Added

- Jindo (Hwang, Lee, Seo and Song, Cryptology ePrint Archive 2026/044): commitments to
  multilinear polynomials over ℤ<sub>*p*</sub>, *p* = *b*<sup>*k*</sup> + 1 of 128 to 1024 bits,
  with the coefficient encoding (`JindoPcs::commit`), and evaluation proofs of batches of
  polynomials at one point (`JindoPcs::prove`, `JindoPcs::verify`), with exact discrete Gaussian
  masks, the exact rejection sampling of the paper's Fig. 1 and a bounded number of attempts.
- An exact verifier: line 9 of Fig. 7 over the integers, **z** range-checked, and the sums of
  norms of lines 7 and 8, decided exactly from the squared norms, which the Module-SIS bounds of
  binding need.
- The relaxed opening of honest commitments (`JindoPcs::open`), for tests.
- Parameters from explicit values (`Choices`, `JindoParams`), with every relation between them
  checked, the bounds of the paper's Theorems 3, 5 and 6 and Corollary 1, the Module-SIS bounds of
  binding for the extracted relation (`Bounds::sis_inner`, `Bounds::sis_outer`), and a bound on the
  hiding error of the restart of the masks (`JindoParams::restart_error_bits`).
- Randomness from the caller's cryptographic random source, a `rand::CryptoRng`, whose output
  must stay secret.
- Fiat-Shamir on kafes-transcript (`fs`), and canonical encodings of parameters, commitments and
  proofs.
- The feature `parallel`, on by default: Rayon's threads. Without it everything runs on the
  calling thread, with the same results.
- `docs/security.md`, with what the paper proves, the statistical errors of hiding, the limit of
  *n*<sub>0</sub> evaluations of a commitment, the malleability of the last message and a
  variant that sends only **r**<sub>1</sub>, and `docs/encodings.md`, `docs/testing.md` and
  `docs/parameters.md`.
