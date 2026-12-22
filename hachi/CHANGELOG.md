# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [0.1.0] - 2026-12-22

First release.

### Added

- Hachi (Nguyen, O'Rourke and Zhang, Cryptology ePrint Archive 2026/156): commitments to
  multilinear polynomials and vectors over 𝔽<sub>*q*<sup>*K*</sup></sub> and to multilinear
  polynomials over ℤ<sub>*q*</sub>, for any prime *q* ≡ 5 (mod 8) below 2<sup>63</sup>, and
  openings at points of 𝔽<sub>*q*<sup>*K*</sup></sub> by the recursive protocol of the paper, with
  the number of iterations that gives the smallest proof and packed encodings in 64-bit words.
- Two deviations from the paper, which the crate documentation states: a ring-switching sumcheck
  that binds the partial evaluations of Section 3.2, and iterations that commit their next witness
  by Section 3.1 in place of Section 4.5.
- Options that are not in the paper: masks after Jindo (Section 2.4), merged commitments of a
  polynomial and two vectors, and a tail behind the trait `Tail`, with Greyhound from
  kafes-greyhound as one tail (the module `greyhound_tail`, feature `greyhound`, on by default)
  and a stub for tests (feature `stub-tail`).
- Insecure test parameters only (`HachiChoices::toy`, `HachiChoices::toy_hiding`).
- The example `hachi`, which prints the times and the proof size.
- A Sage script that recomputes the equations of the masked commitment and opening on an instance
  that the tests write (`tests/fixtures/check_masked_spec.py`), and `docs/testing.md`.
