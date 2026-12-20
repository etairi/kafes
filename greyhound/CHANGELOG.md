# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [0.1.0] - 2026-12-20

First release.

### Added

- Greyhound (Nguyen and Seiler, CRYPTO 2024): commitments to polynomials over Z_q for any prime
  q ≡ 5 (mod 8) with 2^16 < q < 2^62, evaluation proofs reduced to LaBRADOR's principal relation,
  and the LaBRADOR proof of that relation by jali 0.4.1, ported from the front end of the authors'
  C implementation (`lattice-dogs/labrador` at commit 8b6626b) with its parameter rule.
- The module `tail`: commitments to tables of small digits and one LaBRADOR proof of several
  multilinear evaluation claims over F_{q^K}, as a tail for Hachi's openings.
- The examples `greyhound` and `tail`, which print parameters, times and sizes.
