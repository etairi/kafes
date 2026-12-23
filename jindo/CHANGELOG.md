# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [0.1.0] - 2026-12-24

The first release.

### Added

- Jindo (Hwang, Lee, Seo and Song, Cryptology ePrint Archive 2026/044): commitments to
  multilinear polynomials over ℤ<sub>*p*</sub>, *p* = *b*<sup>*k*</sup> + 1 of 128 to 1024 bits,
  with the coefficient encoding (`JindoPcs::commit`), and evaluation proofs of batches of
  polynomials at one point (`JindoPcs::prove`, `JindoPcs::verify`), with exact discrete Gaussian
  masks, the exact rejection sampling of the paper's Fig. 1 and a bounded number of attempts.
- Security levels of 128 bits (`Security::bits128()`, the default) and 100 bits
  (`Security::bits100()`), and 24 parameter sets at them (`JindoParams::preset`): four fields
  (`PresetField`, of 128, 255 and 512 bits, at 100 bits and, for the fields of 255 and 512 bits,
  at 128 bits) and polynomials of 2<sup>16</sup> to 2<sup>22</sup> coefficients (`PRESET_VARS`),
  one at a time, with masks of φ = 16 (about 2.40 attempts of Π<sub>Agg</sub> per proof). Every
  Module-SIS and Module-LWE instance of every set was costed by the Lattice Estimator (commit
  6876cd0, core-SVP) at its own modulus, bound and columns. `JindoParams::preset` checks each set
  with every relation of `JindoParams::new`, its knowledge error (`JindoParams::knowledge_error_bits`)
  and its statistical errors of hiding (`JindoParams::hiding_error_bits`) against
  2<sup>−λ</sup>. The challenge weights rest on a heuristic for the well-spreadness η of the
  challenges, which the paper uses and does not state, and batches of several polynomials need
  parameters of their own.
- `tools/`: the rule that derived the sets (`params.py`), the Lattice Estimator's scripts and
  tables, the instances of the sets and their costs, and the generator of
  `src/security/presets.rs`.
- An exact verifier: line 9 of Fig. 7 over the integers, **z** range-checked, and the sums of
  norms of lines 7 and 8, decided exactly from the squared norms, which the Module-SIS bounds of
  binding need.
- The relaxed opening of honest commitments (`JindoPcs::open`), for tests.
- Parameters from explicit values (`Choices`, `JindoParams::new`), with every relation between
  them checked, the bounds of the paper's Theorems 3, 5 and 6 and Corollary 1, the Module-SIS
  bounds of binding for the extracted relation (`Bounds::sis_inner`, `Bounds::sis_outer`), and a
  bound on the hiding error of the restart of the masks (`JindoParams::restart_error_bits`). Such
  parameters have no security level.
- Randomness from the caller's cryptographic random source, a `rand::CryptoRng`, whose output
  must stay secret.
- Fiat-Shamir on kafes-transcript (`fs`), and canonical encodings of parameters, commitments and
  proofs.
- The feature `parallel`, on by default: Rayon's threads. Without it everything runs on the
  calling thread, with the same results.
- Benchmarks (`benches/jindo.rs`) of commitments, proofs and verification at the sets of 100 bits
  with the field of 128 bits and of 128 bits with the field of 255 bits, for 2<sup>16</sup>,
  2<sup>18</sup> and 2<sup>20</sup> coefficients.
- `docs/security.md`, with what the paper proves, the statistical errors of hiding, the limit of
  *n*<sub>0</sub> evaluations of a commitment, the malleability of the last message and a
  variant that sends only **r**<sub>1</sub>, `docs/parameters.md`, with the levels, the sets, their
  costs and derivation and the open points, `docs/performance.md`, `docs/encodings.md` and
  `docs/testing.md`.
