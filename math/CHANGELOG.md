# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [0.1.1] - 2026-12-21

### Added

- `docs/security.md`: exactness, the checks of moduli and inputs, and side channels.
- Benchmarks (`benches/math.rs`, criterion) and `docs/performance.md` with their numbers, the
  machine, the compiler and the commands.

### Changed

- The README and `docs/testing.md` write their formulas with Unicode letters and HTML subscripts
  and superscripts, which GitHub and crates.io render, and the package's description names the
  objects in words.
- The README gives its usage, then short sections on security, performance and testing that
  link to the full texts in `docs/`. Its examples are compiled and run as doctests.

## [0.1.0] - 2026-12-20

First release.

### Added

- ℤ<sub>*q*</sub> for a runtime prime *q* < 2<sup>63</sup>, with Montgomery and lazy working
  representations (`zq`, `arith`, `montgomery`).
- *R*<sub>*q*</sub> = ℤ<sub>*q*</sub>\[*X*\]/(*X*<sup>*d*</sup> + 1) for *d* up to 4096, with exact products through a
  residue number system of NTT primes and a CRT straight to residues modulo *q* (`ring`, `rns`,
  `ntt`, `crt`, `fma`).
- Balanced gadget decompositions (`decompose`).
- 𝔽<sub>*q*<sup>*k*</sup></sub> in Hachi's basis for *k* ∈ {1, 2, 4, 8}, the subfield *R*<sub>*q*</sub><sup>*H*</sup>, its trace, the packing
  map ψ and its inverse, and the map *E* of Hachi's transformation from 𝔽<sub>*q*<sup>*k*</sup></sub> to *R*<sub>*q*</sub> (`fqk`,
  `subfield`).
- Range polynomials at the nodes of a sumcheck round, by finite differences (`nodes`).
