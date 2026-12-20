# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [0.1.0] - 2026-12-20

First release.

### Added

- Z_q for a runtime prime q < 2^63, with Montgomery and lazy working representations (`zq`,
  `arith`, `montgomery`).
- R_q = Z_q[X]/(X^d + 1) for d up to 4096, with exact products through a residue number system
  of NTT primes and a CRT straight to residues modulo q (`ring`, `rns`, `ntt`, `crt`, `fma`).
- Balanced gadget decompositions (`decompose`).
- F_{q^k} in Hachi's basis for k ∈ {1, 2, 4, 8}, the subfield R_q^H, its trace, the packing map ψ
  and its inverse, and the map E of Hachi's transformation from F_{q^k} to R_q (`fqk`,
  `subfield`).
- Range polynomials at the nodes of a sumcheck round, by finite differences (`nodes`).
