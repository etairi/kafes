# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [0.1.2] - 2026-12-23

Products, transforms and every value are those of 0.1.1, bit for bit. It needs kafes-simd 0.2.

### Added

- `lanes`: several elements of 𝔽<sub>*q*<sup>*k*</sup></sub> side by side, behind the trait
  `LaneArith`: in doubles (`Lanes`, `LaneField`, `Doubles`, `width`) for *q* < 2<sup>50</sup>, whose
  loops `kafes_simd::vectorize` compiles for the processor's widest instructions, with the exact
  arithmetic of the transforms, and in eight 64-bit words in Montgomery's form with AVX-512 IFMA
  (`IfmaField`, and `IfmaLanes`, aligned to cache lines) for *q* below about 2<sup>49</sup>.
  `RangeNodes::values_lanes`, with `lane_constants`, `LaneConstants` and `LaneScratch`, evaluates a
  range polynomial at the nodes of several pairs at once with either.
- `par`: the parallel iterators of the kafes crates, Rayon's with the feature `parallel` and
  sequential stand-ins without it.
- The feature `parallel`, on by default: Rayon's threads. Without it every loop runs on the
  calling thread, with the same results.
- `fma::build_instructions`, the vector instructions of the build.

### Changed

- The transforms, products and reductions of `fma` and `rns` run through `kafes_simd::vectorize`:
  compiled for AVX-512, or AVX2 with FMA, when the processor has them, chosen at run time, with the
  lifts, layouts and CRT around them. A build for baseline x86-64, as crates.io's, then multiplies
  as fast as one with `-C target-cpu=native`, where it was 7 to 26 times slower (an EPYC Milan, one
  thread). `fma::vector_instructions` reports the instructions in use.
- A ring of a modulus and degree shares one multiplication plan with the other rings of the same
  modulus and degree, made once per process (the most recent 32 are kept), and the plans' tables
  come from products in place of a power per entry: making a ring, as a parameter rule does for
  every candidate, is many times faster.
- `pow_mod` reduces through the precomputed reciprocal in place of a 128-bit division.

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
