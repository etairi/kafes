# kafes

[![CI](https://github.com/etairi/kafes/actions/workflows/ci.yml/badge.svg)](https://github.com/etairi/kafes/actions/workflows/ci.yml)
![MSRV 1.95](https://img.shields.io/badge/rustc-1.95+-blue.svg)
![MIT](https://img.shields.io/badge/license-MIT-blue.svg)

Rust implementations of lattice-based polynomial commitment schemes. *Kafes* is Turkish for both
cage and lattice. One crate per scheme, on shared crates for the arithmetic, the samplers and the
Fiat-Shamir transcript:

| Crate | Contents | Release |
|---|---|---|
| [`kafes-akita`](akita) | Akita (Dao et al., ePrint 2026/1983): commitments to multilinear polynomials over ℤ<sub>*q*</sub> for *q* = 2<sup>32</sup> − 99, compressed to 128 bytes, and evaluation proofs at points of 𝔽<sub>*q*<sup>4</sup></sub> by folds and a terminal, with parameter sets at a security level of 100 bits | [![crates.io](https://img.shields.io/crates/v/kafes-akita.svg)](https://crates.io/crates/kafes-akita) [![docs.rs](https://docs.rs/kafes-akita/badge.svg)](https://docs.rs/kafes-akita) |
| [`kafes-greyhound`](greyhound) | Greyhound (Nguyen and Seiler, CRYPTO 2024, ePrint 2024/1293): commitments to polynomials over ℤ<sub>*q*</sub>, evaluation proofs reduced to LaBRADOR's principal relation, and the LaBRADOR proof of that relation by [jali](https://github.com/etairi/jali) | [![crates.io](https://img.shields.io/crates/v/kafes-greyhound.svg)](https://crates.io/crates/kafes-greyhound) [![docs.rs](https://docs.rs/kafes-greyhound/badge.svg)](https://docs.rs/kafes-greyhound) |
| [`kafes-hachi`](hachi) | Hachi (Nguyen, O'Rourke and Zhang, ePrint 2026/156): commitments to multilinear polynomials and vectors over 𝔽<sub>*q*<sup>*K*</sup></sub> and to multilinear polynomials over ℤ<sub>*q*</sub>, recursive evaluation proofs, optional masks, and Greyhound as an optional tail, at security levels of 128 and 100 bits with rules that derive the parameters | [![crates.io](https://img.shields.io/crates/v/kafes-hachi.svg)](https://crates.io/crates/kafes-hachi) [![docs.rs](https://docs.rs/kafes-hachi/badge.svg)](https://docs.rs/kafes-hachi) |
| [`kafes-jindo`](jindo) | Jindo (Hwang, Lee, Seo and Song, ePrint 2026/044): commitments to multilinear polynomials over prime fields ℤ<sub>*p*</sub> of 128 to 1024 bits, encoded into a lattice ring, and hiding evaluation proofs of batches at one point, with parameter sets at security levels of 128 and 100 bits for four fields | [![crates.io](https://img.shields.io/crates/v/kafes-jindo.svg)](https://crates.io/crates/kafes-jindo) [![docs.rs](https://docs.rs/kafes-jindo/badge.svg)](https://docs.rs/kafes-jindo) |
| [`kafes-math`](math) | modulus-generic arithmetic: ℤ<sub>*q*</sub> for a runtime prime *q*, exact products in *R*<sub>*q*</sub> = ℤ<sub>*q*</sub>\[*X*\]/(*X*<sup>*d*</sup> + 1), gadget decompositions, 𝔽<sub>*q*<sup>*k*</sup></sub> in Hachi's subfield basis, *R*<sub>*q*</sub><sup>*H*</sup> and the maps between field and ring | [![crates.io](https://img.shields.io/crates/v/kafes-math.svg)](https://crates.io/crates/kafes-math) [![docs.rs](https://docs.rs/kafes-math/badge.svg)](https://docs.rs/kafes-math) |
| [`kafes-sampling`](sampling) | a SHAKE128 PRG, exact uniform and short samplers, ℓ<sub>1</sub>-ball challenges, matrices expanded from a seed, uniform rejection sampling and discrete Gaussians | [![crates.io](https://img.shields.io/crates/v/kafes-sampling.svg)](https://crates.io/crates/kafes-sampling) [![docs.rs](https://docs.rs/kafes-sampling/badge.svg)](https://docs.rs/kafes-sampling) |
| [`kafes-transcript`](transcript) | a framed, domain-separated Fiat-Shamir transcript on SHAKE128 | [![crates.io](https://img.shields.io/crates/v/kafes-transcript.svg)](https://crates.io/crates/kafes-transcript) [![docs.rs](https://docs.rs/kafes-transcript/badge.svg)](https://docs.rs/kafes-transcript) |
| [`kafes-simd`](simd) | the only `unsafe` code: vector kernels chosen at run time (several Keccak-f[1600] states at once with AVX2, AVX-512 and NEON, and the AVX2, AVX-512 and IFMA code of the other crates through `vectorize`), each returning what the portable code returns | [![crates.io](https://img.shields.io/crates/v/kafes-simd.svg)](https://crates.io/crates/kafes-simd) [![docs.rs](https://docs.rs/kafes-simd/badge.svg)](https://docs.rs/kafes-simd) |

Every crate follows the same rules:

- Known answers and fixtures come from independent implementations in Python or Sage, with the
  scripts that generate them. Each crate's `docs/testing.md` lists what is tested,
  `docs/security.md` what is guaranteed and under which assumptions, and `docs/performance.md`
  what its benchmarks (`benches/`) measured, on which machine.
- A crate guarantees only what its documentation states. Greyhound and its LaBRADOR proofs run in
  variable time and are not zero knowledge, as in the reference implementation. The few checks
  written without secret-dependent branches (such as `kafes_sampling::rej`) are constant time on a
  best-effort basis only, since Rust does not guarantee constant-time code generation.
- The only `unsafe` code is in `kafes-simd`, whose kernels are tested against the portable code.
  The other crates forbid it.
- CI checks the formatting, Clippy, the documentation, the packages, the benchmarks' build and
  the tests on Linux (x86-64 and arm64), macOS and Windows, with Rust 1.95 and the latest stable
  Rust, and runs the fuzz targets of the decoders, verifiers and parameters (`greyhound/fuzz` and
  `hachi/fuzz`), on every push and weekly.

Not audited. Vulnerabilities are reported as [`SECURITY.md`](SECURITY.md) describes. Interfaces
and proof formats may change before 1.0.

## Building

```sh
cargo test --workspace
cargo run --release -p kafes-greyhound --example greyhound -- 16
cargo bench -p kafes-greyhound
```

`cargo docs-<crate>` (for example `cargo docs-greyhound`) builds a crate's documentation with its
formulas rendered by KaTeX, as on docs.rs. The vector kernels (AVX2, AVX-512 and IFMA on x86-64,
NEON on AArch64) are chosen at run time, so a dependent needs no build flags for them, and so are
those of jali-labrador's LaBRADOR in kafes-greyhound. On x86-64 the repository builds for
x86-64-v3 (`.cargo/config.toml`), in which kafes-greyhound proves about 5% faster than in a build
for baseline x86-64 on an EPYC Milan. Setting `KAFES_SCALAR` keeps the portable code instead of
the vector kernels.

## License

Copyright 2026 Erkan Tairi. Licensed under the [MIT License](LICENSE). Each crate lists the works
it is ported from in its `NOTICE`. `kafes-greyhound` contains code ported from the C
implementation of LaBRADOR and Greyhound by their authors, which is licensed under the Apache
License 2.0: see [greyhound/NOTICE](greyhound/NOTICE).
