# kafes-math

[![crates.io](https://img.shields.io/crates/v/kafes-math.svg)](https://crates.io/crates/kafes-math)
[![docs.rs](https://docs.rs/kafes-math/badge.svg)](https://docs.rs/kafes-math)
[![CI](https://github.com/etairi/kafes/actions/workflows/ci.yml/badge.svg)](https://github.com/etairi/kafes/actions/workflows/ci.yml)
![MSRV 1.95](https://img.shields.io/badge/rustc-1.95+-blue.svg)
![MIT](https://img.shields.io/badge/license-MIT-blue.svg)

Modulus-generic arithmetic for lattice-based proofs, the arithmetic of the
[kafes](https://github.com/etairi/kafes) crates.

- `zq`, `arith`, `montgomery`: ℤ<sub>*q*</sub> for a runtime prime *q* < 2<sup>63</sup>, and working
  representations (Montgomery's form and lazy reductions) for inner loops.
- `ring`, `rns`, `ntt`, `crt`, `fma`: *R*<sub>*q*</sub> = ℤ<sub>*q*</sub>\[*X*\]/(*X*<sup>*d*</sup> + 1) with exact products
  through a residue number system of NTT primes and a CRT straight to residues modulo *q*.
- `decompose`: balanced gadget decompositions.
- `fqk`, `subfield`: 𝔽<sub>*q*<sup>*k*</sup></sub> in the basis of Hachi (Nguyen, O'Rourke and Zhang, ePrint
  2026/156), the subfield *R*<sub>*q*</sub><sup>*H*</sup>, its trace and the maps between field and ring.
- `nodes`: range polynomials at the nodes of a sumcheck round, by finite differences.

Part of [kafes](https://github.com/etairi/kafes), Rust implementations of lattice-based
polynomial commitment schemes. Not audited.

```toml
[dependencies]
kafes-math = "0.1"
```

[`docs/testing.md`](docs/testing.md) lists what is tested and where the known answers come from.

## License

MIT ([LICENSE](LICENSE)). The crate lists the works it is ported from in its [NOTICE](NOTICE).
