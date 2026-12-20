# kafes-greyhound

[![crates.io](https://img.shields.io/crates/v/kafes-greyhound.svg)](https://crates.io/crates/kafes-greyhound)
[![docs.rs](https://docs.rs/kafes-greyhound/badge.svg)](https://docs.rs/kafes-greyhound)
[![CI](https://github.com/etairi/kafes/actions/workflows/ci.yml/badge.svg)](https://github.com/etairi/kafes/actions/workflows/ci.yml)
![MSRV 1.95](https://img.shields.io/badge/rustc-1.95+-blue.svg)
![MIT](https://img.shields.io/badge/license-MIT-blue.svg)

The polynomial commitment scheme Greyhound of Nguyen and Seiler (CRYPTO 2024, Cryptology ePrint
Archive 2024/1293) in Rust, ported from the front end of the authors' C implementation
([lattice-dogs/labrador](https://github.com/lattice-dogs/labrador) at commit 8b6626b), with the
LaBRADOR proof of the reduced relation by [jali](https://crates.io/crates/jali).

A polynomial over ℤ<sub>*q*</sub> of degree below 64ℓ is committed to as ℓ elements of
*R*<sub>*q*</sub> = ℤ<sub>*q*</sub>\[*X*\]/(*X*<sup>64</sup> + 1). An evaluation proof reduces the claim *f*(*x*) = *y*
to LaBRADOR's principal relation, which jali proves. The modulus is a runtime parameter: any
prime *q* ≡ 5 (mod 8) with 2<sup>16</sup> < *q* < 2<sup>62</sup>. The module `tail` commits to
tables of small digits and proves several multilinear evaluation claims over 𝔽<sub>*q*<sup>*K*</sup></sub> with one
LaBRADOR proof, as a tail for Hachi's openings.

Not zero knowledge, as the reference and jali's LaBRADOR, and variable time. The deviations from
the reference are documented in the crate documentation.

Part of [kafes](https://github.com/etairi/kafes), Rust implementations of lattice-based
polynomial commitment schemes. Not audited.

```toml
[dependencies]
kafes-greyhound = "0.1"
```

## Usage

```rust
use kafes_greyhound::{PublicParams, Security, commit, prove, verify};

fn main() -> Result<(), kafes_greyhound::Error> {
    // f of degree below 64 * 256 over Z_q, q = 2^32 - 99, by its coefficients in [0, q).
    let (q, len) = (4294967197, 256);
    let f: Vec<u64> = (0..64 * len as u64).map(|i| (i * i + 7) % q).collect();

    let pp = PublicParams::new(len, q, Security::labrador(), [0u8; 32])?; // matrices from the seed
    let pk = pp.prover_key()?;
    let (com, opening) = commit(&pp, &pk, &f)?;
    let (y, proof) = prove(&pp, &com, &opening, &f, 43)?; // y = f(43)
    verify(&pp, &com, 43, y, &proof)?;
    Ok(())
}
```

`examples/greyhound.rs` prints the parameters, times and sizes at any degree and modulus, and
`examples/tail.rs` those of the tail. [`docs/testing.md`](docs/testing.md) lists what is tested and where the known answers come from.

## License

MIT ([LICENSE](LICENSE)). The crate contains code ported from the authors' C implementation,
which is licensed under the Apache License 2.0: see [NOTICE](NOTICE) and
[LICENSE-APACHE](LICENSE-APACHE).
