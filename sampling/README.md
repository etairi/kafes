# kafes-sampling

[![crates.io](https://img.shields.io/crates/v/kafes-sampling.svg)](https://crates.io/crates/kafes-sampling)
[![docs.rs](https://docs.rs/kafes-sampling/badge.svg)](https://docs.rs/kafes-sampling)
[![CI](https://github.com/etairi/kafes/actions/workflows/ci.yml/badge.svg)](https://github.com/etairi/kafes/actions/workflows/ci.yml)
![MSRV 1.95](https://img.shields.io/badge/rustc-1.95+-blue.svg)
![MIT](https://img.shields.io/badge/license-MIT-blue.svg)

Samplers for lattice-based proofs, used by the [kafes](https://github.com/etairi/kafes) crates.

- `prg`: a SHAKE128 PRG with length-framed domain separation (`ShakePrg`).
- `uniform`: exact uniform samplers by rejection, for ranges, ℤ<sub>*q*</sub> and short vectors.
- `l1ball`: exactly uniform challenges from the ℓ<sub>1</sub> ball of ring elements.
- `matrix`: public matrices over *R*<sub>*q*</sub> expanded from a seed, entry by entry.
- `rej`: rejection sampling, uniform variant, with the exact acceptance probability.
- `gauss`: discrete Gaussians over the integers centred at 0, from certified tables.

Part of [kafes](https://github.com/etairi/kafes), Rust implementations of lattice-based
polynomial commitment schemes. Not audited.

```toml
[dependencies]
kafes-sampling = "0.1"
```

## Usage

```rust
use kafes_sampling::{ShakePrg, gauss, l1ball, matrix, uniform};

// A stream from a 32-byte seed, a domain and an index.
let mut prg = ShakePrg::new(&[7u8; 32], b"my-protocol/v1/samples", 0);
let residues = uniform::uniform_mod_q(&mut prg, 4_294_967_197, 64)?; // uniform in [0, q)
let ternary = uniform::short(&mut prg, 3, 64)?; // uniform in {-1, 0, 1}
let gaussian = gauss::gaussian(&mut prg, 2, 64)?; // D_{Z,4}
let challenge = l1ball::sample(&mut prg, 64, 128)?; // uniform in the l1 ball of radius 128
assert!(l1ball::contains(&challenge, 128));

// A public 2 x 3 matrix over Z_q[X]/(X^64 + 1), each entry from its own stream of the seed.
let a = matrix::expand(&[1u8; 32], b"my-protocol/v1/A", 2, 3, 64, 4_294_967_197)?;
assert_eq!((a.len(), a[0].len(), a[0][0].len()), (2, 3, 64));
# Ok::<(), kafes_sampling::Error>(())
```

The same seed, domain and index give the same samples: draw secrets from a secret seed, and never
reuse it with the same domain and index.

## Security

Every uniform sampler is exactly uniform given a uniform source, the challenges exactly uniform on
the ℓ<sub>1</sub> ball, and the Gaussians within statistical distance 2<sup>−186.5</sup> per sample.
Constant time is not a goal, except for the checks of `rej::rej`, on a best-effort basis: the
Gaussian and ℓ<sub>1</sub>-ball samplers take time that depends on their output.
[docs/security.md](https://github.com/etairi/kafes/blob/main/sampling/docs/security.md) says, for
each function, what depends on its values.

## Performance

On one thread of an AMD EPYC Genoa, a stream yields 64 KiB in 109 µs, 4096 uniform residues take
58 µs, 4096 Gaussian samples 0.3 to 0.4 ms, and an ℓ<sub>1</sub>-ball challenge of degree 64 and
radius 128 7 µs. Public matrices read eight streams at once with the vector kernels of kafes-simd,
6.4 ns per coefficient with AVX-512 and 14 ns with AVX2, against 30 ns without a kernel (a
Neoverse N1).
[docs/performance.md](https://github.com/etairi/kafes/blob/main/sampling/docs/performance.md)
gives every measurement and its method.

## Testing

The known answers come from `tests/fixtures/gen_kat.py`, an independent implementation on Python's
`hashlib.shake_128`, and the Gaussian tables from `tests/fixtures/gauss_tables.py` in Sage. The
tests also enumerate every sequence of draws of the samplers at small parameters, which shows
their output exactly uniform, and run chi-square tests.
[docs/testing.md](https://github.com/etairi/kafes/blob/main/sampling/docs/testing.md) lists what
is tested and where the known answers come from.

## Minimum Rust version

Rust 1.95 (`rust-version`), which CI tests next to the latest stable compiler.

## License

MIT ([LICENSE](https://github.com/etairi/kafes/blob/main/sampling/LICENSE)). The crate lists the
works it is ported from in its [NOTICE](https://github.com/etairi/kafes/blob/main/sampling/NOTICE).
