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
*R*<sub>*q*</sub> = ℤ<sub>*q*</sub>\[*X*\]/(*X*<sup>64</sup> + 1). An evaluation proof reduces the claim
*f*(*x*) = *y* to LaBRADOR's principal relation, which jali proves. The modulus is a runtime
parameter: any prime *q* ≡ 5 (mod 8) with 2<sup>16</sup> < *q* < 2<sup>62</sup>. The module `tail`
commits to tables of small digits and proves several multilinear evaluation claims over
𝔽<sub>*q*<sup>*K*</sup></sub> with one LaBRADOR proof, as a tail for Hachi's openings.

Part of [kafes](https://github.com/etairi/kafes), Rust implementations of lattice-based
polynomial commitment schemes. Not audited. Not zero knowledge and variable time.

| degree, *q* | commitment | proof |
|---|---|---|
| 2<sup>12</sup>, 2<sup>32</sup> − 99 | 1,280 B | 50,903 B |
| 2<sup>16</sup>, 2<sup>32</sup> − 99 | 1,536 B | 71,297 B |
| 2<sup>20</sup>, 2<sup>32</sup> − 99 | 1,792 B | 62,003 B |
| 2<sup>16</sup>, 2<sup>48</sup> − 59 | 3,840 B | 103,170 B |
| 2<sup>16</sup>, 2<sup>62</sup> − 171 | 2,480 B | 92,700 B |

```toml
[dependencies]
kafes-greyhound = "0.1"
```

## Usage

```rust
use kafes_greyhound::{Commitment, Proof, PublicParams, Security, commit, prove, verify};

// f of degree below 64 * 64 = 4096 over Z_q, q = 2^32 - 99, by its coefficients in [0, q).
let (q, len) = (4_294_967_197u64, 64);
let f: Vec<u64> = (0..64 * len as u64).map(|i| (i * i + 7) % q).collect();

let pp = PublicParams::new(len, q, Security::labrador(), [0u8; 32])?; // matrices from the seed
let pk = pp.prover_key()?;
let (com, opening) = commit(&pp, &pk, &f)?;
let (y, proof) = prove(&pp, &com, &opening, &f, 43)?; // y = f(43)
verify(&pp, &com, 43, y, &proof)?;

// Commitments and proofs encode to bytes, and decode only from their own encodings.
let p = pp.params();
let com = Commitment::from_bytes(p, &com.to_bytes(p))?;
let proof = Proof::from_bytes(p, &proof.to_bytes(p))?;
verify(&pp, &com, 43, y, &proof)?;
# Ok::<(), kafes_greyhound::Error>(())
```

`PublicParams::new` chooses the parameters by the reference's rule for ℓ = `len` ring elements
and the modulus, under a security rule (`Security::labrador()`, the default), and expands the
public matrices from a 32-byte seed. Prover and verifier build the same public parameters. The
prover keeps the opening, the digits of the inner commitments. Everything is deterministic: no
function draws randomness. `examples/greyhound.rs` prints the parameters, times and sizes at any
degree and modulus, `examples/params.rs` the parameter tables, and `examples/tail.rs` the tail's.

## Security

Commitments are binding under Module-SIS, and evaluation proofs are knowledge sound in the random
oracle model, by Theorem 4.1 of the paper, with jali's LaBRADOR for the reduced relation. The
public matrices are independent and uniform, the setting of the paper's binding argument, where
the reference's structured matrices are not. By the usual estimate, the default parameters give
the commitments about 100 bits of security in the core-SVP model (the reference's root Hermite
factor 1.00444, a BKZ block size of about 342), and jali's levels about 128. A `Security` with
another root Hermite factor raises the level, and the sizes.

Commitments and proofs reveal information about the polynomial, and the prover's time depends on
it. [docs/security.md](https://github.com/etairi/kafes/blob/main/greyhound/docs/security.md) gives
the assumptions, the security level, the deviations from the reference and what is not
guaranteed. [docs/parameters.md](https://github.com/etairi/kafes/blob/main/greyhound/docs/parameters.md)
gives the parameter rule and its parameter sets, and
[docs/encodings.md](https://github.com/etairi/kafes/blob/main/greyhound/docs/encodings.md) the
byte formats, the transcript and the expansion of the matrices.

## Performance

On one thread of an AMD EPYC Milan (AVX2, no AVX-512), with the polynomials of the benchmarks:

| degree, *q* | commit | prove | verify |
|---|---|---|---|
| 2<sup>16</sup>, 2<sup>32</sup> − 99 | 12.3 ms | 310 ms | 130 ms |
| 2<sup>20</sup>, 2<sup>32</sup> − 99 | 161 ms | 1.21 s | 619 ms |
| 2<sup>16</sup>, 2<sup>62</sup> − 171 | 15.4 ms | 727 ms | 234 ms |

jali's LaBRADOR proof and its verification take more than 90% of the time. At 48 bits the rule's
first expansion factor, *f* = 2, makes proving 50 times slower than *f* = 3, which also gives a
smaller commitment and proof (`Params::with_expansion`). The numbers are those of a build with
`-C target-cpu=native`: built for baseline x86-64, as a dependency is unless the final build asks
for more, committing is 24 times slower and proving 1.7 times.
[docs/performance.md](https://github.com/etairi/kafes/blob/main/greyhound/docs/performance.md)
gives every measurement, its method and this comparison.

## Testing

The tests check the reduced relation and jali's statement at three moduli, honest proofs and their
rejection when changed, the reference's parameter sets, the challenges against the reference's,
the tail, and the encodings: property tests of their round trips and of garbage, and fuzz targets
of the decoders and of the verifier on changed proofs (`fuzz/`). Proofs at fixed inputs are
pinned by their SHA-256, as regression values.
[docs/testing.md](https://github.com/etairi/kafes/blob/main/greyhound/docs/testing.md) lists what
is tested and where the known answers come from.

## Minimum Rust version

Rust 1.95 (`rust-version`), which CI tests next to the latest stable compiler.

## License

MIT ([LICENSE](https://github.com/etairi/kafes/blob/main/greyhound/LICENSE)). The crate contains
code ported from the authors' C implementation, which is licensed under the Apache License 2.0:
see [NOTICE](https://github.com/etairi/kafes/blob/main/greyhound/NOTICE) and
[LICENSE-APACHE](https://github.com/etairi/kafes/blob/main/greyhound/LICENSE-APACHE).
