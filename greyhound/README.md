# kafes-greyhound

[![crates.io](https://img.shields.io/crates/v/kafes-greyhound.svg)](https://crates.io/crates/kafes-greyhound)
[![docs.rs](https://docs.rs/kafes-greyhound/badge.svg)](https://docs.rs/kafes-greyhound)
[![CI](https://github.com/etairi/kafes/actions/workflows/ci.yml/badge.svg)](https://github.com/etairi/kafes/actions/workflows/ci.yml)
![MSRV 1.95](https://img.shields.io/badge/rustc-1.95+-blue.svg)
![MIT](https://img.shields.io/badge/license-MIT-blue.svg)

The polynomial commitment scheme Greyhound of Nguyen and Seiler (CRYPTO 2024, Cryptology ePrint
Archive 2024/1293) in Rust, ported from the front end of the authors' C implementation
([lattice-dogs/labrador](https://github.com/lattice-dogs/labrador) at commit 8b6626b), with the
LaBRADOR proof of the reduced relation by [jali-labrador](https://crates.io/crates/jali-labrador).

A polynomial over ℤ<sub>*q*</sub> of degree below 64ℓ is committed to as ℓ elements of
*R*<sub>*q*</sub> = ℤ<sub>*q*</sub>\[*X*\]/(*X*<sup>64</sup> + 1). An evaluation proof reduces the claim
*f*(*x*) = *y* to LaBRADOR's principal relation, which jali proves. The modulus is a runtime
parameter: any prime *q* ≡ 5 (mod 8) with 2<sup>16</sup> < *q* < 2<sup>62</sup>. The module `tail`
commits to tables of small digits and proves several multilinear evaluation claims over
𝔽<sub>*q*<sup>*K*</sup></sub>, *K* ≤ 8, with one LaBRADOR proof, as a tail for Hachi's openings.

Part of [kafes](https://github.com/etairi/kafes), Rust implementations of lattice-based
polynomial commitment schemes. Not audited. Not zero knowledge and variable time.

At 128 bits, the default:

| degree, *q* | commitment | proof |
|---|---|---|
| 2<sup>12</sup>, 2<sup>32</sup> − 99 | 1,280 B | 42,159 B |
| 2<sup>16</sup>, 2<sup>32</sup> − 99 | 1,536 B | 57,588 B |
| 2<sup>20</sup>, 2<sup>32</sup> − 99 | 1,792 B | 64,830 B |
| 2<sup>16</sup>, 2<sup>48</sup> − 59 | 1,536 B | 60,343 B |
| 2<sup>16</sup>, 2<sup>62</sup> − 171 | 1,984 B | 66,506 B |

```toml
[dependencies]
kafes-greyhound = "0.3"
```

## Usage

```rust
use kafes_greyhound::{Commitment, Proof, PublicParams, Security, commit, prove, verify};

// f of degree below 64 * 64 = 4096 over Z_q, q = 2^32 - 99, by its coefficients in [0, q).
let (q, len) = (4_294_967_197u64, 64);
let f: Vec<u64> = (0..64 * len as u64).map(|i| (i * i + 7) % q).collect();

let pp = PublicParams::new(len, q, Security::bits128(), [0u8; 32])?; // matrices from the seed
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

`PublicParams::new` chooses the parameters for ℓ = `len` ring elements, the modulus and the
security level (`Security::bits128()`, the default, or `Security::bits100()`), and expands the
public matrices from a 32-byte seed. Prover and verifier build the same public parameters. The
rule runs jali's planner for each expansion factor, a fraction of a second: `Params::to_bytes` and
`PublicParams::with_params` reuse parameters without it. The first proof or verification under
public parameters also gives jali the matrices, which it keeps transformed for all later ones, and
`PublicParams::prepare` does so ahead of time. The prover keeps the opening, the digits of the
inner commitments. Everything is deterministic: no function draws randomness.
`examples/greyhound.rs` prints the parameters, times and sizes at any degree and modulus,
`examples/params.rs` the parameter tables, and `examples/tail.rs` the tail's.

## Security

Commitments are binding under Module-SIS, and evaluation proofs are knowledge sound in the random
oracle model, by Theorem 4.1 of the paper, with jali's LaBRADOR for the reduced relation. The
public matrices are independent and uniform, the setting of the paper's binding argument, where
the reference's structured matrices are not. A level of λ bits takes the BKZ block size
⌈λ/0.292⌉ of the core-SVP model for the commitments and jali's levels, and challenges that make
the amortization step's term *r*/|*C*| at most 2<sup>−λ</sup>: at 128 bits, the default, a set of
about 2<sup>140.44</sup> challenges with coefficients up to ±3, and at 100 bits the reference's set.
The prover may retry with new challenges up to 64 times, which costs at most 6 bits of that
term. By the usual estimate these are about 128 and 100 bits of security in the core-SVP model:
estimates, not proofs.

Commitments and proofs reveal information about the polynomial, and the prover's time depends on
it. [docs/security.md](https://github.com/etairi/kafes/blob/main/greyhound/docs/security.md) gives
the assumptions, the security level, the deviations from the reference and what is not
guaranteed. [docs/parameters.md](https://github.com/etairi/kafes/blob/main/greyhound/docs/parameters.md)
gives the parameter rule and its parameter sets, and
[docs/encodings.md](https://github.com/etairi/kafes/blob/main/greyhound/docs/encodings.md) the
byte formats, the transcript and the expansion of the matrices.

## Performance

On one thread, with the polynomials of the benchmarks, at 128 bits, on an AMD EPYC Genoa (AVX-512)
and an EPYC Milan (AVX2, no AVX-512), each with jali-labrador's kernels for its instructions:

| degree, *q* | parameters | commit | prove | verify |
|---|---|---|---|---|
| 2<sup>16</sup>, 2<sup>32</sup> − 99, Genoa | 145 ms | 5.57 ms | 126 ms | 83.0 ms |
| 2<sup>20</sup>, 2<sup>32</sup> − 99, Genoa | 214 ms | 67.5 ms | 402 ms | 272 ms |
| 2<sup>16</sup>, 2<sup>32</sup> − 99, Milan | 176 ms | 8.30 ms | 162 ms | 105 ms |
| 2<sup>20</sup>, 2<sup>32</sup> − 99, Milan | 267 ms | 98.7 ms | 510 ms | 330 ms |

The parameters are the rule's choice, once per length and modulus. jali-labrador's LaBRADOR takes
most of a proof and of its verification. The first of either under public parameters also makes the
copy of the matrices that jali-labrador keeps, which takes 56.9 ms at degree 2<sup>20</sup> on the
Genoa. With it a verifier's memory peaks at 230 MB at that degree. The rule takes the factor of the
smallest proof, which at 32 bits is not the fastest: at degree 2<sup>16</sup> *f* = 3 proves in 30%
less time, with a 20% larger proof. The products of kafes-math and the kernels of jali-labrador
choose their vector instructions at run time, so a build for baseline x86-64 commits as fast as one
for x86-64-v3 and proves 3% slower. Against version 0.3.2, on five processors, commitments take 0.49
to 0.63 of the time, proofs 0.49 to 0.76 and verifications 0.65 to 0.88. Against the authors' C
implementation, which runs only on processors with AVX-512, kafes-greyhound with the reference's
parameters commits in 0.52 to 1.06 times its time, faster from degree 2<sup>24</sup> on, and takes
2.11 to 4.63 times as long to prove and 2.58 to 4.90 times as long to verify, on one core of a Xeon
Sapphire Rapids and of the Genoa at degrees 2<sup>20</sup> to 2<sup>26</sup>, most of it in
jali-labrador's LaBRADOR.
[docs/performance.md](https://github.com/etairi/kafes/blob/main/greyhound/docs/performance.md)
gives every measurement, its method and these comparisons.

## Testing

The tests check the reduced relation and jali's statement at three moduli, honest proofs and their
rejection when changed, honest proofs of structured polynomials at both levels (digits at their
largest values, equal columns), the reference's parameter sets, the challenges against the
reference's, the tail, and the encodings: property tests of their round trips and of garbage,
and fuzz targets of the decoders and of the verifier on changed proofs (`fuzz/`). Proofs at fixed inputs are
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
