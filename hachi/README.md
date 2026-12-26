# kafes-hachi

[![crates.io](https://img.shields.io/crates/v/kafes-hachi.svg)](https://crates.io/crates/kafes-hachi)
[![docs.rs](https://docs.rs/kafes-hachi/badge.svg)](https://docs.rs/kafes-hachi)
[![CI](https://github.com/etairi/kafes/actions/workflows/ci.yml/badge.svg)](https://github.com/etairi/kafes/actions/workflows/ci.yml)
![MSRV 1.95](https://img.shields.io/badge/rustc-1.95+-blue.svg)
![MIT](https://img.shields.io/badge/license-MIT-blue.svg)

The multilinear polynomial commitment scheme Hachi of Nguyen, O'Rourke and Zhang (Cryptology
ePrint Archive 2026/156) in Rust, on the modulus-generic arithmetic of the kafes crates. It
started from the authors' public prototype
([georgeorourke/hachi-pcs](https://github.com/georgeorourke/hachi-pcs)), which proves one
evaluation of a polynomial over ℤ<sub>*q*</sub> with one iteration, and was generalised and
completed.

The crate commits to multilinear polynomials and vectors over 𝔽<sub>*q*<sup>*K*</sup></sub> and
to multilinear polynomials over ℤ<sub>*q*</sub>, for any prime *q* ≡ 5 (mod 8) below
2<sup>63</sup>, and opens them at points of 𝔽<sub>*q*<sup>*K*</sup></sub> with the recursive
protocol of the paper, running the number of iterations that gives the smallest proof. Options
that are not in the paper: masks after Jindo, merged commitments of a polynomial and two
vectors, and a tail that proves the last table in place of sending it, with Greyhound from
[kafes-greyhound](https://crates.io/crates/kafes-greyhound) as one tail.

Part of [kafes](https://github.com/etairi/kafes), Rust implementations of lattice-based
polynomial commitment schemes. Not audited. Parameters come from security levels of 128 and 100
bits (`HachiChoices::derive`, `GreyhoundTail::derive` with the tail, `HachiChoices::derive_hiding`
with masks), with Module-SIS and the masks' Module-LWE costed by the Lattice Estimator.

```toml
[dependencies]
kafes-hachi = "0.3"
```

## Usage

```rust
use kafes_hachi::{HachiChoices, HachiPcs};
use kafes_math::Ext;

// Hachi over F_{q^4}, q = 2^32 - 99, at the insecure test choices with ring degree 16.
let q = 4_294_967_197u64;
let pcs = HachiPcs::<4>::new(q, HachiChoices::toy(16))?;

// A multilinear polynomial in 10 variables over F_{q^4}, by its 2^10 coefficients, and a point.
let coeffs: Vec<Ext<4>> = (0..1u64 << 10).map(|i| Ext([i, i * i, 7, 0])).collect();
let point: Vec<Ext<4>> = (0..10u64).map(|i| Ext([i + 2, 0, 1, 3])).collect();

let (com, state) = pcs.commit_multilinear_ext(&coeffs, &[1u8; 32])?; // a secret seed
let context = [0u8; 32]; // binds the proof to the caller's transcript
let (y, proof) = pcs.prove_multilinear_ext(&state, &point, &context, &[2u8; 32])?;
pcs.verify_multilinear_ext(&com, 10, &point, &y, &proof, &context)?;

// Commitments and proofs encode to 64-bit words, and decode only from their own encodings.
let com = pcs.commitment_from_words(&pcs.commitment_to_words(&com))?;
let proof = pcs.proof_from_words(&pcs.proof_to_words(&proof))?;
pcs.verify_multilinear_ext(&com, 10, &point, &y, &proof, &context)?;
# Ok::<(), Box<dyn std::error::Error>>(())
```

`HachiChoices` holds the parameters, from which prover and verifier derive the same layouts and
schedules. The prover's methods take a secret 32-byte seed, which only the masks use, and every
opening starts from a 32-byte context. `examples/hachi.rs` prints the times and the proof size
at any number of variables:

```sh
cargo run --release -p kafes-hachi --example hachi -- 16
```

## Deviations from the paper

The crate documentation states each deviation where it is made:

- The partial evaluations of Section 3.2 are bound to the committed polynomial by a
  ring-switching sumcheck. The paper checks them by two linear combinations, which do not bind
  them (Dao et al., Akita, Cryptology ePrint Archive 2026/1983, Appendix J.1).
- Every iteration commits its next witness as Section 3.1 commits a polynomial over the field,
  and reduces its claim exactly, in place of the partial evaluations of Section 4.5. The paper
  checks those by the same two linear combinations as Section 3.2's (its Eq. (24) and (26)),
  which do not bind them either: for *K* > 2 a false set of partial evaluations passes both. Akita's
  Appendix J.1 shows this for Section 3.2, and its argument applies to Section 4.5 unchanged (our
  reading, not stated there).
- The range check runs over the *b* balanced digits of the gadgets, where the paper's Eq. (23)
  runs over {−*b* + 1, …, *b* − 1}.
- The masks (`HachiChoices::hiding`, after Hwang, Lee, Seo and Song, Jindo, Cryptology ePrint
  Archive 2026/044, Section 2.4), the merged commitments and the tail are not in the paper. No
  proof of soundness or hiding covers the merged commitments.

## Security

**Module-SIS by costed instances.** A level admits a Module-SIS instance only if an instance
that the Lattice Estimator costed covers it: the same modulus, at most its rows, at least its bound
and at least its columns, at a cost of at least 2<sup>λ</sup> under both of the estimator's models
of a reduced basis (the GSA and the LGSA), each the least over the column counts that an attack
uses, up to the instance's own. Version 0.2.0 rated it with a table under the GSA alone, under
which some of its choices for 20 variables were below their level under the LGSA, down to 72 bits
at 100 bits
([docs/security.md](https://github.com/etairi/kafes/blob/main/hachi/docs/security.md#the-shape-of-the-reduced-basis-fixed-in-030)).
The costed instances cover the choices of the parameter sets of
[docs/parameters.md](https://github.com/etairi/kafes/blob/main/hachi/docs/parameters.md): for
other sizes, moduli or levels the rules find choices only where costed instances cover a whole
schedule, and otherwise fail with an error that points there.

Three rules pick the choices with the smallest proof at a level of 128 bits
(`Security::bits128()`) or 100 bits (`Security::bits100()`): `HachiChoices::derive` without a
tail, `GreyhoundTail::derive` with Greyhound as the tail (the choices and the tail together), and
`HachiChoices::derive_hiding` with masks. Choices with a level keep every schedule to it. The
tail makes the proofs 4.6 to 30 times smaller:

```rust,no_run
use kafes_hachi::greyhound_tail::GreyhoundTail;
use kafes_hachi::{HachiPcs, Security, Shape, TailMode};
use std::sync::Arc;

// 128 bits over F_{q^8}, q = 2^32 - 99, for polynomials in 20 variables.
let q = 4_294_967_197u64;
let shape = Shape::MultilinearExt(20);
let (choices, tail) = GreyhoundTail::<8>::derive(q, shape, Security::bits128(), [0u8; 32])?;
let pcs = HachiPcs::<8>::new(q, choices)?.with_tail(Arc::new(tail), TailMode::Single)?;
# Ok::<(), Box<dyn std::error::Error>>(())
```

Without a tail the iterations stop shrinking the witness at a table of about 2<sup>20</sup> to
2<sup>22</sup> digits, sent in the clear: proofs of 0.34 to 4.3 MB for 2<sup>16</sup> to
2<sup>24</sup> coefficients. With the tail they are 67 to 161 KB: 80 to 161 KB at 128 bits, of which
82 to 108 KB with *q* = 2<sup>32</sup> − 99 and *K* = 8, and 67 to 126 KB at 100 bits.

A level asks Module-SIS of every matrix at a cost of at least 2<sup>λ</sup> under the core-SVP
model, by the costed instances, and a knowledge error of at most
2<sup>−λ</sup> for a whole opening, the sum over its rounds. The ring switching alone loses about
2*d*/*q*<sup>*K*</sup> per iteration, so 128 bits need more than 2<sup>139</sup> elements in
𝔽<sub>*q*<sup>*K*</sup></sub>: *K* = 8 at a 32-bit modulus, or *K* = 4 from 35 bits. Against
these levels, the paper's parameters (*q* ≈ 2<sup>32</sup>, *K* = 4) are a 100-bit set. With masks
(`HachiChoices::hiding`) a level also asks Module-LWE of their rank at a cost of at least
2<sup>λ</sup>, from another table of the Lattice Estimator, and statistical errors of at most
2<sup>−λ</sup>, and counts the retries of the masked fold in the knowledge error. Masks widen the
first iteration's fold, so they need a larger modulus: from 48 bits `derive_hiding` finds choices
at both levels, with proofs of 83 to 217 KB with the tail, and at 2<sup>32</sup> − 99 only at 100
bits for small polynomials.
[docs/parameters.md](https://github.com/etairi/kafes/blob/main/hachi/docs/parameters.md) states the
conditions, their sources and the parameter sets.

A level refuses merged commitments, which have no proof of soundness, and a tail must be made at
the same level. `HachiChoices::toy` and `HachiChoices::toy_hiding` are test parameters with no
level. Without masks, commitments and proofs are not hiding. With masks, that an opening reveals
nothing beyond its value is not proved here. The crate makes no claim of constant time.

## Performance

On one thread of an AMD EPYC 7B13 (an EPYC Milan, with AVX2), a virtual machine with 8 vCPUs, for
2<sup>20</sup> coefficients over 𝔽<sub>*q*<sup>*K*</sup></sub>, with the choices and the Greyhound
tail of `GreyhoundTail::derive`, version 0.3.1's (the second of two runs):

| level | *q*, *K* | rule | commit | prove | verify | proof |
|---|---|---|---|---|---|---|
| 128 | 2<sup>32</sup> − 99, 8 | 2.46 s | 709 ms | 6.89 s | 692 ms | 87,560 B |
| 128 | 2<sup>48</sup> − 59, 4 | 2.20 s | 797 ms | 3.32 s | 498 ms | 87,360 B |
| 100 | 2<sup>32</sup> − 99, 4 | 1.84 s | 331 ms | 1.73 s | 297 ms | 72,472 B |

The rule runs once per size and modulus, the tail's matrices included, and in parallel over its
candidates with more threads. The sumcheck runs several pairs at a time with the processor's widest
vector instructions (AVX-512 IFMA, AVX2, NEON), chosen at run time, and an opening without the tail
takes 1.2 to 2.8 times less time than in version 0.2.0 on one thread of the same processor, at the
same choices. The tail's LaBRADOR, from jali-labrador since version 0.3.1, chooses its kernels at
run time too: with the tail, version 0.3.1 proves in 0.46 to 0.88 of version 0.3.0's time and
verifies in 0.38 to 0.63 on processors without AVX-512, and in 0.92 to 1.00 and 0.81 to 0.99 on
those with it, with the same proofs. On the EPYC 7B13, proving 2<sup>20</sup> coefficients with the
tail takes 0.35 to 0.74 times as long as without it, and verifying 1.01 to 2.00 times.
[docs/performance.md](https://github.com/etairi/kafes/blob/main/hachi/docs/performance.md) gives
every measurement and its method, other processors among them, 0.3.1's tail against 0.3.0's, and
0.3.0's choices against 0.2.0's.

## Testing

The tests check honest openings of every kind with and without iterations, masks and tails,
their rejection when a value, a point, a context or a word of the proof changes, the encodings
and their sizes, the schedules, and the kernels of the sumchecks against direct computations.
The levels are tested on their costed Module-SIS instances (the list against its JSON lines,
the reductions that a costed instance covers and nothing more, every check reading the instances
of its matrices) and their Module-LWE table (order, monotonicity, lookups), on the paper's
parameters, and by openings with the choices of the three rules at 128 and 100 bits, with and
without the Greyhound tail and with masks. Property tests check that encodings round-trip and
decode only from themselves, edge tests the moduli, sizes and choices at both ends of what the
scheme takes, and fuzz targets the decoders, the verifier and the parameters (`fuzz/`, run for a
minute each in CI). Outputs at fixed inputs are pinned by their SHA-256, as regression values. A
Sage script recomputes the equations of the masked commitment and opening on one instance of each
kind.
[docs/testing.md](https://github.com/etairi/kafes/blob/main/hachi/docs/testing.md) lists what
is tested.

## Minimum Rust version

Rust 1.95 (`rust-version`), which CI tests next to the latest stable compiler.

## License

MIT ([LICENSE](https://github.com/etairi/kafes/blob/main/hachi/LICENSE)). The crate started from
the authors' public prototype, which states no license, and contains none of its code:
see [NOTICE](https://github.com/etairi/kafes/blob/main/hachi/NOTICE).
