# kafes-jindo

[![crates.io](https://img.shields.io/crates/v/kafes-jindo.svg)](https://crates.io/crates/kafes-jindo)
[![docs.rs](https://docs.rs/kafes-jindo/badge.svg)](https://docs.rs/kafes-jindo)
![MSRV 1.95](https://img.shields.io/badge/rustc-1.95+-blue.svg)
![MIT](https://img.shields.io/badge/license-MIT-blue.svg)

The polynomial commitment scheme Jindo of Hwang, Lee, Seo and Song (Cryptology ePrint Archive
2026/044) in Rust, on the arithmetic of the kafes crates, written from the paper and independent
of the authors' reference implementation.

The crate commits to multilinear polynomials over prime fields ℤ<sub>*p*</sub> with *p* =
*b*<sup>*k*</sup> + 1 of 128 to 1024 bits, whose elements it encodes as their digits of base *b* in
*R* = ℤ\[*X*\]/(*X*<sup>*d*</sup> + 1), with an inner and an outer Ajtai commitment compressed by
rounding. It proves the values of a batch of committed polynomials at one point with the paper's
three reductions, Π<sub>Split</sub>, Π<sub>Agg</sub> and Π<sub>Quad</sub>, masked for evaluation
hiding.

Part of [kafes](https://github.com/etairi/kafes), Rust implementations of lattice-based
polynomial commitment schemes. Not audited. Parameter sets at security levels of 128 and 100 bits
(`JindoParams::preset`), for four fields of 128 to 512 bits and polynomials of 2<sup>16</sup> to
2<sup>22</sup> coefficients, with Module-SIS and Module-LWE costed by the Lattice Estimator.

```toml
[dependencies]
kafes-jindo = "0.1"
```

## Usage

```rust
use kafes_jindo::params::ntt_primes;
use kafes_jindo::{Choices, JindoParams, JindoPcs};

// Toy parameters, with no security level: p = b^8 + 1 of 256 bits, ring degree 64.
let b = 4_294_967_276;
let mut choices = Choices {
    b, k: 8, d: 64,
    m0: 2, m1: 2, n0: 2, // the shape: N = m0 m1 n0 (d / k) = 64 coefficients
    mu: 1, kappa: 1, nu: 1, // the ranks of the inner and outer Module-SIS and of Module-LWE
    q: ntt_primes(64, 50, 2, &[])?, q_o: ntt_primes(64, 49, 2, &[])?,
    log_bt: 40, log_bu: 40, // the rounding divisors 2^40
    chi: b, weight: 8, sigma: 16, log_m: (1, 4), attempts: 32, batch: 1,
};
choices.sigma = choices.least_sigma()?; // the least width of the masks for M = e^(1/4)
let pcs = JindoPcs::new(JindoParams::new(choices)?, &[0u8; 32])?; // matrices from the seed

// A multilinear polynomial by its coefficients, X_0 the least significant bit of an index.
let field = pcs.field();
let coeffs: Vec<_> = (0..pcs.params().len() as u64).map(|i| field.from_u64(i * i + 1)).collect();
let point: Vec<_> = (0..pcs.params().vars() as u64).map(|i| field.from_u64(i + 2)).collect();

let mut rng = rand::rng(); // a cryptographic random source, whose output must stay secret
let (commitment, opening) = pcs.commit(&coeffs, &mut rng)?;
let context = [0u8; 32]; // binds the proof to the caller's transcript
let (values, proof) = pcs.prove(&[&opening], &point, &context, &mut rng)?;
pcs.verify(&[commitment.clone()], &point, &values, &proof, &context)?;

// Commitments and proofs encode to bytes, and decode only from their own encodings.
let commitment = pcs.commitment_from_bytes(&pcs.commitment_to_bytes(&commitment)?)?;
let proof = pcs.proof_from_bytes(&pcs.proof_to_bytes(&proof)?)?;
pcs.verify(&[commitment], &point, &values, &proof, &context)?;
# Ok::<(), Box<dyn std::error::Error>>(())
```

`Choices` holds the explicit values, and `JindoParams::new` checks every relation between them and
computes the bounds of the paper's theorems, with no security level. Prover and verifier build the
same `JindoPcs` from the parameters and the 32-byte seed of the public matrices. The prover keeps
the opening of each commitment, and `prove` takes up to `batch` openings and proves their values at
one point. At a level, `JindoParams::preset` gives the parameters:

```rust,no_run
use kafes_jindo::{JindoParams, JindoPcs, PresetField, Security};

// 128 bits, the field of 255 bits (b = 3611623616, k = 8), polynomials of 2^20 coefficients.
let params = JindoParams::preset(PresetField::P255K8, 20, Security::bits128())?;
let pcs = JindoPcs::new(params, &[0u8; 32])?;
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Features

- The paper's commitment (its Fig. 3) and evaluation proof (Figs. 5 to 7, and Appendix C for
  batches at one point), with the coefficient encoding. The slot encoding over extension fields
  is not implemented.
- An exact verifier, where the reference implementation is not: line 9 of Fig. 7 holds exactly
  over the integers, **z** is range-checked, and lines 7 and 8 bound the paper's sums of norms,
  decided exactly. Further deviations from the reference, all toward the paper: **t̂** is absorbed
  before the challenge **c**, *x*<sup>\*</sup> is never 0, the challenges are exactly uniform, the
  masks are exact discrete Gaussians and the rejection sampling is exact.
- Evaluation hiding, the paper's Theorem 7 for one evaluation of a commitment, up to statistical
  errors that
  [docs/security.md](https://github.com/etairi/kafes/blob/main/jindo/docs/security.md) lists.
  A commitment stays hidden through at most *n*<sub>0</sub> evaluations, at points whose vectors
  **w**<sub>0</sub> are linearly independent, and through one if *n*<sub>0</sub> = 1.
- Proofs are malleable, as in the paper: anyone can re-randomize the identity block of the last
  response, so a proof is no identifier. Knowledge soundness is unaffected.
- Non-interactive proofs by Fiat-Shamir on kafes-transcript, and canonical encodings of
  parameters, commitments and proofs
  ([docs/encodings.md](https://github.com/etairi/kafes/blob/main/jindo/docs/encodings.md)).
- The feature `parallel`, on by default: Rayon's threads. Without it everything runs on the
  calling thread, with the same results.
- Vector instructions chosen at run time (kafes-simd): the rings' transforms run on doubles with
  AVX2, AVX-512 or NEON, or with AVX-512 IFMA, their sums of products with AVX2, AVX-512, IFMA or
  NEON, and the masks' streams are squeezed 24 at a time by Keccak kernels, with the same results
  ([docs/performance.md](https://github.com/etairi/kafes/blob/main/jindo/docs/performance.md)).
- Not yet: parameters at a level for other fields and sizes and for batches of several
  polynomials, which take explicit values without a level, and fuzz targets.

## Security

Two levels, 128 bits (`Security::bits128()`, the default) and 100 bits (`Security::bits100()`),
and 24 parameter sets at them (`JindoParams::preset(field, vars, level)`): the fields `P128K4`
(*b* = 2<sup>32</sup> − 80, *k* = 4) and `P128K8` (*b* = 60256, *k* = 8) of 128 bits at 100 bits,
and `P255K8` (*b* = 3611623616, *k* = 8) and `P512K16` (*b* = 2<sup>32</sup> − 50, *k* = 16) of
255 and 512 bits at both, for 2<sup>16</sup>, 2<sup>18</sup>, 2<sup>20</sup> and 2<sup>22</sup>
coefficients. The sets have commitments of 72 to 896 KiB and proofs of 264 KiB to 1.6 MiB, and a
proof takes about 2.40 attempts of Π<sub>Agg</sub> on average.

- The levels rest on the Lattice Estimator's costs (commit 6876cd0, core-SVP 2<sup>0.292β</sup>)
  of each set's Module-SIS instances, in the Euclidean norm at the bounds of the relation that the
  paper's Corollary 1 extracts, and of its Module-LWE instance, each costed at its own modulus,
  bound and columns. The crate cannot cost them itself: `tools/` holds the rule, the instances and
  their costs.
- `JindoParams::preset` checks every set with every relation of `JindoParams::new`, its knowledge
  error, computed exactly, and its statistical errors of hiding, the restart of the masks
  included, against 2<sup>−λ</sup>.
- The challenge weights rest on a **heuristic** for the well-spreadness η of the challenges, a
  reconstruction of the one that the paper uses and does not state. The fields of 128 bits have
  no set at 128 bits: their knowledge error is at least (*A* + 1) · 2*d*/*p*, above
  2<sup>−128</sup>.
- A batch of several polynomials at one point needs parameters of its own: the sets open one
  polynomial at a time.
- `JindoParams::new` takes explicit values without a level, and the test parameters are toys.

[docs/parameters.md](https://github.com/etairi/kafes/blob/main/jindo/docs/parameters.md) gives the
sets, their costs, how they were derived and the open points, and
[docs/security.md](https://github.com/etairi/kafes/blob/main/jindo/docs/security.md) what the paper
proves, what the crate adds and where it stops: hiding for at most *n*<sub>0</sub> evaluations of
a commitment, and proofs that anyone can re-randomize.

## Side channels

The crate makes no claim of constant time: the field arithmetic, the encoding, the Gaussian
sampler, the rejection sampling and the number of attempts take time that depends on the
polynomial, the randomness and the proof. The blinders, the commitment randomness and the masks
come from the caller's cryptographic random source (`rand::CryptoRng`), whose output must stay
secret, and the crate does not zeroize them.
[docs/security.md](https://github.com/etairi/kafes/blob/main/jindo/docs/security.md) gives the
assumptions, what the paper proves and what this crate adds and leaves out.

## Performance

On one thread of an AMD EPYC Milan (AVX2), the rest of the machine loaded by other jobs, at the
parameter sets, for 2<sup>16</sup> and 2<sup>20</sup> coefficients:

| level | field | *N* | commit | prove | verify | commitment | proof |
|---|---|---|---|---|---|---|---|
| 100 | `P128K4` | 2<sup>16</sup> | 17.6 ms | 27.3 ms | 3.88 ms | 76,801 B | 277,141 B |
| 100 | `P128K4` | 2<sup>20</sup> | 404 ms | 180 ms | 10.1 ms | 159,745 B | 685,077 B |
| 128 | `P255K8` | 2<sup>16</sup> | 43.9 ms | 56.0 ms | 6.07 ms | 100,353 B | 399,781 B |
| 128 | `P255K8` | 2<sup>20</sup> | 702 ms | 397 ms | 15.5 ms | 212,993 B | 1,063,461 B |

A proof takes 2.40 attempts of Π<sub>Agg</sub> on average, and its time here is the expected one,
from two measurements: a proof of one attempt plus 1.40 times the time of an attempt.

At the parameters of the authors' reference implementation (ringo-snark at `3067427`, in Go:
*d* = 1024 and the same field of 255 bits, with *q* and *q*<sub>*o*</sub> 2 and 3 bits larger
here), on one thread of this machine and of four others, kafes-jindo verified 1.6 to 2.5 times
faster than the reference, proved 1.02 to 1.49 times faster (the expected time) and committed 1.34
to 2.00 times faster, but for two machines with AVX-512 IFMA: on a Xeon Sapphire Rapids its
commitment took 1.09 times as long as the reference's (282 against 259 ms), and on an EPYC Genoa
its commitment 1.09 times as long and its proof 1.24 times (97 against 78 ms). There the
reference's transforms with IFMA are faster, its opening is reused rather than allocated, and its
masks are rounded Gaussians from AES-CTR, cheaper to draw than kafes-jindo's exact ones from
SHAKE128, which keep its proofs those of 0.1.0.
[docs/performance.md](https://github.com/etairi/kafes/blob/main/jindo/docs/performance.md) gives
every measurement, at 2<sup>18</sup> coefficients too, the method, and what makes the comparison
with the reference inexact.

## Testing

The tests check every operation of the field, the encoding and the rings against big-integer
oracles, honest commitments and proofs at fields of 128 and 256 bits, alone and in batches, with
edge polynomials and points, the rejection of every part of a proof and of a statement when
changed, the exact comparison of sums of norms, the bounds and relations of the parameters, and
the encodings by property tests. Every parameter set of the levels reproduces the sizes, bounds and
errors that its script computes, with weights that are the least, and proofs at the sets of
2<sup>16</sup> coefficients verify. Outputs at fixed inputs are pinned by their SHA-256, as
regression values.
[docs/testing.md](https://github.com/etairi/kafes/blob/main/jindo/docs/testing.md) lists what is
tested.

## Minimum Rust version

Rust 1.95 (`rust-version`).

## License

MIT ([LICENSE](https://github.com/etairi/kafes/blob/main/jindo/LICENSE)). The crate contains no
code of the authors' reference implementation: see
[NOTICE](https://github.com/etairi/kafes/blob/main/jindo/NOTICE).
