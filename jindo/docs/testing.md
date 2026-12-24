# kafes-jindo: Testing

Part of the documentation of kafes-jindo, whose
[README](https://github.com/etairi/kafes/blob/main/jindo/README.md) gives the overview.

## What is tested

Most tests of the protocol run at toy parameters with no security level, of ring degree 64, with
*q* and *q*<sub>*o*</sub> products of two NTT primes of 50 and 49 bits, *B*<sub>*t*</sub> =
*B*<sub>*u*</sub> = 2<sup>40</sup>, challenges of weight 8, ln *M* = 1/4, 32 attempts and the least
σ: a small shape (*m*<sub>0</sub> = *m*<sub>1</sub> = *n*<sub>0</sub> = 2, μ = κ = ν = 1, batches of
up to 3) and one with several rows in every matrix (*m*<sub>0</sub> = 4, *m*<sub>1</sub> = 2,
*n*<sub>0</sub> = 4, μ = 2, κ = 3, ν = 2, batches of up to 2). Their fields are of 128 bits (*b* =
4294967244, *k* = 4), of 256 bits (*b* = 4294967276, *k* = 8), and the reference implementation's
field of 128 bits (*b* = 60256, *k* = 8). The levels and the parameter sets of
`JindoParams::preset` have tests of their own, and proofs at the sets of 2<sup>16</sup>
coefficients. The prover's random source in the tests is ChaCha20 seeded with fixed values, so that
the tests repeat.

* **The field** (unit tests of `src/zp`): the arithmetic against num-bigint modulo *p* at twelve
  fields of 128 to 1024 bits with *k* = 2 to 32, at random elements and at the edges (0, 1, 2,
  *b*, (*p* ± 1)/2, *p* − 2, *p* − 1): sums, differences, negations, products, powers and
  inverses, the conversions from integers of any size and sign, the canonical bytes (round
  trips, and the rejection of other lengths and of values of *p* or more, by proptest on any
  bytes), the uniform sampler against kafes-sampling's, and the rejection of every parameter the
  constructors refuse, composite *p* among them.
* **The encoding** (`src/celpc`): Ecd against the base-*b* digits of big-integer division, at the
  place *i* + γ*j*, with Ecd(*p* − 1) = *bX*<sup>(*k*−1)γ+*i*</sup>, Dcd(Ecd(*v*)) = *v* at random
  vectors, at the edges and by proptest, Dcd against its formula in big integers for
  coefficients of every size and sign, Dcd as a ring homomorphism on sums and negacyclic
  products, the paper's Lemma 8 for encodings of scalars, and the products of
  ℤ<sub>*p*</sub>\[*X*\]/(*X*<sup>γ</sup> − *b*) against big integers.
* **The rings** (`src/rns`): *R*<sub>*Q*</sub> for bases of one to eight NTT primes at degrees 64
  to 4096 against big-integer arithmetic modulo *Q*: the generated primes, centered lifts at the
  edges and by proptest, sums, products by the transforms, prepared and by matrices, products by
  sparse ternary elements, exact squared norms with every coefficient at ±(*Q* − 1)/2, the
  rounding ⌊*x*/2<sup>*k*</sup>⌉ for *k* from 0 to 63 into the same and into other bases with ties
  rounded down, and exact integer products at the edge of what a basis covers. The vector kernel
  of the sums of products (halves of 27 bits) against sums in 128 bits, at the largest residues
  below 2<sup>54</sup> and the most pairs of one call, for every choice of vector instructions.
* **The transforms** (`src/ntt.rs`): the forward transform against kafes-math's `NttPlan` (in its
  natural order, the evaluations bit-reversed) at every degree from 2 to 4096 for primes of 40 to
  62 bits, at random residues, at *p* − 1 and with unreduced inputs, the round trips, for every
  choice of vector instructions, and the lazy Shoup product at the edges.
* **Words and packed integers** (`src/word.rs`, `src/bits.rs`): the primality test against trial
  division and known composites (Carmichael numbers, strong pseudoprimes, squares of primes), the
  factorization, and the packing at every width from 0 to 127 bits, with the rejection of values
  beyond their range, of non-zero padding and of other lengths, by proptest.
* **Exact arithmetic** (`src/arith.rs`): the products by sparse challenges and by encodings of
  scalars against the schoolbook product, sums of squares against big integers, and the exact
  decision of √*x* + √*y* + √*z* ≤ *B* that lines 7 and 8 use, against an oracle of fixed-point
  square roots with 192 fractional bits: for every *x*, *y*, *z* up to 40 and *B* up to 20, at
  random values of up to 320 bits with *B* at the floor of the sum and next to it, in four orders
  of the terms, and at squares of roots of 150 bits, with *B* their sum and each square moved by
  one, which moves the sum by about 2<sup>−151</sup>.
* **Rejection sampling** (`src/rej.rs`): the exact Bernoulli trials against exp(−γ) for small and
  for ratios far beyond 128 bits, the sums of the pieces beyond 128 bits, the refusal of bad
  inputs, and the acceptance rate against 1/*M* for masks of *D*<sub>σ</sub>.
* **Parameters** (`src/params/tests.rs`): every relation of `JindoParams::new` at its boundary,
  the bounds against their formulas in floating point, the least σ, the bound of the restart's
  hiding error against its formula (21 bits for the small set, whose exact error is
  2<sup>−22.3</sup>, and at most the formula and within 3 bits of it at seven shapes), the
  canonical bytes and the digest.
* **Levels and parameter sets** (`src/security/tests.rs`): every set of `JindoParams::preset`
  passes `JindoParams::new` and its level, and its commitment and proof sizes, its two Module-SIS
  bounds (exact integers), the whole bits of its knowledge error, of its statistical errors of
  hiding and of the restart, its σ (the least for ln *M* = 449/512) and its attempts are those
  that `tools/params.py` computes with its own copy of the crate's formulas, in Python's exact
  integers and fractions. One weight less leaves every set's knowledge error above
  2<sup>−λ</sup>, so the weights are the least. One set exists for each field, size and level,
  and the others are refused. The heuristic η, computed in rationals, against its formula in
  floating point for *d* = 512 to 2048 and seven weights, even and odd, and against the paper's
  η ≈ 2<sup>−126.6</sup> at weight 35, *d* = 1024. The exact comparison of a fraction with
  2<sup>−β</sup> at its boundaries.
* **The parameter sets' costs** (`tools/params.py --check`, not a Rust test): every Module-SIS and
  Module-LWE instance of every set costed by the Lattice Estimator at its level, and every rank at
  least the least that reaches it
  ([docs/parameters.md](https://github.com/etairi/kafes/blob/main/jindo/docs/parameters.md)).
* **The verifier's checks** (unit tests of `src/verify.rs`), on an honest proof with its own
  challenges: each check fails on its own when one value changes (**z** moved by *q*, which keeps
  line 9 modulo *q* but not over the integers, among them), a proof whose (**f**<sup>\*</sup>,
  **r**, **h**) has its concatenation within *B̄* but the sum of its norms above it is rejected,
  and two proofs of one commitment at one point under two contexts reveal the sub-evaluations
  Dcd(*ŷ*<sub>*i*</sub>), while two under one context show the same values.
* **Evaluation proofs** (`tests/pcs.rs`): batches of one to three polynomials verify at the
  three fields, with one and several rows, and their values are the evaluations, computed by the
  monomials. Honest commitments pass the relaxed opening, and other polynomials, commitments and
  openings do not. Edge polynomials (zero, every coefficient *p* − 1) and points (zero, all *p* −
  1, zero coordinates) and univariate points *x*<sub>*j*</sub> = *x*<sup>2<sup>*j*</sup></sup>
  verify. Wrong values, points, commitments, orders, contexts, batch sizes, parameters and public
  matrices are rejected, and bad prover inputs are errors. Proofs are deterministic in a seeded
  source, and with the system's source (`rand::rng()`) commitments and proofs differ each time and
  all verify. Rejected attempts restart, and with one attempt allowed some proofs fail. At the
  set of 100 bits with 2<sup>16</sup> coefficients of the field of 128 bits with *k* = 4, a proof
  verifies, the commitment opens and the encodings have the lengths of the parameters.
* **Tampering** (`tests/tamper.rs`), at both fields of the shape with several rows and a batch of
  two: every integer part of a proof changed at nine places by up to six amounts, every field
  element,
  every other attempt index, and every part of the statement, are all rejected, by a check of the
  protocol within the ranges and as malformed beyond them. The exception is the identity block
  **r**<sub>2</sub> of **r**, whose single changes verify (the malleability that
  [docs/security.md](https://github.com/etairi/kafes/blob/main/jindo/docs/security.md) states),
  while a change of four coefficients to the end of their range is rejected.
* **Encodings** (`tests/encodings.rs`, proptest): commitments and proofs of any values within
  their ranges round-trip at the lengths of the parameters, the decoders never panic on any bytes,
  whatever decodes encodes back to the same bytes, the encoders refuse values beyond their ranges,
  and an honest proof with any bit changed fails to decode or to verify, unless the change is in
  **r**<sub>2</sub>.
* **Pinned outputs** (`outputs_are_pinned` in `tests/pcs.rs`): the parameter digest, and the
  SHA-256 of the parameters' bytes and of a commitment and a proof at fixed inputs and a seeded
  source. And `tests/pinned.rs`: the SHA-256 of the commitments, the values and the proof of a
  batch at fixed inputs and seeded sources, for ten toy sets of fields of 128 to 1024 bits (2 to
  16 limbs, *k* = 4 to 32) and the presets of the benchmarks at 2<sup>16</sup> coefficients,
  recorded with 0.1.0, before the arithmetic was optimized, so that every optimized path gives the
  same bytes. They are the same with one, three, eight and thirteen threads, without the feature
  `parallel`, with `KAFES_SCALAR` set (the portable code everywhere), and on processors with
  AVX2, AVX-512 with IFMA and NEON. These are regression
  values of this implementation, not independent known answers.
* **Ignored tests**, run with `--ignored`: the mean number of attempts against *M* over 400
  proofs, a shape of the paper's size (*d* = 1024, *N* = 2<sup>14</sup>, μ = ν = 4, κ = 3, *w* =
  35, a batch of two), whose proofs verify and whose commitments open, proofs at the other five
  sets of 2<sup>16</sup> coefficients (every field and level), and the pinned bytes of the other
  four presets of 2<sup>16</sup> coefficients and of the benchmarked presets of 2<sup>20</sup>.
* The examples of the README and of the crate documentation, as doctests.
* **Without the feature `parallel`** (`cargo test -p kafes-jindo --no-default-features`): the same
  tests on the calling thread, the pinned outputs included.

## Not tested yet

- No fuzz targets of the decoders and of the verifier.
- No known answers from the reference implementation: it serializes nothing, its proofs draw from
  the system's randomness, and its transcript and its expansion of the matrices differ from this
  crate's by design.
- No statistical test of the simulator of the paper's Theorem 7 against real transcripts.
- No proofs at the parameter sets of more than 2<sup>16</sup> coefficients in the tests that run
  by default: the ignored pinned bytes prove and verify at the two benchmarked sets of
  2<sup>20</sup>, and the benchmarks (`benches/jindo.rs`) at 2<sup>18</sup> and 2<sup>20</sup>.
- The costs of the sets' instances are the Lattice Estimator's, which the crate does not carry:
  the tests check the sets against the numbers of `tools/params.py`, and `--check` against the
  estimator's outputs in `tools/`.

## Running the tests

```sh
cargo test -p kafes-jindo
cargo test -p kafes-jindo --no-default-features
cargo test -p kafes-jindo -- --ignored
RAYON_NUM_THREADS=1 cargo test -p kafes-jindo --test pinned -- --include-ignored
KAFES_SCALAR=1 cargo test -p kafes-jindo --test pinned -- --include-ignored
```
