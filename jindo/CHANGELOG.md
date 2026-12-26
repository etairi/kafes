# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [0.1.2] - 2026-12-26

Commitments, proofs, values and their encodings are those of 0.1.1, byte for byte, whatever the
number of threads, the feature `parallel` and the vector instructions (`tests/pinned.rs`). It needs
kafes-math 0.1.3 and kafes-simd 0.2.1, for its products of halves and its three-state Keccak
kernel.

### Changed

- Faster again. On one thread at 2<sup>20</sup> coefficients, against 0.1.1 at the presets on the
  five machines of
  [docs/performance.md](https://github.com/etairi/kafes/blob/main/jindo/docs/performance.md),
  expected proofs take 1.8 to 2.4 times less time and verifications 1.5 to 2.0 times less, and
  commitments 1.26 to 1.62 times less on the Neoverse cores and about the same (0.99 to 1.05
  times) on the x86-64 ones. Against the reference implementation (ringo-snark at `3067427`) at its
  parameters, on the same machines: verifications 1.6 to 2.5 times faster, expected proofs 1.02 to
  1.49 times faster but on the EPYC Genoa (1.24 times slower), and commitments 1.34 to 2.00 times
  faster on the EPYC Milan and the Neoverse cores and 1.09 times slower on the Sapphire Rapids and
  the Genoa.
- Transforms of primes below 2<sup>51</sup> on doubles, each product exact by fused
  multiply-adds (with AVX2 or AVX-512, and with NEON on AArch64), and with AVX-512 IFMA on 52-bit
  words where the processor has it, in place of the transforms on words, which the other primes
  keep, and on x86-64 the build's own instructions (`KAFES_SCALAR`).
- The commitment keeps the transforms of the sub-polynomials' encodings, of their randomness and
  of **t̂** in the first primes of *q* and *q*<sub>*o*</sub>, where those cover the aggregates of
  Π<sub>Agg</sub>, with the parameters' digest, and the prover takes them from the opening in place
  of transforming the sub-polynomials again. An opening without them, or of other parameters, is
  transformed as before, with the same proof.
- The Gaussian masks take the draws of kafes-sampling's `WideGaussian` (the same samples, which a
  test compares) from the words of their streams, squeezed 24 streams at a time, which the widest
  Keccak kernels of kafes-simd cover whole.
- The commitment squeezes the randomness of eight sub-polynomials at a time, checks the
  coefficients in the pass that copies them into the opening, and encodes them column by column
  into one buffer.
- Montgomery's reduction in the field holds the carry of each step for the next, in place of a
  loop that carried it up, and copies its limbs in loops of constant length.
- The responses of Π<sub>Quad</sub> are sums of words in the vector instructions, the verifier's
  line 9 runs in `i128` where its bound fits 126 bits, integers of two words that fit one are
  reduced as words, and the bits of the proof are packed 64 at a time.
- On AArch64 the sums of products of primes below 2<sup>54</sup> take kafes-simd's NEON kernel of
  products of halves, four pairs at a time, where the compiler left the loop scalar.
- On one thread the loops run on the calling thread, without Rayon's jobs (kafes-math's
  `par::loops`).

### Added

- The parameters of the reference implementation (ringo-snark at `3067427`) as explicit `Choices`:
  the benchmarks' group `ref` at 2<sup>16</sup>, 2<sup>18</sup> and 2<sup>20</sup> coefficients, and
  in `tests/pinned.rs` the bytes of proofs at them (2<sup>20</sup> with `--include-ignored`),
  recorded with 0.1.0. Tests of the transforms on doubles and with IFMA against kafes-math's
  `NttPlan`, of the masks against `WideGaussian`, of the commitment's randomness against
  `ShakePrg`, of the field's combinations against big integers, and of proofs from openings
  without kept transforms against those with them.

## [0.1.1] - 2026-12-25

Commitments, proofs, values and their encodings are those of 0.1.0, byte for byte, for the same
inputs and random sources, whatever the number of threads, the feature `parallel` and the vector
instructions (`tests/pinned.rs`). It needs kafes-simd 0.2 as a dependency of its own.

### Changed

- Faster commitments, proofs and verification. On one thread at 2<sup>20</sup> coefficients of an
  EPYC Milan (AVX2), against 0.1.0, commitments take 2.07 and 2.03 times less time, expected
  proofs 1.90 and 2.08 times less and verifications 3.08 and 3.18 times less, at 100 bits with the
  field `P128K4` and at 128 bits with `P255K8`. With AVX-512 (Sapphire Rapids, Genoa) and on
  Neoverse V2 and N1 cores, commitments take 2.9 to 3.4 times less time, expected proofs 1.7 to
  2.4 times and verifications 2.5 to 3.7 times
  ([docs/performance.md](https://github.com/etairi/kafes/blob/main/jindo/docs/performance.md)).
- The rings take transforms of their own (Harvey's lazy butterflies with Shoup products, the
  evaluations in bit-reversed order, the last two stages of each direction on blocks of four
  entries) in place of kafes-math's `NttPlan`, whose natural order the public matrices keep: they
  are reordered once, when they are made.
- A sum of products in a ring is reduced once per coefficient, and for primes below 2<sup>54</sup>
  its products are split into halves of 27 bits and summed in three 64-bit accumulators, a loop of
  32-bit vector multiplications. **A** **f** and **B**′ **r**<sub>1</sub> share their inverse
  transforms.
- The transforms and the sums of products run in `kafes_simd::vectorize`, compiled for AVX2 or
  AVX-512 where the processor has them (the build's own code elsewhere, with NEON on AArch64), and
  for primes below 2<sup>52</sup> the sums of products take AVX-512 IFMA where the processor has
  it (`kafes_simd::vectorize_ifma`). The tests compare every choice.
- The prover computes the aggregates of Π<sub>Agg</sub> as exact products in bases of 50-bit
  primes, with the transforms of the sub-polynomials' entries made once per proof (for a proof at
  2<sup>20</sup> coefficients about 49 MB with `P128K4` and 85 MB with `P255K8` while it runs), and
  decodes the mask's evaluation with one reduction per coefficient.
- The masks' streams are squeezed eight at a time (kafes-sampling's `ShakePrgLanes`, with
  kafes-simd's Keccak kernels), each read as before.
- The encoding takes two digits per division when *b*<sup>2</sup> < 2<sup>64</sup>, canonical values
  come from one Montgomery reduction, the field's arithmetic is compiled for 2, 3, 4 and 8 limbs
  apart, and uniform elements are drawn on limbs with the draws of kafes-sampling's
  `uniform_below_big`.
- Reductions, lifts and roundings run on words (Barrett's and Montgomery's reductions, the lifts of
  one or two primes without big integers, the roundings of the commitment as integers), and the
  verifier's products by sparse challenges accumulate in place, in loops without branches.

### Added

- `tests/pinned.rs`: the SHA-256 of the commitments, the values and the proof at fixed inputs and
  seeded sources, for toy sets of fields of 128 to 1024 bits and for the benchmarked presets,
  recorded with 0.1.0. Tests of the transforms against kafes-math's `NttPlan` and of the vector
  kernel of the sums of products against sums in 128 bits, for every choice of vector
  instructions.

## [0.1.0] - 2026-12-24

The first release.

### Added

- Jindo (Hwang, Lee, Seo and Song, Cryptology ePrint Archive 2026/044): commitments to
  multilinear polynomials over ℤ<sub>*p*</sub>, *p* = *b*<sup>*k*</sup> + 1 of 128 to 1024 bits,
  with the coefficient encoding (`JindoPcs::commit`), and evaluation proofs of batches of
  polynomials at one point (`JindoPcs::prove`, `JindoPcs::verify`), with exact discrete Gaussian
  masks, the exact rejection sampling of the paper's Fig. 1 and a bounded number of attempts.
- Security levels of 128 bits (`Security::bits128()`, the default) and 100 bits
  (`Security::bits100()`), and 24 parameter sets at them (`JindoParams::preset`): four fields
  (`PresetField`, of 128, 255 and 512 bits, at 100 bits and, for the fields of 255 and 512 bits,
  at 128 bits) and polynomials of 2<sup>16</sup> to 2<sup>22</sup> coefficients (`PRESET_VARS`),
  one at a time, with masks of φ = 16 (about 2.40 attempts of Π<sub>Agg</sub> per proof). Every
  Module-SIS and Module-LWE instance of every set was costed by the Lattice Estimator (commit
  6876cd0, core-SVP) at its own modulus, bound and columns. `JindoParams::preset` checks each set
  with every relation of `JindoParams::new`, its knowledge error (`JindoParams::knowledge_error_bits`)
  and its statistical errors of hiding (`JindoParams::hiding_error_bits`) against
  2<sup>−λ</sup>. The challenge weights rest on a heuristic for the well-spreadness η of the
  challenges, which the paper uses and does not state, and batches of several polynomials need
  parameters of their own.
- `tools/`: the rule that derived the sets (`params.py`), the Lattice Estimator's scripts and
  tables, the instances of the sets and their costs, and the generator of
  `src/security/presets.rs`.
- An exact verifier: line 9 of Fig. 7 over the integers, **z** range-checked, and the sums of
  norms of lines 7 and 8, decided exactly from the squared norms, which the Module-SIS bounds of
  binding need.
- The relaxed opening of honest commitments (`JindoPcs::open`), for tests.
- Parameters from explicit values (`Choices`, `JindoParams::new`), with every relation between
  them checked, the bounds of the paper's Theorems 3, 5 and 6 and Corollary 1, the Module-SIS
  bounds of binding for the extracted relation (`Bounds::sis_inner`, `Bounds::sis_outer`), and a
  bound on the hiding error of the restart of the masks (`JindoParams::restart_error_bits`). Such
  parameters have no security level.
- Randomness from the caller's cryptographic random source, a `rand::CryptoRng`, whose output
  must stay secret.
- Fiat-Shamir on kafes-transcript (`fs`), and canonical encodings of parameters, commitments and
  proofs.
- The feature `parallel`, on by default: Rayon's threads. Without it everything runs on the
  calling thread, with the same results.
- Benchmarks (`benches/jindo.rs`) of commitments, proofs and verification at the sets of 100 bits
  with the field of 128 bits and of 128 bits with the field of 255 bits, for 2<sup>16</sup>,
  2<sup>18</sup> and 2<sup>20</sup> coefficients.
- `docs/security.md`, with what the paper proves, the statistical errors of hiding, the limit of
  *n*<sub>0</sub> evaluations of a commitment, the malleability of the last message and a
  variant that sends only **r**<sub>1</sub>, `docs/parameters.md`, with the levels, the sets, their
  costs and derivation and the open points, `docs/performance.md`, `docs/encodings.md` and
  `docs/testing.md`.
