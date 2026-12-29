# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [0.3.3] - 2026-12-29

Parameters, commitments and proofs are those of 0.3.2, byte for byte, and the API of 0.3.2 is
unchanged but for the addition below. It needs kafes-math 0.1.7, kafes-simd 0.2.4 and jali-labrador
0.5.2.

### Added

- `PublicParams::prepare` makes the copy of the matrices that jali-labrador keeps for the public
  parameters (below), which the first proof or verification under them makes otherwise. It changes
  no proof and no decision.

### Changed

- Proofs take 0.49 to 0.76 and verifications 0.65 to 0.88 of version 0.3.2's time in the benchmarks
  at 128 bits on the five machines of `docs/performance.md`. LaBRADOR comes from jali-labrador
  0.5.2, which gives the same proofs with a faster planner and checks the witness while it
  aggregates the statement. The statement names the rows of *A*, *B* and *D* in a copy of them that
  jali-labrador keeps with their transforms (`PublicMatrix`), and LaBRADOR's own matrices are kept
  transformed too (`Prepared`), where version 0.3.2 wrote the rows out and had everything
  transformed for every proof and every verification. The public parameters hold both, from the
  first proof or verification under them on, and share them with later clones.
- Commitments take 0.49 to 0.63 of version 0.3.2's time in the same benchmarks. The prover's key
  holds *A* in kafes-math's word form (`Ring::prepare_short_words`), whose products kafes-simd's
  `block_products` multiplies and adds in 64-bit integers, each row's sums brought back modulo *q*
  once per span of its primes in place of once per 128 columns, and *B* transformed, which version
  0.3.2 transformed in every commitment. A commitment multiplies *A* by up to 16 columns at a time,
  as few as 4, so that each of Rayon's threads has two products when it can, and forms their digits
  in vector code without branches. On one core, with the reference's parameters at *q* =
  2<sup>32</sup> − 99, a commitment at degree 2<sup>24</sup> took 0.689 s on a Xeon Sapphire Rapids
  and 0.516 s on an EPYC Genoa, where version 0.3.2 took 2.31 and 1.75 s and the authors' C
  implementation 0.834 and 0.774 s.
- The front end forms the amortized opening *z* = ∑ *c*<sub>*i*</sub> ŝ<sub>*i*</sub> from three
  sums per row, of the challenges' terms ±1, ±2 and ±3, each term a window of the column's digits
  laid out after their negations, in vector code: 0.33 to 0.59 of version 0.3.2's time at degrees
  2<sup>20</sup> and 2<sup>24</sup> on the Sapphire Rapids and the Genoa.
- The parameter rule takes 41 to 445 ms in the benchmarks, where version 0.3.0 took 160 ms to 1.27
  s, by jali-labrador's faster planner.
- The prover's key takes longer to make: the setup takes 1.16 to 1.65 times version 0.3.2's time,
  since it transforms *B* as well as *A*, and *A* modulo two primes at 32 bits where the doubles
  took one. At most three commitments save the difference in every benchmark.
- Provers and verifiers take more memory, for the copy of the matrices: at *q* = 2<sup>32</sup> − 99
  and 128 bits a verifier's peaks at 230 MB at degree 2<sup>20</sup> and 920 MB at 2<sup>24</sup>,
  against 160 and 654 MB, and a prover's at 340 and 1,477 MB, against 234 and 1,065 MB.
- `examples/greyhound.rs` prints the time of `PublicParams::prepare`, and one time for LaBRADOR with
  its statement in place of those of the two reductions.

## [0.3.2] - 2026-12-28

Parameters, commitments and proofs are those of 0.3.1, byte for byte, for every claim that 0.3.1
could prove on a 64-bit target, and the API of 0.3.1 is unchanged. The tail now refuses, when it
makes its parameters, the claims that it could never prove, and on 32-bit targets it chooses the
parameters of 64-bit ones.

### Added

- `docs/performance.md` compares the crate with the authors' C implementation
  (lattice-dogs/labrador at 8b6626b) on the two machines of the five where it runs, a Xeon Sapphire
  Rapids and an EPYC Genoa (it needs AVX-512). On one core kafes-greyhound took 1.8 to 5.0 times
  as long to commit, 3.6 to 10.1 times as long to prove and 3.3 to 11.5 times as long to verify, at
  degrees 2<sup>20</sup> to 2<sup>26</sup> and *q* = 2<sup>32</sup> − 99, most of it in
  jali-labrador's LaBRADOR. The reference's verifier rejected its own proof at degree
  2<sup>22</sup>, and built for 2<sup>48</sup> − 59 its proofs at both degrees tried.

### Fixed

- The tail gave parameters that no proof could use. `TailParams::new`, `with_degree` and `sizes`
  took tables of up to 2<sup>40</sup> digits without checking that the witnesses of the claims fit
  one statement of jali-labrador, at most 2<sup>24</sup> coefficients
  (`jali_labrador::MAX_WITNESS_COEFFICIENTS`). They exceed it from 2<sup>32</sup> digits for one
  table (2<sup>33</sup> in some cases, `docs/parameters.md`), and for smaller tables together,
  such as two of 2<sup>30</sup> digits. Such parameters were made, `new` with matrices of hundreds
  of megabytes and more, and every proof and verification failed with `Error::Labrador`. The three
  now return `Error::Parameter`, "the witness exceeds jali's statements", as `Params::derive` does
  for polynomials beyond it.
- On 32-bit targets the tail's rule overflowed. It formed the sizes of its candidates in `usize`:
  the cost 2*m* + (κ + *K*) *f*<sub>u</sub> *n* of candidates far from the best one passes
  2<sup>32</sup> from tables of 2<sup>31</sup> digits at the moduli of 53.3 and 61.1 bits with
  digit bounds 1 and 8, the product (κ + *K*) *n* from 2<sup>32</sup> digits, and the powers
  2<sup>μ</sup> and 2<sup>*v* − 6 − μ</sup> from 2<sup>38</sup>. With overflow checks the rule
  panicked. Without them it refused tables of 2<sup>32</sup> digits and more that 64-bit targets
  take, and for some tables of 2<sup>38</sup> and 2<sup>40</sup> digits it returned the shapes of
  tables of 2<sup>6</sup> and 2<sup>8</sup> digits. It counts in `u64`, so it chooses the shapes
  of 64-bit targets, and it refuses tables of 2<sup>32</sup> digits or more, which a 32-bit
  `usize` does not count. The sums of the claims' columns and witnesses are checked too.
- Tests: the shapes of tables of 2<sup>31</sup> digits, pinned from x86-64, where version 0.3.1
  panicked on i686 with overflow checks, the refusals of witnesses beyond jali's statements, for
  one table and for several together, and on 32-bit targets the refusal of 2<sup>32</sup> to
  2<sup>40</sup> digits. CI runs them on i686.

## [0.3.1] - 2026-12-27

Parameters, commitments and proofs are those of 0.3.0, byte for byte, but for the long vectors of
32-bit targets below, and the API of 0.3.0 is unchanged. On 32-bit targets it needs kafes-math
0.1.5, the first version that builds there.

### Fixed

- On 32-bit targets the rule overflowed for long vectors: it multiplied the length by κ + 1, up to
  33, in `usize`, a panic with overflow checks and ranks from a wrapped product without them. It
  multiplies in `u64`, which leaves the parameters of 64-bit targets as they were. The tests build
  and pass on 32-bit targets, and CI runs them on i686.

## [0.3.0] - 2026-12-26

Version 0.3.0 takes LaBRADOR from jali-labrador in place of jali. Parameters, commitments and
proofs are those of 0.2.2, byte for byte, and the API breaks only where it names jali's types. It
needs kafes-math 0.1.4 and jali-labrador 0.5.0.

### Changed

- LaBRADOR comes from jali-labrador 0.5.0, the module `labrador` of jali 0.4.4 as a crate of its
  own, in place of jali 0.4.1, which also built jali's other proof systems. The API names
  jali-labrador's types where it named jali's: `Error::Labrador` holds a `jali_labrador::Error`,
  `Proof::labrador` is a `jali_labrador::Proof` and `Security::labrador` a
  `jali_labrador::Policy`, and so are the rings, statements, witnesses, proofs and policies that
  `PublicParams::labrador_ring`, `Relation::into_jali`, `Layout::jali_witness`,
  `Layout::jali_witness_of`, `prove_labrador` and `TailParams::policy` take and return. The
  feature `parallel` turns on jali-labrador's. The tests find the pinned digests of Greyhound's
  proofs and of the tail's on the five machines of `docs/performance.md`.
- jali-labrador chooses at run time among kernels for AVX-512, AVX2 and NEON, those for AVX2 and
  NEON from jali 0.4.2. On one thread proving takes 0.48 to 0.55 of its time with jali 0.4.1 and
  verifying 0.45 to 0.52 on an EPYC Milan (AVX2), 0.32 to 0.43 and 0.35 to 0.53 on a Neoverse V2
  and N1 (NEON), and 0.88 to 0.98 and 0.79 to 0.98 on a Xeon Sapphire Rapids and an EPYC Genoa
  (AVX-512), and the tail's proofs and verification alike (`docs/performance.md`). A build for
  baseline x86-64 proves 6% and verifies 2% slower than one for x86-64-v3, where with jali 0.4.1
  it proved and verified half as fast.
- Through jali-core it needs keccak 0.2.4 or later, which permutes the single Keccak states of
  kafes-simd with its kernel for AVX2 on processors with AVX2 but not AVX-512: on the EPYC Milan
  the setup takes 4% to 15% longer than with keccak 0.2.2.
- On one thread the loops run on the calling thread, without Rayon's jobs (kafes-math's
  `par::loops`).

## [0.2.2] - 2026-12-24

Parameters, commitments and proofs are those of 0.2.1, byte for byte. It needs kafes-math 0.1.2
(`par`) and kafes-sampling 0.1.2 (`ShakePrgLanes`).

### Added

- The feature `parallel`, on by default: Rayon's threads here and in jali's LaBRADOR (jali's own
  `parallel`). Without it everything runs on the calling thread, with the same results.

### Changed

- The public matrices read the streams of their blocks eight at a time in lockstep
  (`kafes_sampling::ShakePrgLanes`), with the vector kernels of kafes-simd: the same entries.
- The arithmetic of kafes-math runs with the processor's widest vector instructions, chosen at
  run time, so committing is as fast in a build for baseline x86-64 as in one for the processor.
  jali's LaBRADOR, most of a proof, still proves twice as fast built for x86-64-v3 (AVX2, FMA,
  BMI2) or for the processor (`docs/performance.md`).

## [0.2.1] - 2026-12-23

Version 0.2.1 adds parameters of degree 8 to the tail. Parameters, commitments and proofs of
degrees up to 4 are those of 0.2.0, byte for byte.

### Added

- `TailParams::with_degree`: the tail's parameters for claims over 𝔽<sub>*q*<sup>*K*</sup></sub>
  with *K* up to a degree of 1, 2, 4 or 8. The witness *ŵ* of a claim has *K f*<sub>*u*</sub> *n* ring elements, so the
  ranks, the width of *D* and jali's reserve are chosen for max(*K*, 4). For *K* ≤ 4 these are the
  parameters of `TailParams::new`. Parameters of degree 8 absorb their degree in the transcript.
  `TailParams::degree` returns it.
- `TailParams::sizes` and `TailSizes`: the words of the commitments and of a proof from the rule
  alone, without the matrices, for parameter rules such as kafes-hachi's.
- A test that pins the SHA-256 of tail proofs at fixed inputs, taken from 0.2.0.

### Changed

- `tail::MAX_K` is 8, the largest degree of `TailParams::with_degree`. Parameters from
  `TailParams::new` still refuse claims over 𝔽<sub>*q*<sup>8</sup></sub>, with
  `Error::Parameter`.

## [0.2.0] - 2026-12-22

Version 0.2.0 changes the parameters, the transcript and the proofs: commitments and proofs of
version 0.1 do not verify, and the API breaks where listed.

### Added

- Two security levels: `Security::bits128()`, the default (`Security::default()`), and
  `Security::bits100()`, and `Security::bits(λ)` for others. A level of λ bits takes the BKZ block
  size *b* = ⌈λ/0.292⌉ of the core-SVP model for the commitments' Module-SIS (δ =
  δ<sub>0</sub>(*b*)), jali's policy of block size max(*b*, 346) for the levels of its LaBRADOR
  proof, and challenges with *r*/|*C*| ≤ 2<sup>−λ</sup> for the *r* columns. `Security` gains the
  fields `lambda`, `labrador` and `challenges`, and `Security::challenges_suffice` and
  `Security::to_bytes`.
- `ChallengeSet` (re-exported at the root): the reference's set, and a heavy set for 128 bits
  with 30 coefficients ±1, 11 ±2 and 3 ±3 and *T* = 17.5, about 2<sup>140.44</sup> challenges, which
  covers up to 5,556 columns at 128 bits. `tools/challenges.py` measures both sets and lists the
  distributions near the heavy one.
- Retries: while the norm of the witness fails the ranks, the prover takes the next attempt
  number, which gives new challenges, up to 64 attempts (`params::ATTEMPTS`). The number is in
  the transcript and in the proof. Viewed interactively this costs at most 6 bits of the
  amortization step's soundness.
- `Params::derive_first` (the reference's rule), `Params::norm_bound_sq` (the new rule's bound on
  the witness's norm), `Params::predicted_proof_bytes`, `Digits::top_bound` and
  `Digits::square_bound`, and `eval::statement_transcript` and `eval::attempt_challenges`.
- `tests/completeness.rs`: honest proofs of structured polynomials (digits at their largest
  values, digits that are odd multiples of 2<sup>*b*<sub>*u*</sub>−1</sup>, the largest centred
  coefficients, equal columns) at both levels and three moduli.
- The benchmark `params/{log}/{bits}` of the parameter rule alone.

### Changed

- `Params::derive` chooses parameters by a new rule (`docs/parameters.md`): the base
  2<sup>*b*</sup> with *b* = ⌈*L*/*f*⌉, a bound on the witness's norm that holds in expectation for
  any polynomial, *f* from 2 to 16, and of the factors with ranks of at most 32 the one whose
  proof jali's planner predicts the smallest. It refuses a composite modulus and witnesses that
  jali's statements do not hold (2<sup>24</sup> coefficients), and runs jali's planner for each
  factor, which takes about a second (`PublicParams::with_params` with stored parameters skips
  it). At 128 bits its predicted proofs are 59% smaller to 3.8% larger than version 0.1's at
  about 100 bits, across the four moduli and seven degrees of the tables.
- `Params::with_expansion` runs the new rule for a given *f* from 2 to 16, and
  `Params::predicted_norm_sq` takes the challenge set.
- The transcript absorbs the level after the parameters and the attempt number before the
  challenges. `FrontProof` has the field `attempt`, encoded as one byte after β<sup>2</sup>, and
  `eval::transcript` takes the attempt number.
- `prove` and `verify` run jali's LaBRADOR under the level's policy instead of jali's default:
  block size 439 at 128 bits and 346 at 100 bits.
- `PublicParams::with_params` refuses parameters with more columns than the level's challenges
  cover.
- The tail takes the level of `Security::bits(λ)`, whose challenges are the heavy set from 110
  bits on: its parameters and proofs at those levels change. Those at 100 bits do not.
- `tail::CORE_SVP` and `tail::block_size` move to `params`, and `tail` re-exports them.
- The benchmark `setup/{log}/{bits}` measures the matrices and the prover's key for given
  parameters, without the rule.

### Removed

- `Security::labrador()`: use `Security::bits128()` or `Security::bits100()`. It took δ = 1.00444
  for the commitments (about 100 bits) and jali's levels at about 128 bits.
- `params::TAU1`, `params::TAU2` and `params::T`: the fields of `ChallengeSet`.

### Fixed

- Completeness. The reference's rule predicts the witness's norm for uniform polynomials, and
  for *f* with *fb* < *L* leaves out the top digit's extra bits. With digits at their largest
  values the norm reached 1.30 times the prediction at 2<sup>32</sup> − 99 and 2.60 times at
  2<sup>62</sup> − 171, and the verifier rejected honest proofs, for example 2 of 3 at degree
  2<sup>16</sup> and 2<sup>32</sup> − 99. The new rule's bound and the retries make these proofs
  verify (`tests/completeness.rs`).

## [0.1.1] - 2026-12-21

### Added

- `docs/security.md` (what is guaranteed, under which assumptions, the security level, and the
  deviations from the reference that bear on security), `docs/parameters.md` (the parameter
  rule, the security levels and the parameter sets) and `docs/encodings.md` (the byte formats,
  the transcript and the expansion of the public matrices).
- Benchmarks (`benches/greyhound.rs`, criterion) of the setup, commitments, proofs and
  verification at five degrees and moduli and of the tail, and `docs/performance.md` with their
  numbers, the machine, the compiler and the commands.
- The example `params`, which prints the parameters and sizes of the rule at four moduli and
  seven degrees.
- Property tests of the encodings (`tests/encodings.rs`), tests at the edges of the supported
  moduli, lengths and layouts (`tests/edges.rs`), and fuzz targets of the decoders and the
  verifiers (`fuzz/`, for cargo-fuzz).

### Changed

- The README and `docs/testing.md` write their formulas with Unicode letters and HTML subscripts
  and superscripts, which GitHub and crates.io render, and the package's description names the
  objects in words.
- The README gives its usage, then short sections on security, performance and testing that
  link to the full texts in `docs/`. Its examples are compiled and run as doctests.

### Fixed

- `Params::derive` computes the predicted witness norm in 128 bits. In 64 bits it overflowed for
  polynomials of more than about 2<sup>28.5</sup> ring elements at *q* = 2<sup>62</sup> − 171 and
  2<sup>37</sup> at 2<sup>48</sup> − 59: with overflow checks the rule panicked, and without them it
  chose the ranks for a wrapped value of the norm. The parameters of shorter polynomials are
  unchanged, and so are commitments and proofs. `Params::predicted_norm_sq` saturates at
  `u64::MAX`.
- `verify`, `prove_front`, `Relation::new` and `Relation::with_challenges` return
  `Error::Shape` for a commitment or *u*<sub>2</sub> other than κ<sub>1</sub> ring elements of
  64 residues below *q*, and `verify` for a point or value of *q* or more. Commitments built by
  hand with a coefficient of 2<sup>*L*</sup> or more made the transcript's encoding panic under
  debug assertions, and other shapes reached jali, which refused them with a misleading
  error. Decoded commitments and proofs were not affected.

## [0.1.0] - 2026-12-20

First release.

### Added

- Greyhound (Nguyen and Seiler, CRYPTO 2024): commitments to polynomials over ℤ<sub>*q*</sub> for
  any prime *q* ≡ 5 (mod 8) with 2<sup>16</sup> < *q* < 2<sup>62</sup>, evaluation proofs reduced
  to LaBRADOR's principal relation, and the LaBRADOR proof of that relation by jali 0.4.1, ported
  from the front end of the authors' C implementation (`lattice-dogs/labrador` at commit 8b6626b)
  with its parameter rule.
- The module `tail`: commitments to tables of small digits and one LaBRADOR proof of several
  multilinear evaluation claims over 𝔽<sub>*q*<sup>*K*</sup></sub>, as a tail for Hachi's openings.
- The examples `greyhound` and `tail`, which print parameters, times and sizes.
