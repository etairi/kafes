# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [Unreleased]

Choices, commitments, proofs and statements are those of 0.2.0, byte for byte. It needs
kafes-greyhound 0.2.2 (its feature `parallel`), kafes-math 0.1.3 and kafes-simd 0.2.

### Security

- The levels of 0.2.0 rate Module-SIS with the Lattice Estimator's default model of a reduced
  basis (GSA). Under its LGSA model, at the matrices' real widths, the binding of **A** in some
  choices for polynomials in 20 variables costs less than the level, down to 72 bits at 100 bits
  and 96 bits at 128 bits (`docs/security.md`). A minor release will derive the levels under the
  LGSA with each matrix's width.

### Added

- The feature `parallel`, on by default: Rayon's threads (and the Greyhound tail's, with
  `greyhound`). Without it everything runs on the calling thread, with the same results.

### Changed

- On one thread the loops run on the calling thread, without Rayon's jobs (kafes-math's
  `par::loops`).
- The sumcheck's rounds over the pairs of a row run several pairs at a time
  (`kafes_math::lanes`): with AVX-512 IFMA where the processor has it and *q* admits it, else in
  doubles for *q* < 2<sup>50</sup>, compiled for AVX-512, or AVX2 with FMA, when the processor has
  them: the same round messages.
- The first round sums its products of small digits unreduced, and the evaluation of a table at a
  point (`table_eval`) sums a row in a `LazySum`: the same field elements, fewer reductions.
- The parameter rules make each candidate's rings from plans shared per modulus and degree
  (kafes-math), so they take less time.

### Fixed

- `Hiding::attempts` no longer overflows. For φ = 1 with λ ≥ 185, which `params::check`
  accepted, ⌈λ*M*⌉ + 1 does not fit a `u32`: 0.2.0 panicked there in a debug build, and in a
  release build it counted 0 attempts, so that the prover gave up at once and the check of the
  masked fold's knowledge error held for any challenge set. `params::check` now refuses those
  choices, and `Hiding::attempts` gives `u32::MAX` for them. No honest proof could be made with
  them, and the choices of `HachiChoices::derive_hiding` (φ of 8, 16 or 32) never were among them.

## [0.2.0] - 2026-12-23

Version 0.2.0 adds security levels of 128 and 100 bits, with and without masks, and rules that
derive parameters at a level, with and without the Greyhound tail. `HachiChoices` gains a field,
which breaks code that builds it field by field, and statements with a level absorb it. Without a
level the commitments, proofs and statements are those of 0.1.0. It needs kafes-greyhound 0.2.1,
whose tail takes *K* = 8.

### Added

- Security levels of 128 bits (`Security::bits128()`, the default) and 100 bits
  (`Security::bits100()`), in the module `security`: Module-SIS in the infinity norm of every
  matrix at a cost of at least 2<sup>λ</sup> under the core-SVP model, and a knowledge error of at
  most 2<sup>−λ</sup> for a whole opening, the sum over its rounds (`docs/parameters.md`).
  `security::knowledge_error_bits` gives that sum for a schedule.
- The Module-SIS costs come from the Lattice Estimator, through a table that `tools/sis_bounds.py`
  computes: the least cost over the number of columns the attack uses, at the smallest modulus of
  each bit length. `tools/sis_table.jsonl` keeps the run that wrote `src/security/sis_table.rs`.
- Masks at a level: Module-LWE of their rank ν at a cost of at least 2<sup>λ</sup>, from a table of
  the Lattice Estimator that `tools/mlwe_bounds.py` computes (`Security::mlwe_dimension`,
  `src/security/mlwe_table.rs`, the run in `tools/mlwe_table.jsonl` and a check of every entry with
  every attack in `tools/mlwe_check.jsonl`), statistical errors of at
  most 2<sup>−λ</sup> (`Hiding::lambda` ≥ λ), and in the knowledge error the attempts of the
  masked fold and the coin *x*<sup>\*</sup> of the masked first step.
- `HachiChoices::derive`, which picks the choices with the smallest proof for a `Shape` at a
  level, and `HachiChoices::derive_hiding`, the same with masks.
- `GreyhoundTail::derive`, which picks the choices and the Greyhound tail of the smallest proof
  with the tail at a level: proofs of 66 to 136 KB at 2<sup>16</sup> to 2<sup>24</sup>
  coefficients, against 0.34 to 2.8 MB without a tail (`docs/parameters.md`).
  `GreyhoundTail::for_opening`, the Greyhound tail of the smallest proof for given choices at
  their level.
- The example `levels`, which prints the choices of the three rules, their schedules, knowledge
  errors and the sizes of their commitments and proofs with and without the tail.
- `docs/security.md`, `docs/encodings.md`, `docs/parameters.md` and `docs/performance.md`, and
  the criterion benchmarks `benches/hachi.rs`.
- `params::MAX_TABLE_VARS`: no iteration makes a table of more than 2<sup>48</sup> entries, and no
  layout has more than 2<sup>48</sup> ring elements.
- Property tests of the encodings (`tests/encodings.rs`), tests at the edges of the supported
  moduli, sizes and choices (`tests/edges.rs`), and fuzz targets of the decoders, the verifier and
  the parameters (`fuzz/`, for cargo-fuzz), which CI runs for a minute each.

### Changed

- `HachiChoices` has the field `security`. Choices with a level keep every schedule to it: the
  split of every iteration takes only folds that keep to it, an iteration that fails it ends the
  list of candidates, and a schedule whose final commitment does not bind or whose knowledge error
  exceeds 2<sup>−λ</sup> is left out.
- The statement absorbs the level (the word `LEVEL` and λ) after the other choices, only for
  choices with a level.
- `params::check` refuses bases outside [3, 256] (`params::MAX_BASE`: the tables keep digits in
  bytes, and base 2's digits represent no positive value), ω above (*q* − 1)/2, heights above
  1024 (`params::MAX_HEIGHT`) and the masks' λ above 256 (`params::MAX_LAMBDA`). These choices
  could not commit, or overflowed the size computations.
- The verifiers check the proof's number of iterations against the schedule before they form the
  weights of the statement, whose size grows with it.
- `GreyhoundTail::new` takes kafes-greyhound's tail of the field's degree
  (`TailParams::with_degree`, kafes-greyhound 0.2.1), which proves claims over
  𝔽<sub>*q*<sup>8</sup></sub> too. For *K* ≤ 4 its parameters are those of 0.1.0.
- A scheme with a level refuses merged commitments, which have no proof of soundness.

### Removed

- The feature `stub-tail`. `tail::StubTail`, a tail for tests that is neither succinct nor
  hiding, now exists only in this crate's tests.

### Fixed

- The schedule search computed the sizes of a witness in unchecked arithmetic. With heavier
  choices than the test ones, whose iterations can make the witness grow, the search reached
  layouts whose sizes overflowed: a panic with overflow checks, wrapped sizes without them. The
  sizes are now checked, and an iteration beyond `params::MAX_TABLE_VARS` ends the search. No
  schedule of the test choices changes.
- Overflows at extreme choices and sizes, found by the new tests and fuzz targets, which panicked
  with overflow checks and wrapped without them: bases of 2<sup>62</sup> or more in the word counts
  and the decoder, heights near `usize::MAX`, the masks' λ near `u32::MAX`, and vectors of
  2<sup>55</sup> elements or more and 58 variables or more in the layouts and word counts, and the
  masks' widths, whose ⌈log<sub>2</sub> 2*N*⌉ multiplied *N* by 2 for *N* above 2<sup>63</sup>. The
  parameters and the layouts now refuse them with errors, and the masks' widths take the bit
  length of *N* − 1 plus one, the same value for every *N*.

## [0.1.0] - 2026-12-22

First release.

### Added

- Hachi (Nguyen, O'Rourke and Zhang, Cryptology ePrint Archive 2026/156): commitments to
  multilinear polynomials and vectors over 𝔽<sub>*q*<sup>*K*</sup></sub> and to multilinear
  polynomials over ℤ<sub>*q*</sub>, for any prime *q* ≡ 5 (mod 8) below 2<sup>63</sup>, and
  openings at points of 𝔽<sub>*q*<sup>*K*</sup></sub> by the recursive protocol of the paper, with
  the number of iterations that gives the smallest proof and packed encodings in 64-bit words.
- Two deviations from the paper, which the crate documentation states: a ring-switching sumcheck
  that binds the partial evaluations of Section 3.2, and iterations that commit their next witness
  by Section 3.1 in place of Section 4.5.
- Options that are not in the paper: masks after Jindo (Section 2.4), merged commitments of a
  polynomial and two vectors, and a tail behind the trait `Tail`, with Greyhound from
  kafes-greyhound as one tail (the module `greyhound_tail`, feature `greyhound`, on by default)
  and a stub for tests (feature `stub-tail`).
- Insecure test parameters only (`HachiChoices::toy`, `HachiChoices::toy_hiding`).
- The example `hachi`, which prints the times and the proof size.
- A Sage script that recomputes the equations of the masked commitment and opening on an instance
  that the tests write (`tests/fixtures/check_masked_spec.py`), and `docs/testing.md`.
