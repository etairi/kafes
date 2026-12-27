# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [Unreleased]

### Fixed

- On 32-bit targets the layouts of 2<sup>32</sup> to 2<sup>48</sup> ring elements computed
  2<sup>*r*</sup> and 2<sup>*m*</sup> as `usize` shifts. With overflow checks they panicked, and
  without them they wrapped and gave wrong layouts, schedules and word counts, for example at the
  insecure test choices a split with 2<sup>32</sup> message elements counted as one and a proof of
  17 words for 34 variables over the field, and the verifiers checked statements of those sizes
  against them. These sizes are now refused with `Error::Parameter`, as those beyond
  2<sup>48</sup> are, and so are the statements of the verifiers. 64-bit targets are unchanged.
- On 32-bit targets a schedule failed when the word count of one candidate, such as the message in
  the clear, overflowed a `usize`, at the test choices for 2<sup>30</sup> and 2<sup>31</sup> ring
  elements. The choice now skips such a candidate, which cannot have the fewest words, so it takes
  the schedule of a 64-bit target whenever that schedule's word count fits a `usize`.
- The tests build and pass on 32-bit targets, where the test of sizes up to 2<sup>50</sup>
  elements, which needs a 64-bit `usize`, gives way to one of the refusals there. CI runs them on
  i686.

## [0.3.2] - 2026-12-28

The choices, commitments and proofs are those of 0.3.1, byte for byte, and the API of 0.3.1 is
unchanged.

### Fixed

- The crate builds for 32-bit targets. Two checks compared sizes with 2<sup>48</sup> entries
  (`params::MAX_TABLE_VARS`) as a `usize`, which overflowed where `usize` has 32 bits, so a build
  for `i686-unknown-linux-gnu` failed with "this arithmetic operation will overflow". They compare
  in `u64`. CI now builds kafes-hachi for i686 too.

## [0.3.1] - 2026-12-27

The choices, commitments and proofs are those of 0.3.0, byte for byte, with the Greyhound tail too.
It needs kafes-greyhound 0.3.0.

### Changed

- The feature `greyhound` takes kafes-greyhound 0.3.0, whose LaBRADOR comes from jali-labrador
  0.5.0 in place of jali 0.4.1 and chooses its kernels for AVX-512, AVX2 or NEON at run time. On one
  thread, with the tail, proving takes 0.62 to 0.88 of 0.3.0's time and verifying 0.50 to 0.63 on an
  EPYC Milan (AVX2), 0.46 to 0.84 and 0.38 to 0.57 on a Neoverse V2 and N1 (NEON), and 0.92 to 1.00
  and 0.81 to 0.99 on a Xeon Sapphire Rapids and an EPYC Genoa (AVX-512), and committing and the
  rule take the same time within the spread of the runs (`docs/performance.md`). On those five
  processors an example finds the same commitments and proofs with the tail in both versions.

### Fixed

- The README's examples run as doctests only with the feature `greyhound`, which one of them
  needs, so `cargo test --no-default-features` no longer fails on them, and CI now runs that test.

## [0.3.0] - 2026-12-26

A level now admits a Module-SIS instance only if an instance that the Lattice Estimator costed
covers it, under both of the estimator's models of a reduced basis, each the least over column
counts up to the matrix's own. Of the 91 parameter sets of `docs/parameters.md` ("The parameter
sets"), 24 keep their choices, tables, sizes and knowledge errors, 3 keep their choices with other
schedules, 64 change their choices, and none loses them. It needs kafes-greyhound 0.2.2 (its feature
`parallel`), kafes-math 0.1.4 and kafes-simd 0.2.2.

### Security

- **Fixed: the shape of the reduced basis.** The levels of 0.2.0 rated Module-SIS with a table of
  the Lattice Estimator under its default model of a reduced basis (GSA), which held at any
  width. Under its LGSA model, at the matrices' real widths, the binding of **A** in seven
  instances of 0.2.0's benchmarked choices costs less than the level, down to 72 bits at 100 bits
  and 96 bits at 128 bits (`docs/security.md`). A level now admits an instance only if a costed
  instance of the same modulus, with at most its rows, at least its bound and at least its
  columns, costs at least 2<sup>λ</sup> under both models, each the least over a grid of the
  column counts that the attack uses (`docs/parameters.md`, "Module-SIS: the costed instances").
  The seven instances are refused, and every choice of `docs/parameters.md` has every instance
  covered, with a least margin of 0.16 bits over all the sets and 0.77 bits over the benchmarked
  ones. On finer grids the 36 instances within 3 bits of their levels keep them, and one least
  falls by 0.29 bits, which leaves the 128-bit set with masks at 2<sup>48</sup> − 59, *K* = 8 and
  20 variables a least margin of 1.36 bits, not 1.65 (`tools/sis_grid_check.py`).
- The costed instances are those of the rules' choices for the parameter sets of
  `docs/parameters.md`, and those that rule out the candidates ranked above them
  (`tools/sis_costed.jsonl`, 925 instances, at the estimator's commit 6876cd0). For five sets the
  loop that chose them was stopped before it settled them: their choices are covered, but a
  better-ranked candidate relies on instances of 8 to 130 million columns that were not costed.
  For other inputs the rules find choices only where costed instances cover a whole schedule.

### Added

- The feature `parallel`, on by default: Rayon's threads (and the Greyhound tail's, with
  `greyhound`). Without it everything runs on the calling thread, with the same results.
- `tools/sis_grid_check.py`, which costs the instances within 3 bits of their levels again on
  finer grids of column counts, and its run, `tools/sis_grid_check.jsonl` (`docs/parameters.md`).

### Changed

- On one thread the loops run on the calling thread, without Rayon's jobs (kafes-math's
  `par::loops`).
- **Breaking.** `Security::sis_secure` takes the columns of ℤ<sub>*q*</sub> after the bound, and
  decides by the costed instances: true only if a costed instance that meets the level has the
  same modulus, at most the rows, at least the bound and at least the columns. Every other
  instance is refused, but the bound 0, and there is no table or model at run time.
  `security::check_iteration`, `security::check_commitment` and the split rule pass each matrix's
  own columns: for **A** the ring elements that a chunk commits times *d* (with masks, also the
  ν + *n*<sub>A</sub> columns of **A**′ = [**A**′<sub>1</sub> | **I**], which a weak opening binds
  with **A**), for **B** 2<sup>*r*</sup>*n*<sub>A</sub>δ*d* and for **D** 2<sup>*r*</sup>δ*d* (with
  masks δ(2<sup>*r*</sup> + 1 + *n*<sub>A</sub>)*d*).
- **Breaking.** The rules (`HachiChoices::derive`, `HachiChoices::derive_hiding` and
  `GreyhoundTail::derive`) keep their search, and find the choices of `docs/parameters.md`, which
  change for 64 of the 91 sets. For an input whose schedules no costed instances cover they fail
  with an error that points to `docs/parameters.md`, as do the checks that refuse an instance.
  Six of the twelve benchmarked openings (`docs/performance.md`) change their choices: their
  proofs grow by at most 1.8%, three commitments double with the ring degree, and proving
  2<sup>20</sup> coefficients at 100 bits with 2<sup>32</sup> − 99 and *K* = 4 without the tail
  takes 1.64 times as long, the others 0.97 to 1.07 times. The rules take 0.51 to 0.98 times as
  long.
- The split rule (`params::best_layout`) checks Module-SIS of **B** and **D** at their widths as
  well as of **A**, the conditions of an iteration on the split: their widths grow with the number
  of chunks, so a split that passed on **A** alone could fail its iteration, or the commitment of
  a final witness of that layout, and end the schedules of choices that a narrower split keeps.
- The rules try the heights of **B** and **D** from the least that the level admits at one column
  to the least that it admits at 2<sup>22</sup> columns, since their widths come with the
  schedule, and a height too low for a schedule's widths fails its checks.
- The sumcheck's rounds over the pairs of a row run several pairs at a time
  (`kafes_math::lanes`): with AVX-512 IFMA where the processor has it and *q* admits it, else in
  doubles for *q* < 2<sup>50</sup>, compiled for AVX-512, or AVX2 with FMA, when the processor has
  them: the same round messages.
- The first round sums its products of small digits unreduced, and the evaluation of a table at a
  point (`table_eval`) sums a row in a `LazySum`: the same field elements, fewer reductions.
- The parameter rules make each candidate's rings from plans shared per modulus and degree
  (kafes-math), so they take less time.

### Removed

- The Module-SIS table of 0.2.0: `src/security/sis_table.rs`, `tools/sis_bounds.py`, which
  computed it, and `tools/sis_table.jsonl`, its run. The costed instances replace it:
  `tools/lgsa_actual.py` and `tools/sis_euclidean.py` cost them, `tools/sis_costed.py` writes
  `tools/sis_costed.jsonl` and `src/security/sis_costed.rs` from the costs, and the ignored unit
  test `security::oracle` is the loop that chose them (`docs/testing.md`).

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
