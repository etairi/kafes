# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [Unreleased]

### Fixed

- `Schedule::check` refused a level of 2<sup>ℓ</sup> entries with ℓ ≥ 63 (ℓ ≥ 31 where `usize` has
  32 bits) as not filling one block of ring elements. It now says that they do not fit `isize`.
  On 32-bit targets a test met this at ℓ = 40 and failed.

## [0.2.1] - 2026-12-26

Commitments, proofs, their encodings and the verifier's verdicts are those of 0.2.0, byte for byte,
whatever the number of threads, the feature `parallel` and the vector instructions
(`tests/pinned.rs`), and the API of 0.2.0 is unchanged. It needs kafes-math 0.1.4
(`rns::Plan::prepare_split`) and kafes-simd 0.2.2 (`dot_u32x8`).

### Changed

- The commitments multiply the matrices of the setup in one transform prime where it holds the
  sums (kafes-math's `Plan::prepare_split` and `Plan::mat_vec_split_with`): the context keeps each
  matrix cut into two parts of 16 bits, in the transform domain, and each entry of a source block
  is transformed once, where it was transformed for two primes. The products are exact either way.
- The source blocks of a commitment are kept in the narrowest of `i8`, `i16` and `i32` that holds
  their coefficients, in place of `i64`: the four digits of base 2<sup>8</sup> of the roots of
  2<sup>22</sup> and 2<sup>24</sup> take 32 and 64 MiB, where they took 128 and 512 MiB, and the
  products read them in place, without a copy per piece.
- Under coefficient packing the commitment no longer keeps the packed ring elements apart from
  the vector: they are its runs of *d*<sub>A</sub> entries, read in place (128 MiB less at
  2<sup>24</sup>).
- The verifier's product **A** **z** of the terminal (Eq. (128)) takes **A** in the transform
  domain of the context, as the commitments do, in one prime, where it transformed **A** and **z**
  in two primes at every verification.
- The fused sum-check takes the successor witness as it is, without a copy.
- On AArch64 the verifier evaluates the matrices of a fold at α with kafes-simd's NEON dot products
  (`dot_u32x8`, widening multiply-accumulates of 32-bit words), on the powers of α cut into 16-bit
  halves, where the compiler kept the products of the residues and the powers scalar.
- Faster commitments and verifications. On one thread of an AMD EPYC Milan (AVX2), in three runs
  alternated with 0.2.0 and the reference, a commitment takes 2.534, 32.83, 168.9 and 671.5 ms at
  2<sup>16</sup>, 2<sup>20</sup>, 2<sup>22</sup> and 2<sup>24</sup> evaluations, against 5.039,
  66.38, 413.7 and 1766 ms for 0.2.0, a proof 324.0 ms, 841.5 ms, 2.297 s and 4.342 s, against 337.1
  ms, 876.9 ms, 2.367 s and 4.479 s, and a verification 3.926, 9.047, 13.22 and 12.94 ms, against
  6.191, 11.31, 15.71 and 14.93 ms. Against the paper's reference implementation, run the same way
  on five machines, it is faster at 50 of the 60 points, against 31 for 0.2.0: every verification
  but at 2<sup>22</sup> on the Neoverse N1, every proof but at 2<sup>24</sup> on the EPYC Milan and
  at 2<sup>22</sup> and 2<sup>24</sup> on the Neoverse cores, and every commitment on the x86-64
  machines and at 2<sup>16</sup> and 2<sup>20</sup> on the Neoverse cores
  ([docs/performance.md](https://github.com/etairi/kafes/blob/main/akita/docs/performance.md)).

## [0.2.0] - 2026-12-25

The presets of 2<sup>22</sup> and 2<sup>24</sup> evaluations are new (below), so their commitments
and proofs differ from those of 0.1.1. For every other schedule, the other presets included,
commitments, proofs and their encodings are those of 0.1.0 and 0.1.1, byte for byte, and so are
the verifier's verdicts, whatever the number of threads, the feature `parallel` and the vector
instructions (`tests/pinned.rs`). It needs kafes-math 0.1.3.

### Changed

- **Breaking**: new parameter sets at 2<sup>22</sup> and 2<sup>24</sup> evaluations
  (`Schedule::preset`), with the roots of the paper's reference implementation: four digits of
  base 2<sup>8</sup> in the ring of degree 2048 with **A** of rank 1, where 0.1.0's took eight
  digits of base 16 in degree 512 with rank 3, with the reference's blocks, range
  *b*<sup>⋆</sup> = 8, subring packing and **B** and **D** of rank 1 at degree 256, **B** in 8
  slices. The folds after the root are those of the smallest proof, and at 2<sup>24</sup> the first
  of them is the reference's too. The proofs keep 0.1.0's sizes (78,020 and 78,916 bytes) and the
  least margins of 0.1.0 (1.91 and 0.45 bits), with commitments of 128 bytes and a Fiat-Shamir
  error for 2<sup>15</sup> queries of 2<sup>−100.32</sup> and 2<sup>−100.08</sup>. Every
  Module-SIS instance of the four presets was costed again with the Lattice Estimator
  (`tools/sis_instances.jsonl`). **B** and **D** of the new roots, where the estimator's
  infinity-norm calls overflow at the wider widths, rest on their Euclidean cost at the bound
  β√*m*, a lower bound, of 168.48 bits at least (`tools/sis_euclid.jsonl`). The presets of
  2<sup>16</sup> and 2<sup>20</sup> are 0.1.0's, byte for byte: with the reference's roots there,
  commitments, proofs and verifications were slower on the EPYC Milan. The pinned digests of the
  presets of 2<sup>22</sup> and 2<sup>24</sup> are new, and 0.1.0's code with these presets gives
  them too
  ([docs/parameters.md](https://github.com/etairi/kafes/blob/main/akita/docs/parameters.md)).
- On one thread the loops run on the calling thread, without Rayon's jobs (kafes-math's
  `par::loops`).
- A commitment keeps one scratch of kafes-math's products per worker
  (`Ring::mat_vec_prepared_pieces_many_with`) in place of allocating the transforms of every group
  of four blocks.
- The verifier evaluates the matrices of a fold at α together (`relation::matrices_at`): they are
  prefixes of one stream, so the chunks of the least degree are evaluated once over the longest
  matrix and those of each larger degree derived from them, α<sup>*d*</sup> times the odd chunk plus
  the even one, where each matrix was evaluated on its own.
- Faster commitments and verifications. On one thread of an AMD EPYC Milan (AVX2), at
  2<sup>22</sup> evaluations with the new preset, a commitment takes 394.3 ms, a proof 2.275 s
  and a verification 15.06 ms, against 814.8 ms, 2.357 s and 22.11 ms for 0.1.1 at its preset,
  and at 2<sup>16</sup>, whose preset keeps its bytes, 4.822 ms, 331.4 ms and 6.067 ms, where
  0.1.0 took 13.50 ms, 3.482 s and 165.3 ms (means of three runs on a loaded machine, in different
  sessions). Against the paper's reference implementation, run the same way on five machines,
  alternately, it is faster at 31 of the 60 points (commit, prove and verify at four sizes on
  each), against 25 for 0.1.1: every proof at 2<sup>16</sup> and 2<sup>20</sup>, and on the
  x86-64 machines all proofs but one and all verifications but one, while its commitments at
  2<sup>22</sup> and 2<sup>24</sup> take 1.28 to 2.89 times as long and its commitments and
  verifications on the Neoverse cores, without NEON kernels of their own, are slower
  ([docs/performance.md](https://github.com/etairi/kafes/blob/main/akita/docs/performance.md)).

### Added

- `tools/presets.py --reference-roots`, which gives the presets of this version, and
  `tools/sis_euclid.py`, `tools/sis_overflow.jsonl` and `tools/sis_euclid.jsonl`: the estimator's
  calls of the instances whose infinity-norm costs overflow and their Euclidean lower bounds, which
  a test checks.

## [0.1.1] - 2026-12-24

Commitments, proofs and their encodings are those of 0.1.0, byte for byte, and so are the
verifier's verdicts, whatever the number of threads, the feature `parallel` and the vector
instructions (`tests/pinned.rs`). It needs kafes-simd 0.2 as a dependency of its own.

### Changed

- Faster commitments, proofs and verification. On one thread of an AMD EPYC Milan (AVX2), at
  2<sup>22</sup> evaluations, a commitment takes 780.7 ms against 2.113 s for 0.1.0 in the same
  session, a proof 2.304 s against 22.58 s and a verification 21.39 ms against 1.808 s (means of
  several runs on a loaded machine). Every preset is faster there, and so are 2<sup>16</sup> and
  2<sup>20</sup> on four more machines. Against the paper's reference implementation, run the
  same way, it proves faster at 2<sup>16</sup> and 2<sup>20</sup> on every machine, and its
  commitments and verifications at 2<sup>22</sup> and 2<sup>24</sup> are slower, the work of its
  presets ([docs/performance.md](https://github.com/etairi/kafes/blob/main/akita/docs/performance.md)).
- The verifier evaluates each fold's batched row at the point of its fused sum-check from the
  factors of its weights, the paper's structured evaluation (its Section 7.5, App. B and C), in
  place of building the row's 2<sup>μ′</sup> entries and binding them: each ring element of the
  witness costs two equality weights of its window, with the carry of a window that starts off a
  boundary (App. B.1), and the binariness weight sums over each interval of
  *I*<sub>bin</sub> from its ends. The matrices at α, which the row's target needs too, are the
  verifier's work linear in the setup (App. C.4), read in place from the setup's stream.
- The stages of the range check hold their tables as functions of the witness's digits while
  few classes of digits meet many pairs, sum the equality weights of the pairs of each pair of
  classes, and evaluate the summand once per pair of classes. The fused relation sum-check
  evaluates *w*(*m* + (*w* + 1)*k*), two products a node, and sums its first round by pairs of
  digits. Its range weights *k*, γ times an equality weight and a sparse part on
  *I*<sub>bin</sub>, are never written out: each round reads the equality weight of a pair from
  two short tables, and binding a variable leaves a factor on the equality part. The sum-check
  engine runs such tables, which compute their own rounds, with the generic engine's messages.
- The arithmetic of *E* in the hot loops runs on words (2<sup>32</sup> folded to 99), and the
  dense rounds of the sum-checks, the bindings, the equality tables, the batched row's table and
  the matrices at α run on eight elements of *E* side by side, whose 32-bit products compile to
  the vector instructions' multiplications, in `kafes_simd::vectorize` (AVX-512 or AVX2 where the
  processor has them, else the build's code, which has NEON on AArch64).
- A commitment multiplies the source blocks from their digits in groups of four by the matrix in
  the transform domain (kafes-math's `Ring::prepare_short` and
  `Ring::mat_vec_prepared_pieces_many`), and the context keeps each matrix of the setup in that
  domain after its first use, so that later commitments, compressions and opening images do not
  transform it again.
  The response sums the sparse products of the fold challenges in `i32` in registers when its
  bound allows it, in `kafes_simd::vectorize`, and is decomposed a digit plane at a time. The
  quotients transform each vector once for all the rows of a matrix, and the partials of the
  evaluation trace multiply by the embedded weights as sparse elements of seven coefficients.
- The kernel of the matrices at α runs AVX2 at most: with AVX-512 a verification took 3% longer
  on a Sapphire Rapids and on a Genoa.

### Added

- `tests/pinned.rs`: the SHA-256 of the commitment, the value and the proof of an opening at
  fixed inputs, and of the verifier's verdicts on it and on changed openings and proofs, for the
  test schedules and the four presets, recorded with 0.1.0.
- Tests of the structured evaluation against the extension of the row's table, of the sum-checks
  by structure against the generic engine, and of the vector kernels against the field's
  arithmetic for every choice of instructions, which CI runs natively and under Intel's Software
  Development Emulator.

## [0.1.0] - 2026-12-24

The first release. It needs kafes-math 0.1.2, kafes-sampling 0.1.2 and kafes-transcript 0.1.2.
Four parameter sets at 100 bits carry its security claim, and no other schedule does.

### Added

- Parameter sets at 100 bits for polynomials of 2<sup>16</sup>, 2<sup>20</sup>, 2<sup>22</sup> and
  2<sup>24</sup> evaluations (`Schedule::preset`, `Security`, `PRESET_VARS`), whose Module-SIS
  instances the Lattice Estimator costs at 100 bits (classical ADPS16, the lesser of GSA and LGSA,
  `tools/sis_instances.jsonl`) and whose Fiat-Shamir error, the paper's Eq. (195), is at most
  2<sup>−100</sup> for 2<sup>15</sup> queries (`QUERY_BUDGET`), with proofs of 71,987 to 78,916
  bytes and 128-byte commitments (`docs/parameters.md`). The maps of 32 rows, which the script
  cannot cost, rest on direct calls of the estimator.
- The paper's knowledge error of a schedule, Eqs. (194) and (195), computed exactly
  (`Schedule::knowledge_error_bits`, `Schedule::fiat_shamir_bits`).
- Benchmarks of commitments, proofs and verification at the presets (`benches/akita.rs`,
  `docs/performance.md`).

- Akita (Dao, Bodaghi, Khajehpour, Vitto, Badakhshan, Georghiades, Liu, Zhang and Thaler,
  Cryptology ePrint Archive 2026/1983) at the 32-bit profile of the paper's evaluation, *q* =
  2<sup>32</sup> − 99 and *k* = 4: commitments to multilinear polynomials over
  𝔽<sub>*q*</sub> and openings at points of 𝔽<sub>*q*<sup>4</sup></sub>, proved and verified end to
  end on schedules of one or more folds (`Schedule`, `Level`, `Terminal`, `Akita`).
- The setup as prefix views of one stream of uniform residues expanded from a 32-byte seed by
  SHAKE128 (Section 4.3), and the two-tier commitment with a ring degree per matrix and a sliced
  outer commitment (Section 4.5).
- The folds of Section 5: the partial evaluations bound by **D**, the sparse fold challenges of
  Section 3.2 with their exact family sizes and the operator-norm filter of App. H.1, the
  response with its digits, the successor witness committed, the digit range check by a product
  tree (Section 6.1), the ring relation by the quotient lift (Section 7.3) and the fused
  sum-check of degree 3 (Section 7.4).
- Both opening methods of the paper's analysed policy, Eq. (127) (`OpeningMethod`,
  `Level::method`). Direct coefficient packing at the folds of levels 0 and 1 (Sections 4.4 and
  5.3): commitments that put each run of *d*<sub>A</sub> evaluations in the monomials of one ring
  element (Eq. (56)), the partials in *E*[*Y*]/(*Y*<sup>*d*<sub>car</sub></sup> + 1) and their
  *k d*<sub>car</sub> coordinates (Eqs. (57) and (58)), the scalar opening on their digits
  (Eqs. (59) and (94)), fold challenges in the subring of degree *d*<sub>car</sub> lifted by ι
  into the ring of **A** (Eqs. (38) and (60)), the carrier row with its quotient of *k* planes
  and the rows of **A** with ι(*c*<sub>*i*</sub>) (Eqs. (63), (64), (113) and (114)), the
  binding of all partials by **D** (Eqs. (67) to (70)), and the weight 1 of a single claim
  (Eqs. (71) and (72)). The evaluation trace with the tensor reduction at every later fold and at
  the terminal (Sections 5.2 and 5.3).
- The terminal of Section 8.2, which reveals the partials and the response and checks them.
- Compression (Sections 2.7 and 4.5, App. G, Table 10, `Level::compressed`): the outer image of a
  level's commitment and its opening image, through two binary maps each at ring degrees 64 and
  32, so that a commitment and an opening payload take 32 residues, 128 bytes, with the chains'
  rows in the fold's relation and the binariness term of Remark 6.2 in the fused sum-check.
- Canonical encodings of commitments and proofs (`Akita::commitment_to_bytes`,
  `Akita::proof_to_bytes` and their inverses), whose counts and widths the schedule fixes.
- Checks of the schedule (`Schedule::check`): the paper's analysed family as far as a schedule
  can leave it, packing exactly at levels 0 and 1 (F1) and a compressed root with compression
  that never resumes once it stops (F2), structural conditions (among them *k d*<sub>car</sub> |
  *d*<sub>A</sub> and *d*<sub>D</sub> dividing the width of a partial), the certified response
  envelope of Eq. (77) and the terminal's bound below *q*/2, responses whose sums fit `i64`, and
  sizes in checked arithmetic.
- The feature `parallel`, on by default: Rayon's threads. Without it everything runs on the
  calling thread, with the same results.
- `docs/security.md`, `docs/encodings.md`, `docs/testing.md`, `docs/parameters.md` and
  `docs/performance.md`.
