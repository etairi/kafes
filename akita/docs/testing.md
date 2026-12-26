# kafes-akita: Testing

Part of the documentation of kafes-akita, whose
[README](https://github.com/etairi/kafes/blob/main/akita/README.md) gives the overview.

## What is tested

The tests run at *q* = 2<sup>32</sup> − 99 and *k* = 4, on small schedules chosen for speed
(`src/testing.rs`), all in the paper's analysed family: one fold with ranks 2 and the terminal,
two folds with ranges of 16 and 8, and three folds, the third of the evaluation trace. The folds
of levels 0 and 1 pack by coefficients with challenges in a subring of degree 16
(*h*<sub>car</sub> = 2 at the root, 1 at level 1), the root is compressed, and the later levels
are compressed or not. They carry no security claim. The tests of the presets run the smallest
preset end to end. The tests are unit tests in `src/`, with the crate's private items in reach,
but for the pinned bytes and verdicts of `tests/pinned.rs`.

* **The field** (`src/field/tests.rs`):
  - products against the reference's quartic product (`ext4_mul_coeffs` of jolt-field, copied
    into the test), against the paper's definition through negacyclic products in the ring at
    *d* = 8, 64 and 2048, and against the minimal polynomial *x*<sup>4</sup> − 4*x*<sup>2</sup> +
    2 of *e*<sub>1</sub> with Rabin's test of irreducibility,
  - the encoding of elements against the fixtures of jolt-field and of the reference, with
    non-canonical inputs refused.
* **Fold challenges** (`src/challenges/tests.rs`): the exact sizes of the families and the
  certified floors of the paper's Table 12, the draw exactly uniform on its family (every
  sequence of draws enumerated for small families), draws in their families, each coordinate on
  its own stream, the transcript binding the family and the count, the operator-norm tables equal
  to the reference's (a SHA-256 digest of the tables that the reference's code gives) and within
  their error bound of cosine and sine, and the filter sound and accepting the certified subset.
* **Sum-checks** (`src/sumcheck/tests.rs`): honest proofs of random summands in both of the
  paper's formats verify and reduce to the tables at their point, the messages are the paper's
  two formats, variable *j* is bit *j* of an address, every tampered message is caught, malformed
  proofs are rejected, the prover refuses false claims and wrong shapes, and a summand of lower
  degree pads its messages with zeros.
* **Multilinear tables, the tensor reduction, the trace and the setup** (unit tests of
  `src/mle.rs`, `src/tensor.rs`, `src/trace.rs`, `src/setup.rs` and `src/fs.rs`): the
  little-endian order of the equality tables and of evaluation, the reduction ending on θ times
  the packed polynomial and θ as the extension of the batched coordinates, every column partial
  bound, the trace weights as the paper's functional on monomials, the partials opening the
  packed vector, the setup paged and prefix-consistent with row-major views, and the field
  challenges as the documented stream.
* **Direct coefficient packing** (unit tests of `src/packing.rs`): the scalar opening of
  Eq. (59) equal to the vector's extension at the point, at strides *k h*<sub>car</sub> of 4, 8
  and 32, each coordinate of a partial equal to Eq. (57) summed term by term, at
  *t d*<sub>car</sub> + *j*, the identity *L*(ι(*c*)*F*) = *c L*(*F*) of Eq. (61) for challenges of
  the subring and its failure for a challenge shifted off the stride, ι a ring map that keeps
  the norms (Lemma 4.2), and the weights refusing other points and the trace.
* **The range check** (unit tests of `src/range.rs`): the trees have the paper's shapes, digits in
  the range pass for every *b*<sup>⋆</sup> and leave the extension of *s* = *w*(*w* + 1), a digit
  out of the range is rejected, and every message is bound.
* **Schedules** (unit tests of `src/schedule.rs`): the segments of every successor witness tile
  it exactly once, with and without compression, the rows in the order of the relation, the
  carrier row's quotient of *k* planes at *d*<sub>car</sub> and the slices of **B** on their
  elements, addresses of the paper's Eqs. (346), (347) and (348) by hand, schedules outside the
  family (F1) and (F2) refused, the packing geometry (*d*<sub>car</sub>, *k d*<sub>car</sub> |
  *d*<sub>A</sub>, *d*<sub>D</sub> | *k d*<sub>car</sub>, the family at *d*<sub>car</sub>)
  checked, the certified envelope of Eq. (77) on both sides of *q*/2, the root's base bounded,
  compressed images at most 8 KiB, and sizes that overflow, too many rows and responses whose
  sums could leave `i64` refused before anything is allocated.
* **The relation** (unit tests of `src/fold.rs`):
  - every row of an honest fold's relation holds, and one entry changed breaks exactly the rows
    that read it (response, partial, image, quotient and chain digits, every coordinate plane of
    a packing partial and of the carrier row's quotient, and the padding), at folds of both
    methods, with and without compression,
  - at a packing fold, a false value breaks the scalar row only, partials moved to open it the
    carrier row only, a changed coordinate of a partial the carrier and scalar rows, and a
    response folded by a challenge outside the subring the carrier row and the rows of **A**,
  - a chain whose first digits are not binary but recompose its image passes every row and the
    range check, and only the binariness term sees it, at a packing fold and at a fold of the
    trace,
  - the challenges of a packing fold are members of the subring's family and act as ι(*c*), one
    fold alone rejects a false claim by either method, the weights refuse payloads, challenges
    and point weights of other lengths, challenges of the whole ring at a packing fold and points
    of the other method, and the response refuses sums beyond `i64`.
* **Compression** (unit tests of `src/compress.rs`): the digits are the negated binary expansion
  of −*x* mod *q*, in the order *v* + *su*, recomposing every residue, with zero padding, as the
  reference's convention has it, and the chains have the shapes of the paper's Table 10.
* **Encodings** (`src/encode/tests.rs`, proptest), on five schedules with one, two and three
  folds, with and without a tensor reduction, with and without compression after the root, and
  with nonce fields of 0, 4 and 5 bits:
  - proofs and commitments of those shapes with any values round-trip, at the lengths of the
    formulas, which a test also computes by hand,
  - random bytes and edited encodings never make a decoder panic, and whatever decodes encodes
    back to the same bytes,
  - changed proofs and commitments (flipped bits, cuts, extensions) fail to decode or fail to
    verify,
  - each refused field (a residue at *q*, a nonce at *N*<sub>try</sub>, a response coefficient
    beyond the bound, a padding bit, a byte more or less) is refused at its place, a tensor
    reduction at a packing fold or none at a fold of the trace gives no proof, and decoded
    proofs verify.
* **Openings** (`src/pcs/tests.rs`):
  - openings of one, two and three folds verify, packed by coefficients at levels 0 and 1 and
    by the trace after them, with compression after the root or not, and proofs are
    deterministic,
  - another value, point, context, commitment, setup or schedule is rejected, and so is every
    message of every fold and of the terminal, and every coordinate of a compressed commitment,
    changed in one place, and proofs of another shape are malformed,
  - cheating provers are caught where the paper's checks catch them: an out-of-range response
    digit by the range check, a wrong quotient by the fused sum-check, a false value by the
    scalar row, partials moved to open it by the carrier row, a changed partial coordinate and a
    challenge outside the subring by the relation, and chain digits that are not binary (of the
    root's commitment, of a successor's commitment and of the opening chains) by the binariness
    term,
  - schedules that the crate cannot run, or outside the paper's family, are refused,
  - a root with the largest compressed image of Table 10 (8 KiB, a first map of 1024 elements),
    packed by coefficients with the paper's subring family at *d*<sub>car</sub> = 64 and
    *h*<sub>car</sub> = 2, commits to 128 bytes and opens.
* **The presets** (`src/security/tests.rs`):
  - every preset passes `Schedule::check`, has a Fiat-Shamir error of at most 2<sup>−100</sup>
    for `QUERY_BUDGET` queries and an honest prover within that budget, the budget is the largest
    power of two that every preset meets, and no other size has a preset,
  - the instances of every preset are those of `tools/sis_instances.jsonl` with the same uses, so
    that a change to a preset or to a bound fails until it is costed again, every costed instance
    reaches 100 bits under both shapes, and the maps of 32 rows, which the script cannot cost,
    reach it at every width of the script's grids where the estimator answers
    (`tools/sis_small.jsonl`),
  - the instances whose infinity-norm calls overflow at some width (`tools/sis_overflow.jsonl`,
    **B** and **D** of the roots) are exactly those of `tools/sis_euclid.jsonl`, each a preset's
    instance whose Euclidean lower bound reaches 100 bits,
  - the proof sizes and the whole bits of both errors are those of docs/parameters.md,
  - an opening at the smallest preset verifies, encodes to its sizes and is rejected for another
    value (the larger presets run in the benchmarks),
  - the challenges that the transcript draws in openings of the test schedules are the honest
    queries of `Plan::honest_queries` less the nonces not tried, and the verifier draws those of
    the accepted trials,
  - two ignored tests print the instances of the presets as the script's input (`probe`) and the
    plan, sizes and instances of the schedules of a JSON file (`explore`, for
    `tools/presets.py --json`).
* **Pinned bytes and verdicts** (`tests/pinned.rs`): for the test schedules, the root at the
  largest compressed image and the four presets, the SHA-256 of the commitment, the value and the
  proof of an opening at fixed inputs, and the SHA-256 of the verifier's verdicts on that proof
  (accepted), on the opening with a changed value, point, context or commitment, and on copies of
  the proof with one bit flipped at 128 (test schedules) or 48 (presets) spread positions, each
  rejected, by the decoder or at a check that it names. Those of the test schedules and of the
  presets of 2<sup>16</sup> and 2<sup>20</sup> were recorded with 0.1.0, before its arithmetic
  was optimized, and those of the presets of 2<sup>22</sup> and 2<sup>24</sup>, which are new in
  0.2.0, with 0.2.0. The code of 0.1.0 with the presets of 0.2.0 gives these digests too (the
  commit of 0.1.0's pinned tests with `src/security/presets.rs` and `tests/pinned.rs` of 0.2.0).
  Every later version must give the same digests: the same bytes, and the same verdicts from the
  structured evaluation of the verifier's weights as from 0.1.0's evaluation of their tables.
  The presets of 2<sup>20</sup>, 2<sup>22</sup> and 2<sup>24</sup> evaluations are ignored by
  default. These are regression values of this implementation, not independent known answers.
  With `KAFES_AKITA_VERDICTS` set, every verdict is printed.
* **The structured evaluation** (`src/structured.rs`): the verifier's evaluation of the batched
  row from the factors of its weights is the extension of the prover's table at random points,
  at folds of both opening methods, with and without compression, at the folds of the smallest
  preset and at a schedule whose segments start off the boundaries of their ring elements, and
  the restricted equality weight over an interval is the sum of the products of the two equality
  tables (`src/mle.rs`).
* **The prover's sum-checks** (`src/fused.rs`, `src/range.rs`): the fused relation sum-check and
  the stages of the range check, which compute their rounds from their structure, give the
  proofs, points, table values and transcripts of the generic engine on the same summands, for
  digits of every range, at sizes where the classes of digits pay for no round, for some and for
  many, for a witness beyond the integer first round and without the checks of the claim, among
  them digits out of the range with too many classes.
* **Vector kernels**, for every choice of instructions that `kafes_simd::vectorize_with` offers
  (the build's, AVX2, AVX-512, each where the processor has it): the arithmetic of *E* in lanes
  against the field's (`src/lanes.rs`), the arithmetic on words against kafes-math's `Fqk`
  (`src/field/tests.rs`), the equality tables and the bindings (`src/mle.rs`), the sum-checks
  above, and the response in `i32` against kafes-math's sparse products (`src/fold.rs`), with
  the response's digits by planes against `j_inv_scalar` and the partials of the evaluation trace
  by sparse products against the transform's (`src/trace.rs`). The evaluations at α on the powers
  cut into 16-bit halves give those of the powers themselves, with kafes-simd's NEON dot
  products and without them, for sums of 1 to 2<sup>11</sup> terms of random residues and of
  *q* − 1 (`src/relation.rs`). The commitments' products in one transform prime are kafes-math's
  `Plan::mat_vec_split_with`, which its own tests compare with the short products for every
  choice of instructions, and the pinned bytes below check them in every commitment of the
  presets. CI runs them natively, on its AArch64 runners too, and under Intel's Software
  Development Emulator as a Sapphire Rapids.
* The README's example and the crate documentation's, as doctests.
* **Without the feature `parallel`** (`cargo test -p kafes-akita --no-default-features`): the
  same tests on the calling thread, the pinned bytes and verdicts included, which are also the
  same with any number of threads and with `KAFES_SCALAR` set (the portable code everywhere):

```sh
cargo test -p kafes-akita --test pinned -- --include-ignored
RAYON_NUM_THREADS=1 cargo test -p kafes-akita --test pinned -- --include-ignored
KAFES_SCALAR=1 cargo test -p kafes-akita --test pinned -- --include-ignored
cargo test -p kafes-akita --no-default-features --test pinned -- --include-ignored
```

## Known answers

The field's products and encodings are checked against the reference's code and fixtures
(jolt-field at `72dc6451`, the reference at `c0cb822f`), and the operator-norm tables against a
digest of the tables that the reference's own code gives. Everything else is checked against the
paper's definitions and against direct computations in the tests. The proofs are not compared
with the reference implementation's: its transcript, setup stream and challenge streams are not
kafes', so its proofs are different by design.
