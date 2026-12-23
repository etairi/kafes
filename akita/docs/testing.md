# kafes-akita: Testing

Part of the documentation of kafes-akita, whose
[README](https://github.com/etairi/kafes/blob/main/akita/README.md) gives the overview.

## What is tested

The tests run at *q* = 2<sup>32</sup> − 99 and *k* = 4, on small schedules chosen for speed
(`src/testing.rs`): one fold with ranks 2 and the terminal, two folds with ranges of 16 and 8,
and the same with the root compressed, or both levels, or the root only. They carry no security
claim. All tests are unit tests in `src/`, with the crate's private items in reach.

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
* **The range check** (unit tests of `src/range.rs`): the trees have the paper's shapes, digits in
  the range pass for every *b*<sup>⋆</sup> and leave the extension of *s* = *w*(*w* + 1), a digit
  out of the range is rejected, and every message is bound.
* **Schedules** (unit tests of `src/schedule.rs`): the segments of every successor witness tile
  it exactly once, with and without compression, the rows in the order of the relation and the
  slices of **B** on their elements, addresses of the paper's Eqs. (346) and (347) by hand, the
  certified envelope of Eq. (77) on both sides of *q*/2, the root's base bounded, compressed
  images at most 8 KiB, and sizes that overflow, too many rows and responses whose sums could
  leave `i64` refused before anything is allocated.
* **The relation** (unit tests of `src/fold.rs`):
  - every row of an honest fold's relation holds, and one entry changed breaks exactly the rows
    that read it (response, partial, image, quotient and chain digits, and the padding), at levels
    with and without compression,
  - a chain whose first digits are not binary but recompose its image passes every row and the
    range check, and only the binariness term sees it,
  - the weights refuse payloads, challenges and point weights of other lengths, and the response
    refuses sums beyond `i64`.
* **Compression** (unit tests of `src/compress.rs`): the digits are the negated binary expansion
  of −*x* mod *q*, in the order *v* + *su*, recomposing every residue, with zero padding, as the
  reference's convention has it, and the chains have the shapes of the paper's Table 10.
* **Encodings** (`src/encode/tests.rs`, proptest), on five schedules with one and two folds, with
  and without compression, and with nonce fields of 0, 4 and 5 bits:
  - proofs and commitments of those shapes with any values round-trip, at the lengths of the
    formulas, which a test also computes by hand,
  - random bytes and edited encodings never make a decoder panic, and whatever decodes encodes
    back to the same bytes,
  - changed proofs and commitments (flipped bits, cuts, extensions) fail to decode or fail to
    verify,
  - each refused field (a residue at *q*, a nonce at *N*<sub>try</sub>, a response coefficient
    beyond the bound, a padding bit, a byte more or less) is refused at its place, and decoded
    proofs verify.
* **Openings** (`src/pcs/tests.rs`):
  - openings of one and two folds verify, with and without compression, and proofs are
    deterministic,
  - another value, point, context, commitment, setup or schedule is rejected, and so is every
    message of every fold and of the terminal, and every coordinate of a compressed commitment,
    changed in one place, and proofs of another shape are malformed,
  - cheating provers are caught where the paper's checks catch them: an out-of-range response
    digit by the range check, a wrong quotient by the fused sum-check, a false value by the
    scalar row, and chain digits that are not binary (of the root's commitment, of a successor's
    commitment and of the opening chains) by the binariness term,
  - schedules that the crate cannot run are refused,
  - a root with the largest compressed image of Table 10 (8 KiB, a first map of 1024 elements)
    commits to 128 bytes and opens.
* The README's example and the crate documentation's, as doctests.
* **Without the feature `parallel`** (`cargo test -p kafes-akita --no-default-features`): the
  same tests on the calling thread.

## Known answers

The field's products and encodings are checked against the reference's code and fixtures
(jolt-field at `72dc6451`, the reference at `c0cb822f`), and the operator-norm tables against a
digest of the tables that the reference's own code gives. Everything else is checked against the
paper's definitions and against direct computations in the tests. The proofs are not compared
with the reference implementation's: its transcript, setup stream and challenge streams are not
kafes', so its proofs are different by design.
