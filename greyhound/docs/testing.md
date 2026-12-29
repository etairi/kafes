# kafes-greyhound: Testing

Part of the documentation of kafes-greyhound, whose
[README](https://github.com/etairi/kafes/blob/main/greyhound/README.md) gives the overview.

## What is tested

* **The reduced relation** (`tests/greyhound.rs`): the front end's value is the polynomial's
  evaluation and its witness satisfies the reduced relation at every modulus, while a wrong value,
  a changed witness and a smaller bound do not. jali's own check of its statement accepts the
  witness in jali's layout.
* **The key by reference** (unit tests of `src/pcs.rs`): the statement that names the rows of the
  key in jali's copy of it gives the same proofs, byte for byte, as the relation written out, at
  32, 48 and 62 bits, both levels, and layouts of 1 to 24 of jali's vectors, which cut the rows.
  Each form verifies the proof and refuses it for another value. What jali keeps for the public
  parameters changes no proof, is shared with later clones, and may be made by several threads
  that verify first.
* **Proofs** (`tests/greyhound.rs`): honest proofs verify and survive their encoding, and wrong
  values, points, commitments and changed bytes are rejected. Proofs at moduli up to 2<sup>62</sup>, a
  run at degree 2<sup>18</sup>, and the case of the 57-bit modulus at degree 2<sup>21</sup> where a rank
  chosen from the reference's predicted norm once rejected an honest proof: at both levels,
  uniform polynomials pass the ranks at the first attempt.
* **Completeness** (`tests/completeness.rs`): honest proofs of structured polynomials verify at
  both levels, at 32 bits with degrees 2<sup>10</sup> and 2<sup>16</sup> and at 48 and 62 bits with
  degree 2<sup>10</sup>: coefficients whose digits all take their largest values (also with random
  signs), digits that are odd multiples of 2<sup>*b*<sub>*u*</sub>−1</sup>, the largest centred
  coefficient, equal columns, and uniform coefficients, each at three points.
* **Retries** (unit tests of `src/eval.rs`): a proof whose challenges come from a later attempt
  verifies with that attempt number and fails with another, attempt numbers of 64 or more are
  refused, and ranks too small for every attempt make the prover fail.
* **Pinned proofs** (`proofs_are_pinned`): the SHA-256 of the commitment's and the proof's
  encodings at fixed inputs, at *q* = 2<sup>32</sup> − 99 and two larger moduli, at 128 bits. These are
  regression values of this implementation and of jali's LaBRADOR, not independent known answers.
* **The parameter rules** (unit tests of `src/params/tests.rs`): the reference's rule
  (`Params::derive_first`) reproduces the parameters and proof sizes that the reference prints;
  the rule takes the factor whose proof jali's planner predicts the smallest, which
  `Params::with_expansion` reproduces; its bound covers the largest digits of any coefficient;
  the levels have their block sizes, challenges and encodings; the SIS rule matches its closed
  form; parameters at other moduli and lengths hold their ranks for their bound; and the
  encodings.
* **Challenges** (`src/challenge/tests.rs`): both sets' weights and operator norms, the number of
  draws per challenge against the acceptance that `tools/challenges.py` measured and the sizes
  derived from it, the reference's set against version 0.1's shuffle, and the difference between
  the reference's check and the operator norm.
* **The tail** (`src/tail/tests.rs`): the value against the evaluation by rows and columns with
  every eq factor from the product formula, single claims and batches at moduli of 48 to 61 bits
  with their rejections, restarts and the attempt number, degenerate tables, and decoders on
  garbage. Parameters of degree 8: batches over 𝔽<sub>*q*<sup>8</sup></sub> at moduli of 32 and 53
  bits, claims over 𝔽<sub>*q*<sup>4</sup></sub> with them, their refusal by the parameters of
  degree 4, and the degrees 1 to 4, which give the parameters of `TailParams::new`. The sizes of
  `TailParams::sizes` are the parameters' own, and the SHA-256 of tail proofs at fixed inputs over
  𝔽<sub>*q*<sup>*K*</sup></sub> for *K* = 1, 2 and 4 is pinned to the values of version 0.2.0.
* **Encodings** (`tests/encodings.rs`, property tests with proptest, as jali's
  `codec_properties`), at three moduli of 32, 48 and 62 bits:
  * residues of every bit length from 17 to 62, parameters, commitments and front-end proofs
    round-trip,
  * the decoders never panic on random or changed bytes, and accept only canonical encodings
    (what they accept encodes back to the same bytes),
  * the verifier rejects every honest proof with changed bits, cut or extended, and every proof
    whose LaBRADOR part is random bytes.
* **Edges** (`tests/edges.rs`):
  * proofs at the largest modulus, 2<sup>62</sup> − 171, and at the smallest for which the rule
    finds parameters: 2<sup>20</sup> + 13 for one ring element at both levels and for 16 at 100
    bits, 2<sup>21</sup> + 77 for 16 at 128 bits, and no parameters at 17 to 19 bits,
  * moduli outside (2<sup>16</sup>, 2<sup>62</sup>), of the classes 1, 3 and 7 modulo 8, or composite
    are refused, and so are the lengths 0 and 2<sup>40</sup> + 1,
  * jali's limits on the layout (1024 vectors, 2<sup>24</sup> coefficients),
  * commitments and proofs built by hand with residues of *q* or more, ring elements of other
    lengths or attempt numbers of 64 or more, which the verifier refuses with a shape error and
    without a panic.

  `src/params/tests.rs` runs both rules at lengths up to 2<sup>40</sup>, where the reference's
  predicted norm exceeds 2<sup>64</sup>.
* Unit tests of the decompositions, the encodings, the public matrices and the amortization. The
  matrices read in lockstep, eight streams at a time, are those of the streams read one by one,
  for moduli of every candidate width (1 to 8 bytes) and shapes with full and partial groups.
* **Without the feature `parallel`** (`cargo test -p kafes-greyhound --no-default-features`): the
  same tests on the calling thread, the pinned proofs included.
* The README's example, as a doctest.

## Fuzzing

`fuzz/` holds cargo-fuzz targets, built with debug assertions and overflow checks (cargo-fuzz's
default) and AddressSanitizer:

| target | input | what it checks |
|---|---|---|
| `params` | bytes | `Params::from_bytes` accepts only valid parameters, which encode back to the same bytes |
| `commitment` | bytes, or edits of an honest commitment's encoding | `Commitment::from_bytes` is canonical, and no other commitment takes an honest proof |
| `proof_bytes` | bytes, or an honest front end followed by bytes as jali's proof | `Proof::from_bytes` is canonical, and `verify` accepts only the honest proof |
| `proof_mutation` | edits of an honest proof | `verify` rejects every changed proof |
| `tail_words` | words, as a tail proof or commitment | the tail's verifier accepts only the honest proof of the honest claim |
| `tail_mutation` | edits of an honest tail proof | the tail's verifier rejects every changed proof |

Every target also checks that nothing panics. On a nightly compiler, from `greyhound/`:

```sh
cargo install cargo-fuzz
cargo +nightly fuzz run proof_mutation -- -max_total_time=600
```

Each target ran for ten minutes on one core of an AMD EPYC Milan, and again for two minutes on
the code of 0.2.1, with no crash, panic or sanitizer report:

| target | inputs, ten minutes | inputs, two minutes on 0.2.1 |
|---|---|---|
| `params` | 49,418,575 | 22,827,490 |
| `commitment` | 843 | 651 |
| `proof_bytes` | 647 | 187 |
| `proof_mutation` | 102 | 23 |
| `tail_words` | 852,646 | 501,375 |
| `tail_mutation` | 730 | 465 |

The targets that run a verifier on most inputs managed 0.2 to 1.4 inputs a second under the
sanitizer, at 128 bits and on a loaded machine, and libFuzzer reported some of their inputs as
slow (over 10 s, none over the 120 s timeout): ten minutes are a smoke test, not a search. CI runs
each target for a minute.

## Where the known answers come from

The parameter sets and proof sizes in `src/params/tests.rs` are those that the reference
implementation prints (`test_greyhound.c` of `lattice-dogs/labrador` at commit 8b6626b, and its
front end alone at `LOGQ = 56`). The sizes of the challenge sets come from `tools/challenges.py`
(an exact count times an acceptance estimated from 16,000,000 draws), which the tests check
against the Rust sampler's draws. The pinned proofs are regression values, as above.

## Running

```sh
cargo test -p kafes-greyhound
```

The benchmarks are in `benches/` and their numbers in `docs/performance.md`.
