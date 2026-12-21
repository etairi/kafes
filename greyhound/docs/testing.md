# kafes-greyhound: Testing

Part of the documentation of kafes-greyhound, whose
[README](https://github.com/etairi/kafes/blob/main/greyhound/README.md) gives the overview.

## What is tested

* **The reduced relation** (`tests/greyhound.rs`): the front end's value is the polynomial's
  evaluation and its witness satisfies the reduced relation at every modulus, while a wrong value,
  a changed witness and a smaller bound do not. jali's own check of its statement accepts the
  witness in jali's layout.
* **Proofs** (`tests/greyhound.rs`): honest proofs verify and survive their encoding, and wrong
  values, points, commitments and changed bytes are rejected. Proofs at moduli up to 2<sup>62</sup>, a
  run at degree 2<sup>18</sup>, and the case of the 57-bit modulus at degree 2<sup>21</sup> where a rank chosen from the
  predicted norm once rejected an honest proof.
* **Pinned proofs** (`proofs_are_pinned`): the SHA-256 of the commitment's and the proof's
  encodings at fixed inputs, at *q* = 2<sup>32</sup> − 99 and two larger moduli. These are regression values
  of this implementation and of jali's LaBRADOR, not independent known answers.
* **The parameter rule** (unit tests of `src/params/tests.rs`): the reference's rule reproduces
  the parameters and proof sizes that the reference prints, the SIS rule matches its closed form,
  parameters at other moduli and lengths, and the encodings.
* **Challenges** (`src/challenge/tests.rs`): the weights and the operator norm of the challenges
  against the reference's, and the difference between the reference's check and the operator
  norm.
* **The tail** (`src/tail/tests.rs`): the value against the evaluation by rows and columns with
  every eq factor from the product formula, single claims and batches at moduli of 48 to 61 bits
  with their rejections, restarts and the attempt number, degenerate tables, and decoders on
  garbage.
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
    finds ranks, 2<sup>20</sup> + 13, and no parameters at 17 to 19 bits,
  * moduli outside (2<sup>16</sup>, 2<sup>62</sup>), of the classes 1, 3 and 7 modulo 8, or composite
    are refused, and so are the lengths 0 and 2<sup>40</sup> + 1,
  * jali's limits on the layout (1024 vectors, 2<sup>24</sup> coefficients),
  * commitments and proofs built by hand with residues of *q* or more or ring elements of other
    lengths, which the verifier refuses with a shape error and without a panic.

  `src/params/tests.rs` derives parameters at lengths up to 2<sup>40</sup>, where the predicted norm
  exceeds 2<sup>64</sup>.
* Unit tests of the decompositions, the encodings, the public matrices and the amortization.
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

Each target ran for ten minutes on one core of an AMD EPYC Milan, with no crash, panic or
sanitizer report:

| target | inputs |
|---|---|
| `params` | 132,883,164 |
| `commitment` | 3,810 |
| `proof_bytes` | 30,036 |
| `proof_mutation` | 1,139 |
| `tail_words` | 368,076 |
| `tail_mutation` | 3,019 |

The targets that run a verifier on most inputs manage two to fifty inputs a second under the
sanitizer: ten minutes are a smoke test, not a search. CI runs each target for a minute.

## Where the known answers come from

The parameter sets and proof sizes in `src/params/tests.rs` are those that the reference
implementation prints (`test_greyhound.c` of `lattice-dogs/labrador` at commit 8b6626b, and its
front end alone at `LOGQ = 56`). The pinned proofs are regression values, as above.

## Running

```sh
cargo test -p kafes-greyhound
```

The benchmarks are in `benches/` and their numbers in `docs/performance.md`.
