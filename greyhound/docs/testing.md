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
* Unit tests of the decompositions, the encodings, the public matrices and the amortization.

## Where the known answers come from

The parameter sets and proof sizes in `src/params/tests.rs` are those that the reference
implementation prints (`test_greyhound.c` of `lattice-dogs/labrador` at commit 8b6626b, and its
front end alone at `LOGQ = 56`). The pinned proofs are regression values, as above.

## Running

```sh
cargo test -p kafes-greyhound
```
