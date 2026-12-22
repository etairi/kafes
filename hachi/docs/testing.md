# kafes-hachi: Testing

Part of the documentation of kafes-hachi, whose
[README](https://github.com/etairi/kafes/blob/main/hachi/README.md) gives the overview.

## What is tested

The tests run at the insecure test choices (`HachiChoices::toy` and `HachiChoices::toy_hiding`)
with *K* = 4, at prime moduli ≡ 5 (mod 8), most of them of 24, 30, 34 and 63 bits.

* **Openings** (`tests/pcs.rs`): multilinear polynomials over ℤ<sub>*q*</sub> and over
  𝔽<sub>*q*<sup>*K*</sup></sub>, and inner products of vectors, verify with and without
  iterations and at other choices. A proof about another witness, a changed word of a proof and
  malformed encodings are rejected. Commitments from a source, owned and shed states give the
  proofs of the coefficients they hold. The encodings have the sizes of the formulas, and
  whatever decodes encodes back to the same words. The automatic schedule gives the smallest
  proof, its candidates stop at a repeated layout, and unusable parameters and iterations whose
  digits pass *q*/2 are refused.
* **Masks** (`tests/hiding.rs`): masked openings of polynomials over the field and of vectors
  verify at several widths, ranks, heights, moduli and numbers of iterations, and their
  parameters follow their formulas, recomputed in the test. Seeds randomize commitments and
  openings, a masked state opens once, a masked witness needs an iteration, and the
  ℤ<sub>*q*</sub> shortcut is refused. Each masked value is checked by the verifier, every changed
  word is rejected, and proofs do not verify across hiding choices.
* **Merged commitments** (`tests/merged.rs`): openings verify and give the three values, a false
  value is caught by the trace checks or by λ, commitments and openings are randomized, a merged
  state opens once, the option needs masks, the kinds of openings do not mix, and a merged opening
  is smaller than three separate ones.
* **The relation** (`tests/relation.rs`): every column of the witness has a nonzero weight, and
  the masked columns are constrained.
* **The tail** (unit tests of `src/tail.rs` and `src/greyhound_tail.rs`): with the stub,
  openings in single mode verify, batched openings leave their claims and one proof checks them,
  a changed word of the tail's commitment or proof is rejected, the schedule takes the fewest
  iterations whose last table fits, and without a tail the proofs are those of the scheme. With
  Greyhound at a 54-bit modulus, an opening in single mode verifies and a changed word of its
  tail is rejected, and one Greyhound proof checks the two claims of a batch.
* **The partial evaluations** (unit tests of `src/partials.rs` and `src/pcs.rs`): the rows of the
  ring-switching sumcheck against their definitions, its rounds and their rejection when altered
  or fitted, and openings whose partial evaluations are moved along the kernel of the trace, one
  at a time or fitted by the rounds, are rejected.
* **Iterations and sumchecks** (unit tests of `src/iteration.rs`, `src/sumcheck.rs`,
  `src/commit.rs` and `src/mle.rs`): honest iterations prove and verify, a false next value is
  rejected, the reduction to the next claim is exact, the rejection sampling keeps one attempt in
  *M* and hides the fold, and the optimized kernels (products by blocks, Montgomery's form, split
  and table-reading provers, the factored rounds) give the results of direct computations.
* **Pinned outputs** (`outputs_are_pinned` in each of `tests/pcs.rs`, `tests/hiding.rs` and
  `tests/merged.rs`): the SHA-256 of the commitments' and proofs' words at fixed inputs. These are
  regression values of this implementation, not independent known answers.
* The README's example, as a doctest.

## The Sage cross-check of the masks

The unit test `pcs::spec_fixture::the_masked_spec_fixture_is_current` replays one masked opening
of each kind (a polynomial over the field, a vector and a merged commitment) and writes its
secrets, challenges and values to `tests/fixtures/masked_spec.json`, or fails if the file differs
from what the code computes. The script `tests/fixtures/check_masked_spec.py` recomputes every
equation of the masked commitment and of the masked first iteration on that instance, with Sage's
own arithmetic. CI does not run Sage. After a change to the masked scheme, from the repository's
root:

```sh
KAFES_HACHI_WRITE_FIXTURES=1 cargo test -p kafes-hachi --lib masked_spec
sage -python hachi/tests/fixtures/check_masked_spec.py
```

The script prints one line per check and exits with status 1 if any check fails.

## Timings

Some tests time a kernel or an opening and are ignored by default. Each names its command in its
documentation, for example:

```sh
cargo test --release -p kafes-hachi --test pcs timings_at_15_and_17_variables -- --ignored --nocapture
cargo test --release -p kafes-hachi --lib timings_split -- --ignored --nocapture
```
