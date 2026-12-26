# kafes-hachi: Testing

Part of the documentation of kafes-hachi, whose
[README](https://github.com/etairi/kafes/blob/main/hachi/README.md) gives the overview.

## What is tested

Most tests run at the insecure test choices (`HachiChoices::toy` and `HachiChoices::toy_hiding`)
with *K* = 4, at prime moduli ≡ 5 (mod 8), most of them of 24, 30, 34 and 63 bits. The tests of
the security levels run at choices that the rules pick.

* **Security levels** (unit tests of `src/security.rs` and `src/greyhound_tail.rs`):
  - the costed Module-SIS instances and the rule that reads them (below, "The costed Module-SIS
    instances"),
  - the Module-LWE table grows with the modulus and shrinks with the base, with the 128-bit
    dimensions above the 100-bit ones, and a lookup rounds the modulus up and the base down,
  - the paper's parameters reach 100 bits, and their field does not reach 128,
  - the levels refuse masks below the Module-LWE dimension or the statistical λ of the level
    (the toy masks among them), accept them at it, and refuse challenges whose differences need
    not be invertible,
  - derived choices keep every iteration to their level, the knowledge error of the derived
    schedule agrees with the exact check, and 128 bits are refused over
    𝔽<sub>*q*<sup>4</sup></sub> at a 32-bit modulus,
  - openings with derived choices verify at 100 bits over 𝔽<sub>*q*<sup>4</sup></sub> and at 128
    bits over 𝔽<sub>*q*<sup>8</sup></sub>, with the Greyhound tail of `for_opening` at 100 bits
    over 𝔽<sub>*q*<sup>4</sup></sub> and at 128 bits over 𝔽<sub>*q*<sup>8</sup></sub>, and with the
    choices and tail of `GreyhoundTail::derive`, whose proof is no larger than the one of
    `HachiChoices::derive` with its tail and has the size the rule counted,
  - masked openings with the choices of `HachiChoices::derive_hiding` verify at 100 bits, their
    knowledge error counts the masked fold's attempts and the coin *x*<sup>\*</sup> (recomputed in
    the test), and a level refuses merged commitments and masks for polynomials over
    ℤ<sub>*q*</sub>,
  - the Greyhound tail refuses choices without a level.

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
  tail is rejected, and one Greyhound proof checks the two claims of a batch. kafes-greyhound's
  own tests pin its tail's proofs at *K* ≤ 4 and prove and verify claims over
  𝔽<sub>*q*<sup>8</sup></sub>.
* **The partial evaluations** (unit tests of `src/partials.rs` and `src/pcs.rs`): the rows of the
  ring-switching sumcheck against their definitions, its rounds and their rejection when altered
  or fitted, and openings whose partial evaluations are moved along the kernel of the trace, one
  at a time or fitted by the rounds, are rejected.
* **Iterations and sumchecks** (unit tests of `src/iteration.rs`, `src/sumcheck.rs`,
  `src/commit.rs` and `src/mle.rs`): honest iterations prove and verify, a false next value is
  rejected, the reduction to the next claim is exact, the rejection sampling keeps one attempt in
  *M* and hides the fold, and the optimized kernels (products by blocks, Montgomery's form, split
  and table-reading provers, the factored rounds) give the results of direct computations. The
  rounds over the pairs of a row in lanes (doubles in lanes of 2, 4 and 8 under every choice of
  vector instructions, and AVX-512 IFMA where the processor has it) give the sums of one pair at a
  time in Montgomery's form, at four moduli from 2<sup>23</sup> to above 2<sup>50</sup> (where the
  lanes are not taken), with full, partial and empty lanes.
* **Encodings** (`tests/encodings.rs`, proptest), on eleven honest openings (polynomials over
  𝔽<sub>*q*<sup>*K*</sup></sub> with 0, 1 and 2 iterations at 24, 34 and 63 bits, over ℤ<sub>*q*</sub>,
  vectors, and masked ones) and two schemes with a tail:
  - proofs and commitments of those shapes with any values round-trip,
  - random words, headers with small counts and edited encodings never panic, and whatever
    decodes encodes back to the same words,
  - changed proofs and commitments (flipped bits, cuts, extensions) fail to decode or fail to
    verify.
* **Edges** (`tests/edges.rs`):
  - the moduli at both ends of the primes ≡ 5 (mod 8) below 2<sup>63</sup>, and the smallest at
    which the test choices run one and two iterations and masks, with the prime of the class
    below each refused, and other classes, composites and moduli of 2<sup>63</sup> or more refused,
  - the fewest variables, vectors of one element and ring degrees from 8 to 2048,
  - the largest layouts, 2<sup>48</sup> ring elements (`params::MAX_TABLE_VARS`), with one more
    refused at every size above,
  - points, weights and values of the wrong length or not reduced, commitments and proofs built
    by hand, encodings of another scheme, and truncated, extended and other versions of
    encodings,
  - `fixed_iterations` at its ends, and every bound of `params::check` next to the closest value
    it accepts,
  - the bases, heights, λ and sizes at which the size computations once overflowed, which are
    now refused with errors.
* **Pinned outputs** (`outputs_are_pinned` in each of `tests/pcs.rs`, `tests/hiding.rs` and
  `tests/merged.rs`): the SHA-256 of the commitments' and proofs' words at fixed inputs. These are
  regression values of this implementation, not independent known answers.
* The README's examples, as doctests.
* **Without the feature `parallel`** (`cargo test -p kafes-hachi --no-default-features --features
  greyhound`): the same tests on the calling thread, the pinned outputs included.

## Fuzzing

`fuzz/` holds cargo-fuzz targets, a workspace of its own with its own lockfile, excluded from the
package, built with debug assertions and overflow checks (cargo-fuzz's default) and
AddressSanitizer:

| target | input | what it checks |
|---|---|---|
| `commitment_words` | words, or edits of an honest commitment's encoding | `HachiPcs::commitment_from_words` is canonical, and no other commitment takes the honest proof |
| `proof_words` | words, or edits of a proof's encoding, for schemes with and without a tail | `HachiPcs::proof_from_words` is canonical |
| `proof_mutation` | edits of an honest proof | the verifier rejects every changed proof |
| `choices` | any choices, with no level or one of 100 or 128 bits, modulus, number of variables and length | `HachiPcs::new` refuses what `params::check` refuses, and the layouts, schedules and word counts of any size are computed or refused with an error |

Every target also checks that nothing panics. `choices` draws values far beyond what the scheme
takes (130 variables, vectors of 2<sup>63</sup> elements, heights and bases up to 2<sup>64</sup> − 1,
λ up to 2<sup>32</sup> − 1), where the size computations once overflowed. On a nightly compiler, from
`hachi/`:

```sh
cargo install cargo-fuzz
cargo +nightly fuzz run proof_mutation -- -max_total_time=600
```

The targets ran on one core of an AMD EPYC Milan, on a loaded machine, under AddressSanitizer:

| target | first runs, ten minutes each | after the fixes | the last runs |
|---|---|---|---|
| `choices` | 943,526 | 777,662 in ten minutes | 115,323 in ten minutes |
| `commitment_words` | 202,919 | 4,125 in three minutes | 3,944 in three minutes |
| `proof_words` | 1,492,657 | 239,180 in three minutes | 235,876 in three minutes |
| `proof_mutation` | 14,895 | 157 in three minutes | 112 in three minutes |

The first runs kept `choices` below the sizes and choices at which the size computations
overflowed, which the tests had found. The fixed code refuses those with errors, and `choices`
now draws far beyond them: its first runs on the wider ranges found two more overflows (the masks'
widths, and whole layouts with extra rows per chunk), fixed before its last run. No run of the
fixed code crashed, panicked or raised a sanitizer report. The three-minute runs came before the
last fix, which changed only the arithmetic of the word counts and the bound on whole layouts.
The last runs are on the code of 0.2.0, where `choices` also draws a level, 100 or 128 bits, whose
checks (masks among them) run on the choices and on every schedule and make each input dearer.
None of them crashed, panicked or raised a sanitizer report. The targets that run a verifier on
many inputs are slow under the sanitizer, about 23 inputs a second for `commitment_words` and one
for `proof_mutation`: these runs are smoke tests, not a search.

CI runs each target for a minute.

## The costed Module-SIS instances

`src/security/sis_costed.rs` is generated by `tools/sis_costed.py` from `tools/sis_costed.jsonl`,
which the same script writes from the outputs of the costing: `tools/sis_probe.txt`, the PROBE
lines that were costed, `tools/sis_costs.jsonl`, the lines that `tools/lgsa_actual.py` printed for
them, and `tools/sis_euclidean.jsonl`, the lines of `tools/sis_euclidean.py` for the instances
whose costs in the infinity norm are both infinite (`docs/parameters.md`, "Module-SIS: the costed
instances"). The unit tests check:

- the list is its JSON lines, ordered by modulus, rows, bound and columns without repeats, and
  each line meets the levels it states,
- a costed instance covers the instances with at least its rows, at most its bound and at most
  its columns at its modulus, at the levels its cost meets, and nothing else: one row fewer, a
  bound one higher, a column more or another modulus is refused, and so is everything at a level
  its cost does not meet. The cost that decides is the lower of the two, an infinite one is not
  counted, with both infinite the Euclidean cost decides, and a cost that failed fails,
- an instance that no costed instance covers is refused, and the rule at a modulus without costed
  instances finds no choices and points to `docs/parameters.md`,
- every check reads the instances of its matrices: on a list of exactly a check's instances it
  passes, and without one of them, or with one a column, a bound or a row short of covering it,
  it fails, naming the matrix (`check_iteration` and `split_keeps_level` for **A**, **B** and
  **D**, `check_commitment` for **A** and **B**, at the schedules of the benchmarked choices),
- the heights of **B** and **D** that the rules try run from the least that the level admits at
  one column to the least that it admits at 2<sup>22</sup> columns,
- the instances that the checks read for the benchmarked choices are those of the probe in the
  test, and a costed instance at their level covers each.

To write the list and its Rust file again from the saved outputs, without Sage:

```sh
python3 hachi/tools/sis_costed.py --jsonl hachi/tools/sis_costed.jsonl --rust hachi/src/security/sis_costed.rs
```

The loop that chose the instances to cost is an ignored unit test, `security::oracle`
(`src/security/oracle.rs`). It runs the three rules for every parameter set of
`docs/parameters.md` with an oracle in place of the list, which answers from the instances costed
so far, and prints the instances that remain to cost as PROBE lines. It needs the rules on its own
thread, so it runs without the feature `parallel`:

```sh
HACHI_COSTED=hachi/tools/sis_costed.jsonl HACHI_PROBE=probe.txt \
    cargo test -p kafes-hachi --no-default-features --features greyhound --lib -- \
    --ignored security::oracle --nocapture
```

`HACHI_THREADS` sets how many sets run at once and `HACHI_SETS` a substring of the names of the
sets to run. On the final list it reports five sets not settled (`docs/parameters.md`), whose 15
PROBE lines are of 8 to 130 million columns, and 252 PROBE lines of heights, instances of **B**
and **D** at 2<sup>22</sup> columns that both runs refuse. Costing the 15 and running the loop
again would settle the five sets.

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
