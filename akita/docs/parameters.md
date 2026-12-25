# kafes-akita: Parameters

Part of the documentation of kafes-akita, whose
[README](https://github.com/etairi/kafes/blob/main/akita/README.md) gives the overview.

kafes-akita has one security level in this version, 100 bits (`Security::bits100()`).
`Schedule::preset(variables, level)` gives the schedule of a polynomial of 2<sup>*v*</sup>
evaluations for *v* in `PRESET_VARS` = 16, 20, 22 and 24, one of four schedules whose Module-SIS
instances the Lattice Estimator costs at the level. **No other schedule carries a security
claim**: the crate has no rule that derives a schedule for another size or checks one, and
`Schedule::check` checks only that the crate can run a schedule and that it lies in the paper's
analysed family. The schedules of the examples and the tests are chosen for speed. The level of
128 bits needs a field larger than *E* = 𝔽<sub>*q*<sup>4</sup></sub> (below) and comes in a later
release.

## The presets

| *v* | folds | commitment | proof | least margin | ε<sub>int</sub> | (*Q*<sub>max</sub> + 1)ε<sub>int</sub> | honest queries |
|---|---|---|---|---|---|---|---|
| 16 | 3 | 128 B | 71,987 B | 1.91 bits, **A**<sub>term</sub> | 2<sup>−116.62</sup> | 2<sup>−101.62</sup> | 355 |
| 20 | 4 | 128 B | 75,300 B | 1.91 bits, **A**<sub>term</sub> | 2<sup>−116.40</sup> | 2<sup>−101.40</sup> | 454 |
| 22 | 5 | 128 B | 78,020 B | 1.91 bits, **A**<sub>term</sub> | 2<sup>−115.32</sup> | 2<sup>−100.32</sup> | 533 |
| 24 | 5 | 128 B | 78,916 B | 0.45 bits, **A** of fold 2 | 2<sup>−115.08</sup> | 2<sup>−100.08</sup> | 558 |

The least margin is the least cost of the preset's Module-SIS instances less 100 bits, over the
instances that the estimator costs (the maps of 32 rows below are the exception, and **B** and
**D** of the roots, of 256 rows and bound 7, rest on a Euclidean bound where the estimator
overflows, below). The knowledge
error ε<sub>int</sub> and the Fiat-Shamir error for *Q*<sub>max</sub> = 2<sup>15</sup> queries
(`QUERY_BUDGET`) are the paper's Eqs. (194) and (195), as below, and the honest queries those of
an honest prover that tries every nonce. The test `the_presets_have_the_documented_sizes` pins the
proof sizes and the whole bits of both errors.

**The roots of 2<sup>22</sup> and 2<sup>24</sup> are the reference implementation's** (version
0.2.0 of this crate). They commit to four digits of base 2<sup>8</sup> in the ring of degree
*d*<sub>A</sub> = 2048 with **A** of rank 1, as the rows of the reference's planner for this field
at these sizes do (its commit c0cb822f, `gen_schedule_artifacts`), with its blocks, its range
*b*<sup>⋆</sup> = 8, its packing in the subring of degree 64 and its **B** and **D** of rank 1 at
degree 256, **B** in 8 slices. 0.1.0's roots there took 8 digits of base 16 in degree 512 with
**A** of rank 3: a commitment at 2<sup>22</sup> took six times the pointwise products of these, and
the verifier evaluated a matrix **A** six times as large at α. The folds after the root are those
of the smallest proof (below), which at 2<sup>22</sup> are 0.1.0's, but at 2<sup>24</sup>, whose
first fold after the root is the reference's too (degree 512, rank 2, its blocks, **B** and **D**
at degree 256, **B** in 2 slices), as large a proof as 0.1.0's fold there, with half its products
and a quarter of its matrix **A**. The presets of 2<sup>16</sup> and 2<sup>20</sup> are 0.1.0's:
with the reference's roots there (its blocks of 4 and 16 elements, then the smallest proof, proofs of
74,516 and 77,908 B), a run on one thread of the EPYC Milan found commitments, proofs and
verifications slower than with 0.1.0's presets (`docs/performance.md`). Four digits of degree 2048
take 44 levels of butterflies per coefficient against 36 and 27 for 0.1.0's roots of degree 512
(four digits of base 2<sup>8</sup> and three of base 2<sup>11</sup>), the transforms of
kafes-math take most of a commitment, and the successor witness of the reference's root is
2<sup>19</sup> and 2<sup>21</sup> entries against 0.1.0's 2<sup>18</sup> and 2<sup>20</sup>.

Each fold opens the commitment to the vector of 2<sup>ℓ</sup> entries before it and leaves a
successor witness of 2<sup>μ′</sup> entries. Every carried base equals the fold's range
*b*<sup>⋆</sup> (*b*<sub>1</sub> = *b*<sub>*z*</sub> = the quotient base = *b*<sup>⋆</sup>), the
outer commitment has one slice (*S*<sub>B</sub> = 1) but at the roots of 2<sup>22</sup> and
2<sup>24</sup> (8) and the next fold of 2<sup>24</sup> (2), and every fold and the terminal have
*N*<sub>try</sub> = 32 nonces. The opening method is the paper's Eq. (127): packing at levels 0 and
1, with challenges in the subring of degree *d*<sub>car</sub>, and the evaluation trace after them.

| *v* | base *b* | fold | ℓ → μ′ | *d*<sub>A</sub> | opening | family | *n*<sub>A</sub> | *M* | *B* | *b*<sup>⋆</sup> | δ<sub>f</sub> | *d*<sub>B</sub>, *n*<sub>B</sub> | *d*<sub>D</sub>, *n*<sub>D</sub> | compressed |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 16 | 2<sup>8</sup> | 0 | 16 → 18 | 512 | packing, *d*<sub>car</sub> = 128 | `D128` | 2 | 16 | 8 | 16 | 4 | 128, 1 | 128, 1 | yes |
| | | 1 | 18 → 18 | 256 | packing, *d*<sub>car</sub> = 64 | `D64` | 4 | 128 | 8 | 16 | 3 | 128, 1 | 128, 1 | yes |
| | | 2 | 18 → 17 | 128 | trace | `D128` | 6 | 256 | 8 | 64 | 2 | 128, 2 | 128, 2 | no |
| 20 | 2<sup>11</sup> | 0 | 20 → 20 | 512 | packing, *d*<sub>car</sub> = 64 | `D64` | 3 | 64 | 32 | 16 | 5 | 128, 2 | 128, 1 | yes |
| | | 1 | 20 → 19 | 256 | packing, *d*<sub>car</sub> = 64 | `D64` | 4 | 256 | 16 | 8 | 4 | 128, 1 | 128, 1 | yes |
| | | 2 | 19 → 18 | 64 | trace | `D64` | 13 | 512 | 16 | 16 | 3 | 64, 4 | 64, 2 | yes |
| | | 3 | 18 → 17 | 128 | trace | `D128` | 6 | 256 | 8 | 64 | 2 | 128, 2 | 128, 2 | no |
| 22 | 2<sup>8</sup> | 0 | 22 → 22 | 2048 | packing, *d*<sub>car</sub> = 64 | `D64` | 1 | 32 | 64 | 8 | 6 | 256, 1, *S*<sub>B</sub> = 8 | 256, 1 | yes |
| | | 1 | 22 → 20 | 256 | packing, *d*<sub>car</sub> = 64 | `D64` | 4 | 512 | 32 | 8 | 4 | 128, 1 | 128, 1 | yes |
| | | 2 | 20 → 19 | 64 | trace | `D64` | 13 | 1024 | 16 | 8 | 4 | 64, 2 | 64, 2 | yes |
| | | 3 | 19 → 18 | 64 | trace | `D64` | 13 | 512 | 16 | 16 | 3 | 64, 4 | 64, 2 | yes |
| | | 4 | 18 → 17 | 128 | trace | `D128` | 6 | 256 | 8 | 64 | 2 | 128, 2 | 128, 2 | no |
| 24 | 2<sup>8</sup> | 0 | 24 → 23 | 2048 | packing, *d*<sub>car</sub> = 64 | `D64` | 1 | 64 | 128 | 8 | 6 | 256, 1, *S*<sub>B</sub> = 8 | 256, 1 | yes |
| | | 1 | 23 → 21 | 512 | packing, *d*<sub>car</sub> = 64 | `D64` | 2 | 256 | 64 | 8 | 4 | 256, 1, *S*<sub>B</sub> = 2 | 256, 1 | yes |
| | | 2 | 21 → 19 | 128 | trace | `D128` | 6 | 512 | 32 | 16 | 3 | 128, 2 | 128, 1 | yes |
| | | 3 | 19 → 18 | 256 | trace | `D256` | 3 | 128 | 16 | 16 | 3 | 128, 1 | 128, 1 | yes |
| | | 4 | 18 → 17 | 128 | trace | `D128` | 6 | 256 | 8 | 64 | 2 | 128, 2 | 128, 2 | no |

The terminal is the same for every preset: the last witness of 2<sup>17</sup> entries in *B* = 8
blocks of *M* = 256 elements of degree *d*<sub>A</sub> = 64, **A**<sub>term</sub> of rank 14,
challenges from `D64` and the bound β = 8032 on the response.

**Where the bytes go.** The terminal takes 59,936 B, 76 to 83% of the proof: the inner state that
the last fold sends, *B n*<sub>A</sub>*d*<sub>A</sub> = 7168 residues (28,672 B), the response, *M
d*<sub>A</sub> = 16,384 coefficients of 14 bits (28,672 B), its 8 · 64 partials (2048 B) and its
tensor reduction. The other folds take 2.4 to 3.7 KB each, mostly their sum-check rounds, and the
last one 6352 B, with its range check of three stages and its payloads sent as they are. In the
search's space no fold takes a witness of 2<sup>17</sup> entries to a smaller one: the inner
images of the blocks, *B n*<sub>A</sub>*d*<sub>A</sub>δ<sub>open</sub> digits, grow with *B* as the
response, *M*δ<sub>f</sub>*d*<sub>A</sub> digits, shrinks, and **A** needs several hundred rows at
100 bits, so every preset reaches the terminal at 2<sup>17</sup> entries. A last block sent as a
digest (the paper's Eq. (131)) or a prefix code for the response (App. L.2), which this version
does not have, would shorten the terminal.

## What the level asks

The module documentation of `security` states it with the equations. In short, the paper's
security conditions (S1) to (S3) of its Definition 9.2, with kafes' cost model for (S1):

**(S1) Module-SIS.** Every instance of the schedule's inventory costs at least 2<sup>100</sup>. A
matrix of *n* by *m* over *R*<sub>*q*,*d*</sub> is an instance of *nd* rows and *md* columns over
ℤ<sub>*q*</sub>:

| matrix | rows | columns | bound | source |
|---|---|---|---|---|
| **A** of fold *h* | *n*<sub>A</sub>*d*<sub>A</sub> | *m*<sub>A</sub>*d*<sub>A</sub> | 4ω(*b*<sup>⋆</sup> − 1)(*b*<sub>*z*</sub><sup>δ<sub>f</sub></sup> − 1)/(*b*<sub>*z*</sub> − 1) | Eq. (50) with κ̄<sub>1</sub> = 2ω (after Corollary 10.35) and Δ<sup>cert</sup><sub>f</sub> of Eq. (78) |
| **B** of fold *h* | *n*<sub>B</sub>*d*<sub>B</sub> | *m*<sub>B</sub>*d*<sub>B</sub>, one slice | *b*<sup>⋆</sup> − 1 | Eq. (49), Table 3 |
| **D** of fold *h* | *n*<sub>D</sub>*d*<sub>D</sub> | *m*<sub>D</sub>*d*<sub>D</sub> | *b*<sup>⋆</sup> − 1 | Table 3 |
| **F**<sub>1</sub>, **H**<sub>1</sub> at a compressed fold | 64 | ⌈32*s*<sub>0</sub>/64⌉ · 64 | 1 | Table 3, Lemma 4.3, Remark 6.2 |
| **F**<sub>2</sub>, **H**<sub>2</sub> at a compressed fold | 32 | 2048 | 1 | the same |
| **A**<sub>term</sub> | *n*<sub>A,term</sub>*d*<sub>A,term</sub> | *M*<sub>term</sub>*d*<sub>A,term</sub> | 8ωβ | Eq. (181) |

Here ω is the ℓ<sub>1</sub> norm of the fold's challenges (the subring family's under packing, as ι
keeps the coefficients, Lemma 4.2), *m*<sub>A</sub> = *M*δ<sub>com</sub> the columns of **A**
(δ<sub>com</sub> = ⌈log<sub>*b*</sub> *q*⌉ at the root, 1 after it), and *s*<sub>0</sub> the
residues of the image that a chain compresses. With one claim and no setup offloading every
comparison class of the paper's Eq. (166) holds one occurrence, so the bounds are the diagonal
ones.

**(S3) Knowledge error.** The paper's Fiat-Shamir error (*Q*<sub>max</sub> +
1)ε<sub>int</sub> of Eq. (195) is at most 2<sup>−100</sup> for *Q*<sub>max</sub> =
2<sup>15</sup>, with ε<sub>int</sub> the sum of Eq. (194) for one claim: at each fold the fold
challenges *B*/\|*C*\| (Eq. (188)) and (2*d*<sub>max</sub> + *s*<sub>rel</sub> + μ′ + βμ′ +
Σ<sub>*s*</sub> μ′(*a*<sub>*s*</sub> + 1) + Σ<sub>*s*</sub> (*m*<sub>*s*</sub> − 1) + 1 + β +
3μ′)/\|*E*\| (Eq. (189)), the tensor reduction of each fold of the trace and of the terminal,
(2ℓ − 2)/\|*E*\| (Eq. (191) with Theorem 5.1), and the terminal's fold challenges (Eq. (183)).
2*d*<sub>max</sub> is the arity of the quotient lift for the largest ring row, β = 1 at a
compressed fold, *a*<sub>*s*</sub> the arities of the range tree and *m*<sub>*s*</sub> the values
between its stages. `Schedule::knowledge_error_bits` and `Schedule::fiat_shamir_bits` compute them
exactly for any schedule. The terms over \|*E*\| dominate: at *v* = 24 they are 7535/*q*<sup>4</sup> ≈
2<sup>−115.12</sup>, the fold challenges 2<sup>−120.33</sup> together. The largest single term is
the root's quotient lift, 2*d*<sub>max</sub> = 4096 for its rows of degree 2048. These sums fix how large
*Q*<sub>max</sub> can be, as the paper's ceiling (its Eq. (215)) says for a field of about
2<sup>128</sup> elements: (*Q*<sub>max</sub> + 1)ε<sub>int</sub> ≤ 2<sup>−100</sup> holds up to
*Q*<sub>max</sub> = 2<sup>15</sup> for every preset and not at 2<sup>16</sup> for *v* = 22 and
24, whose errors would be 2<sup>−99.32</sup> and 2<sup>−99.08</sup>. **The level's knowledge error therefore covers adversaries of at most
2<sup>15</sup> queries to the random oracle.** For more queries the bound grows linearly, so that,
for example, 2<sup>40</sup> queries leave 2<sup>−75.08</sup> at *v* = 24. A larger budget needs a
larger field (*k* = 8 over this *q*, outside the paper's *k* ∈ {1, 2, 4}).

**(S2) Honest queries.** An honest prover queries the random oracle at most *Q*<sub>max</sub>
times, every nonce tried: 355 to 558 times for the presets (`Plan::honest_queries`, which a test
checks against the challenges that the transcript draws in proofs of the test schedules).

**Completeness** is not part of the level, but the presets are chosen so that an honest prover
fails with negligible probability for any polynomial: the digits δ<sub>f</sub> of each response and
the terminal's β are the least whose windows hold every coefficient but with probability at most
2<sup>−5</sup> for one nonce, by Hoeffding's inequality for the sum of the signed terms of a
coefficient with every source at its largest absolute value (*b*/2 at the root,
*b*<sup>⋆</sup>/2 of the previous fold under packing and *b*<sup>⋆</sup> under the trace) and a
union bound over the coefficients. With 32 independent nonces a fold then fails with probability
at most 2<sup>−160</sup>. This is arithmetic of `tools/presets.py`, which the crate does not
check: the prover simply reports an error if no nonce succeeds.

## The costs

The costs are the Lattice Estimator's (github.com/malb/lattice-estimator, commit
`6876cd014402e136663b93143283fae37c455ff7`), as the script `tools/lgsa_actual.py` takes them: its
lattice attack on SIS in the infinity norm (`SIS.lattice.cost_zeta` with no ignored columns)
under the core-SVP model ADPS16 in its classical mode, 2<sup>0.292β</sup> for the block size β,
the least over a grid of numbers of columns (from *rows* + 2 by factors of 1.2, up to the
matrix's own width under LGSA and up to 16 times the rows under GSA, where its least lies), and the
lesser of the two basis shapes. The paper prices its instances against quantum attacks,
2<sup>0.265β</sup> under LGSA at 128 bits (its App. G).

```sh
cargo test -p kafes-akita --lib probe -- --ignored --nocapture | grep '^PROBE' > probe.txt
PATH=<sage>/bin:$PATH python lgsa_actual.py <lattice-estimator> probe.txt --jobs 6
```

`tools/probe.txt` holds the 107 instances of the four presets (`PROBE <preset> <level> <matrix>
<rows> <bound> <columns> <q>`), and `tools/sis_instances.jsonl` the script's output, 36 distinct
instances with their uses, after a first line that records the estimator's commit and the
command. The least costs are 101.91 bits for **A**<sub>term</sub> (896 rows, bound 3,277,056,
16,384 columns, the same in every preset) and 100.45 bits for **A** of the third fold at
2<sup>24</sup> (768 rows, bound 507,780, 65,536 columns), both under LGSA, instances of 0.1.0's
presets that these keep. The new roots' **A** (2048 rows, bound 53,477,172, 262,144 and 524,288
columns) costs 226.88 bits. LGSA is the lesser shape for every instance, by 0.29 bits for the
root's **A** at 2<sup>20</sup> and by more elsewhere. The test `the_presets_are_the_costed_instances` recomputes every preset's instances and
compares them, with their uses, with that file, so that a change to a preset or to a bound fails
until it is costed again, and checks that every costed instance reaches 100 bits under both
shapes.

**Where the estimator overflows.** **B** and **D** of the roots of 2<sup>22</sup> and
2<sup>24</sup> and of the next fold of 2<sup>24</sup> (rank one at degree 256, bound 7, 180,224 and
360,448 columns) cost 536.40 bits in the script's output, its least at 4770 columns under LGSA. At the
wider widths of both grids the estimator's infinity-norm call returns an infinite cost or raises
`OverflowError` (`tools/sis_small.py` makes the script's calls at every width and records each,
`tools/sis_overflow.jsonl`), so the script's least covers only the narrower widths. For these
two instances the costs rest instead on a lower bound: a nonzero kernel vector of infinity norm
at most β in at most *m* columns has Euclidean norm at most β√*m*, so the estimator's cost of SIS
in the Euclidean norm at the bound β√*m*, with *m* the matrix's width, is at most the instance's.
`tools/sis_euclid.py` takes it (`SIS.lattice.cost_euclidean`, ADPS16 classical) at every width of
the script's grid and at the estimator's own optimal width, the least of which is 189.51 and
168.48 bits (at the bounds 2971.7 and 4202.61, block sizes 649 and 577), in
`tools/sis_euclid.jsonl`. The test `the_instances_that_overflow_have_a_euclidean_bound` checks
that the instances with a call that overflows are exactly those of that file, that each is a
preset's instance and that each bound reaches 100 bits.

**The maps of 32 rows.** The second compression maps **F**<sub>2</sub> and **H**<sub>2</sub>
(rank one at degree 32, 2048 columns, bound 1, the shapes of the paper's Table 10 that give
128-byte payloads) are the one instance that the script cannot cost: its grids start at 34
columns, where the estimator raises (`ValueError` at 34 columns and `TypeError` at 40), and the
script counts a call that raises as a cost of −∞. `tools/sis_small.py` makes the same calls at the
same widths with each exception recorded (`tools/sis_small.jsonl`): at the other 38 widths of the
two grids the costs are at least 393.14 bits under GSA and 168.78 bits under LGSA (at 2048
columns, β = 578), the paper's 153.17 quantum bits at β = 578 for this map. A test checks that
file. **This instance's cost rests on those calls, not on the script's verdict.** At the two
widths where the estimator raises, no solution exists, by a union bound: a nonzero vector of
{−1, 0, 1}<sup>*m*</sup> has a coefficient ±1, a unit modulo *q*, so a uniform matrix of 32 rows
maps it to a uniform element of ℤ<sub>*q*</sub><sup>32</sup>, and some such vector is in the
kernel with probability at most (3<sup>*m*</sup> − 1)/*q*<sup>32</sup>, below 2<sup>−960</sup>
for *m* ≤ 40. For any choice of at most 40 of the 2048 columns, the vectors of at most 40 nonzero
coefficients ±1 number about 2<sup>320.3</sup>, so the probability is below 2<sup>−703</sup>. A
payload of 32 residues is the image of a 32-row map, so 128-byte commitments always meet it.

## How the presets were chosen

`tools/presets.py` searches the schedules of each size by dynamic programming over the levels:
for every level the ring degrees, the opening method's subring, *b*<sup>⋆</sup>, the blocks,
compression and the slices of **B**, the least digits δ<sub>f</sub> for completeness, and the least
ranks whose instances reach 100 bits under a model of the estimator's costs, and for the terminal
its degree, blocks and bound. It keeps the schedule with the smallest proof. The model
interpolates single-width calls of the estimator (`tools/cal.py`, `tools/cal_a.jsonl` for the
matrices **A** and `tools/cal_small.jsonl` for **B** and **D**) and takes the larger of its own
least rank and the one of `tools/rank.py` (`tools/ranks.jsonl`) where that exists. Then
`tools/lgsa_actual.py` costed the instances of the four schedules found, and every one but the
maps of 32 rows reached the level. `python3 tools/presets.py --json FILE` writes 0.1.0's four
presets, which the test `explore` prints from FILE (`AKITA_CANDIDATES=FILE cargo test -p
kafes-akita --lib explore -- --ignored --nocapture`).

**0.2.0.** The search weighs no time, and 0.1.0's roots of 2<sup>22</sup> and 2<sup>24</sup>,
which minimize the proof, cost the commitment and the verifier the most (`docs/performance.md`).
`python3 tools/presets.py --reference-roots --json FILE` writes 0.2.0's presets: at the sizes of
`REFERENCE_ROOT_SIZES`, 2<sup>22</sup> and 2<sup>24</sup>, the root is the reference's
(`reference_root`, the shapes of the first section, with the least digits of the completeness
below and the least ranks of the model), and the folds after it are the search's smallest proof
from its successor witness (`search_reference_root`), and at the other sizes the presets are
0.1.0's search. The crate's instances of these presets are the script's model's (the output of
`probe` equals the model's list), and `tools/lgsa_actual.py` costed all of them again: every one
but the maps of 32 rows reached the level, **B** and **D** of the new roots by the Euclidean bound
above. The reference's own folds after its root were tried too, as far as this crate can run them
(power-of-two witnesses, its degrees, subrings, blocks and ranges with the model's least ranks,
then the search): with its first fold the proofs come to 78,820, 78,692 and 78,804 B at
2<sup>16</sup>, 2<sup>20</sup> and 2<sup>22</sup>, where the successor of 2<sup>21</sup> instead of
2<sup>20</sup> doubles the next fold's witness at the two larger sizes, and the same 78,916 B at
2<sup>24</sup>, with successors no larger, and with its second fold too, 96,148 to 101,475 B. The
script keeps the reference's first fold where its proof and its successor witnesses are no larger
than the search's, at 2<sup>24</sup> only (`REFERENCE_FIRST_FOLDS`). The reference's roots at
2<sup>16</sup> and 2<sup>20</sup> (proofs of 74,516 and 77,908 B with the search's folds) were
costed and measured and are not kept (the first section).

The attempts on the way to 0.1.0's presets, in order:

- The reference's decoded schedule for 2<sup>30</sup> evaluations (the paper's reference
  implementation, with the ranks of its 128-bit quantum policy and its six folds), scaled to each
  size with power-of-two blocks and the presets' completeness, gives proofs of 110,037, 110,149,
  110,757 and 110,869 B at 2<sup>16</sup>, 2<sup>20</sup>, 2<sup>22</sup> and 2<sup>24</sup> by the
  same model (`reference_scaled` in `tools/presets.py`), with its root's **A** at 2048 rows about
  224 bits by the model at 2<sup>24</sup>. Its instances were not costed by the script.
- A first search took **B** and **D** of rank one, 64 or 128 rows, as secure. The single-width calls
  showed otherwise: at 64 rows, bound 15 and 2<sup>18</sup> columns LGSA costs 26.6 bits, and at 128
  rows, bound 63 and 2<sup>14</sup> columns 76.8 bits (`tools/cal_small.jsonl`). The ranks of **B**
  and **D** come from the model since.
- A search asking 104 bits of the model gave schedules of 72,595, 75,300, 78,020 and 78,916 B, and
  the script costed their 38 distinct instances: all but the maps of 32 rows reached the level, the
  least by 0.45 bits.
- Asking 100.5 bits gave a schedule of 71,987 B at 2<sup>16</sup>, the others of the same sizes,
  two of them new. The script put one instance of those below the level: the root's **A** of a
  2<sup>20</sup> schedule at degree 512 and rank 2 (1024 rows, bound 8,126,340, 131,072 columns),
  95.19 bits under LGSA where the model gave more than 100.5 (`tools/rejected.jsonl`, which the
  search now skips). The search then gave the presets, whose 2<sup>20</sup> schedule is the one of
  the first search.
