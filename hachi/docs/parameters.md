# Parameters and security levels

kafes-hachi has two security levels: 128 bits (`Security::bits128()`, the default) and 100 bits
(`Security::bits100()`). Choices with a level (`HachiChoices::security`) keep every schedule to
it. Three rules pick the choices whose proof is the smallest at a level: `HachiChoices::derive`
without a tail, `GreyhoundTail::derive` with the Greyhound tail (the choices and the tail
together), and `HachiChoices::derive_hiding` with masks. The test choices `HachiChoices::toy` and
`HachiChoices::toy_hiding` have no level.

## What a level asks

A level of λ bits asks two things of every iteration of every schedule, and two more of masks.

**Module-SIS.** Binding rests on Module-SIS in the infinity norm (paper, Definition 1) for the
matrices of each iteration. A matrix of height *n* over *R*<sub>*q*</sub> of degree *d* is an
instance with *N* = *nd* rows of ℤ<sub>*q*</sub>. The digits are balanced, so two of them differ by at
most *b* − 1.

| matrix | rows | bound | why |
|---|---|---|---|
| **A** | *n*<sub>A</sub>*d* | 8ω*Z* | Lemma 8 extracts *c̄*<sub>*j*</sub>**s**<sub>*j*</sub> = **z**<sup>(*j*)</sup> − **z**<sup>(0)</sup> with ‖*c̄*<sub>*j*</sub>**s**<sub>*j*</sub>‖<sub>∞</sub> ≤ 2*Z* and ‖*c̄*<sub>*j*</sub>‖<sub>1</sub> ≤ 2ω, and Lemma 7 turns two such openings into a solution of norm at most 2 · 2ω · 2*Z* |
| **B** | *n*<sub>B</sub>*d* | *b* − 1 | two transcripts with different range-checked **t̂** (Lemma 8 states 2*b*) |
| **D** | *n*<sub>D</sub>*d* | *b* − 1 | the same for **ŵ** |
| **A**, without iterations | *n*<sub>A</sub>*d* | 2β<sub>*s*</sub> | binding of the commitment, whose witness is sent in the clear |

Here *Z* is the largest absolute value that τ balanced digits of base *b* represent, with τ the
digits of **ẑ**.

**Knowledge error.** The knowledge error of an opening is at most 2<sup>−λ</sup>. It is the sum
of the errors of its rounds (the paper's Lemma 4), in a field 𝔽<sub>*q*<sup>*K*</sup></sub> of
*q*<sup>*K*</sup> elements, and each iteration has its own *r*, *L* and *n*′:

| round | knowledge error | source |
|---|---|---|
| the fold over 2<sup>*r*</sup> chunks | 2<sup>*r*</sup>/\|𝒞\|, with \|𝒞\| = *D*(*d*, ω) | Lemma 8 and the bound below |
| (α, τ<sub>0</sub>, τ<sub>1</sub>) | (2*d* − 1 + *L* + ⌈log<sub>2</sub> *n*′⌉)/*q*<sup>*K*</sup> | Lemma 9, and Schwartz-Zippel for the two zero checks |
| each round of the two sumchecks | (*b* + 3)/*q*<sup>*K*</sup> | degree *b* + 1 for the range and 2 for the linear sumcheck |
| the batching of a polynomial over ℤ<sub>*q*</sub> | κ/*q*<sup>*K*</sup>, then 2/*q*<sup>*K*</sup> per round | the batching sumcheck of `partials` |
| with masks: the masked fold, up to *a* attempts | *a* · 2<sup>*r*</sup>/\|𝒞\|, with *a* = `Hiding::attempts` | each attempt draws new masks and new challenges, and a cheating prover may use all of them |
| with masks: the coin *x*<sup>\*</sup> of the first step | 2/*q*<sup>*K*</sup> | a wrong value leaves a non-zero polynomial of degree 1 in *x*<sup>\*</sup>, uniform in 𝔽<sub>*q*<sup>*K*</sup></sub> ∖ {0}: 1/(*q*<sup>*K*</sup> − 1) ≤ 2/*q*<sup>*K*</sup> |

*D*(*d*, ω) is the number of vectors of ℤ<sup>*d*</sup> with ℓ<sub>1</sub> norm at most ω, from
which the challenges are drawn uniformly (`kafes_sampling::l1ball::count`). The fold is
coordinate-wise 2-special sound over 2<sup>*r*</sup> coordinates. Fenzi, Moghaddas and Nguyen
(Cryptology ePrint Archive 2023/846, Section 7) give the knowledge error μℓ(*k* − 1)/|*S*| for μ
rounds that are ℓ-coordinate-wise *k*-special sound. The Hachi paper's Lemma 4, which cites it,
prints |*S*<sub>*i*</sub>|<sup>ℓ<sub>*i*</sub></sup> in the denominator.

`security::check_schedule` adds these terms over the schedule of an opening, exactly, in
integers, and `security::knowledge_error_bits` gives the sum. Each term is then at most
2<sup>−λ</sup> too, which the choices are checked against first, as a quick necessary condition:
with *L* ≤ 64 and ⌈log<sub>2</sub> *n*′⌉ ≤ 6, (2*d* + 69) · 2<sup>λ</sup> ≤ *q*<sup>*K*</sup> and
(*b* + 3) · 2<sup>λ</sup> ≤ *q*<sup>*K*</sup>, and the split rule takes only folds with
*a* · 2<sup>*r*</sup> · 2<sup>λ</sup> ≤ |𝒞| (*a* = 1 for a fold without masks).
The difference of two challenges must be invertible (Lemma 3): ‖*c̄*‖<sub>∞</sub> ≤ 2ω <
(*q*/2)<sup>1/2</sup>, that is 8ω<sup>2</sup> < *q*.

Fiat-Shamir multiplies the knowledge error by the number of queries to the random oracle (Fenzi,
Moghaddas and Nguyen, Section 8). The levels do not count it, as kafes-greyhound's do not.

## The field

The ring switching alone loses (2*d* − 1)/*q*<sup>*K*</sup> in one round, so the field bounds
the level whatever the other choices. The necessary condition (2*d* + 69) · 2<sup>λ</sup> ≤
*q*<sup>*K*</sup> on one iteration gives these least log<sub>2</sub> *q*. An opening has several
iterations and their sumcheck rounds, which together add a few bits more (the sets below):

| level | *K* | *d* = 64 | *d* = 256 | *d* = 1024 | *d* = 2048 |
|---|---|---|---|---|---|
| 128 bits | 2 | 67.81 | 68.59 | 69.52 | 70.01 |
| 128 bits | 4 | 33.91 | 34.30 | 34.76 | 35.01 |
| 128 bits | 8 | 16.95 | 17.15 | 17.38 | 17.50 |
| 100 bits | 2 | 53.81 | 54.59 | 55.52 | 56.01 |
| 100 bits | 4 | 26.91 | 27.30 | 27.76 | 28.01 |
| 100 bits | 8 | 13.45 | 13.65 | 13.88 | 14.00 |

So 128 bits need *K* = 8 at a 32-bit modulus, or *K* = 4 from 35 bits, and never *K* = 2
(the moduli are below 2<sup>63</sup>). With the sum over a whole opening, the rule finds 128-bit choices
over 𝔽<sub>*q*<sup>4</sup></sub> at *q* = 2<sup>35</sup> − 451, with knowledge errors of 2<sup>−128.0</sup> to
2<sup>−128.3</sup> at 16 to 24 variables, and none at 2<sup>34</sup> − 131 or 2<sup>33</sup> − 355. 𝔽<sub>*q*<sup>4</sup></sub> with *q* ≈ 2<sup>32</sup>, the paper's
field, reaches 100 bits and not 128: it has 2<sup>128</sup> elements, and the ring switching alone
loses about 2<sup>−117</sup> at *d* = 1024.

## Module-SIS: the costed instances

A level admits a Module-SIS instance only if a costed instance covers it
(`Security::sis_secure`): an instance that the Lattice Estimator (Albrecht, Player and Scott,
Journal of Mathematical Cryptology 9(3), 2015, github.com/malb/lattice-estimator, at commit
6876cd0) costed at the same modulus, with at most the instance's rows, at least its bound and at
least its columns, and whose cost meets the level. Each direction is a reduction: a solution for
more rows solves fewer rows, a solution in fewer columns extends to more by zeros, and a solution
within a smaller bound is within a larger one. Every other instance is refused: there is no table
and no model to fall back on at run time. Each instance has its matrix's rows and columns over
ℤ<sub>*q*</sub>: *nd* rows and *wd* columns for a matrix of *n* × *w* ring elements, and for **A**
with masks also the ν + *n*<sub>A</sub> columns of **A**′ = [**A**′<sub>1</sub> | **I**], which a
weak opening binds with **A**.

[`tools/lgsa_actual.py`](../tools/lgsa_actual.py) costs an instance of *N* rows, a bound and *m*
columns:

- the attack is the estimator's lattice attack on SIS in the infinity norm,
  `SIS.lattice.cost_zeta` with no ignored columns, which sizes BKZ, sieves for short vectors and
  counts the probability that one has every coordinate within the bound,
- the cost model is core-SVP, 2<sup>0.292β</sup> for the block size β (the estimator's
  `RC.ADPS16` in its classical mode), the model of kafes-greyhound's levels,
- the number of columns *m*′ that the attack uses runs over a geometric grid of ratio 1.2 from
  *N* + 2, with the instance's own: under the estimator's default model of a reduced basis, the
  geometric series assumption (GSA), up to min(*m*, 16*N*), and under its second model, the LGSA
  (`red_shape_model="lgsa"`), for the L-shaped profile of reduced q-ary bases, up to *m*. Each
  model gives the least cost over its grid,
- the instance meets a level of λ bits when the lower of the two costs is at least λ. Under the
  GSA a wider attack costs more, so the least lies at a few times *N* columns. Under the LGSA a
  wider attack can cost less, since the unit vectors at the end of the basis stay short, and the
  least lies at or near the instance's own width.

The estimator finds 27 instances infinitely costly under both models, for a reason not
established here: 17 of the final commitments' **A**, at bounds of 4 to 32, and 10 with at most
twice as many columns as rows. For those, [`tools/sis_euclidean.py`](../tools/sis_euclidean.py)
costs Euclidean SIS with the same rows, modulus and columns at the bound times *m*<sup>1/2</sup>:
a solution whose coordinates are within the bound has at most that Euclidean norm, so an attack
on the instance is one on the Euclidean problem, whose cost is a lower estimate of the instance's.
It is the estimator's `SIS.lattice` with its default norm (2) under the same cost model. The 17
cost 762.70 to 1,631.99 bits, and the 10 are infinite there too, so they meet no level and are
refused.
An exception of the estimator or a cost that is not a number, at any *m*′, counts as a cost of
−∞, which fails every level: 208 instances, all with bounds of at least 2,708,656, and at most 256
rows where the bound is below 10<sup>9</sup>, where the attack is cheap.

[`tools/sis_costed.jsonl`](../tools/sis_costed.jsonl) lists the costed instances, 925 of them, of
which 173 meet 128 bits and 321 meet 100 bits, with both costs, the number of columns and block
size where each least lies, the Euclidean stand-in where it was needed, and the levels each meets.
`src/security/sis_costed.rs` is written from it by [`tools/sis_costed.py`](../tools/sis_costed.py),
which also checks that every cost matches an instance of `tools/sis_probe.txt`, and finds no cost
within a hundredth of a bit of a level (where the rounding of the costs could decide) and no pair
of a passing instance that covers a failing one. The rule reads, per level, the instances that no
other one meeting the level covers: 55 at 128 bits and 89 at 100 bits.

**How the instances were chosen.** A loop (`docs/testing.md`) ran the three rules for every
parameter set below with an oracle in place of the list. The oracle answers from the instances
costed so far: an instance that a costed instance meeting the level covers is admitted, one that
covers a costed instance below the level (the same modulus, at most its rows, at least its bound
and at least its columns) is refused, and any other is unknown, which an optimistic run admits
and a strict run, as the list does, refuses. Both runs refuse an unknown instance of **B** or
**D** at 2<sup>22</sup> columns, which sets the heights the rules try, so that they try the same
heights. The unknown instances that the optimistic choices rely on were costed, and the loop ran
again, until for every set both runs gave the same choices and the optimistic choices relied on
no unknown instance. The strict run is the rule with the list, so the rules find the choices of
the optimistic run, and a candidate that the rule ranks above them failed there on an instance
known to fail. That these are also the choices that every instance costed would give is not
guaranteed: it needs that admitting fewer instances never makes a candidate's proof smaller,
which the split rule does not ensure, as it takes the smallest next witness of the splits it
admits, and that the instances of heights left unknown (252 at the end) would not change the
heights tried. To rule candidates out sooner, the loop also costed instances that whole groups of
unknown instances cover, such as one with the most rows, the least bound and the fewest columns
of a group (if it fails, every instance of the group fails), and an instance wider than
2<sup>22</sup> columns first with fewer columns (if that fails, so does the instance). These
choices only ordered the work: every decision of the list rests on the costed instances. The
oracle ran 127 times in about 11.5 hours, and the loop was stopped with five sets not settled
("The parameter sets", below).

The costs are estimates under heuristic models of lattice reduction, not proofs. Each least is
over a grid of column counts, not every count, so the least over every count may lie a little
lower, and the GSA's grid stops at 16*N* columns. Core-SVP counts one call to a sieve in dimension
β and leaves out its polynomial factors and memory. With a quantum sieve the cost is
2<sup>0.265β</sup>.

[`tools/sis_grid_check.py`](../tools/sis_grid_check.py) costs again, on finer grids, the
instances where that could decide: the 36 whose cost lies less than 3 bits above the highest
level that they meet, all of them decided by the LGSA. It costs each under the LGSA with the same
call, at every count of a geometric grid of ratio 1.005 between the counts next to its least in
the grid of ratio 1.2 and at every count within 16 of the least, and for the 26 instances within
2 bits also at every count of a geometric grid of ratio 1.02 from *N* + 2 to *m*: 10,499 counts,
about 4 hours with 12 jobs ([`tools/sis_grid_check.jsonl`](../tools/sis_grid_check.jsonl)). One
least falls, by 0.29 bits: that of the instance of 2,048 rows, bound 384,829,069,632 and 1,583,616
columns modulo 2<sup>48</sup> − 59, from 129.65 bits at 486,621 columns to 129.36 at 510,091
(block size 444 to 443). It is **A** in the first iteration of the 128-bit set with masks, that
modulus, *K* = 8 and 20 variables, whose least margin is then +1.36 bits and not the +1.65 of its
table. The other 35 leasts are unchanged to a hundredth of a bit, and every instance meets the
levels that it met. The counts between those of these grids were not costed.

To cost the instances again (a day or more on one machine, most of it the LGSA at millions of
columns), with Sage's Python (`sage -python`, or the `python` of a conda-forge `sage`
environment), then write the list and check it on the finer grids:

```sh
git clone https://github.com/malb/lattice-estimator && git -C lattice-estimator checkout 6876cd0
sage -python hachi/tools/lgsa_actual.py lattice-estimator hachi/tools/sis_probe.txt --jobs 8 > costs.jsonl
python3 hachi/tools/sis_costed.py --euclidean-todo todo.txt
sage -python hachi/tools/sis_euclidean.py lattice-estimator todo.txt > hachi/tools/sis_euclidean.jsonl
python3 hachi/tools/sis_costed.py --jsonl hachi/tools/sis_costed.jsonl --rust hachi/src/security/sis_costed.rs
sage -python hachi/tools/sis_grid_check.py lattice-estimator hachi/tools/sis_costed.jsonl --jobs 12 > grid.jsonl
```

The first command prints one line per instance, the costs of `hachi/tools/sis_costs.jsonl`, and
the last the lines of `hachi/tools/sis_grid_check.jsonl`.

## Masks: Module-LWE by the Lattice Estimator

With masks (`HachiChoices::hiding`) a commitment adds **A**′**ϱ**<sub>*i*</sub> =
**A**′<sub>1</sub>**ϱ**<sub>*i*,1</sub> + **ϱ**<sub>*i*,2</sub> to every inner commitment, with
**A**′<sub>1</sub> uniform of width ν and the coefficients of **ϱ**<sub>*i*</sub> uniform in the *b*
digits {−⌊*b*/2⌋, …, ⌈*b*/2⌉ − 1}. That is a Module-LWE sample of rank ν, so the commitments hide
when Module-LWE in dimension ν*d* with that secret and error costs at least 2<sup>λ</sup>. A level asks
it, and that the masks' statistical errors are at most 2<sup>−λ</sup> (`Hiding::lambda` ≥ λ).

The least dimension comes from the Lattice Estimator through a table that
[`tools/mlwe_bounds.py`](../tools/mlwe_bounds.py) computes and `src/security/mlwe_table.rs` holds:
for each bit length *k* and base *b*, the least ν*d*, a multiple of 64, whose attacks cost at least
2<sup>λ</sup>:

- the attacks are the estimator's lattice attacks on LWE: primal uSVP, BDD and its two hybrids
  (with and without meet-in-the-middle), and the dual attack and its hybrid (`LWE.estimate`
  without Arora-GB and BKW), under the core-SVP model of the Module-SIS table (`RC.ADPS16`). An
  attack that fails or is missing counts as insecure, and a check re-costs every entry at ν*d* and
  ν*d* − 64 with all six attacks and no exception of the estimator caught (`--check`),
- the modulus is *q* = 2<sup>*k*</sup>, above every modulus of *k* bits: for the same noise a larger
  modulus only makes the attacks cheaper, so an entry holds for every modulus of *k* bits,
- the attacker has as many samples as it wants, and a module instance counts as an LWE instance of
  dimension ν*d*, as is usual in lattice parameter estimates,
- the table costs one instance. A commitment has 2<sup>*r*</sup> masks that share
  **A**′<sub>1</sub>, and a proof of hiding that reduces them to one instance by a hybrid argument
  loses a factor 2<sup>*r*</sup> in the attacker's advantage: it gives λ − *r* bits from an
  instance of λ bits. The table does not add those *r* bits.

`Security::mlwe_dimension(q, b)` takes the entry of the least tabulated bit length that holds
*q* and of the largest tabulated base up to *b*: a narrower secret only makes the attacks cheaper.
The table covers *k* from 24 to 64 in steps of 4 and the bases 3, 4, 8, 16 and 32. Its header
names the estimator's commit, and `tools/mlwe_table.jsonl` keeps the run with every cost the
search computed. To regenerate it (a few hours with eight workers), with Sage's Python
(`sage -python`, or the `python` of a conda-forge `sage` environment):

```sh
git clone https://github.com/malb/lattice-estimator
sage -python hachi/tools/mlwe_bounds.py lattice-estimator --jobs 8 \
    --rust hachi/src/security/mlwe_table.rs > mlwe_table.jsonl
sage -python hachi/tools/mlwe_bounds.py lattice-estimator --jobs 8 --check mlwe_table.jsonl
```

The least ν*d* for a modulus of at most *k* bits and digits of base *b*, at 100 bits:

| bits of *q* | *b* = 3 | *b* = 4 | *b* = 8 | *b* = 16 | *b* = 32 |
|---|---|---|---|---|---|
| 24 | 1,024 | 960 | 896 | 832 | 768 |
| 28 | 1,152 | 1,152 | 1,024 | 960 | 896 |
| 32 | 1,344 | 1,280 | 1,216 | 1,152 | 1,088 |
| 36 | 1,472 | 1,472 | 1,344 | 1,280 | 1,216 |
| 40 | 1,664 | 1,600 | 1,536 | 1,472 | 1,344 |
| 44 | 1,792 | 1,728 | 1,664 | 1,600 | 1,536 |
| 48 | 1,984 | 1,920 | 1,856 | 1,728 | 1,664 |
| 52 | 2,112 | 2,048 | 1,984 | 1,920 | 1,856 |
| 56 | 2,240 | 2,240 | 2,112 | 2,048 | 1,984 |
| 60 | 2,432 | 2,368 | 2,304 | 2,240 | 2,176 |
| 64 | 2,560 | 2,560 | 2,432 | 2,368 | 2,304 |

and at 128 bits:

| bits of *q* | *b* = 3 | *b* = 4 | *b* = 8 | *b* = 16 | *b* = 32 |
|---|---|---|---|---|---|
| 24 | 1,216 | 1,152 | 1,088 | 960 | 896 |
| 28 | 1,408 | 1,344 | 1,280 | 1,152 | 1,088 |
| 32 | 1,600 | 1,536 | 1,472 | 1,344 | 1,280 |
| 36 | 1,792 | 1,728 | 1,600 | 1,536 | 1,472 |
| 40 | 1,984 | 1,920 | 1,792 | 1,728 | 1,600 |
| 44 | 2,176 | 2,112 | 1,984 | 1,920 | 1,792 |
| 48 | 2,368 | 2,304 | 2,176 | 2,112 | 1,984 |
| 52 | 2,496 | 2,496 | 2,368 | 2,304 | 2,176 |
| 56 | 2,688 | 2,688 | 2,560 | 2,432 | 2,368 |
| 60 | 2,880 | 2,816 | 2,752 | 2,624 | 2,560 |
| 64 | 3,072 | 3,008 | 2,944 | 2,816 | 2,752 |

So a commitment with masks at 128 bits needs ν*d* ≥ 1,344 at a 32-bit modulus and base 16, for
example ν = 6 at *d* = 256, and 2,112 at a 48-bit modulus. The run has two parts, with Sage
10.9 and 10.10 and the estimator at the same commit, which gave the same costs to two decimals on
three instances (2<sup>23.65</sup>, 2<sup>75.09</sup> and 2<sup>45.55</sup>). `--check` then costed every
entry again with all six attacks and no exception of the estimator caught
(`tools/mlwe_check.jsonl`): all 110 entries hold. At the tabulated ν*d* the cheapest attack costs
0.01 to 10.1 bits more than the level, and at ν*d* − 64 it costs 0.09 to 8.9 bits less. The
cheapest attack is the dual hybrid for the bases 3 and 4, primal uSVP for 16 and 32, and either
for 8.

## The rule

`HachiChoices::derive::<K>(q, shape, security)` tries the ring degrees 64 to 2048 (with 2*K*
dividing *d*), the bases 4, 8, 16 and 32, the heights of **B** and **D** from the least that the
level admits at one column to the least that it admits at 2<sup>22</sup> columns, or 6 if none
is, since their widths come with the schedule, the challenge radii from the smallest with |𝒞| ≥
2<sup>λ</sup> (up to 24 more, and none beyond |𝒞| ≥ 2<sup>λ+64</sup>), and every height of **A**
up to 6. A taller
**A** makes the first iteration's witness larger, but its Module-SIS allows the later iterations
to fold more chunks, and so to shrink the witness faster. The rule keeps the choices whose proof
for `shape` has the fewest words, then the smaller commitment, then the smaller *d*.

For each choice the scheme picks the schedule with the smallest proof among those that keep to
the level: the split of every iteration takes only folds whose knowledge error and Module-SIS of
**A**, **B** and **D** at their widths keep to it (in 0.2.0 only **A**: the others did not depend
on the split), an iteration that fails the level ends the list of schedules, and a schedule
whose final commitment does not bind or whose knowledge error exceeds 2<sup>−λ</sup> is left out.
Other shapes use the same choices, and a size whose schedules cannot keep to the level fails.
A level admits only the costed instances, so for an input that is not one of the parameter sets
below the rules find choices only where costed instances cover a whole schedule, and otherwise fail
with an error that points here.

`GreyhoundTail::derive::<K>(q, shape, security, seed)` tries the same candidates, each with the
Greyhound tail of `GreyhoundTail::for_opening`: for the largest tables of 2<sup>16</sup>,
2<sup>18</sup>, …, 2<sup>24</sup> digits, the scheme takes the fewest iterations whose last table fits,
and the proof counts Hachi's words and the tail's commitment and proof. Greyhound's sizes come from
its rule alone (`TailParams::sizes` of kafes-greyhound), and the tail's matrices are made once, for
the choices taken. It keeps the choices and the tail of the smallest proof with the tail, then
the smaller commitment, then the smaller *d*.

`HachiChoices::derive_hiding::<K>(q, shape, security)` tries the same candidates with masks: the
least rank ν whose ν*d* reaches the table's dimension for *q* and *b*, the level's λ for the
masks, the masked height of **A** up to 6 and φ ∈ {8, 16, 32}. A larger φ makes the masks wider and
the expected attempts fewer: about *e*<sup>14/φ</sup> at both levels. It refuses polynomials over
ℤ<sub>*q*</sub>, which masks cannot hide (`pcs`, "Hiding").

## The paper's parameters

Section 5.1 of the paper sets *q* = 2<sup>32</sup> − 99, *K* = 4, *d* = 1024, *b* = 16, ω = 16,
*n*<sub>A</sub> = *n*<sub>B</sub> = *n*<sub>D</sub> = 1 and 2<sup>*r*</sup> = 1024 chunks, and
measures Module-SIS with the Lattice Estimator. Against the levels:

- the ring switching loses 2<sup>−117</sup> and the fold 2<sup>−121.8</sup> per round,
- **A** has 1024 rows and the bound 8 · 16 · 34952 ≈ 2<sup>22.09</sup>. For 2<sup>20</sup>
  coefficients it has 2<sup>15</sup> columns (32 ring elements per chunk), and costed with them it
  is at 2<sup>130.52</sup> under the GSA and 2<sup>113.00</sup> under the LGSA
  (`tools/sis_costed.jsonl`).

So it is a 100-bit set, on both counts. The tables below give the choices of the rule.

## The parameter sets

`examples/levels.rs` prints the choices of the rules for openings of a multilinear polynomial
over 𝔽<sub>*q*<sup>*K*</sup></sub> in 16, 20 and 24 variables, at the moduli of kafes-greyhound's
tables:

```sh
cargo run --release -p kafes-hachi --example levels -- 16 20 24
```

*K* = 4 at *q* = 2<sup>32</sup> − 99 reaches no choices at 128 bits (the field), so those rows are
left out.

These are the sets of version 0.3.0, whose Module-SIS instances are costed. Against version
0.2.0's, 24 of the 91 sets keep their choices, tables, sizes and knowledge errors, 3 keep their
choices with other schedules (the split rule now checks **B** and **D** too), and 64 change their
choices, most to a taller **A**. No set loses its choices, and the sets left out are those that
0.2.0 left out. The least margin of a set is the least, over the Module-SIS instances of its
schedule, of the cost of the dearest costed instance that covers each, less the level (the
choices' own schedule, not the one with the tail in the tables without it). On the finer grids of
`tools/sis_grid_check.py` the least margin of the 128-bit set with masks at 2<sup>48</sup> − 59,
*K* = 8 and 20 variables is +1.36 bits, not +1.65, and those of the other sets do not change
("Module-SIS: the costed instances"). Five sets are marked *open*: the loop was stopped before it
settled them (`docs/testing.md`). Their choices are those of the rules with the list, every
instance covered, but a candidate that the rule ranks above them relies on instances of 8 to 130
million columns that were not costed, so it may give a smaller proof.

### The rule without a tail

For each set of `HachiChoices::derive`: the log<sub>2</sub> of the tables of the iterations of the
schedule (the last table is the witness that the final step sends in the clear), the knowledge
error of the whole opening, the commitment, the proof without a tail, and the proof with the
Greyhound tail of the smallest proof for these choices at the same level
(`GreyhoundTail::for_opening`, in single mode: its iterations and the table it proves).

#### 128 bits

| *q* | *K* | variables | *d* | *b* | ω | *n*<sub>A</sub>, *n*<sub>B</sub>, *n*<sub>D</sub> | tables (log<sub>2</sub>) | knowledge error | commitment | proof | with the Greyhound tail (iterations, table) | least margin |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2<sup>32</sup> − 99 | 8 | 16 | 256 | 16 | 24 | 5, 1, 1 | 20 | 2<sup>−132.1</sup> | 1,032 B | 540,880 B | 91,160 B (1, 2<sup>20</sup>) | +1.36 |
| 2<sup>32</sup> − 99 | 8 | 20 | 256 | 16 | 24 | 6, 1, 1 | 22 | 2<sup>−130.1</sup> | 1,032 B | 2,115,088 B | 92,264 B (1, 2<sup>22</sup>) | +35.52 |
| 2<sup>32</sup> − 99 | 8 | 24 | 256 | 16 | 25 | 6, 1, 1 | 25, 24, 23, 22 | 2<sup>−131.4</sup> | 1,032 B | 2,172,808 B | 117,152 B (2, 2<sup>24</sup>) | +12.16 |
| 2<sup>48</sup> − 59 | 4 | 16 | 128 | 4 | 31 | 6, 1, 1 | 21 | 2<sup>−130.7</sup> | 776 B | 531,200 B | 80,248 B (1, 2<sup>21</sup>) | +0.77 |
| 2<sup>48</sup> − 59 | 8 | 16 | 256 | 32 | 24 | 4, 1, 1 | 20 | 2<sup>−132.1</sup> | 1,544 B | 695,584 B | 114,896 B (1, 2<sup>20</sup>) | +37.56 |
| 2<sup>48</sup> − 59 | 4 | 20 | 256 | 16 | 24 | 4, 1, 1 | 22, 21 | 2<sup>−129.5</sup> | 1,544 B | 1,079,568 B | 90,640 B (1, 2<sup>22</sup>) | +32.02 |
| 2<sup>48</sup> − 59 | 8 | 20 | 256 | 16 | 24 | 4, 1, 1 | 23, 22 | 2<sup>−129.1</sup> | 1,544 B | 2,151,880 B | 106,776 B (1, 2<sup>23</sup>) | +25.01 |
| 2<sup>48</sup> − 59 | 4 | 24 | 256 | 16 | 24 | 4, 1, 1 | 25, 23, 22, 21 | 2<sup>−128.2</sup> | 1,544 B | 1,113,040 B | 110,016 B (2, 2<sup>23</sup>) | +6.03 |
| 2<sup>48</sup> − 59 | 8 | 24 | 256 | 16 | 25 | 4, 1, 1 | 26, 25, 24, 23, 22 | 2<sup>−132.1</sup> | 1,544 B | 2,241,472 B | 170,760 B (3, 2<sup>24</sup>) | +4.57 |
| 2<sup>62</sup> − 171 | 4 | 16 | 128 | 16 | 31 | 6, 1, 1 | 20 | 2<sup>−130.7</sup> | 1,000 B | 540,368 B | 97,040 B (1, 2<sup>20</sup>) | +14.20 |
| 2<sup>62</sup> − 171 | 8 | 16 | 128 | 8 | 31 | 5, 1, 1 | 21 | 2<sup>−129.7</sup> | 1,000 B | 806,448 B | 100,168 B (1, 2<sup>21</sup>) | +1.94 |
| 2<sup>62</sup> − 171 | 4 | 20 | 128 | 16 | 31 | 6, 1, 1 | 23, 22, 21 | 2<sup>−128.1</sup> | 1,000 B | 1,100,632 B | 102,328 B (1, 2<sup>23</sup>) | +14.20 |
| 2<sup>62</sup> − 171 | 8 | 20 | 256 | 8 | 24 | 3, 1, 1 | 24, 23 | 2<sup>−129.1</sup> | 1,992 B | 3,195,696 B | 114,128 B (1, 2<sup>24</sup>) | +24.13 |
| 2<sup>62</sup> − 171 | 4 | 24 | 256 | 8 | 24 | 3, 1, 1 | 26, 24, 23, 22 | 2<sup>−128.2</sup> | 1,992 B | 1,635,160 B | 120,680 B (2, 2<sup>24</sup>) | +6.90 (open) |
| 2<sup>62</sup> − 171 | 8 | 24 | 256 | 16 | 25 | 4, 1, 1 | 25, 24, 23 | 2<sup>−131.6</sup> | 1,992 B | 4,306,160 B | 160,800 B (2, 2<sup>24</sup>) | +16.54 (open) |

#### 100 bits

| *q* | *K* | variables | *d* | *b* | ω | *n*<sub>A</sub>, *n*<sub>B</sub>, *n*<sub>D</sub> | tables (log<sub>2</sub>) | knowledge error | commitment | proof | with the Greyhound tail (iterations, table) | least margin |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2<sup>32</sup> − 99 | 4 | 16 | 256 | 32 | 17 | 4, 1, 1 | 19 | 2<sup>−100.7</sup> | 1,032 B | 342,064 B | 72,504 B (1, 2<sup>19</sup>) | +4.83 |
| 2<sup>32</sup> − 99 | 8 | 16 | 256 | 16 | 18 | 4, 1, 1 | 20 | 2<sup>−104.6</sup> | 1,032 B | 540,880 B | 82,368 B (1, 2<sup>20</sup>) | +1.91 |
| 2<sup>32</sup> − 99 | 4 | 20 | 256 | 16 | 18 | 5, 1, 1 | 22, 21 | 2<sup>−102.0</sup> | 1,032 B | 1,069,256 B | 75,296 B (1, 2<sup>22</sup>) | +29.36 |
| 2<sup>32</sup> − 99 | 8 | 20 | 256 | 16 | 18 | 5, 1, 1 | 22 | 2<sup>−102.6</sup> | 1,032 B | 2,115,088 B | 82,016 B (1, 2<sup>22</sup>) | +26.73 |
| 2<sup>32</sup> − 99 | 4 | 24 | 256 | 16 | 18 | 5, 1, 1 | 24, 22, 21 | 2<sup>−100.1</sup> | 1,032 B | 1,080,416 B | 79,808 B (1, 2<sup>24</sup>) | +11.25 |
| 2<sup>32</sup> − 99 | 8 | 24 | 256 | 16 | 19 | 5, 1, 1 | 25, 24, 23, 22 | 2<sup>−104.3</sup> | 1,032 B | 2,172,808 B | 108,992 B (2, 2<sup>24</sup>) | +11.25 |
| 2<sup>48</sup> − 59 | 4 | 16 | 128 | 32 | 22 | 5, 1, 1 | 19 | 2<sup>−101.3</sup> | 776 B | 346,928 B | 82,608 B (1, 2<sup>19</sup>) | +3.37 |
| 2<sup>48</sup> − 59 | 8 | 16 | 128 | 32 | 22 | 6, 1, 1 | 20 | 2<sup>−101.3</sup> | 776 B | 693,280 B | 105,592 B (1, 2<sup>20</sup>) | +18.26 |
| 2<sup>48</sup> − 59 | 4 | 20 | 128 | 16 | 23 | 6, 1, 1 | 22, 21 | 2<sup>−102.2</sup> | 776 B | 1,074,960 B | 82,352 B (1, 2<sup>22</sup>) | +6.58 |
| 2<sup>48</sup> − 59 | 8 | 20 | 128 | 16 | 23 | 6, 1, 1 | 23, 22 | 2<sup>−101.8</sup> | 776 B | 2,147,272 B | 95,728 B (1, 2<sup>23</sup>) | +3.95 |
| 2<sup>48</sup> − 59 | 4 | 24 | 256 | 16 | 18 | 4, 1, 1 | 24, 22, 21 | 2<sup>−100.1</sup> | 1,544 B | 1,096,304 B | 91,000 B (1, 2<sup>24</sup>) | +6.00 |
| 2<sup>48</sup> − 59 | 8 | 24 | 256 | 16 | 19 | 4, 1, 1 | 25, 24, 23, 22 | 2<sup>−104.3</sup> | 1,544 B | 2,210,600 B | 129,016 B (2, 2<sup>24</sup>) | +5.12 |
| 2<sup>62</sup> − 171 | 4 | 16 | 128 | 16 | 22 | 5, 1, 1 | 20 | 2<sup>−101.3</sup> | 1,000 B | 540,368 B | 90,480 B (1, 2<sup>20</sup>) | +24.39 |
| 2<sup>62</sup> − 171 | 8 | 16 | 128 | 32 | 22 | 4, 1, 1 | 20 | 2<sup>−101.3</sup> | 1,000 B | 704,328 B | 120,424 B (1, 2<sup>20</sup>) | +0.74 |
| 2<sup>62</sup> − 171 | 4 | 20 | 128 | 16 | 23 | 5, 1, 1 | 22, 21 | 2<sup>−102.2</sup> | 1,000 B | 1,082,640 B | 92,984 B (1, 2<sup>22</sup>) | +14.46 |
| 2<sup>62</sup> − 171 | 8 | 20 | 128 | 16 | 23 | 5, 1, 1 | 23, 22 | 2<sup>−101.8</sup> | 1,000 B | 2,161,880 B | 112,912 B (1, 2<sup>23</sup>) | +14.46 |
| 2<sup>62</sup> − 171 | 4 | 24 | 128 | 16 | 23 | 6, 1, 1 | 25, 23, 22, 21 | 2<sup>−100.1</sup> | 1,000 B | 1,119,920 B | 117,440 B (2, 2<sup>23</sup>) | +0.16 |
| 2<sup>62</sup> − 171 | 8 | 24 | 128 | 16 | 24 | 6, 1, 1 | 26, 24, 23, 22 | 2<sup>−101.7</sup> | 1,000 B | 2,233,072 B | 150,424 B (2, 2<sup>24</sup>) | +3.66 |

**Without a tail the proofs stay near a megabyte.** The next witness of an iteration holds the
digits of the inner commitments and of **z**, whose size grows with *d*, δ and *n*<sub>A</sub>, and
the Module-SIS of **A** bounds the chunks that the later iterations fold. So the iterations shrink
the table by a bit or two each and stop at about 2<sup>20</sup> to 2<sup>22</sup> digits, which the
final step sends in the clear: 0.34 to 4.3 MB, the largest for an open set (128 bits,
2<sup>62</sup> − 171, *K* = 8, 24 variables) and at most 3.2 MB for the others. The paper composes
Hachi with Greyhound after one iteration for the same reason (its Section 4.5).

### The rule with the tail

For each set of `GreyhoundTail::derive`, which chooses the choices and the tail together for the
proof with the tail: the tables of the iterations (the last is the one the tail proves), the
largest table of the tail it takes, the knowledge error of Hachi's rounds, the commitment, and
the proof with the tail's commitment and proof.

#### 128 bits

| *q* | *K* | variables | *d* | *b* | ω | *n*<sub>A</sub>, *n*<sub>B</sub>, *n*<sub>D</sub> | tables (log<sub>2</sub>) | largest tail table | knowledge error | commitment | proof with the tail | least margin |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2<sup>32</sup> − 99 | 8 | 16 | 256 | 8 | 23 | 4, 1, 1 | 21 | 2<sup>22</sup> | 2<sup>−128.6</sup> | 1,032 B | 82,336 B | +0.77 |
| 2<sup>32</sup> − 99 | 8 | 20 | 256 | 8 | 24 | 5, 1, 1 | 23 | 2<sup>24</sup> | 2<sup>−130.1</sup> | 1,032 B | 87,560 B | +0.77 |
| 2<sup>32</sup> − 99 | 8 | 24 | 256 | 8 | 25 | 6, 1, 1 | 25, 24 | 2<sup>24</sup> | 2<sup>−131.8</sup> | 1,032 B | 108,048 B | +29.39 |
| 2<sup>48</sup> − 59 | 4 | 16 | 128 | 4 | 31 | 6, 1, 1 | 21 | 2<sup>22</sup> | 2<sup>−130.7</sup> | 776 B | 80,248 B | +0.77 |
| 2<sup>48</sup> − 59 | 8 | 16 | 128 | 4 | 31 | 6, 1, 1 | 22 | 2<sup>22</sup> | 2<sup>−129.7</sup> | 776 B | 88,712 B | +0.77 |
| 2<sup>48</sup> − 59 | 4 | 20 | 256 | 8 | 24 | 4, 1, 1 | 23 | 2<sup>24</sup> | 2<sup>−130.1</sup> | 1,544 B | 87,360 B | +32.02 |
| 2<sup>48</sup> − 59 | 8 | 20 | 256 | 4 | 24 | 4, 1, 1 | 24 | 2<sup>24</sup> | 2<sup>−129.1</sup> | 1,544 B | 93,512 B | +20.63 |
| 2<sup>48</sup> − 59 | 4 | 24 | 256 | 4 | 24 | 4, 1, 1 | 26, 24 | 2<sup>24</sup> | 2<sup>−128.1</sup> | 1,544 B | 98,912 B | +6.03 |
| 2<sup>48</sup> − 59 | 8 | 24 | 256 | 8 | 25 | 5, 1, 1 | 26, 25, 24 | 2<sup>24</sup> | 2<sup>−131.4</sup> | 1,544 B | 139,272 B | +32.89 |
| 2<sup>62</sup> − 171 | 4 | 16 | 128 | 4 | 30 | 5, 1, 1 | 22 | 2<sup>22</sup> | 2<sup>−128.6</sup> | 1,000 B | 93,104 B | +29.97 |
| 2<sup>62</sup> − 171 | 8 | 16 | 128 | 4 | 31 | 5, 1, 1 | 22 | 2<sup>22</sup> | 2<sup>−129.7</sup> | 1,000 B | 97,488 B | +6.61 |
| 2<sup>62</sup> − 171 | 4 | 20 | 128 | 8 | 31 | 6, 1, 1 | 23 | 2<sup>24</sup> | 2<sup>−129.7</sup> | 1,000 B | 95,448 B | +24.13 |
| 2<sup>62</sup> − 171 | 8 | 20 | 128 | 4 | 32 | 6, 1, 1 | 24 | 2<sup>24</sup> | 2<sup>−130.7</sup> | 1,000 B | 106,160 B | +9.82 |
| 2<sup>62</sup> − 171 | 4 | 24 | 256 | 8 | 25 | 4, 1, 1 | 25, 24 | 2<sup>24</sup> | 2<sup>−132.1</sup> | 1,992 B | 120,280 B | +44.28 |
| 2<sup>62</sup> − 171 | 8 | 24 | 256 | 16 | 25 | 4, 1, 1 | 25, 24 | 2<sup>24</sup> | 2<sup>−131.8</sup> | 1,992 B | 160,800 B | +16.54 |

#### 100 bits

| *q* | *K* | variables | *d* | *b* | ω | *n*<sub>A</sub>, *n*<sub>B</sub>, *n*<sub>D</sub> | tables (log<sub>2</sub>) | largest tail table | knowledge error | commitment | proof with the tail | least margin |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2<sup>32</sup> − 99 | 4 | 16 | 256 | 4 | 17 | 4, 1, 1 | 21 | 2<sup>22</sup> | 2<sup>−100.7</sup> | 1,032 B | 67,464 B | +28.77 |
| 2<sup>32</sup> − 99 | 8 | 16 | 256 | 4 | 17 | 4, 1, 1 | 22 | 2<sup>22</sup> | 2<sup>−100.7</sup> | 1,032 B | 73,624 B | +25.56 |
| 2<sup>32</sup> − 99 | 4 | 20 | 256 | 8 | 18 | 4, 1, 1 | 22 | 2<sup>22</sup> | 2<sup>−102.6</sup> | 1,032 B | 72,472 B | +4.83 |
| 2<sup>32</sup> − 99 | 8 | 20 | 256 | 4 | 18 | 4, 1, 1 | 24 | 2<sup>24</sup> | 2<sup>−102.6</sup> | 1,032 B | 78,192 B | +6.00 |
| 2<sup>32</sup> − 99 | 4 | 24 | 256 | 16 | 18 | 5, 1, 1 | 24 | 2<sup>24</sup> | 2<sup>−100.6</sup> | 1,032 B | 79,808 B | +11.25 |
| 2<sup>32</sup> − 99 | 8 | 24 | 256 | 8 | 19 | 5, 1, 1 | 25, 24 | 2<sup>24</sup> | 2<sup>−104.7</sup> | 1,032 B | 95,976 B | +22.06 |
| 2<sup>48</sup> − 59 | 4 | 16 | 128 | 4 | 22 | 5, 1, 1 | 21 | 2<sup>22</sup> | 2<sup>−100.3</sup> | 776 B | 76,096 B | +4.54 |
| 2<sup>48</sup> − 59 | 8 | 16 | 128 | 4 | 22 | 5, 1, 1 | 22 | 2<sup>22</sup> | 2<sup>−100.3</sup> | 776 B | 77,992 B | +4.54 |
| 2<sup>48</sup> − 59 | 4 | 20 | 128 | 8 | 22 | 6, 1, 1 | 23 | 2<sup>24</sup> | 2<sup>−100.3</sup> | 776 B | 78,712 B | +7.46 |
| 2<sup>48</sup> − 59 | 8 | 20 | 128 | 4 | 23 | 6, 1, 1 | 24 | 2<sup>24</sup> | 2<sup>−101.8</sup> | 776 B | 84,296 B | +0.74 |
| 2<sup>48</sup> − 59 | 4 | 24 | 256 | 16 | 18 | 4, 1, 1 | 24 | 2<sup>24</sup> | 2<sup>−100.6</sup> | 1,544 B | 91,000 B | +6.00 |
| 2<sup>48</sup> − 59 | 8 | 24 | 256 | 4 | 19 | 4, 1, 1 | 26, 25, 24 | 2<sup>24</sup> | 2<sup>−103.5</sup> | 1,544 B | 117,192 B | +17.09 |
| 2<sup>62</sup> − 171 | 4 | 16 | 128 | 8 | 22 | 4, 1, 1 | 21 | 2<sup>22</sup> | 2<sup>−101.3</sup> | 1,000 B | 83,912 B | +1.91 |
| 2<sup>62</sup> − 171 | 8 | 16 | 128 | 4 | 22 | 4, 1, 1 | 22 | 2<sup>22</sup> | 2<sup>−100.3</sup> | 1,000 B | 89,208 B | +2.78 |
| 2<sup>62</sup> − 171 | 4 | 20 | 128 | 4 | 22 | 5, 1, 1 | 24 | 2<sup>24</sup> | 2<sup>−100.3</sup> | 1,000 B | 89,944 B | +29.65 |
| 2<sup>62</sup> − 171 | 8 | 20 | 128 | 4 | 23 | 5, 1, 1 | 24 | 2<sup>24</sup> | 2<sup>−101.8</sup> | 1,000 B | 94,504 B | +11.25 |
| 2<sup>62</sup> − 171 | 4 | 24 | 128 | 4 | 23 | 6, 1, 1 | 26, 24 | 2<sup>24</sup> | 2<sup>−100.2</sup> | 1,000 B | 100,216 B | +11.54 |
| 2<sup>62</sup> − 171 | 8 | 24 | 128 | 8 | 24 | 6, 1, 1 | 26, 24 | 2<sup>24</sup> | 2<sup>−102.6</sup> | 1,000 B | 125,552 B | +11.54 |

**With the tail the proofs are 67 to 161 KB**: at 128 bits 82 to 108 KB with *q* =
2<sup>32</sup> − 99 and *K* = 8, 80 to 139 KB with *q* = 2<sup>48</sup> − 59 and 93 to 161 KB with *q* =
2<sup>62</sup> − 171, and at 100 bits 67 to 96 KB with *q* = 2<sup>32</sup> − 99. Against the proof with
the tail for the choices of the rule without a tail, the rule with the tail saves 12% on average
and up to 26% with *K* = 8, 5% on average and up to 15% with *K* = 4, and nothing where both
take the same choices. Its choices take the bases 4, 8 and 16, where the rule without a tail
takes 4 to 32. It takes 2.29 to 3.08 s on one thread in the benchmarks (`docs/performance.md`),
against 67 to 125 ms for the rule without a tail. Both rules run their candidates in parallel. The
paper estimates about 55 KB for 2<sup>30</sup> coefficients over ℤ<sub>*q*</sub> at its parameters,
which are a 100-bit set under these levels.

### The rule with masks

`examples/levels.rs` with `--masked` prints the choices of `HachiChoices::derive_hiding`, with
the proof without a tail and with the Greyhound tail of the smallest proof for those choices
(`GreyhoundTail::for_opening`):

```sh
cargo run --release -p kafes-hachi --example levels -- --masked 16 20 24
```

For each set, besides the columns above: ν, the masked height of **A** and φ, and the attempts of
the masked fold that the knowledge error counts (`Hiding::attempts`). The sets that are left out
have no choices with masks at their level.

#### 128 bits

| *q* | *K* | variables | *d* | *b* | ω | *n*<sub>A</sub>, *n*<sub>B</sub>, *n*<sub>D</sub> | ν, masked *n*<sub>A</sub>, φ | attempts | tables (log<sub>2</sub>) | knowledge error | commitment | proof | with the Greyhound tail (iterations, table) | least margin |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2<sup>48</sup> − 59 | 4 | 16 | 512 | 16 | 21 | 2, 1, 1 | 5, 4, 8 | 744 | 21 | 2<sup>−130.0</sup> | 3,080 B | 1,068,480 B | 92,008 B (1, 2<sup>21</sup>) | +9.53 |
| 2<sup>48</sup> − 59 | 8 | 16 | 512 | 32 | 21 | 2, 1, 1 | 4, 4, 8 | 744 | 21 | 2<sup>−130.0</sup> | 3,080 B | 1,357,384 B | 117,800 B (1, 2<sup>21</sup>) | +25.59 |
| 2<sup>48</sup> − 59 | 4 | 20 | 512 | 32 | 21 | 2, 1, 1 | 4, 5, 8 | 744 | 23, 22, 21 | 2<sup>−128.0</sup> | 3,080 B | 1,397,144 B | 104,120 B (1, 2<sup>23</sup>) | +25.01 |
| 2<sup>48</sup> − 59 | 8 | 20 | 512 | 16 | 21 | 2, 1, 1 | 5, 4, 8 | 744 | 24, 23 | 2<sup>−129.0</sup> | 3,080 B | 4,260,320 B | 113,152 B (1, 2<sup>24</sup>) | +1.65 |
| 2<sup>48</sup> − 59 | 4 | 24 | 512 | 32 | 21 | 2, 1, 1 | 4, 5, 16 | 309 | 25, 24, 23, 22, 21 | 2<sup>−128.3</sup> | 3,080 B | 1,459,152 B | 139,392 B (2, 2<sup>24</sup>) | +1.36 |
| 2<sup>48</sup> − 59 | 8 | 24 | 512 | 16 | 21 | 2, 1, 1 | 5, 5, 16 | 309 | 26, 25, 24, 23 | 2<sup>−128.3</sup> | 3,080 B | 4,330,272 B | 183,104 B (3, 2<sup>24</sup>) | +13.91 |
| 2<sup>62</sup> − 171 | 4 | 16 | 256 | 32 | 26 | 2, 1, 1 | 11, 6, 8 | 744 | 21 | 2<sup>−131.2</sup> | 1,992 B | 1,340,880 B | 111,344 B (1, 2<sup>21</sup>) | +3.69 |
| 2<sup>62</sup> − 171 | 8 | 16 | 256 | 4 | 26 | 3, 1, 1 | 12, 6, 8 | 744 | 23 | 2<sup>−130.2</sup> | 1,992 B | 2,116,120 B | 104,104 B (1, 2<sup>23</sup>) | +9.82 (open) |
| 2<sup>62</sup> − 171 | 4 | 20 | 512 | 16 | 21 | 2, 1, 1 | 6, 4, 8 | 744 | 24, 23, 22 | 2<sup>−128.0</sup> | 3,976 B | 2,177,984 B | 112,400 B (1, 2<sup>24</sup>) | +8.07 (open) |
| 2<sup>62</sup> − 171 | 8 | 20 | 512 | 16 | 21 | 2, 1, 1 | 6, 4, 8 | 744 | 24, 23 | 2<sup>−128.0</sup> | 3,976 B | 4,279,560 B | 126,264 B (1, 2<sup>24</sup>) | +8.07 |
| 2<sup>62</sup> − 171 | 4 | 24 | 512 | 16 | 21 | 2, 1, 1 | 6, 4, 16 | 309 | 26, 24, 23, 22 | 2<sup>−128.3</sup> | 3,976 B | 2,206,848 B | 141,272 B (2, 2<sup>24</sup>) | +8.07 |
| 2<sup>62</sup> − 171 | 8 | 24 | 512 | 16 | 22 | 2, 1, 1 | 6, 4, 8 | 744 | 26, 25, 24, 23 | 2<sup>−131.6</sup> | 3,976 B | 4,369,912 B | 216,616 B (3, 2<sup>24</sup>) | +7.49 |

#### 100 bits

| *q* | *K* | variables | *d* | *b* | ω | *n*<sub>A</sub>, *n*<sub>B</sub>, *n*<sub>D</sub> | ν, masked *n*<sub>A</sub>, φ | attempts | tables (log<sub>2</sub>) | knowledge error | commitment | proof | with the Greyhound tail (iterations, table) | least margin |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2<sup>32</sup> − 99 | 4 | 16 | 2048 | 4 | 12 | 1, 1, 1 | 1, 1, 8 | 581 | 26, 25, 24 | 2<sup>−105.5</sup> | 8,200 B | 4,278,968 B | 147,528 B (3, 2<sup>24</sup>) | +59.72 |
| 2<sup>48</sup> − 59 | 4 | 16 | 256 | 16 | 19 | 3, 1, 1 | 7, 6, 8 | 581 | 21 | 2<sup>−101.1</sup> | 1,544 B | 1,063,872 B | 83,176 B (1, 2<sup>21</sup>) | +2.49 |
| 2<sup>48</sup> − 59 | 8 | 16 | 256 | 32 | 19 | 3, 1, 1 | 7, 6, 8 | 581 | 21 | 2<sup>−100.1</sup> | 1,544 B | 1,352,776 B | 109,800 B (1, 2<sup>21</sup>) | +2.20 |
| 2<sup>48</sup> − 59 | 4 | 20 | 512 | 32 | 16 | 2, 1, 1 | 4, 4, 8 | 581 | 23, 22, 21 | 2<sup>−100.6</sup> | 3,080 B | 1,397,144 B | 98,992 B (1, 2<sup>23</sup>) | +19.14 |
| 2<sup>48</sup> − 59 | 8 | 20 | 512 | 32 | 16 | 2, 1, 1 | 4, 4, 16 | 242 | 23, 22 | 2<sup>−100.8</sup> | 3,080 B | 2,720,000 B | 125,536 B (1, 2<sup>23</sup>) | +14.76 |
| 2<sup>48</sup> − 59 | 4 | 24 | 512 | 32 | 16 | 2, 1, 1 | 4, 5, 32 | 156 | 25, 23, 22, 21 | 2<sup>−100.5</sup> | 3,080 B | 1,428,592 B | 130,440 B (2, 2<sup>23</sup>) | +14.76 |
| 2<sup>48</sup> − 59 | 8 | 24 | 512 | 32 | 16 | 2, 1, 1 | 4, 5, 32 | 156 | 26, 24, 23, 22 | 2<sup>−100.5</sup> | 3,080 B | 2,827,344 B | 180,832 B (2, 2<sup>24</sup>) | +8.04 |
| 2<sup>62</sup> − 171 | 4 | 16 | 256 | 16 | 19 | 2, 1, 1 | 10, 5, 8 | 581 | 21 | 2<sup>−100.1</sup> | 1,992 B | 1,068,320 B | 91,104 B (1, 2<sup>21</sup>) | +0.74 |
| 2<sup>62</sup> − 171 | 8 | 16 | 256 | 32 | 19 | 2, 1, 1 | 9, 5, 8 | 581 | 21 | 2<sup>−100.1</sup> | 1,992 B | 1,365,032 B | 127,224 B (1, 2<sup>21</sup>) | +13.59 |
| 2<sup>62</sup> − 171 | 4 | 20 | 256 | 32 | 19 | 3, 1, 1 | 9, 6, 16 | 242 | 23, 22, 21 | 2<sup>−100.4</sup> | 1,992 B | 1,404,480 B | 106,248 B (1, 2<sup>23</sup>) | +2.20 |
| 2<sup>62</sup> − 171 | 8 | 20 | 256 | 32 | 20 | 3, 1, 1 | 9, 6, 8 | 581 | 24, 23, 22 | 2<sup>−102.8</sup> | 1,992 B | 2,797,904 B | 141,360 B (1, 2<sup>24</sup>) | +1.91 |
| 2<sup>62</sup> − 171 | 4 | 24 | 256 | 8 | 20 | 3, 1, 1 | 10, 6, 8 | 581 | 27, 25, 23, 22 | 2<sup>−102.8</sup> | 1,992 B | 1,636,000 B | 127,408 B (3, 2<sup>23</sup>) | +3.08 |
| 2<sup>62</sup> − 171 | 8 | 24 | 512 | 16 | 17 | 2, 1, 1 | 5, 4, 8 | 581 | 26, 25, 24, 23 | 2<sup>−103.5</sup> | 3,976 B | 4,369,912 B | 209,904 B (3, 2<sup>24</sup>) | +36.07 (open) |

**Masks need a larger modulus.** The masked fold's bound grows with φ, with the square root of
the number of masked coefficients, with 2<sup>*r*</sup> and with ω (`params`), far above the bound
without masks, and the first iteration's Module-SIS of **A** must hold at it. At *q* =
2<sup>32</sup> − 99 the rule finds choices only at 100 bits for 2<sup>16</sup> coefficients over
𝔽<sub>*q*<sup>4</sup></sub> (*d* = 2048, a proof of 4.3 MB, 148 KB with the tail), and none at 128
bits or for more coefficients. From 48 bits it finds them at both levels, with proofs of 1.06 to
4.4 MB without a tail and 83 to 217 KB with the tail. It takes φ = 8 in 18 of the 25 sets, the
narrowest masks, for which the prover needs about 5.8 attempts of the masked fold on average
(*e*<sup>14/8</sup>). A rule that chooses masked choices for the proof with the tail is not
implemented.

## Not covered

- **Merged commitments** have no proof of soundness, so a scheme with a level refuses them.
- **A tail** must be made at the same level: `GreyhoundTail::new` takes λ, and
  `GreyhoundTail::for_opening` and `GreyhoundTail::derive` take the level.
- **Zero knowledge** of a masked opening is not proved here: a level asks Module-LWE of the masks
  and their statistical errors (`docs/security.md`).
