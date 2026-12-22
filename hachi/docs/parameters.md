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

## Module-SIS by the Lattice Estimator

The cost of each instance comes from the Lattice Estimator (Albrecht, Player and Scott, Journal of
Mathematical Cryptology 9(3), 2015, github.com/malb/lattice-estimator), through a table that
[`tools/sis_bounds.py`](../tools/sis_bounds.py) computes and `src/security/sis_table.rs` holds.
For *N* rows and *q* = 2<sup>*k*−1</sup>, an entry is the largest bound, in sixteenths of a bit,
whose attack costs at least 2<sup>λ</sup>:

- the attack is the estimator's lattice attack on SIS in the infinity norm (`SIS.lattice` with
  `norm=oo`): BKZ, sieving for short vectors, and the probability that one has every coordinate
  within the bound,
- the cost model is core-SVP, 2<sup>0.292β</sup> for the block size β (the estimator's
  `RC.ADPS16`), the model of kafes-greyhound's levels, with the estimator's default basis shape
  (GSA). The estimator's default cost model (MATZOV) counts more: 2<sup>167.4</sup> against
  2<sup>136.4</sup> for the same instance (the paper's **A** with 4*N* columns),
- the attack gets dearer as *q* grows for a given bound: at *N* = 1024 and the bound
  2<sup>22</sup>, 2<sup>126.7</sup> at *q* = 2<sup>31</sup>, 2<sup>129.4</sup> at
  2<sup>31.5</sup> and 2<sup>132.0</sup> at 2<sup>31.99</sup> (the sweep of columns alone),
- the number of columns the attack uses minimises its cost. The table sweeps it and refines the
  best point by a golden-section search, each count costed with no ignored columns
  (`cost_zeta(zeta=0)`). The estimator's own search over ignored columns is local, and its result
  moves with the number of columns it is given: 2<sup>133.4</sup> with 4*N* columns against
  2<sup>160.0</sup> with 8*N*, for *N* = 1024, *q* = 2<sup>31</sup> and the bound 2<sup>22</sup>,
  where the least cost over the columns is 2<sup>126.4</sup>.

A lookup takes the largest tabulated *N* up to the instance's, which can only lower the bound it
allows, and interpolates linearly in log<sub>2</sub> *q* between the entries around the modulus,
less one sixteenth of a bit. The bound grows like the square root of log *q* (as
2(*N* log *q* log δ)<sup>1/2</sup> in the estimate of Micciancio and Regev), so the chord between two
entries lies below it, and the sixteenth covers the rounding of the entries. The table covers *N*
from 128 to 4096 and log<sub>2</sub> *q* from 19 to 62.
Its header names the estimator's commit. To regenerate it (several hours on one machine):

```sh
git clone https://github.com/malb/lattice-estimator
sage -python hachi/tools/sis_bounds.py lattice-estimator --jobs 8 \
    --rows 128 192 256 384 512 768 1024 1536 2048 3072 4096 \
    --rust hachi/src/security/sis_table.rs > sis_table.jsonl
```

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
dividing *d*), the bases 4, 8, 16 and 32, the least heights of **B** and **D** that their Module-SIS
allows, the challenge radii from the smallest with |𝒞| ≥ 2<sup>λ</sup> (up to 24 more, and none
beyond |𝒞| ≥ 2<sup>λ+64</sup>), and every height of **A** up to 6. A taller **A** makes the first
iteration's witness larger, but its Module-SIS allows the later iterations to fold more chunks,
and so to shrink the witness faster. The rule keeps the choices whose proof for `shape` has the
fewest words, then the smaller commitment, then the smaller *d*.

For each choice the scheme picks the schedule with the smallest proof among those that keep to
the level: the split of every iteration takes only folds whose knowledge error and Module-SIS of
**A** keep to it, an iteration that fails the level ends the list of schedules, and a schedule
whose final commitment does not bind or whose knowledge error exceeds 2<sup>−λ</sup> is left out.
Other shapes use the same choices, and a size whose schedules cannot keep to the level fails.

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
- **A** has 1024 rows and the bound 8 · 16 · 34952 ≈ 2<sup>22.09</sup>, at about 126 bits
  core-SVP when the attack picks its number of columns.

So it is a 100-bit set. The tables below give the choices of the rule.

## The parameter sets

`examples/levels.rs` prints the choices of the rules for openings of a multilinear polynomial
over 𝔽<sub>*q*<sup>*K*</sup></sub> in 16, 20 and 24 variables, at the moduli of kafes-greyhound's
tables:

```sh
cargo run --release -p kafes-hachi --example levels -- 16 20 24
```

*K* = 4 at *q* = 2<sup>32</sup> − 99 reaches no choices at 128 bits (the field), so those rows are
left out.

### The rule without a tail

For each set of `HachiChoices::derive`: the log<sub>2</sub> of the tables of the iterations of the
schedule (the last table is the witness that the final step sends in the clear), the knowledge
error of the whole opening, the commitment, the proof without a tail, and the proof with the
Greyhound tail of the smallest proof for these choices at the same level
(`GreyhoundTail::for_opening`, in single mode: its iterations and the table it proves).

#### 128 bits

| *q* | *K* | variables | *d* | *b* | ω | *n*<sub>A</sub>, *n*<sub>B</sub>, *n*<sub>D</sub> | tables (log<sub>2</sub>) | knowledge error | commitment | proof | with the Greyhound tail (iterations, table) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2<sup>32</sup> − 99 | 8 | 16 | 256 | 16 | 24 | 6, 1, 1 | 20 | 2<sup>−132.1</sup> | 1,032 B | 540,880 B | 91,160 B (1, 2<sup>20</sup>) |
| 2<sup>32</sup> − 99 | 8 | 20 | 256 | 16 | 24 | 6, 1, 1 | 22 | 2<sup>−130.1</sup> | 1,032 B | 2,115,088 B | 92,264 B (1, 2<sup>22</sup>) |
| 2<sup>32</sup> − 99 | 8 | 24 | 256 | 16 | 25 | 6, 1, 1 | 25, 24, 23, 22 | 2<sup>−131.4</sup> | 1,032 B | 2,172,808 B | 117,152 B (2, 2<sup>24</sup>) |
| 2<sup>48</sup> − 59 | 4 | 16 | 128 | 4 | 31 | 6, 1, 1 | 21 | 2<sup>−130.7</sup> | 776 B | 531,200 B | 80,248 B (1, 2<sup>21</sup>) |
| 2<sup>48</sup> − 59 | 8 | 16 | 256 | 32 | 24 | 3, 1, 1 | 20 | 2<sup>−132.1</sup> | 1,544 B | 695,584 B | 114,896 B (1, 2<sup>20</sup>) |
| 2<sup>48</sup> − 59 | 4 | 20 | 128 | 16 | 31 | 6, 1, 1 | 22, 21 | 2<sup>−128.7</sup> | 776 B | 1,074,960 B | 89,104 B (1, 2<sup>22</sup>) |
| 2<sup>48</sup> − 59 | 8 | 20 | 256 | 16 | 24 | 3, 1, 1 | 23, 22 | 2<sup>−129.1</sup> | 1,544 B | 2,151,880 B | 106,776 B (1, 2<sup>23</sup>) |
| 2<sup>48</sup> − 59 | 4 | 24 | 256 | 16 | 25 | 4, 1, 1 | 24, 22, 21 | 2<sup>−132.0</sup> | 1,544 B | 1,096,304 B | 95,600 B (1, 2<sup>24</sup>) |
| 2<sup>48</sup> − 59 | 8 | 24 | 256 | 16 | 25 | 4, 1, 1 | 25, 24, 23, 22 | 2<sup>−131.4</sup> | 1,544 B | 2,210,600 B | 139,888 B (2, 2<sup>24</sup>) |
| 2<sup>62</sup> − 171 | 4 | 16 | 128 | 16 | 31 | 6, 1, 1 | 20 | 2<sup>−130.7</sup> | 1,000 B | 540,368 B | 97,040 B (1, 2<sup>20</sup>) |
| 2<sup>62</sup> − 171 | 8 | 16 | 256 | 32 | 24 | 2, 1, 1 | 20 | 2<sup>−132.1</sup> | 1,992 B | 707,304 B | 135,544 B (1, 2<sup>20</sup>) |
| 2<sup>62</sup> − 171 | 4 | 20 | 128 | 16 | 32 | 6, 1, 1 | 23, 22, 21 | 2<sup>−130.7</sup> | 1,000 B | 1,100,632 B | 102,328 B (1, 2<sup>23</sup>) |
| 2<sup>62</sup> − 171 | 8 | 20 | 128 | 32 | 32 | 6, 1, 1 | 23, 22 | 2<sup>−130.2</sup> | 1,000 B | 2,730,808 B | 140,496 B (1, 2<sup>23</sup>) |
| 2<sup>62</sup> − 171 | 4 | 24 | 128 | 16 | 32 | 6, 1, 1 | 25, 23, 22, 21 | 2<sup>−128.9</sup> | 1,000 B | 1,119,920 B | 121,616 B (2, 2<sup>23</sup>) |
| 2<sup>62</sup> − 171 | 8 | 24 | 128 | 32 | 32 | 6, 1, 1 | 25, 23, 22 | 2<sup>−128.9</sup> | 1,000 B | 2,791,200 B | 200,896 B (2, 2<sup>23</sup>) |

#### 100 bits

| *q* | *K* | variables | *d* | *b* | ω | *n*<sub>A</sub>, *n*<sub>B</sub>, *n*<sub>D</sub> | tables (log<sub>2</sub>) | knowledge error | commitment | proof | with the Greyhound tail (iterations, table) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2<sup>32</sup> − 99 | 4 | 16 | 256 | 32 | 17 | 4, 1, 1 | 19 | 2<sup>−100.7</sup> | 1,032 B | 342,064 B | 72,504 B (1, 2<sup>19</sup>) |
| 2<sup>32</sup> − 99 | 8 | 16 | 256 | 4 | 18 | 3, 1, 1 | 21 | 2<sup>−103.6</sup> | 1,032 B | 533,488 B | 73,128 B (1, 2<sup>21</sup>) |
| 2<sup>32</sup> − 99 | 4 | 20 | 256 | 4 | 18 | 3, 1, 1 | 23, 22 | 2<sup>−101.6</sup> | 1,032 B | 1,061,288 B | 75,320 B (1, 2<sup>23</sup>) |
| 2<sup>32</sup> − 99 | 8 | 20 | 256 | 16 | 18 | 4, 1, 1 | 22 | 2<sup>−102.6</sup> | 1,032 B | 2,115,088 B | 82,016 B (1, 2<sup>22</sup>) |
| 2<sup>32</sup> − 99 | 4 | 24 | 256 | 16 | 18 | 6, 1, 1 | 24, 22, 21 | 2<sup>−100.1</sup> | 1,032 B | 1,080,416 B | 79,808 B (1, 2<sup>24</sup>) |
| 2<sup>32</sup> − 99 | 8 | 24 | 256 | 16 | 19 | 6, 1, 1 | 25, 24, 23, 22 | 2<sup>−104.3</sup> | 1,032 B | 2,172,808 B | 108,992 B (2, 2<sup>24</sup>) |
| 2<sup>48</sup> − 59 | 4 | 16 | 128 | 4 | 22 | 6, 1, 1 | 21 | 2<sup>−101.3</sup> | 776 B | 531,200 B | 76,096 B (1, 2<sup>21</sup>) |
| 2<sup>48</sup> − 59 | 8 | 16 | 128 | 32 | 22 | 6, 1, 1 | 20 | 2<sup>−101.3</sup> | 776 B | 693,280 B | 105,592 B (1, 2<sup>20</sup>) |
| 2<sup>48</sup> − 59 | 4 | 20 | 128 | 16 | 23 | 6, 1, 1 | 22, 21 | 2<sup>−102.2</sup> | 776 B | 1,074,960 B | 82,352 B (1, 2<sup>22</sup>) |
| 2<sup>48</sup> − 59 | 8 | 20 | 128 | 16 | 23 | 6, 1, 1 | 23, 22 | 2<sup>−101.8</sup> | 776 B | 2,147,272 B | 95,728 B (1, 2<sup>23</sup>) |
| 2<sup>48</sup> − 59 | 4 | 24 | 256 | 16 | 18 | 3, 1, 1 | 24, 22, 21 | 2<sup>−100.1</sup> | 1,544 B | 1,096,304 B | 91,000 B (1, 2<sup>24</sup>) |
| 2<sup>48</sup> − 59 | 8 | 24 | 256 | 16 | 19 | 4, 1, 1 | 25, 24, 23, 22 | 2<sup>−104.3</sup> | 1,544 B | 2,210,600 B | 129,016 B (2, 2<sup>24</sup>) |
| 2<sup>62</sup> − 171 | 4 | 16 | 128 | 16 | 22 | 4, 1, 1 | 20 | 2<sup>−101.3</sup> | 1,000 B | 540,368 B | 90,480 B (1, 2<sup>20</sup>) |
| 2<sup>62</sup> − 171 | 8 | 16 | 128 | 32 | 22 | 4, 1, 1 | 20 | 2<sup>−101.3</sup> | 1,000 B | 704,328 B | 120,424 B (1, 2<sup>20</sup>) |
| 2<sup>62</sup> − 171 | 4 | 20 | 128 | 16 | 23 | 4, 1, 1 | 22, 21 | 2<sup>−102.2</sup> | 1,000 B | 1,082,640 B | 92,984 B (1, 2<sup>22</sup>) |
| 2<sup>62</sup> − 171 | 8 | 20 | 128 | 16 | 23 | 4, 1, 1 | 23, 22 | 2<sup>−101.8</sup> | 1,000 B | 2,161,880 B | 112,912 B (1, 2<sup>23</sup>) |
| 2<sup>62</sup> − 171 | 4 | 24 | 128 | 16 | 23 | 6, 1, 1 | 25, 23, 22, 21 | 2<sup>−100.1</sup> | 1,000 B | 1,119,920 B | 117,440 B (2, 2<sup>23</sup>) |
| 2<sup>62</sup> − 171 | 8 | 24 | 128 | 16 | 24 | 6, 1, 1 | 25, 24, 23, 22 | 2<sup>−102.6</sup> | 1,000 B | 2,231,768 B | 149,128 B (2, 2<sup>24</sup>) |

**Without a tail the proofs stay near a megabyte.** The next witness of an iteration holds the
digits of the inner commitments and of **z**, whose size grows with *d*, δ and *n*<sub>A</sub>, and
the Module-SIS of **A** bounds the chunks that the later iterations fold. So the iterations shrink
the table by a bit or two each and stop at about 2<sup>20</sup> to 2<sup>22</sup> digits, which the
final step sends in the clear: 0.34 to 2.8 MB. The paper composes Hachi with Greyhound after one
iteration for the same reason (its Section 4.5).

### The rule with the tail

For each set of `GreyhoundTail::derive`, which chooses the choices and the tail together for the
proof with the tail: the tables of the iterations (the last is the one the tail proves), the
largest table of the tail it takes, the knowledge error of Hachi's rounds, the commitment, and
the proof with the tail's commitment and proof.

#### 128 bits

| *q* | *K* | variables | *d* | *b* | ω | *n*<sub>A</sub>, *n*<sub>B</sub>, *n*<sub>D</sub> | tables (log<sub>2</sub>) | largest tail table | knowledge error | commitment | proof with the tail |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2<sup>32</sup> − 99 | 8 | 16 | 256 | 8 | 23 | 4, 1, 1 | 21 | 2<sup>22</sup> | 2<sup>−128.6</sup> | 1,032 B | 82,336 B |
| 2<sup>32</sup> − 99 | 8 | 20 | 256 | 8 | 24 | 4, 1, 1 | 23 | 2<sup>24</sup> | 2<sup>−130.1</sup> | 1,032 B | 87,560 B |
| 2<sup>32</sup> − 99 | 8 | 24 | 256 | 8 | 25 | 6, 1, 1 | 25, 24 | 2<sup>24</sup> | 2<sup>−131.8</sup> | 1,032 B | 108,048 B |
| 2<sup>48</sup> − 59 | 4 | 16 | 128 | 4 | 31 | 6, 1, 1 | 21 | 2<sup>22</sup> | 2<sup>−130.7</sup> | 776 B | 80,248 B |
| 2<sup>48</sup> − 59 | 8 | 16 | 128 | 4 | 31 | 6, 1, 1 | 22 | 2<sup>22</sup> | 2<sup>−129.7</sup> | 776 B | 88,712 B |
| 2<sup>48</sup> − 59 | 4 | 20 | 128 | 8 | 31 | 6, 1, 1 | 23 | 2<sup>24</sup> | 2<sup>−129.7</sup> | 776 B | 85,824 B |
| 2<sup>48</sup> − 59 | 8 | 20 | 128 | 4 | 31 | 6, 1, 1 | 24 | 2<sup>24</sup> | 2<sup>−128.7</sup> | 776 B | 91,976 B |
| 2<sup>48</sup> − 59 | 4 | 24 | 128 | 4 | 32 | 6, 1, 1 | 26, 24 | 2<sup>24</sup> | 2<sup>−129.7</sup> | 776 B | 95,072 B |
| 2<sup>48</sup> − 59 | 8 | 24 | 256 | 4 | 25 | 4, 1, 1 | 26, 25, 24 | 2<sup>24</sup> | 2<sup>−130.8</sup> | 1,544 B | 124,872 B |
| 2<sup>62</sup> − 171 | 4 | 16 | 128 | 4 | 30 | 4, 1, 1 | 22 | 2<sup>22</sup> | 2<sup>−128.6</sup> | 1,000 B | 93,104 B |
| 2<sup>62</sup> − 171 | 8 | 16 | 128 | 4 | 31 | 4, 1, 1 | 22 | 2<sup>22</sup> | 2<sup>−129.7</sup> | 1,000 B | 97,488 B |
| 2<sup>62</sup> − 171 | 4 | 20 | 128 | 8 | 31 | 6, 1, 1 | 23 | 2<sup>24</sup> | 2<sup>−128.7</sup> | 1,000 B | 95,448 B |
| 2<sup>62</sup> − 171 | 8 | 20 | 128 | 4 | 32 | 6, 1, 1 | 24 | 2<sup>24</sup> | 2<sup>−130.7</sup> | 1,000 B | 106,160 B |
| 2<sup>62</sup> − 171 | 4 | 24 | 128 | 8 | 32 | 6, 1, 1 | 25, 23 | 2<sup>24</sup> | 2<sup>−129.2</sup> | 1,000 B | 108,536 B |
| 2<sup>62</sup> − 171 | 8 | 24 | 128 | 8 | 32 | 6, 1, 1 | 26, 24 | 2<sup>24</sup> | 2<sup>−128.7</sup> | 1,000 B | 136,144 B |

#### 100 bits

| *q* | *K* | variables | *d* | *b* | ω | *n*<sub>A</sub>, *n*<sub>B</sub>, *n*<sub>D</sub> | tables (log<sub>2</sub>) | largest tail table | knowledge error | commitment | proof with the tail |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2<sup>32</sup> − 99 | 4 | 16 | 128 | 4 | 22 | 6, 1, 1 | 21 | 2<sup>22</sup> | 2<sup>−102.3</sup> | 520 B | 66,440 B |
| 2<sup>32</sup> − 99 | 8 | 16 | 128 | 4 | 22 | 6, 1, 1 | 22 | 2<sup>22</sup> | 2<sup>−102.3</sup> | 520 B | 72,600 B |
| 2<sup>32</sup> − 99 | 4 | 20 | 256 | 8 | 18 | 4, 1, 1 | 22 | 2<sup>22</sup> | 2<sup>−102.6</sup> | 1,032 B | 72,472 B |
| 2<sup>32</sup> − 99 | 8 | 20 | 256 | 4 | 18 | 3, 1, 1 | 24 | 2<sup>24</sup> | 2<sup>−102.6</sup> | 1,032 B | 78,192 B |
| 2<sup>32</sup> − 99 | 4 | 24 | 256 | 8 | 18 | 4, 1, 1 | 24 | 2<sup>24</sup> | 2<sup>−100.6</sup> | 1,032 B | 76,696 B |
| 2<sup>32</sup> − 99 | 8 | 24 | 256 | 8 | 19 | 4, 1, 1 | 25, 24 | 2<sup>24</sup> | 2<sup>−104.0</sup> | 1,032 B | 95,976 B |
| 2<sup>48</sup> − 59 | 4 | 16 | 128 | 4 | 22 | 4, 1, 1 | 22 | 2<sup>22</sup> | 2<sup>−102.3</sup> | 776 B | 76,008 B |
| 2<sup>48</sup> − 59 | 8 | 16 | 128 | 4 | 22 | 6, 1, 1 | 22 | 2<sup>22</sup> | 2<sup>−100.3</sup> | 776 B | 77,992 B |
| 2<sup>48</sup> − 59 | 4 | 20 | 128 | 8 | 22 | 6, 1, 1 | 23 | 2<sup>24</sup> | 2<sup>−100.3</sup> | 776 B | 78,712 B |
| 2<sup>48</sup> − 59 | 8 | 20 | 128 | 4 | 23 | 6, 1, 1 | 24 | 2<sup>24</sup> | 2<sup>−101.8</sup> | 776 B | 84,296 B |
| 2<sup>48</sup> − 59 | 4 | 24 | 128 | 8 | 23 | 6, 1, 1 | 25, 23 | 2<sup>24</sup> | 2<sup>−100.2</sup> | 776 B | 88,848 B |
| 2<sup>48</sup> − 59 | 8 | 24 | 128 | 8 | 23 | 6, 1, 1 | 25, 24 | 2<sup>24</sup> | 2<sup>−100.2</sup> | 776 B | 107,672 B |
| 2<sup>62</sup> − 171 | 4 | 16 | 64 | 4 | 31 | 6, 2, 2 | 22 | 2<sup>22</sup> | 2<sup>−101.5</sup> | 1,000 B | 83,760 B |
| 2<sup>62</sup> − 171 | 8 | 16 | 128 | 4 | 22 | 4, 1, 1 | 22 | 2<sup>22</sup> | 2<sup>−100.3</sup> | 1,000 B | 89,208 B |
| 2<sup>62</sup> − 171 | 4 | 20 | 128 | 4 | 22 | 4, 1, 1 | 24 | 2<sup>24</sup> | 2<sup>−100.3</sup> | 1,000 B | 89,944 B |
| 2<sup>62</sup> − 171 | 8 | 20 | 128 | 4 | 23 | 4, 1, 1 | 24 | 2<sup>24</sup> | 2<sup>−101.8</sup> | 1,000 B | 94,504 B |
| 2<sup>62</sup> − 171 | 4 | 24 | 128 | 4 | 23 | 6, 1, 1 | 26, 24 | 2<sup>24</sup> | 2<sup>−100.2</sup> | 1,000 B | 100,216 B |
| 2<sup>62</sup> − 171 | 8 | 24 | 128 | 8 | 24 | 6, 1, 1 | 26, 24 | 2<sup>24</sup> | 2<sup>−102.6</sup> | 1,000 B | 125,552 B |

**With the tail the proofs are 66 to 136 KB**: at 128 bits 82 to 108 KB with *q* =
2<sup>32</sup> − 99 and *K* = 8, 80 to 125 KB with *q* = 2<sup>48</sup> − 59 and 93 to 136 KB with *q* =
2<sup>62</sup> − 171, and at 100 bits 66 to 96 KB with *q* = 2<sup>32</sup> − 99. Against the proof with
the tail for the choices of the rule without a tail, the rule with the tail saves 16% on average
and up to 32% with *K* = 8, 5% on average and up to 15% with *K* = 4, and nothing where both
take the same choices. Its choices take the bases 4 and 8 only, where the rule without a tail
takes 4 to 32. It takes 5.0 to 7.2 s on one thread in the benchmarks (`docs/performance.md`),
against 1.3 to 2.2 s for the rule without a tail. Both rules run their candidates in parallel. The paper estimates about 55 KB for 2<sup>30</sup> coefficients over
ℤ<sub>*q*</sub> at its parameters, which are a 100-bit set under these levels.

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

| *q* | *K* | variables | *d* | *b* | ω | *n*<sub>A</sub>, *n*<sub>B</sub>, *n*<sub>D</sub> | ν, masked *n*<sub>A</sub>, φ | attempts | tables (log<sub>2</sub>) | knowledge error | commitment | proof | with the Greyhound tail (iterations, table) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2<sup>48</sup> − 59 | 4 | 16 | 512 | 16 | 21 | 1, 1, 1 | 5, 4, 8 | 744 | 21 | 2<sup>−130.0</sup> | 3,080 B | 1,068,480 B | 92,008 B (1, 2<sup>21</sup>) |
| 2<sup>48</sup> − 59 | 8 | 16 | 512 | 32 | 21 | 1, 1, 1 | 4, 4, 8 | 744 | 21 | 2<sup>−130.0</sup> | 3,080 B | 1,357,384 B | 117,800 B (1, 2<sup>21</sup>) |
| 2<sup>48</sup> − 59 | 4 | 20 | 512 | 32 | 21 | 2, 1, 1 | 4, 6, 8 | 744 | 23, 22, 21 | 2<sup>−129.0</sup> | 3,080 B | 1,397,144 B | 104,120 B (1, 2<sup>23</sup>) |
| 2<sup>48</sup> − 59 | 8 | 20 | 512 | 32 | 21 | 2, 1, 1 | 4, 6, 8 | 744 | 24, 23, 22 | 2<sup>−128.0</sup> | 3,080 B | 2,771,896 B | 131,624 B (1, 2<sup>24</sup>) |
| 2<sup>48</sup> − 59 | 4 | 24 | 512 | 32 | 21 | 2, 1, 1 | 4, 6, 16 | 309 | 25, 23, 22, 21 | 2<sup>−128.3</sup> | 3,080 B | 1,428,592 B | 135,568 B (2, 2<sup>23</sup>) |
| 2<sup>48</sup> − 59 | 8 | 24 | 512 | 32 | 21 | 2, 1, 1 | 4, 6, 16 | 309 | 26, 24, 23, 22 | 2<sup>−128.3</sup> | 3,080 B | 2,827,344 B | 187,072 B (2, 2<sup>24</sup>) |
| 2<sup>62</sup> − 171 | 4 | 16 | 256 | 32 | 26 | 2, 1, 1 | 11, 6, 8 | 744 | 21 | 2<sup>−131.2</sup> | 1,992 B | 1,340,880 B | 111,344 B (1, 2<sup>21</sup>) |
| 2<sup>62</sup> − 171 | 8 | 16 | 256 | 4 | 26 | 2, 1, 1 | 12, 6, 8 | 744 | 23 | 2<sup>−130.2</sup> | 1,992 B | 2,116,120 B | 104,104 B (1, 2<sup>23</sup>) |
| 2<sup>62</sup> − 171 | 4 | 20 | 512 | 32 | 21 | 1, 1, 1 | 6, 4, 8 | 744 | 23, 22, 21 | 2<sup>−128.0</sup> | 3,976 B | 1,422,336 B | 118,856 B (1, 2<sup>23</sup>) |
| 2<sup>62</sup> − 171 | 8 | 20 | 256 | 32 | 25 | 3, 1, 1 | 11, 6, 8 | 744 | 30, 26, 24, 23, 22 | 2<sup>−130.0</sup> | 1,992 B | 2,938,416 B | 286,648 B (3, 2<sup>24</sup>) |
| 2<sup>62</sup> − 171 | 4 | 24 | 512 | 32 | 22 | 1, 1, 1 | 6, 4, 8 | 744 | 25, 24, 23, 22, 21 | 2<sup>−131.6</sup> | 3,976 B | 1,502,424 B | 164,976 B (2, 2<sup>24</sup>) |
| 2<sup>62</sup> − 171 | 8 | 24 | 256 | 8 | 26 | 3, 1, 1 | 12, 6, 8 | 744 | 30, 27, 25, 24, 23 | 2<sup>−131.1</sup> | 1,992 B | 3,279,928 B | 198,360 B (4, 2<sup>24</sup>) |

#### 100 bits

| *q* | *K* | variables | *d* | *b* | ω | *n*<sub>A</sub>, *n*<sub>B</sub>, *n*<sub>D</sub> | ν, masked *n*<sub>A</sub>, φ | attempts | tables (log<sub>2</sub>) | knowledge error | commitment | proof | with the Greyhound tail (iterations, table) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2<sup>32</sup> − 99 | 4 | 16 | 2048 | 4 | 12 | 1, 1, 1 | 1, 1, 8 | 581 | 26, 25, 24 | 2<sup>−105.5</sup> | 8,200 B | 4,278,968 B | 147,528 B (3, 2<sup>24</sup>) |
| 2<sup>48</sup> − 59 | 4 | 16 | 256 | 16 | 19 | 2, 1, 1 | 7, 6, 8 | 581 | 21 | 2<sup>−100.1</sup> | 1,544 B | 1,063,872 B | 83,176 B (1, 2<sup>21</sup>) |
| 2<sup>48</sup> − 59 | 8 | 16 | 256 | 32 | 19 | 2, 1, 1 | 7, 6, 8 | 581 | 21 | 2<sup>−100.1</sup> | 1,544 B | 1,352,776 B | 109,800 B (1, 2<sup>21</sup>) |
| 2<sup>48</sup> − 59 | 4 | 20 | 256 | 16 | 19 | 3, 1, 1 | 7, 6, 16 | 242 | 23, 22, 21 | 2<sup>−100.4</sup> | 1,544 B | 1,095,832 B | 84,696 B (1, 2<sup>23</sup>) |
| 2<sup>48</sup> − 59 | 8 | 20 | 256 | 16 | 20 | 3, 1, 1 | 7, 6, 8 | 581 | 24, 23, 22 | 2<sup>−102.8</sup> | 1,544 B | 2,180,792 B | 99,208 B (1, 2<sup>24</sup>) |
| 2<sup>48</sup> − 59 | 4 | 24 | 256 | 16 | 19 | 4, 1, 1 | 7, 6, 8 | 581 | 29, 25, 23, 22, 21 | 2<sup>−100.9</sup> | 1,544 B | 1,132,328 B | 121,192 B (3, 2<sup>23</sup>) |
| 2<sup>48</sup> − 59 | 8 | 24 | 256 | 16 | 19 | 4, 1, 1 | 7, 6, 8 | 581 | 31, 27, 25, 24, 23, 22 | 2<sup>−101.4</sup> | 1,544 B | 2,278,448 B | 196,864 B (4, 2<sup>24</sup>) |
| 2<sup>62</sup> − 171 | 4 | 16 | 256 | 16 | 19 | 2, 1, 1 | 10, 4, 8 | 581 | 22, 21 | 2<sup>−102.1</sup> | 1,992 B | 1,088,632 B | 95,000 B (1, 2<sup>22</sup>) |
| 2<sup>62</sup> − 171 | 8 | 16 | 256 | 4 | 19 | 1, 1, 1 | 10, 6, 16 | 242 | 23 | 2<sup>−100.4</sup> | 1,992 B | 2,116,120 B | 95,168 B (1, 2<sup>23</sup>) |
| 2<sup>62</sup> − 171 | 4 | 20 | 256 | 16 | 20 | 2, 1, 1 | 10, 6, 8 | 581 | 23, 22, 21 | 2<sup>−102.8</sup> | 1,992 B | 1,109,600 B | 100,176 B (1, 2<sup>23</sup>) |
| 2<sup>62</sup> − 171 | 8 | 20 | 256 | 16 | 19 | 2, 1, 1 | 10, 6, 32 | 156 | 24, 23, 22 | 2<sup>−100.0</sup> | 1,992 B | 2,205,168 B | 115,584 B (1, 2<sup>24</sup>) |
| 2<sup>62</sup> − 171 | 4 | 24 | 256 | 16 | 20 | 2, 1, 1 | 10, 6, 8 | 581 | 26, 24, 22, 21 | 2<sup>−100.8</sup> | 1,992 B | 1,133,168 B | 124,192 B (2, 2<sup>24</sup>) |
| 2<sup>62</sup> − 171 | 8 | 24 | 256 | 16 | 20 | 2, 1, 1 | 10, 6, 8 | 581 | 26, 25, 24, 23, 22 | 2<sup>−100.8</sup> | 1,992 B | 2,283,616 B | 194,032 B (3, 2<sup>24</sup>) |

**Masks need a larger modulus.** The masked fold's bound grows with φ, with the square root of
the number of masked coefficients, with 2<sup>*r*</sup> and with ω (`params`), far above the bound
without masks, and the first iteration's Module-SIS of **A** must hold at it. At *q* =
2<sup>32</sup> − 99 the rule finds choices only at 100 bits for 2<sup>16</sup> coefficients over
𝔽<sub>*q*<sup>4</sup></sub> (*d* = 2048, a proof of 4.3 MB, 148 KB with the tail), and none at 128
bits or for more coefficients. From 48 bits it finds them at both levels, with proofs of 1.06 to
3.3 MB without a tail and 83 to 287 KB with the tail. It takes φ = 8 in 20 of the 25 sets, the
narrowest masks, for which the prover needs about 5.8 attempts of the masked fold on average
(*e*<sup>14/8</sup>). It ran in 1.3 to 3.0 s with 16 threads. A rule that chooses masked choices
for the proof with the tail is not implemented.

## Not covered

- **Merged commitments** have no proof of soundness, so a scheme with a level refuses them.
- **A tail** must be made at the same level: `GreyhoundTail::new` takes λ, and
  `GreyhoundTail::for_opening` and `GreyhoundTail::derive` take the level.
- **Zero knowledge** of a masked opening is not proved here: a level asks Module-LWE of the masks
  and their statistical errors (`docs/security.md`).
