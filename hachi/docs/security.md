# kafes-hachi: Security

Part of the documentation of kafes-hachi, whose
[README](https://github.com/etairi/kafes/blob/main/hachi/README.md) gives the overview. The crate
has not been audited.

## What is guaranteed

kafes-hachi implements Hachi (Nguyen, O'Rourke and Zhang, Cryptology ePrint Archive 2026/156,
"the paper"). The paper proves, under Module-SIS:

- **Weak binding** of the inner-outer commitment (Lemma 7): two weak openings of one commitment
  to different messages give a short nonzero solution of [**A** | **B**]**z** = 0.
- **Coordinate-wise special soundness** of the fold (Lemma 8), of the ring switching (Lemma 9), of
  the zero checks (Lemma 10) and of the sumcheck (Lemma 11). Lemma 4, from Fenzi, Moghaddas and
  Nguyen (ePrint 2023/846, Section 7), turns these into knowledge soundness with a knowledge error
  that is the sum of the rounds' errors.

The paper states no single theorem for the whole scheme: its Section 4.4 composes these lemmas.

What this crate adds to that, and where it stops:

- **Security levels.** Choices with a level of 128 or 100 bits keep every schedule to it: a
  costed instance covers every Module-SIS instance, at a cost of at least 2<sup>λ</sup> under the
  core-SVP model as the Lattice Estimator computes it under both of its models of a reduced
  basis, and the knowledge error of a whole opening, the sum over its rounds, is at most
  2<sup>−λ</sup>. `HachiChoices::derive` picks the choices with the smallest proof at a level, and
  finds choices for the parameter sets of `docs/parameters.md`, whose instances are costed.
  [docs/parameters.md](https://github.com/etairi/kafes/blob/main/hachi/docs/parameters.md) states
  every condition, its source and the parameter sets.
- **The commitment the verifier recomputes.** The final step sends a witness in the clear, and the
  verifier recomputes its commitment. At a level that commitment must bind too: the input's
  commitment for an opening without iterations, and otherwise the commitment of the last
  iteration's next witness.
- **Non-interactive proofs.** The paper's protocol is interactive, and the crate applies the
  Fiat–Shamir transform with SHAKE128 as the random oracle (`docs/encodings.md`). Fenzi, Moghaddas
  and Nguyen (Section 8) bound the knowledge error of the non-interactive protocol by (*Q* + 1)
  times the interactive one, for *Q* queries to the random oracle. The levels do not count that
  factor, as kafes-greyhound's do not.
- **Completeness.** Without masks the fold's bound β = 2<sup>*r*</sup>ω*β*<sub>*s*</sub> holds for
  every challenge (the paper's Lemma 2), so honest openings always verify. With masks the masked
  fold is repeated until the rejection sampling accepts it, and the prover gives up after
  `Hiding::attempts` attempts.
- **Decoding.** Commitments and proofs decode only from their own encodings, and the verifier
  checks the counts of a proof's header against the schedule (`docs/encodings.md`). The property
  tests and the fuzz targets check this on random and changed inputs: evidence, not a proof.

It does not guarantee:

- **Zero knowledge.** Without masks, commitments, values and proofs reveal information about the
  polynomial. With masks (`HachiChoices::hiding`, after Hwang, Lee, Seo and Song, Jindo, ePrint
  2026/044, Section 2.4) the commitments are randomized and the first iteration is masked. A
  level checks two parts of hiding: the commitments hide under Module-LWE (assumption 5), and the
  statistical errors of the rejection sampling and of the norm bound are at most 2<sup>−λ</sup>
  (`docs/parameters.md`). It is not proved here that a whole opening reveals nothing beyond its
  value, that is, that a simulator can produce the transcript of a masked opening from the value
  alone: its masked first iteration, the later iterations, which are not masked, and its last
  table, sent in the clear or proved by the Greyhound tail, which is not zero knowledge. Masking
  the first iteration aims to make everything after it depend on the polynomial only through
  masked values, but that argument has not been written down and checked for this construction.
  The test choices `HachiChoices::toy_hiding` are far below any level (ν = 1, λ = 40), and a
  level refuses them.
- **Merged commitments** (`HachiPcs::commit_merged`): no proof of soundness or hiding covers them,
  so a scheme with a level refuses them, and nothing makes a prover put zeros in the extra rows
  of the chunks after the first (the module documentation of `pcs` states what such a prover can
  bind).
- **A tail** (`HachiPcs::with_tail`) proves the last table with another scheme, kafes-greyhound's
  tail in `greyhound_tail`, made at its own level λ. The composition of the two is not proved here.
- **Constant time.** The prover's running time and memory accesses depend on the polynomial and
  on the witnesses. Do not let an attacker time or observe the prover of a polynomial that must
  stay secret.

## Assumptions

1. **Module-SIS** in the infinity norm (the paper's Definition 1) over *R*<sub>*q*</sub> =
   ℤ<sub>*q*</sub>\[*X*\]/(*X*<sup>*d*</sup> + 1), for the matrices **A**, **B** and **D** of every
   iteration, at the bounds and widths of `docs/parameters.md`. They are expanded from the
   choices' 32-byte seed through SHAKE128 (`docs/encodings.md`), which is uniform in the random
   oracle model, and no party holds a trapdoor for them. `HachiChoices::derive` takes the seed 0. A seed chosen by a
   party that wants to cheat gives it no trapdoor in the random oracle model, but a deployment may
   prefer a seed derived from a public string.
2. **The random oracle model** for SHAKE128: the transcript's challenges and the matrices.
3. **Invertible differences of challenges.** For a prime *q* ≡ 5 (mod 8), every *f* ∈
   *R*<sub>*q*</sub> with 0 < ‖*f*‖<sub>∞</sub> < (*q*/2)<sup>1/2</sup> is invertible (the paper's
   Lemma 3, from Lyubashevsky and Seiler). Two challenges of ℓ<sub>1</sub> norm at most ω differ by
   at most 2ω in each coefficient, so the levels and the masks ask 8ω<sup>2</sup> < *q*. Choices
   without a level and without masks are not checked for it (the test choices have ω = 2).
4. **The subfield.** For *q* ≡ 5 (mod 8) and 2*K* dividing *d*, the subring of
   *R*<sub>*q*</sub> fixed by *H* = ⟨σ<sub>−1</sub>, σ<sub>4*K*+1</sub>⟩ is the field
   𝔽<sub>*q*<sup>*K*</sup></sub> (the paper's Lemma 5), and the trace identity of its Theorem 2
   holds. `params::check` refuses other moduli and degrees.
5. **With masks**, Module-LWE at the rank ν (`Hiding::nu`) for the hiding of the commitments,
   with secret and error of uniform coefficients in the *b* digits. At a level, ν*d* is at least
   the dimension that the Lattice Estimator's attacks need to cost 2<sup>λ</sup> on one
   instance, from a table that `tools/mlwe_bounds.py` computes, which counts a module instance as
   an LWE instance of dimension ν*d*, as is usual. A commitment has 2<sup>*r*</sup> masks that
   share **A**′<sub>1</sub>: a proof that reduces them to one instance by a hybrid argument loses
   up to *r* bits, which the table does not add.

## Security levels

`Security::bits128()`, the default, and `Security::bits100()`:

| condition | 128 bits | 100 bits |
|---|---|---|
| Module-SIS of every matrix, core-SVP 2<sup>0.292β</sup> | block size β ≥ 439 | β ≥ 343 |
| knowledge error of an opening | at most 2<sup>−128</sup> | at most 2<sup>−100</sup> |
| field 𝔽<sub>*q*<sup>*K*</sup></sub> at a 32-bit modulus | *K* = 8 | *K* = 4 or 8 |
| with masks: Module-LWE of the masks, core-SVP | at least 2<sup>128</sup> | at least 2<sup>100</sup> |
| with masks: their statistical errors (`Hiding::lambda`) | at most 2<sup>−128</sup> | at most 2<sup>−100</sup> |

A Module-SIS instance is admitted only if an instance that the Lattice Estimator costed covers it:
the same modulus, at most its rows, at least its bound and at least its columns, at a cost that
meets the level under both the GSA and the LGSA, each the least over a grid of the column counts
that the attack uses (`docs/parameters.md`, "Module-SIS: the costed instances"). The Module-LWE
dimensions come from a table of the estimator, at the largest modulus of each bit length
(`tools/mlwe_bounds.py`). Core-SVP counts one call to a sieve in dimension β and leaves out its
polynomial factors and memory: these are estimates, not proofs. With a quantum sieve the cost is
2<sup>0.265β</sup>, about 116 and 91 bits at the two levels. The knowledge error is exact, in
integers, for the schedule of each opening. `docs/parameters.md` gives the conditions, the tables
and the derived parameter sets.

Against these levels, the paper's parameters (Section 5.1: *q* = 2<sup>32</sup> − 99, *K* = 4,
*d* = 1024, *b* = 16, ω = 16, heights 1) are a 100-bit set: the ring switching alone loses
2<sup>−117</sup> in 𝔽<sub>*q*<sup>4</sup></sub>, which has 2<sup>128</sup> elements.

## The shape of the reduced basis (fixed in 0.3.0)

The levels of version 0.2.0 read a table of Module-SIS bounds that the Lattice Estimator computed
with its default model of a reduced basis, the geometric series assumption (GSA), over at most 8*N*
columns for *N* rows. Under the GSA a wider attack costs more, so the table held for a matrix of any
width. The same estimator (commit 6876cd0) has a second model, the LGSA (`red_shape_model="lgsa"`),
for the L-shaped profile of reduced q-ary bases, under which a wider attack can cost less, since the
unit vectors at the end of the basis stay short. Costed with it (ADPS16 classical,
`SIS.lattice.cost_zeta` with no ignored columns, the least over a grid of column counts up to the
matrix's own width, the real modulus), the binding of **A** in seven instances of 0.2.0's
benchmarked choices fell below the level:

| choices (`docs/performance.md`) | **A**: rows, bound, columns | GSA | LGSA | level |
|---|---|---|---|---|
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables, first iteration | 768, 1,572,768, 524,288 | 104.54 | 72.12 | 100 |
| the same, second iteration | 768, 1,572,768, 262,144 | 104.54 | 75.92 | 100 |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables, with the tail | 768, 480,480, 262,144 | 127.31 | 91.98 | 100 |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables, with the tail | 1,024, 3,595,008, 720,896 | 134.90 | 96.07 | 128 |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables, first iteration | 768, 8,668,096, 786,432 | 138.70 | 100.45 | 128 |
| the same, second iteration | 768, 8,668,096, 262,144 | 138.70 | 107.16 | 128 |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables, with the tail | 768, 4,643,552, 1,048,576 | 152.13 | 107.46 | 128 |

The costs are log<sub>2</sub> of the core-SVP cost, from this version's costing
(`tools/sis_costed.jsonl`), which gives the values that 0.2.0's note listed. Version 0.3.0 decides
Module-SIS by costed instances only, each under both models at its own width, and refuses these
seven. The rules then take other choices for those five openings, with taller matrices **A**, whose
instances are covered at these costs (the dearest costed instance that covers each):

| choices (`docs/performance.md`) | 0.3.0: *d*, *b*, ω, *n*<sub>A</sub> | **A**: rows, bound, columns | covered at | level |
|---|---|---|---|---|
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables, first iteration | 256, 16, 18, 5 | 1,280, 5,033,088, 262,144 | 129.36 | 100 |
| the same, second iteration | | 1,280, 5,033,088, 262,144 | 129.36 | 100 |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables, with the tail | 256, 4, 17, 4 | 1,024, 371,280, 262,144 | 138.41 | 100 |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables, with the tail | 256, 8, 24, 5 | 1,280, 3,595,008, 720,896 | 128.77 | 128 |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables, first iteration | 256, 16, 24, 4 | 1,024, 6,710,784, 393,216 | 160.02 | 128 |
| the same, second iteration | | 1,024, 6,710,784, 262,144 | 165.56 | 128 |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables, with the tail | 256, 8, 24, 4 | 1,024, 3,595,008, 524,288 | 160.02 | 128 |

Every other instance of these schedules is covered too (`docs/parameters.md` gives each set's
least margin). The proofs grow by at most 1.8% (85,824 to 87,360 B), and the three commitments
whose ring degree doubles double too (520 to 1,032 B and 776 to 1,544 B): `docs/performance.md`
compares the times.

Both models are heuristics about reduced bases. The LGSA follows the profile that wide q-ary
lattices have and is the more conservative of the two for wide matrices, and the GSA for narrow
ones, so a level asks both.

**What is not covered.** The costed instances cover the choices of the parameter sets of
`docs/parameters.md`. For another size, modulus or level the rules find choices only where costed
instances cover every instance of a schedule, and fail otherwise, with an error that points to
`docs/parameters.md`: such inputs need their instances costed first (the commands are there). A cost
is the least over a grid of column counts (ratio 1.2), not over every count, and under the GSA over
at most 16*N* columns. Finer grids for the 36 instances within 3 bits of their levels
(`tools/sis_grid_check.py`) lower one least by 0.29 bits, and every instance keeps its levels. Where
the estimator finds both costs infinite, for 17 instances of the final commitments' **A** at bounds
of 4 to 32, the cost of Euclidean SIS at the bound times *m*<sup>1/2</sup> for *m* columns stands
in, 762.70 to 1,631.99 bits: a lower estimate in the estimator's own model, not a proof. The 208
instances for which the estimator gave no cost count as failing, and the 10 whose Euclidean cost is
infinite too are refused, which can only rule choices out. Five of the 91 sets were not settled when
the loop that chose the instances stopped (`docs/parameters.md`): their choices are covered, but
they may not be the smallest proofs that more costed instances would allow.

## Deviations from the paper that bear on security

The crate documentation (`src/lib.rs`) lists every deviation. Those that bear on security:

- **The partial evaluations of Section 3.2.** The paper checks them by two linear combinations,
  which do not bind them to the committed polynomial (Dao et al., Akita, ePrint 2026/1983,
  Appendix J.1). Here a ring-switching sumcheck binds them (`partials`).
- **The reduction between iterations (Section 4.5).** The paper sends partial evaluations of the
  next witness and checks them by the same two linear combinations as its Section 3.2 (its Eq.
  (24) and (26)). Those do not bind them: for *K* > 2 a false set of partial evaluations passes
  both. Akita's Appendix J.1 shows this for Section 3.2, and its argument applies to Section 4.5
  unchanged (our reading, not stated there). Here every iteration commits its next witness as
  Section 3.1 commits a polynomial over the field, and the claim on it follows exactly from
  Theorem 2 (`iteration`).
- **The digit set of the range check.** The paper's Eq. (23) runs over {−*b* + 1, …, *b* − 1}. Here
  it runs over the *b* balanced digits, which hold every honest digit. Two range-checked digits
  then differ by at most *b* − 1, the bound that **B** and **D** take, where the paper's Lemma 8
  states 2*b*.
- **The knowledge error of a round.** The paper's Lemma 4 prints |*S*<sub>*i*</sub>|<sup>ℓ<sub>*i*</sub></sup>
  in its denominator. The source it cites gives ℓ(*k* − 1)/|*S*| for an ℓ-coordinate-wise
  *k*-special sound round, the bound the levels use for the fold: 2<sup>*r*</sup>/|𝒞|.

## Randomness

Without masks, `commit`, `prove` and `verify` draw no randomness: given the choices, every word
is deterministic, and the prover's seed is not used. With masks the prover's secret 32-byte seed
feeds the PRG streams of the commitment's randomness and masking rows, and of the masked fold and
its rejection sampling (`docs/encodings.md`). Every commitment and every opening needs a fresh
seed: an opening of the same state with a reused seed repeats its masks. A masked commitment
opens once, and a second opening of its state, or of a clone, is refused. No zeroization is
performed: the polynomial and the prover's state stay in memory until the caller drops them.

## Input validation

- `HachiPcs::new` refuses choices that `params::check` refuses (a ring degree that is not a power
  of two divisible by 2*K*, a base outside [3, min(*q*, 256)], ω = 0 or above (*q* − 1)/2,
  heights outside [1, 1024], more iterations than allowed, *q* ≢ 5 (mod 8), masks out of their
  ranges, and with a level the conditions of `security::check_choices`), and kafes-math refuses a
  modulus that is not a prime below 2<sup>63</sup>. The schedules of an opening keep to the level,
  or the opening fails with an error. Layouts have at most 2<sup>48</sup> ring elements
  (`params::MAX_TABLE_VARS`).
- The commitments refuse inputs of a length that is not a power of two of the required size, and
  the openings points and weights of the wrong length, states of another kind and second openings
  of masked commitments.
- The decoders refuse every input that the encoders do not produce: another version or length, a
  residue not below *q*, a digit outside the digit set, non-zero padding. The verifier checks the
  counts of a proof's header against the schedule that it derives itself, the number of
  iterations before anything else, and the statement binds the choices, the level and the tail
  (`docs/encodings.md`).
- **The cost of verification grows with the statement.** A verifier forms weights of
  2<sup>*r*</sup> + 2<sup>*m*</sup> ring elements for an object of 2<sup>*r*+*m*</sup> ring elements,
  as the protocol needs, and refuses a proof of another schedule before it forms them. A verifier
  that takes the number of variables or the length of a vector from untrusted input must bound it
  first: up to the limit of 2<sup>48</sup> ring elements, a statement chosen with a matching proof
  can still ask for gigabytes.

## Reporting a vulnerability

See [SECURITY.md](https://github.com/etairi/kafes/blob/main/SECURITY.md): private vulnerability
reporting on GitHub.
