# kafes-greyhound: Parameters

Part of the documentation of kafes-greyhound, whose
[README](https://github.com/etairi/kafes/blob/main/greyhound/README.md) gives the overview.

The parameters of a commitment depend on the modulus *q*, the number ℓ of ring elements of the
polynomial, whose degree is below 64ℓ, and the security level. `PublicParams::new` chooses them
by the rule of this file, which starts from the reference implementation's (`init_polcomctx` in
`greyhound.c` of `lattice-dogs/labrador` at 8b6626b), and the verifier checks the ranks against
each proof's stated norm. This file gives the levels, the rule, the parameter sets it gives and
its limits. `docs/security.md` says what the parameters guarantee, and `docs/encodings.md` how
they are encoded.

## The modulus

Any prime *q* ≡ 5 (mod 8) with 2<sup>16</sup> < *q* < 2<sup>62</sup>. Then *X*<sup>64</sup> + 1
splits into two irreducible factors modulo *q*, short elements of *R*<sub>*q*</sub> are
invertible (`docs/security.md`), and centred values, digits and their sums stay within `i64`.
jali's LaBRADOR takes the same moduli. The reference uses the moduli 2<sup>*L*</sup> − *c* below
2<sup>*L*</sup> for its `LOGQ` = *L*, for example 2<sup>32</sup> − 99 and 2<sup>56</sup> − 27. The rule
finds parameters from 20 bits on (see Limits).

## Levels

A `Security` sets the slack *s*, the root Hermite factor δ of the commitments' Module-SIS
estimate, jali's policy for the levels of its LaBRADOR proof, and the challenges. A level of λ
bits (`Security::bits`) takes, for the BKZ block size *b* = ⌈λ/0.292⌉ of the core-SVP model:

| `Security` | *s* | δ | jali's block size | challenges | *T* | ‖*c*‖<sup>2</sup> | columns |
|---|---|---|---|---|---|---|---|
| `bits128()`, the default | √(337/30) ≈ 3.35 | δ<sub>0</sub>(439) ≈ 1.003732 | 439 | heavy | 17.5 | 101 | up to 5,556 |
| `bits100()` | √(337/30) | δ<sub>0</sub>(343) | 346 | the reference's | 14 | 64 | up to 2<sup>21.15</sup> |
| `bits(λ)` | √(337/30) | δ<sub>0</sub>(*b*) | max(*b*, 346) | the reference's if they cover 2<sup>12</sup> columns, else heavy | | | |
| `REFERENCE` | 2 | 1.00444 | 439 | the reference's | 14 | 64 | up to 2<sup>21.15</sup> |

δ<sub>0</sub>(*b*) is Chen's formula for BKZ (`Security::delta_for_block_size`). The columns are
those for which *r*/|*C*| ≤ 2<sup>−λ</sup> (`Security::challenges_suffice`), with |*C*| ≈
2<sup>140.44</sup> for the heavy set and 2<sup>121.15</sup> for the reference's (`docs/security.md`).
`REFERENCE` reproduces the reference's parameters with `Params::derive_first`, for comparisons
only. The tail (module `tail`) takes λ as an argument and uses `Security::bits(λ)`.

## The rule

With *L* the bit length of *q*, *N* = 64, and *T* and ‖*c*‖ the challenges' bound on the operator
norm and their norm, `Params::derive` does the following for each expansion factor *f* = 2, …,
16. The polynomial's coefficients are split into *f* digits of base 2<sup>*b*</sup> with *b* =
⌈*L*/*f*⌉, so that every digit has at most *b* bits. For the inner rank κ = 1, …, 32, with

- *m* = round(√(ℓ(κ + 1)/2)) ring elements per column and *n* = ⌈ℓ/*m*⌉ columns, as the reference,
- *S*<sub>*f*</sub> the sum over the *f* digits of the largest square each can take for a
  coefficient of at most (*q* − 1)/2 (`Digits::square_bound`): 2<sup>2(*b*−1)</sup> for the low
  digits, and the square of the top digit's bound,
- *v*<sub>*z*</sub> = ‖*c*‖<sup>2</sup>*nS*<sub>*f*</sub>/*f*, which bounds the mean second moment of the
  coefficients of the amortized opening *z* = Σ<sub>*i*</sub> *c*<sub>*i*</sub>ŝ<sub>*i*</sub> for any
  polynomial,
- *b*<sub>*u*</sub> = max(round(log<sub>2</sub>(4*v*<sub>*z*</sub>)/4), ⌈*L*/16⌉) and *f*<sub>*u*</sub> =
  round(*L*/*b*<sub>*u*</sub>),
- the bound β<sup>2</sup> = *N*\[(2<sup>2*b*<sub>*u*</sub></sup>/4 + *v*<sub>*z*</sub>/2<sup>2*b*<sub>*u*</sub></sup> +
  √*v*<sub>*z*</sub>/2<sup>*b*<sub>*u*</sub></sup> + 1/4)*mf* + (2<sup>2*b*<sub>*u*</sub></sup>(*f*<sub>*u*</sub> − 1) +
  2<sup>2(*L* − (*f*<sub>*u*</sub> − 1)*b*<sub>*u*</sub>)</sup>)/12 · κ*n* + *S*<sub>*w*</sub>*n*\], with
  *S*<sub>*w*</sub> the same sum for the *f*<sub>*u*</sub> digits of the evaluations *w*<sub>*i*</sub>,

it takes the first κ for which Module-SIS of rank κ is hard for 6*Ts*2<sup>*b*<sub>*u*</sub></sup>β ·
1.05 (`BOUND_MARGIN`) and the level's challenges cover the *n* columns, and the first
κ<sub>1</sub> for which Module-SIS is hard for 2*s*β · 1.05. "Hard" is the estimate of the next
section. Of the factors with such ranks, it takes the one whose proof jali's planner predicts the
smallest (`Params::predicted_proof_bytes`: the front end's bytes and
`jali_labrador::predicted_proof_bytes` for the bound β<sup>2</sup>), then the smaller commitment,
then the smaller *f*. Factors whose β exceeds 64 times the smallest are not predicted: they never
win, and jali's planner takes up to minutes on their norms. Neither are factors whose witness
exceeds jali's statements (2<sup>24</sup> coefficients).

The polynomial fills *n* columns of *m* ring elements (the last zero-padded), each decomposed
into *f* digits of base 2<sup>*b*</sup>. The inner commitments and the evaluations
*w*<sub>*i*</sub> are decomposed into *f*<sub>*u*</sub> digits of base 2<sup>*b*<sub>*u*</sub></sup>,
and the amortized opening *z* into two, *z* = *z*<sub>0</sub> + 2<sup>*b*<sub>*u*</sub></sup>*z*<sub>1</sub>.

**The bound.** Its first term bounds the expected squared norm of *z*<sub>0</sub> and
*z*<sub>1</sub> over the challenges for any polynomial: E‖*cs*‖<sup>2</sup> =
‖*c*‖<sup>2</sup>‖*s*‖<sup>2</sup> for challenges whose distribution the automorphisms *X* ↦
*X*<sup>*k*</sup> preserve (both sets'), the digits of *z*<sub>0</sub> are at most
2<sup>*b*<sub>*u*</sub>−1</sup>, and |*z*<sub>1</sub>| ≤ (|*z*| + 2<sup>*b*<sub>*u*</sub>−1</sup>)/2<sup>*b*<sub>*u*</sub></sup>.
The digits of *z*<sub>0</sub> reach that largest value for every challenge when the polynomial's
digits are odd multiples of 2<sup>*b*<sub>*u*</sub>−1</sup> and *n* and the number of odd
coefficients of a challenge (33 for the heavy set) are odd: with the uniform value
2<sup>2*b*<sub>*u*</sub></sup>/12 in its place, the accepted norms of such a polynomial at 128 bits,
*q* = 2<sup>48</sup> − 59 and degree 2<sup>16</sup> reached 1.149 times the bound, above the margin,
and passed only by the slack of the discrete ranks. The second term is the
expected squared norm of the decomposed inner commitments when they are uniform, which they are
taken to be for a polynomial chosen without regard to the public matrices. The third is the
largest squared norm of the decomposed evaluations.

**Retries.** The norm fluctuates around its expectation with the challenges: for polynomials
whose digit vectors are close to constant, ‖*z*‖<sup>2</sup> is dominated by |Σ<sub>*i*</sub>
*c*<sub>*i*</sub>(ζ)|<sup>2</sup> at the two roots ζ closest to 1, which is close to exponentially
distributed. The prover checks the ranks against the actual norm and takes the next attempt
number, which gives new challenges, while it fails, up to 64 attempts (`params::ATTEMPTS`), and
returns `Error::Parameter` if all fail. No bound on that probability is proven. In the tests
and probes below no attempt failed.

`Params::with_expansion` runs the rule for a given *f*, and `Params::validate` checks the shape
of parameters, whoever chose them.

**The reference's rule** (`Params::derive_first`) takes *b* = ⌊(*L* + ⌊*f*/2⌋)/*f*⌋, predicts the
norm of uniform polynomials,

β<sup>2</sup> = *N* ⌊⌊(2<sup>2*b*<sub>*u*</sub></sup>/12 + *v*<sub>*z*</sub>/2<sup>2*b*<sub>*u*</sub></sup>)*mf*⌋ +
(2<sup>2*b*<sub>*u*</sub></sup>(*f*<sub>*u*</sub> − 1) + 2<sup>2(*L* − (*f*<sub>*u*</sub> − 1)*b*<sub>*u*</sub>)</sup>)/12 ·
(κ + 1)*n*⌋

with *v*<sub>*z*</sub> = 2<sup>2*b*</sup>/12 · *n*‖*c*‖<sup>2</sup> and *b*<sub>*u*</sub> =
round(log<sub>2</sub>(12*v*<sub>*z*</sub>)/4), with the margin 1.01 (`NORM_MARGIN`), and takes the
first *f* = 2, …, 8 for which both ranks exist. Its prediction is too low for polynomials whose
digits are larger than uniform ones. In version 0.1, with digits at their largest values, the
norm reached 1.30 times the prediction at *q* = 2<sup>32</sup> − 99 and 2.60 times at 2<sup>62</sup> −
171, and the verifier rejected honest proofs at 2<sup>32</sup> − 99 with degree 2<sup>16</sup> (2 of 3
points) and 2<sup>20</sup> (1 of 3, and 2 of 3 with random signs), and at 2<sup>62</sup> − 171 with
degree 2<sup>20</sup> (1 of 3). For *f* with *fb* < *L* the top digit has more than *b* bits, which
the prediction does not count. At 48 to 62 bits its first *f*
is often 2, with digits of 24 to 31 bits, norms of millions, and proofs that jali makes slowly
(26.3 s against 0.50 s with *f* = 3 at 2<sup>48</sup> − 59 and degree 2<sup>16</sup>, in version 0.1).

## Hardness

Module-SIS of rank *k* over *R*<sub>*q*</sub> counts as hard for the Euclidean bound *B* when

log<sub>2</sub> *B* < min(log<sub>2</sub> *q*, 2√(64*k* · log<sub>2</sub> *q* · log<sub>2</sub> δ)),

the length of the shortest vector that lattice reduction of root Hermite factor δ finds in the
best sublattice (the reference's `sis_secure`, with the exact log<sub>2</sub> *q* where the
reference uses *L*). Core-SVP costs a block size *b* at 2<sup>0.292*b*</sup> classically and
2<sup>0.265*b*</sup> with a quantum sieve. These are heuristic estimates (`docs/security.md`).

## The parameter sets at 128 bits

`Security::bits128()`, from `cargo run --release -p kafes-greyhound --example params -- 128`: the
parameters, the bound β, and the sizes. The proof's size is the front end's bytes plus jali's
prediction of its LaBRADOR proof for the bound, which jali's planner gives before any proof
exists. An actual proof's statement takes the witness's own norm, below the bound, and the
proofs of `benches/greyhound.rs` are within a few percent of the prediction
(`docs/performance.md`).

| *q* | degree | *m* | *n* | *f* | *b* | *f*<sub>*u*</sub> | *b*<sub>*u*</sub> | κ | κ<sub>1</sub> | β | commitment | proof (predicted) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2<sup>32</sup> − 99 | 2<sup>10</sup> | 9 | 2 | 16 | 2 | 11 | 3 | 10 | 4 | 624 | 1,024 B | 36,673 B |
| 2<sup>32</sup> − 99 | 2<sup>12</sup> | 21 | 4 | 8 | 4 | 8 | 4 | 13 | 5 | 1,607 | 1,280 B | 44,186 B |
| 2<sup>32</sup> − 99 | 2<sup>16</sup> | 93 | 12 | 7 | 5 | 6 | 5 | 16 | 6 | 6,953 | 1,536 B | 58,297 B |
| 2<sup>32</sup> − 99 | 2<sup>20</sup> | 384 | 43 | 8 | 4 | 6 | 5 | 17 | 7 | 14,339 | 1,792 B | 64,814 B |
| 2<sup>32</sup> − 99 | 2<sup>21</sup> | 614 | 54 | 4 | 8 | 5 | 7 | 22 | 8 | 44,570 | 2,048 B | 65,751 B |
| 2<sup>32</sup> − 99 | 2<sup>23</sup> | 1,254 | 105 | 5 | 7 | 5 | 7 | 23 | 8 | 58,946 | 2,048 B | 69,856 B |
| 2<sup>32</sup> − 99 | 2<sup>25</sup> | 2,455 | 214 | 10 | 4 | 5 | 6 | 22 | 9 | 66,721 | 2,304 B | 72,597 B |
| 2<sup>48</sup> − 59 | 2<sup>10</sup> | 10 | 2 | 5 | 10 | 7 | 7 | 12 | 4 | 6,169 | 1,536 B | 40,671 B |
| 2<sup>48</sup> − 59 | 2<sup>12</sup> | 20 | 4 | 7 | 7 | 8 | 6 | 11 | 4 | 4,729 | 1,536 B | 51,527 B |
| 2<sup>48</sup> − 59 | 2<sup>16</sup> | 82 | 13 | 8 | 6 | 8 | 6 | 12 | 4 | 9,572 | 1,536 B | 61,036 B |
| 2<sup>48</sup> − 59 | 2<sup>20</sup> | 339 | 49 | 9 | 6 | 8 | 6 | 13 | 5 | 23,628 | 1,920 B | 67,011 B |
| 2<sup>48</sup> − 59 | 2<sup>21</sup> | 543 | 61 | 5 | 10 | 6 | 8 | 17 | 6 | 94,389 | 2,304 B | 69,188 B |
| 2<sup>48</sup> − 59 | 2<sup>23</sup> | 991 | 133 | 10 | 5 | 8 | 6 | 14 | 5 | 39,304 | 1,920 B | 73,091 B |
| 2<sup>48</sup> − 59 | 2<sup>25</sup> | 1,983 | 265 | 12 | 4 | 8 | 6 | 14 | 6 | 54,911 | 2,304 B | 75,133 B |
| 2<sup>56</sup> − 27 | 2<sup>10</sup> | 8 | 2 | 14 | 4 | 14 | 4 | 7 | 3 | 1,121 | 1,344 B | 45,396 B |
| 2<sup>56</sup> − 27 | 2<sup>12</sup> | 19 | 4 | 7 | 8 | 9 | 6 | 10 | 4 | 7,077 | 1,792 B | 55,423 B |
| 2<sup>56</sup> − 27 | 2<sup>16</sup> | 78 | 14 | 9 | 7 | 9 | 6 | 11 | 4 | 14,382 | 1,792 B | 63,620 B |
| 2<sup>56</sup> − 27 | 2<sup>20</sup> | 326 | 51 | 10 | 6 | 9 | 6 | 12 | 5 | 29,390 | 2,240 B | 71,275 B |
| 2<sup>56</sup> − 27 | 2<sup>21</sup> | 543 | 61 | 5 | 12 | 6 | 9 | 17 | 6 | 246,925 | 2,688 B | 71,964 B |
| 2<sup>56</sup> − 27 | 2<sup>23</sup> | 887 | 148 | 16 | 4 | 11 | 5 | 11 | 5 | 34,837 | 2,240 B | 75,967 B |
| 2<sup>56</sup> − 27 | 2<sup>25</sup> | 2,290 | 229 | 5 | 12 | 6 | 10 | 19 | 7 | 622,552 | 3,136 B | 78,965 B |
| 2<sup>62</sup> − 171 | 2<sup>10</sup> | 8 | 2 | 11 | 6 | 12 | 5 | 8 | 3 | 2,408 | 1,488 B | 50,458 B |
| 2<sup>62</sup> − 171 | 2<sup>12</sup> | 19 | 4 | 7 | 9 | 9 | 7 | 10 | 3 | 9,217 | 1,488 B | 59,253 B |
| 2<sup>62</sup> − 171 | 2<sup>16</sup> | 82 | 13 | 6 | 11 | 8 | 8 | 12 | 4 | 39,410 | 1,984 B | 67,077 B |
| 2<sup>62</sup> − 171 | 2<sup>20</sup> | 326 | 51 | 9 | 7 | 9 | 7 | 12 | 4 | 39,354 | 1,984 B | 73,728 B |
| 2<sup>62</sup> − 171 | 2<sup>21</sup> | 543 | 61 | 5 | 13 | 6 | 10 | 17 | 6 | 450,148 | 2,976 B | 76,063 B |
| 2<sup>62</sup> − 171 | 2<sup>23</sup> | 1,145 | 115 | 4 | 16 | 6 | 11 | 19 | 7 | 1,121,738 | 3,472 B | 80,594 B |
| 2<sup>62</sup> − 171 | 2<sup>25</sup> | 1,983 | 265 | 7 | 9 | 8 | 8 | 14 | 5 | 216,895 | 2,480 B | 82,494 B |

## The parameter sets at 100 bits

`Security::bits100()`, from the same example with the argument `100`:

| *q* | degree | *m* | *n* | *f* | *b* | *f*<sub>*u*</sub> | *b*<sub>*u*</sub> | κ | κ<sub>1</sub> | β | commitment | proof (predicted) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2<sup>32</sup> − 99 | 2<sup>10</sup> | 10 | 2 | 6 | 6 | 6 | 5 | 12 | 4 | 2,208 | 1,024 B | 31,697 B |
| 2<sup>32</sup> − 99 | 2<sup>12</sup> | 19 | 4 | 8 | 4 | 8 | 4 | 10 | 4 | 1,376 | 1,024 B | 39,080 B |
| 2<sup>32</sup> − 99 | 2<sup>16</sup> | 82 | 13 | 8 | 4 | 8 | 4 | 12 | 5 | 3,764 | 1,280 B | 51,648 B |
| 2<sup>32</sup> − 99 | 2<sup>20</sup> | 362 | 46 | 7 | 5 | 6 | 5 | 15 | 6 | 15,594 | 1,536 B | 57,228 B |
| 2<sup>32</sup> − 99 | 2<sup>21</sup> | 558 | 59 | 4 | 8 | 5 | 7 | 18 | 7 | 39,599 | 1,792 B | 58,223 B |
| 2<sup>32</sup> − 99 | 2<sup>23</sup> | 1,024 | 128 | 13 | 3 | 6 | 5 | 15 | 6 | 24,341 | 1,536 B | 61,993 B |
| 2<sup>32</sup> − 99 | 2<sup>25</sup> | 2,346 | 224 | 5 | 7 | 5 | 7 | 20 | 8 | 84,167 | 2,048 B | 64,706 B |
| 2<sup>48</sup> − 59 | 2<sup>10</sup> | 9 | 2 | 6 | 8 | 8 | 6 | 9 | 3 | 3,095 | 1,152 B | 36,650 B |
| 2<sup>48</sup> − 59 | 2<sup>12</sup> | 17 | 4 | 9 | 6 | 10 | 5 | 8 | 3 | 2,658 | 1,152 B | 46,345 B |
| 2<sup>48</sup> − 59 | 2<sup>16</sup> | 75 | 14 | 7 | 7 | 8 | 6 | 10 | 4 | 9,698 | 1,536 B | 54,189 B |
| 2<sup>48</sup> − 59 | 2<sup>20</sup> | 314 | 53 | 8 | 6 | 8 | 6 | 11 | 4 | 20,865 | 1,536 B | 60,392 B |
| 2<sup>48</sup> − 59 | 2<sup>21</sup> | 496 | 67 | 5 | 10 | 6 | 8 | 14 | 5 | 84,970 | 1,920 B | 61,885 B |
| 2<sup>48</sup> − 59 | 2<sup>23</sup> | 849 | 155 | 14 | 4 | 10 | 5 | 10 | 4 | 27,402 | 1,536 B | 64,385 B |
| 2<sup>48</sup> − 59 | 2<sup>25</sup> | 1,916 | 274 | 7 | 7 | 7 | 7 | 13 | 5 | 96,561 | 1,920 B | 66,672 B |
| 2<sup>56</sup> − 27 | 2<sup>10</sup> | 8 | 2 | 7 | 8 | 9 | 6 | 8 | 3 | 4,138 | 1,344 B | 39,168 B |
| 2<sup>56</sup> − 27 | 2<sup>12</sup> | 16 | 4 | 10 | 6 | 11 | 5 | 7 | 3 | 2,863 | 1,344 B | 49,294 B |
| 2<sup>56</sup> − 27 | 2<sup>16</sup> | 68 | 16 | 10 | 6 | 11 | 5 | 8 | 3 | 8,127 | 1,344 B | 60,226 B |
| 2<sup>56</sup> − 27 | 2<sup>20</sup> | 300 | 55 | 10 | 6 | 9 | 6 | 10 | 4 | 27,001 | 1,792 B | 65,243 B |
| 2<sup>56</sup> − 27 | 2<sup>21</sup> | 462 | 71 | 6 | 10 | 7 | 8 | 12 | 5 | 90,683 | 2,240 B | 66,902 B |
| 2<sup>56</sup> − 27 | 2<sup>23</sup> | 810 | 162 | 15 | 4 | 11 | 5 | 9 | 4 | 28,946 | 1,792 B | 70,704 B |
| 2<sup>56</sup> − 27 | 2<sup>25</sup> | 1,916 | 274 | 7 | 8 | 7 | 8 | 13 | 5 | 169,145 | 2,240 B | 72,602 B |
| 2<sup>62</sup> − 171 | 2<sup>10</sup> | 8 | 2 | 8 | 8 | 10 | 6 | 7 | 3 | 4,130 | 1,488 B | 38,965 B |
| 2<sup>62</sup> − 171 | 2<sup>12</sup> | 16 | 4 | 9 | 7 | 12 | 5 | 7 | 3 | 4,146 | 1,488 B | 50,198 B |
| 2<sup>62</sup> − 171 | 2<sup>16</sup> | 68 | 16 | 8 | 8 | 10 | 6 | 8 | 3 | 16,117 | 1,488 B | 61,459 B |
| 2<sup>62</sup> − 171 | 2<sup>20</sup> | 272 | 61 | 16 | 4 | 12 | 5 | 8 | 3 | 15,444 | 1,488 B | 69,271 B |
| 2<sup>62</sup> − 171 | 2<sup>21</sup> | 443 | 74 | 6 | 11 | 8 | 8 | 11 | 4 | 127,034 | 1,984 B | 69,873 B |
| 2<sup>62</sup> − 171 | 2<sup>23</sup> | 887 | 148 | 7 | 9 | 8 | 8 | 11 | 4 | 122,567 | 1,984 B | 73,414 B |
| 2<sup>62</sup> − 171 | 2<sup>25</sup> | 1,774 | 296 | 9 | 7 | 9 | 7 | 11 | 4 | 108,058 | 1,984 B | 74,010 B |

## Against version 0.1

Version 0.1's default (`Security::labrador()`, removed) took the reference's rule with jali's
slack, δ = 1.00444 for the commitments (about 100 bits) and jali's levels at 128 bits. Its
predicted proofs against those of the two levels, from its parameter tables:

| *q* | degree | 0.1: *f* | commitment | proof (predicted) | 128 bits: *f* | commitment | proof (predicted) | 100 bits: *f* | commitment | proof (predicted) |
|---|---|---|---|---|---|---|---|---|---|---|
| 2<sup>32</sup> − 99 | 2<sup>10</sup> | 3 | 1,280 B | 48,898 B | 16 | 1,024 B | 36,673 B | 6 | 1,024 B | 31,697 B |
| 2<sup>32</sup> − 99 | 2<sup>12</sup> | 3 | 1,280 B | 50,978 B | 8 | 1,280 B | 44,186 B | 8 | 1,024 B | 39,080 B |
| 2<sup>32</sup> − 99 | 2<sup>16</sup> | 3 | 1,536 B | 71,895 B | 7 | 1,536 B | 58,297 B | 8 | 1,280 B | 51,648 B |
| 2<sup>32</sup> − 99 | 2<sup>20</sup> | 3 | 1,792 B | 62,442 B | 8 | 1,792 B | 64,814 B | 7 | 1,536 B | 57,228 B |
| 2<sup>32</sup> − 99 | 2<sup>21</sup> | 4 | 1,536 B | 66,747 B | 4 | 2,048 B | 65,751 B | 4 | 1,792 B | 58,223 B |
| 2<sup>32</sup> − 99 | 2<sup>23</sup> | 4 | 1,792 B | 67,923 B | 5 | 2,048 B | 69,856 B | 13 | 1,536 B | 61,993 B |
| 2<sup>32</sup> − 99 | 2<sup>25</sup> | 4 | 1,792 B | 70,695 B | 10 | 2,304 B | 72,597 B | 5 | 2,048 B | 64,706 B |
| 2<sup>48</sup> − 59 | 2<sup>10</sup> | 2 | 3,840 B | 99,142 B | 5 | 1,536 B | 40,671 B | 6 | 1,152 B | 36,650 B |
| 2<sup>48</sup> − 59 | 2<sup>12</sup> | 2 | 3,840 B | 105,271 B | 7 | 1,536 B | 51,527 B | 9 | 1,152 B | 46,345 B |
| 2<sup>48</sup> − 59 | 2<sup>16</sup> | 2 | 3,840 B | 100,651 B | 8 | 1,536 B | 61,036 B | 7 | 1,536 B | 54,189 B |
| 2<sup>48</sup> − 59 | 2<sup>20</sup> | 2 | 3,840 B | 76,341 B | 9 | 1,920 B | 67,011 B | 8 | 1,536 B | 60,392 B |
| 2<sup>48</sup> − 59 | 2<sup>21</sup> | 2 | 3,840 B | 79,562 B | 5 | 2,304 B | 69,188 B | 5 | 1,920 B | 61,885 B |
| 2<sup>48</sup> − 59 | 2<sup>23</sup> | 3 | 3,072 B | 74,602 B | 10 | 1,920 B | 73,091 B | 14 | 1,536 B | 64,385 B |
| 2<sup>48</sup> − 59 | 2<sup>25</sup> | 3 | 3,456 B | 83,235 B | 12 | 2,304 B | 75,133 B | 7 | 1,920 B | 66,672 B |
| 2<sup>56</sup> − 27 | 2<sup>10</sup> | 2 | 3,136 B | 89,247 B | 14 | 1,344 B | 45,396 B | 7 | 1,344 B | 39,168 B |
| 2<sup>56</sup> − 27 | 2<sup>12</sup> | 2 | 3,136 B | 82,401 B | 7 | 1,792 B | 55,423 B | 10 | 1,344 B | 49,294 B |
| 2<sup>56</sup> − 27 | 2<sup>16</sup> | 2 | 3,136 B | 92,824 B | 9 | 1,792 B | 63,620 B | 10 | 1,344 B | 60,226 B |
| 2<sup>56</sup> − 27 | 2<sup>20</sup> | 2 | 4,928 B | 82,397 B | 10 | 2,240 B | 71,275 B | 10 | 1,792 B | 65,243 B |
| 2<sup>56</sup> − 27 | 2<sup>21</sup> | 2 | 4,928 B | 88,118 B | 5 | 2,688 B | 71,964 B | 6 | 2,240 B | 66,902 B |
| 2<sup>56</sup> − 27 | 2<sup>23</sup> | 2 | 4,928 B | 88,390 B | 16 | 2,240 B | 75,967 B | 15 | 1,792 B | 70,704 B |
| 2<sup>56</sup> − 27 | 2<sup>25</sup> | 3 | 4,032 B | 86,432 B | 5 | 3,136 B | 78,965 B | 7 | 2,240 B | 72,602 B |
| 2<sup>62</sup> − 171 | 2<sup>10</sup> | 2 | 3,472 B | 98,435 B | 11 | 1,488 B | 50,458 B | 8 | 1,488 B | 38,965 B |
| 2<sup>62</sup> − 171 | 2<sup>12</sup> | 2 | 3,472 B | 90,644 B | 7 | 1,488 B | 59,253 B | 9 | 1,488 B | 50,198 B |
| 2<sup>62</sup> − 171 | 2<sup>16</sup> | 3 | 2,480 B | 92,861 B | 6 | 1,984 B | 67,077 B | 8 | 1,488 B | 61,459 B |
| 2<sup>62</sup> − 171 | 2<sup>20</sup> | 3 | 2,976 B | 74,417 B | 9 | 1,984 B | 73,728 B | 16 | 1,488 B | 69,271 B |
| 2<sup>62</sup> − 171 | 2<sup>21</sup> | 3 | 2,976 B | 80,703 B | 5 | 2,976 B | 76,063 B | 6 | 1,984 B | 69,873 B |
| 2<sup>62</sup> − 171 | 2<sup>23</sup> | 3 | 4,464 B | 82,773 B | 4 | 3,472 B | 80,594 B | 7 | 1,984 B | 73,414 B |
| 2<sup>62</sup> − 171 | 2<sup>25</sup> | 3 | 4,464 B | 90,064 B | 7 | 2,480 B | 82,494 B | 9 | 1,984 B | 74,010 B |

At 128 bits the predicted proofs are 59% smaller to 3.8% larger than version 0.1's at its lower
level, larger only at 2<sup>32</sup> − 99 from degree 2<sup>20</sup> on. Most of the difference at 48
to 62 bits comes from the factor: the best *f* instead of the first.

## The reference's parameter sets

The reference prints its parameters (`print_polcomctx_pp`), and the test
`reference_rule_reproduces_the_reference_parameters` (`src/params/tests.rs`) checks that
`Params::derive_first` with `Security::REFERENCE` gives the same: at `LOGQ` = 32 those of `test_greyhound.c`, and at `LOGQ` =
56 those of its front end alone. Degrees 2<sup>21</sup>, 2<sup>23</sup> and 2<sup>25</sup> are ℓ =
2<sup>15</sup>, 2<sup>17</sup> and 2<sup>19</sup>:

| *q* | degree | *m* | *n* | κ | κ<sub>1</sub> | 2<sup>*b*</sup> | 2<sup>*b*<sub>*u*</sub></sup> | *f* | *f*<sub>*u*</sub> | β | *u*<sub>1</sub> and *u*<sub>2</sub> |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2<sup>32</sup> − 99 | 2<sup>21</sup> | 572 | 58 | 19 | 7 | 2<sup>11</sup> | 2<sup>8</sup> | 3 | 4 | 66300.87 | 3.50 KB |
| 2<sup>32</sup> − 99 | 2<sup>23</sup> | 1086 | 121 | 17 | 6 | 2<sup>8</sup> | 2<sup>7</sup> | 4 | 5 | 43144.83 | 3.00 KB |
| 2<sup>32</sup> − 99 | 2<sup>25</sup> | 2232 | 235 | 18 | 7 | 2<sup>8</sup> | 2<sup>7</sup> | 4 | 5 | 72190.34 | 3.50 KB |
| 2<sup>56</sup> − 27 | 2<sup>21</sup> | 724 | 46 | 31 | 11 | 2<sup>28</sup> | 2<sup>17</sup> | 2 | 3 | 372301181.24 | |
| 2<sup>56</sup> − 27 | 2<sup>23</sup> | 1471 | 90 | 32 | 11 | 2<sup>28</sup> | 2<sup>17</sup> | 2 | 3 | 529011457.92 | |
| 2<sup>56</sup> − 27 | 2<sup>25</sup> | 2941 | 179 | 32 | 11 | 2<sup>28</sup> | 2<sup>17</sup> | 2 | 3 | 746560781.95 | |

The last column is what the reference prints as "Proof size": *u*<sub>1</sub> and
*u*<sub>2</sub> at *L* bits per coefficient, without the LaBRADOR proof.

## Limits

- **Small moduli.** At 17 to 19 bits the rule finds no parameters at either level, for any
  length: from the smallest modulus, 2<sup>16</sup> + 21, `Params::derive` returns
  `Error::Parameter`. At 128 bits it finds them from 21 bits for one ring element, 22 bits for 16
  (where `tests/edges.rs` proves), 24 bits for 2<sup>10</sup> and 27 bits for 2<sup>14</sup>. At 100
  bits from 20 bits for one ring element, 21 bits for 16, 24 bits for 2<sup>10</sup> and 26 bits for
  2<sup>14</sup>. The four moduli of the tables above take every length there.
- **Long polynomials.** `Params::derive` takes ℓ ≤ 2<sup>40</sup> ring elements. Its proofs stop
  where jali's statements do, at 2<sup>24</sup> coefficients of witness: in a scan of powers of 2, at
  ℓ = 2<sup>23</sup> (degree 2<sup>29</sup>) at 2<sup>32</sup> − 99 and 2<sup>24</sup> (degree 2<sup>30</sup>) at
  2<sup>48</sup> − 59, 2<sup>56</sup> − 27 and 2<sup>62</sup> − 171, at both levels. Beyond, it returns
  `Error::Parameter`. `Params::with_expansion` finds ranks further, for commitments without
  proofs: at 128 bits up to ℓ = 2<sup>26</sup> at 2<sup>32</sup> − 99 and 2<sup>28</sup> at 48 to 62
  bits, where the heavy set's 5,556 columns stop it, and at 100 bits up to 2<sup>28</sup> at
  2<sup>32</sup> − 99 and 2<sup>40</sup> from 48 bits. `src/params/tests.rs` runs the rules up to
  2<sup>40</sup>.
- **jali's limits.** jali's statement holds at most 1024 vectors and 2<sup>24</sup> coefficients
  (`jali_labrador::MAX_WITNESS_COEFFICIENTS`). `PublicParams::with_layout` refuses layouts beyond
  these limits.
- **The tail's tables.** The tail takes tables of 2<sup>6</sup> to 2<sup>40</sup> digits, and
  `TailParams::new`, `with_degree` and `sizes` refuse claims whose witnesses, all claims
  together, exceed one statement of jali's. In a scan of 2<sup>32</sup> − 99 and the moduli of
  53.3 and 61.1 bits of the tail's tests, digit bounds 1, 8 and 2<sup>20</sup>, λ = 100 and 128
  and *K* = 4 and 8, one table fit up to 2<sup>31</sup> digits in 28 of the 32 cases with ranks,
  and up to 2<sup>32</sup> in the other 4, all at λ = 100 and *K* = 4 (at 2<sup>32</sup> − 99 the
  bound 2<sup>20</sup> has no ranks for any table). Two tables of 2<sup>30</sup> digits, or four
  of 2<sup>28</sup>, exceed it together at the 53.3-bit modulus, bound 8 and λ = 128. Where
  `usize` has 32 bits, tables of 2<sup>32</sup> digits or more are refused.
- **Time.** The rule runs jali's planner for each factor that it predicts. The example's 28 cases
  took 39 s at 128 bits and 37 s at 100 bits on the benchmark machine (`docs/performance.md`),
  with one more prediction per case, and a call to `Params::derive` took 0.3 to 3.9 s in the
  probes above (`opt-level` 3 without LTO, the same machine).
