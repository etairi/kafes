# kafes-greyhound: Parameters

Part of the documentation of kafes-greyhound, whose
[README](https://github.com/etairi/kafes/blob/main/greyhound/README.md) gives the overview.

The parameters of a commitment depend on the modulus *q* and the number ℓ of ring elements of
the polynomial, whose degree is below 64ℓ. `PublicParams::new` chooses them by the rule of the
reference implementation (`init_polcomctx` in `greyhound.c` of `lattice-dogs/labrador` at
8b6626b), and the verifier checks the ranks against each proof's stated norm. This file gives the
rule, the security levels it targets and the parameter sets it gives. `docs/security.md` says
what the parameters guarantee, and `docs/encodings.md` how they are encoded.

## The modulus

Any prime *q* ≡ 5 (mod 8) with 2<sup>16</sup> < *q* < 2<sup>62</sup>. Then *X*<sup>64</sup> + 1
splits into two irreducible factors modulo *q*, short elements of *R*<sub>*q*</sub> are
invertible (`docs/security.md`), and centred values, digits and their sums stay within `i64`.
jali's LaBRADOR takes the same moduli. The reference uses the moduli 2<sup>*L*</sup> − *c* below
2<sup>*L*</sup> for its `LOGQ` = *L*, for example 2<sup>32</sup> − 99 and 2<sup>56</sup> − 27.

## The rule

With *L* the bit length of *q*, *N* = 64, τ<sub>1</sub> = 32 and τ<sub>2</sub> = 8 the weights of a
challenge and *T* = 14 its operator-norm bound: for the expansion factor *f* = 2, …, 8 of the
polynomial's decomposition, with the base 2<sup>*b*</sup> for *b* = ⌊(*L* + ⌊*f*/2⌋)/*f*⌋, take the
first inner rank κ = 1, …, 32 for which, with

- *m* = round(√(ℓ(κ + 1)/2)) ring elements per column and *n* = ⌈ℓ/*m*⌉ columns,
- *v*<sub>*z*</sub> = 2<sup>2*b*</sup>/12 · *n*(τ<sub>1</sub> + 4τ<sub>2</sub>), *b*<sub>*u*</sub> =
  round(log<sub>2</sub>(12*v*<sub>*z*</sub>)/4) and *f*<sub>*u*</sub> = round(*L*/*b*<sub>*u*</sub>),
- β<sup>2</sup> = *N* ⌊⌊(2<sup>2*b*<sub>*u*</sub></sup>/12 + *v*<sub>*z*</sub>/2<sup>2*b*<sub>*u*</sub></sup>)*mf*⌋ +
  (2<sup>2*b*<sub>*u*</sub></sup>(*f*<sub>*u*</sub> − 1) + 2<sup>2(*L* − (*f*<sub>*u*</sub> − 1)*b*<sub>*u*</sub>)</sup>)/12 ·
  (κ + 1)*n*⌋, the predicted squared norm of the witness (with the reference's truncations),

Module-SIS of rank κ is hard for the bound 6*Ts*2<sup>*b*<sub>*u*</sub></sup>β · 1.01 (`NORM_MARGIN`,
a deviation: the verifier checks the actual norm, which differs from the prediction by up to
0.1% in the runs measured). Then the outer rank κ<sub>1</sub> = 1, …, 32 is the first for which
Module-SIS is hard for 2*s*β · 1.01, and the first *f* for which both ranks exist is taken. Here
*s* is the slack of the proof of the reduced relation, and "hard" is the estimate of the next
section. The polynomial fills *n* columns of *m* ring elements (the last zero-padded), each
decomposed into *f* digits of base 2<sup>*b*</sup>. The inner commitments and the evaluations
*w*<sub>*i*</sub> are decomposed into *f*<sub>*u*</sub> digits of base 2<sup>*b*<sub>*u*</sub></sup>,
and the amortized opening *z* into two.

`Params::with_expansion` runs the rule for a given *f*, since at large moduli the first *f* is
often 2 with the largest rank tried (for *q* = 2<sup>56</sup> − 27 and degree 2<sup>21</sup>, κ =
32). `Params::validate` checks the shape of parameters, whoever chose them.

## Hardness and security levels

Module-SIS of rank *k* over *R*<sub>*q*</sub> counts as hard for the Euclidean bound *B* when

log<sub>2</sub> *B* < min(log<sub>2</sub> *q*, 2√(64*k* · log<sub>2</sub> *q* · log<sub>2</sub> δ)),

the length of the shortest vector that lattice reduction of root Hermite factor δ finds in the
best sublattice (the reference's `sis_secure`, with the exact log<sub>2</sub> *q* where the
reference uses *L*). The rule and the verifier take δ and the slack *s* from a `Security`:

| `Security` | *s* | δ | BKZ block size | core-SVP, classical | core-SVP, quantum |
|---|---|---|---|---|---|
| `labrador()`, the default | √(337/30) ≈ 3.35 | 1.00444 | 342 | about 100 bits | about 91 bits |
| `REFERENCE` | 2 | 1.00444 | 342 | about 100 bits | about 91 bits |
| δ for λ bits | √(337/30) | δ<sub>0</sub>(⌈λ/0.292⌉) | ⌈λ/0.292⌉ | λ bits | 0.265/0.292 · λ bits |

The block size is the least *b* whose root Hermite factor δ<sub>0</sub>(*b*) (Chen's formula,
`Security::delta_for_block_size`) is at most δ, and core-SVP costs a block size *b* at
2<sup>0.292*b*</sup> classically and 2<sup>0.265*b*</sup> with a quantum sieve. These are heuristic
estimates (`docs/security.md`). jali's levels of the LaBRADOR proof use a block size of at least
439, about 128 bits. `REFERENCE` reproduces the reference's parameters with its slack of 2, which
its own LaBRADOR does not guarantee, for comparisons only.

The tail (module `tail`) takes λ as an argument and uses the third row, with jali's policy at
the block size max(⌈λ/0.292⌉, 346).

## The reference's parameter sets

The reference prints its parameters (`print_polcomctx_pp`), and the test
`reference_rule_reproduces_the_reference_parameters` (`src/params/tests.rs`) checks that
`Security::REFERENCE` gives the same: at `LOGQ` = 32 those of `test_greyhound.c`, and at `LOGQ` =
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

## The default parameter sets

`Security::labrador()`, from `cargo run --release -p kafes-greyhound --example params`: the
parameters, the predicted witness norm β, and the sizes. The proof's size is the front end's
bytes plus jali's prediction of its LaBRADOR proof for the predicted norm, which jali's planner
gives before any proof exists: the proofs of `benches/greyhound.rs` differ from it by up to 2.5%
(71,297 B against 71,895 B at 2<sup>16</sup> and 2<sup>32</sup> − 99, 103,170 B against 100,651 B at
2<sup>16</sup> and 2<sup>48</sup> − 59).

| *q* | degree | *m* | *n* | *f* | *b* | *f*<sub>*u*</sub> | *b*<sub>*u*</sub> | κ | κ<sub>1</sub> | β | commitment | proof (predicted) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2<sup>32</sup> − 99 | 2<sup>10</sup> | 11 | 2 | 3 | 11 | 5 | 7 | 15 | 5 | 4,459 | 1,280 B | 48,898 B |
| 2<sup>32</sup> − 99 | 2<sup>12</sup> | 23 | 3 | 3 | 11 | 5 | 7 | 15 | 5 | 6,400 | 1,280 B | 50,978 B |
| 2<sup>32</sup> − 99 | 2<sup>16</sup> | 99 | 11 | 3 | 11 | 4 | 8 | 18 | 6 | 21,619 | 1,536 B | 71,895 B |
| 2<sup>32</sup> − 99 | 2<sup>20</sup> | 415 | 40 | 3 | 11 | 4 | 8 | 20 | 7 | 51,937 | 1,792 B | 62,442 B |
| 2<sup>32</sup> − 99 | 2<sup>21</sup> | 558 | 59 | 4 | 8 | 5 | 7 | 18 | 6 | 27,716 | 1,536 B | 66,747 B |
| 2<sup>32</sup> − 99 | 2<sup>23</sup> | 1116 | 118 | 4 | 8 | 5 | 7 | 18 | 7 | 43,543 | 1,792 B | 67,923 B |
| 2<sup>32</sup> − 99 | 2<sup>25</sup> | 2290 | 229 | 4 | 8 | 5 | 7 | 19 | 7 | 72,605 | 1,792 B | 70,695 B |
| 2<sup>48</sup> − 59 | 2<sup>10</sup> | 15 | 2 | 2 | 24 | 3 | 14 | 28 | 10 | 18,448,471 | 3,840 B | 99,142 B |
| 2<sup>48</sup> − 59 | 2<sup>12</sup> | 30 | 3 | 2 | 24 | 3 | 14 | 28 | 10 | 22,595,859 | 3,840 B | 105,271 B |
| 2<sup>48</sup> − 59 | 2<sup>16</sup> | 124 | 9 | 2 | 24 | 3 | 14 | 29 | 10 | 39,814,868 | 3,840 B | 100,651 B |
| 2<sup>48</sup> − 59 | 2<sup>20</sup> | 496 | 34 | 2 | 24 | 3 | 15 | 29 | 10 | 19,854,848 | 3,840 B | 76,341 B |
| 2<sup>48</sup> − 59 | 2<sup>21</sup> | 701 | 47 | 2 | 24 | 3 | 15 | 29 | 10 | 23,384,704 | 3,840 B | 79,562 B |
| 2<sup>48</sup> − 59 | 2<sup>23</sup> | 1228 | 107 | 3 | 16 | 4 | 11 | 22 | 8 | 3,805,071 | 3,072 B | 74,602 B |
| 2<sup>48</sup> − 59 | 2<sup>25</sup> | 2455 | 214 | 3 | 16 | 4 | 11 | 22 | 9 | 5,406,699 | 3,456 B | 83,235 B |
| 2<sup>56</sup> − 27 | 2<sup>10</sup> | 14 | 2 | 2 | 28 | 4 | 16 | 23 | 7 | 2,064,128 | 3,136 B | 89,247 B |
| 2<sup>56</sup> − 27 | 2<sup>12</sup> | 28 | 3 | 2 | 28 | 4 | 16 | 23 | 7 | 2,681,914 | 3,136 B | 82,401 B |
| 2<sup>56</sup> − 27 | 2<sup>16</sup> | 113 | 10 | 2 | 28 | 4 | 16 | 24 | 7 | 5,941,295 | 3,136 B | 92,824 B |
| 2<sup>56</sup> − 27 | 2<sup>20</sup> | 520 | 32 | 2 | 28 | 3 | 17 | 32 | 11 | 315,302,462 | 4,928 B | 82,397 B |
| 2<sup>56</sup> − 27 | 2<sup>21</sup> | 735 | 45 | 2 | 28 | 3 | 17 | 32 | 11 | 373,940,686 | 4,928 B | 88,118 B |
| 2<sup>56</sup> − 27 | 2<sup>23</sup> | 1471 | 90 | 2 | 28 | 3 | 17 | 32 | 11 | 529,011,458 | 4,928 B | 88,390 B |
| 2<sup>56</sup> − 27 | 2<sup>25</sup> | 2508 | 210 | 3 | 19 | 4 | 13 | 23 | 9 | 21,728,059 | 4,032 B | 86,432 B |
| 2<sup>62</sup> − 171 | 2<sup>10</sup> | 14 | 2 | 2 | 31 | 4 | 17 | 23 | 7 | 4,570,754 | 3,472 B | 98,435 B |
| 2<sup>62</sup> − 171 | 2<sup>12</sup> | 28 | 3 | 2 | 31 | 4 | 17 | 23 | 7 | 6,349,570 | 3,472 B | 90,644 B |
| 2<sup>62</sup> − 171 | 2<sup>16</sup> | 96 | 11 | 3 | 21 | 5 | 13 | 17 | 5 | 677,142 | 2,480 B | 92,861 B |
| 2<sup>62</sup> − 171 | 2<sup>20</sup> | 395 | 42 | 3 | 21 | 5 | 13 | 18 | 6 | 1,638,410 | 2,976 B | 74,417 B |
| 2<sup>62</sup> − 171 | 2<sup>21</sup> | 558 | 59 | 3 | 21 | 5 | 13 | 18 | 6 | 2,102,299 | 2,976 B | 80,703 B |
| 2<sup>62</sup> − 171 | 2<sup>23</sup> | 1280 | 103 | 3 | 21 | 4 | 14 | 24 | 9 | 122,958,240 | 4,464 B | 82,773 B |
| 2<sup>62</sup> − 171 | 2<sup>25</sup> | 2611 | 201 | 3 | 21 | 4 | 14 | 25 | 9 | 175,180,058 | 4,464 B | 90,064 B |

**Larger moduli.** The paper sets its concrete parameters for *q* ≈ 2<sup>32</sup> (its Section 5),
where the rule takes *f* = 3 or 4. At 48 to 62 bits it often takes *f* = 2, the first factor with
ranks of at most 32, whose digits of 24 to 31 bits give witness norms of millions or more, and at
some lengths a digit count *f*<sub>*u*</sub>
whose top digit is large (2<sup>62</sup> − 171 from degree 2<sup>23</sup> on). jali's LaBRADOR then
proves much more slowly: at 2<sup>48</sup> − 59 and degree 2<sup>16</sup>, 26.3 s against 0.50 s with
*f* = 3 (`docs/performance.md`). `Params::with_expansion` takes another *f*, and the example
compares them with `GREYHOUND_F=f`:

| *q* | degree | *f* of the rule | β | commitment | proof (predicted) | β with *f* = 3 | commitment | proof (predicted) |
|---|---|---|---|---|---|---|---|---|
| 2<sup>48</sup> − 59 | 2<sup>10</sup> | 2 | 18,448,471 | 3,840 B | 99,142 B | 30,958 | 1,536 B | 53,646 B |
| 2<sup>48</sup> − 59 | 2<sup>12</sup> | 2 | 22,595,859 | 3,840 B | 105,271 B | 42,021 | 1,920 B | 64,676 B |
| 2<sup>48</sup> − 59 | 2<sup>16</sup> | 2 | 39,814,868 | 3,840 B | 100,651 B | 104,287 | 1,920 B | 79,976 B |
| 2<sup>48</sup> − 59 | 2<sup>20</sup> | 2 | 19,854,848 | 3,840 B | 76,341 B | 2,239,849 | 3,072 B | 70,687 B |
| 2<sup>48</sup> − 59 | 2<sup>21</sup> | 2 | 23,384,704 | 3,840 B | 79,562 B | 2,661,820 | 3,072 B | 74,955 B |
| 2<sup>56</sup> − 27 | 2<sup>10</sup> | 2 | 2,064,128 | 3,136 B | 89,247 B | 87,082 | 2,240 B | 62,365 B |
| 2<sup>56</sup> − 27 | 2<sup>12</sup> | 2 | 2,681,914 | 3,136 B | 82,401 B | 121,507 | 2,240 B | 74,631 B |
| 2<sup>56</sup> − 27 | 2<sup>16</sup> | 2 | 5,941,295 | 3,136 B | 92,824 B | 338,264 | 2,240 B | 86,936 B |
| 2<sup>56</sup> − 27 | 2<sup>20</sup> | 2 | 315,302,462 | 4,928 B | 82,397 B | 818,694 | 2,688 B | 72,986 B |
| 2<sup>56</sup> − 27 | 2<sup>21</sup> | 2 | 373,940,686 | 4,928 B | 88,118 B | 1,050,590 | 2,688 B | 76,003 B |
| 2<sup>56</sup> − 27 | 2<sup>23</sup> | 2 | 529,011,458 | 4,928 B | 88,390 B | 15,346,075 | 3,584 B | 78,842 B |
| 2<sup>62</sup> − 171 | 2<sup>10</sup> | 2 | 4,570,754 | 3,472 B | 98,435 B | 257,147 | 2,480 B | 80,412 B |
| 2<sup>62</sup> − 171 | 2<sup>12</sup> | 2 | 6,349,570 | 3,472 B | 90,644 B | 332,559 | 2,480 B | 82,691 B |

In every case where the rule takes *f* = 2, *f* = 3 gives a norm 9 to 600 times smaller, a smaller
commitment and a smaller predicted proof. At 2<sup>32</sup> − 99 the rule already takes *f* = 3 or 4,
and *f* = 3 has no ranks of at most 32 from degree 2<sup>21</sup> on.

## Limits

- **Small moduli.** The rule finds no ranks of at most 32 at 17 to 19 bits, for any length: from
  the smallest modulus, 2<sup>16</sup> + 21, `Params::derive` returns `Error::Parameter`. At 20 bits it
  finds them for one ring element, at 21 bits for up to 16 (where `tests/edges.rs` proves), at 24
  bits for 2<sup>10</sup>, and from 26 bits for 2<sup>14</sup>. The four moduli of the tables above take
  every length there.
- **Long polynomials.** `Params::derive` takes ℓ ≤ 2<sup>40</sup> ring elements, and its predicted
  norm, computed in 128 bits, exceeds 2<sup>64</sup> from about ℓ = 2<sup>28.5</sup> at 2<sup>62</sup> − 171
  (`src/params/tests.rs` derives parameters up to 2<sup>40</sup>). In a scan in steps of
  2<sup>1/8</sup>, the rule found ranks of at most 32 up to ℓ = 2<sup>26.75</sup> at 2<sup>32</sup> − 99, and
  up to 2<sup>40</sup> at 2<sup>48</sup> − 59, 2<sup>56</sup> − 27 and 2<sup>62</sup> − 171.
- **jali's limits.** jali's statement holds at most 1024 vectors and 2<sup>24</sup> coefficients
  (`jali::labrador::MAX_WITNESS_COEFFICIENTS`). The default layout of eight vectors reaches that
  at about degree 2<sup>29.5</sup> for 2<sup>32</sup> − 99 and 2<sup>30.7</sup> for 2<sup>48</sup> − 59 and
  2<sup>62</sup> − 171, computed from the parameters. Beyond, committing works, and proving fails with
  `Error::Labrador` when jali's `Statement::new` refuses the dimensions (read from the code: no
  proof of that size was run). `PublicParams::with_layout` refuses layouts beyond these limits.
