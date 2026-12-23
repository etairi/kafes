# kafes-jindo: Parameters

Part of the documentation of kafes-jindo, whose
[README](https://github.com/etairi/kafes/blob/main/jindo/README.md) gives the overview.

kafes-jindo has two security levels: 128 bits (`Security::bits128()`, the default) and 100 bits
(`Security::bits100()`). `JindoParams::preset(field, vars, level)` gives the parameter set of a
field, a number of variables and a level, one of 24 sets whose Module-SIS and Module-LWE
instances the Lattice Estimator costs at the level. `JindoParams::new` takes explicit values
(`Choices`), checks every relation between them and gives no level. The parameters of the tests
and of the examples are toys.

| `PresetField` | *p* = *b*<sup>*k*</sup> + 1 | bits of *p* | levels |
|---|---|---|---|
| `P128K4` | *b* = 2<sup>32</sup> − 80, *k* = 4 | 128 | 100 |
| `P128K8` | *b* = 60256, *k* = 8, the field of the example of the paper's reference implementation | 128 | 100 |
| `P255K8` | *b* = 3611623616, *k* = 8, the field of the paper's reference implementation | 255 | 100, 128 |
| `P512K16` | *b* = 2<sup>32</sup> − 50, *k* = 16 | 512 | 100, 128 |

The sets have *N* = 2<sup>16</sup>, 2<sup>18</sup>, 2<sup>20</sup> and 2<sup>22</sup> coefficients
(`PRESET_VARS`), and open one polynomial at a time (*L* = 1). **A batch of *L* > 1 polynomials at
one point needs parameters of its own**: *m*<sub>0</sub>*L* takes the place of *m*<sub>0</sub> in
the bounds, in the width of the masks and in the Module-SIS bounds, so a preset's moduli do not
cover it. The fields of 128 bits have no set at 128 bits: their knowledge error is at least (*A* +
1) · 2*d*/*p* (below), above 2<sup>−128</sup>. 2<sup>32</sup> − 80 and 2<sup>32</sup> − 50 are the
largest *b* below 2<sup>32</sup> with *b*<sup>*k*</sup> + 1 prime and 2<sup>12</sup> dividing
*b*<sup>*k*</sup>, so that *X*<sup>*d*</sup> + 1 splits into linear factors modulo *p* for *d* up to
2048, as for the other two fields.

Every set has the masks' parameter φ = 16: σ is the least multiple of 16 with ln *M* ≥ 14*T*/σ +
*T*<sup>2</sup>/(2σ<sup>2</sup>) for ln *M* = 14/16 + 1/(2 · 16<sup>2</sup>) = 449/512, so *M* ≈
2.40, the expected number of attempts of Π<sub>Agg</sub>, and the prover gives up after *A* =
⌈λ*M*⌉ + 1 attempts, 242 at 100 bits and 309 at 128 bits. A smaller φ makes the masks narrower
and the proofs smaller, and the attempts more: the same rule with φ = 8 (*M* ≈ 5.80, *A* = 581
and 744) gives sets 0 to 2.1% smaller in commitment plus proof (by the tables, its instances not
costed one by one).

## What a level asks

A level of λ bits asks five things of a parameter set (the module documentation of `security`):

1. **Module-SIS** in the Euclidean norm, at a cost of at least 2<sup>λ</sup>, for [**A** |
   **B**′ | **I**<sub>μ</sub>] over *R*<sub>*q*</sub> (μ*d* rows, (*m*<sub>1</sub> + 1 + ν +
   μ)*d* columns) at `Bounds::sis_inner` = 2*B*′<sub>α</sub>*B*′<sub>*c*</sub>*B*′ = 128*w*<sup>4</sup>*B̄*,
   and for [**D** | **I**<sub>κ</sub>] over *R*<sub>*q*<sub>*o*</sub></sub> (κ*d* rows, (μ*n*<sub>0</sub>
   + κ)*d* columns) at `Bounds::sis_outer` = 2*B*′<sub>α</sub>*B*′<sub>*o*</sub> = 8*wB̄*<sub>*o*</sub>:
   the paper's Theorem 1 at the relation that its Corollary 1 extracts, with *B*<sub>*C*</sub> = *w*
   for challenges of weight *w*.
2. **Module-LWE** of rank ν with secret and error uniform on [−*B*<sub>χ</sub>, *B*<sub>χ</sub>],
   *B*<sub>χ</sub> = *b*, at a cost of at least 2<sup>λ</sup> (Theorem 2). Every commitment shares
   **B**′, so the attacker has as many samples as it wants, and the module instance is costed as an
   LWE instance of dimension ν*d*.
3. **A knowledge error** of at most 2<sup>−λ</sup> (`JindoParams::knowledge_error_bits`).
4. **Statistical errors of hiding** of at most 2<sup>−λ</sup> in all
   (`JindoParams::hiding_error_bits`).
5. Every relation that `JindoParams::new` checks: among them, the Module-SIS bounds below their
   moduli, without which nothing binds.

The bounds are those that the verifier checks, the paper's Theorems 3, 5 and 6 with each term
*x*√*n* rounded up on its own: *B̄* = *n*<sub>0</sub>*w*(*m*<sub>0</sub>*wB* +
σ(√(2(*m*<sub>1</sub> + 1)*d*) + √(2(μ + ν)*d*)) + *B*<sub>*t*</sub>√(μ*d*)) with *B* =
*b*√((*m*<sub>1</sub> + 1)*d*) + *B*<sub>χ</sub>√((μ + ν)*d*) + *B*<sub>*t*</sub>√(μ*d*), and
*B̄*<sub>*o*</sub> = (*m*<sub>0</sub>*w* + 1)((*q*/*B*<sub>*t*</sub>)√(μ*n*<sub>0</sub>*d*) +
*B*<sub>*u*</sub>√(κ*d*)) (the module documentation of `params`).

### Costs: the Lattice Estimator

The costs of items 1 and 2 are the Lattice Estimator's (github.com/malb/lattice-estimator, commit
`6876cd014402e136663b93143283fae37c455ff7`), under the core-SVP model ADPS16 in its classical
mode, 2<sup>0.292β</sup> for the block size β, the model of kafes-greyhound's and kafes-hachi's
levels. **Each instance of each set was costed at its own modulus (the product of its NTT
primes), bound and number of columns**, and the levels rest on these costs:

- Euclidean Module-SIS by the estimator's lattice attack (`SIS.lattice` with `norm=2`, which
  costs the reduction that reaches the root Hermite factor that the bound needs), with the number
  of columns that minimises the cost: every integer within 4 of the real optimum, all the
  columns, and the estimator's own choice (which gave the same block size on every instance).
  With it, the least rank (μ or κ, rows a multiple of *d*) that reaches each level at the set's
  modulus and bound.
- Module-LWE by the six lattice attacks that the estimator's `LWE.estimate` runs once Arora-GB and
  BKW are left out: the primal attack on uSVP, BDD and its two hybrids, the dual attack, and
  MATZOV's dual hybrid. For *b* ≈ 2<sup>32</sup> MATZOV's dual hybrid cannot be evaluated at this
  commit: its guessing cost carries the factor 1/(1 − exp(−1/(2σ<sub>*s*</sub><sup>2</sup>))),
  infinite in double precision once σ<sub>*s*</sub> exceeds about 2<sup>26.5</sup>. The script
  then computes MATZOV's own cost formula without guessed or FFT coordinates, with that factor in
  256-bit precision, which stands in for it and lies far above the cheapest attack. On the four
  instances with *b* = 60256 (`P128K8`), where the real attack runs, the two agree to a hundredth
  of a bit. With it, the least ν*d* (a multiple of *d*) that the quick attacks (uSVP, BDD, dual)
  put at each level.

### Knowledge error

The sum of the errors of the rounds, as kafes-hachi counts it: 1/(*p* − 1) for Π<sub>Split</sub>
(the paper's Theorem 4), 2*d*η for each attempt of Π<sub>Agg</sub> (Theorem 5), of which a
cheating prover may use all *A*, and 2*d*η for Π<sub>Quad</sub> (Theorem 6):

1/(*p* − 1) + (*A* + 1) · 2*d*η ≤ 2<sup>−λ</sup>,

where η is the well-spreadness of the challenges, uniform among the ternary elements of weight
*w*, over ℤ<sub>*p*</sub>\[*X*\]/(*X*<sup>*d*</sup> + 1) (the paper's Lemma 3 and Eq. (1)). The
queries to the random oracle, which multiply the error of the non-interactive proof (Fenzi,
Moghaddas and Nguyen, Cryptology ePrint Archive 2023/846, Section 8), are not counted, as
kafes-greyhound's and kafes-hachi's levels do not count them.

**The heuristic behind the challenge weights.** Eq. (1) is a sum over *p* terms, and the paper
evaluates it by a heuristic of Esgin, Steinfeld and Zhao (MatRiCT+, IEEE S&P 2022) that it cites
and does not state. The levels use this reconstruction of it, **a heuristic, not a proof**: each
inner average of cosines in Eq. (1) is replaced by a normal variable of variance 1/(2*d*), so

η ≈ β<sub>*w*</sub>(1/*p* + 𝔼|*N*(0, 1/(2*d*))|<sup>*w*</sup>), β<sub>*w*</sub> =
*d*<sup>*w*</sup>(*d* − *w*)!/*d*!,

taken at least max{1/*p*, 1/|𝒞|}, which η is for any set of |𝒞| challenges when
*X*<sup>*d*</sup> + 1 splits into linear factors modulo *p*. It reproduces the paper's η ≈
2<sup>−128</sup> for its weight 35 at *d* = 1024 (2<sup>−126.6</sup>). The weights of the sets are
the least that bring the sum to 2<sup>−λ</sup> under it (the unit tests check that one less does
not), so they rest on it: if the true η is larger, the weights must grow.
`JindoParams::knowledge_error_bits` computes the sum exactly, in rationals, with the moment
bounded above: (*w* − 1)!!/(2*d*)<sup>*w*/2</sup> for even *w*, and ((*w* − 1)/2)!/(*d*<sup>(*w*−1)/2</sup>√(π*d*))
for odd *w*, with π > 3.14159265.

| level | *w* | log<sub>2</sub> \|𝒞\| | *A* | log<sub>2</sub> η | Π<sub>Split</sub> | Π<sub>Agg</sub>, *A* · 2*d*η | Π<sub>Quad</sub> | sum |
|---|---|---|---|---|---|---|---|---|
| 100, `P128K4` | 40 | 238.6 | 242 | −119.64 | 2<sup>−128.0</sup> | 2<sup>−101.72</sup> | 2<sup>−109.64</sup> | 2<sup>−101.72</sup> |
| 100, `P128K8` | 40 | 238.6 | 242 | −119.62 | 2<sup>−127.0</sup> | 2<sup>−101.70</sup> | 2<sup>−109.62</sup> | 2<sup>−101.70</sup> |
| 100, `P255K8`, `P512K16` | 40 | 238.6 | 242 | −119.66 | 2<sup>−254</sup>, 2<sup>−512</sup> | 2<sup>−101.74</sup> | 2<sup>−109.66</sup> | 2<sup>−101.74</sup> |
| 128, `P255K8`, `P512K16` | 53 | 294.7 | 309 | −146.92 | 2<sup>−254</sup>, 2<sup>−512</sup> | 2<sup>−128.65</sup> | 2<sup>−136.92</sup> | 2<sup>−128.64</sup> |

With one less, *w* = 39 and 52, the sums are 2<sup>−99.50</sup> and 2<sup>−126.66</sup>. Since η ≥
1/*p*, the sum is at least (*A* + 1) · 2*d*/*p*, about 2<sup>−110</sup> for *p* of 128 bits at *d* =
512, whatever the weight.

### Statistical errors of hiding

For *A* attempts (the module documentation of `pcs`, "Hiding", and of `security`):

| source | error | in the sets |
|---|---|---|
| the masks' sampler, kafes-sampling's `WideGaussian` | *A*(*m*<sub>1</sub> + 1 + μ + ν)*n*<sub>0</sub>*d* · 2<sup>−186.5</sup> | 2<sup>−163</sup> or less |
| the restart of an attempt whose mask has a column above its norm of Lemma 1 | `JindoParams::restart_error_bits` | 2<sup>−1235</sup> or less |
| the rejection sampling of the accepted aggregate, and the index of the accepted attempt | (*A* + 1)ε, ε = 2*e*<sup>−98</sup> ≈ 2<sup>−140.4</sup> | 2<sup>−132.46</sup> (100 bits), 2<sup>−132.11</sup> (128 bits) |

ε is the probability of the event that the rejection sampling's proof excludes: the condition
ln *M* ≥ 14*T*/σ + *T*<sup>2</sup>/(2σ<sup>2</sup>) makes every mask **r** with ⟨**v**, **r**⟩ ≥
−14σ‖**v**‖ an acceptable one, and Pr\[|⟨**v**, **r**⟩| > 14σ‖**v**‖\] ≤ 2*e*<sup>−98</sup> for
**r** ← *D*<sub>σ</sub> (the tail bound and the general rejection sampling lemma of Lyubashevsky,
EUROCRYPT 2012, Section 4). Lemma 2.14 of Lyubashevsky, Nguyen and Plançon (ePrint 2022/284), which
the paper's Lemma 2 cites for this tail parameter of 14, states 2<sup>−128</sup> in its place. The
accepted output is within ε/*M* of the ideal one, and each attempt is accepted with a probability
between (1 − ε)/*M* and 1/*M*, so the index of the accepted attempt adds at most *A*ε. The sum is
at most 2<sup>−132</sup> in every set (`JindoParams::hiding_error_bits` = 132), and the prover
fails, all *A* attempts rejected, with probability below 2<sup>−187</sup>.

The paper's evaluation hiding (its Theorem 7) covers one evaluation of a commitment, and this
crate's count at most *n*<sub>0</sub> of them
([docs/security.md](https://github.com/etairi/kafes/blob/main/jindo/docs/security.md)).

## The sets

From `tools/sets.jsonl`, with *d* = 512 and two NTT primes per modulus in every set (log<sub>2</sub>
of the product), and the sizes of `JindoParams::commitment_bytes` and `JindoParams::proof_bytes(1)`:

| field | level | *N* | *d* | γ | *m*<sub>0</sub>, *m*<sub>1</sub>, *n*<sub>0</sub> | μ, κ, ν | log<sub>2</sub> *q* | log<sub>2</sub> *q*<sub>*o*</sub> | log<sub>2</sub> *B*<sub>*t*</sub>, *B*<sub>*u*</sub> | *w* | log<sub>2</sub> σ | commitment | proof |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `P128K4` | 100 | 2<sup>16</sup> | 512 | 128 | 8, 32, 2 | 7, 6, 4 | 100.64 | 78.52 | 46, 54 | 40 | 52.05 | 76,801 B | 277,141 B |
| `P128K4` | 100 | 2<sup>18</sup> | 512 | 128 | 16, 32, 4 | 8, 6, 4 | 99.52 | 77.52 | 48, 53 | 40 | 53.57 | 153,601 B | 384,533 B |
| `P128K4` | 100 | 2<sup>20</sup> | 512 | 128 | 16, 64, 8 | 8, 6, 4 | 101.58 | 78.52 | 49, 53 | 40 | 54.46 | 159,745 B | 685,077 B |
| `P128K4` | 100 | 2<sup>22</sup> | 512 | 128 | 32, 128, 8 | 8, 6, 4 | 103.52 | 81.77 | 50, 53 | 40 | 55.89 | 356,353 B | 1,024,789 B |
| `P128K8` | 100 | 2<sup>16</sup> | 512 | 64 | 8, 32, 4 | 6, 6, 5 | 84.02 | 78.84 | 30, 55 | 40 | 36.43 | 73,729 B | 270,101 B |
| `P128K8` | 100 | 2<sup>18</sup> | 512 | 64 | 16, 64, 4 | 7, 6, 5 | 83.64 | 77.52 | 32, 53 | 40 | 37.83 | 153,601 B | 405,077 B |
| `P128K8` | 100 | 2<sup>20</sup> | 512 | 64 | 16, 128, 8 | 7, 6, 5 | 86.45 | 78.84 | 34, 54 | 40 | 38.77 | 153,601 B | 763,349 B |
| `P128K8` | 100 | 2<sup>22</sup> | 512 | 64 | 32, 128, 16 | 7, 6, 6 | 88.58 | 85.72 | 34, 56 | 40 | 40.28 | 368,641 B | 1,084,821 B |
| `P255K8` | 100 | 2<sup>16</sup> | 512 | 64 | 8, 32, 4 | 8, 6, 4 | 98.52 | 75.52 | 48, 52 | 40 | 52.32 | 73,729 B | 360,805 B |
| `P255K8` | 100 | 2<sup>18</sup> | 512 | 64 | 16, 64, 4 | 8, 6, 4 | 98.64 | 78.77 | 46, 54 | 40 | 53.71 | 153,601 B | 527,205 B |
| `P255K8` | 100 | 2<sup>20</sup> | 512 | 64 | 32, 64, 8 | 8, 6, 4 | 102.52 | 81.77 | 49, 53 | 40 | 55.21 | 356,353 B | 733,157 B |
| `P255K8` | 100 | 2<sup>22</sup> | 512 | 64 | 32, 128, 16 | 8, 7, 4 | 103.52 | 83.58 | 48, 58 | 40 | 56.14 | 372,737 B | 1,366,117 B |
| `P255K8` | 128 | 2<sup>16</sup> | 512 | 64 | 8, 32, 4 | 9, 7, 5 | 100.27 | 81.77 | 46, 54 | 53 | 52.76 | 100,353 B | 399,781 B |
| `P255K8` | 128 | 2<sup>18</sup> | 512 | 64 | 16, 64, 4 | 9, 8, 5 | 103.02 | 83.70 | 46, 58 | 53 | 54.13 | 212,993 B | 566,885 B |
| `P255K8` | 128 | 2<sup>20</sup> | 512 | 64 | 16, 128, 8 | 9, 8, 6 | 107.02 | 87.95 | 46, 62 | 53 | 55.06 | 212,993 B | 1,063,461 B |
| `P255K8` | 128 | 2<sup>22</sup> | 512 | 64 | 32, 128, 16 | 10, 8, 6 | 107.20 | 85.83 | 50, 59 | 53 | 56.57 | 442,369 B | 1,552,421 B |
| `P512K16` | 100 | 2<sup>16</sup> | 512 | 32 | 16, 32, 4 | 8, 6, 4 | 99.52 | 77.52 | 48, 53 | 40 | 53.57 | 153,601 B | 385,093 B |
| `P512K16` | 100 | 2<sup>18</sup> | 512 | 32 | 16, 64, 8 | 8, 6, 4 | 101.58 | 78.52 | 49, 53 | 40 | 54.46 | 159,745 B | 686,149 B |
| `P512K16` | 100 | 2<sup>20</sup> | 512 | 32 | 32, 128, 8 | 8, 6, 4 | 103.52 | 81.77 | 50, 53 | 40 | 55.89 | 356,353 B | 1,025,861 B |
| `P512K16` | 100 | 2<sup>22</sup> | 512 | 32 | 64, 128, 16 | 8, 7, 5 | 105.52 | 85.58 | 49, 59 | 40 | 57.40 | 774,145 B | 1,465,221 B |
| `P512K16` | 128 | 2<sup>16</sup> | 512 | 32 | 16, 32, 4 | 9, 8, 5 | 101.77 | 83.58 | 45, 58 | 53 | 54.01 | 212,993 B | 429,957 B |
| `P512K16` | 128 | 2<sup>18</sup> | 512 | 32 | 16, 64, 8 | 9, 8, 6 | 106.27 | 87.58 | 46, 62 | 53 | 54.89 | 212,993 B | 776,261 B |
| `P512K16` | 128 | 2<sup>20</sup> | 512 | 32 | 32, 128, 8 | 10, 8, 6 | 106.14 | 84.58 | 50, 58 | 53 | 56.32 | 442,369 B | 1,137,157 B |
| `P512K16` | 128 | 2<sup>22</sup> | 512 | 32 | 64, 128, 16 | 10, 8, 6 | 108.27 | 87.89 | 50, 60 | 53 | 57.82 | 917,505 B | 1,650,309 B |

The commitment is *m*<sub>0</sub>κ ring elements of *R*<sub>*q*<sub>*o*</sub></sub> rounded by
*B*<sub>*u*</sub>, so it grows with *m*<sub>0</sub>: 72 to 896 KiB. A proof is 264 KiB to 1.6 MiB.
`P128K4` and `P512K16` at 100 bits share their ring shapes one size apart (`P512K16` at
2<sup>*D*</sup> is `P128K4` at 2<sup>*D*+2</sup>, with γ four times smaller), and so their
moduli. The two sides of line 9 of Fig. 7 have coefficients of 72 to 115 bits, so its exact
products take two of kafes-math's 62-bit NTT primes.

## The estimator's costs, and which instances bind

From `tools/sis_costs.jsonl` and `tools/mlwe_costs.jsonl`: the rows, log<sub>2</sub> of the bound
and the cost (block size) of the inner and outer Module-SIS instances, the dimension ν*d* and the
cheapest attack on Module-LWE, and the least ranks that reach the level at the set's moduli and
bounds:

| field | level | *N* | inner: rows, log<sub>2</sub> β, cost (block) | outer: rows, log<sub>2</sub> β, cost (block) | Module-LWE: ν*d*, cost (attack) | least μ, κ, ν*d* |
|---|---|---|---|---|---|---|
| `P128K4` | 100 | 2<sup>16</sup> | 3584, 95.84, 2<sup>100.45</sup> (344) | 3072, 78.20, 2<sup>101.03</sup> (346) | 2048, 2<sup>112.71</sup> (uSVP) | 7, 6, 2048 |
| `P128K4` | 100 | 2<sup>18</sup> | 4096, 99.36, 2<sup>108.04</sup> (370) | 3072, 77.31, 2<sup>102.49</sup> (351) | 2048, 2<sup>115.92</sup> (uSVP) | 8, 6, 2048 |
| `P128K4` | 100 | 2<sup>20</sup> | 4096, 101.41, 2<sup>104.83</sup> (359) | 3072, 78.22, 2<sup>101.03</sup> (346) | 2048, 2<sup>109.79</sup> (uSVP) | 8, 6, 2048 |
| `P128K4` | 100 | 2<sup>22</sup> | 4096, 103.36, 2<sup>101.91</sup> (349) | 3072, 79.94, 2<sup>100.45</sup> (344) | 2048, 2<sup>104.54</sup> (uSVP) | 8, 6, 2048 |
| `P128K8` | 100 | 2<sup>16</sup> | 3072, 81.00, 2<sup>100.74</sup> (345) | 3072, 78.45, 2<sup>100.74</sup> (345) | 2560, 2<sup>122.06</sup> (uSVP) | 6, 6, 2560 |
| `P128K8` | 100 | 2<sup>18</sup> | 3584, 83.47, 2<sup>114.76</sup> (393) | 3072, 77.32, 2<sup>102.49</sup> (351) | 2560, 2<sup>123.22</sup> (uSVP) | 7, 6, 2560 |
| `P128K8` | 100 | 2<sup>20</sup> | 3584, 86.26, 2<sup>109.50</sup> (375) | 3072, 78.47, 2<sup>100.74</sup> (345) | 2560, 2<sup>115.34</sup> (uSVP) | 7, 6, 2560 |
| `P128K8` | 100 | 2<sup>22</sup> | 3584, 88.41, 2<sup>105.41</sup> (361) | 3072, 81.82, 2<sup>100.74</sup> (345) | 3072, 2<sup>141.62</sup> (uSVP) | 7, 6, 2560 |
| `P255K8` | 100 | 2<sup>16</sup> | 4096, 98.30, 2<sup>109.79</sup> (376) | 3072, 75.31, 2<sup>106.58</sup> (365) | 2048, 2<sup>117.97</sup> (uSVP) | 8, 6, 2048 |
| `P255K8` | 100 | 2<sup>18</sup> | 4096, 98.46, 2<sup>109.50</sup> (375) | 3072, 78.36, 2<sup>100.74</sup> (345) | 2048, 2<sup>117.68</sup> (uSVP) | 8, 6, 2048 |
| `P255K8` | 100 | 2<sup>20</sup> | 4096, 102.35, 2<sup>103.37</sup> (354) | 3072, 79.94, 2<sup>100.45</sup> (344) | 2048, 2<sup>106.29</sup> (uSVP) | 8, 6, 2048 |
| `P255K8` | 100 | 2<sup>22</sup> | 4096, 103.33, 2<sup>101.91</sup> (349) | 3584, 83.37, 2<sup>115.05</sup> (394) | 2048, 2<sup>103.37</sup> (uSVP) | 8, 7, 2048 |
| `P255K8` | 128 | 2<sup>16</sup> | 4608, 99.55, 2<sup>128.77</sup> (441) | 3584, 79.26, 2<sup>128.77</sup> (441) | 2560, 2<sup>153.30</sup> (uSVP) | 9, 7, 2560 |
| `P255K8` | 128 | 2<sup>18</sup> | 4608, 100.96, 2<sup>128.48</sup> (440) | 4096, 83.51, 2<sup>138.70</sup> (475) | 2560, 2<sup>143.08</sup> (uSVP) | 9, 8, 2560 |
| `P255K8` | 128 | 2<sup>20</sup> | 4608, 102.92, 2<sup>128.48</sup> (440) | 4096, 87.79, 2<sup>129.06</sup> (442) | 3072, 2<sup>167.02</sup> (uSVP) | 9, 8, 2560 |
| `P255K8` | 128 | 2<sup>22</sup> | 5120, 107.00, 2<sup>134.03</sup> (459) | 4096, 85.65, 2<sup>133.74</sup> (458) | 3072, 2<sup>166.15</sup> (uSVP) | 10, 8, 2560 |
| `P512K16` | 100 | 2<sup>16</sup> | 4096, 99.36, 2<sup>108.04</sup> (370) | 3072, 77.31, 2<sup>102.49</sup> (351) | 2048, 2<sup>115.92</sup> (uSVP) | 8, 6, 2048 |
| `P512K16` | 100 | 2<sup>18</sup> | 4096, 101.41, 2<sup>104.83</sup> (359) | 3072, 78.22, 2<sup>101.03</sup> (346) | 2048, 2<sup>109.79</sup> (uSVP) | 8, 6, 2048 |
| `P512K16` | 100 | 2<sup>20</sup> | 4096, 103.36, 2<sup>101.91</sup> (349) | 3072, 79.94, 2<sup>100.45</sup> (344) | 2048, 2<sup>104.54</sup> (uSVP) | 8, 6, 2048 |
| `P512K16` | 100 | 2<sup>22</sup> | 4096, 104.92, 2<sup>100.45</sup> (344) | 3584, 85.37, 2<sup>110.96</sup> (380) | 2560, 2<sup>136.07</sup> (uSVP) | 8, 7, 2560 |
| `P512K16` | 128 | 2<sup>16</sup> | 4608, 100.34, 2<sup>128.48</sup> (440) | 4096, 83.38, 2<sup>138.99</sup> (476) | 2560, 2<sup>148.92</sup> (uSVP) | 9, 8, 2560 |
| `P512K16` | 128 | 2<sup>18</sup> | 4608, 102.50, 2<sup>128.77</sup> (441) | 4096, 87.38, 2<sup>130.23</sup> (446) | 3072, 2<sup>171.40</sup> (uSVP) | 9, 8, 2560 |
| `P512K16` | 128 | 2<sup>20</sup> | 5120, 105.93, 2<sup>135.78</sup> (465) | 4096, 84.36, 2<sup>136.95</sup> (469) | 3072, 2<sup>171.70</sup> (uSVP) | 10, 8, 2560 |
| `P512K16` | 128 | 2<sup>22</sup> | 5120, 108.07, 2<sup>131.98</sup> (452) | 4096, 87.69, 2<sup>129.36</sup> (443) | 3072, 2<sup>163.81</sup> (uSVP) | 10, 8, 3072 |

**What binds.** Module-SIS: in 8 of the 24 sets the inner instance and in 8 the outer one costs
less than one bit above the level (block sizes 344 and 345 at 100 bits, 440 and 441 at 128 bits),
and the least margin is 0.45 bits. The rule takes the least modulus that the table allows, so
small margins are the rule's design: where the cost is far above the level, the modulus was set by
the condition that the bound lie below it (in 16 sets *q* is less than a quarter of a bit above
the inner bound), not by the cost. Every rank is the least that reaches the level at the set's
modulus and bound. Module-LWE is 3.4 to 43.7 bits above the level, with uSVP the cheapest attack
in every set, and ν*d* is the least multiple of *d* that the quick attacks put at the level in 19
of the 24 sets (the table steps the modulus by 8 bits, so the other five have one ring element
more of **r**).

## How the sets were derived

`tools/params.py` (plain Python 3) is the rule, and its docstring the full description. For each
field, level and size it searches *d* ∈ {512, 1024, 2048}, the split *N* =
*m*<sub>0</sub>*m*<sub>1</sub>*n*<sub>0</sub>γ over powers of two, μ, κ, ν up to 32 and the
rounding divisors *B*<sub>*t*</sub> = 2<sup>*e*<sub>*t*</sub></sup> and *B*<sub>*u*</sub> =
2<sup>*e*<sub>*u*</sub></sup> around the point where the rounding term equals the others, with σ
of φ = 16 up to 2<sup>58</sup> (`WideGaussian`'s largest), *w* the least weight of the knowledge
error, *q* the least modulus above the inner bound that the Module-SIS table allows at μ*d* rows,
realised as the fewest distinct NTT primes ≡ 1 (mod 2*d*) below 2<sup>62</sup>, *q*<sub>*o*</sub>
likewise at the realised *q*, and ν the least rank of the Module-LWE table. It keeps the set of the
smallest commitment plus proof in the crate's encoding, then the smaller commitment, and checks
every relation of `JindoParams::new` exactly. The tables only steer the search:

- `tools/sis_l2_table.jsonl` (`tools/sis_l2_bounds.py`): for rows *N* from 256 to 12288 and *q* =
  2<sup>*k*−1</sup>, *k* = 30 to 190, the largest bound, in sixteenths of a bit, whose Euclidean
  Module-SIS costs at least 2<sup>λ</sup>, with unlimited columns, read as kafes-hachi reads its
  table (the largest tabulated rows up to the instance's, linear interpolation in log<sub>2</sub>
  *q*, less a sixteenth),
- `tools/mlwe_table.jsonl` (`tools/mlwe_bounds.py`): for *q* = 2<sup>*k*</sup>, *k* = 64 to 176
  in steps of 8, and *b* ∈ {60256, 3611623616}, the least dimension, a multiple of 64, whose
  cheapest attack costs at least 2<sup>λ</sup>, each entry checked with all six attacks. It is read
  at the least tabulated bit length that holds *q* (a larger modulus only makes the attacks cheaper
  for the same noise) and the largest base up to *b* (a narrower secret only makes them cheaper).

Then every instance of the chosen sets is costed at its own values (`tools/instances_sis.jsonl`,
`tools/instances_mlwe.jsonl`), and `tools/params.py --check` reads the costs and confirms that each
reaches its level. On a machine with SageMath 10.10 and the estimator at the commit above:

```sh
cd jindo/tools
python3 params.py --jobs 6 --out sets.jsonl --instances-prefix instances
sage -python sis_l2_bounds.py ESTIMATOR --instances instances_sis.jsonl --jobs 6 > sis_costs.jsonl
sage -python mlwe_bounds.py ESTIMATOR --instances instances_mlwe.jsonl --jobs 6 > mlwe_costs.jsonl
python3 params.py --check sets.jsonl sis_costs.jsonl mlwe_costs.jsonl
python3 params.py --rust ../src/security/presets.rs sets.jsonl
```

The rule takes about 8 minutes with 6 jobs, the Module-SIS costs 20 seconds and the Module-LWE
costs 7 minutes (40 seconds to 3.5 minutes per instance). The tables took longer: about an hour of
CPU time for the Module-SIS table and three for the Module-LWE one. `src/security/presets.rs` is
the last command's output, and the unit tests of `security` check every set against the sizes,
the bounds and the errors that `tools/params.py` computes with its own copy of the crate's
formulas.

## Open points

- **The heuristic for η.** Every weight rests on it (above). The extractors of
  Π<sub>Agg</sub> and Π<sub>Quad</sub> need the difference of two challenges invertible modulo
  *X*<sup>γ</sup> − *b* only (the paper's proofs of Theorems 5 and 6), which has γ linear factors
  when *X*<sup>*d*</sup> + 1 splits, so a union bound over those would give 2γη, *k* = *d*/γ times
  less, and weights about one smaller. That is our reading, to be checked, and the levels keep
  the paper's 2*d*η.
- **The attempts in the knowledge error.** A cheating prover may use all *A* attempts, so
  Π<sub>Agg</sub> counts *A* · 2*d*η. A completeness failure of 2<sup>−λ</sup> needs only
  λ/log<sub>2</sub>(*M*/(*M* − 1)) attempts, 129 at 100 bits and 165 at 128 bits for *M* ≈ 2.40,
  which would gain about 0.9 bits. The queries to the random oracle are not counted.
- **Module-LWE.** One instance per matrix **B**′ with as many samples as the attacker wants, and
  no loss for a hybrid over the *m*<sub>0</sub>*n*<sub>0</sub> columns' secrets of a commitment, as
  kafes-hachi counts its masks. MATZOV's dual hybrid could not be evaluated for *b* ≈
  2<sup>32</sup> at this commit of the estimator, and its stand-in is our reading of the
  formulas, not an output of the estimator: a later version of the estimator may fix the overflow.
- **The rejection sampling's error** of 2*e*<sup>−98</sup> per attempt comes from the lemma's
  proof, where the statements of the paper and of Lyubashevsky, Nguyen and Plançon give
  2<sup>−128</sup>. With 2<sup>−128</sup> per attempt the level of 128 bits could not count
  the index of the accepted attempt.
- **The bounds.** The verifier checks the paper's bounds, and the sets follow them. Tighter
  bounds hold for honest proofs: a coefficient of **t̂** is at most *q*/(2*B*<sub>*t*</sub>) +
  1/2 and one of **s** at most *B*<sub>*u*</sub>/2, where the paper's Theorem 3 counts
  *q*/*B*<sub>*t*</sub> and *B*<sub>*u*</sub>, and the accepted masked aggregate is distributed as
  *D*<sub>σ</sub>, whose columns Lemma 1 bounds without the secret's share. Bounds of that kind
  are 0.6 to 0.9 bits smaller for the inner instance and 1 bit for the outer one, and would allow
  smaller moduli, but they are not the paper's statements, change the verifier and the prover's
  restart, and need their own proof. The variant of
  [docs/security.md](https://github.com/etairi/kafes/blob/main/jindo/docs/security.md) that sends
  only **r**<sub>1</sub> would shorten each proof by μ*d* coefficients.
- **σ up to 2<sup>58</sup>.** The widest σ of the sets is 2<sup>57.82</sup> (`P512K16` at 128
  bits and 2<sup>22</sup> coefficients). Larger polynomials, batches or fields need a wider exact
  sampler or a smaller φ.
- **The ring degree.** The rule chose *d* = 512 in every set. A larger *d* means fewer, larger ring
  elements, which may commit faster at the same security, and that was not measured.
- **The objective.** The smallest commitment plus proof, as the reference implementation's rule.
  The commitments are large, and a rule that weighs the proof alone, or caps *m*<sub>0</sub>,
  gives other sets.
- **Line 9 of Fig. 7.** The verifier checks it exactly over the integers, as the paper writes it.
  The extractors use it only modulo (*p*, *X*<sup>γ</sup> − *b*), so a check of the decoded
  relation in ℤ<sub>*p*</sub>\[*X*\]/(*X*<sup>γ</sup> − *b*) may suffice and would let a proof
  send Dcd(*z*<sub>*k*</sub>) in place of **z**. That is our reading, not checked, and it departs
  from the paper.

## What `JindoParams::new` checks

The module documentation of `params` is the reference. In short:

- the field: *p* = *b*<sup>*k*</sup> + 1 prime, of 128 to 1024 bits, *b* even and *k* a power of
  two, and a ring degree *d*, a power of two from 64 to 4096, that *k* divides,
- the shape and the ranks within their ranges, *q* and *q*<sub>*o*</sub> products of one to eight
  distinct NTT primes ≡ 1 (mod 2*d*) below 2<sup>62</sup>,
- σ a multiple of 16 of at most 2<sup>58</sup> and large enough for *M*: ln *M* ≥ 14*T*/σ +
  *T*<sup>2</sup>/(2σ<sup>2</sup>) for the bound *T* of the secret part that the rejection sampling
  sees (Lyubashevsky, Nguyen and Plançon, ePrint 2022/284, Lemma 2.14), and `Choices::least_sigma`
  gives the least such σ,
- moduli large enough that the honest **h** and **s** never wrap and that **t̂** lifts from
  *q*<sub>*o*</sub>,
- the Module-SIS bounds of binding for the extracted relation below their moduli, a necessary
  condition, not a level,
- the integers of the protocol within their types, and a basis of at most eight NTT primes for the
  exact products of line 9.

It computes the bounds of the paper's Theorems 3, 5 and 6 and Corollary 1 (`Bounds`), each an
integer at least the real value, the ranges of the encodings (`Ranges`), the size of the
challenge set, and the errors of the knowledge and of hiding against which a level is checked.
