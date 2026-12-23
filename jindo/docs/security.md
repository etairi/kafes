# kafes-jindo: Security

Part of the documentation of kafes-jindo, whose
[README](https://github.com/etairi/kafes/blob/main/jindo/README.md) gives the overview. The crate
has not been audited. Its security levels and parameter sets are in
[docs/parameters.md](https://github.com/etairi/kafes/blob/main/jindo/docs/parameters.md).

## What is guaranteed

kafes-jindo implements Jindo (Hwang, Lee, Seo and Song, Cryptology ePrint Archive 2026/044, "the
paper"). The paper proves, for its interactive protocol:

- **Binding** (Theorem 1): a commitment opens to one polynomial if Module-SIS is hard in the
  Euclidean norm for [**D** | **I**<sub>κ</sub>] over *R*<sub>*q*<sub>*o*</sub></sub> at the bound
  2*B*<sub>α</sub>*B*<sub>*o*</sub> and for the matrix [**A** | **B** | **I**<sub>μ</sub>] of its
  proof over *R*<sub>*q*</sub> at 2*B*<sub>α</sub>*B*<sub>*c*</sub>*B*, for openings within the
  bounds (*B*, *B*<sub>*o*</sub>, *B*<sub>*c*</sub>, *B*<sub>α</sub>). As **B** = [**B**′ |
  **I**<sub>μ</sub>], the two identity blocks merge, and the instance is [**A** | **B**′ |
  **I**<sub>μ</sub>] ("The norms of lines 7 and 8" below).
- **Hiding of the commitments** (Theorem 2) under Module-LWE of rank ν with the commitment
  randomness as secret and error.
- **Knowledge soundness** (Corollary 1): the evaluation protocol is a relaxed argument of
  knowledge for the honest relation and the relaxed one of the bounds (*B*′, *B*′<sub>*o*</sub>,
  *B*′<sub>*c*</sub>, *B*′<sub>α</sub>), with a knowledge error of 1/(*p* − 1) for
  Π<sub>Split</sub> and 2*d*η each for Π<sub>Agg</sub> and Π<sub>Quad</sub>, where η is the
  well-spreadness of the challenge set over ℤ<sub>*p*</sub>\[*X*\]/(*X*<sup>*d*</sup> + 1).
- **Evaluation hiding** (Theorem 7) for one evaluation, with exact discrete Gaussian masks.

What this crate adds to that, and where it stops:

- **Security levels of 128 and 100 bits** for the sets of `JindoParams::preset`: four fields of
  128 to 512 bits, polynomials of 2<sup>16</sup> to 2<sup>22</sup> coefficients, one at a time.
  Their Module-SIS and Module-LWE instances were costed by the Lattice Estimator (commit 6876cd0,
  core-SVP), each at its own modulus, bound and columns, and `JindoParams::preset` checks the
  knowledge error and the statistical errors of hiding against 2<sup>−λ</sup>. The challenge
  weights rest on a heuristic for η (assumption 4), and a batch of several polynomials at one
  point needs parameters of its own
  ([docs/parameters.md](https://github.com/etairi/kafes/blob/main/jindo/docs/parameters.md)).
- **No level for explicit parameters.** `JindoParams::new` checks every relation between explicit
  values, among them that the Module-SIS bounds of the extracted relation (`Bounds::sis_inner`,
  `Bounds::sis_outer`) lie below *q* and *q*<sub>*o*</sub>, without which nothing binds. It does
  not check the hardness of Module-SIS and Module-LWE, which the crate cannot cost. The
  parameters of the tests and of the examples are toys.
- **An exact verifier.** Line 9 of Fig. 7 holds exactly in *R*, as the extractor of Theorem 6
  needs, checked by an exact product in a basis of NTT primes above twice the bound of both sides,
  which the range check of **z** makes possible, and lines 7 and 8 bound the paper's sums of
  norms, decided exactly (below). The reference implementation checks line 9 modulo *q*, does not
  bound **z**, and bounds the norms of the concatenations.
- **Non-interactive proofs.** The crate applies the Fiat-Shamir transform with SHAKE128 as the
  random oracle, every message absorbed before the challenge that follows it
  ([docs/encodings.md](https://github.com/etairi/kafes/blob/main/jindo/docs/encodings.md)). A
  prover may query the oracle many times and choose among the attempts of Π<sub>Agg</sub>, which
  multiplies the knowledge error. A level counts the attempts (*A* · 2*d*η for Π<sub>Agg</sub>)
  and not the queries, as the levels of kafes-greyhound and kafes-hachi do not.
- **Completeness.** Every proof that the honest prover returns verifies: every honest vector
  meets its bound, because an attempt whose mask has a column above its norm of Lemma 1 restarts,
  and the moduli keep the honest **h** and **s** from wrapping. The prover gives up after the
  parameters' number of attempts *A*, each accepted with probability at least (1 − ε)/*M*, ε =
  2*e*<sup>−98</sup> ("Hiding" below): with the presets it fails with probability below
  2<sup>−187</sup>.
- **Decoding.** Commitments and proofs decode only from their own encodings, and the verifier
  never panics on proof data. The property tests check this on random and changed inputs:
  evidence, not a proof.

It does not guarantee:

- **Hiding of a commitment through more than *n*<sub>0</sub> evaluations**, or more than one if
  *n*<sub>0</sub> = 1 ("Several evaluations of one commitment" below).
- **Proofs that cannot be changed.** Anyone can turn a proof into another proof of the same
  statement ("Malleability of the last message" below).
- **Constant time.** The prover's and the verifier's running times and memory accesses depend on
  the polynomial, the randomness and the proof: the field arithmetic, the encoding, the Gaussian
  sampler, the rejection sampling and the number of attempts all do. Do not let an attacker time
  or observe the prover of a polynomial that must stay secret.
- **Zeroization.** The crate does not overwrite the polynomial, the opening or the keys it draws
  when they are dropped.

## Assumptions

1. **Module-SIS** in the Euclidean norm (the paper's Definition 3) for [**A** | **B**′ |
   **I**<sub>μ</sub>] over *R*<sub>*q*</sub> at `Bounds::sis_inner` = 2*B*′<sub>α</sub>*B*′<sub>*c*</sub>*B*′
   and for [**D** | **I**<sub>κ</sub>] over *R*<sub>*q*<sub>*o*</sub></sub> at `Bounds::sis_outer` =
   2*B*′<sub>α</sub>*B*′<sub>*o*</sub>, Theorem 1's bounds at the extracted relation of Corollary 1.
   The matrices come from a 32-byte seed through SHAKE128
   ([docs/encodings.md](https://github.com/etairi/kafes/blob/main/jindo/docs/encodings.md)), uniform
   in the random oracle model, with no trapdoor for anyone. A deployment may prefer a seed derived
   from a public string.
2. **Module-LWE** of rank ν for the hiding of the commitments, with secret and error of uniform
   coefficients on [−*B*<sub>χ</sub>, *B*<sub>χ</sub>].
3. **The random oracle model** for SHAKE128: the challenges and the matrices.
4. **Invertible differences of challenges.** The extractors of Π<sub>Agg</sub> and
   Π<sub>Quad</sub> need the difference of two challenges invertible modulo *X*<sup>γ</sup> − *b*,
   which the paper ensures by the well-spreadness η of the challenge set (its Lemma 3 and Eq.
   (1)). The crate draws the challenges exactly uniform among the ternary elements of weight *w*,
   the paper's set. The paper evaluates η by a heuristic of Esgin, Steinfeld and Zhao that it does
   not state, and the levels use a reconstruction of it (`JindoParams::knowledge_error_bits`), **a
   heuristic, not a proof**, on which every challenge weight of the presets rests
   ([docs/parameters.md](https://github.com/etairi/kafes/blob/main/jindo/docs/parameters.md)). 2*d*η
   is at least 2*d*/*p* for any challenge set, so a field of 128 bits cannot reach a knowledge
   error of 2<sup>−128</sup> with this extractor.

## The norms of lines 7 and 8

Lines 7 and 8 of the paper's Fig. 7 bound sums of Euclidean norms: ‖**f**<sup>\*</sup>‖ + ‖**r**‖ +
‖**h**‖ ≤ *B̄* and ‖**s**‖ + ‖**t̂**‖ ≤ *B̄*<sub>*o*</sub>. The verifier checks exactly those, and
the relaxed opening (`JindoPcs::open`) checks the sums of steps 4 and 6 of Fig. 3. The squared
norms are integers, and √*x* + √*y* + √*z* ≤ *B* is decided from them by squaring both sides
three times, each time after checking that the sides are nonnegative, so the decision is exact
and computes no square root.

A bound on the norm of the concatenation (**f**<sup>\*</sup>, **r**, **h**), which the reference
implementation checks, is weaker by a factor up to √2. Binding solves Module-SIS for [**A** |
**B**′ | **I**<sub>μ</sub>], where the identity block of **B** = [**B**′ | **I**<sub>μ</sub>] and the
one that **h** multiplies merge, so the vector it sees is (**f**<sup>\*</sup>, **r**<sub>1</sub>,
**r**<sub>2</sub> − **h**). The sum bounds its norm by *B̄*. Against the concatenation, a prover
with a long **h**<sub>0</sub> = **A f**<sup>\*</sup> + **B**′**r**<sub>1</sub> − *B*<sub>*t*</sub>**T̂c**
can send **r**<sub>2</sub> = −⌊**h**<sub>0</sub>/2⌉, so that **r**<sub>2</sub> and **h** each have
about half the norm of **h**<sub>0</sub>, and pass with ‖**h**<sub>0</sub>‖ up to √2 *B̄*. The unit
test
`line_7_bounds_the_sum_of_the_norms` builds a proof that a bound on the concatenation accepts and
the verifier rejects.

## Hiding

**Commitments** hide under Module-LWE (assumption 2), which the presets' rank ν puts at their
level.

**Evaluation proofs.** The paper's Theorem 7 covers one evaluation of the interactive protocol
with exact *D*<sub>σ</sub> masks, up to the 2<sup>−128</sup> of the rejection sampling. A proof of
this crate has these statistical errors, for *A* attempts, of which the paper counts only the
rejection sampling's:

| source | error | where it is bounded |
|---|---|---|
| the masks' sampler, kafes-sampling's `WideGaussian` | 2<sup>−186.5</sup> per coefficient, so *A*(*m*<sub>1</sub> + 1 + μ + ν)*n*<sub>0</sub>*d* · 2<sup>−186.5</sup> | kafes-sampling's documentation, computed in Sage against the exact distribution |
| the restart of an attempt whose mask has a column above its norm of Lemma 1 | *A n*<sub>0</sub>\[(2/*e*)<sup>(*m*<sub>1</sub>+1)*d*/2</sup> + (2/*e*)<sup>(μ+ν)*d*/2</sup>\] | `JindoParams::restart_error_bits` |
| the rejection sampling of Fig. 1, for the accepted aggregate | ε/*M*, ε = 2*e*<sup>−98</sup> ≈ 2<sup>−140.4</sup> | the proof of Lemma 2.14 of Lyubashevsky, Nguyen and Plançon, ePrint 2022/284 (below) |
| the index of the accepted attempt, which the proof carries | *A*ε | each attempt is accepted with a probability between (1 − ε)/*M* and 1/*M*, whatever the secret |

The restart is not in the paper. A column of *n* coefficients of *D*<sub>σ</sub> has a norm above
σ√(2*n*) with probability below (2/*e*)<sup>*n*/2</sup> (the paper's Lemma 1, from Lyubashevsky,
EUROCRYPT 2012, with *k* = √2), and restarting on that event conditions the masks. Run with the
same coins, a prover without the restart, as the paper's, gives the same proof unless an attempt
that it reaches draws such a mask, so the distance is at most the bound in the table.
`JindoParams::restart_error_bits` gives a whole number of bits β with that bound at most
2<sup>−β</sup>: 21 for the tests' smallest set (*d* = 64, *m*<sub>1</sub> = 2, μ = ν = 1,
*n*<sub>0</sub> = 2, 32 attempts), whose exact error is 2<sup>−22.3</sup>, and more than 1200 in
the presets.

ε is the probability of the event that the rejection sampling's proof excludes. σ satisfies ln
*M* ≥ 14*T*/σ + *T*<sup>2</sup>/(2σ<sup>2</sup>) for the bound *T* of the secret part **v**, so every
mask **r** with ⟨**v**, **r**⟩ ≥ −14σ‖**v**‖ makes the ratio of the two distributions at most
*M*, and Pr\[|⟨**v**, **r**⟩| > 14σ‖**v**‖\] ≤ 2*e*<sup>−98</sup> for **r** ← *D*<sub>σ</sub> (the
tail bound and the general rejection sampling lemma of Lyubashevsky, EUROCRYPT 2012, Section 4).
The paper's Lemma 2 states the distance as 2<sup>−128</sup>/*M* and the ePrint copy of
Lyubashevsky, Nguyen and Plançon that it cites as 2<sup>−128</sup>: rounded statements of a proof
that gives the smaller 2*e*<sup>−98</sup> for this tail parameter of 14. `JindoParams::hiding_error_bits` adds the table's errors exactly, with
ε/*M* counted as ε, and a level asks the sum to be at most 2<sup>−λ</sup>: 2<sup>−132</sup> in
every preset, mostly the (*A* + 1)ε of the rejection sampling and the index. The accounting of
the table is ours, not the paper's.

**Several evaluations of one commitment.** For each sub-polynomial *i* of a committed polynomial,
an evaluation reveals Dcd(*ŷ*<sup>\*</sup><sub>*i*</sub>) = Dcd(*ŷ*<sub>*i*</sub>) +
*x*<sup>\*</sup>**w**<sub>0</sub><sup>⊤</sup>**G**<sub>*i*</sub>, where Dcd(*ŷ*<sub>*i*</sub>) ∈
𝔽<sup>γ</sup> depends on the coefficients and the point, and **G**<sub>*i*</sub> ∈
𝔽<sup>*n*<sub>0</sub>×γ</sup> holds the commitment's uniform blinders. Over *e* evaluations of one
commitment the blindings *x*<sup>\*</sup>**w**<sub>0</sub><sup>⊤</sup>**G**<sub>*i*</sub> are
uniform and independent exactly when the *e* vectors **w**<sub>0</sub> of the evaluations are
linearly independent (*x*<sup>\*</sup> ≠ 0). So:

- at most *n*<sub>0</sub> evaluations of one commitment keep it hidden, at points whose
  **w**<sub>0</sub> are linearly independent. **w**<sub>0</sub> is the tensor product of the pairs
  (1, *x*<sub>*j*</sub>) over the log<sub>2</sub> *n*<sub>0</sub> coordinates after the first
  log<sub>2</sub> γ, so two points that agree there have the same **w**<sub>0</sub>,
- with *n*<sub>0</sub> = 1, **w**<sub>0</sub> = (1) at every point, and only one evaluation keeps
  the commitment hidden,
- beyond that, a combination of the revealed values cancels the blinders and reveals the same
  combination of the Dcd(*ŷ*<sub>*i*</sub>), which tell more about the coefficients than the values
  do. The unit test `evaluations_with_one_w0_reveal_the_sub_evaluations` recovers
  Dcd(*ŷ*<sub>*i*</sub>) from two proofs at one point under two contexts,
- proving the same statement again under the same context draws the same *x*<sup>\*</sup> and
  reveals the same values, so it is not a new evaluation, but under another context it is.

The paper's Definition 10 and Theorem 7 cover one evaluation, and this count is ours. A
commitment that must be opened more often needs a wider blinding than the paper's single row,
which this crate does not offer.

**Randomness.** `JindoPcs::commit` and `JindoPcs::prove` take a cryptographic random source, a
`rand::CryptoRng` such as `rand::rng()`. Its output must be secret and unpredictable: the blinders
and the commitment randomness hide the polynomial in the commitment, and the masks hide it in the
proof. Whoever knows the source's output can remove the masks. A generator seeded with a known
value, as the tests use, hides nothing. Each call draws a 32-byte key from the source, and the
attempts of a proof key their masks with it and with the transcript's state, so that a source that
repeats a key still gives other masks for another statement
([docs/encodings.md](https://github.com/etairi/kafes/blob/main/jindo/docs/encodings.md)).

## Malleability of the last message

The verifier computes **h** = **A f**<sup>\*</sup> + **B**′**r**<sub>1</sub> + **r**<sub>2</sub> −
*B*<sub>*t*</sub>**T̂c**, in which the identity block **r**<sub>2</sub> of **r** =
(**r**<sub>1</sub>, **r**<sub>2</sub>) enters as it is. So anyone can turn a proof into another proof
of the same statement without the witness: adding a short δ to **r**<sub>2</sub> adds δ to **h**,
and the proof verifies while ‖**f**<sup>\*</sup>‖ + ‖**r**‖ + ‖**h**‖ stays within *B̄*. Honest
proofs leave a wide margin: every change of one coefficient of **r**<sub>2</sub> that
`tests/tamper.rs` makes, up to the end of its range, verifies. The paper's protocol is malleable in
the same way, as its verifier checks the same equation.

Knowledge soundness is unaffected. The extractor uses the verifier's equation as **A
f**<sup>\*</sup> + **B**′**r**<sub>1</sub> + (**r**<sub>2</sub> − **h**) = *B*<sub>*t*</sub>**T̂c**, in
which **r**<sub>2</sub> and **h** appear only through **r**<sub>2</sub> − **h**, which the change
keeps, and every accepted proof has ‖(**f**<sup>\*</sup>, **r**<sub>1</sub>, **r**<sub>2</sub> −
**h**)‖ ≤ ‖**f**<sup>\*</sup>‖ + ‖**r**‖ + ‖**h**‖ ≤ *B̄*. But a statement has many proofs, and
anyone holding one can make others, so a proof is unfit as an identifier, of a transaction for
example, and an application must not rely on its uniqueness.

### A variant that sends only r<sub>1</sub> (not implemented)

The prover could send **r**<sub>1</sub> alone, and the verifier compute **h** = **A
f**<sup>\*</sup> + **B**′**r**<sub>1</sub> − *B*<sub>*t*</sub>**T̂c**, into which the honest
**r**<sub>2</sub> then moves. This version keeps the paper's protocol, and the variant is a possible
later improvement, to be weighed by its effect on performance. Our analysis, not in the paper:

- it is sound. An extracted opening has **r**<sub>2</sub> = 0, so **h** alone fills the identity
  block, and binding over [**A** | **B**′ | **I**<sub>μ</sub>] holds with Theorem 1's bound
  exactly,
- each proof is μ*d* coefficients shorter, of the range of **r**,
- the question of the previous section disappears: with **h** alone in the identity block, the
  vector that binding sees is (**f**<sup>\*</sup>, **r**<sub>1</sub>, **h**) itself, so no
  re-randomization through **r**<sub>2</sub> exists and a bound on the concatenation would lose
  nothing,
- the honest **h** grows by the aggregated **r**<sub>2</sub>, so the honest bounds count
  ‖**r**<sub>1</sub>‖ + ‖**r**<sub>2</sub>‖, at most √2 times ‖**r**‖, in place of ‖**r**‖: their
  terms *B*<sub>χ</sub>√((μ + ν)*d*) and σ√(2(μ + ν)*d*) become *B*<sub>χ</sub>(√(ν*d*) + √(μ*d*))
  and σ(√(2ν*d*) + √(2μ*d*)), a little larger.

## Deviations that bear on security

The crate documentation (the module `pcs`) lists every deviation. Against the reference
implementation (ringo-snark), all toward the paper: line 9 of Fig. 7 exact over the integers with
**z** range-checked, **t̂** absorbed before **c**, *x*<sup>\*</sup> never 0, challenges exactly
uniform of weight *w*, exact *D*<sub>σ</sub> masks and exact rejection sampling, a bounded number
of attempts whose counter enters the transcript, and the sums of norms of lines 7 and 8 where the
reference bounds the norms of the concatenations. Against the paper: the restart of an attempt
whose mask has a column above its norm of Lemma 1 (its cost to hiding is in the table above), and
the non-interactive transform.

## Input validation

- `JindoParams::preset` refuses fields, sizes and levels without a set, and every set it returns
  passes `JindoParams::new` and the checks of its level.
- `JindoParams::new` refuses fields that are not prime or not of 128 to 1024 bits, ring degrees
  that are not powers of two from 64 to 4096 or that *k* does not divide, shapes and ranks out of
  their ranges, NTT primes that are not distinct primes ≡ 1 (mod 2*d*) below 2<sup>62</sup>, σ too
  small for *M* or above 2<sup>58</sup>, moduli under which the honest **h** or **s** would wrap,
  Module-SIS bounds not below their moduli, and integers that leave their types.
- The prover refuses openings of other parameters, empty or too large batches, and points of the
  wrong length or of another field.
- The decoders refuse every input that the encoders do not produce, and the verifier checks the
  shapes and ranges of the statement and the proof before it replays the transcript
  ([docs/encodings.md](https://github.com/etairi/kafes/blob/main/jindo/docs/encodings.md)).

## Reporting a vulnerability

See [SECURITY.md](https://github.com/etairi/kafes/blob/main/SECURITY.md): private vulnerability
reporting on GitHub.
