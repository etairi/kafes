# kafes-greyhound: Security

Part of the documentation of kafes-greyhound, whose
[README](https://github.com/etairi/kafes/blob/main/greyhound/README.md) gives the overview. The
crate has not been audited.

## What is guaranteed

kafes-greyhound implements Greyhound (Nguyen and Seiler, CRYPTO 2024, Cryptology ePrint Archive
2024/1293, "the paper") with the LaBRADOR proof of jali (Beullens and Seiler, CRYPTO 2023, ePrint
2022/1341, "BS23"). The paper's Theorem 4.1 proves, under Module-SIS:

- **Binding.** Two openings of one commitment to different polynomials give a short nonzero
  solution *z* of [*A* | *B*]*z* = 0 (weak binding).
- **Knowledge soundness of evaluation proofs.** From a prover that convinces the verifier of
  *f*(*x*) = *y* with probability ε, an extractor obtains, with probability at least ε − ε′ −
  *r*/|*C*|, a (weak) opening of the commitment to a polynomial with *f*(*x*) = *y*, or a short
  nonzero solution of [*B* | *D*]*z* = 0. Here ε′ is the knowledge error of the proof of the
  reduced relation (jali's LaBRADOR), *r* the number of columns (`Params::n`) and *C* the set of
  challenges.

What this crate adds to that, and where it stops:

- **Concrete parameters.** The crate takes the ranks for the bounds that the reference
  implementation's verifier checks (next sections and `docs/parameters.md`): this documentation
  does not derive them from the norms in Theorem 4.1. Its rule chooses them for a bound on the
  witness's norm that holds for any polynomial in expectation over the challenges, where the
  reference predicts the norm of uniform polynomials.
- **Completeness.** The verifier checks the ranks against the norm that a proof states, and the
  prover retries with new challenges, up to 64 times, while the norm of its witness fails them.
  Honest proofs of polynomials with digits at their largest values, of equal columns and of
  uniform coefficients verify in the tests (`tests/completeness.rs`), at both levels and three
  moduli. No bound on the probability that all 64 attempts fail is proven: the bound on the norm
  holds in expectation, and the norm's distribution is not bounded here.
- **Non-interactive proofs.** The paper's protocol is interactive, and the crate applies the
  Fiat–Shamir transform with SHAKE128 as the random oracle (`docs/encodings.md`). The paper
  points to [FMN23, Lemma 2.32] for the non-interactive version of coordinate-wise special sound
  protocols in the random oracle model (a footnote in its Section 2.2). No bound for the
  non-interactive composition with jali's LaBRADOR is stated or checked here.
- **Decoding.** The decoders accept at most one encoding of each value and are written not to
  panic, and the verifier refuses commitments and proofs of the wrong shape with an error
  (`docs/encodings.md`). The property tests and the fuzz targets check this on random and changed
  inputs: evidence, not a proof.

It does not guarantee:

- **Hiding or zero knowledge.** Commitments, the value *y*, the front end's messages and the
  LaBRADOR proof reveal information about the polynomial. BS23 sets zero knowledge aside, and so
  does jali. Section 4.5 of the paper describes how to add hiding, which this crate does not
  implement.
- **Constant time.** The prover's running time and memory accesses depend on the polynomial, its
  digits and the witness of the reduced relation, and so do jali's prover's. Do not let an
  attacker time or observe the prover of a polynomial that must stay secret.

## Assumptions

1. **Module-SIS** over *R*<sub>*q*</sub> = ℤ<sub>*q*</sub>\[*X*\]/(*X*<sup>64</sup> + 1), at the ranks
   κ and κ<sub>1</sub> and the bounds of the next section, with the public matrices *A*, *B* and
   *D* uniform: the paper's Remark 4.2. They are expanded from a 32-byte seed through SHAKE128
   (`docs/encodings.md`), which is uniform in the random oracle model, and no party holds a
   trapdoor for them.
2. **The random oracle model** for SHAKE128: the transcript's challenges, the matrices and jali's
   own randomness.
3. **Invertible differences of challenges.** For a prime *q* ≡ 5 (mod 8), every *f* ∈
   *R*<sub>*q*</sub> with 0 < ‖*f*‖<sub>∞</sub> < *q*<sup>1/2</sup>/√2 is invertible (the paper's
   Lemma 2.1, from [LS18]). Two challenges differ by coefficients in [−4, 4] for the reference's
   set and in [−6, 6] for the heavy one, so their difference is invertible for every *q* > 32 and
   *q* > 72, which every supported modulus is.
4. **jali's LaBRADOR**, with its knowledge error at its policy (jali's `docs/labrador.md` and
   `docs/security.md`). Its extractor bounds a witness by √(337/30)β ≈ 3.35β for a stated norm
   β: jali's verifier accepts projections up to √337β, and a projection is shorter than √30
   times the projected vector with probability about 2<sup>−128</sup> (BS23 Lemma 4.1). This
   slack *s* = √(337/30) enters the parameter rule.

## Security level

The parameter rule (`docs/parameters.md`) takes for κ and κ<sub>1</sub> the least ranks for which
Module-SIS is hard for the bounds that the reference's verifier checks (`polcom_reduce` of
`greyhound.c`): 6*Ts*2<sup>*b*<sub>*u*</sub></sup>β for κ and 2*s*β for κ<sub>1</sub>, with *T* the
challenges' bound on the operator norm, *s* the slack and β the norm the proof states. The
verifier checks the same at the norm each proof states (`Params::check_norm`). These concrete
bounds are the reference's: this documentation does not derive them from the constants of
Theorem 4.1.

"Hard" is the reference's estimate `sis_secure`, the one the paper cites ([MR08]): rank *k* is hard
for the Euclidean bound *B* when log<sub>2</sub> *B* < min(log<sub>2</sub> *q*, 2√(64*k*
log<sub>2</sub> *q* log<sub>2</sub> δ)), the length of the shortest vector that lattice reduction of
root Hermite factor δ finds in the best sublattice.

A level of λ bits (`Security::bits`) sets three things for the BKZ block size *b* = ⌈λ/0.292⌉:

- **The commitments.** δ = δ<sub>0</sub>(*b*) by Chen's formula for BKZ
  (`Security::delta_for_block_size`), whose cost in the core-SVP model is 2<sup>0.292*b*</sup>
  classically and 2<sup>0.265*b*</sup> with a quantum sieve.
- **jali's LaBRADOR.** Its levels at the policy of block size max(*b*, 346), jali's least.
- **The challenges.** A set *C* with *r*/|*C*| ≤ 2<sup>−λ</sup> for the *r* = *n* columns, which
  `Params::derive` and `PublicParams::with_params` check (`Security::challenges_suffice`).

| level | block size, commitments | jali's block size | core-SVP, classical | core-SVP, quantum | challenges | log<sub>2</sub> \|*C*\| | columns |
|---|---|---|---|---|---|---|---|
| `bits128()`, the default | 439 | 439 | about 128 bits | about 116 bits | heavy | 140.44 | up to 5,556 |
| `bits100()` | 343 | 346 | about 100 bits | about 91 bits | the reference's | 121.15 | up to 2<sup>21.15</sup> |

The **reference's set** has 32 coefficients ±1 and 8 coefficients ±2 with operator norm at most
*T* = 14: C(64, 32)·C(32, 8)·2<sup>40</sup> ≈ 2<sup>124.0</sup> polynomials before the norm condition,
which keeps 13.94% of draws. The **heavy set** has 30 coefficients ±1, 11 coefficients ±2 and 3
coefficients ±3 with *T* = 17.5: about 2<sup>143.37</sup> before the condition, which keeps 13.07%.
Both fractions are estimates from 16,000,000 draws (`tools/challenges.py`, standard error 0.0001),
and so are the sizes 2<sup>121.15</sup> and 2<sup>140.44</sup>, to 0.002 bits at two standard errors.
The heavy set's larger *T* and ‖*c*‖ (‖*c*‖<sup>2</sup> = 101 against 64) raise the bounds of the
binding, and with them the ranks at some lengths (`docs/parameters.md`). Among the
distributions of about 2<sup>140</sup> challenges whose norm condition keeps at least 13% of draws,
about the reference set's share, `tools/challenges.py search 140` ranks the heavy set third by
*T*‖*c*‖ (175.9 against 175.0 for the first two), with the largest set of the three
(2<sup>140.44</sup> against 2<sup>140.15</sup> and 2<sup>140.07</sup>), which covers the most columns.
Without that condition, sets with *T*‖*c*‖ down to 171 keep 3% to 6% of draws.

**Retries.** The prover may take up to 64 sets of challenges for one statement, by the attempt
number in the transcript. Viewed as an interactive protocol in which the prover chooses among 64
challenge vectors, the amortization step's term *r*/|*C*| of Theorem 4.1 grows by at most a factor
64, 6 bits: to at most 2<sup>6−λ</sup>. In the random oracle model each attempt costs the prover a
query, like any change of its messages.

`Security::REFERENCE` (slack 2, δ = 1.00444, a block size of about 342, the reference's set and
jali's default policy) reproduces the reference's parameters with `Params::derive_first`, for
comparisons only: its slack is not what jali's extractor guarantees, and the reference's rule
predicts too low a norm for some polynomials.

Core-SVP counts one call to a sieve in dimension *b* and leaves out its polynomial factors and
memory, and Chen's formula is a heuristic for large *b*: these are estimates, not proofs. The
paper gives its concrete sizes for about 128 bits (its Table 1). Version 0.1's default took δ =
1.00444 for the commitments, about 100 bits, and jali's policy of block size 439 for its levels.

## Deviations from the reference that bear on security

The crate ports the front end of the authors' C implementation (`lattice-dogs/labrador` at
8b6626b, "the reference"). Where it departs from it (the crate documentation lists every
deviation):

- **Public matrices.** The reference reads *A*, *B* and *D* from one sequence of uniform ring
  elements as structured matrices over an extension ring whose product keeps the first κ of its
  components, *D* and part of *B* reading the same elements as *A*. Here they are independent and
  uniform, the setting of the paper's Remark 4.2. Dao et al. (Akita, ePrint 2026/1983, Appendix
  J.2) point out that the published Module-SIS theorem does not establish binding for the
  reference's truncated extension-ring map. It does for the matrices here.
- **The operator norm of the challenges.** The reference's check reads *c*<sub>*j*</sub> +
  *c*<sub>*j*</sub>*i* where it should read *c*<sub>*j*</sub> + *c*<sub>*j*+32</sub>*i*, so it bounds
  another quantity: of 20000 of its challenges, 83.2% had an operator norm above 14. Here the
  operator norm itself is at most *T* = 14, as the analysis assumes.
- **The transcript.** The reference hashes only the low 32 bits of *x* and *y*, so at moduli
  above 2<sup>32</sup> its challenges do not bind their high bits. Here they are absorbed whole.
- **The slack.** The reference chooses its ranks for a slack of 2, marked `FIXME`, while its
  LaBRADOR guarantees √(256/30) ≈ 2.92. The levels here use jali's √(337/30).
  `Security::REFERENCE` reproduces the reference's parameters for comparisons, with its slack of 2,
  and is not meant for use.
- **The parameter rule.** The reference predicts the witness's norm for uniform polynomials,
  with a base 2<sup>*b*</sup> for *b* = ⌊(*L* + ⌊*f*/2⌋)/*f*⌋ whose top digit can exceed *b* bits, and
  takes the first expansion factor with ranks of at most 32. The verifier checks the actual norm,
  so its prediction bears on completeness, not soundness: in version 0.1, polynomials whose
  digits take their largest values gave norms up to 2.6 times the prediction, and honest proofs
  were rejected (`docs/parameters.md`).
  Here the bound holds for any polynomial in expectation, the prover retries, and the factor is
  the one of the smallest predicted proof (`docs/parameters.md`).
- **The challenges at 128 bits.** The reference's set has about 2<sup>121.15</sup> elements, so
  *r*/|*C*| ≤ 2<sup>−128</sup> holds for no number of columns. The default level takes the heavy
  set instead.

## Randomness

`commit`, `prove` and `verify` draw no randomness: given the parameters and the seed, every byte
is deterministic, including jali's proof, whose projections and challenges come from its
transcript. The seed of the public matrices is public. There are no secret keys and nothing to
wipe, and no zeroization is performed: the polynomial and the prover's opening stay in memory
until the caller drops them.

## Input validation

- `PublicParams::new` and `PublicParams::with_params` refuse a modulus that is not a prime ≡ 5
  (mod 8) in (2<sup>16</sup>, 2<sup>62</sup>) and parameters that fail `Params::validate`.
- `commit` and `prove` refuse a polynomial of the wrong length or with a coefficient of *q* or
  more, and a point of *q* or more. `prove` also refuses a commitment or an opening of another
  shape.
- `verify` first checks the shapes: a commitment and *u*<sub>2</sub> of κ<sub>1</sub> ring elements of
  64 residues below *q*, and a point and value below *q*. Then it checks the ranks against the
  stated norm, builds the reduced relation, and verifies jali's proof, whose length jali bounds
  when it is decoded. The fields of commitments and proofs are public, so these checks also cover
  values built by hand, which no decoder returns.

## The tail

The module `tail` uses the same commitments with *f* = 1, and its own rule at the level of λ bits
(`Security::bits`): δ = δ<sub>0</sub>(⌈λ/0.292⌉) for the commitments, jali's policy at the block
size max(⌈λ/0.292⌉, 346) for its levels, and the level's challenges, which must cover the columns
of all claims. Its rule predicts the norm of digits whose second moment is at most the square of
their bound, with the low digit of *z* uniform, and its prover restarts while the norm fails the
ranks. Its prover may restart with up to 64 sets of amortization challenges, which costs up to 6
bits of the amortization step's soundness. Its witness has *Kf*<sub>*u*</sub>*n* ring elements per
claim for *w*, so its ranks are chosen for the largest *K* of the claims: 4 by `TailParams::new`,
8 by `TailParams::with_degree`. Its module documentation leaves its knowledge soundness out of
scope. Not zero knowledge, variable time.

## Reporting a vulnerability

See [SECURITY.md](https://github.com/etairi/kafes/blob/main/SECURITY.md): private vulnerability
reporting on GitHub.
