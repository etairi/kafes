# kafes-akita: Security

Part of the documentation of kafes-akita, whose
[README](https://github.com/etairi/kafes/blob/main/akita/README.md) gives the overview. The crate
has not been audited.

**No schedule of this version carries a security claim.** The crate has no parameter rule: the
ranks, bases, challenge families and bounds of a `Schedule` are the caller's, and
`Schedule::check` checks that the crate can run a schedule, not that it is secure
([docs/parameters.md](https://github.com/etairi/kafes/blob/main/akita/docs/parameters.md)).

## What the paper proves

Akita (Dao, Bodaghi, Khajehpour, Vitto, Badakhshan, Georghiades, Liu, Zhang and Thaler,
Cryptology ePrint Archive 2026/1983, "the paper") states its results for **admissible
schedules** (its Definition 9.2): schedules of the analysed family (F1) to (F3) whose levels
connect (I1 to I3, C1 to C6), whose extractors apply (E1 to E3), and which meet the security
conditions (S1 to S3), every Module-SIS instance at its floor and the Fiat-Shamir budget among
them. For those it proves:

- **Completeness** (Theorem 10.9): an honest execution aborts with a probability that the
  schedule bounds, through the nonce budgets. For responses whose bounds come from the paper's
  response model (App. K.3), the statement is conditional on its premise (152), which the paper
  motivates but does not prove for the actual integer responses.
- **Knowledge soundness** of the interactive protocol of a fixed schedule (Theorem 10.40) and of
  its Fiat-Shamir transform in the classical random oracle model (Theorem 10.46), under
  Module-SIS for every matrix view of the schedule, with a knowledge error that the schedule
  determines (Eqs. (183) to (195)). The quantum random oracle model is left to future work
  (Section 14).
- **Binding of the compression chains** (Lemma 4.3): two openings of one payload whose chain
  digits lie in {−1, 0} give a collision of the original map at its certified bound or a
  collision of norm one of a chain map.
- The parts on which these rest, among them the sum-check (Theorem 3.3), the ring-switch lift
  (Lemma 3.4), the tensor reduction (Theorem 5.1) and the rejection sampling of the fold
  challenges with a draw limit (Lemma 10.1).

## How this crate stands to it

- **Outside the analysed family.** (F1) puts direct coefficient packing at the nonterminal folds
  of levels 0 and 1. This version opens every level by the evaluation trace, so none of its
  schedules is in the family, and the paper's theorems do not cover them as stated. Whether the
  paper's analysis of evaluation-trace folds, which it applies from level 2 on, carries over to
  levels 0 and 1 unchanged has not been checked here. (F2) asks that the root be compressed and
  that compression stop at most once: `Schedule::check` allows that but does not require it.
- **Security conditions not checked.** Without a rule, nothing checks (S1) (the Module-SIS floor
  of every instance), (S2) (the honest query count) or (S3) (the Fiat-Shamir budget). Of (E1) the
  crate computes the exact size of every challenge family (`Family::size`, tested against the
  paper's figures) but checks no bound on it.
- **What `Schedule::check` does check**, so that the protocol's integers mean what the relation
  needs: ring degrees that divide where the paper requires (C2), every carried digit base at most
  *b*<sup>⋆</sup> (C4), the certified response envelope of Eq. (77),
  (*b*<sup>⋆</sup>/2)(*b*<sub>*z*</sub><sup>δ<sub>*f*</sub></sup> − 1)/(*b*<sub>*z*</sub> − 1),
  below *q*/2, the terminal's bound below *q*/2, sums of a response that fit `i64`, compressed
  images of at most 8 KiB, and sizes that fit `usize`. Above *q*/2 the range check would leave
  **z** unconstrained modulo *q* (two certified digit vectors recompose to integers that agree
  modulo *q*), and **A** would bind nothing. The paper sizes **A** by this envelope (Eq. (78)),
  and its Module-SIS floor (S1) cannot hold once the collision radius reaches *q*/2, so in the
  paper the condition comes with the parameter rule, which this version does not have yet.
- **Tested, not proved.** The tests run honest openings and cheating provers on small schedules
  ([docs/testing.md](https://github.com/etairi/kafes/blob/main/akita/docs/testing.md)): evidence
  that the implementation does what the paper describes, not a proof.

## Assumptions

What a parameter rule will rest on, in the paper's model:

1. **Module-SIS in the infinity norm** for every matrix view of a schedule: **A** at the certified
   collision radius 2κ̄<sub>1</sub>Δ<sup>cert</sup><sub>*f*</sub> (Eq. (50)), **B** and **D** at
   *b*<sup>⋆</sup> − 1 (Eq. (49)), the compression maps **F**<sub>1</sub>, **F**<sub>2</sub>,
   **H**<sub>1</sub>, **H**<sub>2</sub> at 1 (Lemma 4.3, with their digits restricted to {−1, 0}
   by the binariness term of the fused sum-check, Remark 6.2), and the terminal's
   **A**<sub>term</sub>. The matrices are prefix views of one stream expanded from a public
   32-byte seed (Section 4.3), so the views of different matrices overlap, as in the paper. For
   the compression maps at the shapes of Table 10 the paper estimates at least 147 bits under the
   quantum ADPS16 core-SVP model with the LGSA shape of a reduced basis (App. G). These estimates
   were not recomputed here.
2. **The random oracle model** for SHAKE128: the challenges of the transcript (kafes-transcript,
   with kafes-sampling's streams for field elements and fold challenges) and the expansion of the
   setup ([docs/encodings.md](https://github.com/etairi/kafes/blob/main/akita/docs/encodings.md)).
   The setup is sampled by exact rejection, so the bias term Δ<sub>setup</sub> ≤
   *N*<sub>setup</sub>*q*2<sup>−*w*</sup> of the paper's Eq. (36) and Theorem 10.46 is zero.
3. **Invertible differences of challenges.** For *q* = 2<sup>32</sup> − 99 ≡ 5 (mod 8),
   *X*<sup>*d*</sup> + 1 splits into two irreducible factors modulo *q*, and every nonzero element
   with ‖*c*‖<sub>∞</sub> < *q*<sup>1/2</sup>/√2 is invertible (the paper's Section 3.1, after
   Lyubashevsky and Seiler). Two challenges with coefficients in {0, ±1, ±2} differ by at most 4
   in each coefficient.
4. **The field.** *E* = 𝔽<sub>*q*<sup>4</sup></sub> in the paper's ring-subfield basis is
   kafes-math's `Fqk<4>`. The tests check it against the reference's quartic product, against the
   paper's definition through products in the ring, and against the minimal polynomial
   *x*<sup>4</sup> − 4*x*<sup>2</sup> + 2 of *e*<sub>1</sub>, which Rabin's test shows irreducible.

## The knowledge error, when a rule exists

The paper's error of one level (its Eq. (189)) counts the fold challenges, *W*/\|*C*<sup>acc</sup>\|
for *W* coordinates, and terms of the form *c*/\|*E*\| for the ring switch (2*d*<sub>max</sub>
under the quotient lift), the row batching, the range point, the binariness point, the stages of
the range tree, the batching of the fused claims and the rounds of the sum-checks. kafes'
convention (as for kafes-hachi) asks that the sum over a whole opening be at most
2<sup>−λ</sup>, without the factor (*Q*<sub>max</sub> + 1) of the paper's Fiat-Shamir budget
(Eq. (195)). With \|*E*\| ≈ 2<sup>128</sup>, the ring switch of a level at
*d*<sub>max</sub> = 2048 alone costs 2 · 2048/2<sup>128</sup> = 2<sup>−116</sup>, so under that
convention the profile *q* = 2<sup>32</sup> − 99, *k* = 4 can give a 100-bit set but not a
128-bit one: that needs a larger field (*k* = 8 over this *q*, outside the paper's *k* ∈ {1, 2,
4}) and challenge families of more than 2<sup>128</sup> elements.

## What this crate adds or changes

The crate documentation states each choice where it is made:

- **Transcript and streams.** kafes' framed SHAKE128 transcript and kafes-sampling's streams, for
  the setup, the field challenges and the fold challenges: the proofs are not those of the
  reference implementation.
- **The range tree.** The stages of the product tree are batched by the powers of one challenge,
  as the reference does: the paper leaves this open and charges (*n* − 1)/\|*E*\| for *n* nodes
  (Eq. (187)).
- **The operator-norm filter** takes the paper's error bound ε = 4 (App. H.3), where the reference
  takes the bound of its own tables, 1. Both satisfy the paper's Theorem H.1. The filter serves the
  Euclidean route, which is not implemented yet.
- **The binariness term** of Remark 6.2 joins the fused sum-check at compressed levels, with
  ζ<sub>bin</sub> drawn after the range claim and before γ, as Fig. 6 orders them.
- **The successor witness** follows Eq. (76) without the scheduled zero alignment of App. L.2,
  which only a structured verifier needs.
- **The terminal** sends every inner image and every partial (no last-block variant, Eq. (131)),
  and its response in coefficients of a fixed width (no prefix code, App. L.2).
- **Nonces.** The prover tries up to *N*<sub>try</sub> nonces per fold and at the terminal for a
  response within its digits or bound, and the verifier refuses nonces outside the set. There is no
  proof of work.
- **Decoding.** Commitments and proofs decode only from their own encodings
  ([docs/encodings.md](https://github.com/etairi/kafes/blob/main/akita/docs/encodings.md)). The
  property tests check this on random and changed inputs: evidence, not a proof.

## What it does not guarantee

- **Any security level.** See the first paragraph.
- **Zero knowledge or hiding.** Commitments are deterministic, and the messages of an opening
  (the partial evaluations, the terminal's response) reveal information about the polynomial.
- **Constant time.** The prover's running time and memory accesses depend on the polynomial and on
  the witnesses, and the verifier's on the proof.

## Left for later

- A parameter rule with sets of 128 bits (the default) and 100 bits, with Module-SIS from the
  Lattice Estimator, the knowledge-error sum of a whole opening, and for 128 bits the larger field
  and heavier challenge families above. Which model of a reduced basis to use matters here:
  kafes-hachi's levels rate Module-SIS under the Lattice Estimator's default (GSA), while the
  paper rates its instances under LGSA, and a rough estimate (not the estimator's output) suggests
  that for tall instances of bound one, such as the compression maps, GSA rates them far above
  LGSA. The rule should compare both with the estimator before it sizes any map.
- The rest of the paper: direct coefficient packing at levels 0 and 1, the quotient-free check,
  the exact ℓ<sub>2</sub> route, setup offloading, batches of several claims and groups, the
  terminal's last-block variant, and the structured evaluation of the verifier's weights
  (App. B and C), without which the verifier takes time linear in the witness.
