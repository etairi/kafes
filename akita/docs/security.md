# kafes-akita: Security

Part of the documentation of kafes-akita, whose
[README](https://github.com/etairi/kafes/blob/main/akita/README.md) gives the overview. The crate
has not been audited.

**The four presets of `Schedule::preset` carry the level of 100 bits, and no other schedule
carries a security claim.** The crate has no rule for other schedules: their ranks, bases,
challenge families and bounds are the caller's, and `Schedule::check` checks that the crate can
run a schedule, not that it is secure
([docs/parameters.md](https://github.com/etairi/kafes/blob/main/akita/docs/parameters.md)). What
the level asks and how the presets meet it is in the module documentation of `security` and in
docs/parameters.md.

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

- **Inside the analysed family, as far as a schedule can leave it.** `Schedule::check` refuses
  every schedule outside (F1) to (F3) that a `Schedule` can express. (F1): direct coefficient
  packing exactly at the nonterminal folds of levels 0 and 1, with coefficient-ℓ<sub>∞</sub>
  response bounds, and the evaluation trace with its tensor reduction at every later fold and at
  the terminal, the policy of the paper's Eq. (127). (F2): a compressed root, and compression that
  may stop once and never resumes. (F3) holds by construction, as every fold uses the quotient
  lift. The crate has no Euclidean route, no setup offloading, no response chunking and no
  quotient-free fold, so the clauses of (F1) to (F3) about them have nothing to refuse.
- **Packing as the paper describes it.** At a packing fold the commitment puts each run of
  *d*<sub>A</sub> evaluations in the monomials of one ring element (Eq. (56)), the partials are
  the contractions *e*<sub>*i*</sub>(*Y*) in *E*[*Y*]/(*Y*<sup>*d*<sub>car</sub></sup> + 1) of
  Eq. (57) with their *k d*<sub>car</sub> coordinates bound by **D** (Eqs. (58) and (67) to
  (70)), the claim is opened by the scalar row of Eq. (94) without a tensor reduction, and one
  challenge *c*<sub>*i*</sub> of the subring acts in the carrier row of Eq. (63) and, embedded as
  ι(*c*<sub>*i*</sub>), in the rows of **A** (Eq. (64)). The carrier row is lifted with a quotient
  of *k* planes and the modulus factor α<sup>*d*<sub>car</sub></sup> + 1 (Eq. (113)), and the
  rows of **A** read the challenge at α<sup>*k h*<sub>car</sub></sup> (Eq. (114)). With one
  claim there is no scalar-batching draw: the only weight is 1 (Eqs. (71) and (72), Section 5.6).
  The tests check the identity *L*(ι(*c*)*F*) = *c L*(*F*) of Eq. (61) and that every row of the
  relation reads exactly the witness entries the paper's App. C.2 assigns to it.
- **The admissibility of the presets, as far as it is checked.** The paper's theorems cover
  admissible schedules (its Definition 9.2): schedules of the family that also meet the
  interface, compatibility, extraction and security conditions. The interface conditions I1 to
  I3 hold by construction (one root group with one claim and no padding, every later source a
  direct edge, the last edge the terminal's inner state). Of the compatibility conditions,
  `Schedule::check` checks the dimensions of C1 and C2 (*d*<sub>A</sub> = *k
  h*<sub>car</sub>*d*<sub>car</sub>, *d*<sub>B</sub> | *d*<sub>A</sub>, *d*<sub>D</sub> |
  *d*<sub>op</sub>, the slices, compressed images of at most 8 KiB) and the bases of C4, C3 holds
  by construction, and C5 and C6 concern setup offloading, which the crate does not have. Of the
  extraction conditions, (E2) holds trivially, as no fold filters its challenges and every first
  draw is accepted, and (E1) holds: the exact size of every family enters the knowledge error,
  and its differences of norm at most 4 are invertible (Assumption 3 below). The tree size of
  (E3) is not computed: for a fixed schedule it is a finite product (the paper's Eq. (197)), and
  the condition bounds it over a family of schedules. For the presets, (S1) holds by the
  estimator's costs, with the maps of 32 rows costed by direct calls of the estimator where the
  script cannot cost them, (S2) holds with 355 to 558 honest queries, and (S3) holds for
  *Q*<sub>max</sub> = 2<sup>15</sup> (docs/parameters.md). For any other schedule nothing checks
  (S1).
- **What `Schedule::check` also checks**, so that the protocol's integers mean what the
  relation needs: every carried digit base at most *b*<sup>⋆</sup> (C4), the certified response
  envelope of Eq. (77), (*b*<sup>⋆</sup>/2)(*b*<sub>*z*</sub><sup>δ<sub>*f*</sub></sup> −
  1)/(*b*<sub>*z*</sub> − 1), below *q*/2, the terminal's bound below *q*/2, sums of a response
  that fit `i64`, and sizes that fit `usize`. Above *q*/2 the range check would leave **z**
  unconstrained modulo *q* (two certified digit vectors recompose to integers that agree modulo
  *q*), and **A** would bind nothing. The paper sizes **A** by this envelope (Eq. (78)), and its
  Module-SIS floor (S1) cannot hold once the collision radius reaches *q*/2, so in the paper the
  condition comes with the parameter rule.
- **Inferred, not read.** The paper fixes the order of a partial's coordinates (block, then
  extension coordinate *t*, then carrier coordinate *j*, Section 5.3) but not, in words, the order
  of the variables of a packing point. The crate takes (**r**<sub>pack</sub>,
  **r**<sub>tail</sub>, **r**<sub>pos</sub>, **r**<sub>blk</sub>), lowest first, which follows
  from the entry (*iM* + *x*)*d*<sub>A</sub> + *a* + *k h*<sub>car</sub>*j* of Eq. (56), the block
  split of Eq. (42) and the little-endian addresses of App. B.1, and which the reference
  implementation uses.
- **Tested, not proved.** The tests run honest openings and cheating provers on small schedules
  ([docs/testing.md](https://github.com/etairi/kafes/blob/main/akita/docs/testing.md)): evidence
  that the implementation does what the paper describes, not a proof.

## Assumptions

What the level of the presets rests on, in the paper's model:

1. **Module-SIS in the infinity norm** for every matrix view of a schedule: **A** at the certified
   collision radius 2κ̄<sub>1</sub>Δ<sup>cert</sup><sub>*f*</sub> (Eq. (50)), **B** and **D** at
   *b*<sup>⋆</sup> − 1 (Eq. (49)), the compression maps **F**<sub>1</sub>, **F**<sub>2</sub>,
   **H**<sub>1</sub>, **H**<sub>2</sub> at 1 (Lemma 4.3, with their digits restricted to {−1, 0}
   by the binariness term of the fused sum-check, Remark 6.2), and the terminal's
   **A**<sub>term</sub>. The matrices are prefix views of one stream expanded from a public
   32-byte seed (Section 4.3), so the views of different matrices overlap, as in the paper, which
   reduces collisions of the shared stream to ordinary Module-SIS instance by instance (Lemma
   10.20). The costs are the Lattice Estimator's under the classical core-SVP model, the lesser of
   its GSA and LGSA shapes ([docs/parameters.md](https://github.com/etairi/kafes/blob/main/akita/docs/parameters.md)).
   For the compression maps it gives at least 162.35 bits for the first (64 rows, at most 65,536
   columns in the presets) and 168.78 bits for the second (32 rows, 2048 columns, by direct calls,
   as the script cannot cost it), where the paper estimates 147.34 and 153.17 bits under the
   quantum model with LGSA at the largest first map of Table 10 (App. G). For **B** and **D** of
   the roots of 2<sup>22</sup> and 2<sup>24</sup> (256 rows, bound 7), where the estimator's infinity-norm calls overflow at the wider
   widths, the costs rest on their Euclidean cost at the bound β√*m*, a lower bound, at least
   168.48 bits. The costs count neither the ring nor the module structure, as the paper's do not.
2. **The random oracle model** for SHAKE128: the challenges of the transcript (kafes-transcript,
   with kafes-sampling's streams for field elements and fold challenges) and the expansion of the
   setup ([docs/encodings.md](https://github.com/etairi/kafes/blob/main/akita/docs/encodings.md)).
   The setup is sampled by exact rejection, so the bias term Δ<sub>setup</sub> ≤
   *N*<sub>setup</sub>*q*2<sup>−*w*</sup> of the paper's Eq. (36) and Theorem 10.46 is zero.
3. **Invertible differences of challenges.** For *q* = 2<sup>32</sup> − 99 ≡ 5 (mod 8),
   *X*<sup>*d*</sup> + 1 splits into two irreducible factors modulo *q*, and every nonzero element
   with ‖*c*‖<sub>∞</sub> < *q*<sup>1/2</sup>/√2 is invertible (the paper's Section 3.1, after
   Lyubashevsky and Seiler). Two challenges with coefficients in {0, ±1, ±2} differ by at most 4
   in each coefficient. This holds in the challenge subring of a packing fold too, a ring of the
   same form at degree *d*<sub>car</sub>, and ι maps its units to units of the ring of **A**
   (Lemma 4.2), so the same difference inverts the carrier row and the rows of **A**.
4. **The field.** *E* = 𝔽<sub>*q*<sup>4</sup></sub> in the paper's ring-subfield basis is
   kafes-math's `Fqk<4>`. The tests check it against the reference's quartic product, against the
   paper's definition through products in the ring, and against the minimal polynomial
   *x*<sup>4</sup> − 4*x*<sup>2</sup> + 2 of *e*<sub>1</sub>, which Rabin's test shows irreducible.

## The knowledge error

The paper's error of one level (its Eq. (189)) counts the fold challenges, *W*/\|*C*<sup>acc</sup>\|
for *W* coordinates, and terms of the form *c*/\|*E*\| for the ring switch (2*d*<sub>max</sub>
under the quotient lift), the row batching, the range point, the binariness point, the stages of
the range tree, the batching of the fused claims and the rounds of the sum-checks. At a packing
fold the challenge family is the subring's, at degree *d*<sub>car</sub> (the paper's
*d*<sub>car</sub> = 64 family has about 2<sup>128.09</sup> elements), the carrier row enters the
ring switch once, at degree *d*<sub>car</sub>, and there is no tensor reduction to count. The
presets' level takes the paper's Fiat-Shamir budget (Eq. (195)): (*Q*<sub>max</sub> +
1)ε<sub>int</sub> ≤ 2<sup>−100</sup> for *Q*<sub>max</sub> = 2<sup>15</sup>, where kafes-hachi's
levels ask ε<sub>int</sub> ≤ 2<sup>−λ</sup> alone, the case *Q*<sub>max</sub> = 0. The presets
have ε<sub>int</sub> of 2<sup>−115.08</sup> to 2<sup>−116.62</sup>, so the budget cannot grow
much: with \|*E*\| ≈ 2<sup>128</sup>, the ring switch of the root alone costs 2 ·
2048/2<sup>128</sup> = 2<sup>−116</sup> at 2<sup>22</sup> and 2<sup>24</sup>, whose roots have
*d*<sub>A</sub> = 2048, and 2<sup>−118</sup> at the others (*d*<sub>A</sub> = 512), and the
paper's ceiling (its Eq. (215)) bounds λ<sub>FS</sub> by log<sub>2</sub>\|*E*\| − log<sub>2</sub>*c*
− log<sub>2</sub>(*Q*<sub>max</sub> + 1) for any term *c*/\|*E*\|. A level of 128 bits, or one of 100
bits for many more queries, needs a larger field (*k* = 8 over this *q*, outside the paper's *k* ∈
{1, 2, 4}) and challenge families of more than 2<sup>128</sup> elements.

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
- **The successor witness** follows Eq. (76) without the scheduled zero alignment of App. L.2:
  the structured evaluation of the verifier's weights takes the carries of windows that start off
  the boundaries of their ring elements (App. B.1).
- **The verifier's weights** are evaluated from their structure (App. B and C): the multilinear
  extension of each fold's batched row at the point of its fused sum-check as a sum over the ring
  elements of the witness, and the binariness weight over the intervals of *I*<sub>bin</sub> from
  their ends. Both are the elements of *E* that the extensions of the tables give, which the
  tests compare, so the verdicts are those of version 0.1.0, which evaluated the tables
  (`tests/pinned.rs`).
- **The terminal** sends every inner image and every partial (no last-block variant, Eq. (131)),
  and its response in coefficients of a fixed width (no prefix code, App. L.2).
- **Nonces.** The prover tries up to *N*<sub>try</sub> nonces per fold and at the terminal for a
  response within its digits or bound, and the verifier refuses nonces outside the set. There is no
  proof of work.
- **Decoding.** Commitments and proofs decode only from their own encodings
  ([docs/encodings.md](https://github.com/etairi/kafes/blob/main/akita/docs/encodings.md)). The
  property tests check this on random and changed inputs: evidence, not a proof.

## What it does not guarantee

- **Any security level for other schedules.** See the first paragraph.
- **The level beyond 2<sup>15</sup> queries.** The Fiat-Shamir error grows linearly with the
  queries to the random oracle: at 2<sup>40</sup> queries it is about 2<sup>−75</sup> for the
  presets.
- **The quantum random oracle model**, which the paper leaves to future work (its Section 14).
- **Zero knowledge or hiding.** Commitments are deterministic, and the messages of an opening
  (the partial evaluations, the terminal's response) reveal information about the polynomial.
- **Constant time.** The prover's running time and memory accesses depend on the polynomial and on
  the witnesses, and the verifier's on the proof.

## Left for later

- A level of 128 bits, the default of the other kafes schemes, with the larger field and the
  heavier challenge families above, and a rule that sizes or checks schedules other than the
  presets. The presets' costs take the lesser of the estimator's GSA and LGSA shapes: LGSA is the
  lesser for every instance (by 0.29 bits for the root's **A** at 2<sup>20</sup>, by more
  elsewhere), and the compression map of 64 rows costs 779.51 bits under GSA against 162.35 to
  320.62 under LGSA. kafes-hachi's levels rate their instances under GSA alone, which this
  difference questions for its wide instances of small bounds.
- The rest of the paper: the quotient-free check, the exact ℓ<sub>2</sub> route, setup
  offloading, response chunking, batches of several claims and groups (with the scalar weights of
  Eq. (71) for Λ > 1) and the terminal's last-block variant.
