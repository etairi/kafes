# kafes-akita: Encodings

Part of the documentation of kafes-akita, whose
[README](https://github.com/etairi/kafes/blob/main/akita/README.md) gives the overview.

This file gives the formats of commitments and proofs, the transcript that derives the
challenges, and the expansion of the setup and of the fold challenges. The module documentation
of `encode`, `fs`, `setup` and `challenges` is the reference, and this file follows it. None of
these formats is the reference implementation's: the crate follows the paper with kafes' own
transcript and streams.

## Fields

An encoding is a sequence of fields packed least significant bit first into bytes, without
gaps, the last byte padded with zero bits. The schedule fixes every count and every width, so an
encoding has no header:

| field | bits |
|---|---|
| a residue of 𝔽<sub>*q*</sub>, in [0, *q*) | *L*<sub>*q*</sub> = 32, the bit length of *q* − 1 |
| an element of *E* = 𝔽<sub>*q*<sup>4</sup></sub>, its 4 coordinates in the ring-subfield basis | 4*L*<sub>*q*</sub> = 128 |
| a nonce, in [0, *N*<sub>try</sub>) | the bit length of *N*<sub>try</sub> − 1, none for *N*<sub>try</sub> = 1 |
| a coefficient *z* of the terminal's response, as *z* + β in [0, 2β] | the bit length of 2β |

The decoders refuse every input that the encoders do not produce: another length, a residue not
below *q*, a nonce not below *N*<sub>try</sub>, a response coefficient outside [−β, β] and nonzero
padding. So every commitment and every proof has exactly one encoding.

## Commitment

`Akita::commitment_to_bytes`: the residues of the payload, 4 bytes little-endian each, the bytes
that the transcript absorbs. The payload is the outer image **u**, *S*<sub>B</sub>*n*<sub>B</sub>*d*<sub>B</sub>
residues by slice, row of **B** and coefficient (the paper's Eq. (45) and App. L.1), or at a
compressed root the second image of its chain, 32 residues, so 128 bytes
(`Akita::commitment_bytes`). The prover's state has no encoding: the prover keeps it.

## Proof

`Akita::proof_to_bytes` writes, in the order of the transcript, for every fold *h*:

1. at a fold of the evaluation trace (*h* ≥ 2), the tensor reduction: its 4 column partials,
   then ℓ<sub>*h*</sub> − 2 rounds of 2 elements (the sum-check's standard format at degree 2),
   and nothing at a fold that packs by coefficients (*h* < 2), which opens its claim directly,
2. the opening payload: **v** = **Dê**, *n*<sub>D</sub>*d*<sub>D</sub> residues by row and
   coefficient, or at a compressed level the 32 residues of its chain,
3. the nonce of the fold challenges,
4. the successor's payload (as a commitment of the next level's shape), or at the last fold the
   terminal's inner state **t**<sub>*i*</sub> = **A**<sub>term</sub>**s**<sub>*i*</sub>,
   *B n*<sub>A</sub>*d*<sub>A</sub> residues by block, row and coefficient,
5. the range check: for each product stage *i*, its μ′ rounds of *a*<sub>*i*</sub> elements (the
   equality-factored format at degree *a*<sub>*i*</sub> + 1) and its child values, then the last
   stage's μ′ rounds of *a*<sub>*S*−1</sub> elements and *s*<sub>claim</sub>, with the arities
   (2), (4), (2, 4), (4, 4) and (2, 4, 4) for *b*<sup>⋆</sup> = 4, 8, 16, 32 and 64,
6. the fused sum-check: μ′ rounds of 3 elements,
7. *v*<sub>W</sub>, one element.

Then the terminal: its tensor reduction, its *B d*<sub>A</sub> partials, its nonce and the
*M d*<sub>A</sub> coefficients of its response. The length depends on the schedule only
(`Akita::proof_bytes`): for example 31,681 bytes for the two-level schedule of the tests, which a
test computes by hand.

## Transcript

Openings run on kafes-transcript's framed transcript (SHAKE128, a 32-byte chaining state, every
field length-framed), with the domain `kafes-akita/v1`. An opening absorbs, in this order:

1. `context`: the caller's 32 bytes, which bind the proof to its place in the caller's protocol,
2. `akita/setup` (the setup's seed), `akita/schedule` (the descriptor below), `akita/commitment`
   (the payload's residues), `akita/point` and `akita/value`,
3. for every fold: at a fold of the evaluation trace the tensor reduction
   (`akita/tensor/partials`, the challenge `akita/tensor/eta` of two elements, then its
   sum-check), nothing in its place at a fold that packs by coefficients, then
   `akita/fold/opening`, `akita/fold/nonce` (the nonce as 4 bytes little-endian), the fold
   challenges under `akita/fold/challenges` (of the subring's family at a packing fold),
   `akita/fold/next`, the challenges `akita/fold/alpha`, `akita/fold/tau0` and
   `akita/fold/tau1`, the range check (for each product stage its sum-check,
   `akita/range/children` and the challenge `akita/range/gamma`, then the last stage's sum-check
   and `akita/range/image`), at a compressed level the challenge `akita/fold/zeta-bin`, the
   challenge `akita/fold/gamma`, the fused sum-check and `akita/fold/value`,
4. the terminal: its tensor reduction, `akita/terminal/partials`, `akita/terminal/nonce`, the
   challenges under `akita/terminal/challenges`, and `akita/terminal/response` (the response's
   coefficients as residues).

Every sum-check absorbs `sumcheck/statement` (its rounds and degree as 64-bit words, a byte for
its format, and the claim), then per round `sumcheck/round` and the challenge
`sumcheck/challenge`. Residues are absorbed as 4 bytes little-endian and elements of *E* as their
4 coordinates.

**The schedule's descriptor** is the 64-bit little-endian words *q*, *k*, ℓ<sub>0</sub>, *b* and
the number of folds, then per fold *d*<sub>A</sub>, the opening method as two words (0 and 0 for
the evaluation trace, 1 and *d*<sub>car</sub> for packing), *n*<sub>A</sub>, *M*, *b*<sub>1</sub>,
*d*<sub>B</sub>, *n*<sub>B</sub>, *S*<sub>B</sub>, the family (its degree, *n*<sub>1</sub> and
*n*<sub>2</sub>), *b*<sub>*z*</sub>, δ<sub>*f*</sub>, *d*<sub>D</sub>, *n*<sub>D</sub>, the quotient
base, *b*<sup>⋆</sup>, *N*<sub>try</sub> and 1 for a compressed level (0 otherwise), then for the
terminal *d*<sub>A</sub>, *n*<sub>A</sub>, *M*, the family, β and *N*<sub>try</sub>.

**Field challenges.** A 32-byte seed squeezed under the challenge's label opens the stream of
kafes-sampling's `ShakePrg` on that seed, the domain `kafes-akita/v1/fs/field` and the index 0,
from which `uniform_mod_q` draws the 4 coordinates of each element in basis order (one 64-bit
word per try, masked to the bit length of *q* − 1, kept if below *q*).

**Fold challenges.** The transcript absorbs the family (its degree, *n*<sub>1</sub> and
*n*<sub>2</sub> as 64-bit words, then a zero byte, or a one byte and a filter's Γ, ν and ε) and
the number of coordinates under the label, and squeezes a seed under the same label. Coordinate
*u* reads the stream of `ShakePrg` on that seed, the domain `kafes-akita/v1/fold-challenge` and
the index *u*: a partial Fisher-Yates shuffle of the positions, then a sign per nonzero
coefficient, each an exact uniform integer (`uniform_below`), the first *n*<sub>1</sub>
positions of magnitude 1 and the next *n*<sub>2</sub> of magnitude 2. With a filter a coordinate
draws again until the filter accepts, at most 4096 times. No stream depends on another, so the
challenges do not depend on the number of threads.

## Setup

The setup is one vector *S* of uniform residues (the paper's Section 4.3), cut into pages of
4096 residues: page *p* comes from the stream of `ShakePrg` on the public 32-byte seed, the domain
`kafes-akita/v1/setup` and the index *p*, by `uniform_mod_q`, so any page can be derived alone and
a longer setup extends a shorter one. A matrix **M** ∈ *R*<sub>*q*,*d*</sub><sup>*n*×*m*</sup> reads
the first *nmd* entries of *S*, row-major, the *d* coefficients of each ring element consecutive:
**M**[*i*, *j*] = Σ<sub>*l*<*d*</sub> *S*<sub>(*im*+*j*)*d*+*l*</sub>*X*<sup>*l*</sup> (Eq. (35)).
Every matrix of every level, the compression maps among them, reads from index 0, so the views
overlap. The page size is the reference implementation's, its stream is not.

## Randomness of the prover

None. Commitments and proofs are functions of the schedule, the setup's seed, the polynomial, the
point and the context.
