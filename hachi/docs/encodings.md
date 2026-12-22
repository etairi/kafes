# kafes-hachi: Encodings

Part of the documentation of kafes-hachi, whose
[README](https://github.com/etairi/kafes/blob/main/hachi/README.md) gives the overview.

This file gives the formats of commitments and proofs, the transcript that derives the
challenges, and the expansion of the public matrices. The module documentation of `pcs` is the
reference, and this file follows it. Words are 64-bit, and *L*<sub>*q*</sub> = ⌈log<sub>2</sub>
*q*⌉ is the bit length of *q* − 1.

## Fields of a word sequence

An encoding is a header of plain words, then fields packed least significant bit first into
words without gaps, the last word padded with zero bits:

| field | bits |
|---|---|
| a residue of ℤ<sub>*q*</sub>, in [0, *q*) | *L*<sub>*q*</sub> |
| an element of 𝔽<sub>*q*<sup>*K*</sup></sub>, its *K* coordinates in kafes-math's basis | *KL*<sub>*q*</sub> |
| a ring element of *R*<sub>*q*</sub>, its *d* coefficients, *X*<sup>0</sup> first | *dL*<sub>*q*</sub> |
| a digit of base *b*, as its index in the balanced digit set [−⌊*b*/2⌋, ⌈*b*/2⌉ − 1] | ⌈log<sub>2</sub> *b*⌉ |
| a word of a tail's commitment or proof | 64 |

The decoders refuse every input that the encoders do not produce: another version or length, a
residue not below *q*, a digit index outside the digit set, non-zero padding, and counts that
do not fit the parameters. So every commitment and proof has exactly one encoding.

## Commitment

`HachiPcs::commitment_to_words`: the word `VERSION` (8), then the *n*<sub>B</sub>*d*
coefficients of **u**, ring element by ring element, so 1 + ⌈*n*<sub>B</sub>*dL*<sub>*q*</sub>/64⌉
words (`HachiPcs::commitment_words`). The prover's state has no encoding: the prover keeps it.

## Proof

`HachiPcs::proof_to_words` writes a header of plain words:

| word | meaning |
|---|---|
| `VERSION` | 8 |
| *P* | partial evaluations: *K* − 1 for a multilinear polynomial over ℤ<sub>*q*</sub>, else 0 |
| *B* | rounds of the input's batching sumcheck: ℓ − κ for a multilinear polynomial over ℤ<sub>*q*</sub>, else 0 |
| *k* | iterations |
| *L*<sub>1</sub>, …, *L*<sub>*k*</sub> | the sumcheck rounds of each iteration, log<sub>2</sub> of its table |
| *N* | the final witness: ring elements without iterations, digits after them, tail proof words with a tail |
| *M* (with masks only) | bit 0: the proof carries *y*<sub>𝔪</sub>, bit 1: a merged opening |
| the tail's mode (with a tail only) | `TailMode::word` |

then the packed fields, in this order:

1. the *P* partial evaluations, the *B* batching rounds (two field elements each, the round
   polynomial at 0 and 2) and *f*′(**r**) if *B* > 0,
2. with masks, *y*<sub>𝔪</sub>, and for a merged opening the two vectors' masks' values,
3. *Y*, one ring element, and for a merged opening the vectors' two ring values,
4. per iteration: **v** (*n*<sub>D</sub> ring elements), the commitment **u**′ of the next
   witness (*n*<sub>B</sub> ring elements) or, for the last iteration with a tail, the tail's
   commitment words, the *L*<sub>*i*</sub> sumcheck rounds (*b* + 2 field elements for the range
   polynomial and 3 for the linear one, each at the points 0, 1, …), *y*′, and except after the
   last iteration *p*′, one ring element,
5. the final witness: without iterations the input's message as ring elements, after them the
   2<sup>*L*<sub>*k*</sub></sup> digits of the last table in its order, and with a tail the tail's
   proof words.

`HachiPcs::multilinear_proof_words`, `vector_proof_words`, `multilinear_ext_proof_words` and
`merged_proof_words` give the exact length, which depends only on the size of the object and the
parameters. The verifier checks the header's counts: *B* against ℓ − κ, the others against the
schedule that it derives itself.

## Transcript

Openings run on the framed transcript of kafes-transcript (SHAKE128, a 32-byte chaining state,
every field length-framed), with the domain `kafes-hachi/v1/eval`. Every label below starts with
`kafes-hachi/v1/`. An opening absorbs, in this order:

1. `context`: the caller's 32 bytes, which bind the proof to its place in the caller's protocol,
2. `statement`: the words `VERSION`, the kind of object, its size, *q*, *K*, *d*, *b*, ω,
   *n*<sub>A</sub>, *n*<sub>B</sub>, *n*<sub>D</sub>, the most iterations, the fixed number of
   iterations (or 2<sup>64</sup> − 1), the seed as four words, then, only if present, the masks'
   four words (ν, the height at level 0, λ, φ), the level (the word `LEVEL` in ASCII and λ), and
   the tail (the word `TAIL`, its mode, its largest table and the four words of its digest),
3. `commitment`, `point` and `value`,
4. the input's reduction: `input/partials`, then the batching sumcheck (the point `input/eta`, per
   round `input/h` and the challenge `input/round`, then `input/final`), and `input/ring-value`
   for *Y*, and with masks `input/mask-eval`, the coin *x*<sup>\*</sup> ≠ 0 as `input/mask-coin`, and
   `input/ring-value` for *Y*<sup>\*</sup>,
5. per iteration: `iter/v`, the challenges `iter/c`, `iter/u-next` (or `iter/tail-commitment`),
   the coins `iter/coins` (α, then τ<sub>0</sub> and τ<sub>1</sub>), per sumcheck round
   `sumcheck/h0`, `sumcheck/h_alpha` and the challenge `sumcheck/round`, then `iter/final` for
   *y*′ and `iter/next-target` for *p*′,
6. with a tail, the seed `tail/context`, the context of the tail's proof.

A merged opening also absorbs the vectors' lengths, weights and values and draws its coin λ ≠ 0,
under `merged/lengths`, `merged/weights`, `merged/values` and `merged/lambda`, at the places that
the module documentation of `pcs` ("Merged commitments") describes.

Messages are absorbed as little-endian words: ring elements and field elements by their residues.

**Coins.** A field element is drawn from a 32-byte seed that the transcript squeezes under its
label: the PRG of kafes-sampling (SHAKE128) on that seed, the domain `kafes-hachi/v1/fs/field`
and the index 0 gives *K* residues per element by exact uniform sampling modulo *q*. The fold's
challenges come the same way from the domain `kafes-hachi/v1/fs/challenges`, each exactly
uniform in the ℓ<sub>1</sub> ball of radius ω in ℤ<sup>*d*</sup> (`kafes_sampling::l1ball`).

## Public matrices

The matrix `kind` (**A**, **B**, **D**, and with masks **A**′) of iteration *i* has its own
32-byte seed, the output of the PRG on the choices' seed, the domain `kafes-hachi/v1/pp/` followed
by the kind, and the index *i*. Its entries come from that seed by
`kafes_sampling::matrix::expand` under the domain `kafes-hachi/v1/matrix`: entry (*r*, *c*) of a
matrix with `cols` columns from its own stream of index *r* · `cols` + *c*, as *d* uniform
residues. So the entries can be expanded in any order and in parallel.

## Randomness of the prover

Only masks draw randomness, from the prover's secret 32-byte seed: the commitment from the PRG
streams `kafes-hachi/v1/commit/r` and `kafes-hachi/v1/commit/mask`, the masked fold and its
rejection sampling from `kafes-hachi/v1/prove/mask` and `kafes-hachi/v1/prove/rej`. Without
masks every word is a function of the choices, the object, the point and the context.
