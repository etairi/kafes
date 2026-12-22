# kafes-greyhound: Encodings

Part of the documentation of kafes-greyhound, whose
[README](https://github.com/etairi/kafes/blob/main/greyhound/README.md) gives the overview.

This file gives the byte formats of the parameters, commitments and proofs, the transcript that
derives the challenges, and the expansion of the public matrices: everything another
implementation needs to produce and check the same bytes. Integers are little-endian throughout,
and *L* = ⌈log<sub>2</sub> *q*⌉ is the bit length of *q* − 1 (`Params::residue_bits`).

## Residues

A sequence of residues, each in [0, *q*), is packed *L* bits each, least significant bit first,
without gaps, and the last byte is zero-padded: ⌈*cL*/8⌉ bytes for *c* residues
(`encode::pack`, `encode::packed_len`). The decoder (`encode::unpack`) refuses a wrong length, a
residue of *q* or more and a nonzero padding bit, so every sequence has exactly one encoding.

## Parameters

`Params::to_bytes` writes 80 bytes: ten `LE64` fields in this order

| field | meaning |
|---|---|
| *q* | the modulus, a prime ≡ 5 (mod 8), 2<sup>16</sup> < *q* < 2<sup>62</sup> |
| ℓ | ring elements of the polynomial (`len`), whose degree is below 64ℓ |
| *m* | ring elements per column |
| *n* | columns |
| *f* | digits of the polynomial |
| *b* | log<sub>2</sub> of their base |
| *f*<sub>*u*</sub> | digits of the inner commitments, of the evaluations *w*<sub>*i*</sub> and (with two) of *z* |
| *b*<sub>*u*</sub> | log<sub>2</sub> of their base |
| κ | the rank of the inner commitments |
| κ<sub>1</sub> | the rank of the outer commitments |

`Params::from_bytes` takes exactly 80 bytes, refuses fields that do not fit their type (*b* and
*b*<sub>*u*</sub> are `u32`, the others but *q* `usize`), then checks `Params::validate`: *q* as
above, ℓ, *m* and *n* at least 1, *mn* ≥ ℓ, 1 ≤ *f*, *f*<sub>*u*</sub> ≤ 16, 1 ≤ *b*,
*b*<sub>*u*</sub> ≤ 62, (*f* − 1)*b* ≤ 62 and (*f*<sub>*u*</sub> − 1)*b*<sub>*u*</sub> ≤ 62, ranks from 1
to 64, and at most 2<sup>32</sup> ring elements in any vector. Primality is checked when the public parameters are built
(`PublicParams::with_params`). The parameters travel with no proof: the verifier derives them
(`Params::derive`) or receives them, and they enter the transcript.

## Commitment

A commitment is *u*<sub>1</sub> ∈ *R*<sub>*q*</sub><sup>κ<sub>1</sub></sup>: its 64κ<sub>1</sub>
coefficients, ring element by ring element (coefficient *j* of element *i* at position 64*i* +
*j*), packed as residues, so ⌈64κ<sub>1</sub>*L*/8⌉ bytes (`Commitment::to_bytes`,
`Commitment::encoded_len`). At *q* = 2<sup>32</sup> − 99 and κ<sub>1</sub> = 7, 1792 bytes. The
prover's opening (`Opening`, the digits of the inner commitments) has no encoding: the prover
keeps it.

## Proof

`Proof::to_bytes` writes the front end's messages, then jali's LaBRADOR proof:

| part | bytes |
|---|---|
| *u*<sub>2</sub> ∈ *R*<sub>*q*</sub><sup>κ<sub>1</sub></sup>, packed as a commitment | ⌈64κ<sub>1</sub>*L*/8⌉ |
| β<sup>2</sup>, the squared norm of the witness and the bound of the reduced relation, `LE128` | 16 |
| the attempt number *a* of the challenges, below 64 (`params::ATTEMPTS`) | 1 |
| jali's proof (`jali::labrador::Proof::as_bytes`) | the rest |

`Proof::from_bytes` decodes the first three parts exactly (`FrontProof::from_bytes`, which
refuses an attempt number of 64 or more), requires at least one more byte, and hands the rest to
`jali::labrador::Proof::from_bytes`, which only bounds its length. jali's verifier parses it, and its format is jali's (`docs/labrador.md` in jali's
repository). The front part has one encoding per value. `tests/encodings.rs` and the fuzz target
`proof_mutation` change, cut and extend honest proofs and check that `verify` rejects every
result that differs from the honest bytes.

The reference counts as its "Proof size" *u*<sub>1</sub> and *u*<sub>2</sub> at *L* bits each
(`Params::reference_proof_bytes`), the same packing.

## Transcript

The Fiat–Shamir transcript is kafes-transcript's (SHAKE128, every field framed with its length:
see its documentation) with the domain `kafes-greyhound/v1`. Prover and verifier run, in order:

| operation | label | content |
|---|---|---|
| `append_message` | `params` | `Params::to_bytes` |
| `append_message` | `security` | `Security::to_bytes`, 35 bytes: λ as `LE32`, the slack and δ as the `LE64` of their `f64` bits, jali's least block size as `LE32`, and the challenge set's counts of ±1, ±2 and ±3 as one byte each followed by the `LE64` of the bits of *T* |
| `append_message` | `seed` | the 32-byte seed of the public matrices |
| `append_message` | `u1` | the commitment's encoding |
| `append_u64` | `x` | the point |
| `append_u64` | `y` | the value |
| `append_message` | `u2` | *u*<sub>2</sub> packed as above |
| `append_attempt` | | the attempt number *a* as `LE64`, an operation of its own |
| `challenge_seed` | `challenges` | the 32-byte seed of the challenges |
| `append_message` | `norm` | β<sup>2</sup> as `LE128` |

The prover starts at *a* = 0 and takes the next *a* while the witness's norm fails the ranks
(`docs/parameters.md`). The verifier reads *a* from the proof. jali's LaBRADOR then runs with the
context `kafes-greyhound/v1/labrador` followed by the transcript's 32-byte digest
(`Transcript::digest`), the 32-byte seed of its own matrices read from `ShakePrg(seed,
"kafes-greyhound/v1/labrador", 0)` (kafes-sampling's stream, see its documentation), and the
level's policy (`Security::labrador`: Module-SIS block size at least 439 at 128 bits and 346 at
100 bits).

**Deviation.** The reference hashes the low 32 bits of *x* and *y* only, and at `LOGQ` other than
32 a buffer whose length differs from what it writes. Here both are absorbed whole.

## Challenges

The level's challenge set (`ChallengeSet`) fixes the counts *w*<sub>1</sub>, *w*<sub>2</sub> and
*w*<sub>3</sub> of coefficients ±1, ±2 and ±3, *w* = *w*<sub>1</sub> + *w*<sub>2</sub> +
*w*<sub>3</sub>, and the bound *T*: 32, 8, 0 and *T* = 14 for `ChallengeSet::REFERENCE` (100 bits),
30, 11, 3 and *T* = 17.5 for `ChallengeSet::HEAVY` (128 bits). Challenge *i*, for *i* < *n*, reads
the stream `ShakePrg(s, "kafes-greyhound/v1/challenge", i)` for the challenge seed *s*, 168 bytes
at a time. One draw takes ⌈*w*/8⌉ bytes of signs (`LE`), then for *k* = 64 − *w*, …, 63 a byte
*v* mod 64, drawn again until *v* ≤ *k*, sets *c*<sub>*k*</sub> ← *c*<sub>*v*</sub> and
*c*<sub>*v*</sub> ← ±1 for *k* < 64 − *w*<sub>2</sub> − *w*<sub>3</sub>, ±2 for *k* < 64 −
*w*<sub>3</sub> and ±3 otherwise, negative when the next sign bit (from the least significant) is
1. The draw is the challenge if its operator norm max<sub>ζ</sub> |*c*(ζ)| over the 64 primitive
128th roots of unity is at most *T*. Otherwise the next draw continues the same stream. The
reference's set gives the challenges of version 0.1. The norm is computed in `f64` from a
table of correctly rounded cosines, in a fixed order and without fused operations, so that every
platform keeps the same challenges (`challenge::opnorm_sq`). The reference draws all challenges
from one stream and checks a different quantity (see `src/challenge.rs`).

## Public matrices

The matrices *A* (κ rows of *mf* entries), *B* (κ<sub>1</sub> rows of κ*f*<sub>*u*</sub>*n*) and *D*
(κ<sub>1</sub> rows of *f*<sub>*u*</sub>*n*) come from the 32-byte seed under the domains
`kafes-greyhound/v1/A`, `kafes-greyhound/v1/B` and `kafes-greyhound/v1/D`. A row is cut into
blocks of 256 entries, and block *j* of row *i* reads the stream `ShakePrg(seed, domain, i·⌈c/256⌉
+ j)` for rows of *c* entries. Each entry is 64 coefficients, in order, and each coefficient is the
first candidate below *q*: a candidate is the next ⌈*L*/8⌉ bytes of the stream, little-endian,
masked to *L* bits. The bytes are read in buffers of 1344 (eight SHAKE128 blocks), and a candidate
never straddles two buffers: bytes at the end of a buffer that cannot hold a whole candidate are
skipped. Only for 33 ≤ *L* ≤ 40 (five-byte candidates) does this skip anything, four bytes per
buffer.

**Deviation.** The reference reads all three matrices from one sequence of uniform ring elements
of a fixed seed, as structured matrices over an extension ring whose product keeps the first κ of
its components, *D* and the first block of *B* reading the same elements as *A*. Here the three
matrices are independent and uniform, the Module-SIS setting of the paper's binding argument
(see `docs/security.md`).

## The tail

The module `tail` works in words (`u64`), and the caller stores them as it likes.

**Commitment.** The residues of *u*<sub>1</sub>, *L* bits each, packed into words from the least
significant bit, the last word zero-padded: κ<sub>1</sub>*L* words
(`TailParams::commitment_words`).

**Proof.** In order, `TailParams::proof_words` words in all, a fixed number for given
parameters:

| part | words |
|---|---|
| for each claim, in the order of `TailParams::new`, its *u*<sub>2</sub> packed as a commitment | κ<sub>1</sub>*L* each |
| β<sup>2</sup>, low word first | 2 |
| the length in bytes of jali's proof in the low 48 bits, the attempt number *a* in the high 16 | 1 |
| jali's proof, eight bytes per word little-endian, the last zero-padded | ⌈length/8⌉ |
| zero words up to the reserve (`CAP_FACTOR` times jali's prediction plus `CAP_BYTES`) | the rest |

The verifier refuses a proof of another length, a residue of *q* or more, a nonzero padding bit,
*a* ≥ 64, a length of zero or beyond the reserve, and a nonzero byte or word after jali's bytes.

**Transcript.** The domain `kafes-greyhound/v1/tail`, then `context` (the caller's 32 bytes),
`params` (`LE64` of *q*, the digit bound, λ and the number of claims, then for each claim `LE64`
of *v*, μ = log<sub>2</sub> *m*, *f*<sub>*u*</sub>, *b*<sub>*u*</sub>, κ and κ<sub>1</sub>) and `seed`.
Then for each claim: `vars` (`append_u64`), `commitment`, `point` (the *K* coordinates of each
element of the point, in Hachi's basis of 𝔽<sub>*q*<sup>*K*</sup></sub>), `value` (its *K*
coordinates) and `u2`, each a sequence of words written as `LE64`. Parameters of degree 8
(`TailParams::with_degree`) absorb `degree` (`append_u64`, 8) right after `seed`, and those of a
degree up to 4 absorb nothing more. Then `attempt` (one byte,
*a*), the challenge seed `challenges` and `norm` (β<sup>2</sup> as `LE128`). Challenge *i* of
claim *c* reads `ShakePrg(s, "kafes-greyhound/v1/challenge", j)` for *j* = 2<sup>40</sup>*c* + *i*,
as above. jali runs with the context `kafes-greyhound/v1/tail` followed by the digest, the seed of
`ShakePrg(seed, "kafes-greyhound/v1/tail/labrador", 0)`, and the policy of block size
max(⌈λ/0.292⌉, 346).

**Matrices.** For tables of 2<sup>*v*</sup> digits, the domains
`kafes-greyhound/v1/tail/A/v`, `…/B/v` and `…/D/v`, with *v* in decimal, expanded as above.
*D* has 4*f*<sub>*u*</sub>*n* columns, or 8*f*<sub>*u*</sub>*n* for parameters of degree 8, of which a
proof over 𝔽<sub>*q*<sup>*K*</sup></sub> uses the first *Kf*<sub>*u*</sub>*n*.
