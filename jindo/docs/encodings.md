# kafes-jindo: Encodings

Part of the documentation of kafes-jindo, whose
[README](https://github.com/etairi/kafes/blob/main/jindo/README.md) gives the overview.

This file gives the byte formats of parameters, commitments and proofs, the transcript that
derives the challenges, the expansion of the public matrices and the streams of the prover's
randomness. The module documentation of `pcs` is the reference, and this file follows it. The
notation is the paper's: ℤ<sub>*p*</sub> with *p* = *b*<sup>*k*</sup> + 1, ring degree *d*, γ = *d*/*k*
slots, the shape *m*<sub>0</sub>, *m*<sub>1</sub>, *n*<sub>0</sub>, the ranks μ, κ, ν, and a batch
of *L*′ polynomials.

## Field elements and packed integers

A field element is its canonical value in [0, *p*) in little-endian bytes, `Zp::byte_len` of
them: ⌈log<sub>2</sub>(*p* + 1)/8⌉. A decoder refuses another length and a value of *p* or more.

The integer parts of commitments and proofs are packed by groups. A value *x* with |*x*| ≤ *B*,
for the range *B* of its group, is written as *x* + *B* ∈ [0, 2*B*] in *W* bits, the bit length of
2*B*, least significant bit first, the values one after the other, and the group's last byte is
padded with zero bits. A group of *n* values takes ⌈*nW*/8⌉ bytes. `Ranges` gives the range of
every group, from the parameters:

| group | range |
|---|---|
| **û** of a commitment and **û**<sub>*m*<sub>0</sub></sub> | the largest \|⌊*x*/*B*<sub>*u*</sub>⌉\| for \|*x*\| < *q*<sub>*o*</sub>/2 (`Ranges::u`) |
| the aggregated **t̂** | (*m*<sub>0</sub>*Lw* + 1) times the largest \|⌊*x*/*B*<sub>*t*</sub>⌉\| for \|*x*\| < *q*/2 (`Ranges::t_agg`) |
| **z** | (*m*<sub>1</sub> + 1)*k*(*b* − 1) times the range of an entry of the masked **F̂**<sup>\*</sup> (`Ranges::z`) |
| **f**<sup>\*</sup> | *n*<sub>0</sub>*w* times the range of an entry of the masked **F̂**<sup>\*</sup> (`Ranges::f`) |
| **r** | *n*<sub>0</sub>*w* times the range of an entry of the masked **R** (`Ranges::r`) |

Here *L* is the largest batch of the parameters, *w* the weight of the challenges, and the range
of an entry of the masked **F̂**<sup>\*</sup> (of **R**) is *m*<sub>0</sub>*Lwb* (*m*<sub>0</sub>*LwB*<sub>χ</sub>)
plus the largest mask coefficient that kafes-sampling's `WideGaussian` draws. Every range is
below 2<sup>125</sup>.

## Parameters

`Choices::to_bytes`: every value little-endian, in this order: *b*, *d*, *m*<sub>0</sub>,
*m*<sub>1</sub>, *n*<sub>0</sub>, μ, κ, ν in eight bytes each, the number of primes of *q* in eight
bytes and each prime in eight, the same for *q*<sub>*o*</sub>, then *B*<sub>χ</sub>, *w*, σ, the two
integers of ln *M* = *a*/*c* and *L* in eight bytes each, and last *k*, log<sub>2</sub>
*B*<sub>*t*</sub>, log<sub>2</sub> *B*<sub>*u*</sub> and the number of attempts in four bytes each.
`Choices::from_bytes` refuses any other length and lists of more than eight primes, and
`JindoParams::from_bytes` then checks every relation of `JindoParams::new`.

The parameter digest (`JindoParams::digest`) is the 32-byte state of a kafes-transcript
transcript with the domain `kafes-jindo/v1/params` after the message `choices`, those bytes.

## Commitment

`JindoPcs::commitment_to_bytes`: the version byte 1 (`VERSION`), then the *m*<sub>0</sub>κ*d*
coefficients of **û** in one group, sub-polynomial by sub-polynomial, ring element by ring
element, *X*<sup>0</sup> first. `JindoParams::commitment_bytes` gives the length. The prover's
opening has no encoding: the prover keeps it.

## Proof

`JindoPcs::proof_to_bytes`, for a batch of *L*′ polynomials:

1. the version byte 1, then *L*′ and the index of the accepted attempt in two bytes each,
   little-endian,
2. the field elements: the *L*′ values *y*<sub>*g*</sub>, the *L*′*m*<sub>0</sub> sub-evaluations
   Dcd(*ŷ*<sup>\*</sup><sub>ι,*i*</sub>) of γ elements each (polynomial ι, sub-polynomial *i*, at
   ι*m*<sub>0</sub> + *i*), and the γ elements of the mask's evaluation
   Dcd(*ŷ*<sup>\*</sup><sub>*m*<sub>0</sub></sub>),
3. five groups of packed integers: **û**<sub>*m*<sub>0</sub></sub> (κ ring elements), the aggregated
   **t̂** (μ*n*<sub>0</sub> ring elements, column *k* row *j* at *k*μ + *j*), **z** (*n*<sub>0</sub>),
   **f**<sup>\*</sup> (*m*<sub>1</sub> + 1) and **r** (ν + μ, **r**<sub>1</sub> first).

`JindoParams::proof_bytes(L′)` gives the length, which depends only on the parameters and the
batch. The decoder refuses any other version or length, a batch of 0 or above *L*, an attempt at
or above the maximum, a field element not below *p*, a packed value above its range and non-zero
padding. So every commitment and proof has exactly one encoding.

## Transcript

Proofs run on the framed transcript of kafes-transcript (SHAKE128, a 32-byte chaining state,
every field length-framed), with the domain `kafes-jindo/v1/eval`. Every label below starts with
`kafes-jindo/v1/`. A proof absorbs, in this order:

1. `context`: the caller's 32 bytes, which bind the proof to its place in the caller's protocol,
2. the statement: `params` (the parameter digest), `setup` (the 32-byte seed of the public
   matrices), `batch` (*L*′ in eight bytes, little-endian), `commitment` for each commitment (its
   canonical bytes, as above), `point` and `values` (field elements, one after the other),
3. `split/blinded`, the values *y*<sub>*g*</sub>, then the challenge *x*<sup>\*</sup> under
   `split/x-star`,
4. `split/sub-evaluations`, all of them in the order of the proof,
5. the attempt counter of Π<sub>Agg</sub> (kafes-transcript's `append_attempt`, eight bytes),
   `agg/mask-commitment` (the packed group **û**<sub>*m*<sub>0</sub></sub>) and
   `agg/mask-evaluation`, then the *L*′*m*<sub>0</sub> challenges α under `agg/alpha`,
6. `quad/t-hat` and `quad/z` (their packed groups), then the *n*<sub>0</sub> challenges **c** under
   `quad/c`.

The responses **f**<sup>\*</sup> and **r** come last and no challenge follows them. A rejected
attempt leaves nothing in the transcript: the prover forks the state after step 4 for each
attempt and keeps the accepted one.

**Coins.** Each challenge is a 32-byte seed that the transcript squeezes under its label
(`challenge_seed`), which keys kafes-sampling's `ShakePrg`. *x*<sup>\*</sup> is the field's
`random_nonzero`, 1 plus a uniform value below *p* − 1, on the stream of the domain
`kafes-jindo/v1/fs/x-star` and index 0. The challenges of 𝒞, ternary elements of *R* with exactly
*w* nonzero coefficients, uniform among them, are kafes-sampling's `l1ball::sample_sparse` on the
stream of the domain `kafes-jindo/v1/fs/challenges` and index 0, one after the other.

## Public matrices

**A** ∈ *R*<sub>*q*</sub><sup>μ×(*m*<sub>1</sub>+1)</sup>, **B**′ ∈ *R*<sub>*q*</sub><sup>μ×ν</sup>
(with **B** = [**B**′ | **I**<sub>μ</sub>]) and **D** ∈
*R*<sub>*q*<sub>*o*</sub></sub><sup>κ×μ*n*<sub>0</sub></sup> come from a 32-byte seed
(`JindoPcs::new`). For a matrix named `A`, `B'` or `D` and each prime *p*<sub>*l*</sub> of its
modulus, the residues of its entries modulo *p*<sub>*l*</sub> are kafes-sampling's
`matrix::expand_entries(seed, domain, 0, rows · cols, d, p_l)`, row by row, with the domain
`kafes-jindo/v1/pp/` followed by the name, a byte `/` and *p*<sub>*l*</sub> in eight bytes,
little-endian. The residues are the entries' evaluations, in the order of kafes-math's `NttPlan`,
which are uniform exactly when the coefficients are.

## Randomness of the prover

`JindoPcs::commit` and `JindoPcs::prove` draw a 32-byte key from the caller's cryptographic
random source, a `rand::CryptoRng` whose output must be secret
([docs/security.md](https://github.com/etairi/kafes/blob/main/jindo/docs/security.md)). The key
feeds `ShakePrg` streams, each named by a domain and an index:

| what | domain | index |
|---|---|---|
| the blinders of sub-polynomial *i*, uniform in ℤ<sub>*p*</sub> | `kafes-jindo/v1/commit/blinders` | *i* |
| the randomness **R**<sub>*i*</sub>, uniform on [−*B*<sub>χ</sub>, *B*<sub>χ</sub>] (`uniform::boxed`) | `kafes-jindo/v1/commit/randomness` | *i* |
| the key of attempt *a*: 32 bytes | `kafes-jindo/v1/prove/attempt/` followed by the transcript's state after the attempt counter | 0 |

The attempt's key feeds two more streams: mask element *e* (the entries of
**F̂**<sup>\*</sup><sub>*m*<sub>0</sub></sub> column by column, then those of
**R**<sub>*m*<sub>0</sub></sub>), *d* coefficients of `WideGaussian`, from the domain
`kafes-jindo/v1/prove/mask` and index *e*, and the coins of the rejection sampling from
`kafes-jindo/v1/prove/rej` and index 0. Binding the attempt's key to the transcript makes the masks
differ from one statement and attempt to the next even if the source repeats a key. The same key
and statement give the same proof, which only tests use, with ChaCha20 seeded by a known value.
