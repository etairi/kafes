# kafes-sampling: Security

Part of the documentation of kafes-sampling, whose
[README](https://github.com/etairi/kafes/blob/main/sampling/README.md) gives the overview. The
crate has not been audited.

## What is guaranteed

- **Distributions.** Every uniform sampler is exactly uniform on its set given a uniform source:
  rejection on whole words, with no modular reduction and no floating point. The challenges of
  the ℓ<sub>1</sub> ball are exactly uniform on the ball (`l1ball`). The discrete Gaussians are
  within statistical distance 2<sup>−186.5</sup> per sample of *D*<sub>ℤ,σ</sub> (`gauss`, computed
  in Sage against the exact distribution), and the rejection step `rej::rej` outputs what its lemma
  states (`rej`, with the tests that compare it with `rej::sim_rej`). The module documentation of
  each sampler gives its proof or its computation.
- **Reproducibility.** The bytes each sampler reads, and in which order, are part of its
  documentation, and `tests/fixtures/gen_kat.py` reimplements them in Python for the known
  answers.
- **The stream.** `ShakePrg` is SHAKE128 of the framed tag `KAFES-v1/prg`, seed, domain and index
  (every field with its length), so distinct (seed, domain, index) triples give distinct inputs.
  With a uniform secret seed the stream is pseudorandom under the standard heuristic that SHAKE128
  keyed this way is a pseudorandom function, with at most 128 bits of security.

## Side channels

Constant time is not a goal of this crate, with one exception, and the following is best effort
throughout: Rust does not guarantee constant-time code generation, and nothing here checks the
compiled code.

| function | secret-dependent branches or memory accesses |
|---|---|
| `rej::rej` | none intended: its checks run over every coordinate without early exit and branch once on the combined result, and on rejection or error the buffer of *z* is overwritten with zeros before it is freed |
| `uniform::uniform_below` and the samplers built on it (`uniform_mod_q`, `uniform_range_i64`, `boxed`, `short`, `rej::mask`) | the number of rejected words decides the running time, and it is independent of the values returned, but the arithmetic and the copies are not hardened |
| `gauss::gaussian`, `gauss::WideGaussian`, `gauss::bernoulli_exp` | yes: the count over the table, the repetitions and the sign make the time depend on the sample |
| `l1ball` | yes: big-integer arithmetic of variable time, meant for public challenges |
| `uniform::uniform_below_big` | yes: big-integer comparison, for public challenges |
| `matrix` | public seeds and public matrices, no secret |
| `ShakePrg` | none in the byte stream itself: SHAKE128 on `kafes-simd`'s Keccak |

So use the Gaussian samplers and the ℓ<sub>1</sub>-ball sampler only where an attacker cannot time
or observe them on secrets. Nothing in this crate wipes memory, except `rej::rej`'s buffer as
above: a `ShakePrg` keeps its state until it is dropped, and its `Debug` output hides it.

## Randomness

- Masks and commitment randomness must come from a cryptographic generator, such as a `ShakePrg`
  with a secret uniform seed. `rej::mask` enforces this with a `rand::CryptoRng` bound.
- A seeded sampler is deterministic: the same seed, domain and index give the same output, which
  is what reproducibility needs and what secrets must avoid (never reuse a secret seed with the
  same domain and index).
- A rejection loop that fails `uniform::MAX_TRIES` times in a row returns
  `Error::RejectionLimit`, which a uniform source triggers with probability below
  2<sup>−256</sup>: it signals a broken generator.

## Reporting a vulnerability

See [SECURITY.md](https://github.com/etairi/kafes/blob/main/SECURITY.md): private vulnerability
reporting on GitHub.
