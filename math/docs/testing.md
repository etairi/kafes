# kafes-math: Testing

Part of the documentation of kafes-math, whose
[README](https://github.com/etairi/kafes/blob/main/math/README.md) gives the overview.

## What is tested

* **ℤ<sub>*q*</sub>** (`tests/zq.rs`): the arithmetic against num-bigint, on boundary, unreduced and
  random operands, for small primes, the test moduli and the largest primes below 2<sup>63</sup>.
* **The NTT** (unit tests of `src/ntt/tests.rs`): every transform against a reference transform
  that reduces every product and recomputes every constant, and for small sizes against direct
  evaluation by Horner's rule, for all nine NTT primes and every size from 2 to 4096.
* ***R*<sub>*q*</sub>** (`tests/ring.rs`): the exact product against the schoolbook reference for the test
  moduli and *d* ∈ {2, 16, 256, 1024, 2048, 4096}, on worst-case and random operands, the
  schoolbook reference against num-bigint, and the other operations against their definitions.
* **Accumulated products** (`tests/rns.rs`): inner products and matrix-vector products with up to
  3 · `NADDS` + 5 terms against exact big-integer sums, on worst-case operands (the centered extremes)
  and random ones.
* **Decompositions** (`tests/decompose.rs`): δ and τ against brute force, **G**<sup>−1</sup> exhaustively
  for small moduli and at the window boundary of the test moduli, **J**<sup>−1</sup> at both ends of the
  representable window and one beyond, and the vector forms with their gadgets.
* **𝔽<sub>*q*<sup>*K*</sup></sub>** (`tests/fqk.rs`): the product against the product of the embeddings in *R*<sub>*q*</sub>,
  the field axioms, *x*<sup>*q*<sup>*K*</sup> − 1</sup> = 1, inverses and the Frobenius.
* **The subfield maps** (`tests/subfield.rs`): *R*<sub>*q*</sub><sup>*H*</sup>, Tr<sub>*H*</sub>, ψ, ψ<sup>−1</sup> and *E*
  against their definitions (Hachi, Lemma 5 and Theorem 2).
* **Agreement with Sage** (`tests/fixtures.rs`): the field, the trace, ψ, ψ<sup>−1</sup> and *E* against the
  fixtures that `tools/gen_fixtures.py` writes with the Sage reference `tools/subfield.py`, for
  *q* = 2<sup>32</sup> − 99, 2<sup>52</sup> − 395 and 2<sup>61</sup> − 259 and seven pairs (*d*, *K*).
* Unit tests of the word arithmetic, the CRT, the FMA transforms, the residue number system, the
  Montgomery forms and the range polynomials (`nodes`), each against a direct computation.
* **The vector instructions** (unit tests of `fma`): every transform, product and reduction under
  every choice of `kafes_simd::vectorize` that the processor has (the build's code, AVX2 with FMA,
  AVX-512) against the build's code, bit for bit, for every prime, every size from 2 to 4096 and
  every number of lanes, and the tables of the transforms against powers computed one by one.
* **The lanes** (unit tests of `lanes` and `nodes`): `LaneField` (doubles) and, where the processor
  has AVX-512 IFMA, `IfmaField` against the field, operation by operation and lane by lane, at the
  ends of the moduli they admit (from 2<sup>16</sup> to the largest below 2<sup>50</sup>, and the
  bound of *K* = 8), for *K* = 1, 2, 4, 8, the range polynomial in lanes of 4 and 8 against its
  definition in every number of blocks, and that `IfmaLanes` and each of its coordinates start on
  cache lines, in a `Vec` too.
* **Without the feature `parallel`** (`cargo test -p kafes-math --no-default-features`): the same
  tests on the calling thread.

The random tests use fixed seeds, so every run checks the same cases.

## Where the known answers come from

* `tests/fixtures/subfield_*.json` come from `tools/gen_fixtures.py`, which runs the Sage
  reference `tools/subfield.py`: `sage -python math/tools/gen_fixtures.py`.
* `tools/ntt_primes.sage` prints the NTT primes of `src/ntt.rs` and `src/fma.rs`:
  `sage math/tools/ntt_primes.sage`.

## Running

```sh
cargo test -p kafes-math
```

The tests include the README's examples, as doctests. The benchmarks are in `benches/` and their
numbers in `docs/performance.md`.
