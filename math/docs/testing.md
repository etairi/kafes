# kafes-math: Testing

Part of the documentation of kafes-math, whose
[README](https://github.com/etairi/kafes/blob/main/math/README.md) gives the overview.

## What is tested

* **Z_q** (`tests/zq.rs`): the arithmetic against num-bigint, on boundary, unreduced and random
  operands, for small primes, the test moduli and the largest primes below 2^63.
* **The NTT** (unit tests of `src/ntt/tests.rs`): every transform against a reference transform
  that reduces every product and recomputes every constant, and for small sizes against direct
  evaluation by Horner's rule, for all nine NTT primes and every size from 2 to 4096.
* **R_q** (`tests/ring.rs`): the exact product against the schoolbook reference for the test
  moduli and d ∈ {2, 16, 256, 1024, 2048, 4096}, on worst-case and random operands, the
  schoolbook reference against num-bigint, and the other operations against their definitions.
* **Accumulated products** (`tests/rns.rs`): inner products and matrix-vector products with up to
  3·NADDS + 5 terms against exact big-integer sums, on worst-case operands (the centered extremes)
  and random ones.
* **Decompositions** (`tests/decompose.rs`): δ and τ against brute force, G⁻¹ exhaustively for
  small moduli and at the window boundary of the test moduli, J⁻¹ at both ends of the
  representable window and one beyond, and the vector forms with their gadgets.
* **F_{q^K}** (`tests/fqk.rs`): the product against the product of the embeddings in R_q, the
  field axioms, x^(q^K − 1) = 1, inverses and the Frobenius.
* **The subfield maps** (`tests/subfield.rs`): R_q^H, Tr_H, ψ, ψ⁻¹ and E against their
  definitions (Hachi, Lemma 5 and Theorem 2).
* **Agreement with Sage** (`tests/fixtures.rs`): the field, the trace, ψ, ψ⁻¹ and E against the
  fixtures that `tools/gen_fixtures.py` writes with the Sage reference `tools/subfield.py`, for
  q = 2^32 − 99, 2^52 − 395 and 2^61 − 259 and seven pairs (d, K).
* Unit tests of the word arithmetic, the CRT, the FMA transforms, the residue number system, the
  Montgomery forms and the range polynomials (`nodes`), each against a direct computation.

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
