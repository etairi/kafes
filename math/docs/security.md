# kafes-math: Security

Part of the documentation of kafes-math, whose
[README](https://github.com/etairi/kafes/blob/main/math/README.md) gives the overview. The crate
has not been audited.

## What is guaranteed

- **Exactness.** Every operation returns the exact result modulo *q*. The products in
  *R*<sub>*q*</sub> run through a residue number system of NTT primes and one CRT, with the
  number of primes chosen so that every sum of products lies in the range the CRT recovers
  (`rns`), and the transforms of `fma` compute exact residues in `f64` by the error analysis in
  their module documentation. That analysis needs IEEE 754 binary64 arithmetic with a correctly
  rounded fused multiply-add, which Rust's `f64::mul_add` specifies on every target, in hardware
  or in a library call. The tests compare the products with the schoolbook product at the edges of
  every range, and the subfield maps with fixtures from Sage (`docs/testing.md`).
- **Moduli.** `Zq::new` and everything built on it refuse a modulus that is even, below 3, of
  2<sup>63</sup> or more, or composite, by a deterministic Miller–Rabin test that no composite below
  2<sup>64</sup> passes. `Fqk` and `Subfield` also require *q* ≡ 5 (mod 8) (Hachi, Lemma 5).
- **Inputs.** Functions that take ring elements check their lengths and return an error rather
  than panic. Residues are expected below *q*, as the types document.

## Side channels

None of the arithmetic aims at constant time, and nothing here checks it: assume that its timing and
memory accesses depend on the values, and that the instructions of the transforms and the lanes
depend on the processor (`kafes_simd::vectorize`), which does not depend on the values. A prover
that runs this arithmetic on secrets, such as the digits of a committed polynomial, may leak them to
an attacker who can time it. kafes-greyhound documents the same for its prover.

## No unsafe code

The crate has `#![forbid(unsafe_code)]`. Its vector code comes from the compiler's vectorization
of safe loops, which `kafes_simd::vectorize` compiles for the processor's widest instructions,
chosen at run time (`fma::vector_instructions`), and from the safe methods of kafes-simd's `Ifma`
token for the IFMA lanes (`lanes::IfmaField`). The unsafe code of kafes is kafes-simd's.

## Reporting a vulnerability

See [SECURITY.md](https://github.com/etairi/kafes/blob/main/SECURITY.md): private vulnerability
reporting on GitHub.
