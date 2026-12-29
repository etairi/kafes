# kafes-math

[![crates.io](https://img.shields.io/crates/v/kafes-math.svg)](https://crates.io/crates/kafes-math)
[![docs.rs](https://docs.rs/kafes-math/badge.svg)](https://docs.rs/kafes-math)
[![CI](https://github.com/etairi/kafes/actions/workflows/ci.yml/badge.svg)](https://github.com/etairi/kafes/actions/workflows/ci.yml)
![MSRV 1.95](https://img.shields.io/badge/rustc-1.95+-blue.svg)
![MIT](https://img.shields.io/badge/license-MIT-blue.svg)

Modulus-generic arithmetic for lattice-based proofs, the arithmetic of the
[kafes](https://github.com/etairi/kafes) crates.

- `zq`, `arith`, `montgomery`: ℤ<sub>*q*</sub> for a runtime prime *q* < 2<sup>63</sup>, and working
  representations (Montgomery's form and lazy reductions) for inner loops.
- `ring`, `rns`, `ntt`, `crt`, `fma`: *R*<sub>*q*</sub> = ℤ<sub>*q*</sub>\[*X*\]/(*X*<sup>*d*</sup> + 1) with exact products
  through a residue number system of NTT primes and a CRT straight to residues modulo *q*.
- `decompose`: balanced gadget decompositions.
- `fqk`, `subfield`: 𝔽<sub>*q*<sup>*k*</sup></sub> in the basis of Hachi (Nguyen, O'Rourke and Zhang, ePrint
  2026/156), the subfield *R*<sub>*q*</sub><sup>*H*</sup>, its trace and the maps between field and ring.
- `nodes`: range polynomials at the nodes of a sumcheck round, by finite differences.

Part of [kafes](https://github.com/etairi/kafes), Rust implementations of lattice-based
polynomial commitment schemes. Not audited.

```toml
[dependencies]
kafes-math = "0.1"
```

## Usage

```rust
use kafes_math::{Ext, Fqk, Ring, Subfield};

// R_q = Z_q[X]/(X^64 + 1) for the prime q = 2^32 - 99, with exact products.
let q = 4_294_967_197;
let ring = Ring::new(q, 64)?;
let a = ring.from_i64(&(0..64).map(|i| i - 32).collect::<Vec<i64>>())?;
let x5 = ring.monomial(5);
assert_eq!(ring.mul(&a, &x5)?, ring.mul_monomial(&a, 5)?);

// F_{q^4} in Hachi's basis, and its image in the subfield of R_q.
let field = Fqk::<4>::new(q)?;
let x = Ext([1, 2, 3, 4]);
assert_eq!(field.mul(&x, &field.inv(&x).unwrap()), field.one());
let subfield = Subfield::<4>::new(&ring)?;
assert_eq!(subfield.extract(&subfield.embed(&x))?, x);
# Ok::<(), kafes_math::Error>(())
```

## Security

Every operation is exact modulo *q*, which the tests check against schoolbook products and
against fixtures from Sage. Moduli are checked for primality by a deterministic test. None of the
arithmetic aims at constant time.
[docs/security.md](https://github.com/etairi/kafes/blob/main/math/docs/security.md) gives the
details.

## Performance

On one thread, an exact product in *R*<sub>*q*</sub> at *d* = 1024 takes 42 µs for a 32-bit *q* on
an AMD EPYC Genoa (AVX-512), 54 µs on an EPYC Milan (AVX2) and 51 µs on a Neoverse V2 (NEON), and a
product by a matrix kept in the transform domain takes 0.22 to 0.28 of the time of one that
transforms the matrix. For a matrix that multiplies many vectors of small coefficients in pieces,
the word form (`prepare_short_words`), whose products of 32-bit residues kafes-simd's
`block_products` adds in 64-bit integers, takes 0.57 to 0.62 of the doubles' time at a 32-bit
modulus. The transforms are compiled for AVX2 or AVX-512 at run time (`kafes_simd::vectorize`), so a
build for baseline x86-64, as a dependency is unless the final build asks for more, multiplies as
fast as one for the processor, where it was 7 to 26 times slower before version 0.1.2.
[docs/performance.md](https://github.com/etairi/kafes/blob/main/math/docs/performance.md) gives
every measurement and its method.

## Testing

Products are compared with the schoolbook product on worst-case and random operands up to
*d* = 4096, and the subfield maps with fixtures that `tools/gen_fixtures.py` computes in Sage.
[docs/testing.md](https://github.com/etairi/kafes/blob/main/math/docs/testing.md) lists what is
tested and where the known answers come from.

## Minimum Rust version

Rust 1.95 (`rust-version`), which CI tests next to the latest stable compiler.

## License

MIT ([LICENSE](https://github.com/etairi/kafes/blob/main/math/LICENSE)). The crate lists the works
it is ported from in its [NOTICE](https://github.com/etairi/kafes/blob/main/math/NOTICE).
