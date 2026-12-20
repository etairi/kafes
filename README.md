# kafes

Lattice-based polynomial commitment schemes in Rust. *Kafes* is Turkish for both cage and
lattice.

The repository holds one crate per scheme, published as `kafes-<scheme>`, on shared crates for
the arithmetic, the samplers and the Fiat-Shamir transcript.

| Crate | Contents |
|---|---|
| [`kafes-greyhound`](greyhound) | Greyhound (Nguyen and Seiler, CRYPTO 2024, ePrint 2024/1293): commitments to polynomials over Z_q, evaluation proofs reduced to LaBRADOR's principal relation, and the LaBRADOR proof of that relation by [jali](https://github.com/etairi/jali) |
| [`kafes-math`](math) | modulus-generic arithmetic: Z_q for a runtime prime, exact products in R_q = Z_q[X]/(X^d + 1), gadget decompositions, F_{q^k} in Hachi's subfield basis, R_q^H and the field-to-ring maps |
| [`kafes-sampling`](sampling) | a SHAKE128 PRG, exact uniform and short samplers, l1-ball challenges, matrices expanded from a seed, uniform rejection sampling and discrete Gaussians |
| [`kafes-transcript`](transcript) | a framed, domain-separated Fiat-Shamir transcript on SHAKE128 |
| [`kafes-simd`](simd) | the only `unsafe` code: vector kernels chosen at run time (several Keccak-f[1600] states at once with AVX2 and AVX-512), each returning what the portable code returns |

## Status

Research code, not audited. Greyhound and its LaBRADOR proofs run in variable time and are not
zero knowledge, as in the reference implementation. The few checks written without
secret-dependent branches (such as `kafes_sampling::rej`) are constant time on a best-effort
basis only, since Rust does not guarantee constant-time code generation. Interfaces and proof
formats may change before 1.0.

## Building

Rust 1.95 or later.

```sh
cargo test --workspace --release
cargo run --release -p kafes-greyhound --example greyhound -- 16
```

`cargo docs` builds the documentation with its formulas rendered by KaTeX. On x86-64 the
repository builds for the host's processor (`.cargo/config.toml`), and setting `KAFES_SCALAR`
keeps the portable code instead of the vector kernels.

## License

MIT ([LICENSE](LICENSE)). `kafes-greyhound` contains code ported from the C implementation of
LaBRADOR and Greyhound by their authors, which is licensed under the Apache License 2.0: see
[greyhound/NOTICE](greyhound/NOTICE).
