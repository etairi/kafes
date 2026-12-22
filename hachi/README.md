# kafes-hachi

[![crates.io](https://img.shields.io/crates/v/kafes-hachi.svg)](https://crates.io/crates/kafes-hachi)
[![docs.rs](https://docs.rs/kafes-hachi/badge.svg)](https://docs.rs/kafes-hachi)
[![CI](https://github.com/etairi/kafes/actions/workflows/ci.yml/badge.svg)](https://github.com/etairi/kafes/actions/workflows/ci.yml)
![MSRV 1.95](https://img.shields.io/badge/rustc-1.95+-blue.svg)
![MIT](https://img.shields.io/badge/license-MIT-blue.svg)

The multilinear polynomial commitment scheme Hachi of Nguyen, O'Rourke and Zhang (Cryptology
ePrint Archive 2026/156) in Rust, on the modulus-generic arithmetic of the kafes crates. It
started from the authors' public prototype
([georgeorourke/hachi-pcs](https://github.com/georgeorourke/hachi-pcs)), which proves one
evaluation of a polynomial over ℤ<sub>*q*</sub> with one iteration, and was generalised and
completed.

The crate commits to multilinear polynomials and vectors over 𝔽<sub>*q*<sup>*K*</sup></sub> and
to multilinear polynomials over ℤ<sub>*q*</sub>, for any prime *q* ≡ 5 (mod 8) below
2<sup>63</sup>, and opens them at points of 𝔽<sub>*q*<sup>*K*</sup></sub> with the recursive
protocol of the paper, running the number of iterations that gives the smallest proof. Options
that are not in the paper: masks after Jindo, merged commitments of a polynomial and two
vectors, and a tail that proves the last table in place of sending it, with Greyhound from
[kafes-greyhound](https://crates.io/crates/kafes-greyhound) as one tail.

Part of [kafes](https://github.com/etairi/kafes), Rust implementations of lattice-based
polynomial commitment schemes. Not audited. **Test parameters only**: the crate has no secure
parameter sets yet.

```toml
[dependencies]
kafes-hachi = "0.1"
```

## Usage

```rust
use kafes_hachi::{HachiChoices, HachiPcs};
use kafes_math::Ext;

// Hachi over F_{q^4}, q = 2^32 - 99, at the insecure test choices with ring degree 16.
let q = 4_294_967_197u64;
let pcs = HachiPcs::<4>::new(q, HachiChoices::toy(16))?;

// A multilinear polynomial in 10 variables over F_{q^4}, by its 2^10 coefficients, and a point.
let coeffs: Vec<Ext<4>> = (0..1u64 << 10).map(|i| Ext([i, i * i, 7, 0])).collect();
let point: Vec<Ext<4>> = (0..10u64).map(|i| Ext([i + 2, 0, 1, 3])).collect();

let (com, state) = pcs.commit_multilinear_ext(&coeffs, &[1u8; 32])?; // a secret seed
let context = [0u8; 32]; // binds the proof to the caller's transcript
let (y, proof) = pcs.prove_multilinear_ext(&state, &point, &context, &[2u8; 32])?;
pcs.verify_multilinear_ext(&com, 10, &point, &y, &proof, &context)?;

// Commitments and proofs encode to 64-bit words, and decode only from their own encodings.
let com = pcs.commitment_from_words(&pcs.commitment_to_words(&com))?;
let proof = pcs.proof_from_words(&pcs.proof_to_words(&proof))?;
pcs.verify_multilinear_ext(&com, 10, &point, &y, &proof, &context)?;
# Ok::<(), Box<dyn std::error::Error>>(())
```

`HachiChoices` holds the parameters, from which prover and verifier derive the same layouts and
schedules. The prover's methods take a secret 32-byte seed, which only the masks use, and every
opening starts from a 32-byte context. `examples/hachi.rs` prints the times and the proof size
at any number of variables:

```sh
cargo run --release -p kafes-hachi --example hachi -- 16
```

## Deviations from the paper

The crate documentation states each deviation where it is made:

- The partial evaluations of Section 3.2 are bound to the committed polynomial by a
  ring-switching sumcheck. The paper checks them by two linear combinations, which do not bind
  them (Dao et al., Akita, Cryptology ePrint Archive 2026/1983, Appendix J.1).
- Every iteration commits its next witness as Section 3.1 commits a polynomial over the field,
  and reduces its claim exactly, in place of the partial evaluations of Section 4.5.
- The range check runs over the *b* balanced digits of the gadgets, where the paper's Eq. (23)
  runs over {−*b* + 1, …, *b* − 1}.
- The masks (`HachiChoices::hiding`, after Hwang, Lee, Seo and Song, Jindo, Cryptology ePrint
  Archive 2026/044, Section 2.4), the merged commitments and the tail are not in the paper. No
  proof of soundness or hiding covers the merged commitments.

## Security

`HachiChoices::toy` and `HachiChoices::toy_hiding` are test parameters, far below any security
level: matrices of height 1 and, with masks, an MLWE rank of 1 and λ = 40. Parameter sets at 128
and 100 bits are not implemented yet. Without masks, commitments and proofs are not hiding, and
the crate makes no claim of constant time.

## Testing

The tests check honest openings of every kind with and without iterations, masks and tails,
their rejection when a value, a point, a context or a word of the proof changes, the encodings
and their sizes, the schedules, and the kernels of the sumchecks against direct computations.
Outputs at fixed inputs are pinned by their SHA-256, as regression values. A Sage script
recomputes the equations of the masked commitment and opening on one instance of each kind.
[docs/testing.md](https://github.com/etairi/kafes/blob/main/hachi/docs/testing.md) lists what
is tested.

## Minimum Rust version

Rust 1.95 (`rust-version`), which CI tests next to the latest stable compiler.

## License

MIT ([LICENSE](https://github.com/etairi/kafes/blob/main/hachi/LICENSE)). The crate started from
the authors' public prototype, which states no license, and contains none of its code:
see [NOTICE](https://github.com/etairi/kafes/blob/main/hachi/NOTICE).
