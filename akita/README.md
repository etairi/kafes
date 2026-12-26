# kafes-akita

[![crates.io](https://img.shields.io/crates/v/kafes-akita.svg)](https://crates.io/crates/kafes-akita)
[![docs.rs](https://docs.rs/kafes-akita/badge.svg)](https://docs.rs/kafes-akita)
[![CI](https://github.com/etairi/kafes/actions/workflows/ci.yml/badge.svg)](https://github.com/etairi/kafes/actions/workflows/ci.yml)
![MSRV 1.95](https://img.shields.io/badge/rustc-1.95+-blue.svg)
![MIT](https://img.shields.io/badge/license-MIT-blue.svg)

The lattice-based multilinear polynomial commitment scheme Akita of Dao, Bodaghi, Khajehpour,
Vitto, Badakhshan, Georghiades, Liu, Zhang and Thaler (Cryptology ePrint Archive 2026/1983) in
Rust, on the kafes crates. It commits to multilinear polynomials over 𝔽<sub>*q*</sub> through
their evaluations on the Boolean hypercube and opens them at points of *E* =
𝔽<sub>*q*<sup>4</sup></sub>, for *q* = 2<sup>32</sup> − 99, the 32-bit profile of the paper's
evaluation: folds after Hachi's, with a range check by a product tree and one fused sum-check
each, run down to a terminal that reveals the last response. The folds of levels 0 and 1 open
their claims by direct coefficient packing, with challenges in a subring, and every later fold
and the terminal by the evaluation trace, the paper's analysed policy. Compressed levels shrink a
commitment to 128 bytes. The crate follows the paper with kafes' own Fiat-Shamir transcript and
SHAKE128 streams, and is not byte-compatible with the paper's reference implementation
([LayerZero-Labs/akita](https://github.com/LayerZero-Labs/akita)).

Part of [kafes](https://github.com/etairi/kafes), Rust implementations of lattice-based
polynomial commitment schemes. Not audited. **Four parameter sets at 100 bits**
(`Schedule::preset`), for polynomials of 2<sup>16</sup>, 2<sup>20</sup>, 2<sup>22</sup> and
2<sup>24</sup> evaluations, carry its security claim: their Module-SIS instances cost at least
2<sup>100</sup> under the Lattice Estimator's classical core-SVP model (the compression maps of
32 rows by direct calls of the estimator, which the costing script cannot make), and their
Fiat-Shamir error, the paper's Eq. (195), is at most 2<sup>−100</sup> for 2<sup>15</sup> queries
to the random oracle. No other schedule carries a claim, and there is no level of 128 bits yet
([docs/parameters.md](https://github.com/etairi/kafes/blob/main/akita/docs/parameters.md)).
Schedules outside the paper's analysed family are refused. Not implemented yet: the
quotient-free check, the exact ℓ<sub>2</sub> route, setup offloading, batches of several claims
and the terminal's last-block variant.
[docs/security.md](https://github.com/etairi/kafes/blob/main/akita/docs/security.md) states what
the paper proves, what the crate assumes and what it leaves for later.

```toml
[dependencies]
kafes-akita = "0.2"
```

## Usage

```rust
use kafes_akita::{Akita, Ext, MODULUS, Schedule, Security};

// The parameter set of 100 bits for polynomials of 2^16 evaluations.
let schedule = Schedule::preset(16, Security::bits100())?;
let akita = Akita::new(&schedule, &[0u8; 32])?; // the public seed of the matrices

let f: Vec<u64> = (0..1u64 << 16).map(|x| x * x % MODULUS).collect();
let point: Vec<Ext<4>> = (0..16u64).map(|j| Ext([j + 1, 2 * j, 3, j * j])).collect();
let value = akita.evaluate(&f, &point)?;
let (commitment, opening) = akita.commit(&f)?;
let context = [1u8; 32]; // binds the proof to the caller's transcript
let proof = akita.prove(&context, &commitment, &opening, &point, &value)?;
akita.verify(&context, &commitment, &point, &value, &proof)?;

// A commitment takes 128 bytes and this proof 71,987, and encodings decode only from themselves.
let bytes = akita.commitment_to_bytes(&commitment);
assert_eq!(bytes.len(), 128);
assert_eq!(akita.proof_bytes(), 71_987);
let commitment = akita.commitment_from_bytes(&bytes)?;
let proof = akita.proof_from_bytes(&akita.proof_to_bytes(&proof))?;
akita.verify(&context, &commitment, &point, &value, &proof)?;
# Ok::<(), Box<dyn std::error::Error>>(())
```

A `Schedule` holds the parameters of every fold and of the terminal, from which prover and
verifier derive the same geometry. The opening method of each fold is the one the paper's policy
fixes for its level: `OpeningMethod::Packing` at levels 0 and 1, `OpeningMethod::Trace` after
them. A caller may build other schedules, which carry no security claim:
`Schedule::check` refuses those that this version cannot run or that lie outside the paper's
analysed family, and its checks are structural, not a security level.
`Schedule::knowledge_error_bits` and `Schedule::fiat_shamir_bits` give the paper's knowledge error
of any schedule. Every opening starts from a 32-byte context.
[docs/encodings.md](https://github.com/etairi/kafes/blob/main/akita/docs/encodings.md) gives the
formats of commitments and proofs, the transcript and the expansion of the public matrices.

## Features

- `parallel` (on by default): Rayon's threads for the sum-check rounds, the multilinear tables,
  the commitments and the fold challenges. Without it everything runs on the calling thread, with
  the same results.

## Side channels

The crate makes no claim of constant time. The prover's running time and memory accesses depend
on the polynomial and on the witnesses, and the verifier's on the proof. Commitments are
deterministic and not hiding, and openings are not zero knowledge: the crate draws no masks, and
the messages of an opening, the partial evaluations among them, reveal information about the
polynomial. Do not let an attacker time or observe the prover of a polynomial that must stay
secret.
[docs/security.md](https://github.com/etairi/kafes/blob/main/akita/docs/security.md) gives the
details.

## Performance

On one thread of an AMD EPYC Milan (AVX2, no AVX-512) whose other cores ran other jobs, the means
of criterion's medians over three runs at the presets, alternated with runs of the paper's
reference implementation:

| *N* | proof | commit | prove | verify |
|---|---|---|---|---|
| 2<sup>16</sup> | 71,987 B | 2.534 ms | 324.0 ms | 3.926 ms |
| 2<sup>20</sup> | 75,300 B | 32.83 ms | 841.5 ms | 9.047 ms |
| 2<sup>22</sup> | 78,020 B | 168.9 ms | 2.297 s | 13.22 ms |
| 2<sup>24</sup> | 78,916 B | 671.5 ms | 4.342 s | 12.94 ms |

The presets of 2<sup>22</sup> and 2<sup>24</sup> take the reference's roots, four digits in a ring
of degree 2048 with a matrix of rank 1. The commitments multiply the setup's matrices in one
transform prime, each entry cut into two parts of 16 bits, from source blocks kept in the narrowest
words that hold them (bytes at the roots of 2<sup>22</sup> and 2<sup>24</sup>). The verifier
evaluates the public weights of every fold's relation from their structure (the paper's Appendices B
and C), and the prover's sum-checks compute their rounds from the structure of their tables. The
products in the rings are kafes-math's, the crate's hot loops run in vector kernels of kafes-simd,
AVX-512 or AVX2 where the processor has them, chosen at run time, and the build's code, with NEON,
on AArch64, where the matrices at a point run on kafes-simd's NEON dot products, and one thread runs
every loop where it is called. Against the paper's reference implementation, run the same way on
five machines, kafes-akita is faster at 50 of the 60 points (commit, prove and verify at four sizes
on each), against 31 for 0.2.0: it verifies faster everywhere but at 2<sup>22</sup> on the Neoverse
N1, proves faster everywhere but at 2<sup>24</sup> on the EPYC Milan and at 2<sup>22</sup> and
2<sup>24</sup> on the Neoverse cores, and commits faster on the x86-64 machines and at
2<sup>16</sup> and 2<sup>20</sup> on the Neoverse cores, while its commitments at 2<sup>22</sup> and
2<sup>24</sup> there take 1.18 to 1.37 times as long.
[docs/performance.md](https://github.com/etairi/kafes/blob/main/akita/docs/performance.md) has the
method, the machines, the comparison and where the time goes.

## Testing

Openings on schedules of one, two and three folds, packed by coefficients at levels 0 and 1
and by the evaluation trace after them, with compression after the root or not, verify, and are
rejected when a message, the value, the point, the context, the commitment, the setup or the
schedule changes. Cheating provers are caught where the paper's checks catch them: an
out-of-range digit by the range check, a wrong quotient by the relation, a false value by the
scalar row, partials moved to open a false value by the carrier row, a changed partial and a
challenge outside the subring by the relation, and compression digits that are not binary by
the binariness term alone. The field
is checked against the reference's quartic product, the paper's definition and its minimal
polynomial, the challenge sampler for exact uniformity, the operator-norm tables against the
reference's own, and the sum-check, the tensor reduction, the packing's partials and subring
identity, the range check and the witness's layout against direct computations. Property tests
check that encodings round-trip and decode only from themselves. The presets' Module-SIS
instances are compared with the costed ones, their errors and sizes with the documented ones,
and the smallest preset opens end to end.
[docs/testing.md](https://github.com/etairi/kafes/blob/main/akita/docs/testing.md) lists what
is tested.

## Minimum Rust version

Rust 1.95 (`rust-version`), which CI tests next to the latest stable compiler.

## License

MIT ([LICENSE](https://github.com/etairi/kafes/blob/main/akita/LICENSE)). The crate contains
code ported from the paper's reference implementation, which is licensed under Apache-2.0 or MIT
and used here under the MIT License, and test data from jolt-field:
see [NOTICE](https://github.com/etairi/kafes/blob/main/akita/NOTICE).
