# kafes-simd

[![crates.io](https://img.shields.io/crates/v/kafes-simd.svg)](https://crates.io/crates/kafes-simd)
[![docs.rs](https://docs.rs/kafes-simd/badge.svg)](https://docs.rs/kafes-simd)
[![CI](https://github.com/etairi/kafes/actions/workflows/ci.yml/badge.svg)](https://github.com/etairi/kafes/actions/workflows/ci.yml)
![MSRV 1.95](https://img.shields.io/badge/rustc-1.95+-blue.svg)
![MIT](https://img.shields.io/badge/license-MIT-blue.svg)

The only `unsafe` code of the [kafes](https://github.com/etairi/kafes) crates: vector kernels
chosen at run time, each returning what the portable code returns.

- Keccak-f[1600] on several states at once, with AVX2 and AVX-512 on x86-64, and SHAKE128 of
  several messages in lockstep (`Shake128Lanes`).
- The selection of the words of a SHAKE128 block that lie below a bound, with AVX-512F
  (`keep_below`), for the rejection sampling of uniform residues.

Part of [kafes](https://github.com/etairi/kafes), Rust implementations of lattice-based
polynomial commitment schemes. Not audited.

```toml
[dependencies]
kafes-simd = "0.1"
```

## Usage

```rust
use kafes_simd::{Shake128, Shake128Lanes, kernels};

// SHAKE128 of one message.
let mut one = Shake128::default();
one.update(b"one");
let mut first = [0u8; Shake128Lanes::RATE];
one.finalize_xof().read(&mut first);

// SHAKE128 of four messages of the same length in lockstep: lane k reads the stream of message
// k, block by block.
let messages: [&[u8]; 4] = [b"one", b"two", b"six", b"ten"];
let mut lanes = Shake128Lanes::new(&messages);
let mut blocks = [[0u8; Shake128Lanes::RATE]; 4];
lanes.squeeze(&mut blocks);
assert_eq!(blocks[0], first);

println!("{:?}", kernels()); // the kernels of this processor
```

`kernels()` reports the kernels that the processor has, detected once per process. Setting the
environment variable `KAFES_SCALAR`, to any value, keeps the portable code, which is also what
runs on other architectures than x86-64.

## Security

A kernel runs only on a processor that has its instructions, and returns exactly what the
portable code returns, so proofs do not depend on the processor. The Keccak kernels have no branch
or memory address that depends on the state. `keep_below` keeps data-dependent words, and kafes
uses it for public matrices only.
[docs/security.md](https://github.com/etairi/kafes/blob/main/simd/docs/security.md) gives the
details.

## Performance

On one thread of an AMD EPYC Milan, which has AVX2 and not AVX-512, the AVX2 kernel permutes four
states in 660 ns, against 1.66 µs for the portable code one state after another, and SHAKE128 of
eight lanes takes 22.0 µs against 53.9 µs for 16 blocks each. For one state the portable code is
faster there, and kafes keeps it.
[docs/performance.md](https://github.com/etairi/kafes/blob/main/simd/docs/performance.md) gives
every measurement and its method.

## Testing

The tests compare every kernel, under every choice of kernels that the processor allows, with
the portable code, and the portable code with the `keccak` and `shake` crates.
[docs/testing.md](https://github.com/etairi/kafes/blob/main/simd/docs/testing.md) lists what is
tested.

## Minimum Rust version

Rust 1.95 (`rust-version`), which CI tests next to the latest stable compiler.

## License

MIT ([LICENSE](https://github.com/etairi/kafes/blob/main/simd/LICENSE)). The crate lists the works
it is ported from in its [NOTICE](https://github.com/etairi/kafes/blob/main/simd/NOTICE).
