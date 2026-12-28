# kafes-simd

[![crates.io](https://img.shields.io/crates/v/kafes-simd.svg)](https://crates.io/crates/kafes-simd)
[![docs.rs](https://docs.rs/kafes-simd/badge.svg)](https://docs.rs/kafes-simd)
[![CI](https://github.com/etairi/kafes/actions/workflows/ci.yml/badge.svg)](https://github.com/etairi/kafes/actions/workflows/ci.yml)
![MSRV 1.95](https://img.shields.io/badge/rustc-1.95+-blue.svg)
![MIT](https://img.shields.io/badge/license-MIT-blue.svg)

The only `unsafe` code of the [kafes](https://github.com/etairi/kafes) crates: vector kernels
chosen at run time, each returning what the portable code returns.

- Keccak-f[1600] on several states at once, with AVX2 and AVX-512 on x86-64 and NEON on
  AArch64 (with the SHA3 instructions on Apple's processors, and three states at a time, two with
  NEON and one in general-purpose registers, on the other cores that have them), and SHAKE128 of
  several messages in lockstep (`Shake128Lanes`).
- `half_products_acc`: sums of the products of the 27-bit halves of words, with NEON's widening
  multiplications on AArch64, for the sums of products of kafes-jindo's rings.
- The selection of the words of a SHAKE128 block that lie below a bound, with AVX-512F
  (`keep_below`), for the rejection sampling of uniform residues.
- `vectorize`: a computation of another crate compiled for AVX-512 or for AVX2 with FMA, the
  widest that the processor has, so that crates without `unsafe` code get vector instructions
  beyond their build's. kafes-math's transforms and the sumcheck of kafes-hachi run this way.
- `dot_u32x8`: sums of products of 32-bit words into eight 64-bit columns, with NEON's widening
  multiply-accumulates on AArch64, for kafes-akita's matrices at a point.
- `block_products`: sums of products of 32-bit words, lane by lane in blocks of eight, into 64-bit
  sums, in register tiles of rows by vectors with AVX-512F, AVX2 and NEON, for the products of
  kafes-math's matrices in its word form.

Part of [kafes](https://github.com/etairi/kafes), Rust implementations of lattice-based
polynomial commitment schemes. Not audited.

```toml
[dependencies]
kafes-simd = "0.2"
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

`kernels()` reports the kernels that the process uses: those that the processor has and that
gain there, detected once per process. Setting the environment variable `KAFES_SCALAR`, to any
value, keeps the portable code, which is also what runs on architectures other than x86-64 and
AArch64.

A crate without `unsafe` code vectorizes its loops through `vectorize`:

```rust
use kafes_simd::{Vectorize, vectorize};

// The loop is compiled once per instruction set: `run` and what it calls are inlined into it.
struct Scale<'a>(&'a mut [f64], f64);

impl Vectorize for Scale<'_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        for x in self.0.iter_mut() {
            *x = x.mul_add(self.1, 1.0);
        }
    }
}

let mut values = vec![2.0; 1000];
vectorize(Scale(&mut values, 3.0));
assert!(values.iter().all(|x| *x == 7.0));
```

Every choice gives the same result: the instructions decide only the speed.

## Security

A kernel runs only on a processor that has its instructions, and returns exactly what the
portable code returns, so proofs do not depend on the processor. The Keccak kernels have no branch
or memory address that depends on the state. `keep_below` keeps data-dependent words, and kafes
uses it for public matrices only.
[docs/security.md](https://github.com/etairi/kafes/blob/main/simd/docs/security.md) gives the
details.

## Performance

On one thread, the kernels permute eight Keccak-f[1600] states 5.3 times faster than the portable
code on a Xeon Sapphire Rapids and 4.9 times on an EPYC Genoa (AVX-512), 1.8 times on an EPYC
Milan (AVX2) and 2.3 times on a Neoverse V2 (NEON, two states a register), and SHAKE128 of eight
lanes gains 2.3 to 5.2 times. Since 0.2.3 the AVX2 kernel takes the same time in every process, 3.0
times faster than the portable code for four states on an idle EPYC 7B13, where before it took up
to 2.2 times as long in some processes as in others. On the Neoverse V2 the kernel of three
states, two with NEON and one in general-purpose registers, permutes a state 3.5 times faster than
the portable code (149 against 515 ns in the tests' timings). A process uses only the kernels that
gain on its processor: none on a Neoverse N1, and for one state only the AVX-512VL kernel. The
kernels of `block_products` take 0.29 to 0.72 of the portable loop's time for the products of a
commitment in kafes-math's word form: 0.29 on the Neoverse V2, 0.45 on the Sapphire Rapids, 0.72 on
the EPYC Milan. The loops that `vectorize` compiles gain in kafes-math and kafes-hachi, whose
performance notes give their numbers.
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
