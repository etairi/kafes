# kafes-simd: Testing

Part of the documentation of kafes-simd, whose
[README](https://github.com/etairi/kafes/blob/main/simd/README.md) gives the overview.

## What is tested

The unit tests (`src/tests.rs`) compare every kernel with the portable code:

* **Keccak-f[1600]**: one state, and 0 to 21 random states, under each choice of kernels, so that
  the groups of eight, of four, of two and the rest all occur, against the `keccak` crate's
  permutation, which is checked in turn against the permutation of the zero state as XKCP lists
  it.
* **SHAKE128 in lockstep and in pieces** against the `shake` crate's readers, for messages of every
  length class around the rate and up to 40 blocks of output.
* **The kept words** of `keep_below` against the portable selection.
* **`block_products`** under each choice of its kernels against the portable loop, and the
  portable loop against its definition in 128-bit integers: 0 to 5 rows by 0 to 9 vectors (every
  shape of the register tiles and their remainders), 1 to 3 coefficients, 0 to 17 blocks, strides
  with gaps, words over the whole range of `i32` (whose sums wrap, and must wrap alike) and below
  2<sup>28</sup>, sums that start from random values and no sum written past the last, and the
  refusal of blocks or sums out of bounds.
* **`vectorize`**: a computation with fused products, roundings and integer operations, which LLVM
  vectorizes, gives the same bits under every choice of instructions.
* **The IFMA products** of `Ifma` against their definitions (`madd52lo_portable`,
  `madd52hi_portable`), which are checked against 128-bit arithmetic, at the ends of the 52-bit
  range and on random words.

The tests run every kernel that the processor has, whether or not a process uses it by default
(on a Neoverse V2, the SHA3 kernel too), and the portable code. kafes-math and kafes-hachi test
the computations that they run through `vectorize` and `vectorize_ifma` against their portable
code.
`cargo test --release -p kafes-simd --lib timings -- --ignored --nocapture` prints the time of
each kernel.

## Running

```sh
cargo test -p kafes-simd
```

The tests include the README's examples, as doctests. The benchmarks are in `benches/` and their
numbers in `docs/performance.md`.
