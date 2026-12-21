# kafes-simd: Testing

Part of the documentation of kafes-simd, whose
[README](https://github.com/etairi/kafes/blob/main/simd/README.md) gives the overview.

## What is tested

The unit tests (`src/tests.rs`) compare every kernel with the portable code:

* **Keccak-f[1600]**: one state, and 0 to 21 random states, under each choice of kernels, so that
  the groups of eight, of four and the rest all occur, against the `keccak` crate's permutation,
  which is checked in turn against the permutation of the zero state as XKCP lists it.
* **SHAKE128 in lockstep and in pieces** against the `shake` crate's readers, for messages of every
  length class around the rate and up to 40 blocks of output.
* **The kept words** of `keep_below` against the portable selection.

The tests run the kernels that the processor has, and the portable code.
`cargo test --release -p kafes-simd --lib timings -- --ignored --nocapture` prints the time of
each kernel.

## Running

```sh
cargo test -p kafes-simd
```

The tests include the README's examples, as doctests. The benchmarks are in `benches/` and their
numbers in `docs/performance.md`.
