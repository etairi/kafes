# kafes-simd

The only `unsafe` code of the [kafes](https://github.com/etairi/kafes) crates: vector kernels
chosen at run time, each returning what the portable code returns.

- Keccak-f[1600] on several states at once, with AVX2 and AVX-512 on x86-64, and SHAKE128 of
  several messages in lockstep (`Shake128Lanes`).
- The selection of the words of a SHAKE128 block that lie below a bound, with AVX-512F
  (`keep_below`), for the rejection sampling of uniform residues.

`kernels()` reports what the processor has. Setting the environment variable `KAFES_SCALAR`,
to any value, keeps the portable code. The tests compare every kernel with the portable code.

## License

MIT ([LICENSE](LICENSE)).
