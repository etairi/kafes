# kafes-simd: Security

Part of the documentation of kafes-simd, whose
[README](https://github.com/etairi/kafes/blob/main/simd/README.md) gives the overview. The crate
has not been audited.

## The only unsafe code of kafes

The other crates forbid `unsafe` code and call the kernels here through safe functions. Each
kernel is a function with `#[target_feature]` that runs only after the processor was found to
have its instructions (`kernels`, detected once per process with `is_x86_feature_detected!`),
and each `unsafe` block states its safety argument: the instructions are present, and the loads
and stores stay within the arrays passed in. The crate denies `unsafe_op_in_unsafe_fn`, so every
unsafe operation sits in such a block.

## Same outputs

Every kernel returns exactly what the portable code returns, and the tests compare them for every
choice of kernels on the processor that runs them, against the `keccak` and `shake` crates
(`docs/testing.md`). So proofs and transcripts do not depend on the processor. Setting the
environment variable `KAFES_SCALAR`, to any value, keeps the portable code everywhere.

CI's processors decide which kernels its tests run: a runner without AVX-512 tests only the AVX2
and portable paths.

## Side channels

- The Keccak kernels compute the permutation with bitwise operations and rotations in a fixed
  sequence, with no branch or memory address that depends on the state. This holds by
  construction of the source: nothing checks the compiled code.
- `keep_below` selects the words below a bound, so the number of words it keeps, and the
  addresses it stores them at, depend on the data. kafes uses it to expand public matrices only.
- Which kernels run depends on the processor, not on the data.

## Reporting a vulnerability

See [SECURITY.md](https://github.com/etairi/kafes/blob/main/SECURITY.md): private vulnerability
reporting on GitHub.
