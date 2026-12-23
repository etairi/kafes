# kafes-simd: Security

Part of the documentation of kafes-simd, whose
[README](https://github.com/etairi/kafes/blob/main/simd/README.md) gives the overview. The crate
has not been audited.

## The only unsafe code of kafes

The other crates forbid `unsafe` code and call the kernels here through safe functions. Each
kernel is a function with `#[target_feature]` that runs only after the processor was found to
have its instructions (detected once per process with `is_x86_feature_detected!` or
`is_aarch64_feature_detected!`), and each `unsafe` block states its safety argument: the
instructions are present, and the loads and stores stay within the arrays passed in. The crate
denies `unsafe_op_in_unsafe_fn`, so every unsafe operation sits in such a block.

- **The Keccak kernels and `keep_below`** take arrays of states or a block and read and write only
  them.
- **`vectorize`** calls a computation of another crate (`Vectorize::run`) inside a function
  compiled for AVX2 with FMA or for AVX-512. The computation is safe code: the attribute changes
  the instructions it is compiled to, not what it does, and the function is called only where the
  processor has the instructions.
- **`vectorize_ifma`** does the same for AVX-512 with IFMA and gives the computation an `Ifma`
  token, whose methods run VPMADD52LUQ and VPMADD52HUQ on arrays of eight words. The token has no
  public constructor: only the dispatch makes one, after detecting the instructions, so its
  methods are safe to call wherever one exists, inlined into the dispatch's function or not.

## Same outputs

Every kernel returns exactly what the portable code returns, and the tests compare them for every
choice of kernels that the processor allows (not only the ones a process uses by default),
against the `keccak` and `shake` crates (`docs/testing.md`). A computation of `vectorize` returns
the same bits for every choice: integer operations are exact, and Rust's floating-point operations
are the IEEE operations, rounded alike by every instruction set and never reassociated, with
`f64::mul_add` fused on every target. The crates that use it compare the choices in their tests.
So proofs and transcripts do not depend on the processor. Setting the environment variable
`KAFES_SCALAR`, to any value, keeps the portable code everywhere.

CI's processors decide which kernels its native tests run. The job `kernels` also runs the tests
of the kernels under Intel's Software Development Emulator as a Sapphire Rapids, for the AVX-512
and IFMA paths, which GitHub's runners need not have, and its arm64 runners test the NEON
kernels.

## Side channels

- The Keccak kernels compute the permutation with bitwise operations and rotations in a fixed
  sequence, with no branch or memory address that depends on the state. This holds by
  construction of the source: nothing checks the compiled code.
- `keep_below` selects the words below a bound, so the number of words it keeps, and the
  addresses it stores them at, depend on the data. kafes uses it to expand public matrices only.
- `vectorize` and `vectorize_ifma` add no side channel of their own: the computations decide
  their branches and memory addresses, as their crates document.
- Which kernels run depends on the processor, not on the data.

## Reporting a vulnerability

See [SECURITY.md](https://github.com/etairi/kafes/blob/main/SECURITY.md): private vulnerability
reporting on GitHub.
