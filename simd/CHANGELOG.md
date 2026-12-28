# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [0.2.4] - 2026-12-28

Every kernel returns the bits of the portable code, as before, and the API of 0.2.3 is unchanged but
for the additions below.

### Added

- `block_products` and `block_products_with`, with `BlockProducts`: sums of products of 32-bit
  words, lane by lane in blocks of eight words, into 64-bit sums that wrap modulo 2<sup>64</sup>,
  for rows of such blocks times vectors of them, coefficient by coefficient, with strides that
  place each row, vector and coefficient. The kernels keep two rows by four vectors of sums in
  registers with AVX-512F and AVX2 (the words sign-extended to 64 bits, then VPMULDQ) and two by
  two with NEON (SMLAL, SMLAL2), and the portable loop runs elsewhere or with `KAFES_SCALAR`.
  Every call checks first that the blocks it reads lie in its operands and that it has a sum for
  each row, vector and coefficient, and panics otherwise. kafes-math multiplies its matrices in
  the word form with them. On one core, for 8 rows by 16 vectors of 64 coefficients, 16 blocks
  each, the kernels took 0.29 to 0.72 of the portable loop's time on the five machines of
  `docs/performance.md`.
- `Kernels::blocks_avx512`, `Kernels::blocks_avx2` and `Kernels::blocks_neon`, the kernels of
  `block_products`, which `kernels()` chooses where the processor has their instructions.

## [0.2.3] - 2026-12-27

Every kernel returns the bits of the portable code, as before, and the API of 0.2.2 is unchanged.

### Fixed

- The AVX2 kernel of four Keccak-f[1600] states, which `keccak_f1600_many` and `Shake128Lanes` run
  on the x86-64 processors with AVX2 and without AVX-512, took up to 2.2 times as long in some
  processes as in others. Its 25 lanes do not fit the 16 registers of AVX2, and the compiler
  spilled them with unaligned 32-byte moves in a frame of the caller's alignment, 16 bytes, so
  their cost depended on where Linux placed the process's stack. An uninitialized `__m256i` whose
  address `black_box` keeps now makes the compiler align the frame to 32 bytes, and the spills
  with it. On an EPYC 7B13, four states took 438 to 441, 559 to 565 or 903 to 968 ns by the
  process in a build for baseline x86-64, and 443 to 446, 565 to 574 or 730 to 732 ns in one for
  x86-64-v3. They now take 438 to 446 and 444 to 451 ns in every process. In six processes of
  each, kafes-greyhound's setup at degree 2<sup>16</sup> and a 62-bit modulus, which expands its
  matrices with `Shake128Lanes`, took 10.47 to 14.80 ms before and 10.49 to 10.62 ms after
  (`docs/performance.md`).

## [0.2.2] - 2026-12-26

Every kernel returns the bits of the portable code, as before, and the API of 0.2.1 is unchanged.

### Added

- `dot_u32x8` and `dot_u32x8_with`: sums of the products of the low 32 bits of `u64` scalars and
  rows of eight `u32` words, in eight `u64` columns that wrap modulo 2<sup>64</sup>. On AArch64
  they run as NEON's widening multiply-accumulates by element (UMLAL, UMLAL2), two scalars at a
  time into two sets of accumulators, where the compiler keeps the portable loop scalar, and the
  portable loop runs elsewhere or with `KAFES_SCALAR`. kafes-akita evaluates the matrices of its
  setup at a point with them.
- `Kernels::dot_neon`, the NEON kernel of `dot_u32x8`, on every AArch64 processor.

## [0.2.1] - 2026-12-25

Every kernel returns the bits of the portable code, as before.

### Added

- Keccak-f[1600] on three states at once on AArch64 (`Kernels::x3_hybrid`): two with NEON and one
  in general-purpose registers, a round of each in turn, so that the vector and the integer
  pipelines work at once. On a Neoverse V2 it took 149 ns per state, against 224 ns with NEON
  alone, and `keccak_f1600_many` and `Shake128Lanes` take it on the cores that take NEON (those
  with the SHA3 instructions, other than Apple's), three states at a time, then two.
- `half_products_acc` and `half_products_acc_pairs`: the sums of the products of the 27-bit
  halves of words, with NEON's widening multiplications on AArch64, where the compiler leaves the
  loop scalar, and the portable loop elsewhere (`half_products_acc_portable`), the same sums.

## [0.2.0] - 2026-12-23

Every kernel returns the bits of the portable code, as before. `Kernels` is `#[non_exhaustive]`,
so this release breaks code that builds it field by field.

### Added

- `vectorize` and the trait `Vectorize`: a computation of another crate compiled for AVX-512 (F,
  VL, DQ, BW, CD) or for AVX2 with FMA, the widest that the processor has, chosen at run time,
  and `vectorize_with` and `vectorize_choices` to compare the choices in tests. Every choice
  returns the same bits.
- Keccak-f[1600] on two states at once on AArch64, with NEON alone and with the SHA3
  instructions (EOR3, RAX1, XAR, BCAX), used by `keccak_f1600_many` and `Shake128Lanes` where
  they gain: the SHA3 kernel on Apple's processors, NEON alone on the other cores that have
  SHA3, and the portable code on those without (a Neoverse N1 is faster with it).
- `vectorize_ifma`, the trait `VectorizeIfma` and the token `Ifma`: a computation compiled for
  AVX-512 with IFMA, given the token, whose methods run VPMADD52LUQ and VPMADD52HUQ on eight
  words (`U64x8`) and return what their definitions return (`madd52lo_portable`,
  `madd52hi_portable`). The token exists only where the processor has the instructions.
- `Kernels::vector_instructions`, the instructions of `vectorize` in this process.

### Changed

- **Breaking**: `Kernels` is `#[non_exhaustive]` and has the fields `vectorize_avx2`,
  `vectorize_avx512`, `x2_neon`, `x2_sha3` and `ifma`. A choice is formed from `Kernels::PORTABLE`
  or `kernels()` with its fields set.
- `kernels()` reports the kernels that the process uses, and the `*_with` functions run any
  kernel that the processor has, so that the tests compare them all.
- `keep_below` no longer takes its AVX-512 kernel by default: the portable code was faster on an
  Intel Sapphire Rapids and an AMD EPYC Genoa. `keep_below_with` runs it where the processor has
  AVX-512F, and the tests compare it.

## [0.1.1] - 2026-12-21

### Added

- `docs/security.md`: the safety argument of the kernels, their outputs and their side channels.
- Benchmarks (`benches/simd.rs`, criterion) and `docs/performance.md` with their numbers, the
  machine, the compiler and the commands.

### Changed

- The README gives its usage, then short sections on security, performance and testing that
  link to the full texts in `docs/`. Its examples are compiled and run as doctests.

## [0.1.0] - 2026-12-20

First release.

### Added

- Keccak-f[1600] on several states at once with AVX2 and AVX-512 on x86-64, and SHAKE128 of
  several messages in lockstep (`Shake128Lanes`), each returning what the portable code returns.
- `keep_below`: the words of a SHAKE128 block below a bound, with AVX-512F.
- `kernels()`, the kernels the processor has, and the environment variable `KAFES_SCALAR`, which
  keeps the portable code.
