# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [0.1.7] - 2026-12-29

Products, transforms and every value are those of 0.1.6, bit for bit, and the API of 0.1.6 is
unchanged.

### Fixed

- The word form's last step, which brings the sums back modulo *q* by the inverse transforms and the
  CRT, ran in the code of the build instead of the vector instructions chosen at run time. A build
  for baseline x86-64 took a library call there for each fused multiply-add: on one core of an EPYC
  Genoa, the products of an 8 × 256 matrix by 16 vectors of digits of at most 2<sup>7</sup> in
  pieces took 3.63 ms in it at *q* = 2<sup>32</sup> − 99, against 1.71 ms built for x86-64-v3. Now
  they take 1.73 ms and 1.72 ms.
- The products of prepared matrices kept the lanes of a block of vectors and the buffer that its
  transforms work in as two allocations of 4 KiB, and copied the first into the second for each
  prime. glibc's allocator places such allocations 4112 bytes apart, so that the copy's stores ran
  16 bytes ahead of its loads modulo 4 KiB, the pattern of 4K aliasing. Both now come from one
  allocation, 2 KiB apart. On an EPYC Milan with glibc 2.36, kafes-greyhound's commitments at degree
  2<sup>16</sup> in the word form took 1.29 to 1.38 times as long before, in the processes where no
  earlier allocation had moved the two apart.

### Changed

- `prepare_short_words` gives the word form also where the widest kernel of kafes-simd's
  `block_products` is AVX2, for every norm whose sums its primes hold. Version 0.1.6 kept the
  doubles there for norms that take more word primes than primes of doubles, since its time varied
  with the placement of those buffers. On one core of an EPYC Milan the products above at *q* =
  2<sup>62</sup> − 171 take 0.92 of version 0.1.6's time, and kafes-greyhound's commitments at 128
  bits took 0.78 to 0.86 of their time with doubles from degree 2<sup>16</sup> on, and 1.20 times at
  2<sup>12</sup>.

## [0.1.6] - 2026-12-28

Products, transforms and every value are those of 0.1.5, bit for bit, and the API of 0.1.5 is
unchanged but for the additions below. It needs kafes-simd 0.2.4.

### Added

- `rns::Plan::prepare_short_words` and `Ring::prepare_short_words`: `prepare_short` in a word form,
  for a matrix that multiplies many vectors of small coefficients in pieces
  (`mat_vec_prepared_pieces_many_with`). Each entry of the matrix is transformed modulo the word
  primes that the vectors' norm needs, and its residues are kept centered in 32-bit words, eight
  entries side by side. A vector's pieces are transformed the same way as they arrive, and
  kafes-simd's `block_products` multiplies and adds the words in 64-bit integers. A sum takes the
  products of at most 112 blocks between two folds, each fold leaving a congruent residue below
  2<sup>28.17</sup>, and is brought back by the CRT of the word primes once per span of products
  that they hold. Every step is exact, so the products are those of `prepare_short`. The matrix
  stays that of `prepare_short` for norms from the smallest word prime on, and where the doubles
  multiply as fast: on a processor whose widest kernel of `block_products` is AVX2, for norms that
  take more word primes than primes of doubles. On one core, the products of an 8 × 256 matrix by
  16 vectors of digits of at most 2<sup>7</sup>, in pieces of 128 entries, took 0.61 to 0.64 of the
  doubles' time at *q* = 2<sup>32</sup> − 99 on the five machines of `docs/performance.md`, and
  0.82 to 0.89 at 2<sup>62</sup> − 171 on the four machines with the AVX-512F or NEON kernels (the
  EPYC Milan keeps the doubles there).
- `fma::WORD_PRIMES`: the six largest primes below 2<sup>29</sup> with *p* ≡ 1 (mod
  2<sup>13</sup>), each with a primitive 2<sup>13</sup>-th root of unity, from
  `tools/ntt_primes.sage` (SageMath 10.9). Their product exceeds 2<sup>173.99</sup>.

### Changed

- `Plan::mat_vec_prepared_pieces` and `Plan::mat_vec_prepared_pieces_many_with` keep each sum across
  pieces and bring it back modulo *q* when the products since would pass the span of the matrix's
  primes, the most products whose sum their CRT recovers, in place of once per piece of at most
  `NADDS` (128) entries. The products are the same. With this change alone, kafes-greyhound's
  commitments, which go through these products, took 0.81 to 0.91 of their time on one core of a
  Xeon Sapphire Rapids.

## [0.1.5] - 2026-12-27

Products, transforms and every value are those of 0.1.4, bit for bit, and the API of 0.1.4 is
unchanged.

### Fixed

- The crate builds for 32-bit targets. `Arith::wide_capacity` of `Fqk`, 2<sup>32</sup> products,
  overflowed a 32-bit `usize`, so a build for `i686-unknown-linux-gnu` failed with "this
  arithmetic operation will overflow" (`cargo check` does not report it, a build does). It is
  2<sup>32</sup> − 1 where `usize` has 32 bits, and 2<sup>32</sup> elsewhere as before. CI now
  builds the crates for i686, kafes-hachi aside for now, and runs the tests of kafes-simd,
  kafes-transcript, kafes-sampling and kafes-math there.

## [0.1.4] - 2026-12-26

Products, transforms and every value are those of 0.1.3, bit for bit, and the API of 0.1.3 is
unchanged. It needs kafes-simd 0.2.2.

### Added

- `rns::Split`, `rns::Plan::prepare_split` and `rns::Plan::mat_vec_split_with`: products of a
  matrix by vectors of small coefficients in one transform prime, where `Plan::prepare_short`
  takes two or three. Each entry of the matrix, centered, is cut into *a*<sub>1</sub>
  2<sup>*s*</sup> + *a*<sub>0</sub> with both parts near √(*q*/2), and each part is transformed
  modulo the first prime of `FMA_PRIMES`: a sum of products by a part is then below half that
  prime, so its residue is the integer itself, and each row is recombined as 2<sup>*s*</sup>
  *S*<sub>1</sub> + *S*<sub>0</sub> modulo *q*, without a CRT. A vector's entries are transformed
  once, for one prime, four at a time, and the products of each batch by both parts are summed
  lane by lane right after its transform, so that no transform is held per entry. The vector is
  given by its centered coefficients in any signed integer type (`i8` to `i64`). The products are
  those of `Plan::mat_vec_short`, exactly: `prepare_split` takes the longest sums that the prime
  holds for the norm, and refuses a norm for which it holds no sum of four entries.

## [0.1.3] - 2026-12-25

Products, transforms and every value are those of 0.1.2, bit for bit, and the API of 0.1.2 is
unchanged.

### Added

- `par::loops` and, with the feature `parallel`, `par::dispatch`: loops that run by Rayon's
  parallel iterators when Rayon's pool of the calling thread has several threads, and as the
  sequential loop on the calling thread when it has one (`RAYON_NUM_THREADS=1`, or a pool of one
  thread). On one thread Rayon handed every loop to its pool's thread and split it into jobs, and
  the pool's thread allocated from its own arena. A loop is described by `par::dispatch` (the
  trait `Source` and the type `Par`, with the methods of Rayon's parallel iterators that the kafes
  crates use) and run by its last method. `par::loops` gives its traits, and without the feature
  the stand-ins of `par::prelude`. The kafes crates take their loops from `par::loops`, so all of
  them run this way, with the same results. `par::prelude` is still Rayon's prelude with the
  feature.
- `rns::Scratch`, `rns::Plan::mat_vec_prepared_pieces_many_with` and
  `Ring::mat_vec_prepared_pieces_many_with`: the products of `mat_vec_prepared_pieces_many` with
  buffers that a caller keeps from one call to the next, so that many calls allocate the
  transforms once (16 MiB for four vectors of 128 entries of degree 2048 in two primes, which each
  call of a commitment allocated and faulted in anew).

### Changed

- `par::join` with the feature `parallel` runs its two closures in turn on the calling thread when
  Rayon's pool of that thread has one thread, and by `rayon::join` as before otherwise.

## [0.1.2] - 2026-12-23

Products, transforms and every value are those of 0.1.1, bit for bit. It needs kafes-simd 0.2.

### Added

- `lanes`: several elements of 𝔽<sub>*q*<sup>*k*</sup></sub> side by side, behind the trait
  `LaneArith`: in doubles (`Lanes`, `LaneField`, `Doubles`, `width`) for *q* < 2<sup>50</sup>, whose
  loops `kafes_simd::vectorize` compiles for the processor's widest instructions, with the exact
  arithmetic of the transforms, and in eight 64-bit words in Montgomery's form with AVX-512 IFMA
  (`IfmaField`, and `IfmaLanes`, aligned to cache lines) for *q* below about 2<sup>49</sup>.
  `RangeNodes::values_lanes`, with `lane_constants`, `LaneConstants` and `LaneScratch`, evaluates a
  range polynomial at the nodes of several pairs at once with either.
- `par`: the parallel iterators of the kafes crates, Rayon's with the feature `parallel` and
  sequential stand-ins without it.
- The feature `parallel`, on by default: Rayon's threads. Without it every loop runs on the
  calling thread, with the same results.
- `fma::build_instructions`, the vector instructions of the build.

### Changed

- The transforms, products and reductions of `fma` and `rns` run through `kafes_simd::vectorize`:
  compiled for AVX-512, or AVX2 with FMA, when the processor has them, chosen at run time, with the
  lifts, layouts and CRT around them. A build for baseline x86-64, as crates.io's, then multiplies
  as fast as one with `-C target-cpu=native`, where it was 7 to 26 times slower (an EPYC Milan, one
  thread). `fma::vector_instructions` reports the instructions in use.
- A ring of a modulus and degree shares one multiplication plan with the other rings of the same
  modulus and degree, made once per process (the most recent 32 are kept), and the plans' tables
  come from products in place of a power per entry: making a ring, as a parameter rule does for
  every candidate, is many times faster.
- `pow_mod` reduces through the precomputed reciprocal in place of a 128-bit division.

## [0.1.1] - 2026-12-21

### Added

- `docs/security.md`: exactness, the checks of moduli and inputs, and side channels.
- Benchmarks (`benches/math.rs`, criterion) and `docs/performance.md` with their numbers, the
  machine, the compiler and the commands.

### Changed

- The README and `docs/testing.md` write their formulas with Unicode letters and HTML subscripts
  and superscripts, which GitHub and crates.io render, and the package's description names the
  objects in words.
- The README gives its usage, then short sections on security, performance and testing that
  link to the full texts in `docs/`. Its examples are compiled and run as doctests.

## [0.1.0] - 2026-12-20

First release.

### Added

- ℤ<sub>*q*</sub> for a runtime prime *q* < 2<sup>63</sup>, with Montgomery and lazy working
  representations (`zq`, `arith`, `montgomery`).
- *R*<sub>*q*</sub> = ℤ<sub>*q*</sub>\[*X*\]/(*X*<sup>*d*</sup> + 1) for *d* up to 4096, with exact products through a
  residue number system of NTT primes and a CRT straight to residues modulo *q* (`ring`, `rns`,
  `ntt`, `crt`, `fma`).
- Balanced gadget decompositions (`decompose`).
- 𝔽<sub>*q*<sup>*k*</sup></sub> in Hachi's basis for *k* ∈ {1, 2, 4, 8}, the subfield *R*<sub>*q*</sub><sup>*H*</sup>, its trace, the packing
  map ψ and its inverse, and the map *E* of Hachi's transformation from 𝔽<sub>*q*<sup>*k*</sup></sub> to *R*<sub>*q*</sub> (`fqk`,
  `subfield`).
- Range polynomials at the nodes of a sumcheck round, by finite differences (`nodes`).
