# kafes-greyhound: Performance

Part of the documentation of kafes-greyhound, whose
[README](https://github.com/etairi/kafes/blob/main/greyhound/README.md) gives the overview.

## Method

`benches/greyhound.rs` (criterion 0.8) times the parameter rule, the setup, commitments, proofs and
verification at five degrees and moduli, at 128 bits, and the tail:

```sh
cargo bench -p kafes-greyhound --bench greyhound
```

on one thread (`RAYON_NUM_THREADS=1`) of each of five machines:

| | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| processor | AMD EPYC 7B13, a virtual machine with 8 vCPUs | Intel Xeon Platinum 8481C, a virtual machine with 8 vCPUs | AMD EPYC 9B14, a virtual machine with 8 vCPUs | Arm Neoverse V2 (CPU part 0xd4f), a virtual machine with 8 vCPUs | Ampere Altra, Neoverse N1 (CPU part 0xd0c), a virtual machine with 8 vCPUs |
| instructions | AVX2, FMA | AVX-512 with IFMA | AVX-512 with IFMA | NEON, SHA3, SVE2 | NEON |
| system | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) |
| compiler | rustc 1.101.0 | rustc 1.101.0 | rustc 1.101.0 | rustc 1.101.0 | rustc 1.101.0 |
| core | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle |

On x86-64 the build is for x86-64-v3 (`.cargo/config.toml`), the release profile (fat LTO, one
codegen unit), and on AArch64 for the target's baseline, with jali-labrador 0.5.0 and its default
features (`simd`, `zeroize`) and `parallel`. jali-labrador chooses its vector kernels at run time:
those for AVX-512 on the Sapphire Rapids and the Genoa, for AVX2 on the EPYC Milan and for NEON on
the two AArch64 processors. A value is the median of criterion's 10 samples (its estimate in
`estimates.json`) in the second of two runs, alternated with runs of version 0.3.2 (compared below),
the setup's rows from runs of their own of the same kind. The rule's rows come from version 0.3.0's
runs: the rule has changed since only in the integer type of one product (version 0.3.1). The
polynomials have uniform coefficients from a fixed seed, the point is *x* = 43, the level
`Security::bits128()` and the seed of the matrices 32 zero bytes. Greyhound and jali-labrador divide
their work among Rayon's threads, and this file measures one.

## Results

The parameters and the sizes of commitments and proofs are the same on every machine: 1,280 B and
42,159 B at degree 2<sup>12</sup>, 1,536 B and 57,588 B at 2<sup>16</sup>, 1,792 B and 64,830 B at
2<sup>20</sup> (32-bit *q*), 1,536 B and 60,343 B at 48 bits, 1,984 B and 66,506 B at 62 bits. On
every machine the tests also find the pinned digests of proofs at fixed inputs
(`tests/greyhound.rs`), the same bytes, and on the EPYC Milan, the Genoa and the Neoverse V2 they
find them without jali-labrador's kernels too (`JALI_SCALAR`).

| degree, *q* | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| rule, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 213.4 ms | 198.6 ms | 181.0 ms | 160.1 ms | 244.8 ms |
| rule, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 725.3 ms | 677.8 ms | 616.0 ms | 545.9 ms | 830.5 ms |
| rule, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 1.066 s | 995.8 ms | 907.1 ms | 802.4 ms | 1.218 s |
| rule, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 1.133 s | 1.044 s | 959.5 ms | 841.7 ms | 1.274 s |
| rule, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 792.4 ms | 728.4 ms | 670.6 ms | 586.5 ms | 886.1 ms |
| setup, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 2.675 ms | 2.543 ms | 1.988 ms | 3.449 ms | 7.011 ms |
| setup, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 12.32 ms | 9.785 ms | 8.116 ms | 14.84 ms | 31.51 ms |
| setup, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 56.04 ms | 51.68 ms | 44.18 ms | 71.35 ms | 150.0 ms |
| setup, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 11.94 ms | 9.902 ms | 7.703 ms | 16.12 ms | 33.08 ms |
| setup, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 11.09 ms | 8.666 ms | 6.943 ms | 14.38 ms | 29.74 ms |
| commit, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 1.375 ms | 1.521 ms | 1.132 ms | 1.754 ms | 3.191 ms |
| commit, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 11.55 ms | 9.603 ms | 7.153 ms | 12.96 ms | 23.16 ms |
| commit, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 144.3 ms | 101.5 ms | 79.41 ms | 134.9 ms | 249.8 ms |
| commit, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 13.29 ms | 10.70 ms | 7.773 ms | 14.20 ms | 26.35 ms |
| commit, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 11.37 ms | 9.571 ms | 6.805 ms | 12.99 ms | 24.00 ms |
| prove, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 35.31 ms | 38.69 ms | 34.50 ms | 40.57 ms | 63.42 ms |
| prove, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 210.7 ms | 230.8 ms | 208.0 ms | 233.2 ms | 393.1 ms |
| prove, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 639.3 ms | 715.5 ms | 645.3 ms | 765.8 ms | 1.237 s |
| prove, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 253.2 ms | 273.4 ms | 247.8 ms | 253.4 ms | 431.8 ms |
| prove, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 260.1 ms | 276.7 ms | 245.7 ms | 266.7 ms | 452.7 ms |
| verify, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 23.35 ms | 26.15 ms | 24.08 ms | 29.39 ms | 43.40 ms |
| verify, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 110.3 ms | 117.2 ms | 106.3 ms | 135.5 ms | 215.0 ms |
| verify, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 371.1 ms | 422.4 ms | 375.1 ms | 487.7 ms | 703.4 ms |
| verify, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 114.5 ms | 120.9 ms | 114.3 ms | 130.2 ms | 214.2 ms |
| verify, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 97.03 ms | 103.0 ms | 96.46 ms | 118.5 ms | 202.1 ms |

The rule is `Params::derive`, which runs jali-labrador's planner for each expansion factor that it
predicts. The setup is `PublicParams::with_params` (the matrices) and `prover_key` (*A* in the
transform domain, in kafes-math's word form where it multiplies faster), so that
`PublicParams::new` takes the sum of the two. Stored parameters (`Params::to_bytes`) skip the rule.
Every proof took the first attempt.

Proving and verifying are mostly jali-labrador's LaBRADOR. With its kernels for AVX2 the EPYC Milan
proves and verifies in 0.88 to 1.06 times the time of the Sapphire Rapids and the Genoa with its
kernels for AVX-512, where with jali 0.4.1 it took 1.5 to 2.0 times theirs. The setup reads the
public matrices eight streams at a time with the Keccak kernels of kafes-simd (version 0.2.0 took
150 ms at degree 2<sup>20</sup> on an EPYC Milan with 128 vCPUs, built for the processor, and
version 0.2.2 81 ms), and the commitments are products of kafes-math, whose transforms take the
processor's widest instructions and whose products in the word form take kafes-simd's kernels
(`block_products`).

**Where the time goes.** Measured on the EPYC Milan, built with `-C target-cpu=native`, the median
of three runs each: `examples/greyhound.rs` times the phases of a proof (`RAYON_NUM_THREADS=1 cargo
run --release -p kafes-greyhound --example greyhound -- 16 Q 3 LEVEL` at degree 2<sup>16</sup>):

| level | *q* | *f* | front end | reduction | LaBRADOR proof | verifier's reduction | LaBRADOR verification | proof |
|---|---|---|---|---|---|---|---|---|
| 128 | 2<sup>32</sup> − 99 | 7 | 2.9 ms | 7.3 ms | 201 ms | 7.2 ms | 100 ms | 57,608 B |
| 128 | 2<sup>48</sup> − 59 | 8 | 3.3 ms | 6.1 ms | 251 ms | 6.1 ms | 108 ms | 60,179 B |
| 128 | 2<sup>62</sup> − 171 | 6 | 2.8 ms | 4.4 ms | 257 ms | 4.6 ms | 95.2 ms | 66,603 B |
| 100 | 2<sup>32</sup> − 99 | 8 | 2.5 ms | 5.8 ms | 176 ms | 5.6 ms | 87.5 ms | 50,835 B |
| 100 | 2<sup>48</sup> − 59 | 7 | 2.9 ms | 4.2 ms | 210 ms | 4.5 ms | 87.4 ms | 53,880 B |
| 100 | 2<sup>62</sup> − 171 | 8 | 3.2 ms | 4.0 ms | 224 ms | 3.9 ms | 92.2 ms | 60,917 B |

jali-labrador's LaBRADOR proof and its verification take 93% to 97% of the time on both sides. The
Greyhound front end, its reduction to LaBRADOR's relation and the statement in jali-labrador's form
take the rest. The front end took 4.4 to 5.6 ms in version 0.3.2 in the same runs (alternated with
this version, the second of two rounds), for the same proofs.

## Against the C reference

The authors' C implementation, [lattice-dogs/labrador](https://github.com/lattice-dogs/labrador) at
commit 8b6626b, from whose front end this crate is ported, builds only for x86-64 with AVX-512 (its
README) and takes AVX-512 VBMI and VAES besides: of the five machines it runs on the Sapphire Rapids
and the Genoa. It runs on one thread. It was built with its Makefile's flags (gcc 12.2, `-O3
-march=native -mtune=native -flto=auto`) and timed through the Greyhound Pack of its test
(`test_pack` of `test_greyhound.c`: `polcom_commit`, `composite_prove_polcom` and
`composite_verify_polcom`), with the length as an argument and wall-clock times, four times per
degree, the first left out since it grows the reference's commitment key. kafes-greyhound ran
`examples/greyhound.rs`, built for x86-64-v3 as above, three times per degree after its setup: at
128 bits, at 100 bits, and with the reference's rule (`Params::derive_first` with
`Security::REFERENCE`, the reference's parameters for the commitments with jali-labrador's levels
at block size 439). The two ran on the same core (`taskset`, `RAYON_NUM_THREADS=1`), alternated, in
two rounds, and the tables give the medians of the second. The polynomials have uniform
coefficients modulo *q* = 2<sup>32</sup> − 99, the reference's default, and the point is *x* = 43.

| Xeon Sapphire Rapids, 2<sup>32</sup> − 99 | the reference | kafes, the reference's rule | kafes, 100 bits | kafes, 128 bits |
|---|---|---|---|---|
| commit, 2<sup>20</sup> | 41.5 ms | 53.0 ms | 90.0 ms | 105 ms |
| prove, 2<sup>20</sup> | 74.5 ms | 576 ms | 671 ms | 718 ms |
| verify, 2<sup>20</sup> | 37.9 ms | 250 ms | 342 ms | 418 ms |
| commit, 2<sup>22</sup> | rejected | 207 ms | 408 ms | 362 ms |
| prove, 2<sup>22</sup> | rejected | 886 ms | 1.35 s | 1.52 s |
| verify, 2<sup>22</sup> | rejected | 468 ms | 769 ms | 822 ms |
| commit, 2<sup>24</sup> | 813 ms | 750 ms | 1.30 s | 1.33 s |
| prove, 2<sup>24</sup> | 560 ms | 1.81 s | 2.61 s | 2.93 s |
| verify, 2<sup>24</sup> | 182 ms | 954 ms | 1.45 s | 1.60 s |
| commit, 2<sup>25</sup> | 1.61 s | 1.42 s | 1.84 s | 3.69 s |
| prove, 2<sup>25</sup> | 920 ms | 2.74 s | 3.26 s | 5.94 s |
| verify, 2<sup>25</sup> | 260 ms | 1.34 s | 1.68 s | 3.08 s |
| commit, 2<sup>26</sup> | 4.45 s | 3.71 s | 3.68 s | 6.57 s |
| prove, 2<sup>26</sup> | 1.83 s | 6.50 s | 5.19 s | 8.39 s |
| verify, 2<sup>26</sup> | 510 ms | 3.23 s | 2.40 s | 4.08 s |

| EPYC Genoa, 2<sup>32</sup> − 99 | the reference | kafes, the reference's rule | kafes, 100 bits | kafes, 128 bits |
|---|---|---|---|---|
| commit, 2<sup>20</sup> | 39.0 ms | 39.8 ms | 68.2 ms | 80.3 ms |
| prove, 2<sup>20</sup> | 83.5 ms | 509 ms | 601 ms | 628 ms |
| verify, 2<sup>20</sup> | 57.5 ms | 228 ms | 306 ms | 378 ms |
| commit, 2<sup>22</sup> | rejected | 158 ms | 317 ms | 280 ms |
| prove, 2<sup>22</sup> | rejected | 746 ms | 1.18 s | 1.34 s |
| verify, 2<sup>22</sup> | rejected | 416 ms | 674 ms | 716 ms |
| commit, 2<sup>24</sup> | 771 ms | 590 ms | 1.03 s | 1.05 s |
| prove, 2<sup>24</sup> | 465 ms | 1.58 s | 2.29 s | 2.57 s |
| verify, 2<sup>24</sup> | 242 ms | 861 ms | 1.29 s | 1.37 s |
| commit, 2<sup>25</sup> | 1.57 s | 1.13 s | 1.45 s | 2.90 s |
| prove, 2<sup>25</sup> | 700 ms | 2.38 s | 2.88 s | 5.13 s |
| verify, 2<sup>25</sup> | 327 ms | 1.20 s | 1.48 s | 2.74 s |
| commit, 2<sup>26</sup> | 5.01 s | 2.92 s | 2.83 s | 5.18 s |
| prove, 2<sup>26</sup> | 1.39 s | 5.40 s | 4.42 s | 7.11 s |
| verify, 2<sup>26</sup> | 613 ms | 2.76 s | 2.06 s | 3.57 s |

At degree 2<sup>22</sup> the reference's verifier rejected the reference's own proof in every run
("Outer commitments not secure", in `reduce_amortize`, for the same polynomial each time), and the
driver stops there. The sizes of the proofs, the same on both machines:

| proof | 2<sup>20</sup> | 2<sup>22</sup> | 2<sup>24</sup> | 2<sup>25</sup> | 2<sup>26</sup> |
|---|---|---|---|---|---|
| the reference | 46,766 B | rejected | 54,712 B | 51,835 B | 51,415 B |
| kafes, the reference's rule | 63,056 B | 67,193 B | 71,550 B | 70,563 B | 81,214 B |
| kafes, 100 bits | 56,378 B | 60,715 B | 61,715 B | 63,284 B | 65,990 B |
| kafes, 128 bits | 64,849 B | 67,890 B | 70,315 B | 71,040 B | 73,230 B |

With the reference's rule, so with the reference's parameters for the commitments, kafes-greyhound
committed in 0.58 to 1.28 times the reference's time: faster from degree 2<sup>24</sup> on, on both
machines, about as fast at 2<sup>20</sup> on the Genoa (39.8 against 39.0 ms), and slower at
2<sup>20</sup> on the Sapphire Rapids (53.0 against 41.5 ms). It took 2.98 to 7.73 times as long to
prove and 3.56 to 6.60 times as long to verify. At 100 and 128 bits it took 0.56 to 2.53 times the
reference's time to commit, 2.84 to 9.63 times to prove and 3.36 to 11.83 times to verify, and its
proofs are 13% to 58% larger. Most of a proof is jali-labrador's LaBRADOR: at degree 2<sup>20</sup>
its proof alone took 485 to 629 ms, against 74.5 and 83.5 ms for the reference's whole proof, and
its verification 213 to 356 ms, against 37.9 and 57.5 ms. Version 0.3.2, in runs of the same kind on
other instances of the same machines, took 2.1 to 3.4 times the reference's time to commit with the
reference's rule, and 1.8 to 5.0 times at 100 and 128 bits, with the same proofs.

Built with `-C target-cpu=native` in place of x86-64-v3, in runs of the same kind without the
reference, version 0.3.2 committed in 0.87 to 1.00 times the time on these two machines, but
proved in 1.15 to 1.48 times and verified in 1.31 to 1.79 times (on the Sapphire Rapids LLVM's
tuning for the processor keeps vector code at 256 bits, as the repository's `.cargo/config.toml`
notes). Built for 2<sup>48</sup> − 59 (`-DLOGQ=48`), the reference's verifier rejected its own
proofs at degrees 2<sup>20</sup> and 2<sup>24</sup> ("Aggregated dot-product constraint doesn't
hold"), so that modulus is left out. On the EPYC Milan and the two Neoverse machines the reference
does not run.

## Against version 0.3.2

This version commits faster and builds the proof's front end faster, with the same parameters,
commitments and proofs. The prover's key holds *A* in kafes-math's word form
(`Ring::prepare_short_words`): its entries' residues modulo up to six primes below 2<sup>29</sup>,
in 32-bit words, whose products by the digits kafes-simd's `block_products` adds in 64-bit integers.
Each row's sums are brought back modulo *q* once per span of the primes, in place of once per 128
columns, a commitment multiplies *A* by up to 16 columns at a time, and their digits are formed in
vector code. The front end forms the amortized opening *z* from three sums per row, of the
challenges' terms ±1, ±2 and ±3, each term a window of the column's digits. On the EPYC Milan, whose
widest kernel is AVX2, the key stays in doubles where the word form takes more primes than they do:
in the word form there, its commitments took 0.84 to 1.11 of version 0.3.2's time from one process
to another. The benchmarks of the results, this version over version 0.3.2 in the same runs, the
least and the largest of the five degrees and moduli:

| machine | setup | commit | prove | verify |
|---|---|---|---|---|
| EPYC Milan (AVX2) | 0.99 to 1.01 | 0.88 to 0.95 | 0.98 to 1.01 | 1.00 to 1.02 |
| Xeon Sapphire Rapids (AVX-512) | 0.99 to 1.10 | 0.58 to 0.95 | 0.92 to 0.99 | 1.00 to 1.01 |
| EPYC Genoa (AVX-512) | 0.89 to 1.01 | 0.61 to 0.97 | 0.99 to 1.00 | 0.96 to 1.05 |
| Neoverse V2 (NEON) | 1.03 to 1.17 | 0.72 to 0.99 | 0.98 to 1.00 | 0.97 to 1.01 |
| Neoverse N1 (NEON) | 1.04 to 1.20 | 0.68 to 0.98 | 0.97 to 1.00 | 0.98 to 1.00 |

Commitments gain the most at degree 2<sup>20</sup> and at 48 and 62 bits, and the least at
2<sup>12</sup>, with four columns. In the comparison with the reference above, against version
0.3.2's tables there (on other instances of the same machines), commitments took 0.24 to 0.63 of
0.3.2's time at degrees 2<sup>20</sup> to 2<sup>26</sup>, the least at the largest degrees.

The setup transforms each entry of *A* modulo its word primes, two at 32 bits where the doubles took
one, and the Neoverse machines, whose vectors hold two doubles, take up to 1.20 times version
0.3.2's time for it. The matrices' expansion, about half of the setup, is unchanged.

The front end (`prove_front`, timed alone in alternated runs on one core) took 0.33 to 0.59 of
version 0.3.2's time on the Sapphire Rapids and the Genoa at degrees 2<sup>20</sup> and
2<sup>24</sup>. At the benchmarks'
degrees LaBRADOR takes most of a proof, 93% to 97% in the table of phases above, so proofs move
little there, but its share falls as the degree grows: in the comparison with the reference, proofs
took 0.72 to 0.91 of version 0.3.2's time at degrees 2<sup>24</sup> to 2<sup>26</sup>. Verifying
runs neither changed part and takes the same time.

## Against jali 0.4.1

Version 0.2.2 took LaBRADOR from jali 0.4.1, whose kernels were for AVX-512 only. The second runs on
jali-labrador over the second runs on jali 0.4.1 (the same code, with keccak 0.2.2 in `Cargo.lock`),
the least and the largest ratio of the five degrees and moduli:

| machine | prove | verify | the tail: prove | the tail: verify |
|---|---|---|---|---|
| EPYC Milan (AVX2) | 0.48 to 0.55 | 0.45 to 0.52 | 0.51 | 0.49 |
| Xeon Sapphire Rapids (AVX-512) | 0.88 to 0.97 | 0.79 to 0.98 | 0.91 | 0.89 |
| EPYC Genoa (AVX-512) | 0.90 to 0.98 | 0.84 to 0.97 | 0.94 | 0.90 |
| Neoverse V2 (NEON) | 0.37 to 0.43 | 0.43 to 0.53 | 0.40 | 0.46 |
| Neoverse N1 (NEON) | 0.32 to 0.36 | 0.35 to 0.40 | 0.33 | 0.36 |

The rule and the commitments, and the tail's setup and commitments, take within 5% of their times on
jali 0.4.1, and the setup within 7% but on the EPYC Milan, where it takes 4% to 15% longer:
kafes-simd permutes single Keccak states with the keccak crate, and keccak 0.2.3 and later, which
jali-core needs (0.2.4 here), choose their kernel for AVX2 on that processor at run time in place of
their portable code, built for x86-64-v3. The first and second runs of each version prove and verify
within 4% of each other.

## The expansion factor

Measured on the EPYC Milan, built with `-C target-cpu=native`, the median of three runs each. The
rule takes the factor of the smallest predicted proof, not the fastest. At degree 2<sup>16</sup> and
*q* = 2<sup>32</sup> − 99 the two differ (`GREYHOUND_F=f` in the example, and *f* = 2 has no ranks
of at most 32 there at either level). At 128 bits:

| *f* | witness norm | commitment | proof | prove | verify |
|---|---|---|---|---|---|
| 3 | 23,093 | 2,048 B | 69,335 B | 193 ms | 76.2 ms |
| 4 | 11,694 | 1,792 B | 60,184 B | 265 ms | 91.9 ms |
| 5 | 10,741 | 1,792 B | 57,656 B | 211 ms | 97.3 ms |
| 6 | 6,065 | 1,536 B | 58,958 B | 190 ms | 99.8 ms |
| 7 (the rule) | 5,499 | 1,536 B | 57,608 B | 214 ms | 106 ms |
| 8 | 5,351 | 1,536 B | 57,286 B | 238 ms | 127 ms |
| 9 | 5,370 | 1,536 B | 58,415 B | 246 ms | 135 ms |
| 10 | 5,364 | 1,536 B | 58,455 B | 233 ms | 124 ms |
| 11 | 2,181 | 1,280 B | 57,439 B | 222 ms | 122 ms |
| 12 | 2,179 | 1,280 B | 58,753 B | 221 ms | 132 ms |
| 13 | 2,184 | 1,280 B | 60,526 B | 243 ms | 137 ms |
| 14 | 2,229 | 1,280 B | 61,608 B | 231 ms | 144 ms |
| 15 | 2,179 | 1,280 B | 62,443 B | 238 ms | 154 ms |
| 16 | 2,124 | 1,280 B | 62,458 B | 248 ms | 156 ms |

At 100 bits:

| *f* | witness norm | commitment | proof | prove | verify |
|---|---|---|---|---|---|
| 3 | 21,466 | 1,536 B | 56,158 B | 253 ms | 72.3 ms |
| 4 | 10,704 | 1,536 B | 53,209 B | 195 ms | 86.3 ms |
| 5 | 9,952 | 1,536 B | 51,646 B | 240 ms | 77.2 ms |
| 6 | 5,528 | 1,280 B | 52,491 B | 193 ms | 95.5 ms |
| 7 | 5,134 | 1,280 B | 50,787 B | 192 ms | 85.2 ms |
| 8 (the rule) | 2,370 | 1,280 B | 50,835 B | 190 ms | 92.7 ms |
| 9 | 2,388 | 1,280 B | 51,276 B | 170 ms | 101 ms |
| 10 | 2,387 | 1,280 B | 52,507 B | 193 ms | 108 ms |
| 11 | 1,990 | 1,024 B | 51,661 B | 178 ms | 102 ms |
| 12 | 1,986 | 1,024 B | 53,544 B | 183 ms | 107 ms |
| 13 | 1,981 | 1,280 B | 54,581 B | 207 ms | 114 ms |
| 14 | 1,999 | 1,280 B | 55,601 B | 200 ms | 118 ms |
| 15 | 1,989 | 1,280 B | 56,474 B | 200 ms | 120 ms |
| 16 | 1,544 | 1,024 B | 56,222 B | 237 ms | 143 ms |

At 2<sup>32</sup> − 99 and 128 bits, *f* = 6 proves in 190 ms and *f* = 3 in 193 ms, against 214 ms
for the rule's *f* = 7, with proofs of 58,958 B and 69,335 B against 57,608 B. At 48 and 62 bits,
and at 100 bits, the rule's factor proves within 17% of the fastest factor's time in these runs (at
48 and 62 bits the example scanned *f* = 3 to 16 as above). Larger factors give smaller norms but
longer witnesses, and LaBRADOR's time grows with the witness. Small factors at large moduli give
norms of millions, which LaBRADOR proves slowly: at 2<sup>48</sup> − 59 and 100 bits, *f* = 2
(witness norm 39,906,699) took 15.7 s to prove, against 220 ms for the rule's *f* = 7. Version 0.1's
rule took *f* = 2 there.

## Against version 0.1.1

Version 0.1.1 took the reference's rule at about 100 bits for the commitments (δ = 1.00444) and 128
bits for jali's levels, with the reference's challenges. Its benchmarks against version 0.2.0's, on
one core of an EPYC Milan with 128 vCPUs (AMD EPYC-Milan Processor, Linux 7.0, rustc 1.100.0), built
with `-C target-cpu=native`, with jali 0.4.1:

| degree | *q* | 0.1.1: commit | prove | verify | proof | 0.2.0 at 128 bits: commit | prove | verify | proof |
|---|---|---|---|---|---|---|---|---|---|
| 2<sup>12</sup> | 2<sup>32</sup> − 99 | 1.93 ms | 131.2 ms | 69.7 ms | 50,903 B | 3.25 ms | 103.1 ms | 65.8 ms | 42,159 B |
| 2<sup>16</sup> | 2<sup>32</sup> − 99 | 12.3 ms | 309.8 ms | 130.3 ms | 71,297 B | 19.6 ms | 616.0 ms | 302.7 ms | 57,588 B |
| 2<sup>20</sup> | 2<sup>32</sup> − 99 | 160.5 ms | 1.208 s | 619.0 ms | 62,003 B | 208.7 ms | 1.934 s | 1.017 s | 64,830 B |
| 2<sup>16</sup> | 2<sup>48</sup> − 59 | 14.2 ms | 24.98 s | 248.0 ms | 103,170 B | 19.7 ms | 708.9 ms | 327.1 ms | 60,343 B |
| 2<sup>16</sup> | 2<sup>62</sup> − 171 | 15.4 ms | 726.7 ms | 234.3 ms | 92,700 B | 17.0 ms | 653.6 ms | 283.2 ms | 66,506 B |

At 32 bits the 128-bit level proves 1.6 to 2.0 times slower and verifies 1.6 to 2.3 times slower
from degree 2<sup>16</sup> on, with proofs 17% to 19% smaller at degrees 2<sup>12</sup> and
2<sup>16</sup> and 4.6% larger at 2<sup>20</sup>. At 48 bits proving is 35 times faster, by the
factor. Its setup, 3.3 to 34 ms in version 0.1.1, did not run jali's planner.

## Built for baseline x86-64

A dependency is built for the target's baseline unless the final build asks for more: for x86-64,
SSE2 without AVX2 and FMA. kafes-math's products and jali-labrador's kernels choose AVX2 or AVX-512
at run time, so committing is as fast in such a build and proving nearly so. On the EPYC Milan, one
thread on 1 of 8 vCPUs, at degree 2<sup>16</sup>, *q* = 2<sup>32</sup> − 99 and 128 bits
(`examples/greyhound.rs`), the median of six runs of three repetitions each:

| | baseline x86-64 | x86-64-v3 | `-C target-cpu=native` |
|---|---|---|---|
| commit | 12.3 ms | 12.2 ms | 12.3 ms |
| prove | 217 ms | 206 ms | 205 ms |
| verify | 110 ms | 107 ms | 106 ms |

A baseline build commits as fast as one for x86-64-v3, and proves 5% and verifies 3% slower. With
jali 0.4.1, whose kernels were for AVX-512 only, a baseline build of version 0.2.2 proved in 902 ms
against 417 ms for x86-64-v3 and verified in 407 against 210 ms, so that version advised building
for x86-64-v3 or for the processor. Version 0.2.0 committed 18 times slower in a baseline build.

## The tail

One table of 2<sup>16</sup> digits uniform in [−8, 7], *q* = 10916536653611741 (54 bits), λ = 100, a
commitment of 1,296 B and a proof of 62,720 B:

| the tail, one table of 2<sup>16</sup> digits | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| setup | 18.59 ms | 17.31 ms | 15.25 ms | 14.22 ms | 24.69 ms |
| commit | 1.747 ms | 1.787 ms | 1.242 ms | 2.275 ms | 4.223 ms |
| prove | 56.93 ms | 65.65 ms | 56.59 ms | 60.52 ms | 101.0 ms |
| verify | 37.35 ms | 43.28 ms | 38.86 ms | 42.24 ms | 67.19 ms |

The tail's matrices stay in the doubles of `Ring::prepare_short`, and its times are within 4% of
version 0.3.2's in the same runs (commitments 0.96 to 1.02 of theirs).

## Threads

On a Genoa with 16 vCPUs (AMD EPYC 9B14, 8 cores with two threads each), `examples/greyhound.rs` at
degree 2<sup>20</sup>, *q* = 2<sup>32</sup> − 99 and 128 bits, the second of two runs, with
`RAYON_NUM_THREADS` threads:

| degree 2<sup>20</sup>, 2<sup>32</sup> − 99 | 1 thread | 2 threads | 4 threads | 8 threads | 16 threads |
|---|---|---|---|---|---|
| commit | 81.9 ms | 43.1 ms | 29.4 ms | 24.2 ms | 19.0 ms |
| prove | 630 ms | 489 ms | 411 ms | 386 ms | 371 ms |
| its LaBRADOR proof | 563 ms | 447 ms | 379 ms | 361 ms | 346 ms |
| verify | 377 ms | 294 ms | 243 ms | 222 ms | 225 ms |
| its LaBRADOR verification | 331 ms | 264 ms | 226 ms | 204 ms | 208 ms |

On 16 threads, the cores' second threads included, committing takes 4.3 times less time than on
one, and on 8 threads 3.4 times. Version 0.3.2, alternated with this version in the same runs,
committed in 134 ms on one thread, 24.4 ms on 8 and 35.4 ms on 16. With 43 columns at this degree,
a commitment has six products of at most eight columns, which leaves threads without one from 8
threads on, in both versions. Proving takes 1.7 times less time on 16 threads than on one, and
verifying 1.7 times on 8: jali-labrador's LaBRADOR, most of both, takes 1.6 times less.
