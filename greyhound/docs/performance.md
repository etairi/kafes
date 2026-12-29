# kafes-greyhound: Performance

Part of the documentation of kafes-greyhound, whose
[README](https://github.com/etairi/kafes/blob/main/greyhound/README.md) gives the overview.

## Method

`benches/greyhound.rs` (criterion 0.8) times the parameter rule, the setup, the matrices that
jali-labrador keeps, commitments, proofs and verification at five degrees and moduli, at 128 bits,
and the tail:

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
codegen unit), and on AArch64 for the target's baseline, with jali-labrador 0.5.2 and its default
features (`simd`, `zeroize`) and `parallel`. jali-labrador chooses its vector kernels at run time:
those for AVX2 on the EPYC Milan, for AVX-512 and AVX2 on the Sapphire Rapids and the Genoa, and for
NEON on the two AArch64 processors. A value is the median of criterion's 10 samples (its estimate in
`estimates.json`) in the second of two runs, alternated with runs of version 0.3.2 (compared below),
the commitments' rows on the Sapphire Rapids and the Genoa from runs of their own of the same kind.
The two runs of a version differ by at most 21%. The rows of proofs and verifications leave out
jali-labrador's matrices, which the first of them makes (a row of its own). The polynomials have
uniform coefficients from a fixed seed, the point is *x* = 43, the level `Security::bits128()` and
the seed of the matrices 32 zero bytes. Greyhound and jali-labrador divide their work among Rayon's
threads, and this file measures one but in its last section.

## Results

The parameters and the sizes of commitments and proofs are the same on every machine: 1,280 B and
42,159 B at degree 2<sup>12</sup>, 1,536 B and 57,588 B at 2<sup>16</sup>, 1,792 B and 64,830 B at
2<sup>20</sup> (32-bit *q*), 1,536 B and 60,343 B at 48 bits, 1,984 B and 66,506 B at 62 bits. On
every machine the tests also find the pinned digests of proofs at fixed inputs
(`tests/greyhound.rs`), the same bytes, and on the EPYC Milan, the Genoa and the Neoverse V2 they
find them without jali-labrador's kernels too (`JALI_SCALAR`).

| degree, *q* | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| rule, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 47.92 ms | 52.91 ms | 40.70 ms | 47.10 ms | 87.13 ms |
| rule, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 175.9 ms | 186.9 ms | 144.6 ms | 166.4 ms | 302.3 ms |
| rule, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 266.8 ms | 275.8 ms | 213.7 ms | 246.1 ms | 445.1 ms |
| rule, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 235.3 ms | 257.4 ms | 197.6 ms | 235.9 ms | 435.3 ms |
| rule, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 159.3 ms | 174.9 ms | 134.5 ms | 161.7 ms | 299.1 ms |
| setup, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 3.773 ms | 3.251 ms | 2.580 ms | 4.387 ms | 9.262 ms |
| setup, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 19.81 ms | 13.51 ms | 13.12 ms | 21.42 ms | 43.81 ms |
| setup, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 90.17 ms | 76.03 ms | 63.69 ms | 95.78 ms | 195.5 ms |
| setup, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 17.05 ms | 13.74 ms | 9.867 ms | 20.42 ms | 40.68 ms |
| setup, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 15.65 ms | 11.42 ms | 10.05 ms | 18.87 ms | 38.71 ms |
| jali's matrices, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 4.088 ms | 3.004 ms | 3.099 ms | 2.810 ms | 5.365 ms |
| jali's matrices, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 12.46 ms | 10.21 ms | 9.780 ms | 9.291 ms | 18.59 ms |
| jali's matrices, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 35.62 ms | 51.23 ms | 26.47 ms | 36.44 ms | 85.25 ms |
| jali's matrices, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 6.330 ms | 7.587 ms | 4.922 ms | 6.818 ms | 15.11 ms |
| jali's matrices, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 6.322 ms | 8.313 ms | 4.913 ms | 6.863 ms | 16.12 ms |
| commit, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 972.9 µs | 934.5 µs | 705.9 µs | 1.028 ms | 2.085 ms |
| commit, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 8.297 ms | 6.834 ms | 5.569 ms | 8.825 ms | 16.14 ms |
| commit, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 98.65 ms | 87.43 ms | 67.53 ms | 116.6 ms | 219.9 ms |
| commit, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 9.552 ms | 8.583 ms | 6.182 ms | 11.24 ms | 21.55 ms |
| commit, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 7.776 ms | 7.252 ms | 5.145 ms | 9.207 ms | 17.48 ms |
| prove, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 27.52 ms | 27.56 ms | 23.07 ms | 30.90 ms | 46.00 ms |
| prove, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 162.3 ms | 154.8 ms | 125.5 ms | 169.5 ms | 278.3 ms |
| prove, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 509.8 ms | 493.0 ms | 401.7 ms | 591.1 ms | 899.9 ms |
| prove, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 151.3 ms | 161.7 ms | 128.0 ms | 164.2 ms | 282.4 ms |
| prove, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 151.0 ms | 156.8 ms | 121.5 ms | 164.7 ms | 290.7 ms |
| verify, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 21.56 ms | 20.83 ms | 17.73 ms | 25.37 ms | 35.27 ms |
| verify, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 104.9 ms | 94.41 ms | 83.00 ms | 115.3 ms | 171.1 ms |
| verify, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 329.6 ms | 316.6 ms | 272.1 ms | 413.8 ms | 545.8 ms |
| verify, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 91.07 ms | 87.35 ms | 75.90 ms | 103.7 ms | 163.1 ms |
| verify, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 84.92 ms | 83.82 ms | 71.07 ms | 96.31 ms | 158.0 ms |

The rule is `Params::derive`, which runs jali-labrador's planner for each expansion factor that it
predicts. Stored parameters (`Params::to_bytes`) skip it. The setup is `PublicParams::with_params`
(the matrices) and `prover_key` (*A* and *B* in the transform domain, *A* in kafes-math's word
form), so that `PublicParams::new` and `prover_key` together take the sum of the rule's row and the
setup's. jali's matrices are `PublicParams::prepare`: *A*, *B* and *D* as public matrices of
jali-labrador, which the first proof or verification under public parameters makes where the caller
has not, and which all later ones share. In a process that takes the memory for them anew they cost
more, at degree 2<sup>20</sup> 75.5 ms on the Sapphire Rapids and 56.9 ms on the Genoa
(`examples/greyhound.rs`). Every proof took the first attempt.

Proving and verifying are mostly jali-labrador's LaBRADOR: with its kernels for AVX2 the EPYC Milan
proves and verifies in 0.94 to 1.29 times the time of the Sapphire Rapids and the Genoa. The setup
reads the public matrices eight streams at a time with the Keccak kernels of kafes-simd, and the
commitments are products of kafes-math, whose transforms take the processor's widest instructions
and whose products in the word form take kafes-simd's kernels (`block_products`).

**Where the time goes.** Measured on the EPYC Milan, built with `-C target-cpu=native`, the median
of three runs each: `examples/greyhound.rs` times the phases of a proof (`RAYON_NUM_THREADS=1 cargo
run --release -p kafes-greyhound --example greyhound -- 16 Q 3 LEVEL` at degree 2<sup>16</sup>),
after `PublicParams::prepare`:

| level | *q* | *f* | front end | LaBRADOR with its statement | verification | proof |
|---|---|---|---|---|---|---|
| 128 | 2<sup>32</sup> − 99 | 7 | 2.90 ms | 146 ms | 94.5 ms | 57,608 B |
| 128 | 2<sup>48</sup> − 59 | 8 | 3.10 ms | 151 ms | 88.4 ms | 60,179 B |
| 128 | 2<sup>62</sup> − 171 | 6 | 2.80 ms | 153 ms | 90.1 ms | 66,603 B |
| 100 | 2<sup>32</sup> − 99 | 8 | 2.80 ms | 137 ms | 87.2 ms | 50,835 B |
| 100 | 2<sup>48</sup> − 59 | 7 | 3.20 ms | 140 ms | 77.2 ms | 53,880 B |
| 100 | 2<sup>62</sup> − 171 | 8 | 3.00 ms | 147 ms | 86.5 ms | 60,917 B |

jali-labrador's LaBRADOR, with the statement that Greyhound gives it, takes 97% to 98% of a proof,
and the front end the rest. The statement names the rows of *A*, *B* and *D* in jali-labrador's copy
of them. Version 0.3.2 wrote them out for every proof and every verification, which took 4.2 to 11.9
ms in the same runs (alternated with this version, the second of two rounds), and its front end took
4.6 to 6.5 ms, for the same proofs.

**Memory.** jali-labrador's copy of *A*, *B* and *D* holds their coefficients and their transforms,
and the prover's key holds *B* transformed besides *A*. The peak resident memory of a process that
makes the public parameters, a commitment and three proofs, and of one that makes the public
parameters and verifies a proof three times, at *q* = 2<sup>32</sup> − 99 and 128 bits, on one
thread of the EPYC Milan:

| peak resident memory, 2<sup>32</sup> − 99 | 2<sup>16</sup> | 2<sup>20</sup> | 2<sup>24</sup> |
|---|---|---|---|
| prover | 92 MB | 340 MB | 1.48 GB |
| prover, version 0.3.2 | 55 MB | 234 MB | 1.07 GB |
| verifier | 67 MB | 230 MB | 920 MB |
| verifier, version 0.3.2 | 39 MB | 160 MB | 654 MB |

`PublicParams::prepare` takes 23, 110 and 499 MB of these.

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
| commit, 2<sup>20</sup> | 42.3 ms | 45.0 ms | 79.2 ms | 91.0 ms |
| prove, 2<sup>20</sup> | 77.1 ms | 357 ms | 444 ms | 498 ms |
| verify, 2<sup>20</sup> | 40.8 ms | 200 ms | 264 ms | 315 ms |
| commit, 2<sup>22</sup> | rejected | 190 ms | 389 ms | 340 ms |
| prove, 2<sup>22</sup> | rejected | 607 ms | 982 ms | 985 ms |
| verify, 2<sup>22</sup> | rejected | 370 ms | 609 ms | 633 ms |
| commit, 2<sup>24</sup> | 834 ms | 689 ms | 1.32 s | 1.28 s |
| prove, 2<sup>24</sup> | 580 ms | 1.28 s | 1.84 s | 1.97 s |
| verify, 2<sup>24</sup> | 192 ms | 748 ms | 1.08 s | 1.25 s |
| commit, 2<sup>25</sup> | 1.64 s | 1.39 s | 1.80 s | 3.50 s |
| prove, 2<sup>25</sup> | 912 ms | 1.92 s | 2.25 s | 4.19 s |
| verify, 2<sup>25</sup> | 262 ms | 1.07 s | 1.28 s | 2.31 s |
| commit, 2<sup>26</sup> | 4.49 s | 3.59 s | 3.48 s | 6.55 s |
| prove, 2<sup>26</sup> | 1.82 s | 4.49 s | 3.69 s | 5.91 s |
| verify, 2<sup>26</sup> | 517 ms | 2.39 s | 1.80 s | 2.99 s |

| EPYC Genoa, 2<sup>32</sup> − 99 | the reference | kafes, the reference's rule | kafes, 100 bits | kafes, 128 bits |
|---|---|---|---|---|
| commit, 2<sup>20</sup> | 39.5 ms | 32.1 ms | 57.3 ms | 66.3 ms |
| prove, 2<sup>20</sup> | 85.1 ms | 284 ms | 357 ms | 398 ms |
| verify, 2<sup>20</sup> | 58.3 ms | 173 ms | 226 ms | 268 ms |
| commit, 2<sup>22</sup> | rejected | 136 ms | 293 ms | 249 ms |
| prove, 2<sup>22</sup> | rejected | 479 ms | 804 ms | 801 ms |
| verify, 2<sup>22</sup> | rejected | 314 ms | 517 ms | 537 ms |
| commit, 2<sup>24</sup> | 774 ms | 516 ms | 948 ms | 963 ms |
| prove, 2<sup>24</sup> | 470 ms | 1.04 s | 1.51 s | 1.62 s |
| verify, 2<sup>24</sup> | 246 ms | 634 ms | 908 ms | 1.02 s |
| commit, 2<sup>25</sup> | 1.64 s | 1.02 s | 1.31 s | 2.67 s |
| prove, 2<sup>25</sup> | 709 ms | 1.53 s | 1.83 s | 3.52 s |
| verify, 2<sup>25</sup> | 334 ms | 880 ms | 1.09 s | 2.03 s |
| commit, 2<sup>26</sup> | 5.00 s | 2.63 s | 2.62 s | 4.89 s |
| prove, 2<sup>26</sup> | 1.39 s | 3.53 s | 3.00 s | 4.98 s |
| verify, 2<sup>26</sup> | 618 ms | 2.00 s | 1.51 s | 2.49 s |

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
committed in 0.52 to 1.06 times the reference's time: faster at every degree on the Genoa and from
degree 2<sup>24</sup> on on the Sapphire Rapids, and slower there at 2<sup>20</sup> (45.0 ms against
42.3 ms). It took 2.11 to 4.63 times as long to prove and 2.58 to 4.90 times as long to verify. At
100 and 128 bits it took 0.52 to 2.15 times the reference's time to commit, 2.03 to 6.46 times to
prove and 2.44 to 8.82 times to verify. Its proofs are 31% to 58% larger with the reference's rule
and 13% to 42% larger at 100 and 128 bits. Most of a proof is jali-labrador's LaBRADOR: at degree
2<sup>20</sup> it took, with its statement, 272 to 471 ms, against 77.1 ms and 85.1 ms for the
reference's whole proof, and a verification 173 to 315 ms, against 40.8 ms and 58.3 ms. Version
0.3.2, in runs of the same kind on other instances of the same machines, took 1.8 to 5.0 times the
reference's time to commit, 3.6 to 10.1 times to prove and 3.3 to 11.5 times to verify, with the
same proofs.

Built with `-C target-cpu=native` in place of x86-64-v3, in runs of the same kind without the
reference, version 0.3.2 committed in 0.87 to 1.00 times the time on these two machines, but proved
in 1.15 to 1.48 times and verified in 1.31 to 1.79 times (on the Sapphire Rapids LLVM's tuning for
the processor keeps vector code at 256 bits, as the repository's `.cargo/config.toml` notes). This
version, on one thread of a Genoa with 16 vCPUs at degree 2<sup>16</sup> and 128 bits, proved in
1.64 times and verified in 1.97 times the time of its build for x86-64-v3, and committed in 0.99
times. Built for 2<sup>48</sup> − 59 (`-DLOGQ=48`), the reference's verifier rejected its own proofs
at degrees 2<sup>20</sup> and 2<sup>24</sup> ("Aggregated dot-product constraint doesn't hold"), so
that modulus is left out. On the EPYC Milan and the two Neoverse machines the reference does not
run.

## Against version 0.3.2

This version commits, proves and verifies faster than version 0.3.2, with the same parameters,
commitments and proofs, for a dearer prover's key and more memory (above). The benchmarks of the
results, this version over version 0.3.2, each in the faster of its two alternated runs, the least
and the largest of the five degrees and moduli:

| machine | setup | commit | prove | verify |
|---|---|---|---|---|
| EPYC Milan (AVX2) | 1.29 to 1.49 | 0.53 to 0.61 | 0.53 to 0.75 | 0.76 to 0.88 |
| Xeon Sapphire Rapids (AVX-512) | 1.30 to 1.53 | 0.49 to 0.59 | 0.56 to 0.69 | 0.73 to 0.82 |
| EPYC Genoa (AVX-512) | 1.16 to 1.56 | 0.49 to 0.60 | 0.49 to 0.65 | 0.65 to 0.77 |
| Neoverse V2 (NEON) | 1.35 to 1.65 | 0.56 to 0.63 | 0.62 to 0.76 | 0.80 to 0.86 |
| Neoverse N1 (NEON) | 1.30 to 1.51 | 0.53 to 0.59 | 0.63 to 0.71 | 0.75 to 0.80 |

**Commitments.** The prover's key holds *A* in kafes-math's word form (`Ring::prepare_short_words`):
its entries' residues modulo up to six primes below 2<sup>29</sup>, in 32-bit words, whose products
by the digits kafes-simd's `block_products` adds in 64-bit integers. Each row's sums are brought
back modulo *q* once per span of the primes, in place of once per 128 columns, a commitment
multiplies *A* by 4 to 16 columns at a time, and their digits are formed in vector code. The key
also holds *B* transformed, which version 0.3.2 transformed in every commitment. In the comparison
with the reference above, against version 0.3.2's tables there (on other instances of the same
machines), commitments took 0.23 to 0.55 of 0.3.2's time at degrees 2<sup>20</sup> to
2<sup>26</sup>, the least at the largest degrees.

**The prover's key.** The setup transforms each entry of *A* modulo its word primes, two at 32 bits
where the doubles took one, and each entry of *B*, and takes 1.16 to 1.65 times version 0.3.2's
time. In every row of the results, at most three commitments save that difference.

**Proofs and verification.** jali-labrador 0.5.2 plans its levels faster, checks the witness while
it aggregates the statement, and takes the rows of *A*, *B* and *D* and its own public matrices from
transforms that it keeps. Version 0.3.2 had them transformed in every proof and every verification.
Making the transforms of *A*, *B* and *D* once costs less than one proof saves, and at most as much
as two verifications save, in every row of the results. The front end forms the amortized opening
*z* from three sums per row, of the challenges' terms ±1, ±2 and ±3, each term a window of the
column's digits: `prove_front`, timed alone in alternated runs on one core, took 0.33 to 0.59 of
version 0.3.2's time on the Sapphire Rapids and the Genoa at degrees 2<sup>20</sup> and
2<sup>24</sup>. In the comparison with the reference, proofs took 0.51 to 0.66 and verifications
0.70 to 0.80 of version 0.3.2's time at degrees 2<sup>20</sup> to 2<sup>26</sup>.

**The rule** takes 41 to 445 ms, where version 0.3.0, on other instances of the same machines, took
160 ms to 1.27 s: jali-labrador's planner estimates the bits of its codes in vector code.

## Against jali 0.4.1

Version 0.2.2 took LaBRADOR from jali 0.4.1, whose kernels were for AVX-512 only, and version 0.3.0
from jali-labrador 0.5.0. The second runs on jali-labrador 0.5.0 over the second runs on jali 0.4.1
(the same code, with keccak 0.2.2 in `Cargo.lock`), the least and the largest ratio of the five
degrees and moduli:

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
| 3 | 23,093 | 2,048 B | 69,335 B | 108 ms | 65.2 ms |
| 4 | 11,694 | 1,792 B | 60,184 B | 145 ms | 80.8 ms |
| 5 | 10,741 | 1,792 B | 57,656 B | 142 ms | 88.3 ms |
| 6 | 6,065 | 1,536 B | 58,958 B | 143 ms | 88.6 ms |
| 7 (the rule) | 5,499 | 1,536 B | 57,608 B | 154 ms | 94.7 ms |
| 8 | 5,351 | 1,536 B | 57,286 B | 179 ms | 112 ms |
| 9 | 5,370 | 1,536 B | 58,415 B | 187 ms | 120 ms |
| 10 | 5,364 | 1,536 B | 58,455 B | 169 ms | 108 ms |
| 11 | 2,181 | 1,280 B | 57,439 B | 166 ms | 110 ms |
| 12 | 2,179 | 1,280 B | 58,753 B | 182 ms | 118 ms |
| 13 | 2,184 | 1,280 B | 60,526 B | 186 ms | 123 ms |
| 14 | 2,229 | 1,280 B | 61,608 B | 204 ms | 135 ms |
| 15 | 2,179 | 1,280 B | 62,443 B | 209 ms | 141 ms |
| 16 | 2,124 | 1,280 B | 62,458 B | 204 ms | 140 ms |

At 100 bits:

| *f* | witness norm | commitment | proof | prove | verify |
|---|---|---|---|---|---|
| 3 | 21,466 | 1,536 B | 56,158 B | 127 ms | 66.0 ms |
| 4 | 10,704 | 1,536 B | 53,209 B | 125 ms | 79.5 ms |
| 5 | 9,952 | 1,536 B | 51,646 B | 130 ms | 69.7 ms |
| 6 | 5,528 | 1,280 B | 52,491 B | 138 ms | 85.8 ms |
| 7 | 5,134 | 1,280 B | 50,787 B | 127 ms | 75.8 ms |
| 8 (the rule) | 2,370 | 1,280 B | 50,835 B | 132 ms | 83.0 ms |
| 9 | 2,388 | 1,280 B | 51,276 B | 138 ms | 92.8 ms |
| 10 | 2,387 | 1,280 B | 52,507 B | 145 ms | 97.3 ms |
| 11 | 1,990 | 1,024 B | 51,661 B | 139 ms | 93.2 ms |
| 12 | 1,986 | 1,024 B | 53,544 B | 149 ms | 94.9 ms |
| 13 | 1,981 | 1,280 B | 54,581 B | 158 ms | 103 ms |
| 14 | 1,999 | 1,280 B | 55,601 B | 162 ms | 107 ms |
| 15 | 1,989 | 1,280 B | 56,474 B | 161 ms | 109 ms |
| 16 | 1,544 | 1,024 B | 56,222 B | 196 ms | 130 ms |

At 2<sup>32</sup> − 99 and 128 bits, *f* = 3 proves in 108 ms and *f* = 5 in 142 ms, against 154 ms
for the rule's *f* = 7, with proofs of 69,335 B and 57,656 B against 57,608 B. At 48 and 62 bits,
and at 100 bits of security, the rule's factor proves within 14% of the fastest factor's time in
these runs, but for 62 bits at 100 bits of security, where *f* = 4 proves in 118 ms against 156 ms
for the rule's *f* = 8, with a proof of 74,130 B against 60,917 B (at 48 and 62 bits the example
scanned *f* = 3 to 16 as above). Larger factors give smaller norms but longer witnesses, and
LaBRADOR's time grows with the witness. Small factors at large moduli give norms of millions, which
LaBRADOR proves slowly: at 2<sup>48</sup> − 59 and 100 bits, *f* = 2 (witness norm 39,906,699) took
1.85 s to prove, against 129 ms for the rule's *f* = 7. Version 0.1's rule took *f* = 2 there.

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
| commit | 7.95 ms | 7.90 ms | 7.70 ms |
| prove | 156 ms | 151 ms | 149 ms |
| verify | 98.7 ms | 94.0 ms | 93.7 ms |

A baseline build commits as fast as one for x86-64-v3, and proves 3% slower and verifies 5% slower.
With jali 0.4.1, whose kernels were for AVX-512 only, a baseline build of version 0.2.2 proved in
902 ms against 417 ms for x86-64-v3 and verified in 407 against 210 ms, so that version advised
building for x86-64-v3 or for the processor. Version 0.2.0 committed 18 times slower in a baseline
build.

## The tail

One table of 2<sup>16</sup> digits uniform in [−8, 7], *q* = 10916536653611741 (54 bits), λ = 100, a
commitment of 1,296 B and a proof of 62,720 B:

| the tail, one table of 2<sup>16</sup> digits | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| setup | 9.666 ms | 9.540 ms | 7.646 ms | 8.314 ms | 16.91 ms |
| commit | 1.756 ms | 1.767 ms | 1.256 ms | 2.267 ms | 4.311 ms |
| prove | 49.27 ms | 50.08 ms | 40.96 ms | 52.44 ms | 87.02 ms |
| verify | 38.86 ms | 38.62 ms | 31.90 ms | 42.46 ms | 67.65 ms |

The tail's matrices stay in the doubles of `Ring::prepare_short`. Against version 0.3.2, compared as
above, its setup took 0.50 to 0.67 of the time, its proofs 0.72 to 0.87, its commitments 0.93 to
0.98 and its verification 0.84 to 1.00. The setup and each proof run jali-labrador's planner, which
is faster in 0.5.2, and its prover no longer transforms the statement a second time to check the
witness.

## Threads

On a Genoa with 16 vCPUs (AMD EPYC 9B14, 8 cores with two threads each), `examples/greyhound.rs` at
degree 2<sup>20</sup>, *q* = 2<sup>32</sup> − 99 and 128 bits, the second of two runs, with
`RAYON_NUM_THREADS` threads:

| degree 2<sup>20</sup>, 2<sup>32</sup> − 99 | 1 thread | 2 threads | 4 threads | 8 threads | 16 threads |
|---|---|---|---|---|---|
| commit | 66.2 ms | 35.5 ms | 20.0 ms | 14.4 ms | 12.4 ms |
| prove | 399 ms | 311 ms | 267 ms | 249 ms | 253 ms |
| its LaBRADOR proof, with the statement | 377 ms | 299 ms | 260 ms | 244 ms | 248 ms |
| verify | 268 ms | 216 ms | 190 ms | 180 ms | 189 ms |

On 16 threads, the cores' second threads included, committing takes 5.3 times less time than on one,
and on 8 threads 4.6 times. Version 0.3.2, alternated with this version in the same runs, committed
in 134 ms on one thread, 24.6 ms on 8 and 28.1 ms on 16. With 43 columns at this degree, a
commitment has eleven products of at most four columns on 8 and 16 threads, which leaves five of 16
threads without one. Version 0.3.2 had six of at most eight. Proving takes 1.6 times less time on 16
threads than on one, and verifying 1.5 times on 8: most of both is jali-labrador's LaBRADOR.
