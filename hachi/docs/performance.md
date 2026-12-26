# kafes-hachi: Performance

Part of the documentation of kafes-hachi, whose
[README](https://github.com/etairi/kafes/blob/main/hachi/README.md) gives the overview.

## Method

`benches/hachi.rs` (criterion 0.8) times the rules that pick the choices, commitments, openings and
their verification for multilinear polynomials over 𝔽<sub>*q*<sup>*K*</sup></sub> in 16 and 20
variables, without a tail at the choices of `HachiChoices::derive`, and with the Greyhound tail at
the choices and tail of `GreyhoundTail::derive`:

```sh
cargo bench -p kafes-hachi --bench hachi
```

on one thread (`RAYON_NUM_THREADS=1`) of each of five machines:

| | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| processor | AMD EPYC Milan (`lscpu`: AMD EPYC-Milan Processor), a virtual machine with 128 vCPUs | Intel Xeon Platinum 8481C, a virtual machine with 8 vCPUs | AMD EPYC 9B14, a virtual machine with 8 vCPUs | Arm Neoverse V2 (CPU part 0xd4f), a virtual machine with 8 vCPUs | Ampere Altra, Neoverse N1 (CPU part 0xd0c), a virtual machine with 8 vCPUs |
| instructions | AVX2, FMA | AVX-512 with IFMA | AVX-512 with IFMA | NEON, SHA3, SVE2 | NEON |
| system | Linux 7.0 | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) |
| compiler | rustc 1.100.0 | rustc 1.100.1 | rustc 1.100.1 | rustc 1.100.1 | rustc 1.100.1 |
| core | 62, kept free of the machine's other jobs (a load average of about 240 on the others) | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle |

On x86-64 the build is for x86-64-v3 (`.cargo/config.toml`), the release profile (fat LTO, one
codegen unit), and on AArch64 for the target's baseline. A value is the median of criterion's 10
samples (its estimate in `estimates.json`). The polynomials and points are uniform from a fixed
seed, the context and the seeds are fixed bytes, and Greyhound's matrices come from 32 zero bytes.
The openings of the Sapphire Rapids and the Genoa were measured again, on new virtual machines with
the same processors and vCPUs, once the lanes of IFMA were aligned to cache lines (before, their
buffers' alignment followed the heap, and the samples of one opening spread over 27%), and their
other rows are from the first machines: two such machines can differ by a few percent (version
0.2.0's openings took 0.5 to 6% longer on the second Genoa than on the first, and within 1.5% of the
first on the second Sapphire Rapids).

The sumcheck's rounds over the pairs of a row run several pairs at a time (`kafes_math::lanes`):
with AVX-512 IFMA on the Sapphire Rapids and the Genoa, which admits every modulus here, in doubles
with AVX2 on the EPYC Milan and with NEON on the two AArch64 processors. The products in
*R*<sub>*q*</sub> take the transforms of kafes-math in the processor's widest instructions, and the
tail's LaBRADOR proof the AVX-512 kernels of jali 0.4.1 (in kafes-greyhound 0.2.2) where present.

## Results

The choices and the sizes of commitments and proofs, the same on every machine (the bench prints
them). Without a tail, at the choices of `HachiChoices::derive`:

| level | *q* | *K* | variables | *d*, *b*, ω, *n*<sub>A</sub> | iterations | commitment | proof |
|---|---|---|---|---|---|---|---|
| 128 | 2<sup>32</sup> − 99 | 8 | 16 | 256, 16, 24, 5 | 1 | 1,032 B | 540,880 B |
| 128 | 2<sup>32</sup> − 99 | 8 | 20 | 256, 16, 24, 6 | 1 | 1,032 B | 2,115,088 B |
| 128 | 2<sup>48</sup> − 59 | 4 | 16 | 128, 4, 31, 6 | 1 | 776 B | 531,200 B |
| 128 | 2<sup>48</sup> − 59 | 4 | 20 | 256, 16, 24, 4 | 2 | 1,544 B | 1,079,568 B |
| 100 | 2<sup>32</sup> − 99 | 4 | 16 | 256, 32, 17, 4 | 1 | 1,032 B | 342,064 B |
| 100 | 2<sup>32</sup> − 99 | 4 | 20 | 256, 16, 18, 5 | 2 | 1,032 B | 1,069,256 B |

With the Greyhound tail, at the choices and tail of `GreyhoundTail::derive`, whose commitments
differ from the ones above where the choices do (the last column compares the proofs):

| level | *q* | *K* | variables | *d*, *b*, ω, *n*<sub>A</sub> | iterations, last table | commitment | proof | times smaller |
|---|---|---|---|---|---|---|---|---|
| 128 | 2<sup>32</sup> − 99 | 8 | 16 | 256, 8, 23, 4 | 1, 2<sup>21</sup> | 1,032 B | 82,336 B | 6.6 |
| 128 | 2<sup>32</sup> − 99 | 8 | 20 | 256, 8, 24, 5 | 1, 2<sup>23</sup> | 1,032 B | 87,560 B | 24.2 |
| 128 | 2<sup>48</sup> − 59 | 4 | 16 | 128, 4, 31, 6 | 1, 2<sup>21</sup> | 776 B | 80,248 B | 6.6 |
| 128 | 2<sup>48</sup> − 59 | 4 | 20 | 256, 8, 24, 4 | 1, 2<sup>23</sup> | 1,544 B | 87,360 B | 12.4 |
| 100 | 2<sup>32</sup> − 99 | 4 | 16 | 256, 4, 17, 4 | 1, 2<sup>21</sup> | 1,032 B | 67,464 B | 5.1 |
| 100 | 2<sup>32</sup> − 99 | 4 | 20 | 256, 8, 18, 4 | 1, 2<sup>22</sup> | 1,032 B | 72,472 B | 14.8 |

On every machine the tests also find the pinned digests of commitments and proofs at fixed inputs
(`tests/pcs.rs` and the other suites), the same bytes, and the sumcheck's lanes of every width, with
each instruction set of the machine, give the sums of the pairs one by one (`sumcheck::tests`).

Version 0.3.0 changed the choices of six of these twelve openings (`docs/security.md`, "The shape
of the reduced basis"), and the Module-SIS check of the rules. Those openings and the rules were
measured again for 0.3.0 on the EPYC Milan only, on core 60 (the cells marked 0.3.0, the faster of
two runs, below in "Version 0.3.0's choices against 0.2.0's"), and the other machines' cells of
those rows are not measured. The other cells are those of the code before 0.3.0 (0.2.1 in
`Cargo.toml`, never published, at 0.2.0's choices), which proves, verifies and commits as 0.3.0
does at the same choices.

**Proving:**

| prove | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 2.802 s (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 11.62 s | 9.056 s | 11.84 s | 12.95 s | 24.91 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 771.2 ms | 545.7 ms | 459.8 ms | 698.8 ms | 1.336 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 6.852 s (0.3.0) | not measured | not measured | not measured | not measured |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 1.175 s | 634.1 ms | 558.5 ms | 1.297 s | 2.313 s |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 6.261 s (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables, with the tail | 3.346 s | 1.937 s | 1.847 s | 3.233 s | 6.509 s |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables, with the tail | 10.26 s (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables, with the tail | 1.923 s | 969.0 ms | 844.9 ms | 1.961 s | 3.998 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables, with the tail | 5.696 s (0.3.0) | not measured | not measured | not measured | not measured |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables, with the tail | 1.347 s (0.3.0) | not measured | not measured | not measured | not measured |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables, with the tail | 2.842 s | 1.613 s | 1.404 s | 2.774 s | 5.567 s |

**Verifying:**

| verify | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 234.0 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 946.4 ms | 718.2 ms | 512.8 ms | 937.8 ms | 1.801 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 313.4 ms | 232.0 ms | 169.8 ms | 306.4 ms | 578.5 ms |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 343.6 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 72.80 ms | 46.44 ms | 35.42 ms | 67.72 ms | 131.3 ms |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 310.4 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables, with the tail | 797.9 ms | 376.0 ms | 335.3 ms | 776.9 ms | 1.463 s |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables, with the tail | 1.566 s (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables, with the tail | 726.3 ms | 351.0 ms | 313.5 ms | 693.2 ms | 1.402 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables, with the tail | 1.382 s (0.3.0) | not measured | not measured | not measured | not measured |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables, with the tail | 506.6 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables, with the tail | 726.4 ms | 332.4 ms | 291.0 ms | 720.5 ms | 1.388 s |

**Committing:**

| commit | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 97.95 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 1.373 s | 1.105 s | 830.1 ms | 1.500 s | 2.747 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 184.8 ms | 148.9 ms | 101.5 ms | 191.7 ms | 348.1 ms |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 856.7 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 46.35 ms | 33.21 ms | 22.90 ms | 47.60 ms | 87.18 ms |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 643.4 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables, with the tail | 82.41 ms | 61.56 ms | 46.07 ms | 88.50 ms | 160.6 ms |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables, with the tail | 969.0 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables, with the tail | 185.5 ms | 148.5 ms | 101.0 ms | 190.4 ms | 350.6 ms |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables, with the tail | 1.107 s (0.3.0) | not measured | not measured | not measured | not measured |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables, with the tail | 63.46 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables, with the tail | 453.4 ms | 393.8 ms | 257.9 ms | 501.9 ms | 896.4 ms |

**The rules** (`HachiChoices::derive`, and `GreyhoundTail::derive` with the tail's matrices), once
per size and modulus, which stored choices skip:

| the rule | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 91.92 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 66.74 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 125.1 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 114.0 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 93.23 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 85.04 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables, with the tail | 3.063 s (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables, with the tail | 3.077 s (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables, with the tail | 2.761 s (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables, with the tail | 2.740 s (0.3.0) | not measured | not measured | not measured | not measured |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables, with the tail | 2.332 s (0.3.0) | not measured | not measured | not measured | not measured |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables, with the tail | 2.287 s (0.3.0) | not measured | not measured | not measured | not measured |

**What the tail changes.** It makes the proofs 5.1 to 24 times smaller, the more so for larger
polynomials, whose iterations stop near the same table size without a tail (`docs/parameters.md`).
On the EPYC Milan column, which mixes 0.3.0's measurements with those of the choices that did not
change, proving 2<sup>20</sup> coefficients takes 0.45 to 0.88 times as long with the tail as
without it, and proving 2<sup>16</sup> coefficients 1.15 to 2.49 times as long. Verification takes
1.65 to 6.96 times as long with the tail: it adds Greyhound's verifier, whose time is mostly jali's
LaBRADOR verification (kafes-greyhound's `docs/performance.md`).

**128 bits at a 32-bit modulus.** *K* = 8 costs the most without a tail: proving 2<sup>20</sup>
coefficients takes 11.62 s on the EPYC Milan and 11.84 s on the Genoa, and the proof is 2.1 MB.
With the tail, which takes *K* = 8 from kafes-greyhound 0.2.1, it takes 10.26 s on the EPYC Milan
with 0.3.0's choices, and the proof is 88 KB. A 48-bit modulus with *K* = 4 proves the same size
with the tail in 5.70 s, with a proof of 87 KB.

No build for baseline x86-64 was measured here. The sumcheck's lanes and the products of kafes-math
choose their instructions at run time, and kafes-math's products run as fast in such a build (its
`docs/performance.md`), but in such a build the LaBRADOR of jali 0.4.1, in the tail, proved half as
fast on a processor without AVX-512 (the `docs/performance.md` of kafes-greyhound 0.2.2).

## Version 0.3.0's choices against 0.2.0's

The bench of the code before 0.3.0, whose choices are 0.2.0's, and the bench of this version, on
core 60 of the EPYC Milan (one thread, `RAYON_NUM_THREADS=1`, at nice 19, while the machine's other
cores ran other jobs at a load average of 170 to 270), run alternately, three runs of each, each run
measuring the openings whose choices changed and the twelve rules. The first run of 0.3.0 met a full
disk, so a value is the faster of the last two runs' medians of each version (criterion's
estimates). The choices on each side are those of the tables above and of `docs/security.md`.

| | 0.2.0's choices | 0.3.0's choices | ratio |
|---|---|---|---|
| commit, 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 115.8 ms | 97.95 ms | 0.85 |
| prove, 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 2.742 s | 2.802 s | 1.02 |
| verify, 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 277.0 ms | 234.0 ms | 0.84 |
| commit, 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 1.105 s | 856.7 ms | 0.78 |
| prove, 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 7.074 s | 6.852 s | 0.97 |
| verify, 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 423.9 ms | 343.6 ms | 0.81 |
| commit, 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 549.9 ms | 643.4 ms | 1.17 |
| prove, 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 3.811 s | 6.261 s | 1.64 |
| verify, 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 327.6 ms | 310.4 ms | 0.95 |
| commit, 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables, with the tail | 791.1 ms | 969.0 ms | 1.22 |
| prove, 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables, with the tail | 9.566 s | 10.26 s | 1.07 |
| verify, 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables, with the tail | 1.465 s | 1.566 s | 1.07 |
| commit, 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables, with the tail | 1.498 s | 1.107 s | 0.74 |
| prove, 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables, with the tail | 5.643 s | 5.696 s | 1.01 |
| verify, 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables, with the tail | 1.353 s | 1.382 s | 1.02 |
| commit, 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables, with the tail | 83.18 ms | 63.46 ms | 0.76 |
| prove, 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables, with the tail | 1.345 s | 1.347 s | 1.00 |
| verify, 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables, with the tail | 484.8 ms | 506.6 ms | 1.04 |
| the rule, 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 151.0 ms | 91.92 ms | 0.61 |
| the rule, 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 130.9 ms | 66.74 ms | 0.51 |
| the rule, 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 173.8 ms | 125.1 ms | 0.72 |
| the rule, 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 164.8 ms | 114.0 ms | 0.69 |
| the rule, 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 143.3 ms | 93.23 ms | 0.65 |
| the rule, 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 140.4 ms | 85.04 ms | 0.61 |
| the rule with the tail, 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 3.487 s | 3.063 s | 0.88 |
| the rule with the tail, 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 3.359 s | 3.077 s | 0.92 |
| the rule with the tail, 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 3.151 s | 2.761 s | 0.88 |
| the rule with the tail, 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 2.793 s | 2.740 s | 0.98 |
| the rule with the tail, 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 2.675 s | 2.332 s | 0.87 |
| the rule with the tail, 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 2.551 s | 2.287 s | 0.90 |

Proving with 0.3.0's choices takes 0.97 to 1.07 times as long as with 0.2.0's, but at 100 bits,
2<sup>32</sup> − 99 and 20 variables without the tail, where the taller **A** and the base 16 of
the new choices (256, 16, 18, 5 against 256, 4, 18, 3) make proving 1.64 times as long. With the
tail, which is how 2<sup>20</sup> coefficients are best opened, that setting keeps its choices.
The rules were measured again with the final list of costed instances, in two more alternating
runs of each version, of the rules alone (the openings' runs had a list from before the loop
ended, with the same choices), and the table gives those. The rules take 0.51 to 0.72 times as long without the tail
and 0.87 to 0.98 times with it. This was not profiled: a level now reads the few costed instances
that no other one covers, where 0.2.0 interpolated a table and compared the sixteenth power of
each bound in big integers.

## Against version 0.2.0

A profiling driver of the openings (16 and 20 variables, without a tail), built from version 0.2.0
and from the code before 0.3.0 with the same flags (x86-64-v3 on x86-64, the baseline on AArch64),
one thread pinned to a core, the faster of two runs each, on each machine, at 0.2.0's choices (0.3.0
changes them at 100 bits for 20 variables, above) and with the code that 0.3.0 runs for them:

| prove, one thread | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 2.41 s → 1.21 s, 2.0× | 1.58 s → 634 ms, 2.5× | 1.57 s → 572 ms, 2.8× | 1.55 s → 1.30 s, 1.2× | 3.87 s → 2.35 s, 1.6× |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 7.04 s → 2.95 s, 2.4× | 5.65 s → 2.24 s, 2.5× | 4.94 s → 2.95 s, 1.7× | 4.49 s → 3.23 s, 1.4× | 8.21 s → 6.19 s, 1.3× |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 1.02 s → 814 ms, 1.2× | 718 ms → 557 ms, 1.3× | 652 ms → 473 ms, 1.4× | 868 ms → 704 ms, 1.2× | 1.58 s → 1.34 s, 1.2× |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 5.70 s → 4.44 s, 1.3× | 4.18 s → 3.17 s, 1.3× | 3.80 s → 2.59 s, 1.5× | 4.55 s → 3.92 s, 1.2× | 8.77 s → 7.25 s, 1.2× |

Openings take 1.2 to 2.8 times less time. In version 0.2.0, profiled with `perf` on one thread of
the EPYC Milan, the sumcheck took about two thirds of the time at 32 bits (*K* = 8, and 100 bits at
16 variables, whose base is 32) and a quarter at 48 bits, where the products in *R*<sub>*q*</sub>
took more. The gains follow these shares. At 32 bits and 16 variables they are smallest on the two
AArch64 processors, whose NEON registers hold two doubles, against four with AVX2 and eight with
AVX-512 (a likely reason, not profiled there). Version 0.2.0 ran the sumcheck one pair at a time in
Montgomery's form with 128-bit products.

The setup, the rule and the matrices (`HachiPcs::new`), on core 62 of the EPYC Milan, the faster of
two runs each, at the three settings with 16 and 20 variables: without the tail 1.44 s to 2.27 s in
version 0.2.0 and 138 ms to 190 ms now, 8.5 to 12.6 times less, since the candidates' rings share
their multiplication plans (kafes-math), whose tables version 0.2.0 made per candidate with a
modular power per entry. With the tail 5.08 s to 7.31 s and 2.81 s to 3.72 s, 1.6 to 2.2 times less:
most of that rule prices the candidates with Greyhound's sizes, whose rule runs jali's planner,
unchanged.

## Threads

On a Genoa with 16 vCPUs (AMD EPYC 9B14, 8 cores with two threads each), the profiling driver at
20 variables, the second of two runs, with `RAYON_NUM_THREADS` threads, at 0.2.0's choices
(0.3.0 changes those of the first and the last setting, above):

| 2<sup>20</sup> coefficients | 1 thread | 2 threads | 4 threads | 8 threads | 16 threads |
|---|---|---|---|---|---|
| prove, 100 bits, 2<sup>32</sup> − 99, *K* = 4 | 2.48 s | 1.28 s | 724 ms | 524 ms | 586 ms |
| verify | 203 ms | 118 ms | 78 ms | 64 ms | 65 ms |
| prove, 128 bits, 2<sup>32</sup> − 99, *K* = 8 | 11.81 s | 6.20 s | 3.01 s | 1.56 s | 1.38 s |
| verify | 556 ms | 298 ms | 169 ms | 112 ms | 126 ms |
| prove, 100 bits, 2<sup>32</sup> − 99, *K* = 4, with the tail | 1.43 s | 853 ms | 559 ms | 416 ms | 416 ms |
| verify | 316 ms | 238 ms | 195 ms | 180 ms | 184 ms |
| prove, 128 bits, 2<sup>48</sup> − 59, *K* = 4, with the tail | 2.90 s | 1.67 s | 1.08 s | 807 ms | 784 ms |
| verify | 597 ms | 435 ms | 351 ms | 312 ms | 313 ms |

Without the tail, proving at *K* = 8 takes 7.6 times less time on 8 threads than on one, and 8.5
times less on 16, the cores' second threads included. At *K* = 4 it takes 4.7 times less on 8
threads, and more on 16 (586 ms against 524 ms). With the tail, whose LaBRADOR proof divides its
work less (`kafes-greyhound`'s `docs/performance.md`), proving takes 3.4 times less on 8 threads.
