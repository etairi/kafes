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

on one thread (`RAYON_NUM_THREADS=1`) of each of five machines, without the tail:

| | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| processor | AMD EPYC Milan (`lscpu`: AMD EPYC-Milan Processor), a virtual machine with 128 vCPUs | Intel Xeon Platinum 8481C, a virtual machine with 8 vCPUs | AMD EPYC 9B14, a virtual machine with 8 vCPUs | Arm Neoverse V2 (CPU part 0xd4f), a virtual machine with 8 vCPUs | Ampere Altra, Neoverse N1 (CPU part 0xd0c), a virtual machine with 8 vCPUs |
| instructions | AVX2, FMA | AVX-512 with IFMA | AVX-512 with IFMA | NEON, SHA3, SVE2 | NEON |
| system | Linux 7.0 | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) |
| compiler | rustc 1.100.0 | rustc 1.100.1 | rustc 1.100.1 | rustc 1.100.1 | rustc 1.100.1 |
| core | 62, kept free of the machine's other jobs (a load average of about 240 on the others) | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle |

and with the tail, for version 0.3.1, on one thread pinned to one vCPU of each of five other
virtual machines with 8 vCPUs, the others idle, with Linux 6.1 (Debian 12) and rustc 1.101.0: an
AMD EPYC 7B13 (an EPYC Milan, with AVX2 and FMA) and the processors of the other four columns
above.

On x86-64 the build is for x86-64-v3 (`.cargo/config.toml`), the release profile (fat LTO, one
codegen unit), and on AArch64 for the target's baseline. A value is the median of criterion's 10
samples (its estimate in `estimates.json`). The polynomials and points are uniform from a fixed
seed, the context and the seeds are fixed bytes, and Greyhound's matrices come from 32 zero bytes.
Without the tail, the openings of the Sapphire Rapids and the Genoa were measured again, on new
virtual machines with the same processors and vCPUs, once the lanes of IFMA were aligned to cache
lines (before, their buffers' alignment followed the heap, and the samples of one opening spread
over 27%), and their other rows are from the first machines: two such machines can differ by a few
percent (version 0.2.0's openings took 0.5 to 6% longer on the second Genoa than on the first, and
within 1.5% of the first on the second Sapphire Rapids).

The sumcheck's rounds over the pairs of a row run several pairs at a time (`kafes_math::lanes`):
with AVX-512 IFMA on the Sapphire Rapids and the Genoa, which admits every modulus here, in doubles
with AVX2 on the EPYC Milan and with NEON on the two AArch64 processors. The products in
*R*<sub>*q*</sub> take the transforms of kafes-math in the processor's widest instructions. The
tail's LaBRADOR proof takes the kernels of jali-labrador 0.5.0 (through kafes-greyhound 0.3.0),
which it chooses at run time: for AVX-512 on the Sapphire Rapids and the Genoa, for AVX2 on the
EPYC Milan and for NEON on the two AArch64 processors. Version 0.3.0 took it from jali 0.4.1
(through kafes-greyhound 0.2.2), whose kernels were for AVX-512 only.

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

On every machine of the first table in "Method" the tests also find the pinned digests of
commitments and proofs at fixed inputs (`tests/pcs.rs` and the other suites), the same bytes, and
the sumcheck's lanes of every width, with each instruction set of the machine, give the sums of the
pairs one by one (`sumcheck::tests`).

**Without the tail.** Version 0.3.0 changed the choices of six of these twelve openings
(`docs/security.md`, "The shape of the reduced basis"), three of them without the tail, and the
Module-SIS check of the rules. Those three openings and the rules were measured again for 0.3.0 on
the EPYC Milan only, on core 60 (the cells marked 0.3.0, the faster of two runs, below in "Version
0.3.0's choices against 0.2.0's"), and the other machines' cells of those rows are not measured.
The other cells are those of the code before 0.3.0 (0.2.1 in `Cargo.toml`, never published, at
0.2.0's choices), which proves, verifies and commits without the tail as 0.3.0 and 0.3.1 do at the
same choices.

**Proving:**

| prove | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 2.802 s (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 11.62 s | 9.056 s | 11.84 s | 12.95 s | 24.91 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 771.2 ms | 545.7 ms | 459.8 ms | 698.8 ms | 1.336 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 6.852 s (0.3.0) | not measured | not measured | not measured | not measured |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 1.175 s | 634.1 ms | 558.5 ms | 1.297 s | 2.313 s |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 6.261 s (0.3.0) | not measured | not measured | not measured | not measured |

**Verifying:**

| verify | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 234.0 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 946.4 ms | 718.2 ms | 512.8 ms | 937.8 ms | 1.801 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 313.4 ms | 232.0 ms | 169.8 ms | 306.4 ms | 578.5 ms |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 343.6 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 72.80 ms | 46.44 ms | 35.42 ms | 67.72 ms | 131.3 ms |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 310.4 ms (0.3.0) | not measured | not measured | not measured | not measured |

**Committing:**

| commit | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 97.95 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 1.373 s | 1.105 s | 830.1 ms | 1.500 s | 2.747 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 184.8 ms | 148.9 ms | 101.5 ms | 191.7 ms | 348.1 ms |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 856.7 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 46.35 ms | 33.21 ms | 22.90 ms | 47.60 ms | 87.18 ms |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 643.4 ms (0.3.0) | not measured | not measured | not measured | not measured |

**The rules** (`HachiChoices::derive`), once per size and modulus, which stored choices skip:

| the rule | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 91.92 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 66.74 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 125.1 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 114.0 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 93.23 ms (0.3.0) | not measured | not measured | not measured | not measured |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 85.04 ms (0.3.0) | not measured | not measured | not measured | not measured |

**With the tail.** Version 0.3.1, on the machines of the tail (above in "Method"), every opening and
rule, the second of two runs (below in "Version 0.3.1's tail against 0.3.0's", where 0.3.0 has the
same choices, commitments and proofs). The rule is `GreyhoundTail::derive`, the tail's matrices
included, once per size and modulus:

| prove, with the tail | EPYC 7B13 | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 1.939 s | 1.883 s | 1.774 s | 2.339 s | 4.522 s |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 6.889 s | 6.456 s | 6.208 s | 8.284 s | 16.40 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 919.6 ms | 883.8 ms | 769.8 ms | 979.1 ms | 1.865 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 3.317 s | 3.007 s | 2.612 s | 3.665 s | 7.167 s |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 693.5 ms | 681.4 ms | 588.9 ms | 760.4 ms | 1.466 s |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 1.728 s | 1.585 s | 1.359 s | 1.923 s | 3.715 s |

| verify, with the tail | EPYC 7B13 | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 314.0 ms | 346.0 ms | 302.6 ms | 406.5 ms | 612.7 ms |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 691.6 ms | 672.5 ms | 625.0 ms | 842.6 ms | 1.300 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 268.1 ms | 285.2 ms | 266.7 ms | 320.4 ms | 535.5 ms |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 497.9 ms | 541.1 ms | 505.0 ms | 617.1 ms | 1.007 s |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 197.9 ms | 207.5 ms | 195.9 ms | 245.8 ms | 407.3 ms |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 296.7 ms | 315.7 ms | 289.5 ms | 378.5 ms | 611.6 ms |

| commit, with the tail | EPYC 7B13 | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 59.33 ms | 62.76 ms | 45.93 ms | 81.43 ms | 158.1 ms |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 708.8 ms | 842.6 ms | 559.1 ms | 1.013 s | 1.874 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 132.0 ms | 146.1 ms | 103.2 ms | 179.5 ms | 343.8 ms |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 796.5 ms | 936.8 ms | 612.3 ms | 1.230 s | 2.230 s |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 46.55 ms | 46.75 ms | 33.02 ms | 62.70 ms | 119.7 ms |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 331.2 ms | 394.2 ms | 255.4 ms | 479.9 ms | 873.2 ms |

| the rule, with the tail | EPYC 7B13 | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 2.469 s | 2.341 s | 2.108 s | 1.916 s | 3.040 s |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 2.464 s | 2.304 s | 2.074 s | 1.899 s | 3.020 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 2.201 s | 2.096 s | 1.885 s | 1.716 s | 2.752 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 2.197 s | 2.079 s | 1.868 s | 1.712 s | 2.757 s |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 1.876 s | 1.766 s | 1.599 s | 1.427 s | 2.282 s |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 1.838 s | 1.728 s | 1.564 s | 1.395 s | 2.242 s |

**What the tail changes.** It makes the proofs 5.1 to 24 times smaller, the more so for larger
polynomials, whose iterations stop near the same table size without a tail (`docs/parameters.md`).
Version 0.3.1's openings without the tail were measured on a second EPYC 7B13 with 8 vCPUs, in the
same way (two runs of each version, alternately, the second run here), at the choices of
`HachiChoices::derive`, which differ from the tail's where the tables of choices above show it,
and in parentheses the time with the tail over the time without it:

| EPYC 7B13, version 0.3.1 | prove without the tail | with the tail | verify without the tail | with the tail |
|---|---|---|---|---|
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 2.266 s | 1.939 s (0.86) | 171.7 ms | 314.0 ms (1.83) |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 9.310 s | 6.889 s (0.74) | 683.5 ms | 691.6 ms (1.01) |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 619.1 ms | 919.6 ms (1.49) | 225.2 ms | 268.1 ms (1.19) |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 5.439 s | 3.317 s (0.61) | 248.6 ms | 497.9 ms (2.00) |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 893.2 ms | 693.5 ms (0.78) | 48.14 ms | 197.9 ms (4.11) |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 4.946 s | 1.728 s (0.35) | 233.3 ms | 296.7 ms (1.27) |

Proving 2<sup>20</sup> coefficients takes 0.35 to 0.74 times as long with the tail as without it,
and proving 2<sup>16</sup> coefficients 0.78 to 1.49 times as long. Verification takes 1.01 to 4.11
times as long with the tail: it adds Greyhound's verifier, whose time is mostly jali-labrador's
LaBRADOR verification (kafes-greyhound's `docs/performance.md`).

**128 bits at a 32-bit modulus.** *K* = 8 costs the most without a tail: proving 2<sup>20</sup>
coefficients takes 9.310 s on the EPYC 7B13, and the proof is 2.1 MB. With the tail, which takes
*K* = 8 from kafes-greyhound 0.2.1, it takes 6.889 s there, and the proof is 88 KB. A 48-bit
modulus with *K* = 4 proves the same size with the tail in 3.317 s, with a proof of 87 KB.

No build for baseline x86-64 was measured here. The sumcheck's lanes, the products of kafes-math
and, since version 0.3.1, the kernels of jali-labrador in the tail choose their instructions at run
time. kafes-math's products run as fast in such a build (its `docs/performance.md`), and
kafes-greyhound 0.3.0 proves 6% and verifies 2% slower in such a build than in one for x86-64-v3,
on an EPYC 7B13, where with jali 0.4.1 it proved and verified half as fast (kafes-greyhound's
`docs/performance.md`).

## Version 0.3.1's tail against 0.3.0's

Version 0.3.1 takes kafes-greyhound 0.3.0, whose LaBRADOR comes from jali-labrador 0.5.0 in place
of jali 0.4.1, and keeps 0.3.0's choices. On each machine of the tail (above in "Method"), the
benchmarks with the tail of version 0.3.0 and of this version, each built from its own tree and
`Cargo.lock` (which also differ in keccak, 0.2.2 and 0.2.4), ran alternately, two runs of each.
Before them, an example that commits and opens with the tail at the bench's inputs, at the six
settings, found the same SHA-256 of every commitment and proof with both versions, and the same on
all five machines. The second run of 0.3.1 over the second run of 0.3.0, the least and the largest
ratio of the six settings:

| machine | prove | verify | commit | the rule |
|---|---|---|---|---|
| EPYC 7B13 (AVX2) | 0.62 to 0.88 | 0.50 to 0.63 | 0.98 to 1.00 | 1.00 to 1.01 |
| Xeon Sapphire Rapids (AVX-512) | 0.92 to 0.98 | 0.81 to 0.96 | 0.91 to 0.99 | 1.00 to 1.00 |
| EPYC Genoa (AVX-512) | 0.93 to 1.00 | 0.88 to 0.99 | 0.97 to 1.01 | 1.00 to 1.00 |
| Neoverse V2 (NEON) | 0.50 to 0.84 | 0.47 to 0.57 | 0.98 to 1.00 | 0.99 to 0.99 |
| Neoverse N1 (NEON) | 0.46 to 0.82 | 0.38 to 0.46 | 0.99 to 1.01 | 1.00 to 1.01 |

Proving with the tail runs Hachi's iterations down to the tail's table, and then Greyhound's proof
of the table, whose LaBRADOR is what changed. Without AVX-512, where jali 0.4.1 had no kernels,
proving takes 0.46 to 0.88 of 0.3.0's time and verifying 0.38 to 0.63, the least at 128 bits,
2<sup>48</sup> − 59 and 16 variables on each of the three machines, and the most at 128 bits,
2<sup>32</sup> − 99 and 20 variables, where Hachi's iterations take more of the time (a likely
reason, not profiled). With AVX-512 proving takes 0.92 to 1.00 of 0.3.0's time and verifying 0.81 to
0.99. Committing and the rule take the same time within the spread of the runs: 0.91 to 1.01 and
0.99 to 1.01 of 0.3.0's, where two runs of the same version commit up to 8.2% apart (at 16 variables
and *K* = 8 on the Sapphire Rapids). The first and second runs of each version prove within 1.9% and
verify within 5.2% of each other. Without the tail, on the second EPYC 7B13 (above in "What the tail
changes"), version 0.3.1 takes 0.97 to 1.04 of 0.3.0's time in every benchmark, where two runs of
the same version differ by up to 5.9%.

## Version 0.3.0's choices against 0.2.0's

The bench of the code before 0.3.0, whose choices are 0.2.0's, and the bench of version 0.3.0, on
core 60 of the EPYC Milan (one thread, `RAYON_NUM_THREADS=1`, at nice 19, while the machine's other
cores ran other jobs at a load average of 170 to 270), run alternately, three runs of each, each run
measuring the openings whose choices changed and the twelve rules, with the LaBRADOR of jali 0.4.1
in the tail on both sides. The first run of 0.3.0 met a full disk, so a value is the faster of the
last two runs' medians of each version (criterion's estimates). The choices on each side are those
of the tables above and of `docs/security.md`.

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
ended, with the same choices), and the table gives those. The rules take 0.51 to 0.72 times as
long without the tail and 0.87 to 0.98 times with it. This was not profiled: a level now reads the
few costed instances that no other one covers, where 0.2.0 interpolated a table and compared the
sixteenth power of each bound in big integers.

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
(0.3.0 changes those of the first and the last setting, above), with the LaBRADOR of jali 0.4.1 in
the tail:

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
