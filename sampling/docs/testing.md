# kafes-sampling: Testing

Part of the documentation of kafes-sampling, whose
[README](https://github.com/etairi/kafes/blob/main/sampling/README.md) gives the overview.

## What is tested

* **Known answers** (`tests/kat.rs`): the PRG and every sampler, the Gaussian included, against
  `tests/fixtures/kat.json`. Besides the values, each case checks the number of 64-bit words read
  and the next word of the stream, so that the consumption of the stream matches too.
* **Uniform samplers** (`tests/uniform.rs`): the rejection rule on scripted words (every masked
  value of small ranges, and the edges of large ones), the ranges and errors, prefix consistency,
  and chi-square tests on real streams.
* **Challenges** (`tests/l1ball.rs`, and the unit tests of `src/l1ball/tests.rs`): |*C*| against
  brute force and the Delannoy recurrence, membership and errors, chi-square tests of both
  samplers for tiny (*d*, ω), and an enumeration of every sequence of draws, which shows the
  samplers' output exactly uniform for the parameters listed, given exact uniform draws.
* **Seeded matrices** (`tests/matrix.rs`): one stream per entry in row-major order, residues, and
  the separation of seeds and domains, and the streams in lockstep (`ShakePrgLanes`) against
  `ShakePrg`, block by block, for one to nine streams.
* **Rejection sampling** (`tests/rej.rs`, and the unit tests of `src/rej/tests.rs`): Rej by
  exhaustive enumeration of all masks at tiny (*N*, γ, β<sub>1</sub>), its failure at
  ‖**v**‖<sub>∞</sub> = β<sub>1</sub> + 1, the exact acceptance probability, SimRej's exact output
  distribution against Rej's for every **v**, and
  chi-square tests with real randomness. `src/rej/log2_tests.rs` checks the logarithm of the
  acceptance probability against SageMath's MPFR.
* **Discrete Gaussians** (`tests/gauss.rs`): the tables' pinned digests and shape, chi-square
  tests against the distribution each table defines, the documented rule of a try, and the
  distribution and moments of wide samples.

The chi-square tests use fixed seeds and the threshold 1 − 10<sup>−4</sup> (`tests/common/mod.rs`), so
every run checks the same samples.

## Where the known answers come from

* `tests/fixtures/gen_kat.py` computes `tests/fixtures/kat.json` with Python's
  `hashlib.shake_128` and a transcription of the documented byte-level rules:
  `python3 sampling/tests/fixtures/gen_kat.py`.
* `tests/fixtures/gauss_tables.py` computes the tables of `src/gauss_tables.rs` from their
  definition: `sage -python sampling/tests/fixtures/gauss_tables.py --check` compares them with
  the file, and `--digest` prints the digests that the tests pin.
  `tests/fixtures/gauss_check.sage` checks the tables and the sign-bit construction independently.
* `tests/fixtures/log2_ratio.sage` computes the reference values of `src/rej/log2_tests.rs`.

## Running

```sh
cargo test -p kafes-sampling
```

The tests include the README's examples, as doctests. The benchmarks are in `benches/` and their
numbers in `docs/performance.md`.
