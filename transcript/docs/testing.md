# kafes-transcript: Testing

Part of the documentation of kafes-transcript, whose
[README](https://github.com/etairi/kafes/blob/main/transcript/README.md) gives the overview.

## What is tested

* **Known answers** (`tests/kat.rs`): the cases of `tests/fixtures/kat.json`, replayed operation by
  operation, with the state compared after every operation and every challenge output.
* **Properties** (`tests/properties.rs`): framing, the separation of operations, forks, the
  attempt counter, a change of the statement reaching every challenge, ratcheting, and exact
  small-range challenges. "Every challenge changes" is checked on 32-byte challenges and on `u64`
  challenges with *n* = 2<sup>64</sup> − 1, where an accidental equality has probability
  2<sup>−64</sup> or less.

## Where the known answers come from

`tests/fixtures/gen_kat.py` reimplements the transcript in Python on `hashlib.shake_128`
(OpenSSL) and writes `tests/fixtures/kat.json`, with the versions of Python and OpenSSL it ran
on:

```sh
python3 transcript/tests/fixtures/gen_kat.py
```

## Running

```sh
cargo test -p kafes-transcript
```

The tests include the README's examples, as doctests. The benchmarks are in `benches/` and their
numbers in `docs/performance.md`.
