# kafes-transcript: Security

Part of the documentation of kafes-transcript, whose
[README](https://github.com/etairi/kafes/blob/main/transcript/README.md) gives the overview. The
crate has not been audited.

## What it is for

A Fiat–Shamir transcript turns a public-coin protocol into a non-interactive one: the prover and
the verifier absorb the same public data in the same order and derive the same challenges. The
proof of soundness of such a protocol models the hash as a random oracle. This crate provides
the hashing, and its guarantee is domain separation: two different histories of operations reach
the same state only through a collision of SHAKE128.

## Domain separation

The state is 32 bytes. Every operation replaces it by the first 32 bytes of SHAKE128 of the
state, the operation's name and the operation's fields, each name and field preceded by its
length as eight bytes (`LE64`). So a hash input determines the state, the operation and every
field, and the inputs of two different histories differ:

- **Protocols and versions.** `Transcript::new(domain)` starts from the all-zero state with the
  operation `KAFES-v1` (`TAG`) and the field `domain`. Use one domain per protocol and version,
  as kafes-greyhound does (`kafes-greyhound/v1`, `kafes-greyhound/v1/tail`).
- **Labels and messages.** A message is absorbed with its label, both framed, so bytes cannot
  move between a label and a message, nor between two messages.
- **Operations.** Each kind of operation has its own name: `message` (for `append_message`,
  `append_message_parts`, which absorbs its parts as one message, and `append_u64`, which absorbs
  `LE64` of the value as the message), `attempt`, `fork`, `challenge` and `challenge_u64_below`.
  So no message imitates an attempt number, a fork or a challenge.
- **Lengths of challenges.** `challenge_bytes` absorbs the length it squeezes, so a challenge of
  one length is not a prefix of a challenge of another.
- **Ratchets.** A challenge comes from the same SHAKE128 output as the next state (bytes 0 to 31
  are the state, the challenge follows), so the state after a challenge depends on it, and two
  challenges with the same label in a row differ.
- **Forks.** `fork(label)` gives a child whose state is the operation `fork` on the parent's, so
  forks with distinct labels and the parent's continuation never share a state.
- **Attempts.** For Fiat–Shamir with aborts, `append_attempt(i)` on a clone of the transcript
  separates the attempts, with its own operation name.

Two histories reach one state only if SHAKE128 collides on 256-bit outputs, which takes about
2<sup>128</sup> work. This is the standard argument for framed hashing, not a proof here: in the
random oracle model the states and challenges of distinct histories are independent and uniform.

## What it does not do

- **Secrets.** The transcript absorbs public data only, its state is not secret, and `Debug`
  shows it. Do not absorb secrets: nothing here hides them or runs in constant time.
- **Order.** Prover and verifier must perform the same operations in the same order. The
  transcript cannot tell that a protocol absorbs everything the soundness argument needs (the
  statement, the public parameters and every prover message before each challenge): that is the
  protocol's job.
- **Security beyond 128 bits.** SHAKE128 has a 256-bit capacity: about 128 bits of security
  against collisions and preimages.

## Challenges

- `challenge_bytes` and `challenge_seed` return SHAKE128 output.
- `challenge_u64_below(n)` is exactly uniform in [0, *n*): it masks 8-byte words of the output
  to the bit length of *n* − 1 and returns the first below *n*. A word passes with probability
  above 1/2.
- For structured challenges, seed a PRG with `challenge_seed` (kafes-sampling's `ShakePrg`).

## Known answers

`tests/fixtures/gen_kat.py` reimplements the transcript with Python's `hashlib.shake_128`, and
the tests compare every operation's state and output with it (`docs/testing.md`).

## Reporting a vulnerability

See [SECURITY.md](https://github.com/etairi/kafes/blob/main/SECURITY.md): private vulnerability
reporting on GitHub.
