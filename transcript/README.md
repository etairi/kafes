# kafes-transcript

A framed, domain-separated Fiat-Shamir transcript on SHAKE128 for the
[kafes](https://github.com/etairi/kafes) crates: labelled absorption of messages, challenges
squeezed with a ratchet, and the 32-byte state for test vectors. The known-answer tests come from
an independent Python implementation on `hashlib.shake_128` (`tests/fixtures/gen_kat.py`).

## License

MIT ([LICENSE](LICENSE)).
