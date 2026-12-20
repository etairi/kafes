# kafes-sampling

Samplers for lattice-based proofs, used by the [kafes](https://github.com/etairi/kafes) crates.

- `prg`: a SHAKE128 PRG with length-framed domain separation (`ShakePrg`).
- `uniform`: exact uniform samplers by rejection, for ranges, Z_q and short vectors.
- `l1ball`: exactly uniform challenges from the l1 ball of ring elements.
- `matrix`: public matrices over R_q expanded from a seed, entry by entry.
- `rej`: rejection sampling, uniform variant, with the exact acceptance probability.
- `gauss`: discrete Gaussians over the integers centred at 0, from certified tables.

The known-answer tests and the Gaussian tables come from independent Python and Sage scripts in
`tests/fixtures/`.

## License

MIT ([LICENSE](LICENSE)).
