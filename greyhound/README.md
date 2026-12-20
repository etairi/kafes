# kafes-greyhound

The polynomial commitment scheme Greyhound of Nguyen and Seiler (CRYPTO 2024, Cryptology ePrint
Archive 2024/1293), ported from the front end of the authors' C implementation
([lattice-dogs/labrador](https://github.com/lattice-dogs/labrador) at commit 8b6626b), with the
LaBRADOR proof of the reduced relation by [jali](https://crates.io/crates/jali).

A polynomial over Z_q of degree below 64l is committed to as l elements of
R_q = Z_q[X]/(X^64 + 1). An evaluation proof reduces the claim f(x) = y to LaBRADOR's principal
relation, which jali proves. The modulus is a runtime parameter: any prime q = 5 (mod 8) with
2^16 < q < 2^62.

The module `tail` commits to tables of small digits and proves several multilinear evaluation
claims over F_{q^K} with one LaBRADOR proof, as a tail for Hachi's openings.

Not zero knowledge, as the reference and jali's LaBRADOR. Variable time. The deviations from the
reference are documented in the crate documentation.

## Examples

```sh
cargo run --release -p kafes-greyhound --example greyhound -- LOG_DEGREE [Q] [REPS]
cargo run --release -p kafes-greyhound --example tail -- Q LAMBDA REPS VARS...
```

Both print their parameters, times and sizes. Their documentation describes the arguments.

## License

MIT ([LICENSE](LICENSE)). The crate contains code ported from the authors' C implementation,
which is licensed under the Apache License 2.0: see [NOTICE](NOTICE) and
[LICENSE-APACHE](LICENSE-APACHE).
