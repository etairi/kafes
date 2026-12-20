# kafes-math

Modulus-generic arithmetic for lattice-based proofs, the arithmetic of the
[kafes](https://github.com/etairi/kafes) crates.

- `zq`, `arith`, `montgomery`: Z_q for a runtime prime q < 2^63, and working representations
  (Montgomery's form and lazy reductions) for inner loops.
- `ring`, `rns`, `ntt`, `crt`, `fma`: R_q = Z_q[X]/(X^d + 1) with exact products through a
  residue number system of NTT primes and a CRT straight to residues modulo q.
- `decompose`: balanced gadget decompositions.
- `fqk`, `subfield`: F_{q^k} in the basis of Hachi (Nguyen, O'Rourke and Zhang, ePrint
  2026/156), the subfield R_q^H, its trace and the maps between field and ring.
- `nodes`: range polynomials at the nodes of a sumcheck round, by finite differences.

The subfield maps are checked against a Sage reference (`tools/subfield.py`) through the fixtures
that `tools/gen_fixtures.py` writes.

## License

MIT ([LICENSE](LICENSE)).
