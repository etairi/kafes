# Changelog

All notable changes to this crate are listed here. The crate follows [semantic
versioning](https://semver.org). Before 1.0, a minor version may break the API.

## [Unreleased]

The first version, to be released as 0.1.0. It needs kafes-math 0.1.2, kafes-sampling 0.1.2 and
kafes-transcript 0.1.2. No schedule carries a security claim yet.

### Added

- Akita (Dao, Bodaghi, Khajehpour, Vitto, Badakhshan, Georghiades, Liu, Zhang and Thaler,
  Cryptology ePrint Archive 2026/1983) at the 32-bit profile of the paper's evaluation, *q* =
  2<sup>32</sup> − 99 and *k* = 4: commitments to multilinear polynomials over
  𝔽<sub>*q*</sub> and openings at points of 𝔽<sub>*q*<sup>4</sup></sub>, proved and verified end to
  end on schedules of one or more folds (`Schedule`, `Level`, `Terminal`, `Akita`).
- The setup as prefix views of one stream of uniform residues expanded from a 32-byte seed by
  SHAKE128 (Section 4.3), and the two-tier commitment with a ring degree per matrix and a sliced
  outer commitment (Section 4.5).
- The folds of Section 5 with the evaluation-trace opening: the tensor reduction, the partial
  evaluations bound by **D**, the sparse fold challenges of Section 3.2 with their exact family
  sizes and the operator-norm filter of App. H.1, the response with its digits, the successor
  witness committed, the digit range check by a product tree (Section 6.1), the ring relation by
  the quotient lift (Section 7.3) and the fused sum-check of degree 3 (Section 7.4).
- The terminal of Section 8.2, which reveals the partials and the response and checks them.
- Compression (Sections 2.7 and 4.5, App. G, Table 10, `Level::compressed`): the outer image of a
  level's commitment and its opening image, through two binary maps each at ring degrees 64 and
  32, so that a commitment and an opening payload take 32 residues, 128 bytes, with the chains'
  rows in the fold's relation and the binariness term of Remark 6.2 in the fused sum-check.
- Canonical encodings of commitments and proofs (`Akita::commitment_to_bytes`,
  `Akita::proof_to_bytes` and their inverses), whose counts and widths the schedule fixes.
- Checks of the schedule (`Schedule::check`): structural conditions, the certified response
  envelope of Eq. (77) and the terminal's bound below *q*/2, responses whose sums fit `i64`, and
  sizes in checked arithmetic.
- The feature `parallel`, on by default: Rayon's threads. Without it everything runs on the
  calling thread, with the same results.
- `docs/security.md`, `docs/encodings.md`, `docs/testing.md` and `docs/parameters.md`.
