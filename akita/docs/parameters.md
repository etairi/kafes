# kafes-akita: Parameters

Part of the documentation of kafes-akita, whose
[README](https://github.com/etairi/kafes/blob/main/akita/README.md) gives the overview.

**Levels are pending.** This version has no parameter rule and no security level: every
schedule is the caller's, and no schedule carries a security claim, the ones of the examples and
the tests included, which are chosen for speed.

## What a schedule fixes

A `Schedule` gives the root polynomial's number of variables ℓ<sub>0</sub>, the base *b* of the
root's digits, one `Level` per fold and the `Terminal`. A level fixes the shape of the
commitment that its fold opens (*d*<sub>A</sub>, *n*<sub>A</sub>, the block length *M*, the
opening base *b*<sub>1</sub>, *d*<sub>B</sub>, *n*<sub>B</sub>, the slices *S*<sub>B</sub>, and
whether the level is compressed) and the fold's own parameters (the family of the fold
challenges, the response base *b*<sub>*z*</sub> and depth δ<sub>*f*</sub>, *d*<sub>D</sub>,
*n*<sub>D</sub>, the quotient base, the range *b*<sup>⋆</sup> of the successor witness and the
nonces *N*<sub>try</sub>). The terminal fixes **A**<sub>term</sub>, its blocks, its challenges,
the bound β on its response and its nonces. The compression maps have the shapes of the paper's
Table 10 for *q* = 2<sup>32</sup> − 99: rank one at ring degrees 64 and 32, on images of at most
2048 residues.

## What `Schedule::check` checks

That this version can run the schedule, and that the integers of the protocol mean what the
relation needs: ring degrees that are powers of two in range and divide *d*<sub>A</sub> where the
paper requires it, families at the degree of their ring, *b*<sup>⋆</sup> ∈ {4, 8, 16, 32, 64} with
every carried digit base a power of two at most *b*<sup>⋆</sup>, the root's base a power of two in
[2, 2<sup>32</sup>], response digits in [1, 32], the certified response envelope of Eq. (77) and
the terminal's bound below *q*/2, sums of every response that fit `i64`, compressed images of at
most 2048 residues, at most 2<sup>16</sup> relation rows, and sizes that fit `usize`. None of
these is a security condition.

## What a rule will need

As for the other kafes schemes, a rule will give a set of 128 bits, the default, and one of 100
bits, with the hardness of every Module-SIS instance from the Lattice Estimator:

- the instances of every fold, **A** at the collision radius of Eq. (50), **B** and **D** at
  *b*<sup>⋆</sup> − 1, the compression maps at 1, and **A**<sub>term</sub>
  ([docs/security.md](https://github.com/etairi/kafes/blob/main/akita/docs/security.md),
  "Assumptions"), with a table of the estimator that reaches the rank-one maps (64 and 32
  scalar rows), where kafes-hachi's table starts at 128 rows,
- the knowledge error of a whole opening, the paper's sum over levels (its Eqs. (183) to (194))
  in kafes' convention, at most 2<sup>−λ</sup>,
- for 128 bits, a field larger than 𝔽<sub>*q*<sup>4</sup></sub> at this *q* and challenge
  families of more than 2<sup>128</sup> elements: the ring switch of one level at
  *d*<sub>max</sub> = 2048 alone costs 2<sup>−116</sup> in a field of about 2<sup>128</sup>
  elements, so this profile can give the 100-bit set only.

The parameter sets will be listed here with the rule.
