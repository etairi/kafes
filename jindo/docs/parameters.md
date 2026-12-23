# kafes-jindo: Parameters

Part of the documentation of kafes-jindo, whose
[README](https://github.com/etairi/kafes/blob/main/jindo/README.md) gives the overview.

**This version has no security levels.** The levels of 128 bits (`Security::bits128()`, to be the
default) and 100 bits (`Security::bits100()`), and the rule `JindoParams::derive` that will pick the
parameters of the smallest commitment and proof at a level, come from Lattice Estimator tables of
Euclidean Module-SIS and of Module-LWE with wide uniform noise, which are in progress. Until then
`JindoParams::derive` refuses every input, and parameters are explicit values (`Choices`) that
`JindoParams::new` checks. The parameters of the tests and of the examples are toys.

## What `JindoParams::new` checks

The module documentation of `params` is the reference. In short:

- the field: *p* = *b*<sup>*k*</sup> + 1 prime, of 128 to 1024 bits, *b* even and *k* a power of
  two, and a ring degree *d*, a power of two from 64 to 4096, that *k* divides,
- the shape and the ranks within their ranges, *q* and *q*<sub>*o*</sub> products of one to eight
  distinct NTT primes ≡ 1 (mod 2*d*) below 2<sup>62</sup>,
- σ a multiple of 16 of at most 2<sup>58</sup> and large enough for *M*: ln *M* ≥ 14*T*/σ +
  *T*<sup>2</sup>/(2σ<sup>2</sup>) for the bound *T* of the secret part that the rejection sampling
  sees (Lyubashevsky, Nguyen and Plançon, ePrint 2022/284, Lemma 2.14), and `Choices::least_sigma`
  gives the least such σ,
- moduli large enough that the honest **h** and **s** never wrap and that **t̂** lifts from
  *q*<sub>*o*</sub>,
- the Module-SIS bounds of binding for the extracted relation below their moduli, a necessary
  condition, not a level,
- the integers of the protocol within their types, and a basis of at most eight NTT primes for the
  exact products of line 9.

It computes the bounds of the paper's Theorems 3, 5 and 6 and Corollary 1 (`Bounds`), each an
integer at least the real value, the ranges of the encodings (`Ranges`), the size of the
challenge set, and a bound on the hiding error of the restart of the masks
(`JindoParams::restart_error_bits`).

## What a level will ask

- Module-SIS of [**A** | **B**′ | **I**<sub>μ</sub>] over *R*<sub>*q*</sub> at `Bounds::sis_inner` and
  of [**D** | **I**<sub>κ</sub>] over *R*<sub>*q*<sub>*o*</sub></sub> at `Bounds::sis_outer`, at a cost
  of at least 2<sup>λ</sup> in the core-SVP model, as the Lattice Estimator computes it,
- Module-LWE of rank ν with secret and error uniform on [−*B*<sub>χ</sub>, *B*<sub>χ</sub>], at the
  same cost,
- a knowledge error of at most 2<sup>−λ</sup>: 1/(*p* − 1) for Π<sub>Split</sub> and the errors of
  Π<sub>Agg</sub> and Π<sub>Quad</sub>, which the challenge weight *w* and the field set, with the
  attempts of Π<sub>Agg</sub> counted. The paper's extractor loses at least 2*d*/*p*, so the
  128-bit level will be offered only for fields of about 256 bits or more,
- statistical errors of hiding of at most 2<sup>−λ</sup>, among them
  `JindoParams::restart_error_bits` ≥ λ
  ([docs/security.md](https://github.com/etairi/kafes/blob/main/jindo/docs/security.md)).
