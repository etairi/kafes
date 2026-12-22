//! Completeness for structured polynomials: honest proofs verify for polynomials whose digits
//! take their largest values, whose digits are odd multiples of $2^{b_u - 1}$, whose
//! coefficients are the largest centred residue, whose columns are equal, and for uniform ones,
//! at both levels and at 32, 48 and 62 bits.
//!
//! The rule's bound holds for any polynomial in expectation over the challenges, and the prover
//! retries when the norm of an attempt fails the ranks (the `params` module documentation).
//! Under the reference's rule of version 0.1, which predicts the norm of uniform polynomials,
//! polynomials with digits at their largest values gave norms up to 2.6 times the prediction,
//! and the verifier rejected honest proofs of some of them (at 32 bits with degrees $2^{16}$ and
//! $2^{20}$, and at 62 bits with degree $2^{20}$).
use kafes_greyhound::{
    Params, PublicParams, Relation, Security, commit, evaluate, prove, prove_front, verify,
};
use kafes_sampling::ShakePrg;
use rand::Rng;

/// $2^{32} - 99$, $2^{48} - 59$ and $2^{62} - 171$: primes $\equiv 5 \pmod 8$.
const Q32: u64 = 4_294_967_197;
const Q48: u64 = 281_474_976_710_597;
const Q62: u64 = 4_611_686_018_427_387_733;

/// The centred coefficient whose low $f - 1$ digits of base $2^b$ all equal `low` and whose top
/// digit is the largest that keeps it within $(q - 1)/2$.
fn with_digits(p: &Params, low: i128) -> i128 {
    let half = i128::from((p.q - 1) / 2);
    let base = 1i128 << p.b;
    let lows: i128 = (0..p.f as u32 - 1).map(|j| low * base.pow(j)).sum();
    let unit = base.pow(p.f as u32 - 1);
    (half - lows).div_euclid(unit) * unit + lows
}

/// The residue in $[0, q)$ of a centred value.
fn residue(q: u64, x: i128) -> u64 {
    x.rem_euclid(i128::from(q)) as u64
}

/// The structured polynomials of a parameter set, by name.
fn polynomials(p: &Params) -> Vec<(&'static str, Vec<u64>)> {
    let (q, count) = (p.q, p.len * 64);
    let mut prg = ShakePrg::new(&[7; 32], b"completeness", p.f as u64);
    let mut sign = |x: i128| if prg.next_u32() & 1 == 0 { x } else { -x };
    // Low digits at their largest magnitude, the top digit at its largest.
    let extreme = with_digits(p, -(1i128 << (p.b - 1)));
    // Low digits that are odd multiples of 2^(bu - 1), where they fit.
    let parity = with_digits(p, -(1i128 << (p.b.min(p.bu) - 1)));
    let mut out = vec![
        ("extreme digits", vec![residue(q, extreme); count]),
        (
            "extreme digits, random signs",
            (0..count).map(|_| residue(q, sign(extreme))).collect(),
        ),
        (
            "odd multiples of 2^(bu - 1)",
            vec![residue(q, parity); count],
        ),
        ("(q - 1) / 2", vec![(q - 1) / 2; count]),
    ];
    let mut prg = ShakePrg::new(&[8; 32], b"completeness", p.f as u64);
    let column: Vec<u64> = (0..p.m * 64).map(|_| prg.next_u64() % q).collect();
    out.push((
        "equal columns",
        (0..count).map(|i| column[i % column.len()]).collect(),
    ));
    out.push(("uniform", (0..count).map(|_| prg.next_u64() % q).collect()));
    out
}

/// Each polynomial's proof at $x = 43$ verifies, and its front end at two more points passes
/// the ranks and satisfies the reduced relation.
fn prove_all(q: u64, len: usize, security: Security) {
    let pp = PublicParams::new(len, q, security, [5; 32]).unwrap();
    let pk = pp.prover_key().unwrap();
    let p = *pp.params();
    for (name, poly) in polynomials(&p) {
        let case = format!(
            "{} bits, {len} ring elements, q {q}: {name}",
            security.lambda
        );
        let (com, opening) = commit(&pp, &pk, &poly).unwrap();
        let (y, proof) =
            prove(&pp, &com, &opening, &poly, 43).unwrap_or_else(|e| panic!("{case}: {e}"));
        assert_eq!(y, evaluate(q, &poly, 43).unwrap(), "{case}");
        verify(&pp, &com, 43, y, &proof).unwrap_or_else(|e| panic!("{case}: {e}"));
        let mut attempts = vec![proof.front.attempt];
        for x in [2, q - 1] {
            let front = prove_front(&pp, &com, &opening, &poly, x)
                .unwrap_or_else(|e| panic!("{case}, x {x}: {e}"));
            p.check_norm(front.proof.norm_sq, security).unwrap();
            Relation::new(&pp, &com, x, front.y, &front.proof)
                .unwrap()
                .check(pp.ring(), &front.witness)
                .unwrap_or_else(|e| panic!("{case}, x {x}: {e}"));
            attempts.push(front.proof.attempt);
        }
        eprintln!(
            "{case}: f {} b {} bu {} n {}, attempts {attempts:?}",
            p.f, p.b, p.bu, p.n
        );
    }
}

/// Degree $2^{10}$ and $2^{16}$ at 32 bits, where the reference's rule rejected honest proofs of
/// polynomials with digits at their largest values.
#[test]
fn structured_polynomials_at_32_bits() {
    for security in [Security::bits128(), Security::bits100()] {
        prove_all(Q32, 16, security);
        prove_all(Q32, 1 << 10, security);
    }
}

/// Degree $2^{10}$ at 48 and 62 bits.
#[test]
fn structured_polynomials_at_48_and_62_bits() {
    for security in [Security::bits128(), Security::bits100()] {
        prove_all(Q48, 16, security);
        prove_all(Q62, 16, security);
    }
}

/// The constructions are what they say: the digits of the extreme coefficient all have the
/// largest square, and the coefficient is a centred residue.
#[test]
fn the_extreme_coefficients_have_the_largest_digits() {
    for q in [Q32, Q48, Q62] {
        let p = Params::derive(16, q, Security::bits128()).unwrap();
        let x = with_digits(&p, -(1i128 << (p.b - 1)));
        assert!(x.unsigned_abs() <= u128::from((q - 1) / 2), "q {q}");
        let digits = kafes_greyhound::digits::Digits::new(p.b, p.f);
        let x = i64::try_from(x).unwrap();
        let squares: f64 = (0..p.f).map(|j| (digits.digit(x, j) as f64).powi(2)).sum();
        assert_eq!(squares, digits.square_bound((q - 1) / 2), "q {q}");
    }
}
