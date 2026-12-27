//! The edges of the supported ranges and the expected failure boundary, at the insecure test
//! choices with $K = 4$:
//! - moduli at both ends of the primes $\equiv 5 \pmod 8$ below $2^{63}$, and the smallest at
//!   which the test choices run one iteration, two iterations and masks, with the prime of the
//!   class just below each refused,
//! - moduli outside the range, of the classes 1, 3 and 7 modulo 8, or composite, which are refused,
//! - the fewest variables, vectors of one element, the smallest and the largest ring degrees, and
//!   the layouts, schedules and word counts of many variables and long vectors,
//! - points, weights and values of the wrong length or not reduced modulo $q$, commitments and
//!   proofs built by hand with values that no decoder returns, and the encodings and values of one
//!   scheme given to a scheme with another modulus, ring degree or masks,
//! - truncated and extended encodings and other versions,
//! - `fixed_iterations` at 0 and at its maximum, and the choices that `params::check` refuses,
//!   each next to the closest one it accepts.
//!
//! Every refusal is an error and never a panic: the test profile has overflow checks and debug
//! assertions on. The tests at the end cover the sizes and choices at which the size computations
//! once overflowed, which the parameters and the layouts now refuse.

use kafes_hachi::iteration::IterationProof;
use kafes_hachi::params::{
    self, MAX_BASE, MAX_HEIGHT, MAX_ITERATIONS, MAX_LAMBDA, MAX_NU, MAX_TABLE_VARS,
};
use kafes_hachi::table::DigitTable;
use kafes_hachi::tail::TailFinal;
use kafes_hachi::{
    Commitment, Error, FinalWitness, HachiChoices, HachiPcs, Hiding, Proof, VERSION, VerifyError,
};
use kafes_math::Ext;
use kafes_math::zq::is_prime;

const K: usize = 4;
/// The smallest prime $\equiv 5 \pmod 8$: the test choices open every kind of object here
/// without iterations.
const Q_MIN: u64 = 5;
/// The smallest prime $\equiv 5 \pmod 8$ at which the test choices run one iteration, at the
/// fewest variables. At 13 the digits of the fold reach beyond $q/2$.
const Q_ONE: u64 = 29;
/// The smallest at which they run two iterations. At 317 the second fold's digits reach beyond
/// $q/2$.
const Q_TWO: u64 = 349;
/// The smallest at which the masked test choices open. At 87 317 no split of the first witness
/// has masks whose digits stay within $q/2$.
const Q_HIDING: u64 = 87_421;
/// A 24-bit modulus, as in the other tests.
const Q: u64 = 8_388_637;
/// A 34-bit modulus.
const Q34: u64 = 8_589_934_621;
/// $2^{63} - 259$, the largest prime $\equiv 5 \pmod 8$ below $2^{63}$.
const Q_MAX: u64 = 9_223_372_036_854_775_549;
/// The smallest prime $\equiv 5 \pmod 8$ above $2^{63}$.
const Q_ABOVE: u64 = 9_223_372_036_854_775_837;

const SEED: [u8; 32] = [5u8; 32];
const OPEN_SEED: [u8; 32] = [6u8; 32];
const CONTEXT: [u8; 32] = [3u8; 32];

/// `count` residues below `q` from a seed (SplitMix64, reduced).
fn residues(q: u64, seed: u64, count: usize) -> Vec<u64> {
    let mut state = seed;
    (0..count)
        .map(|_| {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            (z ^ (z >> 31)) % q
        })
        .collect()
}

/// `count` elements of $\mathbb F_{q^K}$ from a seed.
fn exts(q: u64, seed: u64, count: usize) -> Vec<Ext<K>> {
    residues(q, seed, count * K)
        .as_chunks::<K>()
        .0
        .iter()
        .map(|c| Ext(*c))
        .collect()
}

/// The first prime of the class `class` modulo 8 from `start` on.
fn prime_from(start: u64, class: u64) -> u64 {
    (start..)
        .find(|q| q % 8 == class && is_prime(*q))
        .expect("a prime")
}

/// The last prime $\equiv 5 \pmod 8$ below `q`.
fn prime_below(q: u64) -> u64 {
    (2..q)
        .rev()
        .find(|p| p % 8 == 5 && is_prime(*p))
        .expect("a prime")
}

/// The test choices with exactly `n` iterations.
fn fixed(n: usize) -> HachiChoices {
    HachiChoices {
        fixed_iterations: Some(n),
        ..HachiChoices::toy(16)
    }
}

/// The masked test choices with exactly `n` iterations.
fn masked(n: usize) -> HachiChoices {
    HachiChoices {
        fixed_iterations: Some(n),
        ..HachiChoices::toy_hiding(16)
    }
}

/// What is committed and opened.
#[derive(Clone, Copy, Debug)]
enum Kind {
    /// A multilinear polynomial over $\mathbb F_{q^K}$ in this many variables.
    Ext(usize),
    /// A multilinear polynomial over $\mathbb Z_q$ in this many variables.
    Zq(usize),
    /// A vector of this many elements, opened as an inner product.
    Vector(usize),
}

/// An honest commitment and opening.
struct Opening {
    pcs: HachiPcs<K>,
    kind: Kind,
    com: Commitment,
    /// The point, or the weights of a vector.
    at: Vec<Ext<K>>,
    value: Ext<K>,
    proof: Proof<K>,
}

impl Opening {
    /// Commits to an object of `kind` at modulus `q` and opens it, from fixed inputs.
    fn new(q: u64, choices: HachiChoices, kind: Kind) -> Result<Self, Error> {
        let pcs = HachiPcs::<K>::new(q, choices)?;
        let (com, at, value, proof) = match kind {
            Kind::Ext(vars) => {
                let (com, state) = pcs.commit_multilinear_ext(&exts(q, 1, 1 << vars), &SEED)?;
                let at = exts(q, 2, vars);
                let (value, proof) =
                    pcs.prove_multilinear_ext(&state, &at, &CONTEXT, &OPEN_SEED)?;
                (com, at, value, proof)
            }
            Kind::Zq(vars) => {
                let (com, state) = pcs.commit_multilinear(&residues(q, 1, 1 << vars), &SEED)?;
                let at = exts(q, 2, vars);
                let (value, proof) = pcs.prove_multilinear(&state, &at, &CONTEXT, &OPEN_SEED)?;
                (com, at, value, proof)
            }
            Kind::Vector(len) => {
                let (com, state) = pcs.commit_vector(&exts(q, 1, len), &SEED)?;
                let at = exts(q, 2, len);
                let (value, proof) = pcs.prove_inner_product(&state, &at, &CONTEXT, &OPEN_SEED)?;
                (com, at, value, proof)
            }
        };
        Ok(Self {
            pcs,
            kind,
            com,
            at,
            value,
            proof,
        })
    }

    /// The verdict of `pcs` on this opening's statement with another commitment, point or
    /// weights, value and proof.
    fn verify_with(
        &self,
        pcs: &HachiPcs<K>,
        com: &Commitment,
        at: &[Ext<K>],
        value: &Ext<K>,
        proof: &Proof<K>,
    ) -> Result<(), VerifyError> {
        match self.kind {
            Kind::Ext(vars) => pcs.verify_multilinear_ext(com, vars, at, value, proof, &CONTEXT),
            Kind::Zq(vars) => pcs.verify_multilinear(com, vars, at, value, proof, &CONTEXT),
            Kind::Vector(len) => pcs.verify_inner_product(com, len, at, value, proof, &CONTEXT),
        }
    }

    /// The verdict on this opening's statement with another commitment and proof.
    fn verify(&self, com: &Commitment, proof: &Proof<K>) -> Result<(), VerifyError> {
        self.verify_with(&self.pcs, com, &self.at, &self.value, proof)
    }

    /// The words of a proof of this kind and size, by the formula of the scheme.
    fn proof_words(&self) -> Result<usize, Error> {
        match self.kind {
            Kind::Ext(vars) => self.pcs.multilinear_ext_proof_words(vars),
            Kind::Zq(vars) => self.pcs.multilinear_proof_words(vars),
            Kind::Vector(len) => self.pcs.vector_proof_words(len),
        }
    }

    /// What every honest opening passes: it verifies, its encodings round-trip with the sizes of
    /// the formulas, and a false value is rejected. Returns the number of iterations.
    fn check(&self) -> usize {
        let what = format!("{:?} at q {}", self.kind, self.pcs.ctx().q);
        self.verify(&self.com, &self.proof)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        let pcs = &self.pcs;
        let words = pcs.proof_to_words(&self.proof);
        assert_eq!(words.len(), self.proof_words().unwrap(), "{what}");
        assert_eq!(pcs.proof_from_words(&words).unwrap(), self.proof, "{what}");
        let com_words = pcs.commitment_to_words(&self.com);
        assert_eq!(com_words.len(), pcs.commitment_words(), "{what}");
        assert_eq!(pcs.commitment_from_words(&com_words).unwrap(), self.com);
        let field = pcs.ctx().field();
        let wrong = field.add(&self.value, &field.one());
        assert!(
            self.verify_with(pcs, &self.com, &self.at, &wrong, &self.proof)
                .is_err(),
            "{what}: a false value"
        );
        self.proof.iterations.len()
    }
}

/// Whether `choices` have a schedule at `q` for a polynomial over the field in the fewest
/// variables, $\alpha - \kappa$.
fn schedules(q: u64, choices: &HachiChoices) -> bool {
    HachiPcs::<K>::new(q, choices.clone()).is_ok_and(|pcs| {
        let fewest = pcs.ctx().alpha() - pcs.ctx().kappa();
        pcs.multilinear_ext_schedule(fewest).is_ok()
    })
}

/// The smallest prime $\equiv 5 \pmod 8$ at which `choices` schedule.
fn first_modulus(choices: &HachiChoices) -> u64 {
    (5u64..)
        .step_by(8)
        .find(|q| is_prime(*q) && schedules(*q, choices))
        .expect("a modulus")
}

/// The last iteration of a proof with iterations.
fn last(p: &mut Proof<K>) -> &mut IterationProof<K> {
    p.iterations.last_mut().expect("an iteration")
}

/// The constants are what their documentation says: the moduli at both ends of the class, and
/// the smallest at which the test choices schedule, found by trying every smaller prime of the
/// class.
#[test]
fn the_moduli_are_the_ends_of_the_range() {
    assert_eq!(prime_from(0, 5), Q_MIN);
    assert!(is_prime(Q_MAX) && Q_MAX % 8 == 5 && Q_MAX == (1 << 63) - 259);
    assert_eq!(
        ((Q_MAX + 1)..(1 << 63)).find(|q| q % 8 == 5 && is_prime(*q)),
        None
    );
    assert_eq!(prime_from(1 << 63, 5), Q_ABOVE);
    assert!(is_prime(Q) && Q % 8 == 5 && is_prime(Q34) && Q34 % 8 == 5);
    assert_eq!(first_modulus(&HachiChoices::toy(16)), Q_MIN);
    assert_eq!(first_modulus(&fixed(1)), Q_ONE);
    assert_eq!(first_modulus(&fixed(2)), Q_TWO);
    assert_eq!(first_modulus(&HachiChoices::toy_hiding(16)), Q_HIDING);
    // A vector of one element and a polynomial over Z_q in alpha variables have the layout of
    // the fewest variables over the field, and the same thresholds.
    for (q, choices) in [
        (Q_ONE, fixed(1)),
        (Q_TWO, fixed(2)),
        (Q_HIDING, HachiChoices::toy_hiding(16)),
    ] {
        for (q, works) in [(prime_below(q), false), (q, true)] {
            let pcs = HachiPcs::<K>::new(q, choices.clone()).unwrap();
            assert_eq!(pcs.vector_schedule(1).is_ok(), works, "q {q}");
            if choices.hiding.is_none() {
                let alpha = pcs.ctx().alpha();
                assert_eq!(pcs.multilinear_schedule(alpha).is_ok(), works, "q {q}");
            }
        }
    }
}

/// Openings of every kind of object at the smallest modulus of the class, at the smallest that
/// run one iteration, two iterations and masks, and at the largest. The prime of the class below
/// each of these thresholds refuses the opening with a parameter error.
#[test]
fn openings_at_both_ends_of_the_modulus_range() {
    let fewest = [Kind::Ext(2), Kind::Zq(4), Kind::Vector(1)];
    for kind in fewest {
        let o = Opening::new(Q_MIN, HachiChoices::toy(16), kind).unwrap();
        assert_eq!(o.check(), 0, "{kind:?}");
        for (q, n) in [(Q_ONE, 1), (Q_TWO, 2)] {
            let o = Opening::new(q, fixed(n), kind).unwrap();
            assert_eq!(o.check(), n, "{kind:?} at q {q}");
            let below = prime_below(q);
            assert!(
                matches!(
                    Opening::new(below, fixed(n), kind),
                    Err(Error::Parameter(_))
                ),
                "{kind:?} at q {below}"
            );
        }
    }
    for kind in [Kind::Ext(2), Kind::Vector(1)] {
        let o = Opening::new(Q_HIDING, HachiChoices::toy_hiding(16), kind).unwrap();
        assert!(o.check() >= 1 && o.proof.mask_eval.is_some(), "{kind:?}");
        assert!(matches!(
            Opening::new(prime_below(Q_HIDING), HachiChoices::toy_hiding(16), kind),
            Err(Error::Parameter(_))
        ));
    }
    for kind in [Kind::Ext(6), Kind::Zq(8), Kind::Vector(37)] {
        for n in [0, 1, 2] {
            assert_eq!(Opening::new(Q_MAX, fixed(n), kind).unwrap().check(), n);
        }
        if !matches!(kind, Kind::Zq(_)) {
            let o = Opening::new(Q_MAX, HachiChoices::toy_hiding(16), kind).unwrap();
            assert!(o.check() >= 1 && o.proof.mask_eval.is_some(), "{kind:?}");
        }
    }
}

/// Moduli of the classes 1, 3 and 7 modulo 8, composite moduli of the class 5, and moduli below
/// the base or of $2^{63}$ or more are refused. A modulus of another class is a parameter error,
/// and a composite or too large one an arithmetic error.
#[test]
fn moduli_outside_the_range_are_refused() {
    let new = |q: u64| HachiPcs::<K>::new(q, HachiChoices::toy(16));
    for class in [1, 3, 7] {
        for start in [8, 1 << 32, (1 << 63) - 400] {
            let q = prime_from(start, class);
            assert!(matches!(new(q), Err(Error::Parameter(_))), "q {q}");
        }
    }
    for q in [0, 1, 2, 3, 4, 6, 8, 1 << 32, u64::MAX - 1] {
        assert!(matches!(new(q), Err(Error::Parameter(_))), "q {q}");
    }
    // 21 = 3 * 7, 17 q and 2^63 - 3, a multiple of 5, are 5 mod 8 and composite.
    for q in [21, 17 * Q, (1 << 63) - 3] {
        assert!(q % 8 == 5 && !is_prime(q));
        assert!(matches!(new(q), Err(Error::Math(_))), "q {q}");
    }
    // 2^64 - 59, the largest prime below 2^64, is 5 mod 8 too.
    for q in [Q_ABOVE, u64::MAX - 58] {
        assert!(q % 8 == 5 && is_prime(q));
        assert!(matches!(new(q), Err(Error::Math(_))), "q {q}");
    }
}

/// The fewest variables ($\alpha - \kappa$ over the field, $\alpha$ over $\mathbb Z_q$) and
/// vectors of one element open with and without iterations and with masks. One variable fewer,
/// no coefficients, a number of coefficients that is not a power of two and an empty vector are
/// refused by the commitment, the layouts and the verifier.
#[test]
fn the_fewest_variables_and_vectors_of_one_element() {
    for n in [0, 1, 2] {
        for kind in [Kind::Ext(2), Kind::Zq(4), Kind::Vector(1)] {
            assert_eq!(Opening::new(Q, fixed(n), kind).unwrap().check(), n);
        }
    }
    for kind in [Kind::Ext(2), Kind::Vector(1)] {
        assert_eq!(Opening::new(Q, masked(1), kind).unwrap().check(), 1);
    }
    let pcs = HachiPcs::<K>::new(Q, fixed(1)).unwrap();
    let (alpha, kappa) = (pcs.ctx().alpha(), pcs.ctx().kappa());
    assert_eq!((alpha, kappa), (4, 2));
    for len in [0usize, 1, 2, 3, 5, 6] {
        assert!(matches!(
            pcs.commit_multilinear_ext(&exts(Q, 1, len), &SEED),
            Err(Error::Shape(_))
        ));
    }
    for len in [0usize, 1, 8, 15, 17] {
        assert!(matches!(
            pcs.commit_multilinear(&residues(Q, 1, len), &SEED),
            Err(Error::Shape(_))
        ));
    }
    assert!(matches!(
        pcs.commit_vector(&[], &SEED),
        Err(Error::Shape(_))
    ));
    assert!(matches!(pcs.vector_layout(0), Err(Error::Shape(_))));
    assert!(pcs.vector_schedule(0).is_err() && pcs.vector_proof_words(0).is_err());
    for vars in 0..alpha - kappa {
        assert!(matches!(
            pcs.multilinear_ext_layout(vars),
            Err(Error::Parameter(_))
        ));
        assert!(pcs.multilinear_ext_proof_words(vars).is_err());
    }
    for vars in 0..alpha {
        assert!(matches!(
            pcs.multilinear_layout(vars),
            Err(Error::Parameter(_))
        ));
        assert!(pcs.multilinear_proof_words(vars).is_err());
    }
    // The verifier, with a statement of too few variables or an empty vector and the proof of the
    // fewest.
    let o = Opening::new(Q, fixed(1), Kind::Ext(2)).unwrap();
    for vars in [0usize, 1] {
        let point = exts(Q, 2, vars);
        assert!(
            pcs.verify_multilinear_ext(&o.com, vars, &point, &o.value, &o.proof, &CONTEXT)
                .is_err()
        );
        assert!(
            pcs.verify_multilinear(&o.com, vars, &point, &o.value, &o.proof, &CONTEXT)
                .is_err()
        );
    }
    assert!(
        pcs.verify_inner_product(&o.com, 0, &[], &o.value, &o.proof, &CONTEXT)
            .is_err()
    );
}

/// The ring degrees at both ends: $d = 2K = 8$, the smallest that $2K$ divides, and $d = 2048$,
/// the largest whose ring of degree $2d$ exists. Degrees of 4 and 4096 are refused.
#[test]
fn ring_degrees_at_both_ends() {
    for (d, n) in [(8usize, 0usize), (8, 1), (2048, 0), (2048, 1)] {
        let choices = HachiChoices {
            fixed_iterations: Some(n),
            ..HachiChoices::toy(d)
        };
        let pcs = HachiPcs::<K>::new(Q, choices.clone()).unwrap();
        let fewest = pcs.ctx().alpha() - pcs.ctx().kappa();
        for kind in [Kind::Ext(fewest), Kind::Vector(1)] {
            let o = Opening::new(Q, choices.clone(), kind).unwrap();
            assert_eq!(o.check(), n, "d {d}, {kind:?}");
        }
    }
    assert!(matches!(
        HachiPcs::<K>::new(Q, HachiChoices::toy(4)),
        Err(Error::Parameter(_))
    ));
    // `params::check` takes any power of two that 2K divides, and the ring refuses 4096.
    assert!(params::check(&HachiChoices::toy(4096), Q, K).is_ok());
    assert!(matches!(
        HachiPcs::<K>::new(Q, HachiChoices::toy(4096)),
        Err(Error::Math(_))
    ));
}

/// The layouts, schedules and word counts of many variables and of long vectors, up to the
/// largest sizes the scheme takes: $2^{48}$ ring elements ([`MAX_TABLE_VARS`]), so 50 variables
/// over the field, 52 over $\mathbb Z_q$ and vectors of $2^{50}$ elements at these choices. One
/// more is refused with a parameter error, at every size above it. The split covers the number of
/// variables and the schedules keep within `max_iterations`. At $q = 8\,388\,637$ an iteration
/// fits up to 36 variables over the field, and from 37 on its fold's digits pass $q/2$: the
/// schedule has no iteration, and the proof is counted with the message in the clear. The masked
/// choices have layouts up to 17 variables and refuse 18 and more with a parameter error, as no
/// split has masks whose digits stay within $q/2$. The verifier refuses the proof of a smaller
/// object for statements of 24 variables and of $2^{12}$ elements, before it forms their weights.
/// These sizes need a 64-bit `usize`: `many_variables_and_long_vectors_on_32_bits` covers the
/// targets where it has 32 bits.
#[test]
#[cfg(target_pointer_width = "64")]
fn many_variables_and_long_vectors() {
    let pcs = HachiPcs::<K>::new(Q, HachiChoices::toy(16)).unwrap();
    let hiding = HachiPcs::<K>::new(Q, HachiChoices::toy_hiding(16)).unwrap();
    let (alpha, kappa, d) = (pcs.ctx().alpha(), pcs.ctx().kappa(), pcs.ctx().d());
    let max = pcs.ctx().choices.max_iterations;
    let (top_ext, top_zq) = (MAX_TABLE_VARS + alpha - kappa, MAX_TABLE_VARS + alpha);
    let top_vector = MAX_TABLE_VARS + (d / K).trailing_zeros() as usize;
    assert_eq!((top_ext, top_zq, top_vector), (50, 52, 50));
    for vars in [16usize, 24, 32, 40, 48, top_ext] {
        let layout = pcs.multilinear_ext_layout(vars).unwrap();
        assert_eq!(layout.r + layout.m, vars + kappa - alpha, "vars {vars}");
        let schedule = pcs.multilinear_ext_schedule(vars).unwrap();
        assert!(schedule.iterations.len() <= max, "vars {vars}");
        let words = pcs.multilinear_ext_proof_words(vars).unwrap();
        if schedule.iterations.is_empty() {
            // The message: 2^(vars - alpha + kappa) ring elements of d residues of 24 bits.
            let residues = (1usize << (vars + kappa - alpha)) * d;
            assert!(words >= (residues * 24).div_ceil(64), "vars {vars}");
        }
    }
    for vars in [16usize, 24, 32, 40, 48, top_zq] {
        let layout = pcs.multilinear_layout(vars).unwrap();
        assert_eq!(layout.r + layout.m, vars - alpha, "vars {vars}");
        assert!(pcs.multilinear_schedule(vars).unwrap().iterations.len() <= max);
        assert!(pcs.multilinear_proof_words(vars).is_ok(), "vars {vars}");
    }
    for vars in [top_ext + 1, top_ext + 8, 64, 130] {
        assert!(matches!(
            pcs.multilinear_ext_layout(vars),
            Err(Error::Parameter(_))
        ));
        assert!(matches!(
            pcs.multilinear_ext_proof_words(vars),
            Err(Error::Parameter(_))
        ));
    }
    for vars in [top_zq + 1, 64, 130] {
        assert!(matches!(
            pcs.multilinear_layout(vars),
            Err(Error::Parameter(_))
        ));
        assert!(matches!(
            pcs.multilinear_proof_words(vars),
            Err(Error::Parameter(_))
        ));
    }
    let one = HachiPcs::<K>::new(Q, fixed(1)).unwrap();
    assert!(one.multilinear_ext_schedule(36).is_ok());
    assert!(
        !pcs.multilinear_ext_schedule(36)
            .unwrap()
            .iterations
            .is_empty()
    );
    for vars in [37, 40, top_ext] {
        assert!(matches!(
            one.multilinear_ext_schedule(vars),
            Err(Error::Parameter(_))
        ));
        assert!(
            pcs.multilinear_ext_schedule(vars)
                .unwrap()
                .iterations
                .is_empty()
        );
    }
    for vars in 2..=17 {
        assert!(
            hiding.multilinear_ext_proof_words(vars).is_ok(),
            "vars {vars}"
        );
    }
    for vars in 18..=64 {
        assert!(matches!(
            hiding.multilinear_ext_layout(vars),
            Err(Error::Parameter(_))
        ));
        assert!(matches!(
            hiding.multilinear_ext_proof_words(vars),
            Err(Error::Parameter(_))
        ));
    }
    for shift in [10u32, 20, 30, 40, top_vector as u32] {
        let len = 1usize << shift;
        let layout = pcs.vector_layout(len).unwrap();
        assert_eq!((layout.r, layout.m), (0, shift as usize - 2), "2^{shift}");
        assert!(pcs.vector_schedule(len).unwrap().iterations.len() <= max);
        assert!(pcs.vector_proof_words(len).is_ok(), "2^{shift}");
        let _ = hiding.vector_proof_words(len);
    }
    for len in [(1usize << top_vector) + 1, 1 << 60, usize::MAX] {
        assert!(matches!(pcs.vector_layout(len), Err(Error::Parameter(_))));
        assert!(matches!(
            pcs.vector_proof_words(len),
            Err(Error::Parameter(_))
        ));
    }
    let o = Opening::new(Q, fixed(1), Kind::Ext(6)).unwrap();
    let point = exts(Q, 3, 24);
    assert!(
        o.pcs
            .verify_multilinear_ext(&o.com, 24, &point, &o.value, &o.proof, &CONTEXT)
            .is_err()
    );
    assert!(
        o.pcs
            .verify_multilinear(&o.com, 24, &point, &o.value, &o.proof, &CONTEXT)
            .is_err()
    );
    let weights = exts(Q, 3, 1 << 12);
    assert!(
        o.pcs
            .verify_inner_product(&o.com, 1 << 12, &weights, &o.value, &o.proof, &CONTEXT)
            .is_err()
    );
}

/// Where `usize` has 32 bits, the sizes of `many_variables_and_long_vectors` from $2^{32}$ ring
/// elements on do not fit it, and each is refused with a parameter error, never with a panic or a
/// wrapped size: the layouts, schedules and word counts of every number of variables from 12 to
/// 130 (also masked and with one fixed iteration), those of vectors of $2^s$ and $2^s + 1$
/// elements for every $s$ and of `usize::MAX`, and the statements that the verifiers take. Below
/// $2^{32}$ ring elements the layouts, schedules and word counts exist, and at the largest,
/// $2^{31}$ (33 variables over the field, 35 over $\mathbb Z_q$), they are those of a 64-bit
/// target.
#[test]
#[cfg(target_pointer_width = "32")]
fn many_variables_and_long_vectors_on_32_bits() {
    /// The value, or `None` for a parameter error: any other error fails the test, as a panic does.
    fn value<T>(what: &str, res: Result<T, Error>) -> Option<T> {
        match res {
            Ok(v) => Some(v),
            Err(Error::Parameter(_)) => None,
            Err(e) => panic!("{what}: {e:?}"),
        }
    }
    let pcs = HachiPcs::<K>::new(Q, HachiChoices::toy(16)).unwrap();
    let hiding = HachiPcs::<K>::new(Q, HachiChoices::toy_hiding(16)).unwrap();
    let one = HachiPcs::<K>::new(Q, fixed(1)).unwrap();
    let (alpha, kappa) = (pcs.ctx().alpha(), pcs.ctx().kappa());
    for vars in 12..=130usize {
        // 2^(vars - alpha + kappa) ring elements over the field, 2^(vars - alpha) over Z_q.
        let ext = (
            vars + kappa - alpha,
            value("layout", pcs.multilinear_ext_layout(vars)),
            value("schedule", pcs.multilinear_ext_schedule(vars)).is_some(),
            value("words", pcs.multilinear_ext_proof_words(vars)).is_some(),
        );
        let zq = (
            vars - alpha,
            value("layout", pcs.multilinear_layout(vars)),
            value("schedule", pcs.multilinear_schedule(vars)).is_some(),
            value("words", pcs.multilinear_proof_words(vars)).is_some(),
        );
        for (n, layout, schedule, words) in [ext, zq] {
            assert_eq!(
                (layout.is_some(), schedule, words),
                (n < 32, n < 32, n < 32),
                "vars {vars}"
            );
            if let Some(layout) = layout {
                assert_eq!(layout.r + layout.m, n, "vars {vars}");
            }
        }
        value("one iteration", one.multilinear_ext_schedule(vars));
        value("masked layout", hiding.multilinear_ext_layout(vars));
        value("masked words", hiding.multilinear_ext_proof_words(vars));
    }
    let split = |layout: Result<_, Error>| layout.map(|l: params::Layout| (l.r, l.m)).unwrap();
    assert_eq!(split(pcs.multilinear_ext_layout(33)), (17, 14));
    assert_eq!(pcs.multilinear_ext_proof_words(33).unwrap(), 5594);
    assert_eq!(split(pcs.multilinear_layout(35)), (17, 14));
    assert_eq!(pcs.multilinear_proof_words(35).unwrap(), 5699);
    let mut lens: Vec<usize> = (0..usize::BITS)
        .flat_map(|s| [1usize << s, (1usize << s) + 1])
        .collect();
    lens.push(usize::MAX);
    for len in lens {
        // At most 2^30 ring elements of d/K = 4 elements: every length has a layout.
        assert!(value("layout", pcs.vector_layout(len)).is_some(), "{len}");
        value("schedule", pcs.vector_schedule(len));
        value("words", pcs.vector_proof_words(len));
        value("masked words", hiding.vector_proof_words(len));
        value("merged layout", hiding.merged_layout(16, [len, 1]));
    }
    let o = Opening::new(Q, fixed(1), Kind::Ext(6)).unwrap();
    let top = MAX_TABLE_VARS + alpha;
    for vars in [24, 34, 36, 40, top - kappa, top] {
        let point = exts(Q, 3, vars);
        assert!(
            o.pcs
                .verify_multilinear_ext(&o.com, vars, &point, &o.value, &o.proof, &CONTEXT)
                .is_err()
        );
        assert!(
            o.pcs
                .verify_multilinear(&o.com, vars, &point, &o.value, &o.proof, &CONTEXT)
                .is_err()
        );
    }
}

/// Points and weights of the wrong length, and states of another kind, are refused by the prover
/// with a shape error and by the verifier as malformed.
#[test]
fn points_and_weights_of_the_wrong_length() {
    let pcs = HachiPcs::<K>::new(Q, fixed(1)).unwrap();
    let vars = 6;
    let (_, ext_state) = pcs
        .commit_multilinear_ext(&exts(Q, 1, 1 << vars), &SEED)
        .unwrap();
    let (_, zq_state) = pcs
        .commit_multilinear(&residues(Q, 1, 1 << vars), &SEED)
        .unwrap();
    let (_, vector_state) = pcs.commit_vector(&exts(Q, 1, 37), &SEED).unwrap();
    for len in [0, vars - 1, vars + 1, 2 * vars] {
        let point = exts(Q, 2, len);
        assert!(matches!(
            pcs.prove_multilinear_ext(&ext_state, &point, &CONTEXT, &OPEN_SEED),
            Err(Error::Shape(_))
        ));
        assert!(matches!(
            pcs.prove_multilinear(&zq_state, &point, &CONTEXT, &OPEN_SEED),
            Err(Error::Shape(_))
        ));
    }
    for len in [0, 36, 38, 74] {
        assert!(matches!(
            pcs.prove_inner_product(&vector_state, &exts(Q, 2, len), &CONTEXT, &OPEN_SEED),
            Err(Error::Shape(_))
        ));
    }
    let point = exts(Q, 2, vars);
    assert!(matches!(
        pcs.prove_multilinear(&ext_state, &point, &CONTEXT, &OPEN_SEED),
        Err(Error::Shape(_))
    ));
    assert!(matches!(
        pcs.prove_multilinear_ext(&vector_state, &point, &CONTEXT, &OPEN_SEED),
        Err(Error::Shape(_))
    ));
    assert!(matches!(
        pcs.prove_inner_product(&zq_state, &exts(Q, 2, 1 << vars), &CONTEXT, &OPEN_SEED),
        Err(Error::Shape(_))
    ));
    for kind in [Kind::Ext(vars), Kind::Zq(vars), Kind::Vector(37)] {
        let o = Opening::new(Q, fixed(1), kind).unwrap();
        for len in [0, o.at.len() - 1, o.at.len() + 1] {
            let at = exts(Q, 2, len);
            assert!(
                matches!(
                    o.verify_with(&o.pcs, &o.com, &at, &o.value, &o.proof),
                    Err(VerifyError::Malformed(_))
                ),
                "{kind:?}, {len}"
            );
        }
    }
}

/// Values not reduced modulo $q$ (of a larger field): the verifier refuses points, weights and
/// values with a residue of $q$ or more as malformed. The prover either refuses such inputs or
/// reads them modulo $q$, and then commits and opens as it does the reduced inputs.
#[test]
fn values_not_reduced_modulo_q() {
    let lift = |x: &Ext<K>, i: usize| {
        let mut y = *x;
        y.0[i % K] = if i.is_multiple_of(2) {
            y.0[i % K] + Q
        } else {
            u64::MAX
        };
        y
    };
    for kind in [Kind::Ext(6), Kind::Zq(6), Kind::Vector(37)] {
        let o = Opening::new(Q, fixed(1), kind).unwrap();
        for i in [0, 1, 5] {
            let mut at = o.at.clone();
            at[i] = lift(&at[i], i);
            assert!(
                matches!(
                    o.verify_with(&o.pcs, &o.com, &at, &o.value, &o.proof),
                    Err(VerifyError::Malformed(_))
                ),
                "{kind:?}: coordinate {i}"
            );
            let value = lift(&o.value, i);
            assert!(
                matches!(
                    o.verify_with(&o.pcs, &o.com, &o.at, &value, &o.proof),
                    Err(VerifyError::Malformed(_))
                ),
                "{kind:?}: value {i}"
            );
        }
    }
    // The prover with lifted inputs.
    let pcs = HachiPcs::<K>::new(Q, fixed(1)).unwrap();
    let vars = 6;
    let lifted = |xs: &[Ext<K>]| -> Vec<Ext<K>> { xs.iter().map(|x| lift(x, 0)).collect() };
    let coeffs = exts(Q, 1, 1 << vars);
    let point = exts(Q, 2, vars);
    let honest = Opening::new(Q, fixed(1), Kind::Ext(vars)).unwrap();
    if let Ok((com, state)) = pcs.commit_multilinear_ext(&lifted(&coeffs), &SEED) {
        assert_eq!(com, honest.com);
        if let Ok((value, proof)) =
            pcs.prove_multilinear_ext(&state, &lifted(&point), &CONTEXT, &OPEN_SEED)
        {
            assert_eq!((value, proof), (honest.value, honest.proof));
        }
    }
    let honest = Opening::new(Q, fixed(1), Kind::Zq(vars)).unwrap();
    let coeffs: Vec<u64> = residues(Q, 1, 1 << vars).iter().map(|c| c + Q).collect();
    if let Ok((com, state)) = pcs.commit_multilinear(&coeffs, &SEED) {
        assert_eq!(com, honest.com);
        if let Ok((value, proof)) =
            pcs.prove_multilinear(&state, &lifted(&point), &CONTEXT, &OPEN_SEED)
        {
            assert_eq!((value, proof), (honest.value, honest.proof));
        }
    }
    let honest = Opening::new(Q, fixed(1), Kind::Vector(37)).unwrap();
    if let Ok((com, state)) = pcs.commit_vector(&lifted(&exts(Q, 1, 37)), &SEED) {
        assert_eq!(com, honest.com);
        if let Ok((value, proof)) =
            pcs.prove_inner_product(&state, &lifted(&exts(Q, 2, 37)), &CONTEXT, &OPEN_SEED)
        {
            assert_eq!((value, proof), (honest.value, honest.proof));
        }
    }
}

/// Commitments and proofs built by hand with values that no decoder returns or that the schedule
/// does not have: residues of $q$ or more, ring elements and field elements of other numbers or
/// lengths, parts of other kinds of openings, other numbers of iterations and rounds, and final
/// witnesses of the wrong form, length or digits. The verifier refuses each, and the shapes and
/// residues as malformed.
#[test]
fn hand_built_values_are_refused() {
    let o = Opening::new(Q, fixed(2), Kind::Ext(6)).unwrap();
    assert_eq!(o.proof.iterations.len(), 2);
    let (ring, zq) = (&o.pcs.ctx().ring, o.pcs.ctx().ring.zq());
    let d = o.pcs.ctx().d();
    let with_com = |change: &dyn Fn(&mut Commitment)| {
        let mut c = o.com.clone();
        change(&mut c);
        c
    };
    for (i, com) in [
        with_com(&|c| c.u[0].0[0] = Q),
        with_com(&|c| c.u[0].0[d - 1] = u64::MAX),
        with_com(&|c| {
            c.u[0].0.pop();
        }),
        with_com(&|c| c.u[0].0.push(0)),
        with_com(&|c| {
            c.u.pop();
        }),
        with_com(&|c| c.u.push(ring.zero())),
    ]
    .iter()
    .enumerate()
    {
        assert!(
            matches!(o.verify(com, &o.proof), Err(VerifyError::Malformed(_))),
            "commitment {i}"
        );
    }
    let with = |change: &dyn Fn(&mut Proof<K>)| {
        let mut p = o.proof.clone();
        change(&mut p);
        p
    };
    let one = Ext([1, 0, 0, 0]);
    let malformed = [
        with(&|p| p.ring_value.0[0] = Q),
        with(&|p| {
            p.ring_value.0.pop();
        }),
        with(&|p| p.partials.push(one)),
        with(&|p| p.batch_rounds.push([one, one])),
        with(&|p| p.batch_eval = Some(one)),
        with(&|p| p.mask_eval = Some(one)),
        with(&|p| p.vector_mask_evals.push(one)),
        with(&|p| p.vector_ring_values.push(ring.zero())),
        with(&|p| {
            p.iterations.pop();
        }),
        with(&|p| p.iterations.push(p.iterations[1].clone())),
        with(&|p| p.iterations[0].v[0].0[0] = Q),
        with(&|p| {
            p.iterations[0].v.pop();
        }),
        with(&|p| p.iterations[0].next_commitment.push(ring.zero())),
        with(&|p| p.iterations[0].next_target = None),
        with(&|p| last(p).next_target = Some(ring.zero())),
        with(&|p| p.iterations[0].final_eval.0[3] = Q),
        with(&|p| {
            p.iterations[0].rounds.pop();
        }),
        with(&|p| {
            p.iterations[0].rounds[0].h0.pop();
        }),
        with(&|p| p.iterations[0].rounds[0].h_alpha.push(one)),
        with(&|p| p.iterations[0].rounds[0].h0[0].0[0] = u64::MAX),
        with(&|p| last(p).tail_commitment = Some(vec![0; 4])),
        with(&|p| p.final_witness = FinalWitness::Message(vec![ring.zero()])),
        with(&|p| p.final_witness = FinalWitness::Digits(DigitTable::zeros(zq, 1))),
        with(&|p| {
            p.tail = Some(TailFinal {
                proof: Vec::new(),
                deferred: None,
            })
        }),
    ];
    for (i, p) in malformed.iter().enumerate() {
        assert!(
            matches!(o.verify(&o.com, p), Err(VerifyError::Malformed(_))),
            "proof {i}: {:?}",
            o.verify(&o.com, p)
        );
    }
    // A digit outside the digit set {-2, ..., 1} of b = 4, and a digit inside it but changed.
    let FinalWitness::Digits(table) = &o.proof.final_witness else {
        panic!("a final witness after iterations is a table of digits");
    };
    for value in [2i8, -3, i8::MAX, i8::MIN] {
        let mut changed = table.clone();
        changed.set_values(0, &[value]).unwrap();
        let p = with(&|p| p.final_witness = FinalWitness::Digits(changed.clone()));
        assert!(o.verify(&o.com, &p).is_err(), "digit {value}");
    }
    let mut changed = table.clone();
    let first = changed.values()[0];
    changed
        .set_values(0, &[if first == 1 { 0 } else { first + 1 }])
        .unwrap();
    let p = with(&|p| p.final_witness = FinalWitness::Digits(changed.clone()));
    assert!(o.verify(&o.com, &p).is_err());
    // A proof without iterations whose final message has a residue of q or more.
    let o = Opening::new(Q, fixed(0), Kind::Ext(6)).unwrap();
    let mut p = o.proof.clone();
    let FinalWitness::Message(message) = &mut p.final_witness else {
        panic!("a final witness without iterations is a message");
    };
    message[0].0[0] = Q;
    assert!(matches!(
        o.verify(&o.com, &p),
        Err(VerifyError::Malformed(_))
    ));
    // The honest proofs still verify.
    o.verify(&o.com, &o.proof).unwrap();
}

/// The encodings and the values of one scheme given to schemes with another modulus of the same
/// width, a wider modulus, another ring degree, or masks: decoding fails, or the verifier rejects
/// what decodes, and the verifier rejects the values themselves.
#[test]
fn encodings_and_values_of_another_scheme_are_refused() {
    let q_next = prime_from(Q + 1, 5);
    assert_eq!(
        64 - (q_next - 1).leading_zeros(),
        64 - (Q - 1).leading_zeros()
    );
    let schemes = [
        (Q, fixed(1)),
        (q_next, fixed(1)),
        (Q34, fixed(1)),
        (
            Q,
            HachiChoices {
                fixed_iterations: Some(1),
                ..HachiChoices::toy(32)
            },
        ),
        (Q, masked(1)),
    ];
    let openings: Vec<Opening> = schemes
        .iter()
        .flat_map(|(q, choices)| {
            [Kind::Ext(6), Kind::Vector(37)]
                .map(|kind| Opening::new(*q, choices.clone(), kind).unwrap())
        })
        .collect();
    let mut decoded = 0;
    for x in &openings {
        x.check();
        let (words, com_words) = (
            x.pcs.proof_to_words(&x.proof),
            x.pcs.commitment_to_words(&x.com),
        );
        for y in &openings {
            let same_scheme =
                x.pcs.ctx().q == y.pcs.ctx().q && x.pcs.ctx().choices == y.pcs.ctx().choices;
            if same_scheme || core::mem::discriminant(&x.kind) != core::mem::discriminant(&y.kind) {
                continue;
            }
            let com = y.pcs.commitment_from_words(&com_words);
            let proof = y.pcs.proof_from_words(&words);
            if let (Ok(com), Ok(proof)) = (&com, &proof) {
                decoded += 1;
                assert!(x.verify_with(&y.pcs, com, &x.at, &x.value, proof).is_err());
            }
            if let Ok(com) = &com {
                assert!(
                    x.verify_with(&y.pcs, com, &x.at, &x.value, &x.proof)
                        .is_err()
                );
            }
            assert!(
                x.verify_with(&y.pcs, &x.com, &x.at, &x.value, &x.proof)
                    .is_err()
            );
        }
    }
    // The schemes of two moduli of one width read each other's words.
    assert!(decoded > 0);
}

/// Every truncation of the encodings, extensions by words of zeros, ones and all ones, and every
/// other version word are refused, for every kind of opening, without and with iterations and
/// with masks.
#[test]
fn truncated_extended_and_versioned_encodings_are_refused() {
    let openings = [
        (fixed(0), Kind::Ext(6)),
        (fixed(2), Kind::Ext(6)),
        (fixed(0), Kind::Zq(6)),
        (fixed(1), Kind::Zq(6)),
        (fixed(0), Kind::Vector(37)),
        (fixed(1), Kind::Vector(1)),
        (masked(1), Kind::Ext(6)),
        (masked(2), Kind::Vector(37)),
    ];
    for (choices, kind) in openings {
        let o = Opening::new(Q34, choices, kind).unwrap();
        o.check();
        let pcs = &o.pcs;
        let words = pcs.proof_to_words(&o.proof);
        let com_words = pcs.commitment_to_words(&o.com);
        for cut in 0..words.len() {
            assert!(
                pcs.proof_from_words(&words[..cut]).is_err(),
                "{kind:?}: {cut}"
            );
        }
        for cut in 0..com_words.len() {
            assert!(pcs.commitment_from_words(&com_words[..cut]).is_err());
        }
        for extra in [vec![0u64], vec![1], vec![u64::MAX], vec![0; 3]] {
            assert!(
                pcs.proof_from_words(&[words.clone(), extra.clone()].concat())
                    .is_err()
            );
            assert!(
                pcs.commitment_from_words(&[com_words.clone(), extra].concat())
                    .is_err()
            );
        }
        for version in (0..VERSION).chain([VERSION + 1, 1 << 32, u64::MAX]) {
            let mut w = words.clone();
            w[0] = version;
            assert!(pcs.proof_from_words(&w).is_err(), "{kind:?}: {version}");
            let mut w = com_words.clone();
            w[0] = version;
            assert!(
                pcs.commitment_from_words(&w).is_err(),
                "{kind:?}: {version}"
            );
        }
    }
}

/// `fixed_iterations` at 0, which sends the witness in the clear and is refused with masks, at
/// the test choices' maximum of 16 iterations, and at [`MAX_ITERATIONS`], the largest maximum.
/// One more is refused. A maximum of 0 leaves the automatic rule only the schedule without
/// iterations, which masks refuse.
#[test]
fn fixed_iterations_at_zero_and_at_the_maximum() {
    for kind in [Kind::Ext(6), Kind::Zq(6), Kind::Vector(37)] {
        let o = Opening::new(Q, fixed(0), kind).unwrap();
        assert_eq!(o.check(), 0);
        assert!(matches!(o.proof.final_witness, FinalWitness::Message(_)));
    }
    assert!(matches!(
        Opening::new(Q, masked(0), Kind::Ext(6)),
        Err(Error::Parameter(_))
    ));
    let max = HachiChoices::toy(16).max_iterations;
    assert_eq!(max, 16);
    let o = Opening::new(Q, fixed(max), Kind::Ext(2)).unwrap();
    assert_eq!(o.check(), max);
    assert!(HachiPcs::<K>::new(Q, fixed(max + 1)).is_err());
    let widest = |n: usize| HachiChoices {
        max_iterations: MAX_ITERATIONS,
        fixed_iterations: Some(n),
        ..HachiChoices::toy(16)
    };
    let o = Opening::new(Q, widest(MAX_ITERATIONS), Kind::Vector(1)).unwrap();
    assert_eq!(o.check(), MAX_ITERATIONS);
    assert!(HachiPcs::<K>::new(Q, widest(MAX_ITERATIONS + 1)).is_err());
    // No iteration allowed: the automatic schedule sends the witness in the clear, and with masks
    // it has nothing to choose from.
    let none = HachiChoices {
        max_iterations: 0,
        ..HachiChoices::toy(16)
    };
    assert_eq!(Opening::new(Q, none, Kind::Ext(6)).unwrap().check(), 0);
    let none = HachiChoices {
        max_iterations: 0,
        ..HachiChoices::toy_hiding(16)
    };
    let pcs = HachiPcs::<K>::new(Q, none).unwrap();
    assert!(matches!(
        pcs.multilinear_ext_schedule(6),
        Err(Error::Parameter(_))
    ));
    assert!(matches!(pcs.vector_schedule(37), Err(Error::Parameter(_))));
}

/// Each bound of `params::check`, next to the closest value it accepts: both `params::check` and
/// [`HachiPcs::new`] refuse with a parameter error, and accept the neighbour.
#[test]
fn the_choices_that_check_refuses() {
    let toy = HachiChoices::toy(16);
    let hiding = HachiChoices::toy_hiding(16).hiding.unwrap();
    let with_hiding = |h: Hiding| HachiChoices {
        hiding: Some(h),
        ..HachiChoices::toy(16)
    };
    // 2 b^2 <= q and 8 omega^2 < q at q = 8 388 637: b = 2048 and omega = 1024 are the largest
    // with masks, and MAX_BASE bounds b first.
    const { assert!(2 * 2048 * 2048 <= Q && 2 * 2049 * 2049 > Q && MAX_BASE < 2048) };
    const { assert!(8 * 1024 * 1024 < Q && 8 * 1025 * 1025 >= Q) };
    let cases: Vec<(HachiChoices, HachiChoices)> = vec![
        (
            HachiChoices {
                d: 8,
                ..toy.clone()
            },
            HachiChoices {
                d: 4,
                ..toy.clone()
            },
        ),
        (
            toy.clone(),
            HachiChoices {
                d: 24,
                ..toy.clone()
            },
        ),
        (
            toy.clone(),
            HachiChoices {
                d: 0,
                ..toy.clone()
            },
        ),
        (
            HachiChoices {
                b: 3,
                ..toy.clone()
            },
            HachiChoices {
                b: 2,
                ..toy.clone()
            },
        ),
        (
            toy.clone(),
            HachiChoices {
                b: 0,
                ..toy.clone()
            },
        ),
        (
            HachiChoices {
                b: MAX_BASE,
                ..toy.clone()
            },
            HachiChoices {
                b: MAX_BASE + 1,
                ..toy.clone()
            },
        ),
        (
            toy.clone(),
            HachiChoices {
                b: Q,
                ..toy.clone()
            },
        ),
        (
            HachiChoices {
                omega: (Q - 1) / 2,
                ..toy.clone()
            },
            HachiChoices {
                omega: (Q - 1) / 2 + 1,
                ..toy.clone()
            },
        ),
        (
            HachiChoices {
                omega: 1,
                ..toy.clone()
            },
            HachiChoices {
                omega: 0,
                ..toy.clone()
            },
        ),
        (
            toy.clone(),
            HachiChoices {
                n_a: 0,
                ..toy.clone()
            },
        ),
        (
            toy.clone(),
            HachiChoices {
                n_b: 0,
                ..toy.clone()
            },
        ),
        (
            toy.clone(),
            HachiChoices {
                n_d: 0,
                ..toy.clone()
            },
        ),
        (
            HachiChoices {
                n_a: MAX_HEIGHT,
                n_b: MAX_HEIGHT,
                n_d: MAX_HEIGHT,
                ..toy.clone()
            },
            HachiChoices {
                n_a: MAX_HEIGHT + 1,
                ..toy.clone()
            },
        ),
        (
            toy.clone(),
            HachiChoices {
                n_b: MAX_HEIGHT + 1,
                ..toy.clone()
            },
        ),
        (
            toy.clone(),
            HachiChoices {
                n_d: usize::MAX,
                ..toy.clone()
            },
        ),
        (
            HachiChoices {
                max_iterations: MAX_ITERATIONS,
                ..toy.clone()
            },
            HachiChoices {
                max_iterations: MAX_ITERATIONS + 1,
                ..toy.clone()
            },
        ),
        (fixed(16), fixed(17)),
        (fixed(16), fixed(usize::MAX)),
        (
            with_hiding(Hiding { nu: 1, ..hiding }),
            with_hiding(Hiding { nu: 0, ..hiding }),
        ),
        (
            with_hiding(Hiding {
                nu: MAX_NU,
                ..hiding
            }),
            with_hiding(Hiding {
                nu: MAX_NU + 1,
                ..hiding
            }),
        ),
        (
            with_hiding(Hiding { n_a: 1, ..hiding }),
            with_hiding(Hiding { n_a: 0, ..hiding }),
        ),
        (
            with_hiding(Hiding {
                n_a: MAX_HEIGHT,
                ..hiding
            }),
            with_hiding(Hiding {
                n_a: MAX_HEIGHT + 1,
                ..hiding
            }),
        ),
        (
            with_hiding(Hiding {
                lambda: MAX_LAMBDA,
                ..hiding
            }),
            with_hiding(Hiding {
                lambda: MAX_LAMBDA + 1,
                ..hiding
            }),
        ),
        (
            with_hiding(Hiding {
                lambda: 1,
                ..hiding
            }),
            with_hiding(Hiding {
                lambda: 0,
                ..hiding
            }),
        ),
        (
            with_hiding(Hiding { phi: 1, ..hiding }),
            with_hiding(Hiding { phi: 0, ..hiding }),
        ),
        (
            HachiChoices {
                b: MAX_BASE,
                ..with_hiding(hiding)
            },
            HachiChoices {
                b: MAX_BASE + 1,
                ..with_hiding(hiding)
            },
        ),
        (
            HachiChoices {
                omega: 1024,
                ..with_hiding(hiding)
            },
            HachiChoices {
                omega: 1025,
                ..with_hiding(hiding)
            },
        ),
    ];
    for (accepted, refused) in cases {
        assert!(params::check(&accepted, Q, K).is_ok(), "{accepted:?}");
        assert!(
            HachiPcs::<K>::new(Q, accepted.clone()).is_ok(),
            "{accepted:?}"
        );
        assert!(
            matches!(params::check(&refused, Q, K), Err(Error::Parameter(_))),
            "{refused:?}"
        );
        assert!(
            matches!(
                HachiPcs::<K>::new(Q, refused.clone()),
                Err(Error::Parameter(_))
            ),
            "{refused:?}"
        );
    }
}

/// The bases at both ends of what `params::check` accepts. With $b = 2$ the digit set $\lbrace
/// -1, 0 \rbrace$ has no positive digit, so no fold has digits: the base is refused for every
/// kind of object. Base 3, the smallest accepted, opens with and without an iteration. With $b =
/// 256$ ([`MAX_BASE`]) the digits $-128, \dots, 127$ are bytes, every commitment is made, and an
/// iteration verifies at $q = 2^{63} - 259$. Larger bases, whose digits would not be bytes, are
/// refused by the parameters.
#[test]
fn bases_at_the_ends_of_the_digits() {
    let base = |b: u64, n: usize| HachiChoices {
        b,
        fixed_iterations: Some(n),
        ..HachiChoices::toy(16)
    };
    for n in [0, 1] {
        assert!(matches!(
            Opening::new(Q, base(2, n), Kind::Ext(6)),
            Err(Error::Parameter(_))
        ));
        assert!(matches!(
            Opening::new(Q, base(2, n), Kind::Zq(6)),
            Err(Error::Parameter(_))
        ));
    }
    // Base 2's balanced digits {-1, 0} represent no positive value, so `params::check` refuses
    // the base for every kind of object, and base 3, the smallest, opens with iterations.
    for n in [0, 1] {
        assert!(matches!(
            Opening::new(Q, base(2, n), Kind::Vector(37)),
            Err(Error::Parameter(_))
        ));
        assert_eq!(
            Opening::new(Q, base(3, n), Kind::Ext(6)).unwrap().check(),
            n
        );
        assert_eq!(
            Opening::new(Q, base(3, n), Kind::Vector(37))
                .unwrap()
                .check(),
            n
        );
    }
    let masked_two = HachiChoices {
        b: 2,
        ..HachiChoices::toy_hiding(16)
    };
    assert!(matches!(
        Opening::new(Q, masked_two, Kind::Vector(1)),
        Err(Error::Parameter(_))
    ));
    assert_eq!(
        Opening::new(Q_MAX, base(256, 1), Kind::Ext(2))
            .unwrap()
            .check(),
        1
    );
    let refused = |b: u64| -> usize {
        let Ok(pcs) = HachiPcs::<K>::new(Q_MAX, base(b, 0)) else {
            return 16;
        };
        (0..16u64)
            .filter(
                |seed| match pcs.commit_multilinear_ext(&exts(Q_MAX, *seed, 1 << 6), &SEED) {
                    Ok(_) => false,
                    Err(Error::Shape(_)) => true,
                    Err(e) => panic!("b {b}: {e}"),
                },
            )
            .count()
    };
    assert_eq!(refused(256), 0);
    assert!(refused(257) > 0);
    for b in [259, 1 << 20, Q_MAX] {
        assert_eq!(refused(b), 16, "b {b}");
    }
}

// Sizes and choices at which the size computations once overflowed, with overflow checks on as in
// the test profile and the fuzz targets: the parameters now refuse the choices, and the layouts
// refuse the sizes, with errors.

/// Bases above [`MAX_BASE`] are refused by the parameters, among them those of $2^{62} - 5$ or
/// more, at which $K (b + 5)$ in the word counts and the decoder overflowed a `usize`.
#[test]
fn bases_above_the_largest_are_refused() {
    for b in [MAX_BASE + 1, (1 << 62) - 5, Q_MAX] {
        let choices = HachiChoices {
            b,
            ..HachiChoices::toy(16)
        };
        assert!(matches!(
            params::check(&choices, Q_MAX, K),
            Err(Error::Parameter(_))
        ));
        assert!(matches!(
            HachiPcs::<K>::new(Q_MAX, choices),
            Err(Error::Parameter(_))
        ));
    }
}

/// Heights above [`MAX_HEIGHT`], up to `usize::MAX`, at which the layouts, the word counts and the
/// decoder overflowed, are refused by the parameters.
#[test]
fn huge_heights_are_refused() {
    let toy = HachiChoices::toy(16);
    let hiding = HachiChoices::toy_hiding(16).hiding.unwrap();
    for n in [MAX_HEIGHT + 1, usize::MAX] {
        for choices in [
            HachiChoices {
                n_a: n,
                ..toy.clone()
            },
            HachiChoices {
                n_b: n,
                ..toy.clone()
            },
            HachiChoices {
                n_d: n,
                ..toy.clone()
            },
            HachiChoices {
                hiding: Some(Hiding { n_a: n, ..hiding }),
                ..toy.clone()
            },
        ] {
            assert!(matches!(
                HachiPcs::<K>::new(Q, choices),
                Err(Error::Parameter(_))
            ));
        }
    }
}

/// The masks' $\lambda$ above [`MAX_LAMBDA`], up to `u32::MAX`, at which the masks' widths
/// overflowed a `u32`, is refused by the parameters.
#[test]
fn huge_lambda_is_refused() {
    let hiding = HachiChoices::toy_hiding(16).hiding.unwrap();
    for lambda in [MAX_LAMBDA + 1, u32::MAX] {
        let choices = HachiChoices {
            hiding: Some(Hiding { lambda, ..hiding }),
            ..HachiChoices::toy(16)
        };
        assert!(matches!(
            HachiPcs::<K>::new(Q, choices),
            Err(Error::Parameter(_))
        ));
    }
}

/// The layouts, schedules and word counts of 58 to 130 variables and of vectors of $2^{55}$
/// elements or more (where a `usize` holds such lengths), at which the products of powers of two
/// overflowed, give errors and no panic.
#[test]
fn many_variables_are_errors() {
    let pcs = HachiPcs::<K>::new(Q, HachiChoices::toy(16)).unwrap();
    let hiding = HachiPcs::<K>::new(Q, HachiChoices::toy_hiding(16)).unwrap();
    for vars in 58..=130 {
        assert!(pcs.multilinear_ext_layout(vars).is_err());
        assert!(pcs.multilinear_ext_proof_words(vars).is_err());
        assert!(pcs.multilinear_layout(vars).is_err());
        assert!(pcs.multilinear_proof_words(vars).is_err());
        assert!(hiding.multilinear_ext_proof_words(vars).is_err());
    }
    for len in (55..u64::BITS).filter_map(|shift| 1usize.checked_shl(shift)) {
        assert!(pcs.vector_proof_words(len).is_err());
        assert!(hiding.vector_proof_words(len).is_err());
        assert!(hiding.merged_proof_words(4, [len, 1]).is_err());
    }
}
