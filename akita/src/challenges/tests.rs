use super::norm::{Tables, pi_for_tests};
use super::*;
use crate::fs::Fs;
use num_traits::ToPrimitive;
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;

/// $\log_2 x$ from the top 64 bits of $x \gt 0$.
fn log2(x: &BigUint) -> f64 {
    let bits = x.bits();
    let shift = bits.saturating_sub(64);
    let top = (x >> shift).to_u64().expect("64 bits");
    shift as f64 + (top as f64).log2()
}

/// $n/m$ rounded to `places` decimals, as `0.ddd` (for $n \lt m$).
fn decimal(n: &BigUint, m: &BigUint, places: u32) -> String {
    let scale = BigUint::from(10u32).pow(places);
    let rounded = (n * scale * 2u32 + m) / (m * 2u32);
    format!(
        "0.{:0>width$}",
        rounded.to_string(),
        width = places as usize
    )
}

const LADDER: [Family; 7] = [D64, D64_L2, D128, D256, D512, D1024, D2048];

#[test]
fn the_family_sizes_are_exact() {
    // |C| from Python's math.comb, an independent computation of the formula of Section 3.2. The
    // two base families of Table 12 equal the certificates' `N_raw`.
    let want = [
        ("361715808335458406596740595030299770880", "128.088124"),
        ("1512629743948280609404551579217617223680", "130.152255"),
        ("1046949673839956231392050469602223718400", "129.621388"),
        ("2873108161471518200301057969538203648000", "131.077808"),
        ("9199786586262131287497438799052406784000", "132.756796"),
        ("4069181022856403792614811098145154400256", "131.579934"),
        ("4104791606272547937531823442014408540160", "131.592505"),
    ];
    for (family, (size, bits)) in LADDER.iter().zip(want) {
        assert_eq!(family.size().to_string(), size, "{family:?}");
        assert_eq!(format!("{:.6}", log2(&family.size())), bits, "{family:?}");
        assert_eq!(
            Family::new(family.degree(), family.ones(), family.twos()),
            Ok(*family)
        );
        assert!(family.size() >= BigUint::one() << 128, "{family:?}");
    }
    // The reference's ladder stores the floors of these logarithms.
    for (family, floor) in [D64, D128, D256, D512, D1024, D2048]
        .iter()
        .zip([128u32, 129, 131, 132, 131, 131])
    {
        assert_eq!(log2(&family.size()).floor() as u32, floor, "{family:?}");
    }
    // The norms: omega and the largest coefficient.
    assert_eq!((D64.weight(), D64.l1(), D64.linf()), (41, 51, 2));
    assert_eq!((D64_L2.weight(), D64_L2.l1(), D64_L2.linf()), (42, 53, 2));
    assert_eq!((D128.weight(), D128.l1(), D128.linf()), (31, 31, 1));
    // Families that do not exist.
    assert!(Family::new(48, 1, 0).is_err());
    assert!(Family::new(2, 1, 0).is_err());
    assert!(Family::new(8192, 1, 0).is_err());
    assert!(Family::new(64, 0, 0).is_err());
    assert!(Family::new(64, 40, 25).is_err());
    assert!(Family::new(64, 64, 0).is_ok());
}

#[test]
fn the_certified_floors_are_those_of_table_12() {
    for (certified, q1, p0, bits, floor, r) in [
        (
            D64_L2_FILTERED,
            "0.02390904",
            "0.23491065",
            "128.062439",
            "355332842887957753779026572075354372186",
            212u64,
        ),
        (
            D128_FILTERED,
            "0.00812072",
            "0.48027391",
            "128.563317",
            "502822610611069237129947393810277364817",
            124,
        ),
    ] {
        let (numerator, denominator) = certified.p0();
        assert_eq!(decimal(&numerator, &denominator, 8), p0);
        // q1* = (1 - p0) / (d/2).
        let d = certified.family.degree();
        let q1_numerator = (&denominator - &numerator) * 2u32;
        let q1_denominator = &denominator * d as u64;
        assert_eq!(decimal(&q1_numerator, &q1_denominator, 8), q1);
        let accepted = certified.accepted_floor();
        assert_eq!(accepted.to_string(), floor);
        assert_eq!(format!("{:.6}", log2(&accepted)), bits);
        // The paper's exact check |C_0| p0 >= 2^128.
        assert!(accepted >= BigUint::one() << 128);
        assert!(accepted <= certified.family.size());
        // r = omega eps, and h is the least integer with h^2 > 8 r^2.
        assert_eq!(certified.family.l1() * certified.epsilon, r);
        assert!(certified.margin_holds());
        let smaller = Certified {
            margin: certified.margin - 1,
            ..certified
        };
        assert!(!smaller.margin_holds());
        let filter = certified.filter().unwrap();
        assert_eq!(filter.degree(), d);
        assert_eq!(filter.threshold(), certified.threshold);
    }
}

/// A [`Draw`] that replays a path of choices, extends it with zeros, and records the ranges.
struct Replay {
    path: Vec<u64>,
    ranges: Vec<u64>,
}

impl Draw for Replay {
    fn below(&mut self, n: u64) -> Result<u64> {
        let k = self.ranges.len();
        if k == self.path.len() {
            self.path.push(0);
        }
        self.ranges.push(n);
        Ok(self.path[k])
    }
}

/// Every outcome of [`Family::draw`] with the number of sequences of draws that give it, and the
/// number of sequences. Every sequence has the same ranges, $d, d - 1, \dots, d - s + 1$ then $s$
/// times 2, so every sequence has the same probability.
fn enumerate(family: &Family) -> (BTreeMap<Vec<i64>, u64>, u64) {
    let mut outcomes = BTreeMap::new();
    let mut prefix = Vec::new();
    let mut sequences = 0u64;
    loop {
        let mut replay = Replay {
            path: prefix,
            ranges: Vec::new(),
        };
        let c = family.draw(&mut replay).unwrap();
        *outcomes.entry(c).or_insert(0) += 1;
        sequences += 1;
        let Replay { mut path, ranges } = replay;
        // The next sequence: increment the deepest draw that has room, drop the ones after it.
        loop {
            let Some(last) = path.len().checked_sub(1) else {
                return (outcomes, sequences);
            };
            path[last] += 1;
            if path[last] < ranges[last] {
                break;
            }
            path.pop();
        }
        prefix = path;
    }
}

fn factorial(n: usize) -> u64 {
    (1..=n as u64).product()
}

#[test]
fn a_draw_is_exactly_uniform_on_its_family() {
    for (d, ones, twos) in [
        (4usize, 1usize, 0usize),
        (4, 1, 1),
        (4, 2, 2),
        (4, 0, 3),
        (8, 2, 1),
        (8, 3, 0),
        (16, 1, 2),
    ] {
        let family = Family::new(d, ones, twos).unwrap();
        let (outcomes, sequences) = enumerate(&family);
        let s = ones + twos;
        assert_eq!(
            sequences,
            (factorial(d) / factorial(d - s)) << s,
            "{family:?}"
        );
        assert_eq!(
            BigUint::from(outcomes.len()),
            family.size(),
            "{family:?}: every member is reached"
        );
        for (c, count) in &outcomes {
            assert!(family.contains(c), "{family:?}: {c:?}");
            assert_eq!(
                *count,
                factorial(ones) * factorial(twos),
                "{family:?}: {c:?}"
            );
        }
    }
}

#[test]
fn draws_are_members() {
    let mut prg = ShakePrg::new(&[3; 32], b"kafes-akita/test/challenges", 0);
    for family in LADDER {
        for _ in 0..200 {
            let c = family.draw(&mut FromRng(&mut prg)).unwrap();
            assert!(family.contains(&c), "{family:?}");
        }
    }
    assert!(!D128.contains(&[0; 64]));
    let mut c = vec![0i64; 128];
    c[..31].fill(1);
    assert!(D128.contains(&c));
    c[0] = 3;
    assert!(!D128.contains(&c));
}

#[test]
fn each_coordinate_reads_its_own_stream() {
    let seed = [5u8; 32];
    let all = draw_coordinates(&seed, &D64, None, 20).unwrap();
    for (u, c) in all.iter().enumerate() {
        let mut prg = ShakePrg::new(&seed, DOMAIN, u as u64);
        assert_eq!(
            *c,
            D64.draw(&mut FromRng(&mut prg)).unwrap(),
            "coordinate {u}"
        );
    }
    assert_eq!(draw_coordinates(&seed, &D64, None, 7).unwrap(), all[..7]);
    for u in 1..all.len() {
        assert_ne!(all[u], all[u - 1]);
    }
    // Filtered coordinates pass the filter.
    let filter = D64_L2_FILTERED.filter().unwrap();
    let accepted = draw_coordinates(&seed, &D64_L2, Some(&filter), 20).unwrap();
    for c in &accepted {
        assert!(D64_L2.contains(c));
        assert!(filter.accepts(c).unwrap());
    }
    assert!(matches!(
        draw_coordinates(&seed, &D128, Some(&filter), 1),
        Err(Error::Parameter(_))
    ));
}

#[test]
fn the_transcript_binds_the_family_and_the_count() {
    let filter = D128_FILTERED.filter().unwrap();
    let mut prover = Fs::new(&[1; 32]);
    let mut verifier = prover.clone();
    let a = prover
        .fold_challenges(b"fold", &D128, Some(&filter), 6)
        .unwrap();
    let b = verifier
        .fold_challenges(b"fold", &D128, Some(&filter), 6)
        .unwrap();
    assert_eq!(a, b);
    assert_eq!(prover.digest(), verifier.digest());
    let draw = |family: &Family, filter: Option<&Filter>, count: usize| {
        Fs::new(&[1; 32])
            .fold_challenges(b"fold", family, filter, count)
            .unwrap()
    };
    // Another count, another filter or no filter: other seeds, so other first coordinates.
    assert_ne!(draw(&D128, Some(&filter), 7)[0], a[0]);
    assert_ne!(draw(&D128, None, 6)[0], a[0]);
    assert_eq!(descriptor(&D128, None).len(), 25);
    assert_eq!(descriptor(&D128, Some(&filter)).len(), 49);
}

#[test]
fn the_tables_are_the_references() {
    // pi in units of 2^-61, as the reference's `pi_enclosure` gives it.
    let (lo, hi, scale) = pi_for_tests();
    assert_eq!(scale, 61);
    assert_eq!((lo, hi), (7244019458077122644, 7244019458077123100));
    let pi = core::f64::consts::PI * (1u64 << 61) as f64;
    assert!((lo as f64) <= pi && pi <= hi as f64);
    // C then S as little-endian i64 for d = 4, ..., 2048 at nu = 48. The digest is that of the
    // reference's own code: its `build_tables` and the functions it calls (op_norm.rs at
    // c0cb822f, lines 47 to 56 and 412 to 623) copied unchanged into a driver that writes these
    // bytes, built with rustc 1.100.0 -O.
    let mut hasher = Sha256::new();
    for log_d in 2..=11 {
        let tables = Tables::new(1 << log_d, 48).unwrap();
        assert_eq!(tables.error(), 1, "d = {}", 1 << log_d);
        for v in tables.cos().iter().chain(tables.sin()) {
            hasher.update(v.to_le_bytes());
        }
    }
    let digest: String = hasher
        .finalize()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    assert_eq!(
        digest,
        "df826d5b85dc7ad33c8dba00afc61e9554f04fe0aba4805c7a33cad805062b2f"
    );
}

#[test]
fn the_tables_are_within_their_bound_of_cosine_and_sine() {
    // The f64 values are within 0.25 of 2^48 cos(pi t/d) (an angle error of a few units of 2^-53
    // and the libm error, scaled by 2^48), so an entry within its bound of the true value is within
    // the bound plus 0.25 of them. An independent check at 70 digits (Python's decimal module)
    // found every entry within 0.9958 for d up to 2048.
    for d in [4usize, 8, 64, 128, 2048] {
        let tables = Tables::new(d, 48).unwrap();
        let scale = (1u64 << 48) as f64;
        let bound = tables.error() as f64 + 0.25;
        for t in 0..2 * d {
            let angle = core::f64::consts::PI * t as f64 / d as f64;
            let (c, s) = (tables.cos()[t] as f64, tables.sin()[t] as f64);
            assert!(
                (c - scale * angle.cos()).abs() <= bound,
                "cos: d = {d}, t = {t}"
            );
            assert!(
                (s - scale * angle.sin()).abs() <= bound,
                "sin: d = {d}, t = {t}"
            );
        }
    }
    for (d, nu) in [(6usize, 48u32), (2, 48), (8192, 48), (64, 0), (64, 57)] {
        assert!(Tables::new(d, nu).is_err(), "d = {d}, nu = {nu}");
    }
    // An error bound below the tables' would not be sound, and a threshold of 0 is refused.
    assert!(Filter::new(64, 48, 0, 18, 53).is_err());
    assert!(Filter::new(64, 48, 4, 0, 53).is_err());
    assert!(Filter::new(64, 48, 4, 18, 53).is_ok());
    // Accumulators beyond i128 are refused.
    assert!(Filter::new(64, 56, 4, u64::MAX, 53).is_err());
}

#[test]
fn a_monomial_is_accepted_strictly_above_its_norm() {
    // rho(m X^j) = m exactly, and the predicate's slack rejects the tie.
    for d in [64usize, 128] {
        for m in [1i64, 2, 5] {
            for j in [0usize, 1, 3, d - 1] {
                let mut c = vec![0i64; d];
                c[j] = m;
                let m = m as u64;
                let at = |threshold: u64| {
                    Filter::new(d, 48, 4, threshold, m)
                        .unwrap()
                        .accepts(&c)
                        .unwrap()
                };
                if m > 1 {
                    assert!(!at(m - 1), "d = {d}, m = {m}, j = {j}");
                }
                assert!(!at(m), "d = {d}, m = {m}, j = {j}");
                assert!(at(m + 1), "d = {d}, m = {m}, j = {j}");
            }
        }
    }
    // A challenge of another length or a larger l1 norm than the filter covers.
    let filter = D128_FILTERED.filter().unwrap();
    assert!(matches!(filter.accepts(&[0; 64]), Err(Error::Shape(_))));
    assert!(matches!(
        filter.accepts(&[2; 128]),
        Err(Error::Parameter(_))
    ));
}

/// $\rho(c)^2 = \max_k |c(\zeta_k)|^2$ over all $d$ frequencies, in doubles.
fn rho_squared(c: &[i64]) -> f64 {
    let d = c.len();
    (0..d)
        .map(|k| {
            let base = (2 * k + 1) as f64 * core::f64::consts::PI / d as f64;
            let (mut re, mut im) = (0.0f64, 0.0f64);
            for (j, x) in c.iter().enumerate().filter(|(_, x)| **x != 0) {
                re += *x as f64 * (base * j as f64).cos();
                im += *x as f64 * (base * j as f64).sin();
            }
            re * re + im * im
        })
        .fold(0.0, f64::max)
}

#[test]
fn the_filter_is_sound_and_accepts_the_certified_subset() {
    for (certified, draws) in [(D64_L2_FILTERED, 3000usize), (D128_FILTERED, 3000)] {
        let family = certified.family;
        let filter = certified.filter().unwrap();
        // The reference's predicate, with the error bound that its construction computes.
        let reference = Filter::new(
            family.degree(),
            certified.precision,
            1,
            certified.threshold,
            family.l1(),
        )
        .unwrap();
        let t = certified.threshold as f64;
        let mut prg = ShakePrg::new(&[9; 32], b"kafes-akita/test/filter", family.degree() as u64);
        let mut accepted = 0usize;
        let mut only_reference = 0usize;
        for _ in 0..draws {
            let c = family.draw(&mut FromRng(&mut prg)).unwrap();
            let rho2 = rho_squared(&c);
            let accepts = filter.accepts(&c).unwrap();
            // One frequency of each conjugate pair decides as all d frequencies do.
            assert_eq!(accepts, filter.accepts_full_spectrum(&c).unwrap());
            // Accepted challenges have rho <= Gamma (Theorem H.1, right inclusion), with room
            // for the rounding of the doubles.
            let reference_accepts = reference.accepts(&c).unwrap();
            if accepts {
                accepted += 1;
                assert!(rho2 <= t * t + 1e-6, "rho^2 = {rho2} accepted: {c:?}");
                assert!(reference_accepts);
            } else if reference_accepts {
                only_reference += 1;
            }
            // Challenges with rho below tau_Gamma = Gamma - h/2^48 are accepted (left
            // inclusion), checked below Gamma - 1e-9 < tau_Gamma.
            if rho2.sqrt() < t - 1e-9 {
                assert!(accepts, "rho^2 = {rho2} rejected: {c:?}");
            }
        }
        // The two predicates differ only near the threshold (module documentation), and not on
        // these draws.
        assert_eq!(only_reference, 0);
        // The accepted fraction is at least p0, the certified probability of rho < tau_Gamma,
        // up to three standard deviations of the sampling.
        let (numerator, denominator) = certified.p0();
        let p0 = numerator.to_f64().unwrap() / denominator.to_f64().unwrap();
        let sigma = (p0 * (1.0 - p0) / draws as f64).sqrt();
        let rate = accepted as f64 / draws as f64;
        assert!(rate >= p0 - 3.0 * sigma, "rate {rate} against p0 {p0}");
    }
}
