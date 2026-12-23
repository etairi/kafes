//! The presets against the key numbers of `tools/params.py`, the levels' checks at their
//! boundaries, and the heuristic $\eta$ against its formula in floating point.

use super::*;
use crate::params::tests::toy;
use PresetField::{P128K4, P128K8, P255K8, P512K16};

/// Per set: the field, $\lambda$, the variables, the commitment's and the proof's bytes, the
/// Module-SIS bounds (inner and outer), and the whole bits of the knowledge error, of the
/// statistical errors of hiding and of the restart, as `tools/params.py` computes them with its own
/// copy of the crate's formulas (`tools/sets.jsonl`).
#[allow(clippy::type_complexity)]
#[rustfmt::skip]
const EXPECTED: [(PresetField, u32, usize, usize, usize, &str, &str, u32, u32, u32); 24] = [
    (P128K4, 100, 16, 76801, 277141, "70936574668904533144371200000", "346804172579937486885120", 101, 132, 1236),
    (P128K4, 100, 18, 153601, 384533, "811712878706477068871270400000", "186923321963813806683200", 101, 132, 1348),
    (P128K4, 100, 20, 159745, 685077, "3376977025963506774677913600000", "352048621735318927325120", 101, 132, 1347),
    (P128K4, 100, 22, 356353, 1024789, "13003711600148438001175756800000", "1160148061611821187138240", 101, 132, 1347),
    (P128K8, 100, 16, 73729, 270101, "2409669830142957977600000", "412480612431239417660160", 101, 132, 1235),
    (P128K8, 100, 18, 153601, 405077, "13379983588711674675200000", "188620222069467829901120", 101, 132, 1348),
    (P128K8, 100, 20, 153601, 763349, "92451433124948187545600000", "418945549405930657418560", 101, 132, 1347),
    (P128K8, 100, 22, 368641, 1084821, "409959730615919679897600000", "4277104566874719073213440", 101, 132, 1460),
    (P255K8, 100, 16, 73729, 360805, "389916729998809248510771200000", "46803733504268530053120", 101, 132, 1348),
    (P255K8, 100, 18, 153601, 527205, "435387697296332601792921600000", "389146312698350641860800", 101, 132, 1348),
    (P255K8, 100, 20, 356353, 733157, "6446178217587615891927859200000", "1160148061609655892137280", 101, 132, 1347),
    (P255K8, 100, 22, 372737, 1366117, "12746979800042114656711475200000", "12478458649187205614022720", 101, 132, 1346),
    (P255K8, 128, 16, 100353, 399781, "928832082348473019100456188928", "724150472843731724105400", 128, 132, 1574),
    (P255K8, 128, 18, 212993, 566885, "2462645993536024016076881703936", "13760272525962834530056176", 128, 132, 1574),
    (P255K8, 128, 20, 212993, 1063461, "9591879920445768327648174325760", "267350823068591101681115592", 128, 132, 1686),
    (P255K8, 128, 22, 442369, 1552421, "162052405980728580420019160666112", "60712291477534533747493152", 128, 132, 1799),
    (P512K16, 100, 16, 153601, 385093, "811712880147504322261811200000", "186923321963813806683200", 101, 132, 1348),
    (P512K16, 100, 18, 159745, 686149, "3376977032636531949436928000000", "352048621735318927325120", 101, 132, 1347),
    (P512K16, 100, 20, 356353, 1025861, "13003711623371543566981529600000", "1160148061611821187138240", 101, 132, 1347),
    (P512K16, 100, 22, 774145, 1465221, "38404361247403906864408166400000", "49894352225554903854532160", 101, 132, 1460),
    (P512K16, 128, 16, 212993, 429957, "1609460238406789562546819488768", "12627472920685170261084552", 128, 132, 1574),
    (P512K16, 128, 18, 212993, 776261, "7192947992698013809670716517376", "202039566729011583661019568", 128, 132, 1686),
    (P512K16, 128, 20, 442369, 1137157, "77449805818493366011008187444224", "24840455929445560587106976", 128, 132, 1800),
    (P512K16, 128, 22, 917505, 1650309, "341049573371819149890268839884800", "248826532582248353584704216", 128, 132, 1799),
];

fn level(lambda: u32) -> Security {
    if lambda == 128 {
        Security::bits128()
    } else {
        Security::bits100()
    }
}

#[test]
fn every_preset_holds_and_reproduces_its_numbers() {
    assert_eq!(PRESETS.len(), EXPECTED.len());
    for (preset, e) in PRESETS.iter().zip(EXPECTED) {
        let (field, lambda, vars, com, proof, inner, outer, knowledge, hiding, restart) = e;
        assert_eq!(
            (preset.field, preset.lambda, preset.vars),
            (field, lambda, vars)
        );
        let p = JindoParams::preset(field, vars, level(lambda)).unwrap();
        let c = p.choices();
        assert_eq!(p.vars(), vars);
        assert_eq!((c.b, c.k), (field.base(), field.digits()));
        assert_eq!((c.chi, c.batch, c.log_m), (c.b, 1, (449, 512)));
        // sigma is the least that ln M = 449/512 allows, and the attempts are ceil(lambda M) + 1.
        assert_eq!(c.least_sigma().unwrap(), c.sigma);
        let m = (449.0f64 / 512.0).exp();
        assert_eq!(c.attempts, (f64::from(lambda) * m).ceil() as u32 + 1);
        assert_eq!(p.commitment_bytes(), com, "{field:?} {lambda} {vars}");
        assert_eq!(p.proof_bytes(1), proof, "{field:?} {lambda} {vars}");
        assert_eq!(p.bounds().sis_inner.to_string(), inner);
        assert_eq!(p.bounds().sis_outer.to_string(), outer);
        assert_eq!(p.knowledge_error_bits(), knowledge);
        assert_eq!(p.hiding_error_bits(), hiding);
        assert_eq!(p.restart_error_bits(), restart);
        assert!(knowledge >= lambda && hiding >= lambda && restart >= lambda);
        // Two primes per modulus, the fewest below 2^62 above the bounds.
        assert_eq!((c.q.len(), c.q_o.len()), (2, 2));
        assert!(p.bounds().sis_inner < *p.q() && p.bounds().sis_outer < *p.q_o());
    }
}

#[test]
fn every_field_size_and_level_has_one_preset() {
    for field in PresetField::ALL {
        let levels: &[Security] = match field {
            P128K4 | P128K8 => &[Security::bits100()],
            P255K8 | P512K16 => &[Security::bits100(), Security::bits128()],
        };
        for vars in PRESET_VARS {
            for &level in levels {
                let n = PRESETS
                    .iter()
                    .filter(|p| p.field == field && p.vars == vars && p.lambda == level.lambda())
                    .count();
                assert_eq!(n, 1, "{field:?} {vars} {level:?}");
            }
        }
    }
    // The fields of 128 bits have no set at 128 bits, and the sizes are those of PRESET_VARS.
    for field in [P128K4, P128K8] {
        assert!(matches!(
            JindoParams::preset(field, 16, Security::bits128()),
            Err(Error::Parameter(_))
        ));
    }
    for vars in [0, 15, 17, 24] {
        assert!(JindoParams::preset(P255K8, vars, Security::bits100()).is_err());
    }
    assert_eq!(Security::default(), Security::bits128());
    assert_eq!(Security::bits100().lambda(), 100);
}

/// The weights are the least at their levels: one less leaves the knowledge error above
/// $2^{-\lambda}$, everything else unchanged.
#[test]
fn the_weights_are_the_least() {
    for preset in &PRESETS {
        let mut c = preset.choices();
        c.weight -= 1;
        let p = JindoParams::new(c).unwrap();
        assert!(
            p.knowledge_error_bits() < preset.lambda,
            "{:?} {} {}",
            preset.field,
            preset.lambda,
            preset.vars
        );
    }
}

/// $\log_2$ of the heuristic $\eta$ (module documentation) in floating point, with its floors.
fn eta_log2(p_log2: f64, d: f64, w: u64, challenges_log2: f64) -> f64 {
    let wf = w as f64;
    let beta: f64 = (0..w).map(|i| (d / (d - i as f64)).log2()).sum();
    let s = -0.5 * (2.0 * d).log2();
    let gamma = ln_gamma((wf + 1.0) / 2.0) / core::f64::consts::LN_2;
    let moment = wf * s + wf / 2.0 + gamma - 0.5 * core::f64::consts::PI.log2();
    let (hi, lo) = (moment.max(-p_log2), moment.min(-p_log2));
    let heuristic = beta + hi + (1.0 + (lo - hi).exp2()).log2();
    heuristic.max(-p_log2).max(-challenges_log2)
}

/// $\ln \Gamma(x)$ for $x \ge 1/2$ a multiple of $1/2$, from $\Gamma(1) = 1$ and $\Gamma(1/2) =
/// \sqrt\pi$.
fn ln_gamma(x: f64) -> f64 {
    let (mut y, mut acc) = if x.fract() == 0.0 {
        (1.0, 0.0)
    } else {
        (0.5, 0.5 * core::f64::consts::PI.ln())
    };
    while y < x {
        acc += y.ln();
        y += 1.0;
    }
    acc
}

fn log2_ratio(x: &(BigUint, BigUint)) -> f64 {
    let f = |v: &BigUint| {
        let shift = v.bits().saturating_sub(64);
        ((v >> shift).to_u64_digits().first().copied().unwrap_or(0) as f64).log2() + shift as f64
    };
    f(&x.0) - f(&x.1)
}

#[test]
fn eta_follows_its_formula() {
    let p255 = BigUint::from(PresetField::P255K8.base()).pow(8) + 1u32;
    let p128 = BigUint::from(PresetField::P128K4.base()).pow(4) + 1u32;
    for p in [&p255, &p128] {
        let p_log2 = log2_ratio(&(p.clone(), BigUint::one()));
        for d in [512u64, 1024, 2048] {
            for w in [20u64, 35, 39, 40, 41, 53, 54] {
                let challenges = kafes_sampling::l1ball::count_sparse(d as usize, w);
                let exact = log2_ratio(&eta(p, d, w, &challenges));
                let real = eta_log2(p_log2, d as f64, w, log2_ratio(&(challenges, 1u32.into())));
                // An upper bound, above the real value by the rounding of 1/sqrt(pi d) at most.
                assert!(
                    exact >= real - 1e-9 && exact <= real + 1e-6,
                    "{d} {w}: {exact} {real}"
                );
            }
        }
    }
    // The paper's weight 35 at d = 1024 for the reference's field: eta = 2^-126.64, and 2 d eta =
    // 2^-127.01 at w = 39 and 2^-129.81 at w = 40.
    let e = |w| {
        let challenges = kafes_sampling::l1ball::count_sparse(1024, w);
        log2_ratio(&eta(&p255, 1024, w, &challenges))
    };
    assert!((e(35) + 126.64).abs() < 0.01);
    assert!((e(39) + 11.0 + 127.01).abs() < 0.01);
    assert!((e(40) + 11.0 + 129.81).abs() < 0.01);
}

#[test]
fn the_errors_meet_their_boundaries() {
    // bits_below at exact powers of two and just above them.
    let one = BigUint::one();
    for k in [0u32, 1, 5, 100, 200] {
        let den = &one << k;
        assert_eq!(bits_below(&one, &den), k);
        assert_eq!(
            bits_below(&(&one + 1u32), &(&den + 1u32)),
            k.saturating_sub(1)
        );
    }
    assert_eq!(bits_below(&BigUint::from(3u32), &BigUint::from(2u32)), 0);
    // The toy sets have far less: a weight of 8 at d = 64 and 32 attempts.
    let p = JindoParams::new(toy(4294967276, 8, 1)).unwrap();
    assert!(p.knowledge_error_bits() < 40);
    // The restart's 2^-21 and a little more.
    assert_eq!(p.restart_error_bits(), 21);
    assert_eq!(p.hiding_error_bits(), 20);
}
