use super::*;
use crate::challenges::Family;
use crate::schedule::{Level, Terminal};

fn family(v: &serde_json::Value) -> Family {
    let a = v.as_array().unwrap();
    Family::new(
        a[0].as_u64().unwrap() as usize,
        a[1].as_u64().unwrap() as usize,
        a[2].as_u64().unwrap() as usize,
    )
    .unwrap()
}

fn candidate(v: &serde_json::Value) -> (String, Schedule) {
    let u = |v: &serde_json::Value, k: &str| v[k].as_u64().unwrap();
    let levels = v["levels"]
        .as_array()
        .unwrap()
        .iter()
        .map(|l| Level {
            d_a: u(l, "d_a") as usize,
            method: match u(l, "d_car") {
                0 => OpeningMethod::Trace,
                d_car => OpeningMethod::Packing {
                    d_car: d_car as usize,
                },
            },
            n_a: u(l, "n_a") as usize,
            block: u(l, "block") as usize,
            b_open: u(l, "b_open"),
            d_b: u(l, "d_b") as usize,
            n_b: u(l, "n_b") as usize,
            slices: u(l, "slices") as usize,
            family: family(&l["family"]),
            b_fold: u(l, "b_fold"),
            fold_digits: u(l, "fold_digits") as usize,
            d_d: u(l, "d_d") as usize,
            n_d: u(l, "n_d") as usize,
            b_quot: u(l, "b_quot"),
            b_range: u(l, "b_range"),
            nonces: u(l, "nonces") as u32,
            compressed: l["compressed"].as_bool().unwrap(),
        })
        .collect();
    let t = &v["terminal"];
    let terminal = Terminal {
        d_a: u(t, "d_a") as usize,
        n_a: u(t, "n_a") as usize,
        block: u(t, "block") as usize,
        family: family(&t["family"]),
        bound: u(t, "bound"),
        nonces: u(t, "nonces") as u32,
    };
    (
        v["name"].as_str().unwrap().to_string(),
        Schedule {
            variables: u(v, "variables") as usize,
            base: u(v, "base"),
            levels,
            terminal,
        },
    )
}

fn report(name: &str, schedule: &Schedule) {
    let plan = match schedule.plan() {
        Ok(p) => p,
        Err(e) => {
            println!("CAND {name} ERROR {e}");
            return;
        }
    };
    let terms = plan.error_terms().unwrap();
    println!(
        "CAND {name} proof {} ke {} fs {} queries {} field {}",
        crate::encode::proof_bytes(&plan),
        schedule.knowledge_error_bits().unwrap(),
        plan.fiat_shamir_bits(QUERY_BUDGET).unwrap(),
        plan.honest_queries(),
        terms.field,
    );
    for (h, f) in plan.folds.iter().enumerate() {
        println!(
            "LAYOUT {name} {h} {} {} {} {} {}",
            f.input.variables,
            f.layout.len,
            f.layout.variables,
            f.layout.relation_rows,
            f.input.blocks
        );
    }
    for i in plan.sis_instances() {
        println!(
            "PROBE {name} {} {} {} {} {} {P32}",
            i.place(),
            i.matrix,
            i.rows,
            i.bound,
            i.cols
        );
    }
}

/// Prints the plan, the sizes and the instances of the candidate schedules of the JSON file at
/// `AKITA_CANDIDATES` (one schedule per line), for the choice of the presets.
#[test]
#[ignore]
fn explore() {
    let Ok(path) = std::env::var("AKITA_CANDIDATES") else {
        return;
    };
    for line in std::fs::read_to_string(path).unwrap().lines() {
        if line.trim().is_empty() {
            continue;
        }
        let v: serde_json::Value = serde_json::from_str(line).unwrap();
        let (name, schedule) = candidate(&v);
        report(&name, &schedule);
    }
}

/// The honest prover's queries: every seed squeezed in an opening of each test schedule, against
/// [`Plan::honest_queries`] less the nonces that were not tried.
#[test]
fn the_honest_queries_are_counted() {
    use crate::fs::QUERIES;
    use crate::testing::{SEED, four_levels, points, residues, three_levels, two_levels};
    use crate::{Akita, Ext};
    let schedules = [
        two_levels(),
        three_levels(false),
        three_levels(true),
        four_levels([false, false]),
        four_levels([true, false]),
        four_levels([true, true]),
    ];
    for schedule in schedules {
        let plan = schedule.plan().unwrap();
        let akita = Akita::new(&schedule, &SEED).unwrap();
        let f = residues(3, 1 << schedule.variables);
        let point: Vec<Ext<4>> = points(4, schedule.variables);
        let value = akita.evaluate(&f, &point).unwrap();
        let (commitment, opening) = akita.commit(&f).unwrap();
        QUERIES.with(|q| q.set(0));
        let proof = akita
            .prove(&[1; 32], &commitment, &opening, &point, &value)
            .unwrap();
        let counted = QUERIES.with(|q| q.get());
        let untried: u64 = plan
            .folds
            .iter()
            .zip(&proof.folds)
            .map(|(f, p)| u64::from(f.nonces - 1 - p.nonce))
            .sum::<u64>()
            + u64::from(plan.terminal.nonces - 1 - proof.terminal.nonce);
        assert_eq!(counted + untried, plan.honest_queries());
        // The verifier squeezes the same seeds as the accepted trials.
        QUERIES.with(|q| q.set(0));
        akita
            .verify(&[1; 32], &commitment, &point, &value, &proof)
            .unwrap();
        let tried: u64 = proof.folds.iter().map(|p| u64::from(p.nonce)).sum::<u64>()
            + u64::from(proof.terminal.nonce);
        assert_eq!(QUERIES.with(|q| q.get()) + tried, counted);
    }
}

/// The name of a preset in the costed file: its level and its variables.
fn preset_name(variables: usize) -> String {
    format!("100-v{variables}")
}

/// Every preset's Module-SIS instances as `PROBE` lines, the input of `tools/lgsa_actual.py`
/// (`tools/probe.txt`):
///
/// ```text
/// cargo test -p kafes-akita --lib probe -- --ignored --nocapture | grep '^PROBE'
/// ```
#[test]
#[ignore]
fn probe() {
    for variables in PRESET_VARS {
        let schedule = Schedule::preset(variables, Security::bits100()).unwrap();
        for i in schedule.plan().unwrap().sis_instances() {
            println!(
                "PROBE {} {} {} {} {} {} {P32}",
                preset_name(variables),
                i.place(),
                i.matrix,
                i.rows,
                i.bound,
                i.cols
            );
        }
    }
}

/// An instance by its rows, bound and columns.
type Key = (u64, u64, u64);

/// The costs of `tools/sis_instances.jsonl`: one line per distinct instance (rows, bound,
/// columns), with its uses and its least cost over the two shapes, `None` where the script
/// reports an infinite one.
fn costed() -> std::collections::BTreeMap<Key, (Vec<String>, Option<f64>)> {
    let text = include_str!("../../tools/sis_instances.jsonl");
    let mut out = std::collections::BTreeMap::new();
    for line in text.lines().skip(1) {
        // The script writes Python's JSON, with -Infinity and Infinity for the costs it cannot
        // give: strings here, which are not costs.
        let line = line
            .replace("-Infinity", "\"-inf\"")
            .replace("Infinity", "\"inf\"");
        let v: serde_json::Value = serde_json::from_str(&line).unwrap();
        assert_eq!(v["log2q"].as_f64(), Some(32.0));
        assert_eq!(v["level"].as_u64(), Some(100));
        let key = (
            v["rows"].as_u64().unwrap(),
            v["bound"].as_u64().unwrap(),
            v["cols"].as_u64().unwrap(),
        );
        let mut uses: Vec<String> = v["uses"]
            .as_array()
            .unwrap()
            .iter()
            .map(|u| u.as_str().unwrap().to_string())
            .collect();
        uses.sort();
        let cost = |shape: &str| v[shape][1].as_f64();
        let least = match (cost("gsa"), cost("lgsa")) {
            (Some(g), Some(l)) => Some(g.min(l)),
            _ => None,
        };
        assert!(out.insert(key, (uses, least)).is_none(), "{key:?} twice");
    }
    out
}

/// The instances of the presets are those of `tools/sis_instances.jsonl`, with the same uses, so
/// that a change to a preset or to a bound fails here until the instances are costed again, and
/// every costed instance reaches the level under both shapes, except the maps of 32 rows that the
/// script cannot cost (`tools/sis_small.jsonl`, the crate's `docs/parameters.md`).
#[test]
fn the_presets_are_the_costed_instances() {
    let mut want: std::collections::BTreeMap<Key, Vec<String>> = Default::default();
    for variables in PRESET_VARS {
        let schedule = Schedule::preset(variables, Security::bits100()).unwrap();
        for i in schedule.plan().unwrap().sis_instances() {
            want.entry((i.rows as u64, i.bound as u64, i.cols as u64))
                .or_default()
                .push(format!(
                    "{}:{}:{}",
                    preset_name(variables),
                    i.place(),
                    i.matrix
                ));
        }
    }
    for uses in want.values_mut() {
        uses.sort();
    }
    let have = costed();
    let have_uses: std::collections::BTreeMap<_, _> =
        have.iter().map(|(k, (u, _))| (*k, u.clone())).collect();
    assert_eq!(want, have_uses);
    for (key, (uses, least)) in &have {
        match least {
            Some(c) => assert!(*c >= 100.0, "{key:?} ({uses:?}) costs 2^{c}"),
            None => assert_eq!(*key, SMALL, "{key:?} ({uses:?}) has no cost"),
        }
    }
}

/// The maps of 32 rows (the second compression map of every compressed level): rows, bound and
/// columns.
const SMALL: Key = (32, 1, 2048);

/// Every preset passes [`Schedule::check`], has a Fiat-Shamir error of at most $2^{-100}$ for
/// [`QUERY_BUDGET`] queries and an honest prover within that budget, and there is no other.
#[test]
fn the_presets_meet_the_level() {
    let mut doubled = Vec::new();
    for variables in PRESET_VARS {
        let schedule = Schedule::preset(variables, Security::bits100()).unwrap();
        assert_eq!(schedule.variables, variables);
        let plan = schedule.plan().unwrap();
        assert!(plan.fiat_shamir_bits(QUERY_BUDGET).unwrap() >= 100);
        assert!(plan.honest_queries() <= QUERY_BUDGET);
        doubled.push(plan.fiat_shamir_bits(2 * QUERY_BUDGET).unwrap());
    }
    // The budget is the largest power of two that every preset meets.
    assert!(doubled.iter().any(|b| *b < 100), "{doubled:?}");
    for variables in [0, 12, 15, 17, 18, 21, 23, 25, 30] {
        assert!(matches!(
            Schedule::preset(variables, Security::bits100()),
            Err(Error::Parameter(_))
        ));
    }
}

/// The sizes and errors of the presets that the crate's `docs/parameters.md` states: the proof's
/// bytes, $\lfloor -\log_2 \varepsilon_{int} \rfloor$, the Fiat-Shamir bits for [`QUERY_BUDGET`]
/// queries and the honest prover's queries.
#[test]
fn the_presets_have_the_documented_sizes() {
    let documented: [(usize, usize, u32, u32, u64); 4] = DOCUMENTED;
    for (variables, proof, ke, fs, queries) in documented {
        let schedule = Schedule::preset(variables, Security::bits100()).unwrap();
        let plan = schedule.plan().unwrap();
        assert_eq!(
            (
                crate::encode::proof_bytes(&plan),
                schedule.knowledge_error_bits().unwrap(),
                plan.fiat_shamir_bits(QUERY_BUDGET).unwrap(),
                plan.honest_queries()
            ),
            (proof, ke, fs, queries),
            "{variables} variables"
        );
    }
}

/// (variables, proof bytes, knowledge-error bits, Fiat-Shamir bits, honest queries).
const DOCUMENTED: [(usize, usize, u32, u32, u64); 4] = [
    (16, 71_987, 116, 101, 355),
    (20, 75_300, 116, 101, 454),
    (22, 78_020, 115, 100, 533),
    (24, 78_916, 115, 100, 558),
];

/// The widths of `tools/lgsa_actual.py`'s grid from `rows` + 2 up to `cap`: each the previous
/// times 1.2 or plus one, whichever is more, cut to an integer, and `cap` last.
fn grid(rows: u64, cap: u64) -> Vec<u64> {
    let mut out = Vec::new();
    let mut m = (rows + 2) as f64;
    while m < cap as f64 {
        out.push(m as u64);
        m = (m + 1.0).max(m * 1.2);
    }
    out.push(cap);
    out
}

/// The maps of 32 rows, which `tools/lgsa_actual.py` cannot cost: `tools/sis_small.jsonl` has the
/// estimator's call at every width of the script's two grids, the narrowest of which raise, and
/// every other width costs at least $2^{100}$ (the crate's `docs/parameters.md`).
#[test]
fn the_maps_of_32_rows_reach_the_level_where_the_estimator_answers() {
    let (rows, bound, cols) = SMALL;
    let mut widths = (Vec::new(), Vec::new());
    let mut least = f64::INFINITY;
    for line in include_str!("../../tools/sis_small.jsonl").lines() {
        let v: serde_json::Value = serde_json::from_str(line).unwrap();
        assert_eq!(
            (v["rows"].as_u64(), v["bound"].as_u64(), v["cols"].as_u64()),
            (Some(rows), Some(bound), Some(cols))
        );
        let m = v["m"].as_u64().unwrap();
        match v["shape"].as_str().unwrap() {
            "gsa" => widths.0.push(m),
            "lgsa" => widths.1.push(m),
            other => panic!("a shape {other}"),
        }
        match v["cost"].as_f64() {
            Some(c) => least = least.min(c),
            // The estimator raises at the two narrowest widths only.
            None => assert!(m <= 40 && v["error"].is_string(), "{line}"),
        }
    }
    assert_eq!(widths.0, grid(rows, cols.min(16 * rows)));
    assert_eq!(widths.1, grid(rows, cols));
    assert!(least >= 100.0, "{least}");
}

/// A JSON line of the estimator's scripts, whose Python JSON writes `Infinity` and `-Infinity`
/// for the costs it cannot give: strings here, which are not costs.
fn estimator_line(line: &str) -> serde_json::Value {
    let line = line
        .replace("-Infinity", "\"-inf\"")
        .replace("Infinity", "\"inf\"");
    serde_json::from_str(&line).unwrap()
}

/// The instance of a JSON line of the estimator's scripts.
fn instance_of(v: &serde_json::Value) -> Key {
    (
        v["rows"].as_u64().unwrap(),
        v["bound"].as_u64().unwrap(),
        v["cols"].as_u64().unwrap(),
    )
}

/// The instances whose infinity-norm calls of `tools/lgsa_actual.py` come back infinite or raise at
/// some widths of its grids (`tools/sis_overflow.jsonl`, every call of both grids, from
/// `tools/sis_small.py`): **B** and **D** of the roots, of 256 rows and bound 7. Each is an
/// instance of a preset, and its cost in the Euclidean norm at the bound β √*m*, for β its bound
/// and *m* its columns (`tools/sis_euclid.jsonl`, from `tools/sis_euclid.py`), a lower bound on
/// its cost, reaches the level (the crate's `docs/parameters.md`).
#[test]
fn the_instances_that_overflow_have_a_euclidean_bound() {
    let costed = costed();
    let mut overflow = std::collections::BTreeSet::new();
    for line in include_str!("../../tools/sis_overflow.jsonl").lines() {
        let v = estimator_line(line);
        if v["cost"].as_f64().is_none() {
            overflow.insert(instance_of(&v));
        }
    }
    let mut bounded = std::collections::BTreeMap::new();
    for line in include_str!("../../tools/sis_euclid.jsonl").lines() {
        let v = estimator_line(line);
        if let Some(least) = v.get("least") {
            assert!(
                bounded
                    .insert(instance_of(&v), least.as_f64().unwrap())
                    .is_none()
            );
        }
    }
    assert!(!overflow.is_empty());
    assert_eq!(
        overflow.iter().collect::<Vec<_>>(),
        bounded.keys().collect::<Vec<_>>()
    );
    for (key, least) in &bounded {
        assert!(costed.contains_key(key), "{key:?} is no preset's instance");
        assert!(*least >= 100.0, "{key:?} costs 2^{least}");
    }
}

/// An opening at the smallest preset verifies, encodes to the preset's sizes and is rejected for
/// another value (the larger presets run in the benchmarks).
#[test]
fn the_smallest_preset_opens() {
    use crate::testing::{points, residues};
    use crate::{Akita, Ext};
    let schedule = Schedule::preset(16, Security::bits100()).unwrap();
    let akita = Akita::new(&schedule, &[0; 32]).unwrap();
    let f = residues(5, 1 << 16);
    let point: Vec<Ext<4>> = points(6, 16);
    let value = akita.evaluate(&f, &point).unwrap();
    let (commitment, opening) = akita.commit(&f).unwrap();
    let proof = akita
        .prove(&[2; 32], &commitment, &opening, &point, &value)
        .unwrap();
    akita
        .verify(&[2; 32], &commitment, &point, &value, &proof)
        .unwrap();
    assert_eq!(akita.commitment_to_bytes(&commitment).len(), 128);
    assert_eq!(akita.proof_to_bytes(&proof).len(), 71_987);
    let other = Ext([value.0[0] ^ 1, value.0[1], value.0[2], value.0[3]]);
    assert!(
        akita
            .verify(&[2; 32], &commitment, &point, &other, &proof)
            .is_err()
    );
}
