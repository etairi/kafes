use super::*;
use crate::params::{HachiChoices, Hiding};
use core::cell::RefCell;
use kafes_math::Ext;

/// The paper's modulus (Section 5.1), $2^{32} - 99$.
const Q32: u64 = 4_294_967_197;
/// $2^{48} - 59$, the other modulus of the benchmarks.
const Q48: u64 = 281_474_976_710_597;

/// A rule that decides Module-SIS in place of the costed list: whether the level of
/// $\lambda$ admits the instance of rows, modulus, bound and columns.
type Rule = Box<dyn Fn(u32, usize, u64, u128, usize) -> bool>;

thread_local! {
    /// The rule that replaces the costed list on this thread ([`with_rule`]).
    static HOOK: RefCell<Option<Rule>> = const { RefCell::new(None) };
}

/// The answer of the rule that [`with_rule`] put on this thread, or `None` if it put none.
pub(super) fn hook(lambda: u32, rows: usize, q: u64, bound: u128, width: usize) -> Option<bool> {
    HOOK.with_borrow(|h| h.as_ref().map(|rule| rule(lambda, rows, q, bound, width)))
}

/// Runs `f` with `rule` in place of the costed list on this thread. The rules' parallel loops
/// run on other threads, which keep the list, so only work on this thread sees it: a schedule, a
/// check, or a rule built without the feature `parallel`.
pub(super) fn with_rule<T>(
    rule: impl Fn(u32, usize, u64, u128, usize) -> bool + 'static,
    f: impl FnOnce() -> T,
) -> T {
    let previous = HOOK.replace(Some(Box::new(rule)));
    let out = f();
    HOOK.set(previous);
    out
}

thread_local! {
    /// Whether the query on this thread is one of [`HachiChoices::digit_heights`] at
    /// [`WIDEST`] columns ([`Widest`]).
    static WIDEST_QUERY: core::cell::Cell<bool> = const { core::cell::Cell::new(false) };
}

/// Marks the queries on this thread, while it lives, as those of the heights of B and D at
/// [`WIDEST`] columns, for the loop that builds the costed list (`oracle`).
pub(super) struct Widest;

impl Widest {
    pub(super) fn mark() -> Self {
        WIDEST_QUERY.set(true);
        Self
    }

    /// Whether a query on this thread is marked (for the loop, which needs the feature
    /// `greyhound`).
    #[cfg(feature = "greyhound")]
    pub(super) fn marked() -> bool {
        WIDEST_QUERY.get()
    }
}

impl Drop for Widest {
    fn drop(&mut self) {
        WIDEST_QUERY.set(false);
    }
}

/// Runs `f` with the rule of the list over `list`, ordered by modulus and rows, in place of the
/// costed list on this thread.
fn with_list<T>(list: Vec<Costed>, f: impl FnOnce() -> T) -> T {
    with_rule(
        move |lambda, rows, q, bound, width| covered(&list, lambda, rows, q, bound, width),
        f,
    )
}

/// A cost of the JSON lines: a number of bits, `"inf"` or `"-inf"`.
fn bits(value: &serde_json::Value) -> Bits {
    match value {
        serde_json::Value::String(s) if s == "inf" => Bits::Infinite,
        serde_json::Value::String(s) if s == "-inf" => Bits::Failed,
        v => Bits::Finite((v.as_f64().expect("a cost") * 100.0).round() as u32),
    }
}

/// The costed instances of the JSON lines of `tools/sis_costed.py`, in their order.
pub(super) fn parse(text: &str) -> Vec<Costed> {
    text.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|line| {
            let v: serde_json::Value = serde_json::from_str(line).expect("a JSON line");
            let int = |k: &str| v[k].as_u64().unwrap_or_else(|| panic!("{k} in {line}"));
            let euclidean = match v["norm"].as_str() {
                Some("euclidean") => Some(bits(&v["euclidean"][1])),
                Some("infinity") => None,
                other => panic!("norm {other:?} in {line}"),
            };
            Costed {
                q: int("q"),
                rows: int("rows") as usize,
                bound: int("bound"),
                width: int("columns") as usize,
                gsa: bits(&v["gsa"][1]),
                lgsa: bits(&v["lgsa"][1]),
                euclidean,
            }
        })
        .collect()
}

/// A costed instance with the costs `gsa` and `lgsa` in bits.
fn costed(q: u64, rows: usize, bound: u64, width: usize, gsa: f64, lgsa: f64) -> Costed {
    let bits = |b: f64| {
        if b.is_infinite() {
            Bits::Infinite
        } else {
            Bits::Finite((b * 100.0).round() as u32)
        }
    };
    Costed {
        q,
        rows,
        bound,
        width,
        gsa: bits(gsa),
        lgsa: bits(lgsa),
        euclidean: None,
    }
}

/// A list in which every instance passes at both levels.
fn admitting(instances: &[SisInstance], q: u64) -> Vec<Costed> {
    let mut list: Vec<Costed> = instances
        .iter()
        .map(|x| {
            costed(
                q,
                x.rows,
                u64::try_from(x.bound).unwrap(),
                x.width,
                500.0,
                500.0,
            )
        })
        .collect();
    list.sort_by_key(|c| (c.q, c.rows, c.bound, c.width));
    list.dedup();
    list
}

#[test]
fn the_papers_set_reaches_100_bits_and_not_128() {
    // Section 5.1: d = 1024, b = 16, omega = 16, n_A = n_B = n_D = 1, r = 10, tau = 4, K = 4.
    let z = digits_max(16, 4);
    assert_eq!(
        z,
        8 * 4369,
        "four balanced digits of base 16 reach -8 * 4369"
    );
    let bound_a = 8 * 16 * z;
    // A for 2^20 coefficients (the test's choice of size): their 2^12 ring elements in the
    // paper's 2^10 chunks of 4, each element committed as 8 digits of base 16, so 32 ring
    // elements and 2^15 columns of Z_q.
    let paper = HachiChoices {
        d: 1024,
        b: 16,
        omega: 16,
        ..HachiChoices::toy(1024)
    };
    let layout = Layout {
        r: 10,
        m: 2,
        decomposed: true,
        beta_s: 8,
        masked: false,
        extra: 0,
    };
    let width = width_a(&paper, &layout, 8);
    assert_eq!(width, 1 << 15);
    // Costed at 2^130.52 under the GSA and 2^113.00 under the LGSA (`tools/sis_costed.jsonl`).
    assert!(Security::bits100().sis_secure(1024, Q32, bound_a, width));
    assert!(!Security::bits128().sis_secure(1024, Q32, bound_a, width));
    // The fold: 2^10 / D(1024, 16), about 2^-121.76.
    let ball = l1ball::count(1024, 16);
    assert!(Security::bits100().fold_secure(&ball, 10, 1));
    assert!(!Security::bits128().fold_secure(&ball, 10, 1));
    // F_(q^4) has 2^128 elements: the ring switching alone loses about 2^-117.
    let mut choices = HachiChoices {
        d: 1024,
        b: 16,
        omega: 16,
        security: Some(Security::bits128()),
        ..HachiChoices::toy(1024)
    };
    assert!(check_choices(&choices, Q32, 4).is_err());
    assert!(check_choices(&choices, Q32, 8).is_ok());
    choices.security = Some(Security::bits100());
    assert!(check_choices(&choices, Q32, 4).is_ok());
}

/// Masks at a level: refused below the level's Module-LWE dimension or its statistical lambda,
/// accepted at them, and the toy masks (nu = 1, lambda = 40) refused.
#[test]
fn levels_check_the_masks_and_refuse_non_invertible_challenges() {
    let mut masked = HachiChoices::toy_hiding(1024);
    masked.security = Some(Security::bits100());
    assert!(check_choices(&masked, Q32, 4).is_err());
    for level in [Security::bits100(), Security::bits128()] {
        let (q, k) = if level.lambda() == 100 {
            (Q32, 4)
        } else {
            (Q32, 8)
        };
        let need = level.mlwe_dimension(q, 16).unwrap();
        let with = |nu, lambda| HachiChoices {
            b: 16,
            hiding: Some(Hiding {
                nu,
                n_a: 2,
                lambda,
                phi: 16,
            }),
            security: Some(level),
            ..HachiChoices::toy(64)
        };
        let nu = need / 64;
        assert_eq!(need % 64, 0);
        check_choices(&with(nu, level.lambda()), q, k).unwrap();
        assert!(check_choices(&with(nu - 1, level.lambda()), q, k).is_err());
        assert!(check_choices(&with(nu, level.lambda() - 1), q, k).is_err());
    }
    let wide = HachiChoices {
        omega: 23_171, // 8 omega^2 >= q
        security: Some(Security::bits100()),
        ..HachiChoices::toy(1024)
    };
    assert!(check_choices(&wide, Q32, 4).is_err());
}

/// The attempts of a fold stay at `u32::MAX` where ceil(lambda M) + 1 does not fit, phi = 1 with
/// lambda >= 185, and `params::check` refuses those choices. 0.2.0 added 1 to the saturated
/// count: a debug build panicked (the fuzz target `choices` found it), and a release build counted
/// 0 attempts, so the prover gave up at once and `fold_secure` held for any challenge set.
#[test]
fn attempts_that_do_not_fit_a_word_are_refused() {
    let hiding = |lambda, phi| Hiding {
        nu: 1,
        n_a: 1,
        lambda,
        phi,
    };
    assert!((2_600_000_000..2_800_000_000).contains(&hiding(184, 1).attempts()));
    for (lambda, phi) in [(185, 1), (256, 1), (u32::MAX, 1), (u32::MAX, 0), (1, 0)] {
        assert_eq!(hiding(lambda, phi).attempts(), u32::MAX, "{lambda} {phi}");
    }
    // ln M = 449/512, lambda M = 307.65.
    assert_eq!(hiding(128, 16).attempts(), 309);
    let toy = HachiChoices::toy_hiding(1024);
    let with = |lambda, phi| HachiChoices {
        hiding: Some(Hiding {
            lambda,
            phi,
            ..toy.hiding.unwrap()
        }),
        ..toy.clone()
    };
    crate::params::check(&with(184, 1), Q32, 4).unwrap();
    let refused = crate::params::check(&with(185, 1), Q32, 4).unwrap_err();
    assert!(refused.to_string().contains("attempts"), "{refused}");
    crate::params::check(&with(256, 2), Q32, 4).unwrap();
}

#[test]
fn derived_choices_keep_to_their_level() {
    let level = Security::bits100();
    let choices = HachiChoices::derive::<4>(Q32, Shape::MultilinearExt(16), level).unwrap();
    assert_eq!(choices.security, Some(level));
    let pcs = HachiPcs::<4>::new(Q32, choices.clone()).unwrap();
    let schedule = pcs.multilinear_ext_schedule(16).unwrap();
    assert!(!schedule.iterations.is_empty());
    for it in &schedule.iterations {
        check_iteration(&choices, Q32, it).unwrap();
    }
    // The whole opening's knowledge error, the sum over its rounds, is within the level, and the
    // check agrees with the sum.
    check_schedule(&choices, Q32, 4, &schedule, 0).unwrap();
    let bits = knowledge_error_bits(&choices, Q32, 4, &schedule, 0);
    assert!(bits <= -100.0, "{bits}");
    let mut weak = choices.clone();
    weak.security = Some(Security::bits128());
    assert_eq!(
        check_schedule(&weak, Q32, 4, &schedule, 0).is_ok(),
        bits <= -128.0
    );
    // 128 bits need more than F_(q^4) at a 32-bit modulus.
    assert!(
        HachiChoices::derive::<4>(Q32, Shape::MultilinearExt(16), Security::bits128()).is_err()
    );
}

/// Commits to a multilinear polynomial over F_(q^K) in `vars` variables with choices derived at
/// `level`, and proves and verifies one opening.
fn opening<const K: usize>(level: Security, vars: usize) {
    let choices = HachiChoices::derive::<K>(Q32, Shape::MultilinearExt(vars), level).unwrap();
    let pcs = HachiPcs::<K>::new(Q32, choices).unwrap();
    let coeffs: Vec<Ext<K>> = (0..1u64 << vars)
        .map(|i| {
            let mut e = [0u64; K];
            e[0] = i % Q32;
            e[K - 1] = (i * i + 3) % Q32;
            Ext(e)
        })
        .collect();
    let point: Vec<Ext<K>> = (0..vars as u64)
        .map(|i| {
            let mut e = [1u64; K];
            e[0] = i + 2;
            Ext(e)
        })
        .collect();
    let (com, state) = pcs.commit_multilinear_ext(&coeffs, &[1u8; 32]).unwrap();
    let (y, proof) = pcs
        .prove_multilinear_ext(&state, &point, &[0u8; 32], &[2u8; 32])
        .unwrap();
    pcs.verify_multilinear_ext(&com, vars, &point, &y, &proof, &[0u8; 32])
        .unwrap();
}

/// At a documented parameter set: the rules find choices at a level only where costed instances
/// cover their schedules (`docs/parameters.md`).
#[test]
fn openings_at_100_bits_over_f_q4_verify() {
    opening::<4>(Security::bits100(), 16);
}

#[test]
fn openings_at_128_bits_over_f_q8_verify() {
    opening::<8>(Security::bits128(), 16);
}

/// The Module-LWE table: more bits of modulus need larger dimensions, larger bases smaller ones,
/// and 128 bits more than 100, and a lookup rounds the modulus up to the table's next bit length
/// and the base down to its previous base.
#[test]
fn the_mlwe_table_is_monotone_and_lookups_round_safely() {
    let (rows, cols) = (MLWE_BITS.len(), MLWE_BASES.len());
    let at = |t: &[[u16; MLWE_BASES.len()]; MLWE_BITS.len()], i: usize, j: usize| match t[i][j] {
        0 => u32::MAX,
        n => u32::from(n),
    };
    for t in [&MLWE_DIM_100, &MLWE_DIM_128] {
        for (i, bits) in MLWE_BITS.iter().enumerate() {
            for (j, base) in MLWE_BASES.iter().enumerate() {
                if i + 1 < rows {
                    assert!(at(t, i + 1, j) >= at(t, i, j), "bits {bits} base {base}");
                }
                if j + 1 < cols {
                    assert!(at(t, i, j + 1) <= at(t, i, j), "bits {bits} base {base}");
                }
            }
        }
    }
    for i in 0..rows {
        for j in 0..cols {
            assert!(at(&MLWE_DIM_128, i, j) >= at(&MLWE_DIM_100, i, j));
        }
    }
    let level = Security::bits128();
    let entry = |bits: u32, base: u64| {
        let i = MLWE_BITS.iter().position(|&k| k == bits).unwrap();
        let j = MLWE_BASES.iter().position(|&b| b == base).unwrap();
        match MLWE_DIM_128[i][j] {
            0 => None,
            n => Some(usize::from(n)),
        }
    };
    // q = 2^32 - 99 has 32 bits, 2^32 + 15 has 33 and takes the next row.
    assert_eq!(level.mlwe_dimension(Q32, 16), entry(32, 16));
    let next = MLWE_BITS.iter().copied().find(|&k| k >= 33).unwrap();
    assert_eq!(level.mlwe_dimension((1 << 32) + 15, 16), entry(next, 16));
    // b = 20 takes the base 16, b = 3 its own.
    assert_eq!(level.mlwe_dimension(Q32, 20), entry(32, 16));
    assert_eq!(level.mlwe_dimension(Q32, 3), entry(32, 3));
}

/// Masked openings at 100 bits over F_(q^4), at a parameter set of `docs/parameters.md` (2^48 -
/// 59, 16 variables): the masked rule's choices keep to the level, the knowledge error counts the
/// masked fold's attempts and the coin x*, an opening verifies, and merged commitments are refused.
#[test]
fn masked_openings_at_100_bits_keep_to_the_level() {
    let (level, q, vars) = (Security::bits100(), Q48, 16);
    let choices = HachiChoices::derive_hiding::<4>(q, Shape::MultilinearExt(vars), level).unwrap();
    let hiding = choices.hiding.unwrap();
    assert_eq!(hiding.lambda, 100);
    assert!(hiding.nu * choices.d >= level.mlwe_dimension(q, choices.b).unwrap());
    let pcs = HachiPcs::<4>::new(q, choices.clone()).unwrap();
    let schedule = pcs.multilinear_ext_schedule(vars).unwrap();
    assert!(schedule.iterations[0].layout.masked);
    check_schedule(&choices, q, 4, &schedule, 0).unwrap();
    // The terms by hand: the masked fold a 2^r, the others 2^r, and 2 more over q^K for x*.
    let (folds, field) = error_terms(&choices, 4, &schedule, 0);
    let mut want_folds = BigUint::ZERO;
    let mut want_field = BigUint::from(2u8 + 2);
    for it in &schedule.iterations {
        let a = if it.layout.masked {
            hiding.attempts()
        } else {
            1
        };
        want_folds += BigUint::from(a) << it.layout.r;
        let l = it.table_vars as u64;
        let log_rows = u64::from(it.rows.next_power_of_two().trailing_zeros());
        want_field += 2 * choices.d as u64 - 1 + l + log_rows + l * (choices.b + 3);
    }
    assert_eq!((folds, field), (want_folds, want_field));
    assert!(hiding.attempts() > 100);
    let coeffs: Vec<Ext<4>> = (0..1u64 << vars)
        .map(|i| Ext([i % q, 1, 2, (i * i + 3) % q]))
        .collect();
    let point: Vec<Ext<4>> = (0..vars as u64).map(|i| Ext([i + 2, 1, 1, 1])).collect();
    let (com, state) = pcs.commit_multilinear_ext(&coeffs, &[1u8; 32]).unwrap();
    let (y, proof) = pcs
        .prove_multilinear_ext(&state, &point, &[0u8; 32], &[2u8; 32])
        .unwrap();
    pcs.verify_multilinear_ext(&com, vars, &point, &y, &proof, &[0u8; 32])
        .unwrap();
    assert!(pcs.merged_layout(vars, [8, 8]).is_err());
    assert!(HachiChoices::derive_hiding::<4>(q, Shape::Multilinear(vars), level).is_err());
}

/// The instances that the checks read for the benchmarked choices, `<case> <step> <matrix> <rows>
/// <bound> <columns> <q>`: for each iteration, for the commitment of the final witness without
/// the tail, and for the fold over the final witness, the Module-SIS instances of its matrices
/// ([`Opening::instances`]). Every one is covered by a costed instance at the level.
const PROBE: &str = "\
128-q32k8-16-plain it0 A 1280 6710784 131072 4294967197
128-q32k8-16-plain it0 B 256 15 327680 4294967197
128-q32k8-16-plain it0 D 256 15 65536 4294967197
128-q32k8-16-plain final A 1280 16 131072 4294967197
128-q32k8-16-plain final B 256 15 655360 4294967197
128-q32k8-16-plain split A 1280 6710784 131072 4294967197
128-q32k8-16-plain split B 256 15 655360 4294967197
128-q32k8-16-plain split D 256 15 131072 4294967197
128-q48k4-16-plain it0 A 768 2708656 196608 281474976710597
128-q48k4-16-plain it0 B 128 3 589824 281474976710597
128-q48k4-16-plain it0 D 128 3 98304 281474976710597
128-q48k4-16-plain final A 768 4 131072 281474976710597
128-q48k4-16-plain final B 128 3 1179648 281474976710597
128-q48k4-16-plain split A 768 2708656 131072 281474976710597
128-q48k4-16-plain split B 128 3 1179648 281474976710597
128-q48k4-16-plain split D 128 3 196608 281474976710597
100-q32k4-16-plain it0 A 1024 2300032 114688 4294967197
100-q32k4-16-plain it0 B 256 31 114688 4294967197
100-q32k4-16-plain it0 D 256 31 28672 4294967197
100-q32k4-16-plain final A 1024 32 131072 4294967197
100-q32k4-16-plain final B 256 31 114688 4294967197
100-q32k4-16-plain split A 1024 2300032 131072 4294967197
100-q32k4-16-plain split B 256 31 114688 4294967197
100-q32k4-16-plain split D 256 31 28672 4294967197
128-q32k8-16-tail it0 A 1024 430560 360448 4294967197
128-q32k8-16-tail it0 B 256 7 180224 4294967197
128-q32k8-16-tail it0 D 256 7 45056 4294967197
128-q32k8-16-tail split A 1024 430560 1048576 4294967197
128-q32k8-16-tail split B 256 7 180224 4294967197
128-q32k8-16-tail split D 256 7 45056 4294967197
128-q48k4-16-tail it0 A 768 2708656 196608 281474976710597
128-q48k4-16-tail it0 B 128 3 589824 281474976710597
128-q48k4-16-tail it0 D 128 3 98304 281474976710597
128-q48k4-16-tail split A 768 2708656 131072 281474976710597
128-q48k4-16-tail split B 128 3 1179648 281474976710597
128-q48k4-16-tail split D 128 3 196608 281474976710597
100-q32k4-16-tail it0 A 1024 371280 262144 4294967197
100-q32k4-16-tail it0 B 256 3 262144 4294967197
100-q32k4-16-tail it0 D 256 3 65536 4294967197
100-q32k4-16-tail split A 1024 371280 524288 4294967197
100-q32k4-16-tail split B 256 3 262144 4294967197
100-q32k4-16-tail split D 256 3 65536 4294967197
128-q32k8-20-plain it0 A 1536 6710784 524288 4294967197
128-q32k8-20-plain it0 B 256 15 1572864 4294967197
128-q32k8-20-plain it0 D 256 15 262144 4294967197
128-q32k8-20-plain final A 1536 16 262144 4294967197
128-q32k8-20-plain final B 256 15 1572864 4294967197
128-q32k8-20-plain split A 1536 6710784 262144 4294967197
128-q32k8-20-plain split B 256 15 1572864 4294967197
128-q32k8-20-plain split D 256 15 262144 4294967197
128-q48k4-20-plain it0 A 1024 6710784 393216 281474976710597
128-q48k4-20-plain it0 B 256 15 1572864 281474976710597
128-q48k4-20-plain it0 D 256 15 393216 281474976710597
128-q48k4-20-plain it1 A 1024 6710784 262144 281474976710597
128-q48k4-20-plain it1 B 256 15 786432 281474976710597
128-q48k4-20-plain it1 D 256 15 196608 281474976710597
128-q48k4-20-plain final A 1024 16 131072 281474976710597
128-q48k4-20-plain final B 256 15 786432 281474976710597
128-q48k4-20-plain split A 1024 6710784 131072 281474976710597
128-q48k4-20-plain split B 256 15 786432 281474976710597
128-q48k4-20-plain split D 256 15 196608 281474976710597
100-q32k4-20-plain it0 A 1280 5033088 262144 4294967197
100-q32k4-20-plain it0 B 256 15 1310720 4294967197
100-q32k4-20-plain it0 D 256 15 262144 4294967197
100-q32k4-20-plain it1 A 1280 5033088 262144 4294967197
100-q32k4-20-plain it1 B 256 15 655360 4294967197
100-q32k4-20-plain it1 D 256 15 131072 4294967197
100-q32k4-20-plain final A 1280 16 131072 4294967197
100-q32k4-20-plain final B 256 15 655360 4294967197
100-q32k4-20-plain split A 1280 5033088 131072 4294967197
100-q32k4-20-plain split B 256 15 655360 4294967197
100-q32k4-20-plain split D 256 15 131072 4294967197
128-q32k8-20-tail it0 A 1280 3595008 720896 4294967197
128-q32k8-20-tail it0 B 256 7 1802240 4294967197
128-q32k8-20-tail it0 D 256 7 360448 4294967197
128-q32k8-20-tail split A 1280 3595008 524288 4294967197
128-q32k8-20-tail split B 256 7 1802240 4294967197
128-q32k8-20-tail split D 256 7 360448 4294967197
128-q48k4-20-tail it0 A 1024 3595008 524288 281474976710597
128-q48k4-20-tail it0 B 256 7 2097152 281474976710597
128-q48k4-20-tail it0 D 256 7 524288 281474976710597
128-q48k4-20-tail split A 1024 3595008 524288 281474976710597
128-q48k4-20-tail split B 256 7 1048576 281474976710597
128-q48k4-20-tail split D 256 7 262144 281474976710597
100-q32k4-20-tail it0 A 1024 2696256 360448 4294967197
100-q32k4-20-tail it0 B 256 7 1441792 4294967197
100-q32k4-20-tail it0 D 256 7 360448 4294967197
100-q32k4-20-tail split A 1024 2696256 262144 4294967197
100-q32k4-20-tail split B 256 7 720896 4294967197
100-q32k4-20-tail split D 256 7 180224 4294967197
";

/// A benchmarked opening of `docs/performance.md`, a multilinear polynomial over F_(q^K): its name
/// in the probe, `<level>-q<bits>k<K>-<variables>-<plain or tail>`, its choices d, b, omega, n_A
/// and the height of B and D (those of `HachiChoices::derive`, or with the tail of
/// `GreyhoundTail::derive`), its iterations, and with the tail the variables of its last table
/// (0 without).
type Bench = (&'static str, [u64; 5], usize, usize);

/// The twelve benchmarked openings.
const BENCHES: [Bench; 12] = [
    ("128-q32k8-16-plain", [256, 16, 24, 5, 1], 1, 0),
    ("128-q48k4-16-plain", [128, 4, 31, 6, 1], 1, 0),
    ("100-q32k4-16-plain", [256, 32, 17, 4, 1], 1, 0),
    ("128-q32k8-16-tail", [256, 8, 23, 4, 1], 1, 21),
    ("128-q48k4-16-tail", [128, 4, 31, 6, 1], 1, 21),
    ("100-q32k4-16-tail", [256, 4, 17, 4, 1], 1, 21),
    ("128-q32k8-20-plain", [256, 16, 24, 6, 1], 1, 0),
    ("128-q48k4-20-plain", [256, 16, 24, 4, 1], 2, 0),
    ("100-q32k4-20-plain", [256, 16, 18, 5, 1], 2, 0),
    ("128-q32k8-20-tail", [256, 8, 24, 5, 1], 1, 23),
    ("128-q48k4-20-tail", [256, 8, 24, 4, 1], 1, 23),
    ("100-q32k4-20-tail", [256, 8, 18, 4, 1], 1, 22),
];

/// A benchmarked opening, read from its line of [`BENCHES`].
struct Opening {
    case: &'static str,
    level: Security,
    q: u64,
    k: usize,
    vars: usize,
    choices: HachiChoices,
    iterations: usize,
    /// The variables of the last table with the tail, 0 without.
    last_table: usize,
}

impl Opening {
    fn new(bench: &Bench) -> Self {
        let (case, [d, b, omega, n_a, n_bd], iterations, last_table) = *bench;
        let parts: Vec<&str> = case.split('-').collect();
        let level = match parts[0] {
            "128" => Security::bits128(),
            "100" => Security::bits100(),
            other => panic!("level {other}"),
        };
        let (q, k) = match parts[1] {
            "q32k8" => (Q32, 8),
            "q32k4" => (Q32, 4),
            "q48k4" => (Q48, 4),
            other => panic!("field {other}"),
        };
        assert_eq!(parts[3] == "tail", last_table > 0, "{case}");
        let size = |x: u64| usize::try_from(x).unwrap();
        let choices = HachiChoices {
            d: size(d),
            b,
            omega,
            n_a: size(n_a),
            n_b: size(n_bd),
            n_d: size(n_bd),
            max_iterations: 16,
            fixed_iterations: None,
            seed: [0u8; 32],
            hiding: None,
            security: Some(level),
        };
        Self {
            case,
            level,
            q,
            k,
            vars: parts[2].parse().unwrap(),
            choices,
            iterations,
            last_table,
        }
    }

    /// Its schedule: the scheme's without the tail, and with it the first of one iteration, which
    /// the rule with the tail takes when its last table fits the tail (`pcs`, "Tail").
    fn schedule<const K: usize>(&self) -> Schedule {
        let pcs = HachiPcs::<K>::new(self.q, self.choices.clone()).unwrap();
        if self.last_table == 0 {
            return pcs.multilinear_ext_schedule(self.vars).unwrap();
        }
        let first = pcs.multilinear_ext_layout(self.vars).unwrap();
        Schedule::fixed(&self.choices, self.q, K, first, 1).unwrap()
    }

    /// The instances of its schedule that the checks read, by step: `it<i>` for iteration `i`
    /// ([`iteration_instances`]), `final` for the commitment of the final witness without the
    /// tail ([`commitment_instances`]), and `split` for the fold over the final witness, whose
    /// split the split rule took ([`split_keeps_level`]).
    fn instances(&self, schedule: &Schedule) -> Vec<(String, SisInstance)> {
        let mut out = Vec::new();
        for (i, it) in schedule.iterations.iter().enumerate() {
            for x in iteration_instances(&self.choices, it) {
                out.push((format!("it{i}"), x));
            }
        }
        let delta = num_digits(self.q, self.choices.b).unwrap();
        let last = &schedule.final_layout;
        if self.last_table == 0 {
            for x in commitment_instances(&self.choices, last, delta).unwrap() {
                out.push(("final".into(), x));
            }
        }
        let n_a = height(&self.choices, last).unwrap();
        let (_, tau, _, _) = crate::params::witness_size(&self.choices, delta, last).unwrap();
        for x in fold_instances(&self.choices, last, n_a, tau, delta) {
            out.push(("split".into(), x));
        }
        out
    }

    /// The probe's lines of its schedule ([`PROBE`]), from the instances that the checks read.
    fn probe_lines<const K: usize>(&self) -> Vec<String> {
        let schedule = self.schedule::<K>();
        assert_eq!(schedule.iterations.len(), self.iterations, "{}", self.case);
        if self.last_table > 0 {
            assert_eq!(
                schedule.iterations[0].table_vars, self.last_table,
                "{}",
                self.case
            );
        }
        self.instances(&schedule)
            .into_iter()
            .map(|(step, x)| {
                format!(
                    "{} {step} {} {} {} {} {}",
                    self.case, x.matrix, x.rows, x.bound, x.width, self.q
                )
            })
            .collect()
    }
}

/// The probe's lines of the benchmarked choices, by opening ([`Opening::probe_lines`]).
fn benchmark_probe() -> Vec<(&'static str, Vec<String>)> {
    BENCHES
        .iter()
        .map(|bench| {
            let opening = Opening::new(bench);
            let lines = match opening.k {
                8 => opening.probe_lines::<8>(),
                4 => opening.probe_lines::<4>(),
                k => panic!("K = {k}"),
            };
            (opening.case, lines)
        })
        .collect()
}

/// Prints the probe's lines of the benchmarked choices, to write [`PROBE`] again when the
/// choices change:
///
/// ```sh
/// cargo test -p kafes-hachi --lib -- --ignored print_the_benchmarked_probe --nocapture
/// ```
#[test]
#[ignore = "prints the probe of the benchmarked choices"]
fn print_the_benchmarked_probe() {
    for (_, lines) in benchmark_probe() {
        for line in lines {
            println!("{line}");
        }
    }
}

/// The instances that the checks read for the benchmarked choices, their rows, bounds and
/// columns, are those of the probe, and a costed instance at the level covers each. The choices
/// are those of the rules with the costed list: a list that changes them needs a new probe here.
#[test]
fn the_benchmarked_choices_read_costed_instances() {
    let mut lines = 0;
    for ((case, got), bench) in benchmark_probe().into_iter().zip(&BENCHES) {
        let want: Vec<&str> = PROBE
            .lines()
            .filter(|l| l.split(' ').next() == Some(case))
            .collect();
        assert_eq!(got, want, "{case}");
        let level = Opening::new(bench).level;
        for line in &got {
            let f: Vec<&str> = line.split(' ').collect();
            let field = |i: usize| f[i].parse::<u64>().unwrap();
            let (rows, bound, width, q) = (field(3), field(4), field(5), field(6));
            let size = |x: u64| usize::try_from(x).unwrap();
            assert!(
                level.sis_secure(size(rows), q, u128::from(bound), size(width)),
                "{line}"
            );
        }
        lines += got.len();
    }
    assert_eq!(lines, PROBE.lines().count());
}

/// For each check of `opening`'s schedule: on a list of exactly its instances it passes, and
/// with one instance missing, or with one column fewer, a bound one lower or a row more, it fails
/// (naming the matrix where the check names one). So every check reads the instance of each of
/// its matrices, at its rows, bound and columns.
fn missing_instances<const K: usize>(opening: &Opening) {
    let (choices, q) = (&opening.choices, opening.q);
    // The schedule with every instance admitted, so that the test does not depend on the list.
    let schedule = with_rule(|_, _, _, _, _| true, || opening.schedule::<K>());
    let ball = l1ball::count(choices.d, choices.omega);
    type Check<'a> = Box<dyn Fn() -> core::result::Result<(), String> + 'a>;
    let mut checks: Vec<(String, Check<'_>, Vec<SisInstance>)> = Vec::new();
    for (i, it) in schedule.iterations.iter().enumerate() {
        let instances = iteration_instances(choices, it);
        checks.push((
            format!("check_iteration {i}"),
            Box::new(move || check_iteration(choices, q, it).map_err(|e| e.to_string())),
            instances.to_vec(),
        ));
        let ball = &ball;
        checks.push((
            format!("split_keeps_level {i}"),
            Box::new(move || {
                split_keeps_level(choices, q, &it.layout, it.tau, it.delta, Some(ball))
                    .then_some(())
                    .ok_or_else(String::new)
            }),
            instances.to_vec(),
        ));
    }
    // With the tail the final witness is not sent, and its commitment is not checked.
    if opening.last_table == 0 {
        let delta = num_digits(q, choices.b).unwrap();
        let last = schedule.final_layout;
        checks.push((
            "check_commitment".into(),
            Box::new(move || check_commitment(choices, q, &last).map_err(|e| e.to_string())),
            commitment_instances(choices, &last, delta)
                .unwrap()
                .to_vec(),
        ));
    }
    for (name, check, instances) in &checks {
        let case = format!("{} {name}", opening.case);
        assert_eq!(with_list(admitting(instances, q), check), Ok(()), "{case}");
        for (i, x) in instances.iter().enumerate() {
            let others: Vec<SisInstance> = instances
                .iter()
                .enumerate()
                .filter(|&(j, _)| j != i)
                .map(|(_, y)| *y)
                .collect();
            // An instance that another of the check covers is read through that one.
            if others
                .iter()
                .any(|y| y.rows <= x.rows && y.bound >= x.bound && y.width >= x.width)
            {
                continue;
            }
            let narrower = [
                SisInstance {
                    width: x.width - 1,
                    ..*x
                },
                SisInstance {
                    bound: x.bound - 1,
                    ..*x
                },
                SisInstance {
                    rows: x.rows + 1,
                    ..*x
                },
            ];
            for replaced in [None].into_iter().chain(narrower.map(Some)) {
                let mut list = others.clone();
                list.extend(replaced);
                let message = with_list(admitting(&list, q), check)
                    .expect_err(&format!("{case} {} {replaced:?}", x.matrix));
                if !message.is_empty() {
                    assert!(
                        message.contains(&format!(
                            "Module-SIS of {} ({} rows, {} columns",
                            x.matrix, x.rows, x.width
                        )) && message.contains("docs/parameters.md"),
                        "{case}: {message}"
                    );
                }
            }
        }
    }
}

/// Every check of the benchmarked choices reads the instances of its matrices: `check_iteration`
/// and `split_keeps_level` those of A, B and D and `check_commitment` those of A and B, each at
/// its rows, bound and columns. For the schedules of the benchmarked choices with every instance
/// admitted, and the final commitments of those without the tail.
#[test]
fn every_check_reads_the_instances_of_its_matrices() {
    for bench in &BENCHES {
        let opening = Opening::new(bench);
        match opening.k {
            8 => missing_instances::<8>(&opening),
            4 => missing_instances::<4>(&opening),
            k => panic!("K = {k}"),
        }
    }
}

/// The heights of B and D that the rules try run from the least that the level admits at one
/// column to the least that it admits at 2^22 columns: one height when the same instance covers
/// both, more when the widest is admitted only at a larger height, up to the largest height when
/// none is admitted at 2^22 columns, and none when none is admitted at all. An instance below the
/// level counts for nothing.
#[test]
fn digit_heights_run_from_one_column_to_the_widest() {
    let level = Security::bits128();
    let (q, d, b) = (Q32, 256, 16);
    let at = |rows: usize, width: usize, bits: f64| costed(q, rows, 15, width, bits, bits);
    let heights =
        |list: Vec<Costed>| with_list(list, || HachiChoices::digit_heights(level, q, d, b));
    assert_eq!(heights(vec![at(2 * d, WIDEST, 129.0)]), Some(2..=2));
    assert_eq!(
        heights(vec![at(2 * d, WIDEST - 1, 129.0), at(3 * d, WIDEST, 129.0)]),
        Some(2..=3)
    );
    assert_eq!(
        heights(vec![at(2 * d, 1 << 10, 129.0)]),
        Some(2..=MAX_HEIGHT)
    );
    assert_eq!(heights(vec![at(2 * d, WIDEST, 127.99)]), None);
    assert_eq!(heights(Vec::new()), None);
    // A height of d rows from the first instance on, which covers all larger ones.
    assert_eq!(heights(vec![at(d, WIDEST, 129.0)]), Some(1..=1));
}

/// A costed instance covers the instances with at least its rows, at most its bound and at most
/// its columns, at the same modulus, at the levels its cost meets, and nothing else: one row
/// fewer, a bound one higher, one column more or another modulus is refused.
#[test]
fn a_costed_instance_covers_by_the_reductions_and_nothing_else() {
    let (l100, l128) = (Security::bits100(), Security::bits128());
    let both = costed(Q32, 1024, 1000, 100_000, 130.0, 128.0);
    let below = costed(Q32, 512, 1000, 100_000, 130.0, 99.99);
    let hundred = costed(Q48, 768, 50, 2000, 120.0, 100.0);
    with_list(vec![below, both, hundred], || {
        for level in [l100, l128] {
            for (rows, bound, width) in [
                (1024, 1000, 100_000),
                (1025, 1000, 100_000),
                (1024, 999, 100_000),
                (1024, 1000, 99_999),
                (4096, 1, 1),
            ] {
                assert!(
                    level.sis_secure(rows, Q32, bound, width),
                    "{rows} {bound} {width}"
                );
            }
            for (rows, bound, width) in [
                (1023, 1000, 100_000),
                (1024, 1001, 100_000),
                (1024, 1000, 100_001),
            ] {
                assert!(
                    !level.sis_secure(rows, Q32, bound, width),
                    "{rows} {bound} {width}"
                );
            }
            assert!(!level.sis_secure(1024, Q48, 1000, 100_000));
            // Below the level at both: 512 rows are covered by nothing that meets it.
            assert!(!level.sis_secure(512, Q32, 1, 1));
            // The bound 0 admits no nonzero solution.
            assert!(level.sis_secure(1, Q32, 0, usize::MAX));
        }
        assert!(l100.sis_secure(768, Q48, 50, 2000));
        assert!(!l128.sis_secure(768, Q48, 50, 2000));
    });
    // The cost that decides: the lower of the two, an infinite one not counted, with both
    // infinite the Euclidean cost, and a failed one fails.
    assert_eq!(both.cost(), Some(12_800));
    assert!(both.meets(128) && !costed(Q32, 1, 1, 1, 127.99, 500.0).meets(128));
    let inf = f64::INFINITY;
    assert_eq!(costed(Q32, 1, 1, 1, inf, 101.0).cost(), Some(10_100));
    assert_eq!(costed(Q32, 1, 1, 1, inf, inf).cost(), None);
    let euclidean = Costed {
        euclidean: Some(Bits::Finite(30_000)),
        ..costed(Q32, 1, 1, 1, inf, inf)
    };
    assert_eq!(euclidean.cost(), Some(30_000));
    let failed = Costed {
        lgsa: Bits::Failed,
        ..both
    };
    assert_eq!(failed.cost(), Some(0));
}

/// The frontier of a level holds the instances that meet it and that no other instance meeting
/// it covers, and the rule over it admits what the rule over the whole list admits: every costed
/// instance, and one row fewer, a bound one higher or a column more than each.
#[test]
fn the_frontiers_decide_as_the_whole_list() {
    for (level, frontier) in [
        (Security::bits100(), &SIS_FRONTIER_100[..]),
        (Security::bits128(), &SIS_FRONTIER_128[..]),
    ] {
        let lambda = level.lambda();
        let meeting: Vec<usize> = (0..SIS_COSTED.len())
            .filter(|&i| SIS_COSTED[i].meets(lambda))
            .collect();
        let want: Vec<u16> = meeting
            .iter()
            .filter(|&&i| {
                let e = &SIS_COSTED[i];
                !meeting.iter().any(|&j| {
                    j != i && SIS_COSTED[j].covers(e.rows, e.q, u128::from(e.bound), e.width)
                })
            })
            .map(|&i| u16::try_from(i).unwrap())
            .collect();
        assert_eq!(frontier, &want[..], "{lambda}");
        for c in &SIS_COSTED {
            let bound = u128::from(c.bound);
            for (rows, bound, width) in [
                (c.rows, bound, c.width),
                (c.rows - 1, bound, c.width),
                (c.rows, bound + 1, c.width),
                (c.rows, bound, c.width + 1),
            ] {
                assert_eq!(
                    level.sis_secure(rows, c.q, bound, width),
                    covered(&SIS_COSTED, lambda, rows, c.q, bound, width),
                    "{lambda}: {rows} {bound} {width} {}",
                    c.q
                );
            }
        }
    }
}

/// The costed list is its JSON lines (`tools/sis_costed.jsonl`), ordered by modulus, rows, bound
/// and columns without repeats, with the levels that each line says it meets.
#[test]
fn the_costed_list_is_its_json_lines() {
    let text = include_str!("../../tools/sis_costed.jsonl");
    assert_eq!(parse(text), SIS_COSTED);
    assert!(
        SIS_COSTED
            .windows(2)
            .all(|w| (w[0].q, w[0].rows, w[0].bound, w[0].width)
                < (w[1].q, w[1].rows, w[1].bound, w[1].width))
    );
    for (line, c) in text.lines().zip(&SIS_COSTED) {
        let v: serde_json::Value = serde_json::from_str(line).unwrap();
        let meets: Vec<u64> = v["meets"]
            .as_array()
            .unwrap()
            .iter()
            .map(|m| m.as_u64().unwrap())
            .collect();
        let want: Vec<u64> = [100, 128]
            .into_iter()
            .filter(|&l| c.meets(l as u32))
            .collect();
        assert_eq!(meets, want, "{line}");
    }
}

/// An instance that no costed instance covers is refused, and a rule at a modulus without costed
/// instances finds no choices, with an error that points to `docs/parameters.md`.
#[test]
fn uncosted_instances_are_refused() {
    const Q23: u64 = 8_388_637;
    assert!(SIS_COSTED.iter().all(|c| c.q != Q23));
    for level in [Security::bits100(), Security::bits128()] {
        assert!(!level.sis_secure(1 << 20, Q23, 1, 1));
        let e = HachiChoices::derive::<8>(Q23, Shape::MultilinearExt(16), level).unwrap_err();
        assert!(e.to_string().contains("docs/parameters.md"), "{e}");
    }
}

/// At a masked level the instance of A has the nu + n_A columns of A' besides A's, and the widths
/// of A, B and D of a masked iteration are those with which the commitment and the iteration
/// expand the matrices (`Layout::width`, `IterParams::d_cols`). A width that does not fit a word
/// saturates.
#[test]
fn masked_widths_count_the_columns_of_a_prime() {
    const Q23: u64 = 8_388_637;
    let choices = HachiChoices::toy_hiding(64);
    let hiding = choices.hiding.unwrap();
    let pcs = HachiPcs::<4>::new(Q23, choices.clone()).unwrap();
    let schedule = pcs.multilinear_ext_schedule(12).unwrap();
    let it = &schedule.iterations[0];
    assert!(it.layout.masked);
    let [a, b, d] = iteration_instances(&choices, it);
    assert_eq!(a.rows, hiding.n_a * 64);
    assert_eq!(
        a.width,
        (it.layout.width(it.delta) + hiding.nu + hiding.n_a) * 64
    );
    assert_eq!(b.width, it.layout.chunks() * it.n_a * it.delta * 64);
    assert_eq!(d.width, it.d_cols() * 64);
    let plain = Layout {
        masked: false,
        ..it.layout
    };
    assert_eq!(
        width_a(&choices, &plain, it.delta),
        plain.width(it.delta) * 64
    );
    let huge = Layout { m: 70, ..plain };
    assert_eq!(width_a(&choices, &huge, it.delta), usize::MAX);
    assert_eq!(
        width_b(&choices, &Layout { r: 64, ..plain }, 1, 1),
        usize::MAX
    );
}
