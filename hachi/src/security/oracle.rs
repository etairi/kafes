//! The loop that builds the costed list (`docs/testing.md`, "The costed Module-SIS instances"),
//! as an ignored test. It runs the rules of the parameter sets of `docs/parameters.md` with an
//! oracle in place of the list, and prints the instances that remain to cost.
//!
//! The oracle reads the instances costed so far, passing and failing, from the JSON lines that
//! `tools/sis_costed.py` writes. It answers that a level admits an instance that a costed instance
//! meeting the level covers (the rule of the list, `covered`), that it refuses an instance that
//! covers a costed instance below the level (the same modulus, at most its rows, at least its
//! bound and at least its columns), and otherwise that it does not know. In the optimistic run it
//! counts an unknown instance as admitted, and in the strict run as refused, as the list does.
//!
//! For each set it prints a line `CASE` with the choices of both runs and the least margin of the
//! strict run's choices (over their instances, the cost of the dearest costed instance that
//! covers each, less the level), and the lines `PROBE <case>
//! <step> <matrix> <rows> <bound> <columns> <q>` of the instances that the optimistic choices rely
//! on and that the oracle does not know: those of every iteration of their schedules, of the final
//! commitment where the witness is sent in the clear, and of the fold over the final witness, whose
//! split the split rule took. For the rule without a tail and the rule with masks also those of the
//! schedule with the Greyhound tail of the smallest proof (the column of `docs/parameters.md`), and
//! for every rule the instances of $\mathbf B$ and $\mathbf D$ at $2^{22}$ columns whose answers
//! set the heights that it tries. Both runs refuse an unknown instance of those heights, as the
//! list does, so that they try the same heights. Once both runs agree and the optimistic choices
//! rely on no unknown instance, the choices that the list gives at run time are those of the
//! optimistic run, in which a candidate ranked above them failed on an instance known to fail
//! (`docs/parameters.md`, "How the instances were chosen", says when that makes them the choices
//! of every instance costed).
//!
//! It needs the rules on the thread that holds the oracle, so it runs without the feature
//! `parallel`, and with the feature `greyhound` for the rule with the tail:
//!
//! ```sh
//! HACHI_COSTED=hachi/tools/sis_costed.jsonl HACHI_PROBE=probe.txt \
//!     cargo test -p kafes-hachi --no-default-features --features greyhound --lib -- \
//!     --ignored security::oracle --nocapture
//! ```
//!
//! `HACHI_THREADS` sets the number of sets run at once (the available parallelism by default),
//! and `HACHI_SETS` a substring that the names of the sets run must contain.

use super::tests::{parse, with_rule};
use super::*;
use crate::greyhound_tail::GreyhoundTail;
use crate::params::witness_size;
use crate::{HachiPcs, Tail, TailMode};
use core::cell::RefCell;
use std::collections::BTreeSet;
use std::rc::Rc;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

/// The moduli of the parameter sets, as `examples/levels.rs` names them.
const MODULI: [(&str, u64); 3] = [
    ("q32", (1 << 32) - 99),
    ("q48", (1 << 48) - 59),
    ("q62", (1 << 62) - 171),
];
/// The numbers of variables of the parameter sets.
const VARS: [usize; 3] = [16, 20, 24];
/// The seed of the tails, as in `examples/levels.rs`.
const SEED: [u8; 32] = [0u8; 32];

/// What the oracle knows of an instance.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Known {
    Admitted,
    Refused,
    Unknown,
}

/// What the oracle knows of the instance with `rows` rows, the modulus `q`, the bound `bound`
/// and `width` columns at $\lambda$ = `lambda`, from the costed `list`.
fn classify(list: &[Costed], lambda: u32, rows: usize, q: u64, bound: u128, width: usize) -> Known {
    if covered(list, lambda, rows, q, bound, width) {
        return Known::Admitted;
    }
    let refused = list.iter().any(|f| {
        f.q == q
            && !f.meets(lambda)
            && rows <= f.rows
            && bound >= u128::from(f.bound)
            && width >= f.width
    });
    if refused {
        Known::Refused
    } else {
        Known::Unknown
    }
}

/// An instance as the probe names it: $\lambda$, $q$, rows, bound and columns.
type Probe = (u32, u64, usize, u128, usize);

/// The oracle of one run.
struct Oracle {
    list: Arc<Vec<Costed>>,
    optimistic: bool,
    /// The unknown instances that it was asked about.
    unknown: RefCell<BTreeSet<Probe>>,
    /// The unknown instances of the heights of B and D at [`WIDEST`] columns.
    heights: RefCell<BTreeSet<Probe>>,
}

impl Oracle {
    fn new(list: &Arc<Vec<Costed>>, optimistic: bool) -> Rc<Self> {
        Rc::new(Self {
            list: Arc::clone(list),
            optimistic,
            unknown: RefCell::new(BTreeSet::new()),
            heights: RefCell::new(BTreeSet::new()),
        })
    }

    /// The answer. An unknown instance of the heights at [`WIDEST`] columns is refused in both
    /// runs, as the list refuses it: the optimistic run then tries the heights that the strict
    /// one tries, the most that the unknown answers can give.
    fn answer(&self, lambda: u32, rows: usize, q: u64, bound: u128, width: usize) -> bool {
        match classify(&self.list, lambda, rows, q, bound, width) {
            Known::Admitted => true,
            Known::Refused => false,
            Known::Unknown if super::tests::Widest::marked() => {
                self.heights
                    .borrow_mut()
                    .insert((lambda, q, rows, bound, width));
                false
            }
            Known::Unknown => {
                self.unknown
                    .borrow_mut()
                    .insert((lambda, q, rows, bound, width));
                self.optimistic
            }
        }
    }
}

/// Runs `f` with `oracle` deciding Module-SIS on this thread.
fn under<T>(oracle: &Rc<Oracle>, f: impl FnOnce() -> T) -> T {
    let o = Rc::clone(oracle);
    with_rule(
        move |lambda, rows, q, bound, width| o.answer(lambda, rows, q, bound, width),
        f,
    )
}

/// The rules of the parameter sets.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Rule {
    Plain,
    Tail,
    Masked,
}

/// The instances that a schedule of `choices` relies on, by step: every iteration's, the final
/// commitment's if the final witness is `sent` in the clear, and those of a fold over the final
/// witness, whose split the split rule took ([`split_keeps_level`]).
fn path(
    choices: &HachiChoices,
    q: u64,
    schedule: &Schedule,
    sent: bool,
) -> Vec<(String, SisInstance)> {
    let mut out = Vec::new();
    for (i, it) in schedule.iterations.iter().enumerate() {
        for x in iteration_instances(choices, it) {
            out.push((format!("it{i}"), x));
        }
    }
    let delta = num_digits(q, choices.b).expect("digits");
    let last = &schedule.final_layout;
    if sent {
        for x in commitment_instances(choices, last, delta).expect("a commitment") {
            out.push(("final".into(), x));
        }
    }
    if let (Ok(n_a), Ok((_, tau, _, _))) =
        (height(choices, last), witness_size(choices, delta, last))
    {
        for x in fold_instances(choices, last, n_a, tau, delta) {
            out.push(("split".into(), x));
        }
    }
    out
}

/// The choices of a run and the sizes they give, or the error.
type Outcome = core::result::Result<String, String>;

/// The instances that a rule's choices rely on, with the tag of their schedule and their step.
type Steps = Vec<(String, String, SisInstance)>;

/// The words of the choices.
fn summary(choices: &HachiChoices) -> String {
    let mut s = format!(
        "d {} b {} omega {} n {},{},{}",
        choices.d, choices.b, choices.omega, choices.n_a, choices.n_b, choices.n_d
    );
    if let Some(h) = choices.hiding {
        s += &format!(" nu {} masked n_A {} phi {}", h.nu, h.n_a, h.phi);
    }
    s
}

/// The tables of a schedule, as `docs/parameters.md` lists them.
fn tables(schedule: &Schedule) -> String {
    schedule
        .iterations
        .iter()
        .map(|it| it.table_vars.to_string())
        .collect::<Vec<_>>()
        .join(",")
}

/// One rule for one set under `oracle`: the outcome, and the path of the choices by step.
fn rule<const K: usize>(
    which: Rule,
    q: u64,
    vars: usize,
    level: Security,
) -> core::result::Result<(String, Steps), String> {
    let shape = Shape::MultilinearExt(vars);
    let err = |e: Error| e.to_string();
    let mut steps = Vec::new();
    // The schedule with the Greyhound tail of the smallest proof for the choices.
    let with_tail = |choices: &HachiChoices,
                     steps: &mut Steps,
                     tag: &str|
     -> core::result::Result<String, String> {
        let tail = GreyhoundTail::<K>::for_opening(q, choices, shape, SEED).map_err(err)?;
        let pcs = HachiPcs::<K>::new(q, choices.clone())
            .map_err(err)?
            .with_tail(Arc::new(tail), TailMode::Single)
            .map_err(err)?;
        let schedule = pcs.multilinear_ext_schedule(vars).map_err(err)?;
        let words = pcs.multilinear_ext_proof_words(vars).map_err(err)?;
        for (step, x) in path(choices, q, &schedule, false) {
            steps.push((tag.to_string(), step, x));
        }
        Ok(format!(
            "with the tail {} B ({} it., tables {})",
            words * 8,
            schedule.iterations.len(),
            tables(&schedule)
        ))
    };
    match which {
        Rule::Plain | Rule::Masked => {
            let (choices, tag) = match which {
                Rule::Plain => (HachiChoices::derive::<K>(q, shape, level), "plain"),
                _ => (HachiChoices::derive_hiding::<K>(q, shape, level), "masked"),
            };
            let choices = choices.map_err(err)?;
            let pcs = HachiPcs::<K>::new(q, choices.clone()).map_err(err)?;
            let schedule = pcs.multilinear_ext_schedule(vars).map_err(err)?;
            let words = pcs.multilinear_ext_proof_words(vars).map_err(err)?;
            for (step, x) in path(&choices, q, &schedule, true) {
                steps.push((tag.to_string(), step, x));
            }
            let tail = with_tail(&choices, &mut steps, &format!("{tag}tail"))
                .unwrap_or_else(|e| format!("with the tail none ({e})"));
            Ok((
                format!(
                    "{} tables {} proof {} B commitment {} B, {tail}",
                    summary(&choices),
                    tables(&schedule),
                    words * 8,
                    pcs.commitment_words() * 8
                ),
                steps,
            ))
        }
        Rule::Tail => {
            let (choices, tail) = GreyhoundTail::<K>::derive(q, shape, level, SEED).map_err(err)?;
            let max_vars = Tail::<K>::max_vars(&tail);
            let pcs = HachiPcs::<K>::new(q, choices.clone())
                .map_err(err)?
                .with_tail(Arc::new(tail), TailMode::Single)
                .map_err(err)?;
            let schedule = pcs.multilinear_ext_schedule(vars).map_err(err)?;
            let words = pcs.multilinear_ext_proof_words(vars).map_err(err)?;
            for (step, x) in path(&choices, q, &schedule, false) {
                steps.push(("tail".to_string(), step, x));
            }
            Ok((
                format!(
                    "{} tables {} max_vars {max_vars} proof with the tail {} B commitment {} B",
                    summary(&choices),
                    tables(&schedule),
                    words * 8,
                    pcs.commitment_words() * 8
                ),
                steps,
            ))
        }
    }
}

/// The least margin of a schedule of the choices: over its instances (the choices' own, not the
/// column with the tail of a rule without it), the cost of the dearest costed instance that covers
/// each, less the level.
fn least_margin(list: &[Costed], which: Rule, lambda: u32, q: u64, steps: &Steps) -> String {
    let mut margin: Option<(i64, String)> = None;
    for (tag, step, x) in steps {
        if tag.ends_with("tail") && which != Rule::Tail {
            continue;
        }
        let best = list
            .iter()
            .filter(|p| p.covers(x.rows, q, x.bound, x.width))
            .filter_map(Costed::cost)
            .max();
        let m = best.map_or(i64::MIN, |c| i64::from(c) - 100 * i64::from(lambda));
        if margin.as_ref().is_none_or(|(least, _)| m < *least) {
            margin = Some((m, format!("{step} {}", x.matrix)));
        }
    }
    match margin {
        Some((m, at)) if m > i64::MIN => format!("{:+.2} at {at}", m as f64 / 100.0),
        Some((_, at)) => format!("uncovered at {at}"),
        None => "none".into(),
    }
}

/// The report of one set: its `CASE` line and its `PROBE` lines.
fn set<const K: usize>(
    list: &Arc<Vec<Costed>>,
    which: Rule,
    level: Security,
    (name, q): (&str, u64),
    vars: usize,
) -> (String, Vec<String>) {
    let lambda = level.lambda();
    let case = |tag: &str| format!("{lambda}-{name}k{K}-{vars}-{tag}");
    let base = case(match which {
        Rule::Plain => "plain",
        Rule::Tail => "tail",
        Rule::Masked => "masked",
    });
    let optimistic = Oracle::new(list, true);
    let found = under(&optimistic, || rule::<K>(which, q, vars, level));
    let mut probe = BTreeSet::new();
    let mut lines = Vec::new();
    let mut unknown_path = 0;
    let (opt, steps): (Outcome, _) = match found {
        Ok((s, steps)) => (Ok(s), steps),
        Err(e) => (Err(e), Vec::new()),
    };
    for (tag, step, x) in steps {
        if classify(list, lambda, x.rows, q, x.bound, x.width) == Known::Unknown {
            unknown_path += 1;
            let line = format!(
                "PROBE {} {step} {} {} {} {} {q}",
                case(&tag),
                x.matrix,
                x.rows,
                x.bound,
                x.width
            );
            if probe.insert(line.clone()) {
                lines.push(line);
            }
        }
    }
    // The heights of B and D: the answers at 2^22 columns that the oracle did not know.
    let mut unknown_heights = 0;
    for &(_, _, rows, bound, width) in optimistic.heights.borrow().iter() {
        unknown_heights += 1;
        let line = format!("PROBE {base} height BD {rows} {bound} {width} {q}");
        if probe.insert(line.clone()) {
            lines.push(line);
        }
    }
    let strict = Oracle::new(list, false);
    // The margin of the strict run's choices, those that the list gives at run time.
    let (strict, margin): (Outcome, String) =
        match under(&strict, || rule::<K>(which, q, vars, level)) {
            Ok((s, steps)) => (Ok(s), least_margin(list, which, lambda, q, &steps)),
            Err(e) => (Err(e), "none".into()),
        };
    let same = opt == strict;
    let show = |o: &Outcome| match o {
        Ok(s) => s.clone(),
        Err(e) => format!("none: {e}"),
    };
    let report = format!(
        "CASE {base} same={same} unknown_path={unknown_path} unknown_heights={unknown_heights} \
         least_margin={margin}\n  optimistic: {}\n  strict: {}",
        show(&opt),
        show(&strict)
    );
    (report, lines)
}

/// The loop's step: every parameter set under the oracle (module documentation).
#[test]
#[ignore = "the loop that builds the costed list: run by hand (docs/testing.md)"]
fn oracle() {
    assert_eq!(
        kafes_math::par::current_num_threads(),
        1,
        "the oracle needs the rules on its own thread: build without the feature parallel"
    );
    let costed = std::env::var("HACHI_COSTED").expect("HACHI_COSTED: the costed JSON lines");
    let out = std::env::var("HACHI_PROBE").expect("HACHI_PROBE: the file for the PROBE lines");
    let filter = std::env::var("HACHI_SETS").unwrap_or_default();
    let threads = std::env::var("HACHI_THREADS")
        .ok()
        .and_then(|t| t.parse().ok())
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |n| n.get()));
    let list = Arc::new(parse(
        &std::fs::read_to_string(&costed).expect("the costed list"),
    ));
    assert!(
        list.windows(2)
            .all(|w| (w[0].q, w[0].rows, w[0].bound, w[0].width)
                < (w[1].q, w[1].rows, w[1].bound, w[1].width)),
        "the list is ordered"
    );
    type Job = (Rule, Security, (&'static str, u64), usize, usize);
    let mut jobs: Vec<Job> = Vec::new();
    for which in [Rule::Plain, Rule::Tail, Rule::Masked] {
        for level in [Security::bits128(), Security::bits100()] {
            for modulus in MODULI {
                for vars in VARS {
                    for k in [4, 8] {
                        jobs.push((which, level, modulus, vars, k));
                    }
                }
            }
        }
    }
    jobs.retain(|&(which, level, (name, _), vars, k)| {
        let tag = format!("{which:?}").to_lowercase();
        format!("{}-{name}k{k}-{vars}-{tag}", level.lambda()).contains(&filter)
    });
    let next = AtomicUsize::new(0);
    let results: Mutex<Vec<(usize, String, Vec<String>)>> = Mutex::new(Vec::new());
    std::thread::scope(|scope| {
        for _ in 0..threads.min(jobs.len()) {
            std::thread::Builder::new()
                .stack_size(64 << 20)
                .spawn_scoped(scope, || {
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        let Some(&(which, level, modulus, vars, k)) = jobs.get(i) else {
                            break;
                        };
                        let (report, lines) = match k {
                            4 => set::<4>(&list, which, level, modulus, vars),
                            _ => set::<8>(&list, which, level, modulus, vars),
                        };
                        println!("{report}");
                        results.lock().unwrap().push((i, report, lines));
                    }
                })
                .expect("a thread");
        }
    });
    let mut results = results.into_inner().unwrap();
    results.sort_by_key(|r| r.0);
    let mut probe = String::new();
    let (mut open, mut lines) = (0, 0);
    for (_, report, set_lines) in &results {
        if !report.contains("same=true unknown_path=0 ") {
            open += 1;
        }
        lines += set_lines.len();
        for line in set_lines {
            probe += line;
            probe.push('\n');
        }
    }
    // The paper's A (Section 5.1), which `docs/parameters.md` rates.
    let paper = (1024, (1u64 << 32) - 99, 4_473_856u128, 1usize << 15);
    if classify(&list, 100, paper.0, paper.1, paper.2, paper.3) == Known::Unknown {
        probe += &format!(
            "PROBE 100-paper-16 it0 A {} {} {} {}\n",
            paper.0, paper.2, paper.3, paper.1
        );
        lines += 1;
    }
    std::fs::write(&out, probe).expect("the probe file");
    println!(
        "{} sets, {open} open, {lines} PROBE lines in {out}",
        results.len()
    );
}
