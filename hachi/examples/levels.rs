//! The choices of the parameter rules at 128 and 100 bits for openings of multilinear
//! polynomials over $\mathbb F_{q^K}$ ([`Shape::MultilinearExt`]), with the sizes of the
//! commitment and of the proof, as markdown tables for `docs/parameters.md`:
//!
//! - the rule without a tail ([`HachiChoices::derive`]): the schedule, the $\log_2$ of its tables
//!   and of its knowledge error, and the proof, whose last table is sent in the clear, then the
//!   proof with Greyhound as the tail of the same choices (feature `greyhound`,
//!   `GreyhoundTail::for_opening`),
//! - the rule with the tail (feature `greyhound`, `GreyhoundTail::derive`): its choices, schedule
//!   and proof with the tail,
//! - with `--masked` instead, the rule with masks ([`HachiChoices::derive_hiding`]): its choices,
//!   masks, schedule and proof, and the proof with the Greyhound tail of the smallest proof for
//!   those choices.
//!
//! ```sh
//! cargo run --release -p kafes-hachi --example levels [--masked] [vars ...]
//! ```

use kafes_hachi::security::knowledge_error_bits;
use kafes_hachi::{HachiChoices, HachiPcs, Security, Shape};
use std::time::Instant;

/// The moduli of kafes-greyhound's tables, each $\equiv 5 \pmod 8$.
const MODULI: [(&str, u64); 3] = [
    ("2^32 - 99", (1 << 32) - 99),
    ("2^48 - 59", (1 << 48) - 59),
    ("2^62 - 171", (1 << 62) - 171),
];

/// The proof with Greyhound as the tail of the smallest proof
/// (`GreyhoundTail::for_opening`): its bytes, iterations and last table.
#[cfg(feature = "greyhound")]
fn with_tail<const K: usize>(
    q: u64,
    choices: &HachiChoices,
    vars: usize,
) -> Option<(usize, usize, usize)> {
    use kafes_hachi::TailMode;
    use kafes_hachi::greyhound_tail::GreyhoundTail;
    use std::sync::Arc;
    let tail =
        GreyhoundTail::<K>::for_opening(q, choices, Shape::MultilinearExt(vars), [0u8; 32]).ok()?;
    let v = *tail.sizes().first()?;
    let pcs = HachiPcs::<K>::new(q, choices.clone())
        .ok()?
        .with_tail(Arc::new(tail), TailMode::Single)
        .ok()?;
    let iterations = pcs.multilinear_ext_schedule(vars).ok()?.iterations.len();
    let words = pcs.multilinear_ext_proof_words(vars).ok()?;
    Some((words * 8, iterations, v))
}

#[cfg(not(feature = "greyhound"))]
fn with_tail<const K: usize>(
    _q: u64,
    _choices: &HachiChoices,
    _vars: usize,
) -> Option<(usize, usize, usize)> {
    None
}

fn row<const K: usize>(name: &str, q: u64, vars: usize, level: Security) {
    let start = Instant::now();
    let choices = match HachiChoices::derive::<K>(q, Shape::MultilinearExt(vars), level) {
        Ok(c) => c,
        Err(e) => {
            println!(
                "| {} | {name} | {K} | {vars} | none: {e} |  |  |  |  |  |  |  |  |  |  |",
                level.lambda()
            );
            return;
        }
    };
    let rule = start.elapsed();
    let pcs = HachiPcs::<K>::new(q, choices.clone()).expect("derived choices");
    let schedule = pcs.multilinear_ext_schedule(vars).expect("a schedule");
    let proof = pcs.multilinear_ext_proof_words(vars).expect("a proof size") * 8;
    let commitment = pcs.commitment_words() * 8;
    let error = knowledge_error_bits(&choices, q, K, &schedule, 0);
    let tables = schedule
        .iterations
        .iter()
        .map(|it| it.table_vars.to_string())
        .collect::<Vec<_>>()
        .join(", ");
    let tail = with_tail::<K>(q, &choices, vars).map_or("none".into(), |(bytes, it, v)| {
        format!("{bytes} ({it} it., 2^{v})")
    });
    println!(
        "| {} | {name} | {K} | {vars} | {} | {} | {} | {}, {}, {} | {tables} | {error:.1} | {commitment} | {proof} | {tail} | {:.2} s |",
        level.lambda(),
        choices.d,
        choices.b,
        choices.omega,
        choices.n_a,
        choices.n_b,
        choices.n_d,
        rule.as_secs_f64()
    );
}

/// A row of the rule with the tail.
#[cfg(feature = "greyhound")]
fn tail_row<const K: usize>(name: &str, q: u64, vars: usize, level: Security) {
    use kafes_hachi::greyhound_tail::GreyhoundTail;
    use kafes_hachi::{Tail, TailMode};
    use std::sync::Arc;
    let start = Instant::now();
    let shape = Shape::MultilinearExt(vars);
    let (choices, tail) = match GreyhoundTail::<K>::derive(q, shape, level, [0u8; 32]) {
        Ok(found) => found,
        Err(e) => {
            println!(
                "| {} | {name} | {K} | {vars} | none: {e} |  |  |  |  |  |  |  |  |  |",
                level.lambda()
            );
            return;
        }
    };
    let rule = start.elapsed();
    let max_vars = Tail::<K>::max_vars(&tail);
    let pcs = HachiPcs::<K>::new(q, choices.clone())
        .expect("derived choices")
        .with_tail(Arc::new(tail), TailMode::Single)
        .expect("a tail");
    let schedule = pcs.multilinear_ext_schedule(vars).expect("a schedule");
    let proof = pcs.multilinear_ext_proof_words(vars).expect("a proof size") * 8;
    let commitment = pcs.commitment_words() * 8;
    let error = knowledge_error_bits(&choices, q, K, &schedule, 0);
    let tables = schedule
        .iterations
        .iter()
        .map(|it| it.table_vars.to_string())
        .collect::<Vec<_>>()
        .join(", ");
    println!(
        "| {} | {name} | {K} | {vars} | {} | {} | {} | {}, {}, {} | {tables} | {max_vars} | {error:.1} | {commitment} | {proof} | {:.2} s |",
        level.lambda(),
        choices.d,
        choices.b,
        choices.omega,
        choices.n_a,
        choices.n_b,
        choices.n_d,
        rule.as_secs_f64()
    );
}

#[cfg(not(feature = "greyhound"))]
fn tail_row<const K: usize>(_name: &str, _q: u64, _vars: usize, _level: Security) {}

/// A row of the rule with masks.
fn masked_row<const K: usize>(name: &str, q: u64, vars: usize, level: Security) {
    let start = Instant::now();
    let choices = match HachiChoices::derive_hiding::<K>(q, Shape::MultilinearExt(vars), level) {
        Ok(c) => c,
        Err(e) => {
            println!(
                "| {} | {name} | {K} | {vars} | none: {e} |  |  |  |  |  |  |  |  |  |  |  |",
                level.lambda()
            );
            return;
        }
    };
    let rule = start.elapsed();
    let hiding = choices.hiding.expect("masks");
    let pcs = HachiPcs::<K>::new(q, choices.clone()).expect("derived choices");
    let schedule = pcs.multilinear_ext_schedule(vars).expect("a schedule");
    let proof = pcs.multilinear_ext_proof_words(vars).expect("a proof size") * 8;
    let commitment = pcs.commitment_words() * 8;
    let error = knowledge_error_bits(&choices, q, K, &schedule, 0);
    let tables = schedule
        .iterations
        .iter()
        .map(|it| it.table_vars.to_string())
        .collect::<Vec<_>>()
        .join(", ");
    let tail = with_tail::<K>(q, &choices, vars).map_or("none".into(), |(bytes, it, v)| {
        format!("{bytes} ({it} it., 2^{v})")
    });
    println!(
        "| {} | {name} | {K} | {vars} | {} | {} | {} | {}, {}, {} | {}, {}, {} | {} | {tables} | {error:.1} | {commitment} | {proof} | {tail} | {:.2} s |",
        level.lambda(),
        choices.d,
        choices.b,
        choices.omega,
        choices.n_a,
        choices.n_b,
        choices.n_d,
        hiding.nu,
        hiding.n_a,
        hiding.phi,
        hiding.attempts(),
        rule.as_secs_f64()
    );
}

fn main() {
    let masked = std::env::args().any(|a| a == "--masked");
    let vars: Vec<usize> = std::env::args()
        .skip(1)
        .filter(|a| a != "--masked")
        .map(|a| a.parse().expect("a number of variables"))
        .collect();
    let vars = if vars.is_empty() {
        vec![16, 20, 24]
    } else {
        vars
    };
    if masked {
        println!(
            "| level | q | K | vars | d | b | omega | n_A, n_B, n_D | nu, masked n_A, phi | attempts | tables (log2) | log2 error | commitment (B) | proof (B) | with the Greyhound tail (B) | rule |"
        );
        println!("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|");
        for level in [Security::bits128(), Security::bits100()] {
            for (name, q) in MODULI {
                for &v in &vars {
                    masked_row::<4>(name, q, v, level);
                    masked_row::<8>(name, q, v, level);
                }
            }
        }
        return;
    }
    println!(
        "| level | q | K | vars | d | b | omega | n_A, n_B, n_D | tables (log2) | log2 error | commitment (B) | proof (B) | with the Greyhound tail (B) | rule |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|");
    for level in [Security::bits128(), Security::bits100()] {
        for (name, q) in MODULI {
            for &v in &vars {
                row::<4>(name, q, v, level);
                row::<8>(name, q, v, level);
            }
        }
    }
    if cfg!(feature = "greyhound") {
        println!();
        println!(
            "| level | q | K | vars | d | b | omega | n_A, n_B, n_D | tables (log2) | max_vars | log2 error | commitment (B) | proof with the tail (B) | rule |"
        );
        println!("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|");
        for level in [Security::bits128(), Security::bits100()] {
            for (name, q) in MODULI {
                for &v in &vars {
                    tail_row::<4>(name, q, v, level);
                    tail_row::<8>(name, q, v, level);
                }
            }
        }
    }
}
