//! The parameter sets of [`crate::Schedule::preset`] at 100 bits (the crate's `docs/parameters.md`
//! lists them, with their sizes, their least margins and how they were chosen).

use crate::challenges::{D64, D128, D256, Family};
use crate::schedule::OpeningMethod::{Packing, Trace};
use crate::schedule::{Level, OpeningMethod, Schedule, Terminal};

/// The nonces $N_{try}$ of every fold and of the terminal.
pub(crate) const NONCES: u32 = 32;

/// One level of a preset, with every carried base equal to $b^\star$ ($b_1$, $b_z$ and the
/// quotient base): $d_A$, the opening method, $n_A$, $M$, $b^\star$, $(d_B, n_B)$, $S_B$, the
/// family, $\delta_f$, $(d_D, n_D)$ and whether the level is compressed.
#[allow(clippy::too_many_arguments)]
fn shape(
    d_a: usize,
    method: OpeningMethod,
    n_a: usize,
    block: usize,
    b_range: u64,
    outer: (usize, usize),
    slices: usize,
    family: Family,
    fold_digits: usize,
    opening: (usize, usize),
    compressed: bool,
) -> Level {
    Level {
        d_a,
        method,
        n_a,
        block,
        b_open: b_range,
        d_b: outer.0,
        n_b: outer.1,
        slices,
        family,
        b_fold: b_range,
        fold_digits,
        d_d: opening.0,
        n_d: opening.1,
        b_quot: b_range,
        b_range,
        nonces: NONCES,
        compressed,
    }
}

/// The terminal of a preset: $d_{A,term}$, $n_{A,term}$, $M_{term}$, the family and the
/// bound $\beta$.
fn terminal(d_a: usize, n_a: usize, block: usize, family: Family, bound: u64) -> Terminal {
    Terminal {
        d_a,
        n_a,
        block,
        family,
        bound,
        nonces: NONCES,
    }
}

/// The preset of `variables` variables at `lambda` bits, if there is one.
pub(crate) fn schedule(variables: usize, lambda: u32) -> Option<Schedule> {
    if lambda != 100 {
        return None;
    }
    let (base, levels, terminal) = match variables {
        16 => (
            256,
            vec![
                shape(512, Packing { d_car: 128 }, 2, 16, 16, (128, 1), 1, D128, 4, (128, 1), true),
                shape(256, Packing { d_car: 64 }, 4, 128, 16, (128, 1), 1, D64, 3, (128, 1), true),
                shape(128, Trace, 6, 256, 64, (128, 2), 1, D128, 2, (128, 2), false),
            ],
            terminal(64, 14, 256, D64, 8032),
        ),
        20 => (
            2048,
            vec![
                shape(512, Packing { d_car: 64 }, 3, 64, 16, (128, 2), 1, D64, 5, (128, 1), true),
                shape(256, Packing { d_car: 64 }, 4, 256, 8, (128, 1), 1, D64, 4, (128, 1), true),
                shape(64, Trace, 13, 512, 16, (64, 4), 1, D64, 3, (64, 2), true),
                shape(128, Trace, 6, 256, 64, (128, 2), 1, D128, 2, (128, 2), false),
            ],
            terminal(64, 14, 256, D64, 8032),
        ),
        22 => (
            256,
            vec![
                shape(2048, Packing { d_car: 64 }, 1, 32, 8, (256, 1), 8, D64, 6, (256, 1), true),
                shape(256, Packing { d_car: 64 }, 4, 512, 8, (128, 1), 1, D64, 4, (128, 1), true),
                shape(64, Trace, 13, 1024, 8, (64, 2), 1, D64, 4, (64, 2), true),
                shape(64, Trace, 13, 512, 16, (64, 4), 1, D64, 3, (64, 2), true),
                shape(128, Trace, 6, 256, 64, (128, 2), 1, D128, 2, (128, 2), false),
            ],
            terminal(64, 14, 256, D64, 8032),
        ),
        24 => (
            256,
            vec![
                shape(2048, Packing { d_car: 64 }, 1, 64, 8, (256, 1), 8, D64, 6, (256, 1), true),
                shape(512, Packing { d_car: 64 }, 2, 256, 8, (256, 1), 2, D64, 4, (256, 1), true),
                shape(128, Trace, 6, 512, 16, (128, 2), 1, D128, 3, (128, 1), true),
                shape(256, Trace, 3, 128, 16, (128, 1), 1, D256, 3, (128, 1), true),
                shape(128, Trace, 6, 256, 64, (128, 2), 1, D128, 2, (128, 2), false),
            ],
            terminal(64, 14, 256, D64, 8032),
        ),
        _ => return None,
    };
    Some(Schedule {
        variables,
        base,
        levels,
        terminal,
    })
}
