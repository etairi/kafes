//! The schedules and the randomness of the tests. Their parameters are chosen for speed and carry
//! no security claim. Every schedule lies in the paper's analysed family: direct coefficient
//! packing at the folds of levels 0 and 1, the evaluation trace after them (F1), and a compressed
//! root, with compression that may stop once (F2).

use crate::challenges::{D16, D64};
use crate::field::{DEGREE, E, P32};
use crate::schedule::{Level, OpeningMethod, Schedule, Terminal};
use kafes_math::Ext;
use kafes_sampling::ShakePrg;
use kafes_sampling::uniform::{uniform_below, uniform_mod_q};

/// The setup seed of the tests.
pub(crate) const SEED: [u8; 32] = [42; 32];

/// The root fold of the test schedules, packed by coefficients and compressed: $2^{12}$
/// evaluations in 8 blocks of 4 ring elements of degree 128, decomposed in base 16, challenges in
/// the subring of degree $d_{car} = 16$ ([`D16`], so $h_{car} = 2$ and $\iota$ puts their
/// coefficients 8 apart), $\mathbf B$ and $\mathbf D$ at degree 32 with two slices, and the ranks
/// $(n_A, n_B, n_D)$. The response $\mathbf z = \sum_i \iota(c_i) \mathbf s_i$ is at most $8 \cdot
/// 16 \cdot 8 = 1024$, within three digits of base 16.
pub(crate) fn root_level(ranks: (usize, usize, usize)) -> Level {
    Level {
        d_a: 128,
        method: OpeningMethod::Packing { d_car: 16 },
        n_a: ranks.0,
        block: 4,
        b_open: 16,
        d_b: 32,
        n_b: ranks.1,
        slices: 2,
        family: D16,
        b_fold: 16,
        fold_digits: 3,
        d_d: 32,
        n_d: ranks.2,
        b_quot: 16,
        b_range: 16,
        nonces: 16,
        compressed: true,
    }
}

/// The second fold of the test schedules, on the $2^{16}$ entries of the root's witness, packed by
/// coefficients and compressed or not: 16 blocks of 64 elements of degree 64, challenges in the
/// subring of degree 16 ($h_{car} = 1$, coefficients 4 apart), digits of base 8 and a single range
/// stage ($b^\star = 8$). Its response is at most $16 \cdot 16 \cdot 8 = 2048$, within four digits
/// of base 8.
pub(crate) fn second_level(compressed: bool) -> Level {
    Level {
        d_a: 64,
        method: OpeningMethod::Packing { d_car: 16 },
        n_a: 1,
        block: 64,
        b_open: 8,
        d_b: 64,
        n_b: 2,
        slices: 1,
        family: D16,
        b_fold: 8,
        fold_digits: 4,
        d_d: 64,
        n_d: 2,
        b_quot: 8,
        b_range: 8,
        nonces: 16,
        compressed,
    }
}

/// The third fold of the test schedules, on the $2^{16}$ entries of the second witness, by the
/// evaluation trace: 32 blocks of 32 elements of degree 64 and full-ring challenges of [`D64`].
/// Its sources are the trace packing of digits of $A_8$, at most 8 in absolute value (Eq. (22)), so
/// its response is at most $32 \cdot 51 \cdot 8 = 13056$, within four digits of base 16.
pub(crate) fn third_level(compressed: bool) -> Level {
    Level {
        d_a: 64,
        method: OpeningMethod::Trace,
        n_a: 1,
        block: 32,
        b_open: 16,
        d_b: 64,
        n_b: 1,
        slices: 1,
        family: D64,
        b_fold: 16,
        fold_digits: 4,
        d_d: 64,
        n_d: 1,
        b_quot: 16,
        b_range: 16,
        nonces: 16,
        compressed,
    }
}

/// The terminal of the test schedules on a witness of digits in $A_{b^\star}$, whose packed
/// coefficients are at most $b^\star$ in absolute value: $\lVert \mathbf z \rVert_\infty \le B
/// \cdot 51 \cdot b^\star$.
pub(crate) fn terminal(n_a: usize, blocks: u64, b_range: u64) -> Terminal {
    Terminal {
        d_a: 64,
        n_a,
        block: 32,
        family: D64,
        bound: blocks * D64.l1() * b_range,
        nonces: 16,
    }
}

/// One fold with ranks 2 and the terminal: the successor witness has $2^{16}$ entries in 32
/// terminal blocks.
pub(crate) fn two_levels() -> Schedule {
    Schedule {
        variables: 12,
        base: 16,
        levels: vec![root_level((2, 2, 2))],
        terminal: terminal(2, 32, 16),
    }
}

/// Two folds packed by coefficients and the terminal, the second fold compressed or not: both
/// witnesses have $2^{16}$ entries, the second in 32 terminal blocks.
pub(crate) fn three_levels(second: bool) -> Schedule {
    Schedule {
        variables: 12,
        base: 16,
        levels: vec![root_level((1, 1, 1)), second_level(second)],
        terminal: terminal(1, 32, 8),
    }
}

/// Three folds, two packed by coefficients and one by the evaluation trace, and the terminal,
/// with the second and third folds compressed as `later` says (the paper's family asks that
/// compression, once stopped, does not resume): every witness has $2^{16}$ entries, the last in 32
/// terminal blocks.
pub(crate) fn four_levels(later: [bool; 2]) -> Schedule {
    Schedule {
        variables: 12,
        base: 16,
        levels: vec![
            root_level((1, 1, 1)),
            second_level(later[0]),
            third_level(later[1]),
        ],
        terminal: terminal(1, 32, 16),
    }
}

/// `n` residues of a test stream.
pub(crate) fn residues(seed: u8, n: usize) -> Vec<u64> {
    let mut prg = ShakePrg::new(&[seed; 32], b"kafes-akita/test/residues", 0);
    uniform_mod_q(&mut prg, P32, n).unwrap()
}

/// `n` elements of $E$ of a test stream.
pub(crate) fn points(seed: u8, n: usize) -> Vec<E> {
    residues(seed, n * DEGREE)
        .as_chunks::<DEGREE>()
        .0
        .iter()
        .map(|c| Ext(*c))
        .collect()
}

/// `n` digits of $A_b$ of a test stream.
pub(crate) fn digits(seed: u8, b: u64, n: usize) -> Vec<i64> {
    let mut prg = ShakePrg::new(&[seed; 32], b"kafes-akita/test/digits", 0);
    (0..n)
        .map(|_| uniform_below(&mut prg, b).unwrap() as i64 - (b / 2) as i64)
        .collect()
}
