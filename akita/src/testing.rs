//! The schedules and the randomness of the tests. Their parameters are chosen for speed and carry
//! no security claim.

use crate::challenges::D64;
use crate::field::{DEGREE, E, P32};
use crate::schedule::{Level, Schedule, Terminal};
use kafes_math::Ext;
use kafes_sampling::ShakePrg;
use kafes_sampling::uniform::{uniform_below, uniform_mod_q};

/// The setup seed of the tests.
pub(crate) const SEED: [u8; 32] = [42; 32];

/// The root fold of the test schedules: $2^{12}$ evaluations in 8 blocks of 8 elements of degree
/// 64, decomposed in base 16, $\mathbf B$ and $\mathbf D$ at degree 32 with two slices, and the
/// ranks $(n_A, n_B, n_D)$. The response $\mathbf z = \sum_i c_i \mathbf s_i$ is at most $8 \cdot
/// 51 \cdot 8 = 3264$, within four digits of base 16.
pub(crate) fn root_level(ranks: (usize, usize, usize)) -> Level {
    Level {
        d_a: 64,
        n_a: ranks.0,
        block: 8,
        b_open: 16,
        d_b: 32,
        n_b: ranks.1,
        slices: 2,
        family: D64,
        b_fold: 16,
        fold_digits: 4,
        d_d: 32,
        n_d: ranks.2,
        b_quot: 16,
        b_range: 16,
        nonces: 16,
        compressed: false,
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

/// One fold with ranks 2 and the terminal: the successor witness has $2^{15}$ entries in 16
/// terminal blocks.
pub(crate) fn two_levels() -> Schedule {
    Schedule {
        variables: 12,
        base: 16,
        levels: vec![root_level((2, 2, 2))],
        terminal: terminal(2, 16, 16),
    }
}

/// Two folds and the terminal: the second fold opens the $2^{15}$ entries of the first witness
/// in 32 blocks of 16 elements, with digits of base 8 and a single range stage ($b^\star = 8$).
/// Its response is at most $32 \cdot 51 \cdot 16 = 26112$, within six digits of base 8.
pub(crate) fn three_levels() -> Schedule {
    Schedule {
        variables: 12,
        base: 16,
        levels: vec![
            root_level((1, 1, 1)),
            Level {
                d_a: 64,
                n_a: 1,
                block: 16,
                b_open: 8,
                d_b: 64,
                n_b: 2,
                slices: 1,
                family: D64,
                b_fold: 8,
                fold_digits: 6,
                d_d: 64,
                n_d: 2,
                b_quot: 8,
                b_range: 8,
                nonces: 16,
                compressed: false,
            },
        ],
        terminal: terminal(1, 32, 8),
    }
}

/// [`two_levels`] with the root's payloads compressed: the chains add $4096 + 2048$ digits for
/// the outer image of 128 residues, $2048 + 2048$ for the opening image of 64, and the quotients
/// of their four rows, so that the successor witness has $2^{16}$ entries in 32 terminal blocks.
pub(crate) fn two_levels_compressed() -> Schedule {
    let mut s = two_levels();
    s.levels[0].compressed = true;
    s.terminal = terminal(2, 32, 16);
    s
}

/// [`three_levels`] with the root's payloads compressed and the second level's compressed or
/// not: the first witness has $2^{16}$ entries in 64 blocks of the second fold, the second
/// $2^{17}$ in 64 terminal blocks.
pub(crate) fn three_levels_compressed(second: bool) -> Schedule {
    let mut s = three_levels();
    s.levels[0].compressed = true;
    s.levels[1].compressed = second;
    s.terminal = terminal(1, 64, 8);
    s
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
