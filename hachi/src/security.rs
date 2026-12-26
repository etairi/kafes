//! Security levels ([`Security`]): 128 bits, the default, and 100 bits, the conditions a level
//! puts on the choices, and the rule [`HachiChoices::derive`] that picks the choices of the
//! smallest proof at a level.
//!
//! A level of $\lambda$ bits asks the following of the choices ([`check_choices`]), of every
//! iteration of every schedule ([`check_iteration`]), of the commitment that the verifier
//! recomputes from the witness sent in the clear ([`check_commitment`]), and of the knowledge error
//! of a whole opening ([`check_schedule`]).
//!
//! **Module-SIS.** Binding rests on Module-SIS in the infinity norm for the matrices of each
//! iteration (paper, Lemmas 7 and 8), each with $n d$ rows of $\mathbb Z_q$ for a matrix of height
//! $n$. With the balanced digits of `kafes_math::decompose`, whose differences are at most
//! $b - 1$:
//! - $\mathbf A$, with the bound $8 \omega Z$, where $Z$ is the largest absolute value of $\tau$
//!   balanced digits of base $b$. Two transcripts of the fold that differ in chunk $j$ give
//!   $\bar c_j \mathbf s_j = \mathbf z^{(j)} - \mathbf z^{(0)}$, with $\lVert \bar c_j \mathbf s_j
//!   \rVert_\infty \le 2 Z$ (the digits of $\hat{\mathbf z}$ are range-checked) and $\lVert \bar
//!   c_j \rVert_1 \le 2 \omega$ (Lemma 8). Two such weak openings of one commitment give a solution
//!   of infinity norm at most $2 \cdot 2\omega \cdot 2Z$ (Lemma 7).
//! - $\mathbf B$ and $\mathbf D$, with the bound $b - 1$: two transcripts with different
//!   $\hat{\mathbf t}$ or $\hat{\mathbf w}$, whose digits are range-checked, give a solution of
//!   that norm (Lemma 8, which states the looser $2b$).
//! - The final step sends a witness in the clear and the verifier recomputes its commitment, which
//!   must bind: $\mathbf A$ with $2 \beta_s$ and $\mathbf B$ with $b - 1$, for the input's
//!   commitment without iterations and for the commitment $\mathbf u'$ of the last next witness
//!   otherwise.
//!
//! Each instance has its matrix's rows and columns over $\mathbb Z_q$: $n d$ rows and $w d$
//! columns for a matrix of $n \times w$ ring elements (`SisInstance`). At a masked level the
//! instance of $\mathbf A$ also has the $\nu + n_A$ columns of $\mathbf A' = [\mathbf A_1' \mid
//! \mathbf I_{n_A}]$, since a weak opening binds $\mathbf s_i$ and $\boldsymbol\varrho_i$ together.
//!
//! **The costed instances.** A level admits an instance only if a costed instance covers it
//! ([`Security::sis_secure`]): an entry of the list `sis_costed`, which `tools/sis_costed.py`
//! writes from `tools/sis_costed.jsonl`, with the same modulus, at most the instance's rows, at
//! least its bound and at least its columns, and a cost that meets the level. Each direction is a
//! reduction: a solution for more rows solves fewer rows, one in fewer columns extends to more by
//! zeros, and one within a smaller bound is within a larger one. Every other instance is refused,
//! and there is no model to fall back on at run time. The costs are the Lattice Estimator's
//! (Albrecht, Player and Scott, Journal of Mathematical Cryptology 9(3), 2015, and its later
//! versions) under the core-SVP model, $2^{0.292\beta}$ for the block size $\beta$ (the model of
//! kafes-greyhound's levels): for each of the estimator's two models of a reduced basis, the GSA
//! and the LGSA, the least cost over the number of columns that the attack uses, up to the
//! instance's own. An instance meets $\lambda$ when the lower of the two costs is at least
//! $\lambda$. Where the estimator finds both infinite, the cost of Euclidean SIS at the bound
//! $\beta \sqrt m$ for $m$ columns stands in, as a lower estimate: a solution of infinity norm at
//! most $\beta$ has Euclidean norm at most $\beta \sqrt m$. The list holds the instances of the
//! rules' choices for the parameter sets of `docs/parameters.md`, and those that rule out the
//! candidates ranked above them, so the rules find those choices. For other inputs they find
//! choices only where costed instances cover every instance of a schedule.
//!
//! **Knowledge error.** The knowledge error of an opening is at most $2^{-\lambda}$. It is the sum
//! of the errors of its rounds (the paper's Lemma 4), with $\mathbb F_{q^K}$ of $q^K$ elements:
//! - the fold, coordinate-wise 2-special sound over $2^r$ chunks (Lemma 8), has the error $2^r /
//!   |\mathcal C|$ with $|\mathcal C| = D(d, \omega)$, the size of the $\ell_1$ ball that the
//!   challenges are drawn from ([`kafes_sampling::l1ball::count`]). This is the bound of Fenzi,
//!   Moghaddas and Nguyen (Cryptology ePrint Archive 2023/846, Section 7): $\ell (k - 1) / |S|$
//!   for an $\ell$-coordinate-wise $k$-special sound round. The paper's Lemma 4, which cites it,
//!   prints $|S_i|^{\ell_i}$ in the denominator,
//! - the message $(\alpha, \tau_0, \tau_1)$: $(2d - 1)/q^K$ for the ring switching (Lemma 9),
//!   $L/q^K$ for the zero check of the range sumcheck and $\lceil \log_2 n' \rceil / q^K$ for the
//!   one that batches the $n'$ rows of the linear relation (Schwartz-Zippel on their multilinear
//!   extensions),
//! - each round of the two sumchecks, which share its challenge: $(b + 1)/q^K + 2/q^K$, for the
//!   range polynomial of degree $|D| + 1 = b + 1$ and the linear one of degree 2,
//! - the batching of a polynomial over $\mathbb Z_q$ ([`crate::partials`]): $\kappa/q^K$ and $2/q^K$
//!   per round.
//!
//! [`check_schedule`] adds these over the iterations of the schedule (each with its own $r$, $L$
//! and $n'$) and the batching rounds, exactly, in integers. Each term is then at most
//! $2^{-\lambda}$ too, so [`check_choices`] asks of the field, as a quick necessary condition with
//! $L \le 64$ and $\lceil \log_2 n' \rceil \le 6$, that $(2d + 69) 2^\lambda \le q^K$ and
//! $(b + 3) 2^\lambda \le q^K$, and the split rule takes only folds with $2^r 2^\lambda \le
//! |\mathcal C|$ (the split rule, [`crate::params::best_layout`]). The difference of two challenges
//! must be invertible (Lemma 3): $\lVert \bar c \rVert_\infty \le 2\omega < \sqrt{q/2}$, that is
//! $8 \omega^2 < q$. Fiat-Shamir multiplies the knowledge error by the number of queries to the
//! random oracle (Fenzi, Moghaddas and Nguyen, Section 8), which the level does not count, as
//! kafes-greyhound's levels do not.
//!
//! **Masks** ([`crate::params::Hiding`]). With masks a level asks four things more:
//! - The commitments hide. The masking term $\mathbf A' \boldsymbol\varrho_i = \mathbf A_1'
//!   \boldsymbol\varrho_{i,1} + \boldsymbol\varrho_{i,2}$ is a Module-LWE sample of rank $\nu$,
//!   with $\mathbf A_1'$ uniform and secret and error of uniform coefficients in the $b$ digits of
//!   the scheme, so $\nu d$ must be at least the least dimension whose lattice attacks cost
//!   $2^\lambda$ ([`Security::mlwe_dimension`]). That dimension comes from a table that
//!   `tools/mlwe_bounds.py` writes (`mlwe_table`): the Lattice Estimator's primal, BDD and dual
//!   attacks and their hybrids, under the core-SVP model of the Module-SIS costs, with as many
//!   samples as the attacker wants, at $q = 2^k$ for the table's least bit length $k$ that
//!   holds $q$ (a larger modulus only makes the attacks cheaper for the same noise) and the
//!   table's largest base up to $b$ (a narrower secret only makes them cheaper). The table treats
//!   a module instance as an LWE instance of dimension $\nu d$, as is usual, and costs one
//!   instance. The $2^r$ masks of one commitment share $\mathbf A_1'$, and a proof of hiding that
//!   reduces them to one instance by a hybrid argument loses up to $r$ bits, which the table does
//!   not add.
//! - The statistical errors of the rejection sampling and of the norm bound are at most
//!   $2^{-\lambda}$: [`Hiding::lambda`](crate::params::Hiding::lambda) is at least $\lambda$.
//! - The masked fold restarts with new masks and new challenges until the rejection sampling
//!   accepts, up to [`Hiding::attempts`](crate::params::Hiding::attempts) times. A prover that
//!   cheats may use every attempt, so the fold counts $a \cdot 2^r / |\mathcal C|$ for $a$
//!   attempts, as kafes-greyhound counts its retries.
//! - The coin $x^*$ of the first step of a masked opening (`pcs`, "Hiding") is uniform in
//!   $\mathbb F_{q^K} \setminus \lbrace 0 \rbrace$, after $y_{\mathfrak m}$. For a wrong value
//!   $y$ the verifier's check is a non-zero polynomial of degree 1 in $x^*$, which holds with
//!   probability at most $1/(q^K - 1) \le 2/q^K$, and the knowledge error counts $2/q^K$.
//!
//! **What a level does not cover:** merged commitments, which have no proof of soundness, so a
//! scheme with a level refuses them, and a tail, which must be made at the same level
//! (`greyhound_tail::GreyhoundTail::for_opening` and `greyhound_tail::GreyhoundTail::derive` take
//! the level, and `greyhound_tail::GreyhoundTail::new` takes $\lambda$).

use crate::params::{HachiChoices, Hiding, IterParams, Layout, Schedule, height};
use crate::pcs::HachiPcs;
use crate::{Error, Result};
use core::ops::RangeInclusive;
use kafes_math::decompose::{num_digits, representable_range};
use kafes_math::par::loops::*;
use kafes_sampling::l1ball;
use num_bigint::BigUint;

// Generated by `tools/sis_costed.py`, laid out by the generator.
#[rustfmt::skip]
mod sis_costed;
// Generated by `tools/mlwe_bounds.py`, laid out by the generator.
#[rustfmt::skip]
mod mlwe_table;

use mlwe_table::{MLWE_BASES, MLWE_BITS, MLWE_DIM_100, MLWE_DIM_128};
use sis_costed::{SIS_COSTED, SIS_FRONTIER_100, SIS_FRONTIER_128};

/// The $\log_2$ of a cost that the Lattice Estimator gave, in hundredths of a bit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Bits {
    /// A finite cost.
    Finite(u32),
    /// An infinite cost, which the decision does not count (module documentation, "The costed
    /// instances").
    Infinite,
    /// A cost that the estimator could not give (an exception or not a number at some number of
    /// columns), which fails every level.
    Failed,
}

/// A Module-SIS instance in the infinity norm that the Lattice Estimator costed: an entry of the
/// costed list (module documentation, "The costed instances"), with its modulus, its rows and
/// columns over $\mathbb Z_q$, its bound, and its costs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Costed {
    /// The modulus $q$.
    pub(crate) q: u64,
    /// The rows over $\mathbb Z_q$.
    pub(crate) rows: usize,
    /// The bound on the infinity norm of a solution.
    pub(crate) bound: u64,
    /// The columns over $\mathbb Z_q$.
    pub(crate) width: usize,
    /// The least cost under the GSA over the number of columns, up to $\min(m, 16 N)$.
    pub(crate) gsa: Bits,
    /// The least cost under the LGSA over the number of columns, up to $m$.
    pub(crate) lgsa: Bits,
    /// With both costs infinite, the cost of Euclidean SIS at the bound $\beta \sqrt m$, the
    /// estimator's `SIS.lattice` with its default norm, or `None` where it was not needed.
    pub(crate) euclidean: Option<Bits>,
}

impl Costed {
    /// The cost that decides, in hundredths of a bit: the lower of the costs under the GSA and
    /// the LGSA, an infinite one not counted, and with both infinite the Euclidean cost. `None`
    /// if none is finite, 0 if one failed.
    pub(crate) fn cost(&self) -> Option<u32> {
        match (self.gsa, self.lgsa) {
            (Bits::Failed, _) | (_, Bits::Failed) => Some(0),
            (Bits::Finite(g), Bits::Finite(l)) => Some(g.min(l)),
            (Bits::Finite(c), Bits::Infinite) | (Bits::Infinite, Bits::Finite(c)) => Some(c),
            (Bits::Infinite, Bits::Infinite) => match self.euclidean {
                Some(Bits::Finite(c)) => Some(c),
                Some(Bits::Failed) => Some(0),
                Some(Bits::Infinite) | None => None,
            },
        }
    }

    /// Whether its cost is at least $2^\lambda$.
    pub(crate) fn meets(&self, lambda: u32) -> bool {
        self.cost().is_some_and(|c| c >= 100 * lambda)
    }

    /// Whether it covers the instance with `rows` rows, the modulus `q`, the bound `bound` and
    /// `width` columns: the same modulus, at most those rows, at least that bound and at least
    /// those columns (module documentation, "The costed instances").
    pub(crate) fn covers(&self, rows: usize, q: u64, bound: u128, width: usize) -> bool {
        self.q == q && self.rows <= rows && u128::from(self.bound) >= bound && self.width >= width
    }
}

/// Whether an instance of `list`, ordered by modulus and then by rows, meets $\lambda$ =
/// `lambda` and covers the instance with `rows` rows, the modulus `q`, the bound `bound` and
/// `width` columns ([`Costed::covers`]): the rule of [`Security::sis_secure`] over any list, for
/// the tests and the loop that builds the costed list.
#[cfg(test)]
pub(crate) fn covered(
    list: &[Costed],
    lambda: u32,
    rows: usize,
    q: u64,
    bound: u128,
    width: usize,
) -> bool {
    let from = list.partition_point(|p| p.q < q);
    list[from..]
        .iter()
        .take_while(|p| p.q == q && p.rows <= rows)
        .any(|p| p.meets(lambda) && p.covers(rows, q, bound, width))
}

/// The width at which [`HachiChoices::digit_heights`] takes the tallest height of $\mathbf B$
/// and $\mathbf D$ that the rules try: $2^{22}$ columns over $\mathbb Z_q$.
const WIDEST: usize = 1 << 22;

/// A security level: 128 bits ([`Security::bits128`], the default) or 100 bits
/// ([`Security::bits100`]). Module documentation for what a level asks.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Security {
    lambda: u32,
}

impl Security {
    /// 128 bits.
    pub const fn bits128() -> Self {
        Self { lambda: 128 }
    }

    /// 100 bits.
    pub const fn bits100() -> Self {
        Self { lambda: 100 }
    }

    /// $\lambda$.
    pub const fn lambda(&self) -> u32 {
        self.lambda
    }

    /// Whether the level admits Module-SIS in the infinity norm with `rows` rows of $\mathbb Z_q$
    /// ($n d$ for a matrix of height $n$ over a ring of degree $d$), the modulus `q`, the bound
    /// `bound` and `width` columns of $\mathbb Z_q$ ($w d$ for a matrix of width $w$): whether a
    /// costed instance of the same modulus with at most `rows` rows, a bound of at least `bound`
    /// and at least `width` columns costs at least $2^\lambda$ (module documentation, "The
    /// costed instances"). Every other instance is refused, but the bound 0, which admits no
    /// nonzero solution. The unit tests may put another rule in its place on their own thread.
    pub fn sis_secure(&self, rows: usize, q: u64, bound: u128, width: usize) -> bool {
        if bound == 0 {
            return true;
        }
        #[cfg(test)]
        if let Some(admitted) = tests::hook(self.lambda, rows, q, bound, width) {
            return admitted;
        }
        // The instances that no other one meeting the level covers decide as the whole list does:
        // what a covered instance covers, the one that covers it covers too.
        self.frontier()
            .iter()
            .map(|&i| &SIS_COSTED[usize::from(i)])
            .any(|p| p.meets(self.lambda) && p.covers(rows, q, bound, width))
    }

    /// The indices in the costed list of the instances that meet this level and that no other
    /// instance meeting it covers.
    fn frontier(&self) -> &'static [u16] {
        if self.lambda >= 128 {
            &SIS_FRONTIER_128
        } else {
            &SIS_FRONTIER_100
        }
    }

    /// Whether $a \cdot 2^r / |\mathcal C| \le 2^{-\lambda}$ for a fold of $2^r$ chunks with $a$
    /// = `attempts` (1 unless masked) and the $\ell_1$ ball of radius $\omega$ in degree $d$,
    /// given its size `ball` ($|\mathcal C|$).
    fn fold_secure(&self, ball: &BigUint, r: usize, attempts: u32) -> bool {
        *ball >= BigUint::from(attempts) << (self.lambda as usize + r)
    }

    /// The least Module-LWE dimension $\nu d$ of the masks at this level for the modulus `q` and
    /// digits of base `b`, a multiple of 64, or `None` if the table has none up to 8192 (module
    /// documentation, "Masks"): the entry of the table's least bit length that holds $q$ and of
    /// its largest base up to $b$.
    pub fn mlwe_dimension(&self, q: u64, b: u64) -> Option<usize> {
        let bits = u64::BITS - q.leading_zeros();
        let i = MLWE_BITS.iter().position(|&k| k >= bits)?;
        let j = MLWE_BASES.iter().rposition(|&base| base <= b)?;
        let table = if self.lambda >= 128 {
            &MLWE_DIM_128
        } else {
            &MLWE_DIM_100
        };
        match table[i][j] {
            0 => None,
            n => Some(usize::from(n)),
        }
    }
}

impl Default for Security {
    fn default() -> Self {
        Self::bits128()
    }
}

/// $2^e$, or `usize::MAX` when it does not fit.
fn pow2(e: usize) -> usize {
    u32::try_from(e)
        .ok()
        .and_then(|e| 1usize.checked_shl(e))
        .unwrap_or(usize::MAX)
}

/// A Module-SIS instance that a level checks (module documentation, "Module-SIS").
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct SisInstance {
    /// The matrix: `"A"`, `"B"` or `"D"`.
    pub(crate) matrix: &'static str,
    /// The rows over $\mathbb Z_q$: $n d$ for a matrix of height $n$.
    pub(crate) rows: usize,
    /// The bound on the infinity norm of a solution.
    pub(crate) bound: u128,
    /// The columns over $\mathbb Z_q$, `usize::MAX` for a width that does not fit a word (which
    /// no costed instance covers).
    pub(crate) width: usize,
}

impl SisInstance {
    /// Whether `level` admits it at the modulus `q` ([`Security::sis_secure`]).
    fn secure(&self, level: Security, q: u64) -> bool {
        level.sis_secure(self.rows, q, self.bound, self.width)
    }

    /// [`SisInstance::secure`], or the error that names the instance.
    fn check(&self, level: Security, q: u64) -> Result<()> {
        if self.secure(level, q) {
            return Ok(());
        }
        Err(Error::Parameter(format!(
            "Module-SIS of {} ({} rows, {} columns, bound {}, q = {q}) is covered by no costed \
             instance of {} bits (docs/parameters.md)",
            self.matrix, self.rows, self.width, self.bound, level.lambda
        )))
    }
}

/// The columns over $\mathbb Z_q$ of the instance of $\mathbf A$ for a witness of layout `layout`
/// with `delta` digits: the ring elements that a chunk commits, its $2^m$ message elements, extra
/// rows and masking row, times $\delta$ if decomposed (`Layout::width`, the width with which the
/// commitment expands $\mathbf A$), and at a masked level the $\nu + n_A$ columns of
/// $\mathbf A'$, all times $d$.
fn width_a(choices: &HachiChoices, layout: &Layout, delta: usize) -> usize {
    let chunk = pow2(layout.m)
        .saturating_add(layout.extra)
        .saturating_add(usize::from(layout.masked));
    let mut ring = if layout.decomposed {
        chunk.saturating_mul(delta)
    } else {
        chunk
    };
    if layout.masked
        && let Some(h) = choices.hiding
    {
        ring = ring.saturating_add(h.nu).saturating_add(h.n_a);
    }
    ring.saturating_mul(choices.d)
}

/// The columns over $\mathbb Z_q$ of $\mathbf B$, which commits $\hat{\mathbf t}$, the
/// `delta` digits of the $2^r$ inner commitments of height `n_a`: $2^r n_A \delta d$.
fn width_b(choices: &HachiChoices, layout: &Layout, n_a: usize, delta: usize) -> usize {
    pow2(layout.r)
        .saturating_mul(n_a)
        .saturating_mul(delta)
        .saturating_mul(choices.d)
}

/// The columns over $\mathbb Z_q$ of $\mathbf D$ in a fold over `layout` with matrices of height
/// `n_a` and `delta` digits, which commits $\hat{\mathbf w}$ (and at a masked level $\hat w_0$
/// and $\hat{\mathbf t}_0$): $2^r \delta$ ring elements, $\delta (2^r + 1 + n_A)$ at a masked
/// level ([`IterParams::d_cols`]), times $d$.
fn width_d(choices: &HachiChoices, layout: &Layout, n_a: usize, delta: usize) -> usize {
    let chunks = pow2(layout.r);
    let ring = if layout.masked {
        chunks.saturating_add(1).saturating_add(n_a)
    } else {
        chunks
    };
    ring.saturating_mul(delta).saturating_mul(choices.d)
}

/// The instances of a fold over the split `layout` with matrices of height `n_a`, whose
/// $\hat{\mathbf z}$ has `tau` digits and whose message has `delta` digits per element:
/// $\mathbf A$ with the bound $8 \omega Z$, and $\mathbf B$ and $\mathbf D$ with $b - 1$, each
/// with its width. An iteration checks them ([`check_iteration`]), and so does the split rule
/// before it ([`split_keeps_level`]): the widths of all three depend on the split.
fn fold_instances(
    choices: &HachiChoices,
    layout: &Layout,
    n_a: usize,
    tau: usize,
    delta: usize,
) -> [SisInstance; 3] {
    let digits = u128::from(choices.b - 1);
    [
        SisInstance {
            matrix: "A",
            rows: n_a * choices.d,
            bound: bound_a(choices, tau),
            width: width_a(choices, layout, delta),
        },
        SisInstance {
            matrix: "B",
            rows: choices.n_b * choices.d,
            bound: digits,
            width: width_b(choices, layout, n_a, delta),
        },
        SisInstance {
            matrix: "D",
            rows: choices.n_d * choices.d,
            bound: digits,
            width: width_d(choices, layout, n_a, delta),
        },
    ]
}

/// The instances of an iteration ([`fold_instances`] of its layout, height, $\tau$ and
/// $\delta$), which [`check_iteration`] checks.
pub(crate) fn iteration_instances(choices: &HachiChoices, it: &IterParams) -> [SisInstance; 3] {
    fold_instances(choices, &it.layout, it.n_a, it.tau, it.delta)
}

/// The instances of the commitment of a witness of layout `layout` with `delta` digits, sent in
/// the clear: $\mathbf A$ with the bound $2 \beta_s$ and $\mathbf B$ with $b - 1$
/// ([`check_commitment`]).
///
/// # Errors
/// [`Error::Parameter`] for a masked layout without [`Hiding`].
pub(crate) fn commitment_instances(
    choices: &HachiChoices,
    layout: &Layout,
    delta: usize,
) -> Result<[SisInstance; 2]> {
    let n_a = height(choices, layout)?;
    Ok([
        SisInstance {
            matrix: "A",
            rows: n_a * choices.d,
            bound: 2 * u128::from(layout.beta_s),
            width: width_a(choices, layout, delta),
        },
        SisInstance {
            matrix: "B",
            rows: choices.n_b * choices.d,
            bound: u128::from(choices.b - 1),
            width: width_b(choices, layout, n_a, delta),
        },
    ])
}

/// The largest absolute value of $\tau$ balanced digits of base $b$: $Z$ in the bound $8\omega Z$
/// on $\mathbf A$.
fn digits_max(b: u64, tau: usize) -> u128 {
    let (lo, hi) = representable_range(b, tau);
    lo.unsigned_abs().max(hi.unsigned_abs())
}

/// The checks of the choices at their level, if they have one: invertible differences of
/// challenges ($8\omega^2 < q$), the field's per-round bounds $(2d + 69) 2^\lambda \le q^K$ and
/// $(b + 3) 2^\lambda \le q^K$, and with masks their Module-LWE rank and statistical $\lambda$
/// (module documentation).
///
/// # Errors
/// [`Error::Parameter`] naming the condition that fails.
pub fn check_choices(choices: &HachiChoices, q: u64, k: usize) -> Result<()> {
    let Some(level) = choices.security else {
        return Ok(());
    };
    let lambda = level.lambda;
    if let Some(hiding) = choices.hiding {
        if hiding.lambda < lambda {
            return Err(Error::Parameter(format!(
                "the masks' statistical lambda = {} is below the level's {lambda} bits",
                hiding.lambda
            )));
        }
        let Some(need) = level.mlwe_dimension(q, choices.b) else {
            return Err(Error::Parameter(format!(
                "no Module-LWE dimension up to 8192 hides the masks at {lambda} bits for this q \
                 and b = {}",
                choices.b
            )));
        };
        let have = hiding.nu.saturating_mul(choices.d);
        if have < need {
            return Err(Error::Parameter(format!(
                "the masks' Module-LWE dimension nu d = {have} is below the {need} of {lambda} bits"
            )));
        }
    }
    let omega = u128::from(choices.omega);
    if 8 * omega * omega >= u128::from(q) {
        return Err(Error::Parameter(format!(
            "omega = {} gives differences of challenges that need not be invertible (8 omega^2 >= q)",
            choices.omega
        )));
    }
    let field = BigUint::from(q).pow(k as u32);
    let alpha = BigUint::from(2 * choices.d + 69) << (lambda as usize);
    let rounds = BigUint::from(choices.b + 3) << (lambda as usize);
    if alpha > field || rounds > field {
        return Err(Error::Parameter(format!(
            "F_(q^{k}) is too small for {lambda} bits: a round of the ring switching or of the \
             sumchecks has a knowledge error above 2^-{lambda}; a larger K or q is needed"
        )));
    }
    Ok(())
}

/// $|\mathcal C|$, the size of the challenge set of the choices, if they have a level.
pub(crate) fn ball(choices: &HachiChoices) -> Option<BigUint> {
    choices
        .security
        .map(|_| l1ball::count(choices.d, choices.omega))
}

/// The bound $8\omega Z$ on $\mathbf A$ for $\tau$ digits of $\hat{\mathbf z}$.
fn bound_a(choices: &HachiChoices, tau: usize) -> u128 {
    8 * u128::from(choices.omega) * digits_max(choices.b, tau)
}

/// Whether a fold over the split `layout`, whose $\hat{\mathbf z}$ has `tau` digits and whose
/// message has `delta` digits per element, keeps to the level of the choices: the fold's
/// knowledge error with the challenge set of size `ball` ([`ball`]) and Module-SIS of
/// $\mathbf A$, $\mathbf B$ and $\mathbf D$ at their widths ([`fold_instances`]), the conditions
/// of [`check_iteration`] on an iteration over it. True for choices without a level. The split
/// rule ([`crate::params::best_layout`]) considers only these splits. The widths of $\mathbf B$
/// and $\mathbf D$ grow with $2^r$, so a split that left them out could pass here and then fail
/// its iteration, or the commitment of a final witness of that layout, whose $\mathbf B$ is the
/// same instance and whose $\mathbf A$ has a lower bound.
pub(crate) fn split_keeps_level(
    choices: &HachiChoices,
    q: u64,
    layout: &Layout,
    tau: usize,
    delta: usize,
    ball: Option<&BigUint>,
) -> bool {
    let (Some(level), Some(ball)) = (choices.security, ball) else {
        return true;
    };
    let Ok(n_a) = height(choices, layout) else {
        return false;
    };
    level.fold_secure(ball, layout.r, attempts(choices, layout))
        && fold_instances(choices, layout, n_a, tau, delta)
            .iter()
            .all(|instance| instance.secure(level, q))
}

/// The checks of an iteration at the level of the choices, if they have one: Module-SIS of
/// $\mathbf A$, $\mathbf B$ and $\mathbf D$, each at its width, and the fold's knowledge error
/// (module documentation).
///
/// # Errors
/// [`Error::Parameter`] naming the condition that fails.
pub fn check_iteration(choices: &HachiChoices, q: u64, it: &IterParams) -> Result<()> {
    let Some(level) = choices.security else {
        return Ok(());
    };
    let ball = l1ball::count(choices.d, choices.omega);
    let attempts = attempts(choices, &it.layout);
    if !level.fold_secure(&ball, it.layout.r, attempts) {
        return Err(Error::Parameter(format!(
            "the fold of 2^{} chunks ({attempts} attempts) has a knowledge error above 2^-{} with \
             omega = {}",
            it.layout.r, level.lambda, choices.omega
        )));
    }
    for instance in iteration_instances(choices, it) {
        instance.check(level, q)?;
    }
    Ok(())
}

/// The check of the commitment of a witness of layout `layout` sent in the clear, at the level of
/// the choices, if they have one: Module-SIS of $\mathbf A$ with the bound $2\beta_s$ and of
/// $\mathbf B$ with $b - 1$, each at its width, with the digits $\delta$ of $q$ in base $b$. The
/// verifier recomputes this commitment from the witness, so it must bind: the input's commitment
/// for an opening without iterations, and otherwise the commitment $\mathbf u'$ of the last
/// iteration's next witness.
///
/// # Errors
/// [`Error::Parameter`] naming the condition that fails, or for a masked layout without masks
/// in the choices, and [`Error::Math`] for a base or a modulus below 2.
pub fn check_commitment(choices: &HachiChoices, q: u64, layout: &Layout) -> Result<()> {
    let Some(level) = choices.security else {
        return Ok(());
    };
    let delta = num_digits(q, choices.b)?;
    for instance in commitment_instances(choices, layout, delta)? {
        instance.check(level, q)?;
    }
    Ok(())
}

/// The attempts of a fold on `layout`: [`Hiding::attempts`](crate::params::Hiding::attempts) if
/// it is masked, else 1.
fn attempts(choices: &HachiChoices, layout: &Layout) -> u32 {
    match choices.hiding {
        Some(hiding) if layout.masked => hiding.attempts(),
        _ => 1,
    }
}

/// The terms of the knowledge error of an opening on `schedule` with `batching` rounds of the
/// input's batching sumcheck (module documentation, "Knowledge error" and "Masks"): the sum of
/// $a_i 2^{r_i}$ over the folds, with $a_i$ attempts, to be divided by $|\mathcal C|$, and the sum
/// of the other terms, to be divided by $q^K$.
fn error_terms(
    choices: &HachiChoices,
    k: usize,
    schedule: &Schedule,
    batching: usize,
) -> (BigUint, BigUint) {
    let mut folds = BigUint::ZERO;
    let kappa = u64::from(k.trailing_zeros());
    let mut field = BigUint::from(kappa + 2 * batching as u64);
    // The coin x* of a masked opening's first step, 1/(q^K - 1) <= 2/q^K.
    if schedule
        .iterations
        .first()
        .is_some_and(|it| it.layout.masked)
    {
        field += 2u8;
    }
    for it in &schedule.iterations {
        folds += BigUint::from(attempts(choices, &it.layout)) << it.layout.r;
        let l = it.table_vars as u64;
        let log_rows = u64::from(it.rows.next_power_of_two().trailing_zeros());
        field += 2 * choices.d as u64 - 1 + l + log_rows + l * (choices.b + 3);
    }
    (folds, field)
}

/// $\log_2$ of the knowledge error of an opening on `schedule` over $\mathbb F_{q^K}$, $K = $ `k`,
/// with `batching` rounds of the input's batching sumcheck ($\ell - \kappa$ for a multilinear
/// polynomial over $\mathbb Z_q$, otherwise 0): the sum over its rounds of the terms of the module
/// documentation, "Knowledge error". It does not count the queries to the random oracle.
pub fn knowledge_error_bits(
    choices: &HachiChoices,
    q: u64,
    k: usize,
    schedule: &Schedule,
    batching: usize,
) -> f64 {
    let ball = l1ball::count(choices.d, choices.omega);
    let field = BigUint::from(q).pow(k as u32);
    let (folds, others) = error_terms(choices, k, schedule, batching);
    // log2(folds / |C| + others / q^K), from the bit lengths and the leading bits.
    let numerator = folds * &field + others * &ball;
    let denominator = ball * field;
    log2_big(&numerator) - log2_big(&denominator)
}

/// $\log_2 x$ for $x > 0$, to about 2^-50 relative precision.
fn log2_big(x: &BigUint) -> f64 {
    let bits = x.bits();
    let shift = bits.saturating_sub(64);
    let top = (x >> shift).to_u64_digits().first().copied().unwrap_or(0);
    (top as f64).log2() + shift as f64
}

/// The check of an opening on `schedule` at the level of the choices, if they have one: its
/// knowledge error ([`knowledge_error_bits`]), the sum over all its rounds, is at most
/// $2^{-\lambda}$. `batching` is as there.
///
/// # Errors
/// [`Error::Parameter`] if the sum exceeds $2^{-\lambda}$.
pub fn check_schedule(
    choices: &HachiChoices,
    q: u64,
    k: usize,
    schedule: &Schedule,
    batching: usize,
) -> Result<()> {
    let Some(level) = choices.security else {
        return Ok(());
    };
    let ball = l1ball::count(choices.d, choices.omega);
    let field = BigUint::from(q).pow(k as u32);
    let (folds, others) = error_terms(choices, k, schedule, batching);
    // 2^lambda (folds / |C| + others / q^K) <= 1, in integers.
    let lhs = (folds * &field + others * &ball) << (level.lambda as usize);
    if lhs > ball * field {
        return Err(Error::Parameter(format!(
            "an opening with {} iterations has a knowledge error above 2^-{}",
            schedule.iterations.len(),
            level.lambda
        )));
    }
    Ok(())
}

/// What [`HachiChoices::derive`] makes the proof of the smallest for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Shape {
    /// Openings of multilinear polynomials over $\mathbb F_{q^K}$ in this many variables.
    MultilinearExt(usize),
    /// Openings of multilinear polynomials over $\mathbb Z_q$ in this many variables.
    Multilinear(usize),
    /// Inner-product openings of vectors of this many elements.
    Vector(usize),
}

/// The ring degrees the rule tries.
const DEGREES: [usize; 6] = [64, 128, 256, 512, 1024, 2048];
/// The bases the rule tries.
const BASES: [u64; 4] = [4, 8, 16, 32];
/// The largest matrix height the rule tries.
const MAX_HEIGHT: usize = 6;
/// How far above the smallest $\omega$ with $|\mathcal C| \ge 2^\lambda$ the rule looks.
const OMEGA_SPAN: u64 = 24;
/// A challenge set of $2^{\lambda + 64}$ elements admits every fold the schedules can have, so the
/// rule does not look at larger $\omega$, which only raise the fold's bound.
const OMEGA_ENOUGH: usize = 64;
/// The values of $\phi$ that [`HachiChoices::derive_hiding`] tries.
const PHIS: [u32; 3] = [8, 16, 32];

impl HachiChoices {
    /// The choices with the smallest proof for `shape` over $\mathbb F_{q^K}$ at the level
    /// `security`, the commitment's size breaking ties, among the ring degrees 64 to 2048, the
    /// bases 4, 8, 16 and 32, heights of $\mathbf A$ up to 6, the heights of $\mathbf B$ and
    /// $\mathbf D$ from the least that the level admits at one column to the least it admits at
    /// $2^{22}$ columns (`digit_heights`), and the challenge radii from the smallest with
    /// $|\mathcal C| \ge 2^\lambda$ (up to 24 more, and none beyond $|\mathcal C| \ge
    /// 2^{\lambda + 64}$), with at most 16 iterations and the seed 0. Every height of $\mathbf A$
    /// counts: a taller $\mathbf A$ makes the first iteration's witness larger, but its Module-SIS
    /// allows the later iterations to fold more chunks, and so to shrink the witness faster. The
    /// proofs of other shapes use the same choices: their schedules keep to the level, and one
    /// that cannot fails with [`Error::Parameter`].
    ///
    /// A level admits only the costed Module-SIS instances (module documentation, "The costed
    /// instances"), which cover the choices of the parameter sets of `docs/parameters.md`. For
    /// other inputs the rule finds choices only where costed instances cover a whole schedule.
    ///
    /// # Errors
    /// [`Error::Parameter`] if no choices reach the level, for example when $q^K$ is too small
    /// or no costed instances cover the schedules (module documentation), with a message that
    /// points to `docs/parameters.md`.
    pub fn derive<const K: usize>(q: u64, shape: Shape, security: Security) -> Result<Self> {
        let candidates = Self::candidates::<K>(q, security);
        // In parallel, in the candidates' order, then taken in that order: the result is the
        // sequential rule's.
        let sizes: Vec<Result<(usize, usize)>> = candidates
            .par_iter()
            .map(|c| Self::proof_size::<K>(q, shape, c))
            .collect();
        Self::least::<K>(candidates.into_iter().zip(sizes), security)
    }

    /// The choices of the smallest proof with these sizes (proof words, commitment words), the
    /// commitment and then the smaller ring degree breaking ties, and the earlier candidate after
    /// them, or [`HachiChoices::unreachable`] with the last error if none has a size.
    pub(crate) fn least<const K: usize>(
        sized: impl IntoIterator<Item = (Self, Result<(usize, usize)>)>,
        security: Security,
    ) -> Result<Self> {
        let mut best: Option<((usize, usize, usize), HachiChoices)> = None;
        let mut last_error = None;
        for (choices, size) in sized {
            match size {
                Ok(size) => {
                    let key = (size.0, size.1, choices.d);
                    if best.as_ref().is_none_or(|(k, _)| key < *k) {
                        best = Some((key, choices));
                    }
                }
                Err(e) => last_error = Some(e),
            }
        }
        best.map(|(_, c)| c)
            .ok_or_else(|| Self::unreachable::<K>(security, last_error))
    }

    /// The choices with masks ([`HachiChoices::hiding`]) of the smallest proof for `shape` over
    /// $\mathbb F_{q^K}$ at the level `security`: the candidates of [`HachiChoices::derive`], each
    /// with the least Module-LWE rank $\nu$ that the level allows for its $d$ and $b$
    /// ([`Security::mlwe_dimension`]), the level's $\lambda$ for the masks, and the masked
    /// height $n_A$ up to 6 and $\phi \in \lbrace 8, 16, 32 \rbrace$ of the smallest proof. A
    /// larger $\phi$ makes the masks wider and the expected attempts fewer: about $e^{14/\phi}$
    /// at 100 and 128 bits. Masks widen the first iteration's fold, whose Module-SIS of
    /// $\mathbf A$ must hold at the wider bound, so they need a larger modulus: at $2^{32} - 99$
    /// this finds choices only at 100 bits for small polynomials, and from 48 bits at both levels
    /// (`docs/parameters.md`).
    ///
    /// # Errors
    /// [`Error::Parameter`] for polynomials over $\mathbb Z_q$, which masks cannot hide (`pcs`,
    /// "Hiding"), and if no choices reach the level.
    pub fn derive_hiding<const K: usize>(q: u64, shape: Shape, security: Security) -> Result<Self> {
        if matches!(shape, Shape::Multilinear(_)) {
            return Err(Error::Parameter(
                "masks cannot hide openings of polynomials over Z_q (pcs, Hiding)".into(),
            ));
        }
        let mut candidates = Vec::new();
        for c in Self::candidates::<K>(q, security) {
            let Some(need) = security.mlwe_dimension(q, c.b) else {
                continue;
            };
            let nu = need.div_ceil(c.d);
            for n_a in 1..=MAX_HEIGHT {
                for phi in PHIS {
                    candidates.push(HachiChoices {
                        hiding: Some(Hiding {
                            nu,
                            n_a,
                            lambda: security.lambda,
                            phi,
                        }),
                        ..c.clone()
                    });
                }
            }
        }
        let sizes: Vec<Result<(usize, usize)>> = candidates
            .par_iter()
            .map(|c| Self::proof_size::<K>(q, shape, c))
            .collect();
        Self::least::<K>(candidates.into_iter().zip(sizes), security)
    }

    /// The error of a rule that finds no choices at the level, with the error of the last
    /// candidate if there is one. A level admits only the costed Module-SIS instances, which
    /// cover the parameter sets of `docs/parameters.md` (module documentation, "The costed
    /// instances").
    pub(crate) fn unreachable<const K: usize>(security: Security, last: Option<Error>) -> Error {
        let mut message = format!(
            "no choices reach {} bits over F_(q^{K}): a level admits the costed Module-SIS \
             instances only, which cover the parameter sets of docs/parameters.md",
            security.lambda
        );
        if let Some(e) = last {
            message.push_str(&format!(" (the last candidate: {e})"));
        }
        Error::Parameter(message)
    }

    /// The candidates of the rules at the level `security`, in the order of [`HachiChoices::derive`]:
    /// for each ring degree, base, height of $\mathbf B$ and $\mathbf D$ that the level may allow
    /// ([`HachiChoices::digit_heights`]), challenge radius and height of $\mathbf A$.
    pub(crate) fn candidates<const K: usize>(q: u64, security: Security) -> Vec<Self> {
        let mut out = Vec::new();
        for d in DEGREES.into_iter().filter(|d| d % (2 * K) == 0) {
            for b in BASES {
                let Some(heights) = Self::digit_heights(security, q, d, b) else {
                    continue;
                };
                let lambda = security.lambda as usize;
                let mut low = 1;
                while l1ball::count(d, low) < BigUint::from(1u8) << lambda {
                    low += 1;
                }
                let mut high = low;
                while high < low + OMEGA_SPAN
                    && l1ball::count(d, high) < BigUint::from(1u8) << (lambda + OMEGA_ENOUGH)
                {
                    high += 1;
                }
                for n_bd in heights {
                    for omega in low..=high {
                        for n_a in 1..=MAX_HEIGHT {
                            out.push(HachiChoices {
                                d,
                                b,
                                omega,
                                n_a,
                                n_b: n_bd,
                                n_d: n_bd,
                                max_iterations: 16,
                                fixed_iterations: None,
                                seed: [0u8; 32],
                                hiding: None,
                                security: Some(security),
                            });
                        }
                    }
                }
            }
        }
        out
    }

    /// The heights of $\mathbf B$ and $\mathbf D$, one for both, that the rules try for the ring
    /// degree $d$ and the base $b$: from the least whose Module-SIS with the bound $b - 1$ the
    /// level admits at one column to the least that it admits at [`WIDEST`] columns, or
    /// [`MAX_HEIGHT`] if none is, and `None` if the level admits no height up to [`MAX_HEIGHT`] at
    /// one column. The widths of $\mathbf B$ and $\mathbf D$ come with the schedule, so the checks
    /// of its iterations and of its final commitment refuse a height too low for them, and the
    /// rules compare the proofs of the heights that pass.
    fn digit_heights(
        security: Security,
        q: u64,
        d: usize,
        b: u64,
    ) -> Option<RangeInclusive<usize>> {
        let bound = u128::from(b - 1);
        let secure = |n: usize, width: usize| security.sis_secure(n * d, q, bound, width);
        let widest = |n: usize| {
            // The loop that builds the costed list tells these queries apart (`oracle`).
            #[cfg(test)]
            let _widest = tests::Widest::mark();
            secure(n, WIDEST)
        };
        let least = (1..=MAX_HEIGHT).find(|&n| secure(n, 1))?;
        let most = (least..=MAX_HEIGHT)
            .find(|&n| widest(n))
            .unwrap_or(MAX_HEIGHT);
        Some(least..=most)
    }

    /// The words of a proof and of a commitment of `shape` with these choices.
    fn proof_size<const K: usize>(q: u64, shape: Shape, choices: &Self) -> Result<(usize, usize)> {
        let pcs = HachiPcs::<K>::new(q, choices.clone())?;
        let proof = match shape {
            Shape::MultilinearExt(vars) => pcs.multilinear_ext_proof_words(vars)?,
            Shape::Multilinear(vars) => pcs.multilinear_proof_words(vars)?,
            Shape::Vector(len) => pcs.vector_proof_words(len)?,
        };
        Ok((proof, pcs.commitment_words()))
    }
}

#[cfg(test)]
mod tests;

// The loop runs the rule with the tail too.
#[cfg(all(test, feature = "greyhound"))]
mod oracle;
