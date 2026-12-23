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
//! The cost of each instance is the Lattice Estimator's (Albrecht, Player and Scott, Journal of
//! Mathematical Cryptology 9(3), 2015, and its later versions), read from a table that
//! `tools/sis_bounds.py` writes (`sis_table`): for $N$ rows and $q = 2^{k-1}$, the largest bound
//! whose lattice attack costs at least $2^\lambda$ under the core-SVP model ($2^{0.292\beta}$
//! for the block size $\beta$, the model of kafes-greyhound's levels), with the number of columns
//! the attack uses chosen to minimise its cost. A lookup takes the largest tabulated $N$ up to the
//! instance's, which can only lower the bound, and interpolates in $\log_2 q$ between two entries,
//! less one sixteenth of a bit (`Security::sis_secure`).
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
//!   attacks and their hybrids, under the core-SVP model of the Module-SIS table, with as many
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
use kafes_math::decompose::representable_range;
use kafes_math::par::prelude::*;
use kafes_sampling::l1ball;
use num_bigint::BigUint;

// Generated by `tools/sis_bounds.py`, laid out by the generator.
#[rustfmt::skip]
mod sis_table;
// Generated by `tools/mlwe_bounds.py`, laid out by the generator.
#[rustfmt::skip]
mod mlwe_table;

use mlwe_table::{MLWE_BASES, MLWE_BITS, MLWE_DIM_100, MLWE_DIM_128};
use sis_table::{SIS_BITS, SIS_BOUND_100, SIS_BOUND_128, SIS_ROWS};

/// The sixteenths of a bit in which the table states its bounds.
const TABLE_STEP: u32 = 16;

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

    fn sis_bounds(&self) -> &'static [[i16; SIS_BITS.len()]; SIS_ROWS.len()] {
        if self.lambda >= 128 {
            &SIS_BOUND_128
        } else {
            &SIS_BOUND_100
        }
    }

    /// Whether Module-SIS in the infinity norm with `rows` rows of $\mathbb Z_q$ ($n d$ for a
    /// matrix of height $n$ over a ring of degree $d$), the modulus `q` and the bound `bound`
    /// costs at least $2^\lambda$ by the table (module documentation, "Module-SIS").
    pub fn sis_secure(&self, rows: usize, q: u64, bound: u128) -> bool {
        if bound == 0 {
            return true;
        }
        let Some(t) = self.sis_bound(rows, q) else {
            return false;
        };
        // bound <= 2^(t/16), exactly: bound^16 <= 2^t.
        BigUint::from(bound).pow(TABLE_STEP) <= BigUint::from(1u8) << t
    }

    /// The largest $t$ such that the bounds up to $2^{t/16}$ are secure for `rows` rows and the
    /// modulus `q`, or `None`. The row is the largest tabulated $N$ up to `rows`. Entry $k$ of a
    /// row holds at $\log_2 q = k - 1$, and between two entries the bound is interpolated
    /// linearly in $\log_2 q$, less one sixteenth: the bound grows like the square root of
    /// $\log q$ (as $2\sqrt{N \log q \log \delta}$ in the estimate of Micciancio and Regev), so
    /// the chord between two entries lies below it, and the sixteenth covers the rounding of the
    /// entries. Above the last entry the last one holds.
    fn sis_bound(&self, rows: usize, q: u64) -> Option<u32> {
        let i = SIS_ROWS.iter().rposition(|&n| n <= rows)?;
        let x = (q as f64).log2();
        let j = SIS_BITS.iter().rposition(|&k| f64::from(k - 1) <= x)?;
        let row = &self.sis_bounds()[i];
        let lo = row[j];
        if lo < 0 {
            return None;
        }
        let t = match row.get(j + 1) {
            Some(&hi) if hi >= lo => {
                let frac = x - f64::from(SIS_BITS[j] - 1);
                (f64::from(lo) + frac * f64::from(hi - lo)).floor() as i64 - 1
            }
            _ => i64::from(lo),
        };
        u32::try_from(t).ok()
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

/// Whether a fold over the split `layout`, whose $\hat{\mathbf z}$ has `tau` digits, keeps to the
/// level of the choices: the fold's knowledge error with the challenge set of size `ball`
/// ([`ball`]) and Module-SIS of $\mathbf A$. True for choices without a level. The split rule
/// ([`crate::params::best_layout`]) considers only these splits.
pub(crate) fn split_keeps_level(
    choices: &HachiChoices,
    q: u64,
    layout: &Layout,
    tau: usize,
    ball: Option<&BigUint>,
) -> bool {
    let (Some(level), Some(ball)) = (choices.security, ball) else {
        return true;
    };
    let Ok(n_a) = height(choices, layout) else {
        return false;
    };
    level.fold_secure(ball, layout.r, attempts(choices, layout))
        && level.sis_secure(n_a * choices.d, q, bound_a(choices, tau))
}

/// The checks of an iteration at the level of the choices, if they have one: Module-SIS of
/// $\mathbf A$, $\mathbf B$ and $\mathbf D$, and the fold's knowledge error (module
/// documentation).
///
/// # Errors
/// [`Error::Parameter`] naming the condition that fails.
pub fn check_iteration(choices: &HachiChoices, q: u64, it: &IterParams) -> Result<()> {
    let Some(level) = choices.security else {
        return Ok(());
    };
    let d = choices.d;
    let ball = l1ball::count(d, choices.omega);
    let attempts = attempts(choices, &it.layout);
    if !level.fold_secure(&ball, it.layout.r, attempts) {
        return Err(Error::Parameter(format!(
            "the fold of 2^{} chunks ({attempts} attempts) has a knowledge error above 2^-{} with \
             omega = {}",
            it.layout.r, level.lambda, choices.omega
        )));
    }
    let digits = u128::from(choices.b - 1);
    for (name, rows, bound) in [
        ("A", it.n_a * d, bound_a(choices, it.tau)),
        ("B", choices.n_b * d, digits),
        ("D", choices.n_d * d, digits),
    ] {
        if !level.sis_secure(rows, q, bound) {
            return Err(Error::Parameter(format!(
                "Module-SIS of {name} ({rows} rows, bound {bound}) is below {} bits",
                level.lambda
            )));
        }
    }
    Ok(())
}

/// The check of the commitment of a witness of layout `layout` sent in the clear, at the level of
/// the choices, if they have one: Module-SIS of $\mathbf A$ with the bound $2\beta_s$ and of
/// $\mathbf B$ with $b - 1$. The verifier recomputes this commitment from the witness, so it
/// must bind: the input's commitment for an opening without iterations, and otherwise the
/// commitment $\mathbf u'$ of the last iteration's next witness.
///
/// # Errors
/// [`Error::Parameter`] naming the condition that fails.
pub fn check_commitment(choices: &HachiChoices, q: u64, layout: &Layout) -> Result<()> {
    let Some(level) = choices.security else {
        return Ok(());
    };
    let d = choices.d;
    for (name, rows, bound) in [
        ("A", choices.n_a * d, 2 * u128::from(layout.beta_s)),
        ("B", choices.n_b * d, u128::from(choices.b - 1)),
    ] {
        if !level.sis_secure(rows, q, bound) {
            return Err(Error::Parameter(format!(
                "Module-SIS of {name} ({rows} rows, bound {bound}) is below {} bits",
                level.lambda
            )));
        }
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
    /// bases 4, 8, 16 and 32, heights of $\mathbf A$ up to 6, the least heights of $\mathbf B$
    /// and $\mathbf D$ that the level allows, and the challenge radii from the smallest with
    /// $|\mathcal C| \ge 2^\lambda$ (up to 24 more, and none beyond $|\mathcal C| \ge
    /// 2^{\lambda + 64}$), with at most 16 iterations and the seed 0. Every height of $\mathbf A$
    /// counts: a taller $\mathbf A$ makes the first iteration's witness larger, but its Module-SIS
    /// allows the later iterations to fold more chunks, and so to shrink the witness faster. The
    /// proofs of other shapes use the same choices: their schedules keep to the level, and one
    /// that cannot fails with [`Error::Parameter`].
    ///
    /// # Errors
    /// [`Error::Parameter`] if no choices reach the level, for example when $q^K$ is too small
    /// (module documentation).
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
    /// them, or the last error if none has a size.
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
            .ok_or_else(|| last_error.unwrap_or_else(|| Self::unreachable::<K>(security)))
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

    /// The error of a rule that finds no choices at the level.
    pub(crate) fn unreachable<const K: usize>(security: Security) -> Error {
        Error::Parameter(format!(
            "no choices reach {} bits over F_(q^{K})",
            security.lambda
        ))
    }

    /// The candidates of the rules at the level `security`, in the order of [`HachiChoices::derive`]:
    /// for each ring degree, base, challenge radius and height of $\mathbf A$, the least heights of
    /// $\mathbf B$ and $\mathbf D$ that the level allows.
    pub(crate) fn candidates<const K: usize>(q: u64, security: Security) -> Vec<Self> {
        let mut out = Vec::new();
        for d in DEGREES.into_iter().filter(|d| d % (2 * K) == 0) {
            for b in BASES {
                let Some((n_b, n_d)) = Self::digit_heights(security, q, d, b) else {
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
                for omega in low..=high {
                    for n_a in 1..=MAX_HEIGHT {
                        out.push(HachiChoices {
                            d,
                            b,
                            omega,
                            n_a,
                            n_b,
                            n_d,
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
        out
    }

    /// The least heights of $\mathbf B$ and $\mathbf D$ whose Module-SIS with the bound $b - 1$
    /// reaches the level, if any up to [`MAX_HEIGHT`].
    fn digit_heights(security: Security, q: u64, d: usize, b: u64) -> Option<(usize, usize)> {
        let n = (1..=MAX_HEIGHT).find(|n| security.sis_secure(n * d, q, u128::from(b - 1)))?;
        Some((n, n))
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
