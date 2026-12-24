//! Security levels ([`Security`]) and the parameter sets at them ([`Schedule::preset`]).
//!
//! **What a level asks.** A level of $\lambda$ bits asks of a schedule the paper's security
//! conditions (S1) to (S3) of its Definition 9.2, with kafes' cost model for (S1):
//!
//! - **Module-SIS** (S1). Every Module-SIS instance in the infinity norm that the schedule's
//!   binding rests on (the paper's inventory $I(sch)$, Section 10.3 and Table 3) costs at least
//!   $2^\lambda$. With one claim and no setup offloading every source-comparison class holds one
//!   occurrence, so the bounds of Eqs. (166) and (167) are their diagonal cases. Scalarized, an
//!   $n \times m$ matrix over $\mathcal R_{q,d}$ is an $n d \times m d$ matrix over $\mathbb Z_q$,
//!   and the instances of fold $h$ and of the terminal are:
//!   - $\mathbf A$ of the commitment that fold $h$ opens, $n_A d_A$ rows and $m_A d_A$ columns, at
//!     the bound $\eta_A = 2 \bar\kappa_1 \Delta^{cert}_f$ of Eq. (50) with $\bar\kappa_1 = 2
//!     \omega$ for challenges of $\ell_1$ norm $\omega$ (the text after Corollary 10.35) and the
//!     certified difference envelope $\Delta^{cert}_f = (b^\star - 1)(b_z^{\delta_f} - 1)/(b_z -
//!     1)$ of Eq. (78): $\eta_A = 4 \omega (b^\star - 1)(b_z^{\delta_f} - 1)/(b_z - 1)$. Under
//!     packing the challenge is the subring's, embedded by $\iota$, which keeps its coefficients
//!     (Lemma 4.2), so $\omega$ is the subring family's.
//!   - $\mathbf B$, $n_B d_B$ rows and the $m_B d_B$ columns of one slice (Table 3), at $b^\star -
//!     1$ (Eq. (49)): the digits of the inner images that it binds are range-checked by fold $h$.
//!   - $\mathbf D$, $n_D d_D$ rows and $m_D d_D$ columns, at $b^\star - 1$ (Table 3).
//!   - At a compressed level the maps $\mathbf F_1$, $\mathbf F_2$ of the outer image and $\mathbf
//!     H_1$, $\mathbf H_2$ of the opening image, of rank one at degrees 64 and 32, at their own
//!     widths ($\lceil 32 s_0 / 64 \rceil$ and 64 ring elements), at 1 (Table 3 with Lemma 4.3 and
//!     Remark 6.2: the fused sum-check restricts their digits to $\lbrace -1, 0 \rbrace$).
//!   - The terminal's $\mathbf A_{term}$, $n_{A,term} d_{A,term}$ rows and $M_{term} d_{A,term}$
//!     columns, at $8 \kappa_1 Z_\infty$ of Eq. (181), with $\kappa_1 = \omega$ and $Z_\infty =
//!     \beta$, the bound that the verifier checks on the response.
//!
//!   The costs are the Lattice Estimator's (Albrecht, Player and Scott, Journal of Mathematical
//!   Cryptology 9(3), 2015, and its later versions) at commit
//!   `6876cd014402e136663b93143283fae37c455ff7`: its lattice attack on SIS in the infinity norm
//!   (`SIS.lattice` with no ignored columns) under the core-SVP model ADPS16 in its classical
//!   mode, $2^{0.292 \beta}$ for the block size $\beta$, the lesser of its two basis shapes,
//!   each the least over a grid of numbers of columns: up to the matrix's own width under LGSA,
//!   and up to 16 times its rows under GSA, whose least lies there (the crate's
//!   `tools/lgsa_actual.py`). This is kafes' model of the other schemes' levels, where the paper
//!   prices its instances against quantum attacks, $2^{0.265 \beta}$ under LGSA at 128 bits (App.
//!   G). The crate does not carry the estimator: the presets are the schedules whose instances
//!   were costed, and the crate's `tools/` holds the script, the instances and their costs (the
//!   crate's `docs/parameters.md`).
//! - **Knowledge error** (S3). The paper's Fiat-Shamir error, $(Q_{max} + 1)\, \varepsilon_{int}$
//!   of Eq. (195), is at most $2^{-\lambda}$ for the query budget $Q_{max}$ = [`QUERY_BUDGET`],
//!   with the interactive knowledge error $\varepsilon_{int}$ of Eq. (194) for one claim, no setup
//!   offloading and the coefficient route ([`Schedule::knowledge_error_bits`]):
//!   $$\varepsilon_{int} = \sum_h \left(\frac{B_h}{\lvert C_h \rvert} + \frac{N_h}{\lvert E
//!   \rvert}\right) + \sum_{h \in Tr} \frac{2 \ell_h - 2}{\lvert E \rvert} + \frac{B_{term}}{\lvert
//!   C_{term} \rvert},$$
//!   $$N_h = 2 d_{max,h} + s_{rel,h} + \mu'_h + \beta_h \mu'_h + \sum_{s=1}^{S_h} \mu'_h
//!   (a_{h,s} + 1) + \sum_{s=1}^{S_h - 1} (m_{h,s} - 1) + 1 + \beta_h + 3 \mu'_h,$$
//!   where fold $h$ has $B_h$ blocks and challenges from the family $C_h$ (Eq. (188), the families
//!   are not filtered), $d_{max,h}$ is the largest degree of its ring rows and $2 d_{max,h}$ the
//!   quotient lift's arity (Eq. (186)), $s_{rel,h} = \lceil \log_2 n_{rel} \rceil$ the variables
//!   of the row batching, $\mu'_h$ those of its successor witness, $\beta_h = 1$ at a compressed
//!   level, $a_{h,s}$ the arities of its range tree and $m_{h,s}$ the values between its stages
//!   (Eq. (187)), all of Eq. (189) with no norm terms, and the second sum runs over the folds of
//!   the evaluation trace and the terminal, whose tensor reductions of a claim on $2^{\ell_h}$
//!   entries cost $(\kappa + 2(\ell_h - \kappa))/\lvert E \rvert$ with $\kappa = 2$ (Eq. (191),
//!   Theorem 5.1), and the last term is the terminal's (Eq. (183)). With one claim the terms of
//!   Eqs. (192) and (193) vanish. [`Schedule::fiat_shamir_bits`] computes Eq. (195) exactly, in
//!   integers.
//! - **Honest queries** (S2). An honest prover queries the random oracle at most [`QUERY_BUDGET`]
//!   times, every nonce tried at every fold and at the terminal: each challenge of the transcript
//!   is one query (`crate::fs`), and a fold of $\mu'$ variables with $S$ range stages draws $3 + S
//!   \mu' + (S - 1) + \beta + 1 + \mu'$ challenges besides its $N_{try}$ nonces and its tensor
//!   reduction's $\ell - 1$.
//!
//! **What a level does not cover.** Any schedule other than the presets: the crate has no rule,
//! [`Schedule::check`] checks only that the crate can run a schedule and that it lies in the
//! paper's analysed family, and [`Schedule::knowledge_error_bits`] and
//! [`Schedule::fiat_shamir_bits`] compute (S3)'s sums for any schedule, but nothing computes
//! (S1)'s costs. Adversaries of more than [`QUERY_BUDGET`] queries, for which Eq. (195) grows
//! linearly. The quantum random oracle model, which the paper leaves to future work. A level of
//! 128 bits: with $\lvert E \rvert = q^4 \approx 2^{128}$ the ring switch of one fold alone puts
//! $\varepsilon_{int}$ above $2^{-128}$ (Eq. (215)), so it needs a larger field.

use crate::field::{DEGREE, P32};
use crate::range;
use crate::schedule::{OpeningMethod, Plan, Schedule};
use crate::{Error, Result};
use num_bigint::BigUint;
use num_traits::{One, Zero};

// The presets as a table, one level per line.
#[rustfmt::skip]
mod presets;

/// A security level. This version has the level of 100 bits only ([`Security::bits100`]): the
/// level of 128 bits needs a larger field than $E = \mathbb F_{q^4}$ (module documentation).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Security {
    lambda: u32,
}

impl Security {
    /// 100 bits.
    pub const fn bits100() -> Self {
        Self { lambda: 100 }
    }

    /// $\lambda$.
    pub const fn lambda(&self) -> u32 {
        self.lambda
    }
}

/// The numbers of variables of the presets ([`Schedule::preset`]): polynomials of $2^{16}$,
/// $2^{20}$, $2^{22}$ and $2^{24}$ evaluations.
pub const PRESET_VARS: [usize; 4] = [16, 20, 22, 24];

/// $Q_{max}$, the queries to the random oracle for which the presets state their Fiat-Shamir
/// error ([`Schedule::fiat_shamir_bits`], the paper's Eq. (195)).
pub const QUERY_BUDGET: u64 = 1 << 15;

/// One Module-SIS instance in the infinity norm that a schedule's binding rests on (the paper's
/// inventory $I(sch)$ of Section 10.3, Table 3), scalarized: a matrix of `rows` by `cols` over
/// $\mathbb Z_q$ ($n d$ by $m d$ for a module matrix of $n$ by $m$ over $\mathcal R_{q,d}$) and
/// the collision bound `bound` on the infinity norm of a nonzero kernel vector. The tests list
/// them for the estimator and compare them with the costed instances.
#[cfg(test)]
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct SisInstance {
    /// The fold whose commitment or fold uses the matrix, `None` for the terminal.
    pub(crate) level: Option<usize>,
    /// The matrix: `A`, `B`, `D`, `F1`, `F2`, `H1` or `H2`.
    pub(crate) matrix: &'static str,
    /// $n d$.
    pub(crate) rows: usize,
    /// The collision bound.
    pub(crate) bound: u128,
    /// $m d$.
    pub(crate) cols: usize,
}

#[cfg(test)]
impl SisInstance {
    /// The place of the matrix: `L0`, `L1`, ... for the folds, `T` for the terminal.
    pub(crate) fn place(&self) -> String {
        match self.level {
            Some(h) => format!("L{h}"),
            None => "T".into(),
        }
    }
}

/// $\sum_{v < \delta} b^v$, the largest absolute value of $\delta$ digits of base $b$ per unit of
/// digit.
#[cfg(test)]
fn digit_sum(b: u64, digits: usize) -> u128 {
    (0..digits).fold(0u128, |s, _| s * u128::from(b) + 1)
}

/// $\lvert E \rvert = q^4$.
fn field_size() -> BigUint {
    BigUint::from(P32).pow(DEGREE as u32)
}

/// The largest $\beta$ with $\mathrm{num}/\mathrm{den} \le 2^{-\beta}$, or 0 if the fraction is
/// above 1.
fn bits_below(num: &BigUint, den: &BigUint) -> u32 {
    if num > den {
        return 0;
    }
    if num.is_zero() {
        return u32::MAX;
    }
    let beta = den.bits() - num.bits();
    let beta = if (num << beta) <= *den {
        beta
    } else {
        beta - 1
    };
    u32::try_from(beta).unwrap_or(u32::MAX)
}

/// $a/b + c/d$, not reduced.
fn add(x: (BigUint, BigUint), y: (BigUint, BigUint)) -> (BigUint, BigUint) {
    (&x.0 * &y.1 + &y.0 * &x.1, x.1 * y.1)
}

/// The terms of the paper's knowledge error of one schedule (module documentation): the numerator
/// of the terms over $\lvert E \rvert$ and, for each fold and the terminal, the fold challenges
/// over the size of their family.
pub(crate) struct ErrorTerms {
    /// The numerator over $\lvert E \rvert$.
    pub(crate) field: u64,
    /// $(W, \lvert C \rvert)$ for each fold, then the terminal.
    pub(crate) folds: Vec<(u64, BigUint)>,
}

impl ErrorTerms {
    /// $\varepsilon_{int}$ as a fraction.
    pub(crate) fn total(&self) -> (BigUint, BigUint) {
        self.folds.iter().fold(
            (BigUint::from(self.field), field_size()),
            |acc, (w, size)| add(acc, (BigUint::from(*w), size.clone())),
        )
    }
}

impl Plan {
    /// Every Module-SIS instance of the schedule (module documentation), fold by fold in the
    /// order A, B, D, F1, F2, H1, H2, then the terminal's A.
    #[cfg(test)]
    pub(crate) fn sis_instances(&self) -> Vec<SisInstance> {
        let mut out = Vec::new();
        for (h, f) in self.folds.iter().enumerate() {
            let g = &f.input;
            let o = f.outer();
            // Eq. (78) and Eq. (50) with the challenge differences of l1 norm at most 2 omega.
            let delta = u128::from(f.b_range - 1) * digit_sum(f.b_fold, f.delta_fold);
            let push = |out: &mut Vec<SisInstance>, matrix, rows, bound, cols| {
                out.push(SisInstance {
                    level: Some(h),
                    matrix,
                    rows,
                    bound,
                    cols,
                });
            };
            push(
                &mut out,
                "A",
                g.n_a * g.d_a,
                4 * u128::from(f.family.l1()) * delta,
                g.width * g.d_a,
            );
            push(
                &mut out,
                "B",
                o.n_b * o.d_b,
                u128::from(f.b_range - 1),
                o.width * o.d_b,
            );
            push(
                &mut out,
                "D",
                f.n_d * f.d_d,
                u128::from(f.b_range - 1),
                f.d_width * f.d_d,
            );
            if let Some(chains) = f.chains() {
                for (names, chain) in [["F1", "F2"], ["H1", "H2"]].iter().zip(chains) {
                    for (name, stage) in names.iter().zip(&chain.stages) {
                        push(
                            &mut out,
                            name,
                            stage.rank * stage.degree,
                            1,
                            stage.width * stage.degree,
                        );
                    }
                }
            }
        }
        let t = &self.terminal;
        let g = &t.input;
        // Eq. (181): 8 kappa_1 Z for challenges of l1 norm kappa_1 and responses within Z.
        out.push(SisInstance {
            level: None,
            matrix: "A",
            rows: g.n_a * g.d_a,
            bound: 8 * u128::from(t.family.l1()) * u128::from(t.bound),
            cols: g.width * g.d_a,
        });
        out
    }

    /// The terms of the paper's knowledge error (module documentation).
    ///
    /// # Errors
    /// None for a checked plan (an unsupported $b^\star$ otherwise).
    pub(crate) fn error_terms(&self) -> Result<ErrorTerms> {
        let mut field = 0u64;
        let mut folds = Vec::with_capacity(self.folds.len() + 1);
        let tensor = |variables: usize| 2 * variables as u64 - 2;
        for f in &self.folds {
            let mu = f.layout.variables as u64;
            let d_max = f.layout.rows.iter().map(|r| r.degree).max().unwrap_or(0) as u64;
            let binary = u64::from(f.chains().is_some());
            let arities = range::arities(f.b_range)?;
            let tree: u64 = arities.iter().map(|a| mu * (*a as u64 + 1)).sum();
            let mut nodes = 1u64;
            let mut frontiers = 0u64;
            for a in &arities[..arities.len() - 1] {
                nodes *= *a as u64;
                frontiers += nodes - 1;
            }
            // Eq. (189): ring switch, row batching, range point, binary point, the range tree
            // (Eq. (187)), relation and binary batching, and the fused sum-check.
            field += 2 * d_max
                + f.layout.row_variables as u64
                + mu
                + binary * mu
                + tree
                + frontiers
                + 1
                + binary
                + 3 * mu;
            if matches!(f.input.method, OpeningMethod::Trace) {
                // Eq. (191) with Theorem 5.1 for one claim.
                field += tensor(f.input.variables);
            }
            folds.push((f.input.blocks as u64, f.family.size()));
        }
        let t = &self.terminal;
        field += tensor(t.input.variables);
        folds.push((t.input.blocks as u64, t.family.size()));
        Ok(ErrorTerms { field, folds })
    }

    /// The challenges that an honest prover draws in the worst case, every nonce tried at every
    /// fold and at the terminal (module documentation).
    pub(crate) fn honest_queries(&self) -> u64 {
        let tensor = |variables: usize| variables as u64 - 1;
        let mut q = 0u64;
        for f in &self.folds {
            q += self.fold_queries(f) + u64::from(f.nonces);
            if matches!(f.input.method, OpeningMethod::Trace) {
                q += tensor(f.input.variables);
            }
        }
        q + tensor(self.terminal.input.variables) + u64::from(self.terminal.nonces)
    }

    /// The challenges of one fold besides its nonces and its tensor reduction: $\alpha$,
    /// $\tau_0$, $\tau_1$, the rounds of the range check and its batching challenges, $\zeta_{bin}$
    /// at a compressed level, $\gamma$ and the rounds of the fused sum-check.
    fn fold_queries(&self, f: &crate::schedule::FoldGeometry) -> u64 {
        let mu = f.layout.variables as u64;
        let stages = range::arities(f.b_range).map_or(0, <[usize]>::len) as u64;
        3 + stages * mu + (stages - 1) + u64::from(f.chains().is_some()) + 1 + mu
    }
}

impl Schedule {
    /// The parameter set of `variables` variables at `level`: one of the schedules whose
    /// Module-SIS instances the Lattice Estimator costs at the level, whose knowledge error with
    /// the Fiat-Shamir term of [`QUERY_BUDGET`] queries is at most $2^{-\lambda}$, and whose
    /// honest prover stays within that budget (module documentation). `variables` is one of
    /// [`PRESET_VARS`].
    ///
    /// # Errors
    /// [`Error::Parameter`] if there is no set for `variables` at `level`.
    pub fn preset(variables: usize, level: Security) -> Result<Schedule> {
        let Some(schedule) = presets::schedule(variables, level.lambda()) else {
            return Err(Error::Parameter(format!(
                "no parameter set of {variables} variables at {} bits: the sets have \
                 {PRESET_VARS:?} variables, at 100 bits",
                level.lambda()
            )));
        };
        let plan = schedule.plan()?;
        let bits = plan.fiat_shamir_bits(QUERY_BUDGET)?;
        if bits < level.lambda() {
            return Err(Error::Parameter(format!(
                "the Fiat-Shamir error for {QUERY_BUDGET} queries is above 2^-{} (2^-{bits} at \
                 most)",
                level.lambda()
            )));
        }
        if plan.honest_queries() > QUERY_BUDGET {
            return Err(Error::Parameter(
                "the honest prover's queries exceed the budget".into(),
            ));
        }
        Ok(schedule)
    }

    /// $\beta$ such that the paper's interactive knowledge error of an opening,
    /// $\varepsilon_{int}$ of its Eq. (194), is at most $2^{-\beta}$: the largest such whole
    /// number, computed exactly (module documentation).
    ///
    /// # Errors
    /// As [`Schedule::check`].
    pub fn knowledge_error_bits(&self) -> Result<u32> {
        let (num, den) = self.plan()?.error_terms()?.total();
        Ok(bits_below(&num, &den))
    }

    /// $\beta$ such that the Fiat-Shamir error of the paper's Eq. (195), $(Q + 1)
    /// \varepsilon_{int}$ for $Q$ = `queries` queries to the random oracle, is at most
    /// $2^{-\beta}$: the largest such whole number, computed exactly.
    ///
    /// # Errors
    /// As [`Schedule::check`].
    pub fn fiat_shamir_bits(&self, queries: u64) -> Result<u32> {
        self.plan()?.fiat_shamir_bits(queries)
    }
}

impl Plan {
    /// [`Schedule::fiat_shamir_bits`] of the plan.
    fn fiat_shamir_bits(&self, queries: u64) -> Result<u32> {
        let (num, den) = self.error_terms()?.total();
        Ok(bits_below(
            &(num * (BigUint::from(queries) + BigUint::one())),
            &den,
        ))
    }
}

#[cfg(test)]
mod tests;
