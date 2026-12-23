//! Security levels ([`Security`]): 128 bits, the default, and 100 bits, and the parameter sets
//! at those levels ([`JindoParams::preset`]).
//!
//! A level of $\lambda$ bits asks five things of a parameter set:
//!
//! - **Module-SIS** in the Euclidean norm for $[\mathbf A \mid \mathbf B' \mid \mathbf I_\mu]$
//!   over $\mathcal R_q$ at [`crate::Bounds::sis_inner`] and for $[\mathbf D \mid
//!   \mathbf I_\kappa]$ over $\mathcal R_{q_o}$ at [`crate::Bounds::sis_outer`] (the paper's
//!   Theorem 1 at the relation that Corollary 1 extracts), at a cost of at least $2^\lambda$,
//! - **Module-LWE** of rank $\nu$ with secret and error uniform on $[-B_\chi, B_\chi]$ (the
//!   paper's Theorem 2), at a cost of at least $2^\lambda$,
//! - a **knowledge error** of at most $2^{-\lambda}$ ([`JindoParams::knowledge_error_bits`]),
//! - **statistical errors of hiding** of at most $2^{-\lambda}$ in all
//!   ([`JindoParams::hiding_error_bits`]),
//! - and the relations that [`JindoParams::new`] checks for every parameter set.
//!
//! **Costs.** The costs of the Module-SIS and Module-LWE instances are the Lattice Estimator's
//! (Albrecht, Player and Scott, Journal of Mathematical Cryptology 9(3), 2015, and its later
//! versions), at commit `6876cd014402e136663b93143283fae37c455ff7`, under the core-SVP model
//! ADPS16 in its classical mode, $2^{0.292 \beta}$ for the block size $\beta$, the model of the
//! levels of kafes-greyhound and kafes-hachi. Each instance of each set of
//! [`JindoParams::preset`] was costed at its own modulus (the product of its NTT primes), bound
//! and number of columns: Euclidean Module-SIS by the estimator's lattice attack, with the number
//! of columns that minimises the cost, and Module-LWE by the six lattice attacks of the estimator
//! (the primal attack on uSVP, BDD and its two hybrids, the dual attack and MATZOV's dual hybrid),
//! with as many samples as the attacker wants, since every commitment shares $\mathbf B'$. The
//! crate does not carry the estimator, so it does not check these costs: the presets are the sets
//! whose instances were costed, and the crate's `tools/` holds the scripts, the instances and
//! their costs (the crate's `docs/parameters.md`).
//!
//! **Knowledge error.** The sum of the errors of the rounds, as kafes-hachi counts it: $1/(p -
//! 1)$ for $\Pi_{\mathrm{Split}}$ (the paper's Theorem 4), $2 d \eta$ for each attempt of
//! $\Pi_{\mathrm{Agg}}$ (Theorem 5), of which a cheating prover may use all $A$, and $2 d \eta$
//! for $\Pi_{\mathrm{Quad}}$ (Theorem 6), so $1/(p - 1) + (A + 1) \cdot 2 d \eta$, where $\eta$ is
//! the well-spreadness of the challenges, uniform ternary of weight $w$, over the ring
//! $\mathbb Z_p\[X\]/(X^d + 1)$ (the paper's Lemma 3 and Eq. (1)). The paper evaluates Eq. (1) by
//! a heuristic of Esgin, Steinfeld and Zhao (MatRiCT+, IEEE S&P 2022) that it cites and does not
//! state. The levels use this reconstruction of it, **a heuristic, not a proof**: each inner
//! average of cosines in Eq. (1) is replaced by a normal variable of variance $1/(2d)$, so
//! $$\eta \approx \beta_w \left(\frac 1p + \mathbb E \lvert N(0, 1/(2d)) \rvert^w\right),
//! \qquad \beta_w = \frac{d^w (d - w)!}{d!},$$
//! and $\eta$ is taken at least $\max\lbrace 1/p, 1/\lvert \mathcal C \rvert \rbrace$, which it is
//! for any set of $\lvert \mathcal C \rvert$ challenges when $X^d + 1$ splits into linear factors
//! modulo $p$, as it does for the fields of the presets. It reproduces the paper's statement
//! $\eta \approx 2^{-128}$ for its weight 35 at $d = 1024$ ($2^{-126.6}$). The weights of the
//! presets are the least that bring the knowledge error to $2^{-\lambda}$ under it, so they rest
//! on it: if the true $\eta$ is larger, the weights must grow. Since $\eta \ge 1/p$, the error is
//! at least $(A + 1) \cdot 2d/p$, which keeps fields of 128 bits from the level of 128 bits. The
//! level does not count the queries to the random oracle, which multiply the error of the
//! non-interactive proof (Fenzi, Moghaddas and Nguyen, Cryptology ePrint Archive 2023/846, Section
//! 8), as the levels of kafes-greyhound and kafes-hachi do not.
//!
//! [`JindoParams::knowledge_error_bits`] computes the sum exactly, in rationals, with the moment
//! $\mathbb E \lvert N(0, 1/(2d)) \rvert^w$ bounded above: it is $(w - 1)!!/(2d)^{w/2}$ for even
//! $w$ and $((w-1)/2)! / (d^{(w-1)/2} \sqrt{\pi d})$ for odd $w$, with $1/\sqrt{\pi d}$ bounded
//! above through $\pi > 3.14159265$.
//!
//! **Hiding.** The statistical errors of a proof for $A$ attempts (the module documentation of
//! `pcs`, "Hiding"): the masks' sampler, $A (m_1 + 1 + \mu + \nu) n_0 d \cdot 2^{-186.5}$
//! (kafes-sampling's `WideGaussian`, counted as $2^{-186}$), the restart of an attempt whose mask
//! has a column above its norm of Lemma 1 ([`JindoParams::restart_error_bits`]), the rejection
//! sampling of the accepted aggregate, $\epsilon$, and the index of the accepted attempt, $A
//! \epsilon$. Here $\epsilon = 2 e^{-98} \approx 2^{-140.4}$ is the probability of the event that
//! the rejection sampling's proof excludes: the condition $\ln M \ge 14 T/\sigma +
//! T^2/(2\sigma^2)$ that [`JindoParams::new`] checks makes every mask with $\langle \mathbf v,
//! \mathbf r \rangle \ge -14 \sigma \lVert \mathbf v \rVert$ an acceptable one, and
//! $\Pr\lbrack \lvert \langle \mathbf v, \mathbf r \rangle \rvert > 14 \sigma \lVert \mathbf v
//! \rVert \rbrack \le 2 e^{-98}$ for $\mathbf r \leftarrow D_\sigma$, so the accepted output is
//! within $\epsilon/M$ of the ideal one and each attempt is accepted with a probability between
//! $(1 - \epsilon)/M$ and $1/M$ (the tail bound and the general rejection sampling lemma of
//! Lyubashevsky, EUROCRYPT 2012, Section 4). Lemma 2.14 of Lyubashevsky, Nguyen and Plançon
//! (ePrint 2022/284), which the paper's Lemma 2 cites for this tail parameter 14, states
//! $2^{-128}$ in place of $2 e^{-98}$. The level asks $(A + 1) \epsilon$ plus the other two
//! errors to be at most $2^{-\lambda}$, computed exactly with $e > 2.718281828$
//! ([`JindoParams::hiding_error_bits`]). The paper's Theorem 7 covers one evaluation of a
//! commitment, and the crate's own count at most $n_0$ (`pcs`, "Limits").
//!
//! **What a level does not cover.** Batches: the presets have $L = 1$, and a batch of $L > 1$
//! polynomials at one point needs parameters of its own, since $m_0 L$ takes the place of $m_0$ in
//! the bounds, the width of the masks and the Module-SIS bounds. Other fields and other sizes, for
//! which [`JindoParams::new`] takes explicit values without a level.

use crate::error::{Error, Result};
use crate::params::{Choices, JindoParams};
use num_bigint::BigUint;
use num_traits::One;

// Generated by `tools/params.py`, laid out by the generator.
#[rustfmt::skip]
mod presets;

use presets::{LOG_M, PRESETS};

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
}

impl Default for Security {
    fn default() -> Self {
        Self::bits128()
    }
}

/// The fields of the parameter sets ([`JindoParams::preset`]), $\mathbb Z_p$ with $p = b^k + 1$.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PresetField {
    /// $p = b^4 + 1$ with $b = 2^{32} - 80 = 4294967216$, of 128 bits: the largest $b$ below
    /// $2^{32}$ with $b^4 + 1$ prime and $2^{12}$ dividing $b^4$. At 100 bits only.
    P128K4,
    /// $p = b^8 + 1$ with $b = 60256$, of 128 bits: the field of the example of the paper's
    /// reference implementation. At 100 bits only.
    P128K8,
    /// $p = b^8 + 1$ with $b = 3611623616$, of 255 bits: the field of the paper's reference
    /// implementation. At 100 and 128 bits.
    P255K8,
    /// $p = b^{16} + 1$ with $b = 2^{32} - 50 = 4294967246$, of 512 bits: the largest $b$ below
    /// $2^{32}$ with $b^{16} + 1$ prime and $2^{12}$ dividing $b^{16}$. At 100 and 128 bits.
    P512K16,
}

impl PresetField {
    /// Every field, in the order of the documentation.
    pub const ALL: [PresetField; 4] = [Self::P128K4, Self::P128K8, Self::P255K8, Self::P512K16];

    /// The base $b$.
    pub const fn base(self) -> u64 {
        match self {
            Self::P128K4 => 4_294_967_216,
            Self::P128K8 => 60_256,
            Self::P255K8 => 3_611_623_616,
            Self::P512K16 => 4_294_967_246,
        }
    }

    /// The number of digits $k$.
    pub const fn digits(self) -> u32 {
        match self {
            Self::P128K4 => 4,
            Self::P128K8 | Self::P255K8 => 8,
            Self::P512K16 => 16,
        }
    }
}

/// The numbers of variables of the presets: polynomials of $2^{16}$, $2^{18}$, $2^{20}$ and
/// $2^{22}$ coefficients.
pub const PRESET_VARS: [usize; 4] = [16, 18, 20, 22];

/// One set of [`presets::PRESETS`]: the values of [`Choices`] that vary, with $B_\chi = b$, $\ln M
/// = 449/512$ and $L = 1$ for all.
pub(crate) struct Preset {
    pub(crate) field: PresetField,
    pub(crate) lambda: u32,
    pub(crate) vars: usize,
    pub(crate) d: usize,
    pub(crate) m0: usize,
    pub(crate) m1: usize,
    pub(crate) n0: usize,
    pub(crate) mu: usize,
    pub(crate) kappa: usize,
    pub(crate) nu: usize,
    pub(crate) q: &'static [u64],
    pub(crate) q_o: &'static [u64],
    pub(crate) log_bt: u32,
    pub(crate) log_bu: u32,
    pub(crate) weight: u64,
    pub(crate) sigma: u64,
    pub(crate) attempts: u32,
}

impl Preset {
    fn choices(&self) -> Choices {
        let b = self.field.base();
        Choices {
            b,
            k: self.field.digits(),
            d: self.d,
            m0: self.m0,
            m1: self.m1,
            n0: self.n0,
            mu: self.mu,
            kappa: self.kappa,
            nu: self.nu,
            q: self.q.to_vec(),
            q_o: self.q_o.to_vec(),
            log_bt: self.log_bt,
            log_bu: self.log_bu,
            chi: b,
            weight: self.weight,
            sigma: self.sigma,
            log_m: LOG_M,
            attempts: self.attempts,
            batch: 1,
        }
    }
}

/// The largest $\beta \ge 0$ with $\mathrm{num} / \mathrm{den} \le 2^{-\beta}$, or 0 if the
/// fraction exceeds 1.
fn bits_below(num: &BigUint, den: &BigUint) -> u32 {
    if num > den {
        return 0;
    }
    if num.bits() == 0 {
        return u32::MAX;
    }
    // num 2^beta <= den for beta = bits(den) - bits(num) - 1, and possibly one more.
    let beta = den.bits() - num.bits();
    let beta = if (num << beta) <= *den {
        beta
    } else {
        beta - 1
    };
    u32::try_from(beta).unwrap_or(u32::MAX)
}

/// $a/b$ against $c/d$ for positive denominators: whether $a/b \ge c/d$.
fn at_least(a: &(BigUint, BigUint), c: &(BigUint, BigUint)) -> bool {
    &a.0 * &c.1 >= &c.0 * &a.1
}

/// An upper bound on $\mathbb E \lvert N(0, 1/(2d)) \rvert^w$ (module documentation), as a
/// fraction.
fn moment(d: u64, w: u64) -> (BigUint, BigUint) {
    if w.is_multiple_of(2) {
        // (w - 1)!! / (2d)^(w/2).
        let n = w / 2;
        let mut num = BigUint::one();
        for j in (1..2 * n).step_by(2) {
            num *= j;
        }
        (num, BigUint::from(2 * d).pow(n as u32))
    } else {
        // n! / d^n / sqrt(pi d) for n = (w - 1)/2, with 1/sqrt(pi d) <= u / 2^64 for the least u
        // with u^2 >= 2^128 10^8 / (314159265 d).
        let n = (w - 1) / 2;
        let mut num = BigUint::one();
        for j in 2..=n {
            num *= j;
        }
        let need = (BigUint::one() << 128u32) * 100_000_000u64;
        let den = BigUint::from(314_159_265u64) * d;
        let need = (need + &den - 1u32) / &den;
        let root = need.sqrt();
        let u = if &root * &root == need {
            root
        } else {
            root + 1u32
        };
        (num * u, BigUint::from(d).pow(n as u32) << 64u32)
    }
}

/// An upper bound on $\eta$ (module documentation), as a fraction, for $p$, degree $d$, weight
/// $w$ and the challenge set's size.
fn eta(p: &BigUint, d: u64, w: u64, challenges: &BigUint) -> (BigUint, BigUint) {
    // beta_w = d^w / (d (d - 1) ... (d - w + 1)).
    let beta_num = BigUint::from(d).pow(w as u32);
    let mut beta_den = BigUint::one();
    for i in 0..w {
        beta_den *= d - i;
    }
    let (m_num, m_den) = moment(d, w);
    // beta_w (1/p + m) = beta_num (m_den + p m_num) / (beta_den p m_den).
    let heuristic = (&beta_num * (&m_den + p * &m_num), &beta_den * p * &m_den);
    let floor_p = (BigUint::one(), p.clone());
    let floor_c = (BigUint::one(), challenges.clone());
    let mut best = heuristic;
    for floor in [floor_p, floor_c] {
        if !at_least(&best, &floor) {
            best = floor;
        }
    }
    best
}

impl JindoParams {
    /// The parameter set at `level` for the field `field` and polynomials of `vars` variables,
    /// one at a time ($L = 1$): one of the sets whose Module-SIS and Module-LWE instances the
    /// Lattice Estimator costs at the level (module documentation), with $\phi = 16$ ($\sigma =
    /// 16 T$ up to a multiple of 16, $\ln M = 449/512$, $M \approx 2.40$ expected attempts of
    /// $\Pi_{\mathrm{Agg}}$, at most 242 at 100 bits and 309 at 128 bits). The set is checked
    /// with every relation of [`JindoParams::new`], the knowledge error and the statistical
    /// errors of hiding are checked against $2^{-\lambda}$, and `vars` is one of
    /// [`PRESET_VARS`]. The level of 128 bits is offered for the fields of 255 and 512 bits only.
    /// The crate's `docs/parameters.md` lists the sets, their sizes and how they were derived.
    ///
    /// # Errors
    /// [`Error::Parameter`] if no set exists for `field`, `vars` and `level`.
    pub fn preset(field: PresetField, vars: usize, level: Security) -> Result<Self> {
        let lambda = level.lambda();
        let Some(preset) = PRESETS
            .iter()
            .find(|p| p.field == field && p.vars == vars && p.lambda == lambda)
        else {
            return Err(Error::Parameter(format!(
                "no parameter set for {field:?} at {lambda} bits with {vars} variables: the sets \
                 have {PRESET_VARS:?} variables, at 100 bits for every field and at 128 bits for \
                 P255K8 and P512K16"
            )));
        };
        let params = JindoParams::new(preset.choices())?;
        let knowledge = params.knowledge_error_bits();
        if knowledge < lambda {
            return Err(Error::Parameter(format!(
                "the knowledge error is above 2^-{lambda} (2^-{knowledge} at most)"
            )));
        }
        let hiding = params.hiding_error_bits();
        if hiding < lambda {
            return Err(Error::Parameter(format!(
                "the statistical errors of hiding are above 2^-{lambda} (2^-{hiding} at most)"
            )));
        }
        Ok(params)
    }

    /// $\beta$ such that the knowledge error of an opening, $1/(p - 1) + (A + 1) \cdot 2 d \eta$
    /// for $A$ attempts and the heuristic $\eta$ of the module documentation, is at most
    /// $2^{-\beta}$: the largest such whole number, computed exactly in rationals. It does not
    /// count the queries to the random oracle.
    pub fn knowledge_error_bits(&self) -> u32 {
        let c = self.choices();
        let p = self.field().modulus();
        let d = c.d as u64;
        let (eta_num, eta_den) = eta(p, d, c.weight, self.challenge_set_size());
        // 1/(p - 1) + (A + 1) 2 d eta_num / eta_den.
        let p1 = p - 1u32;
        let rounds = BigUint::from(u64::from(c.attempts) + 1) * (2 * d);
        let num = &eta_den + &p1 * rounds * eta_num;
        let den = p1 * eta_den;
        bits_below(&num, &den)
    }

    /// $\beta$ such that the statistical errors of hiding of a proof (module documentation,
    /// "Hiding") sum to at most $2^{-\beta}$: the largest such whole number, computed exactly,
    /// for the masks' sampler, the restart ([`JindoParams::restart_error_bits`]), the rejection
    /// sampling and the index of the accepted attempt. It is 0 when that sum exceeds 1.
    pub fn hiding_error_bits(&self) -> u32 {
        let c = self.choices();
        let attempts = BigUint::from(c.attempts);
        // Beyond 4096 bits the restart's term changes nothing that matters, and the shifts stay
        // small.
        let restart = self.restart_error_bits().min(4096);
        if restart == 0 {
            return 0;
        }
        // e^-98 < (10^9 / 2718281828)^98, as e > 2.718281828.
        let e_num = BigUint::from(1_000_000_000u64).pow(98);
        let e_den = BigUint::from(2_718_281_828u64).pow(98);
        let len = BigUint::from(((c.m1 + 1 + c.mu + c.nu) * c.n0 * c.d) as u64);
        // (A + 1) 2 e_num / e_den + A len / 2^186 + 1 / 2^restart, over e_den 2^(186 + restart).
        let num = (((&attempts + 1u32) * 2u32 * e_num) << (186 + restart as usize))
            + ((attempts * len * &e_den) << restart as usize)
            + (&e_den << 186u32);
        let den = e_den << (186 + restart as usize);
        bits_below(&num, &den)
    }
}

#[cfg(test)]
mod tests;
