//! The integer operator-norm predicate of the paper's App. H.1 and its fixed-point tables.
//!
//! [`Tables`] are $C\[t\] \approx 2^\nu \cos(\pi t/d)$ and $S\[t\] \approx 2^\nu \sin(\pi t/d)$ for $t
//! \lt 2d$, with an error bound that the construction proves, built in exact integer interval
//! arithmetic at the internal scale $2^{61}$: an enclosure of $\pi$ by Machin's formula $\pi = 16
//! \arctan(1/5) - 4 \arctan(1/239)$, reduction of each angle to $\[0, \pi/4\]$ by the octant
//! symmetries, alternating Taylor series of 12 terms widened by the first omitted term, and
//! outward rounding to the scale $2^\nu$ with the midpoint as the entry. [`Filter`] is the predicate
//! of Eq. (288) on these tables.
//!
//! The construction is ported from the reference implementation of Akita
//! (github.com/LayerZero-Labs/akita at commit c0cb822f28b7b9efe85b1924b029d36e13cdf516, file
//! crates/akita-challenges/src/sampler/op_norm.rs, `build_tables` and the functions it calls at
//! lines 412 to 623, and the constants at lines 47 to 56), which is licensed under Apache-2.0 OR
//! MIT and used here under the MIT License, Copyright (c) 2025 a16z. The tests pin the digest of
//! the tables that the reference's own code gives.

use crate::{Error, Result};

/// The scale of the interval arithmetic: values are integers in units of $2^{-61}$, so that the
/// product of two values below 2 fits `i128`.
const TRIG_SCALE: u32 = 61;

/// $1$ at [`TRIG_SCALE`].
const TRIG_ONE: i128 = 1 << TRIG_SCALE;

/// The Taylor terms of the enclosures of cosine and sine on $\[0, \pi/4\]$. The first omitted term
/// is below $2^{-29}$ there, and the largest factorial of the remainder, $27!$, fits `i128`.
const TAYLOR_TERMS: usize = 12;

/// The largest precision $\nu$ of the tables: the construction rounds from $2^{61}$ to $2^\nu$.
pub(crate) const MAX_PRECISION: u32 = 56;

/// An interval $\[lo, hi\]$ in units of $2^{-61}$.
type Interval = (i128, i128);

/// The fixed-point tables of App. H.1 for one ring degree $d$ and precision $\nu$ (module
/// documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Tables {
    d: usize,
    precision: u32,
    cos: Vec<i64>,
    sin: Vec<i64>,
    error: u64,
}

impl Tables {
    /// The tables for ring degree `d` at precision `precision` $= \nu$.
    ///
    /// # Errors
    /// [`Error::Parameter`] unless $d$ is a power of two in $\[4, 4096\]$ and $1 \le \nu \le 56$.
    pub(crate) fn new(d: usize, precision: u32) -> Result<Self> {
        if !d.is_power_of_two() || !(4..=super::MAX_RING_DEGREE).contains(&d) {
            return Err(Error::Parameter(format!(
                "operator-norm tables of ring degree {d}: a power of two in [4, 4096] is needed"
            )));
        }
        if !(1..=MAX_PRECISION).contains(&precision) {
            return Err(Error::Parameter(format!(
                "operator-norm tables of precision {precision}: [1, {MAX_PRECISION}] is supported"
            )));
        }
        let (cos, sin, error) = build(d, precision)?;
        Ok(Self {
            d,
            precision,
            cos,
            sin,
            error,
        })
    }

    /// The ring degree $d$.
    pub(crate) fn degree(&self) -> usize {
        self.d
    }

    /// $C\[t\]$ for $t \lt 2d$.
    #[cfg(test)]
    pub(crate) fn cos(&self) -> &[i64] {
        &self.cos
    }

    /// $S\[t\]$ for $t \lt 2d$.
    #[cfg(test)]
    pub(crate) fn sin(&self) -> &[i64] {
        &self.sin
    }

    /// The error bound that the construction proves: $|C\[t\] - 2^\nu \cos(\pi t/d)|$ and $|S\[t\] -
    /// 2^\nu \sin(\pi t/d)|$ are at most this for every $t$.
    pub(crate) fn error(&self) -> u64 {
        self.error
    }
}

/// The predicate $\mathrm{Acc}_\Gamma$ of the paper's Eq. (288) for challenges of ring degree $d$
/// and $\ell_1$ norm at most a bound: accept $c$ iff $U_k \le \Gamma^2 2^{2\nu}$ for every $k \lt
/// d/2$ (the module documentation of `crate::challenges`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Filter {
    tables: Tables,
    epsilon: u64,
    threshold: u64,
    l1: u64,
}

impl Filter {
    /// The predicate at ring degree `d`, precision `precision` $= \nu$, error bound `epsilon` $=
    /// \varepsilon$ and threshold `threshold` $= \Gamma$, for challenges with $\lVert c \rVert_1 \le$
    /// `l1`.
    ///
    /// # Errors
    /// As [`Tables::new`], and [`Error::Parameter`] if $\varepsilon$ is below the tables' proven
    /// error (the predicate would not be sound), if $\Gamma = 0$, or if the accumulators of a
    /// challenge of $\ell_1$ norm `l1` or the threshold could leave `i128`.
    // The filter serves the Euclidean route, which is not written yet: only the tests build one
    // so far, with the tables below it.
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) fn new(
        d: usize,
        precision: u32,
        epsilon: u64,
        threshold: u64,
        l1: u64,
    ) -> Result<Self> {
        let tables = Tables::new(d, precision)?;
        if epsilon < tables.error() {
            return Err(Error::Parameter(format!(
                "an error bound of {epsilon} below the tables' {}",
                tables.error()
            )));
        }
        if threshold == 0 {
            return Err(Error::Parameter("an operator-norm threshold of 0".into()));
        }
        // |R_k|, |I_k| <= l1 (2^nu + eps), and U_k <= 2 A^2 + 4 A r + 2 r^2 with r = l1 eps.
        let fits = || -> Option<()> {
            let a = i128::from(l1).checked_mul((1i128 << precision) + i128::from(epsilon))?;
            let r = i128::from(l1).checked_mul(i128::from(epsilon))?;
            let u = a
                .checked_mul(a)?
                .checked_mul(2)?
                .checked_add(a.checked_mul(r)?.checked_mul(4)?)?
                .checked_add(r.checked_mul(r)?.checked_mul(2)?)?;
            let t = i128::from(threshold)
                .checked_mul(i128::from(threshold))?
                .checked_mul(1i128.checked_shl(2 * precision)?)?;
            u.checked_add(t).map(|_| ())
        };
        if fits().is_none() {
            return Err(Error::Parameter(
                "operator-norm accumulators that leave i128".into(),
            ));
        }
        Ok(Self {
            tables,
            epsilon,
            threshold,
            l1,
        })
    }

    /// The ring degree $d$.
    pub(crate) fn degree(&self) -> usize {
        self.tables.degree()
    }

    /// $\Gamma$.
    pub(crate) fn threshold(&self) -> u64 {
        self.threshold
    }

    /// $\nu$.
    pub(crate) fn precision(&self) -> u32 {
        self.tables.precision
    }

    /// $\varepsilon$.
    pub(crate) fn epsilon(&self) -> u64 {
        self.epsilon
    }

    /// The nonzero coefficients of `c` with their positions, and $r = \lVert c \rVert_1
    /// \varepsilon$.
    ///
    /// # Errors
    /// [`Error::Shape`] unless `c` has $d$ coefficients, [`Error::Parameter`] if $\lVert c
    /// \rVert_1$ exceeds the filter's bound.
    fn support(&self, c: &[i64]) -> Result<(Vec<(usize, i128)>, i128)> {
        if c.len() != self.tables.d {
            return Err(Error::Shape(format!(
                "a challenge of {} coefficients for a filter of degree {}",
                c.len(),
                self.tables.d
            )));
        }
        let l1 = c
            .iter()
            .try_fold(0u64, |s, x| s.checked_add(x.unsigned_abs()))
            .filter(|l1| *l1 <= self.l1)
            .ok_or_else(|| {
                Error::Parameter("a challenge of larger l1 norm than the filter covers".into())
            })?;
        let support = c
            .iter()
            .enumerate()
            .filter(|(_, x)| **x != 0)
            .map(|(j, x)| (j, i128::from(*x)))
            .collect();
        Ok((support, i128::from(l1) * i128::from(self.epsilon)))
    }

    /// $U_k = R_k^2 + I_k^2 + 2(|R_k| + |I_k|) r + 2 r^2$ (Eq. (288)), which bounds $2^{2\nu}
    /// |c(\zeta_k)|^2$ from above.
    fn upper(&self, support: &[(usize, i128)], r: i128, k: usize) -> i128 {
        let mask = 2 * self.tables.d - 1;
        let step = 2 * k + 1;
        let (mut re, mut im) = (0i128, 0i128);
        for (j, x) in support {
            let t = (step * j) & mask;
            re += x * i128::from(self.tables.cos[t]);
            im += x * i128::from(self.tables.sin[t]);
        }
        re * re + im * im + 2 * (re.abs() + im.abs()) * r + 2 * r * r
    }

    /// $\Gamma^2 2^{2\nu}$, which [`Filter::new`] keeps within `i128`.
    fn bound(&self) -> i128 {
        i128::from(self.threshold).pow(2) << (2 * self.tables.precision)
    }

    /// Whether the predicate accepts $c$, given by its $d$ coefficients: $U_k \le \Gamma^2
    /// 2^{2\nu}$ for $k = 0, \dots, d/2 - 1$, one frequency of each pair $\zeta_k$, $\zeta_{d-1-k}
    /// = \overline{\zeta_k}$, whose values on a real $c$ have one magnitude.
    ///
    /// # Errors
    /// As the support of `c` (a length other than $d$, an $\ell_1$ norm beyond the bound).
    pub(crate) fn accepts(&self, c: &[i64]) -> Result<bool> {
        let (support, r) = self.support(c)?;
        let bound = self.bound();
        Ok((0..self.tables.d / 2).all(|k| self.upper(&support, r, k) <= bound))
    }

    /// [`Filter::accepts`] over all $d$ frequencies, for the tests of the conjugate symmetry.
    #[cfg(test)]
    pub(crate) fn accepts_full_spectrum(&self, c: &[i64]) -> Result<bool> {
        let (support, r) = self.support(c)?;
        let bound = self.bound();
        Ok((0..self.tables.d).all(|k| self.upper(&support, r, k) <= bound))
    }
}

/// $C$, $S$ and their proven error bound for ring degree `d` at precision `precision` (the
/// reference's `build_tables`).
fn build(d: usize, precision: u32) -> Result<(Vec<i64>, Vec<i64>, u64)> {
    let two_d = 2 * d;
    let (pi_lo, pi_hi) = pi_enclosure();
    let shift = TRIG_SCALE - precision;
    let mut cos = vec![0i64; two_d];
    let mut sin = vec![0i64; two_d];
    let mut error: i128 = 0;
    let entry =
        |v: i128| i64::try_from(v).map_err(|_| Error::Parameter("a table entry beyond i64".into()));
    for t in 0..two_d {
        let (r, swap, cos_sign, sin_sign) = octant(t, d);
        // phi = pi r / d, enclosed at TRIG_SCALE, in [0, pi/4].
        let phi = (
            fdiv(pi_lo * r as i128, d as i128),
            cdiv(pi_hi * r as i128, d as i128),
        );
        let cos_phi = taylor_cos(phi);
        let sin_phi = taylor_sin(phi);
        let (cos_a, sin_a) = if swap {
            (sin_phi, cos_phi)
        } else {
            (cos_phi, sin_phi)
        };
        let (c_value, c_error) = downscale_round(apply_sign(cos_a, cos_sign), shift);
        let (s_value, s_error) = downscale_round(apply_sign(sin_a, sin_sign), shift);
        cos[t] = entry(c_value)?;
        sin[t] = entry(s_value)?;
        error = error.max(c_error).max(s_error);
    }
    let error = u64::try_from(error).map_err(|_| Error::Parameter("a table error bound".into()))?;
    Ok((cos, sin, error))
}

/// Reduces the angle $\pi t/d$ (period $2d$) to the first octant: $(r, \mathit{swap}, \pm 1,
/// \pm 1)$ with $r \le d/4$, such that $\cos(\pi t/d)$ is the first sign times ($\sin$ if swapped,
/// else $\cos$) of $\pi r/d$, and $\sin(\pi t/d)$ the second sign times the other one.
fn octant(t: usize, d: usize) -> (usize, bool, i128, i128) {
    let mut t = t % (2 * d);
    let mut cos_sign = 1i128;
    let mut sin_sign = 1i128;
    if t > d {
        // An angle in (pi, 2 pi): cos(2 pi - a) = cos a and sin(2 pi - a) = -sin a.
        t = 2 * d - t;
        sin_sign = -1;
    }
    if t > d / 2 {
        // An angle in (pi/2, pi]: cos(pi - a) = -cos a and sin(pi - a) = sin a.
        t = d - t;
        cos_sign = -cos_sign;
    }
    let swap = if t > d / 4 {
        // An angle in (pi/4, pi/2]: cos a = sin(pi/2 - a) and sin a = cos(pi/2 - a).
        t = d / 2 - t;
        true
    } else {
        false
    };
    (t, swap, cos_sign, sin_sign)
}

/// An enclosure of $\cos \varphi$ at [`TRIG_SCALE`] for $\varphi \in \[0, \pi/4\]$.
fn taylor_cos(phi: Interval) -> Interval {
    let phi2 = imul(phi, phi);
    let mut sum = (TRIG_ONE, TRIG_ONE);
    // phi^(2n) and (2n)!
    let mut pow = (TRIG_ONE, TRIG_ONE);
    let mut fact: i128 = 1;
    for n in 1..=TAYLOR_TERMS {
        pow = imul(pow, phi2);
        let two_n = 2 * n as i128;
        fact = fact * (two_n - 1) * two_n;
        let term = (fdiv(pow.0, fact), cdiv(pow.1, fact));
        sum = if n % 2 == 1 {
            isub(sum, term)
        } else {
            iadd(sum, term)
        };
    }
    add_remainder(sum, phi2, pow, fact, 2 * TAYLOR_TERMS + 1)
}

/// An enclosure of $\sin \varphi$ at [`TRIG_SCALE`] for $\varphi \in \[0, \pi/4\]$.
fn taylor_sin(phi: Interval) -> Interval {
    let phi2 = imul(phi, phi);
    let mut sum = phi;
    // phi^(2n+1) and (2n+1)!
    let mut pow = phi;
    let mut fact: i128 = 1;
    for n in 1..=TAYLOR_TERMS {
        pow = imul(pow, phi2);
        let two_n = 2 * n as i128;
        fact = fact * two_n * (two_n + 1);
        let term = (fdiv(pow.0, fact), cdiv(pow.1, fact));
        sum = if n % 2 == 1 {
            isub(sum, term)
        } else {
            iadd(sum, term)
        };
    }
    add_remainder(sum, phi2, pow, fact, 2 * TAYLOR_TERMS + 2)
}

/// Widens the partial sum of an alternating series by the magnitude of its first omitted term,
/// which bounds the truncation error of a series whose terms decrease.
fn add_remainder(
    sum: Interval,
    phi2: Interval,
    pow: Interval,
    fact: i128,
    next_factor: usize,
) -> Interval {
    let next_pow = imul(pow, phi2);
    let next_fact = fact * (next_factor as i128) * (next_factor as i128 + 1);
    let remainder = cdiv(next_pow.1, next_fact);
    (sum.0 - remainder, sum.1 + remainder)
}

/// The interval times a sign $\pm 1$.
fn apply_sign(v: Interval, sign: i128) -> Interval {
    if sign < 0 { (-v.1, -v.0) } else { v }
}

/// The table entry of an interval at [`TRIG_SCALE`]: its ends rounded outward to the scale
/// $2^{61 - \mathit{shift}}$, the floor of their midpoint, and the distance from it to the farther
/// end, a bound on its error.
fn downscale_round(v: Interval, shift: u32) -> (i128, i128) {
    let lo = fshr(v.0, shift);
    let hi = cshr(v.1, shift);
    let entry = fdiv(lo + hi, 2);
    let error = (entry - lo).max(hi - entry);
    (entry, error)
}

/// The product of two intervals of nonnegative numbers at [`TRIG_SCALE`], rounded outward.
fn imul(a: Interval, b: Interval) -> Interval {
    debug_assert!(a.0 >= 0 && b.0 >= 0, "nonnegative intervals");
    (fshr(a.0 * b.0, TRIG_SCALE), cshr(a.1 * b.1, TRIG_SCALE))
}

fn iadd(a: Interval, b: Interval) -> Interval {
    (a.0 + b.0, a.1 + b.1)
}

fn isub(a: Interval, b: Interval) -> Interval {
    (a.0 - b.1, a.1 - b.0)
}

/// $\lfloor a/b \rfloor$ for $b \gt 0$.
fn fdiv(a: i128, b: i128) -> i128 {
    a.div_euclid(b)
}

/// $\lceil a/b \rceil$ for $b \gt 0$.
fn cdiv(a: i128, b: i128) -> i128 {
    -((-a).div_euclid(b))
}

/// $\lfloor x / 2^{sh} \rfloor$.
fn fshr(x: i128, sh: u32) -> i128 {
    x >> sh
}

/// $\lceil x / 2^{sh} \rceil$.
fn cshr(x: i128, sh: u32) -> i128 {
    -((-x) >> sh)
}

/// An enclosure of $\pi$ at [`TRIG_SCALE`] by Machin's formula $\pi = 16 \arctan(1/5) - 4
/// \arctan(1/239)$.
fn pi_enclosure() -> Interval {
    let a5 = arctan_inv(5);
    let a239 = arctan_inv(239);
    (16 * a5.0 - 4 * a239.1, 16 * a5.1 - 4 * a239.0)
}

/// An enclosure of $\arctan(1/x)$ at [`TRIG_SCALE`] by its alternating series $\sum_n (-1)^n /
/// ((2n + 1) x^{2n+1})$: each term is rounded down, and the sum is widened by one unit per term
/// summed and one more, which covers the rounding of the terms and the remainder of the series.
fn arctan_inv(x: i128) -> Interval {
    let mut sum: i128 = 0;
    // x^(2n+1)
    let mut x_pow = x;
    let x2 = x * x;
    let mut count: i128 = 0;
    let mut n: i128 = 0;
    while let Some(denominator) = (2 * n + 1).checked_mul(x_pow) {
        let term = TRIG_ONE / denominator;
        if term == 0 {
            break;
        }
        if n % 2 == 0 {
            sum += term;
        } else {
            sum -= term;
        }
        count += 1;
        n += 1;
        match x_pow.checked_mul(x2) {
            Some(v) => x_pow = v,
            None => break,
        }
    }
    let slack = count + 1;
    (sum - slack, sum + slack)
}

#[cfg(test)]
pub(crate) fn pi_for_tests() -> (i128, i128, u32) {
    let (lo, hi) = pi_enclosure();
    (lo, hi, TRIG_SCALE)
}
