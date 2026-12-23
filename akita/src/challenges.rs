//! Akita's fold challenges (paper, Sections 3.2 and 10.1, App. H and L.3): sparse signed elements
//! of $\mathcal R_d = \mathbb Z\[X\]/(X^d + 1)$, read in $\mathcal R_q$, with fixed numbers of
//! coefficients of magnitude 1 and 2, drawn uniformly from kafes-sampling's SHAKE128 streams, the
//! integer operator-norm filter of App. H.1, and the exact sizes of the families with the
//! certified floors of the filtered ones (Table 12).
//!
//! **Families** ([`Family`]). A family at ring degree $d$ is fixed by the numbers $n_1$ and $n_2$ of
//! coefficients $\pm 1$ and $\pm 2$: it has $s = n_1 + n_2 \le d$ nonzero coefficients, $\omega =
//! \lVert c \rVert_1 = n_1 + 2 n_2$ and $\lVert c \rVert_\infty = 2$ if $n_2 > 0$, else 1. A
//! challenge is a uniform $s$-subset of the positions, a uniform partition of it into the blocks of
//! the two magnitudes, and independent uniform signs (Section 3.2), so that
//! $$|C| = \binom{d}{s} \binom{s}{n_2} 2^s$$
//! ([`Family::size`], an exact big integer). The families of the paper and the reference:
//!
//! | constant | $d$ | $(n_1, n_2)$ | $\log_2 \lvert C \rvert$ | use |
//! |---|---|---|---|---|
//! | [`D64`] | 64 | (31, 10) | 128.088 | the 64-dimensional subring of the packing folds (Section 13.2) |
//! | [`D64_L2`] | 64 | (31, 11) | 130.152 | Table 12, filtered at $\Gamma = 18$ |
//! | [`D128`] | 128 | (31, 0) | 129.621 | the 128-dimensional family (Section 13.2), and Table 12 filtered at $\Gamma = 13$ |
//! | [`D256`] | 256 | (23, 0) | 131.078 | the reference's ladder |
//! | [`D512`] | 512 | (19, 0) | 132.757 | the reference's ladder |
//! | [`D1024`] | 1024 | (16, 0) | 131.580 | the reference's ladder |
//! | [`D2048`] | 2048 | (14, 0) | 131.593 | the reference's ladder |
//!
//! The ladder is the reference's `PRODUCTION_FOLD_CHALLENGE_LADDER` (`akita-challenges`,
//! `src/config.rs` at `c0cb822f`). The logarithms are those of the exact sizes, which the tests pin.
//! A difference of two challenges has $\ell_\infty$ norm at most 4, so for $q = p_{32}$ (two
//! irreducible factors of $X^d + 1$) every nonzero difference is invertible, as $4 \lt
//! q^{1/2}/\sqrt 2$ (Section 3.2, after Lyubashevsky and Seiler).
//!
//! **Sampling** ([`Family::draw`], [`draw_coordinates`]). One draw, with exact uniform integers
//! (kafes-sampling's `uniform_below`, one 64-bit word per try, Section 3.2 and App. L.3):
//! 1. a partial Fisher-Yates shuffle of $(0, \dots, d - 1)$: for $i = 0, \dots, s - 1$, $j = i +
//!    u_i$ with $u_i$ uniform in $\[0, d - i)$, and swap entries $i$ and $j$. The first $s$ entries
//!    are a uniform ordered $s$-tuple of distinct positions $p_0, \dots, p_{s-1}$,
//! 2. $s$ signs, each uniform in $\lbrace 0, 1 \rbrace$, $\sigma_0, \dots, \sigma_{s-1}$,
//! 3. $c_{p_i} = (-1)^{\sigma_i}$ for $i \lt n_1$ and $c_{p_i} = 2 (-1)^{\sigma_i}$ for $n_1 \le i
//!    \lt s$, every other coefficient zero.
//!
//! Each challenge is reached by exactly $n_1!\, n_2!$ of the $2^s d!/(d - s)!$ equally likely
//! sequences of draws, so the draw is uniform on $C$ (the tests enumerate every sequence for small
//! families). The fold challenges of one seed ([`draw_coordinates`]) give coordinate $u$ its own
//! stream, kafes-sampling's `ShakePrg` on (seed, [`DOMAIN`], $u$), and draw from it until the filter
//! accepts, at most [`DRAW_LIMIT`] times (the paper's Lemma 10.1, with the reference's limit). No
//! stream depends on another, so the coordinates do not depend on the number of threads.
//!
//! **Filter** ([`Filter`], App. H.1). For $\rho(c) = \lVert c \rVert_{\mathrm{mul},2} = \max_k
//! |c(\zeta_k)|$, $\zeta_k = e^{(2k+1)\pi i/d}$, the predicate accepts only challenges with $\rho(c)
//! \le \Gamma$, in integer arithmetic only: with integer tables $C\[t\]$ and $S\[t\]$, $t \lt 2d$, within
//! $\varepsilon$ of $2^\nu \cos(\pi t/d)$ and $2^\nu \sin(\pi t/d)$, $R_k = \sum_j c_j C\[(2k+1) j
//! \bmod 2d\]$, $I_k = \sum_j c_j S\[(2k+1) j \bmod 2d\]$ and $r = \lVert c \rVert_1 \varepsilon$, it
//! accepts iff
//! $$U_k = R_k^2 + I_k^2 + 2(|R_k| + |I_k|) r + 2 r^2 \le \Gamma^2 2^{2\nu}$$
//! for $k = 0, \dots, d/2 - 1$, one frequency of each conjugate pair (Eq. (288)). By Theorem H.1,
//! $\lbrace \rho(c) \lt \tau_\Gamma \rbrace \subseteq C^{\mathrm{acc}} \subseteq \lbrace \rho(c)
//! \le \Gamma \rbrace$ with $\tau_\Gamma = \Gamma - h/2^\nu$ for any integer $h$ with $h^2 \gt 8
//! r^2$ and $h \lt 2^\nu \Gamma$ (Eq. (289)). The tables are built in exact integer interval
//! arithmetic: $\pi$ by Machin's formula, reduction to the first octant, alternating Taylor series
//! with their remainders, and outward rounding (App. H.1), by a port of the reference's
//! construction, which gives an error bound of 1 at $\nu = 48$ for every $d$ from 4 to 2048.
//!
//! **Deviation from the reference.** The predicate takes the paper's $\varepsilon = 4$ (App. H.3),
//! as the certificates of Table 12 do. The reference's predicate takes the bound that its table
//! construction computes, 1. As $U_k$ grows with $r$, the reference accepts every challenge that
//! this predicate accepts, and a challenge that only the reference accepts has some
//! $|c(\zeta_k)|$ within $5 \sqrt 2\, \omega / 2^\nu$ (below $2^{-39}$ for both certified
//! families) of $\Gamma$. Both satisfy Theorem H.1 with the paper's $h$ (as $h^2 \gt 8 (4\omega)^2
//! \ge 8 \omega^2$), so the floors below hold for both. The challenges are not those of the
//! reference anyway: the streams are kafes'.
//!
//! **Certified floors** ([`Certified`], App. H.2 and H.3). For the two filtered families of Table
//! 12 the paper certifies $\Pr_{c \in C_0}\[\rho(c) \lt \tau_\Gamma\] \ge p_0 = 1 - (d/2) q_1^\star$
//! with exact rationals $q_1^\star$ from spectral moments, so that $|C^{\mathrm{acc}}| \ge |C_0|
//! p_0$:
//!
//! | family | $\Gamma$ | $h$ | $q_1^\star$ | $p_0$ | $\log_2 \lvert C_0 \rvert$ | $\log_2 \lceil \lvert C_0 \rvert p_0 \rceil$ |
//! |---|---|---|---|---|---|---|
//! | [`D64_L2_FILTERED`] | 18 | 600 | 0.02390904 | 0.23491065 | 130.152 | 128.062439 |
//! | [`D128_FILTERED`] | 13 | 351 | 0.00812072 | 0.48027391 | 129.621 | 128.563317 |
//!
//! The exact $p_0$ are those of the paper's certificate data, as the reference ships them
//! (`scripts/operator_norm/d64/cert_d64_a31_b11_gamma18.json` and
//! `scripts/operator_norm/d128/cert_d128_w31_gamma13.json` at `c0cb822f`), and
//! [`Certified::accepted_floor`] is $\lceil |C_0| p_0 \rceil$ exactly. These certificates were not
//! re-derived here: the tests check that the data give the figures of Table 12, not the moments or
//! the polynomial behind $q_1^\star$.

mod norm;

pub(crate) use norm::Filter;

use crate::{Error, Result};
use kafes_math::par::prelude::*;
use kafes_sampling::ShakePrg;
use kafes_sampling::uniform::uniform_below;
use num_bigint::BigUint;
use num_traits::One;
use rand::Rng;

/// The domain of the streams that fold challenges are drawn from.
pub(crate) const DOMAIN: &[u8] = b"kafes-akita/v1/fold-challenge";

/// The draws of one coordinate before the sampler gives up (the reference's limit). With a filter
/// that accepts a fraction $p$ of the family, all of them fail with probability $(1 - p)^{4096}$,
/// below $2^{-1500}$ for both certified filters.
pub(crate) const DRAW_LIMIT: usize = 4096;

/// The largest ring degree of a family: kafes-math's rings go to 4096.
pub(crate) const MAX_RING_DEGREE: usize = 4096;

/// A source of exact uniform integers: kafes-sampling's `uniform_below` on a stream
/// ([`FromRng`]), or, in the tests, an enumeration of every sequence of draws.
pub(crate) trait Draw {
    /// A uniform integer in $\[0, n)$, for $n \ge 1$.
    ///
    /// # Errors
    /// A sampling error.
    fn below(&mut self, n: u64) -> Result<u64>;
}

/// The draws of kafes-sampling's `uniform_below` on an RNG.
pub(crate) struct FromRng<'a, R: ?Sized>(pub(crate) &'a mut R);

impl<R: Rng + ?Sized> Draw for FromRng<'_, R> {
    fn below(&mut self, n: u64) -> Result<u64> {
        Ok(uniform_below(self.0, n)?)
    }
}

/// A family of sparse signed challenges in $\mathcal R_d$: exactly $n_1$ coefficients $\pm 1$ and
/// $n_2$ coefficients $\pm 2$, the rest zero, drawn uniformly (paper, Section 3.2).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Family {
    d: usize,
    ones: usize,
    twos: usize,
}

/// $d = 16$, $(n_1, n_2) = (8, 4)$, $|C| \approx 2^{31.781}$: a small family for the challenge
/// subrings of the tests' packing folds, chosen for speed, with no security claim.
#[cfg(test)]
pub(crate) const D16: Family = Family {
    d: 16,
    ones: 8,
    twos: 4,
};

/// $d = 64$, $(n_1, n_2) = (31, 10)$: the subring family of the packing folds (paper, Section 13.2),
/// $|C| \approx 2^{128.088}$.
pub const D64: Family = Family {
    d: 64,
    ones: 31,
    twos: 10,
};

/// $d = 64$, $(n_1, n_2) = (31, 11)$: the base family of the filter of Table 12 at $\Gamma = 18$,
/// $|C_0| \approx 2^{130.152}$.
pub const D64_L2: Family = Family {
    d: 64,
    ones: 31,
    twos: 11,
};

/// $d = 128$, $(n_1, n_2) = (31, 0)$: the 128-dimensional family (Section 13.2) and the base family
/// of the filter of Table 12 at $\Gamma = 13$, $|C| \approx 2^{129.621}$.
pub const D128: Family = Family {
    d: 128,
    ones: 31,
    twos: 0,
};

/// $d = 256$, $(n_1, n_2) = (23, 0)$, $|C| \approx 2^{131.078}$ (the reference's ladder).
pub const D256: Family = Family {
    d: 256,
    ones: 23,
    twos: 0,
};

/// $d = 512$, $(n_1, n_2) = (19, 0)$, $|C| \approx 2^{132.757}$ (the reference's ladder).
pub const D512: Family = Family {
    d: 512,
    ones: 19,
    twos: 0,
};

/// $d = 1024$, $(n_1, n_2) = (16, 0)$, $|C| \approx 2^{131.580}$ (the reference's ladder).
pub const D1024: Family = Family {
    d: 1024,
    ones: 16,
    twos: 0,
};

/// $d = 2048$, $(n_1, n_2) = (14, 0)$, $|C| \approx 2^{131.593}$ (the reference's ladder).
pub const D2048: Family = Family {
    d: 2048,
    ones: 14,
    twos: 0,
};

/// $\binom{n}{k}$, exactly.
fn binomial(n: usize, k: usize) -> BigUint {
    let k = k.min(n - k);
    (0..k).fold(BigUint::one(), |acc, i| acc * (n - i) / (i + 1))
}

impl Family {
    /// The family with `ones` coefficients $\pm 1$ and `twos` coefficients $\pm 2$ at ring degree
    /// `d`.
    ///
    /// # Errors
    /// [`Error::Parameter`] unless $d$ is a power of two in $\[4, 4096\]$ and $1 \le n_1 + n_2 \le d$.
    pub fn new(d: usize, ones: usize, twos: usize) -> Result<Self> {
        if !d.is_power_of_two() || !(4..=MAX_RING_DEGREE).contains(&d) {
            return Err(Error::Parameter(format!(
                "a challenge ring degree of {d} is not a power of two in [4, {MAX_RING_DEGREE}]"
            )));
        }
        if ones.saturating_add(twos) == 0 || ones.saturating_add(twos) > d {
            return Err(Error::Parameter(format!(
                "{ones} + {twos} nonzero coefficients do not fit a challenge of degree {d}"
            )));
        }
        Ok(Self { d, ones, twos })
    }

    /// The ring degree $d$.
    pub fn degree(&self) -> usize {
        self.d
    }

    /// $n_1$, the coefficients $\pm 1$.
    pub fn ones(&self) -> usize {
        self.ones
    }

    /// $n_2$, the coefficients $\pm 2$.
    pub fn twos(&self) -> usize {
        self.twos
    }

    /// $s = n_1 + n_2$, the nonzero coefficients.
    pub fn weight(&self) -> usize {
        self.ones + self.twos
    }

    /// $\omega = \lVert c \rVert_1 = n_1 + 2 n_2$, the same for every member.
    pub fn l1(&self) -> u64 {
        (self.ones + 2 * self.twos) as u64
    }

    /// $\lVert c \rVert_\infty$, the same for every member: 2 if $n_2 > 0$, else 1.
    pub fn linf(&self) -> u64 {
        if self.twos > 0 { 2 } else { 1 }
    }

    /// $|C| = \binom{d}{s} \binom{s}{n_2} 2^s$, exactly (Section 3.2).
    // For the parameter rule, which is not written yet: the certified floors and the tests read it.
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) fn size(&self) -> BigUint {
        let s = self.weight();
        (binomial(self.d, s) * binomial(s, self.twos)) << s
    }

    /// Whether `c` is a member: $d$ coefficients, exactly $n_1$ of them $\pm 1$, $n_2$ of them $\pm
    /// 2$, the rest zero.
    #[cfg(test)]
    pub(crate) fn contains(&self, c: &[i64]) -> bool {
        c.len() == self.d
            && c.iter().all(|x| x.unsigned_abs() <= 2)
            && c.iter().filter(|x| x.unsigned_abs() == 1).count() == self.ones
            && c.iter().filter(|x| x.unsigned_abs() == 2).count() == self.twos
    }

    /// One uniform member, its $d$ coefficients, by the draws of the module documentation.
    ///
    /// # Errors
    /// A sampling error of the source.
    pub(crate) fn draw<D: Draw>(&self, draw: &mut D) -> Result<Vec<i64>> {
        let s = self.weight();
        let mut permutation: Vec<usize> = (0..self.d).collect();
        for i in 0..s {
            let j = i + draw.below((self.d - i) as u64)? as usize;
            permutation.swap(i, j);
        }
        let mut c = vec![0i64; self.d];
        for (i, position) in permutation[..s].iter().enumerate() {
            let magnitude = if i < self.ones { 1 } else { 2 };
            c[*position] = if draw.below(2)? == 1 {
                -magnitude
            } else {
                magnitude
            };
        }
        Ok(c)
    }
}

/// The bytes that name a family and its filter in the transcript: $d$, $n_1$ and $n_2$ as
/// little-endian 64-bit words, then a zero byte without a filter, or a one byte and the filter's
/// $\Gamma$, $\nu$ and $\varepsilon$ as little-endian 64-bit words.
pub(crate) fn descriptor(family: &Family, filter: Option<&Filter>) -> Vec<u8> {
    let mut out = Vec::with_capacity(49);
    for word in [family.d, family.ones, family.twos] {
        out.extend_from_slice(&(word as u64).to_le_bytes());
    }
    match filter {
        None => out.push(0),
        Some(f) => {
            out.push(1);
            for word in [f.threshold(), u64::from(f.precision()), f.epsilon()] {
                out.extend_from_slice(&word.to_le_bytes());
            }
        }
    }
    out
}

/// Coordinate `u` of the fold challenges of `seed`: draws from the stream of kafes-sampling's
/// `ShakePrg` on (`seed`, [`DOMAIN`], `u`) until `filter`, if any, accepts, at most [`DRAW_LIMIT`]
/// times.
///
/// # Errors
/// [`Error::ChallengeLimit`] if every draw fails the filter, or a sampling error.
pub(crate) fn draw_coordinate(
    seed: &[u8; 32],
    family: &Family,
    filter: Option<&Filter>,
    u: u64,
) -> Result<Vec<i64>> {
    let mut prg = ShakePrg::new(seed, DOMAIN, u);
    let mut source = FromRng(&mut prg);
    for _ in 0..DRAW_LIMIT {
        let c = family.draw(&mut source)?;
        match filter {
            None => return Ok(c),
            Some(f) => {
                if f.accepts(&c)? {
                    return Ok(c);
                }
            }
        }
    }
    Err(Error::ChallengeLimit(u))
}

/// The `count` coordinates of the fold challenges of `seed` ([`draw_coordinate`] for $u = 0, \dots,
/// \mathit{count} - 1$), on Rayon's threads.
///
/// # Errors
/// [`Error::Parameter`] for a filter of another ring degree than the family's, or an error of
/// [`draw_coordinate`].
pub(crate) fn draw_coordinates(
    seed: &[u8; 32],
    family: &Family,
    filter: Option<&Filter>,
    count: usize,
) -> Result<Vec<Vec<i64>>> {
    if let Some(f) = filter
        && f.degree() != family.degree()
    {
        return Err(Error::Parameter(format!(
            "a filter of ring degree {} for a family of degree {}",
            f.degree(),
            family.degree()
        )));
    }
    (0..count)
        .into_par_iter()
        .with_min_len(8)
        .map(|u| draw_coordinate(seed, family, filter, u as u64))
        .collect()
}

/// A filtered family with its certificate from the paper's Table 12 (App. H.2 and H.3): the base
/// family, the filter's $\Gamma$, $\nu$ and $\varepsilon$, the margin $h$ of Eq. (289) and the
/// exact $p_0$ (module documentation).
// The filter and its certificates serve the Euclidean route, which is not written yet: only the
// tests use them so far.
#[cfg_attr(not(test), allow(dead_code))]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Certified {
    /// The base family $C_0$.
    pub(crate) family: Family,
    /// $\Gamma$, the threshold on $\rho(c)$.
    pub(crate) threshold: u64,
    /// $\nu$, the precision of the tables.
    pub(crate) precision: u32,
    /// $\varepsilon$, the error bound of the tables that the predicate takes.
    pub(crate) epsilon: u64,
    /// $h$, with $\tau_\Gamma = \Gamma - h / 2^\nu$.
    pub(crate) margin: u64,
    /// $p_0$, numerator and denominator in decimal, in lowest terms.
    p0: (&'static str, &'static str),
}

/// The filter of Table 12 at $d = 64$: [`D64_L2`] at $\Gamma = 18$, $\nu = 48$, $\varepsilon = 4$,
/// $h = 600$, $p_0 \approx 0.23491065$, so $|C^{\mathrm{acc}}| \ge 2^{128.062439}$.
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) const D64_L2_FILTERED: Certified = Certified {
    family: D64_L2,
    threshold: 18,
    precision: 48,
    epsilon: 4,
    margin: 600,
    p0: (
        "395034522883177010644795419427449629821334887933143832095182437837360415091609701043860418006919606612147275605263845077835591257",
        "1681637318810762621397239058762863442154268760522624032259415929565027818762433334439409543184798985374212724335307550778982400000",
    ),
};

/// The filter of Table 12 at $d = 128$: [`D128`] at $\Gamma = 13$, $\nu = 48$, $\varepsilon = 4$,
/// $h = 351$, $p_0 \approx 0.48027391$, so $|C^{\mathrm{acc}}| \ge 2^{128.563317}$.
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) const D128_FILTERED: Certified = Certified {
    family: D128,
    threshold: 13,
    precision: 48,
    epsilon: 4,
    margin: 351,
    p0: (
        "486519574071612178439762976887788593708925299394325740459288285620993783398013295420649774133741215628957339648946512014661626625513207688175270149377116416998325073961060611659330297",
        "1013004384930130687694091318709836561398952953290363230698629587308068629995313714207568682736852011836542686972059396012386050206992870987463622987078066966989874839179755520000000000",
    ),
};

#[cfg_attr(not(test), allow(dead_code))]
impl Certified {
    /// The filter of the certificate.
    ///
    /// # Errors
    /// As [`Filter::new`] (none for the two certificates).
    pub(crate) fn filter(&self) -> Result<Filter> {
        Filter::new(
            self.family.degree(),
            self.precision,
            self.epsilon,
            self.threshold,
            self.family.l1(),
        )
    }

    /// $p_0$ as (numerator, denominator).
    pub(crate) fn p0(&self) -> (BigUint, BigUint) {
        let parse = |s: &str| {
            s.parse::<BigUint>()
                .expect("the certificate's p0 is written in decimal")
        };
        (parse(self.p0.0), parse(self.p0.1))
    }

    /// $\lceil |C_0| p_0 \rceil$, a lower bound on the size of the accepted family (Theorem H.2 with
    /// the left inclusion of Theorem H.1).
    pub(crate) fn accepted_floor(&self) -> BigUint {
        let (numerator, denominator) = self.p0();
        let product = self.family.size() * numerator;
        (product + &denominator - 1u32) / denominator
    }

    /// The conditions of Eq. (289) on the margin $h$: $h^2 \gt 8 r^2$ for $r = \omega
    /// \varepsilon$, and $h \lt 2^\nu \Gamma$, so that $\tau_\Gamma \gt 0$ and every challenge with
    /// $\rho(c) \lt \tau_\Gamma$ passes the filter (Theorem H.1).
    pub(crate) fn margin_holds(&self) -> bool {
        let r = u128::from(self.family.l1()) * u128::from(self.epsilon);
        let h = u128::from(self.margin);
        h * h > 8 * r * r && h < (u128::from(self.threshold) << self.precision)
    }
}

#[cfg(test)]
mod tests;
