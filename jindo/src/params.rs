//! The parameters of the scheme: [`Choices`] holds the explicit values, [`JindoParams`] checks
//! every relation between them and derives the bounds, the ranges of the encodings and a digest.
//!
//! **Values.** The field $\mathbb Z_p$, $p = b^k + 1$ ([`Choices::b`], [`Choices::k`]), the ring
//! degree $d$, so $\gamma = n_1 = d/k$ slots per ring element, the shape $m_0, m_1, n_0$ of a
//! committed polynomial of $N = m_0 m_1 n_0 n_1 = 2^D$ coefficients, the ranks $\mu$ (inner
//! Module-SIS), $\kappa$ (outer Module-SIS) and $\nu$ (Module-LWE), the NTT primes of $q$ and of
//! $q_o$, the rounding divisors $B_t = 2^t$ and $B_u = 2^u$, the bound $B_\chi$ of the commitment
//! randomness (uniform on $[-B_\chi, B_\chi]$), the weight $w$ of the challenges (uniform ternary
//! of weight exactly $w$, so $B_C = w$), the width $\sigma$ of the masks, $\ln M = a/c$, the
//! maximum number of attempts of $\Pi_{\mathrm{Agg}}$ and the largest batch $L$.
//!
//! **Bounds** ([`Bounds`]), the paper's Theorems 3, 5 and 6 and Corollary 1 with $m_0 L$ in place
//! of $m_0$ for a batch of $L$ polynomials (Appendix C), each an integer at least the real value
//! (every term $x \sqrt n$ is rounded up on its own):
//! - $B = b \sqrt{(m_1+1)d} + B_\chi \sqrt{(\mu+\nu)d} + B_t \sqrt{\mu d}$ and $B_o = (q/B_t)
//!   \sqrt{\mu n_0 d} + B_u \sqrt{\kappa d}$ for an honest commitment, column by column,
//! - $\underline B = m_0 L w B + \sigma(\sqrt{2(m_1+1)d} + \sqrt{2(\mu+\nu)d}) + B_t \sqrt{\mu d}$
//!   and $\underline B_o = m_0 L w B_o + B_u \sqrt{\kappa d} + (q/B_t) \sqrt{\mu n_0 d}$ after
//!   $\Pi_{\mathrm{Agg}}$,
//! - $\bar B = n_0 w \underline B$ and $\bar B_o = \underline B_o$, the verifier's bounds (lines 7
//!   and 8 of Fig. 7),
//! - the extracted bounds $B' = 8 w \bar B$, $B'_o = 2 \bar B_o$, $B'_c = 4 w^2$ and $B'_\alpha =
//!   2w$ (Theorems 5 and 6 composed, which is Corollary 1 with $\sigma$ left as it is), and the
//!   Module-SIS bounds of binding (Theorem 1) for that extracted relation, $2 B'_\alpha B'_c B'$
//!   for $[\mathbf A \mid \mathbf B' \mid \mathbf I_\mu]$ over $q$ and $2 B'_\alpha B'_o$ for
//!   $[\mathbf D \mid \mathbf I_\kappa]$ over $q_o$, both Euclidean.
//!
//! Every bound on several vectors bounds the sum of their Euclidean norms, as the paper's Fig. 3
//! and 7 do, and the verifier and the relaxed opening check those sums exactly (`crate::pcs`,
//! "Verifier"). That is what the Module-SIS bounds need: binding solves Module-SIS for
//! $[\mathbf A \mid \mathbf B' \mid \mathbf I_\mu]$, in which the identity block of $\mathbf B
//! = [\mathbf B' \mid \mathbf I_\mu]$ and the one that $\mathbf h$ multiplies merge, with the
//! vector $(\mathbf f, \mathbf r_1, \mathbf r_2 - \mathbf h)$ of norm at most $\lVert \mathbf f
//! \rVert_2 + \lVert \mathbf r \rVert_2 + \lVert \mathbf h \rVert_2$. A bound on the norm of the
//! concatenation $(\mathbf f, \mathbf r, \mathbf h)$ would let that vector reach $\sqrt 2$ times
//! the bound.
//!
//! **Hiding errors.** [`JindoParams::restart_error_bits`] bounds the statistical error of the
//! restart of the attempts of $\Pi_{\mathrm{Agg}}$ whose mask has a column above its norm of
//! Lemma 1 (`crate::pcs`, "Hiding", which lists the other errors).
//!
//! **Relations** that [`JindoParams::new`] checks, besides the shapes:
//! - $p$ prime of 128 to 1024 bits, $d$ a power of two from 64 to 4096 that $k$ divides, $m_0,
//!   m_1, n_0$ powers of two,
//! - $\sigma$ a multiple of 16 of at most $2^{58}$ (kafes-sampling's `WideGaussian`), and large
//!   enough for $M$: $\ln M \ge 14 T/\sigma + T^2/(2\sigma^2)$ (Lemma 2.14 of Lyubashevsky, Nguyen
//!   and Plançon, ePrint 2022/284, the paper's Lemma 2 with $\sigma = \gamma T$), where
//!   $T^2 = n_0 (m_0 L w)^2 ((m_1+1) d b^2 + (\mu+\nu) d B_\chi^2)$ bounds the squared norm of the
//!   secret part that $\mathsf{Rej}$ sees,
//! - the honest $\mathbf h$ and $\mathbf s$ never wrap: $(m_0 L w + 1) n_0 w B_t < q$ and
//!   $(m_0 L w + 1) B_u < q_o$, so the centered residues of lines 5 and 6 of Fig. 7 are the
//!   integer combinations of the rounding errors,
//! - $q_o > 2 T_\infty$ for the largest $T_\infty$ of $\lfloor x / B_t \rceil$ over $q$, so a
//!   commitment's $\hat{\mathbf t}$ is its own centered residue modulo $q_o$,
//! - the Module-SIS bounds lie below their moduli, $2 B'_\alpha B'_c B' < q$ and $2 B'_\alpha
//!   B'_o < q_o$, without which no commitment binds (a necessary condition, not a level),
//! - the integers of the protocol fit their types: the masked entries below $2^{63}$, every
//!   range of an encoding below $2^{125}$, and the sums of the rejection in 128 bits,
//! - the exact products of line 9 have a covering basis of at most 8 of kafes-math's NTT primes.
//!
//! **Levels** ([`Security`], [`JindoParams::derive`]) are a stub in this version: the sets of 100
//! and 128 bits come from Lattice Estimator runs that are not done yet.

use crate::bits;
use crate::error::{Error, Result};
use crate::rns::{self, MAX_PRIMES, MIN_DEGREE, Ring};
use crate::zp::Zp;
use kafes_math::ntt::{MAX_DEGREE, NTT_PRIMES};
use kafes_sampling::gauss::WideGaussian;
use kafes_sampling::l1ball::count_sparse;
use kafes_transcript::Transcript;
use num_bigint::BigUint;
use num_traits::One;

/// The transcript domain of the parameter digest ([`JindoParams::digest`]).
pub const DOMAIN_PARAMS: &[u8] = b"kafes-jindo/v1/params";

/// The largest rank $\mu$, $\kappa$ or $\nu$ and the largest $m_0$, $m_1$ and $n_0$.
pub const MAX_RANK: usize = 1 << 12;

/// The largest number of coefficients $N$ of a committed polynomial.
pub const MAX_LEN: u64 = 1 << 32;

/// The largest batch $L$ and the largest number of attempts, both written in two bytes.
pub const MAX_COUNT: u32 = u16::MAX as u32;

/// The ranges of the encodings stay below $2^{125}$, so that twice a range and the sums of the
/// protocol fit `i128`.
const MAX_RANGE_BITS: u64 = 125;

/// The explicit values of a parameter set (module documentation). [`JindoParams::new`] checks
/// them.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Choices {
    /// The base $b$ of $p = b^k + 1$, even.
    pub b: u64,
    /// The number of digits $k$ of $p = b^k + 1$, a power of two.
    pub k: u32,
    /// The ring degree $d$, a power of two from 64 to 4096 that $k$ divides.
    pub d: usize,
    /// The number $m_0$ of sub-polynomials, a power of two.
    pub m0: usize,
    /// The number $m_1$ of rows of a sub-polynomial's matrix, without the blinding row.
    pub m1: usize,
    /// The number $n_0$ of columns.
    pub n0: usize,
    /// The inner Module-SIS rank $\mu$, the height of $\mathbf A$ and $\mathbf B$.
    pub mu: usize,
    /// The outer Module-SIS rank $\kappa$, the height of $\mathbf D$.
    pub kappa: usize,
    /// The Module-LWE rank $\nu$, the width of $\mathbf B'$.
    pub nu: usize,
    /// The NTT primes of $q$: distinct primes $\equiv 1 \pmod{2d}$ below $2^{62}$, one to eight.
    pub q: Vec<u64>,
    /// The NTT primes of $q_o$, as those of $q$.
    pub q_o: Vec<u64>,
    /// $t$ of $B_t = 2^t$, at most 63.
    pub log_bt: u32,
    /// $u$ of $B_u = 2^u$, at most 63.
    pub log_bu: u32,
    /// $B_\chi$: the commitment randomness is uniform on $[-B_\chi, B_\chi]$.
    pub chi: u64,
    /// The weight $w$ of the challenges $\alpha$ and $\mathbf c$: exactly $w$ coefficients of
    /// $\pm 1$.
    pub weight: u64,
    /// The width $\sigma$ of the masks $D_\sigma$, a multiple of 16 of at most $2^{58}$.
    pub sigma: u64,
    /// $\ln M = a/c$ as `(a, c)`.
    pub log_m: (u64, u64),
    /// The maximum number of attempts of $\Pi_{\mathrm{Agg}}$, at least 1.
    pub attempts: u32,
    /// The largest batch $L$ of polynomials opened at one point, at least 1.
    pub batch: usize,
}

/// The bounds of the module documentation, as integers at least their real values.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Bounds {
    /// $B$, the bound of $\lVert \hat{\mathbf f}^*_k \rVert_2 + \lVert \mathbf r_k \rVert_2 +
    /// \lVert \mathbf h_k \rVert_2$ for a column of an honest commitment (Theorem 3).
    pub commit: BigUint,
    /// $B_o$, the bound of $\lVert \mathbf s \rVert_2 + \lVert \hat{\mathbf t} \rVert_2$ for an
    /// honest commitment (Theorem 3).
    pub commit_o: BigUint,
    /// $\underline B$, a column after $\Pi_{\mathrm{Agg}}$ (Theorem 5).
    pub agg: BigUint,
    /// $\underline B_o$ (Theorem 5).
    pub agg_o: BigUint,
    /// $\bar B$, the bound of line 7 of Fig. 7 on $\lVert \mathbf f^* \rVert_2 + \lVert \mathbf r
    /// \rVert_2 + \lVert \mathbf h \rVert_2$ (Theorem 6).
    pub quad: BigUint,
    /// $\bar B_o$, the bound of line 8 of Fig. 7 on $\lVert \mathbf s \rVert_2 + \lVert
    /// \hat{\mathbf t} \rVert_2$ (Theorem 6).
    pub quad_o: BigUint,
    /// $B' = 8 w \bar B$, extracted (Corollary 1).
    pub extracted: BigUint,
    /// $B'_o = 2 \bar B_o$, extracted.
    pub extracted_o: BigUint,
    /// $B'_c = 4 w^2$, extracted.
    pub extracted_c: BigUint,
    /// $B'_\alpha = 2 w$, extracted.
    pub extracted_alpha: BigUint,
    /// $2 B'_\alpha B'_c B'$, the Euclidean Module-SIS bound of binding (Theorem 1) for the
    /// extracted relation, of $[\mathbf A \mid \mathbf B' \mid \mathbf I_\mu]$ over $q$.
    pub sis_inner: BigUint,
    /// $2 B'_\alpha B'_o$, the Euclidean Module-SIS bound of binding (Theorem 1) for the
    /// extracted relation, of $[\mathbf D \mid \mathbf I_\kappa]$ over $q_o$.
    pub sis_outer: BigUint,
    /// $T^2$, the bound on the squared norm of the secret part that $\mathsf{Rej}$ sees.
    pub rejection_sq: BigUint,
}

/// The ranges of the integers of commitments and proofs: every coefficient has absolute value
/// at most its range, which the encodings check.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Ranges {
    /// $\hat{\mathbf u}$ of a commitment and $\hat{\mathbf u}_{m_0}$: the largest $\lvert \lfloor
    /// x / B_u \rceil \rvert$ for $\lvert x \rvert < q_o / 2$.
    pub u: u128,
    /// $\hat{\mathbf t}$ of one commitment: the largest $\lvert \lfloor x / B_t \rceil \rvert$ for
    /// $\lvert x \rvert < q/2$.
    pub t: u128,
    /// The aggregated $\hat{\mathbf t}$ of a proof: $(m_0 L w + 1)$ times [`Ranges::t`].
    pub t_agg: u128,
    /// A mask coefficient: below the strict bound of `WideGaussian`.
    pub mask: u64,
    /// An entry of the aggregated masked $\hat{\mathbf F}^*$: $m_0 L w b$ plus [`Ranges::mask`].
    pub f_entry: u64,
    /// An entry of the aggregated masked $\mathbf R$: $m_0 L w B_\chi$ plus [`Ranges::mask`].
    pub r_entry: u64,
    /// $\mathbf z$: $(m_1 + 1) k (b - 1)$ times [`Ranges::f_entry`], as
    /// $\lVert \mathrm{Ecd}(x) \rVert_1 \le k(b-1)$ for a scalar $x$.
    pub z: u128,
    /// $\mathbf f^* = \hat{\mathbf F}^* \mathbf c$: $n_0 w$ times [`Ranges::f_entry`].
    pub f: u128,
    /// $\mathbf r = \mathbf R \mathbf c$: $n_0 w$ times [`Ranges::r_entry`].
    pub r: u128,
}

/// A parameter set whose relations hold (module documentation), with its derived quantities.
#[derive(Clone, Debug)]
pub struct JindoParams {
    choices: Choices,
    field: Zp,
    gamma: usize,
    vars: usize,
    q: BigUint,
    q_o: BigUint,
    bounds: Bounds,
    ranges: Ranges,
    consistency: BigUint,
    challenges: BigUint,
    restart_bits: u32,
    digest: [u8; 32],
}

/// A lower bound on $\log_2(e/2) = \log_2 e - 1 = 0.442695040888963\ldots$, as the fraction
/// $4426950408 / 10^{10}$.
const LOG2_E_HALF: (u128, u128) = (4_426_950_408, 10_000_000_000);

/// $\lceil \log_2 n \rceil$ for $n \ge 1$.
fn ceil_log2(n: u64) -> u32 {
    if n <= 1 {
        0
    } else {
        u64::BITS - (n - 1).leading_zeros()
    }
}

/// $\lceil \sqrt n \rceil$.
fn ceil_sqrt(n: &BigUint) -> BigUint {
    let r = n.sqrt();
    if &r * &r == *n { r } else { r + 1u32 }
}

/// $\lceil x \sqrt n \rceil$ for integers $x, n \ge 0$.
fn times_root(x: &BigUint, n: u64) -> BigUint {
    ceil_sqrt(&(x * x * n))
}

/// The largest $\lvert \lfloor x / 2^k \rceil \rvert$ for the centered residues $x$ modulo an
/// odd $Q$: $\lfloor ((Q-1)/2 + 2^{k-1}) / 2^k \rfloor$, and $(Q-1)/2$ for $k = 0$ (the rounding of
/// `crate::rns` subtracts a remainder of at most $2^{k-1}$ in absolute value).
fn round_bound(q: &BigUint, k: u32) -> BigUint {
    let half = (q - 1u32) >> 1;
    if k == 0 {
        half
    } else {
        (half + (BigUint::one() << (k - 1))) >> k
    }
}

fn parameter(message: String) -> Error {
    Error::Parameter(message)
}

/// The value of a bound that must fit the given bits, as a `u128`.
fn fits(name: &str, value: &BigUint, bits: u64) -> Result<u128> {
    if value.bits() > bits {
        return Err(parameter(format!(
            "{name} has {} bits, more than {bits}",
            value.bits()
        )));
    }
    let digits = value.to_u64_digits();
    Ok(match digits.as_slice() {
        [] => 0,
        [lo] => u128::from(*lo),
        [lo, hi] => u128::from(*lo) | (u128::from(*hi) << 64),
        _ => unreachable!("at most 125 bits"),
    })
}

/// The $\mathrm{count}$ largest primes $p < 2^{\mathrm{bits}}$ with $p \equiv 1 \pmod{2d}$, in
/// descending order, leaving out those in `avoid`: moduli $q$ and $q_o$ of chosen sizes for
/// [`Choices`].
///
/// # Errors
/// [`Error::Parameter`] unless $d$ is a power of two from 64 to 4096 and $\mathrm{bits} \le 62$,
/// or if fewer than `count` such primes exist.
pub fn ntt_primes(d: usize, bits: u32, count: usize, avoid: &[u64]) -> Result<Vec<u64>> {
    rns::ntt_primes(d, bits, count, avoid)
}

impl Choices {
    /// $N$ and the checks of the shape: the field, $d$, $m_0$, $m_1$, $n_0$, the ranks, and the
    /// counts.
    fn check_shape(&self) -> Result<(Zp, usize, usize)> {
        let field = Zp::new(self.b, self.k)?;
        let k = self.k as usize;
        if !self.d.is_power_of_two() || !(MIN_DEGREE..=MAX_DEGREE).contains(&self.d) || self.d < k {
            return Err(parameter(format!(
                "the ring degree d = {} must be a power of two in [{MIN_DEGREE}, {MAX_DEGREE}] \
                 that k = {k} divides",
                self.d
            )));
        }
        let gamma = self.d / k;
        for (name, value) in [("m0", self.m0), ("m1", self.m1), ("n0", self.n0)] {
            if !value.is_power_of_two() || value > MAX_RANK {
                return Err(parameter(format!(
                    "{name} = {value} must be a power of two of at most {MAX_RANK}"
                )));
            }
        }
        for (name, value) in [("mu", self.mu), ("kappa", self.kappa), ("nu", self.nu)] {
            if value == 0 || value > MAX_RANK {
                return Err(parameter(format!(
                    "the rank {name} = {value} must be in [1, {MAX_RANK}]"
                )));
            }
        }
        let len = (self.m0 as u128) * (self.m1 as u128) * (self.n0 as u128) * (gamma as u128);
        if len > u128::from(MAX_LEN) {
            return Err(parameter(format!(
                "N = m0 m1 n0 gamma = {len} exceeds {MAX_LEN}"
            )));
        }
        if self.attempts == 0 || self.attempts > MAX_COUNT {
            return Err(parameter(format!(
                "the attempts {} must be in [1, {MAX_COUNT}]",
                self.attempts
            )));
        }
        if self.batch == 0 || self.batch > MAX_COUNT as usize {
            return Err(parameter(format!(
                "the batch {} must be in [1, {MAX_COUNT}]",
                self.batch
            )));
        }
        if self.weight == 0 || self.weight > self.d as u64 {
            return Err(parameter(format!(
                "the challenge weight w = {} must be in [1, d = {}]",
                self.weight, self.d
            )));
        }
        if self.chi == 0 || self.chi >= 1 << 62 {
            return Err(parameter(format!(
                "the randomness bound {} must be in [1, 2^62)",
                self.chi
            )));
        }
        if self.log_bt > 63 || self.log_bu > 63 {
            return Err(parameter(format!(
                "the rounding divisors are 2^t and 2^u with t, u <= 63, not t = {} and u = {}",
                self.log_bt, self.log_bu
            )));
        }
        let (a, c) = self.log_m;
        if a == 0 || c == 0 {
            return Err(parameter(format!(
                "ln M = a / c needs a, c >= 1, not ({a}, {c})"
            )));
        }
        Ok((field, gamma, len as usize))
    }

    /// [`JindoParams::restart_error_bits`]: $\lfloor h \cdot 0.4426950408 \rfloor - 1 - \lceil
    /// \log_2(A n_0) \rceil$ for $h = \min\lbrace m_1 + 1, \mu + \nu \rbrace d/2$ and $A$
    /// attempts, or 0 if that is negative.
    fn restart_bits(&self) -> u32 {
        let half = (self.m1 as u64 + 1).min((self.mu + self.nu) as u64) * self.d as u64 / 2;
        let bits = u128::from(half) * LOG2_E_HALF.0 / LOG2_E_HALF.1;
        let loss = 1 + ceil_log2(u64::from(self.attempts) * self.n0 as u64);
        u32::try_from(bits.saturating_sub(u128::from(loss))).unwrap_or(u32::MAX)
    }

    /// $m_0 L w$.
    fn spread(&self) -> BigUint {
        BigUint::from(self.m0) * BigUint::from(self.batch) * BigUint::from(self.weight)
    }

    /// $T^2 = n_0 (m_0 L w)^2 ((m_1+1) d b^2 + (\mu+\nu) d B_\chi^2)$ (module documentation).
    fn rejection_sq(&self) -> BigUint {
        let spread = self.spread();
        let d = BigUint::from(self.d);
        let b = BigUint::from(self.b);
        let chi = BigUint::from(self.chi);
        let f = BigUint::from(self.m1 + 1) * &d * &b * &b;
        let r = BigUint::from(self.mu + self.nu) * &d * &chi * &chi;
        BigUint::from(self.n0) * &spread * &spread * (f + r)
    }

    /// Whether $\ln M = a/c \ge 14 T/\sigma + T^2/(2\sigma^2)$ for $\sigma$, with $T$ rounded up:
    /// $2 a \sigma^2 \ge c (28 \lceil T \rceil \sigma + T^2)$.
    fn sigma_allows(&self, sigma: u64, t_sq: &BigUint) -> bool {
        let (a, c) = self.log_m;
        let sigma = BigUint::from(sigma);
        let t = ceil_sqrt(t_sq);
        BigUint::from(2 * u128::from(a)) * &sigma * &sigma
            >= BigUint::from(c) * (BigUint::from(28u32) * t * &sigma + t_sq)
    }

    /// The least $\sigma$, a multiple of 16, that $\ln M$ allows for these choices (the relation
    /// of the module documentation): the positive root $\sigma_0 = (28 c T + \sqrt{(28 c T)^2 + 8 a
    /// c T^2}) / (4a)$ of $2 a \sigma^2 - 28 c T \sigma - c T^2$, with $T$ rounded up in the linear
    /// term as the check does, computed with integer square roots and rounded up to a multiple of
    /// 16, then lowered or raised by 16 while the exact condition says so (a step at most).
    ///
    /// # Errors
    /// [`Error::Parameter`] for $a = 0$ or $c = 0$, or if that $\sigma$ exceeds $2^{58}$.
    pub fn least_sigma(&self) -> Result<u64> {
        let (a, c) = self.log_m;
        if a == 0 || c == 0 {
            return Err(parameter(format!(
                "ln M = a / c needs a, c >= 1, not ({a}, {c})"
            )));
        }
        let t_sq = self.rejection_sq();
        let t = ceil_sqrt(&t_sq);
        let (a_big, c_big) = (BigUint::from(a), BigUint::from(c));
        let linear = BigUint::from(28u32) * &c_big * &t;
        let disc = &linear * &linear + BigUint::from(8u32) * &a_big * &c_big * &t_sq;
        let four_a = BigUint::from(4u32) * &a_big;
        let estimate = (linear + ceil_sqrt(&disc) + &four_a - 1u32) / &four_a;
        let limit = BigUint::from(kafes_sampling::gauss::MAX_WIDE_SIGMA);
        if estimate > limit {
            return Err(parameter(format!(
                "sigma would exceed 2^58 ({} bits)",
                estimate.bits()
            )));
        }
        let mut sigma = fits("sigma", &estimate, 64)? as u64;
        sigma = sigma.div_ceil(16).max(1) * 16;
        while sigma > 16 && self.sigma_allows(sigma - 16, &t_sq) {
            sigma -= 16;
        }
        while !self.sigma_allows(sigma, &t_sq) {
            sigma += 16;
            if sigma > kafes_sampling::gauss::MAX_WIDE_SIGMA {
                return Err(parameter("sigma would exceed 2^58".into()));
            }
        }
        Ok(sigma)
    }

    /// The canonical bytes of the choices, which [`JindoParams::digest`] hashes: every value
    /// little-endian, $b$, the counts and sizes in eight bytes, $k$, $t$, $u$ and the attempts
    /// in four, each list of primes after its length.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut out = Vec::new();
        let mut word = |w: u64| out.extend_from_slice(&w.to_le_bytes());
        word(self.b);
        word(self.d as u64);
        word(self.m0 as u64);
        word(self.m1 as u64);
        word(self.n0 as u64);
        word(self.mu as u64);
        word(self.kappa as u64);
        word(self.nu as u64);
        word(self.q.len() as u64);
        for p in &self.q {
            word(*p);
        }
        word(self.q_o.len() as u64);
        for p in &self.q_o {
            word(*p);
        }
        word(self.chi);
        word(self.weight);
        word(self.sigma);
        word(self.log_m.0);
        word(self.log_m.1);
        word(self.batch as u64);
        for half in [self.k, self.log_bt, self.log_bu, self.attempts] {
            out.extend_from_slice(&half.to_le_bytes());
        }
        out
    }

    /// The choices of [`Choices::to_bytes`].
    ///
    /// # Errors
    /// [`Error::Shape`] for bytes that [`Choices::to_bytes`] does not produce (a wrong length, a
    /// list of primes longer than eight).
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        let mut r = Cursor { bytes, at: 0 };
        let b = r.word()?;
        let d = r.size()?;
        let m0 = r.size()?;
        let m1 = r.size()?;
        let n0 = r.size()?;
        let mu = r.size()?;
        let kappa = r.size()?;
        let nu = r.size()?;
        let q = r.primes()?;
        let q_o = r.primes()?;
        let chi = r.word()?;
        let weight = r.word()?;
        let sigma = r.word()?;
        let log_m = (r.word()?, r.word()?);
        let batch = r.size()?;
        let k = r.half()?;
        let log_bt = r.half()?;
        let log_bu = r.half()?;
        let attempts = r.half()?;
        if r.at != bytes.len() {
            return Err(Error::Shape("bytes left after the parameters".into()));
        }
        Ok(Self {
            b,
            k,
            d,
            m0,
            m1,
            n0,
            mu,
            kappa,
            nu,
            q,
            q_o,
            log_bt,
            log_bu,
            chi,
            weight,
            sigma,
            log_m,
            attempts,
            batch,
        })
    }
}

/// A reader of [`Choices::to_bytes`].
struct Cursor<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl Cursor<'_> {
    fn take<const N: usize>(&mut self) -> Result<[u8; N]> {
        let chunk = self
            .bytes
            .get(self.at..self.at + N)
            .ok_or_else(|| Error::Shape("the parameter bytes end early".into()))?;
        self.at += N;
        Ok(chunk.try_into().expect("a chunk of N bytes"))
    }

    fn word(&mut self) -> Result<u64> {
        Ok(u64::from_le_bytes(self.take()?))
    }

    fn half(&mut self) -> Result<u32> {
        Ok(u32::from_le_bytes(self.take()?))
    }

    fn size(&mut self) -> Result<usize> {
        usize::try_from(self.word()?).map_err(|_| Error::Shape("a size beyond usize".into()))
    }

    fn primes(&mut self) -> Result<Vec<u64>> {
        let count = self.word()?;
        if count > MAX_PRIMES as u64 {
            return Err(Error::Shape("a list of more than eight primes".into()));
        }
        (0..count).map(|_| self.word()).collect()
    }
}

impl JindoParams {
    /// The parameter set of `choices`, after the checks of the module documentation.
    ///
    /// # Errors
    /// [`Error::Parameter`] naming the first relation that fails.
    pub fn new(choices: Choices) -> Result<Self> {
        let (field, gamma, len) = choices.check_shape()?;
        let c = &choices;
        let ring_q = Ring::new(c.d, &c.q)?;
        let ring_qo = Ring::new(c.d, &c.q_o)?;
        let q = ring_q.modulus().clone();
        let q_o = ring_qo.modulus().clone();
        let gauss = WideGaussian::new(c.sigma).map_err(|_| {
            parameter(format!(
                "sigma = {} must be a positive multiple of 16 of at most 2^58",
                c.sigma
            ))
        })?;
        let d = c.d as u64;
        let (mu, kappa, nu) = (c.mu as u64, c.kappa as u64, c.nu as u64);
        let (m1, n0) = (c.m1 as u64, c.n0 as u64);
        let b = BigUint::from(c.b);
        let chi = BigUint::from(c.chi);
        let w = BigUint::from(c.weight);
        let sigma = BigUint::from(c.sigma);
        let bt = BigUint::one() << c.log_bt;
        let bu = BigUint::one() << c.log_bu;
        let spread = c.spread();

        // The bounds, each term rounded up on its own.
        let qt = (ceil_sqrt(&(&q * &q * (mu * n0 * d))) + &bt - 1u32) / &bt;
        let commit = times_root(&b, (m1 + 1) * d)
            + times_root(&chi, (mu + nu) * d)
            + times_root(&bt, mu * d);
        let commit_o = &qt + times_root(&bu, kappa * d);
        let agg = &spread * &commit
            + times_root(&sigma, 2 * (m1 + 1) * d)
            + times_root(&sigma, 2 * (mu + nu) * d)
            + times_root(&bt, mu * d);
        let agg_o = &spread * &commit_o + times_root(&bu, kappa * d) + &qt;
        let quad = BigUint::from(n0) * &w * &agg;
        let quad_o = agg_o.clone();
        let extracted = BigUint::from(8u32) * &w * &quad;
        let extracted_o = BigUint::from(2u32) * &quad_o;
        let extracted_c = BigUint::from(4u32) * &w * &w;
        let extracted_alpha = BigUint::from(2u32) * &w;
        let sis_inner = BigUint::from(2u32) * &extracted_alpha * &extracted_c * &extracted;
        let sis_outer = BigUint::from(2u32) * &extracted_alpha * &extracted_o;
        let rejection_sq = c.rejection_sq();
        let bounds = Bounds {
            commit,
            commit_o,
            agg,
            agg_o,
            quad,
            quad_o,
            extracted,
            extracted_o,
            extracted_c,
            extracted_alpha,
            sis_inner,
            sis_outer,
            rejection_sq,
        };

        // sigma against M.
        if !c.sigma_allows(c.sigma, &bounds.rejection_sq) {
            return Err(parameter(format!(
                "sigma = {} is too small for ln M = {} / {}: Lemma 2.14 of LNP22 needs \
                 ln M >= 14 T / sigma + T^2 / (2 sigma^2) (Choices::least_sigma)",
                c.sigma, c.log_m.0, c.log_m.1
            )));
        }

        // The honest h and s never wrap, and t-hat lifts from q_o.
        let wraps = (&spread + 1u32) * n0 * &w * &bt;
        if wraps >= q {
            return Err(parameter(format!(
                "q of {} bits does not exceed (m0 L w + 1) n0 w B_t of {} bits: the honest h \
                 would wrap",
                q.bits(),
                wraps.bits()
            )));
        }
        let wraps_o = (&spread + 1u32) * &bu;
        if wraps_o >= q_o {
            return Err(parameter(format!(
                "q_o of {} bits does not exceed (m0 L w + 1) B_u of {} bits: the honest s \
                 would wrap",
                q_o.bits(),
                wraps_o.bits()
            )));
        }
        let t_range = round_bound(&q, c.log_bt);
        if q_o <= BigUint::from(2u32) * &t_range {
            return Err(parameter(format!(
                "q_o of {} bits must exceed twice the rounded q, of {} bits",
                q_o.bits(),
                t_range.bits() + 1
            )));
        }
        if bounds.sis_inner >= q {
            return Err(parameter(format!(
                "the inner Module-SIS bound of {} bits is not below q of {} bits",
                bounds.sis_inner.bits(),
                q.bits()
            )));
        }
        if bounds.sis_outer >= q_o {
            return Err(parameter(format!(
                "the outer Module-SIS bound of {} bits is not below q_o of {} bits",
                bounds.sis_outer.bits(),
                q_o.bits()
            )));
        }

        // The integers of the protocol.
        let mask = gauss.bound() - 1;
        let f_entry = &spread * &b + mask;
        let r_entry = &spread * &chi + mask;
        let f_entry = fits("an entry of the masked aggregate F", &f_entry, 63)? as u64;
        let r_entry = fits("an entry of the masked aggregate R", &r_entry, 63)? as u64;
        let e1 = BigUint::from(c.k) * (&b - 1u32);
        let z = BigUint::from(m1 + 1) * &e1 * f_entry;
        let f = BigUint::from(n0) * &w * f_entry;
        let r = BigUint::from(n0) * &w * r_entry;
        let t_agg = (&spread + 1u32) * &t_range;
        let u_range = round_bound(&q_o, c.log_bu);
        let ranges = Ranges {
            u: fits("the range of u-hat", &u_range, MAX_RANGE_BITS)?,
            t: fits("the range of t-hat", &t_range, MAX_RANGE_BITS)?,
            t_agg: fits("the range of the aggregated t-hat", &t_agg, MAX_RANGE_BITS)?,
            mask,
            f_entry,
            r_entry,
            z: fits("the range of z", &z, MAX_RANGE_BITS)?,
            f: fits("the range of f", &f, MAX_RANGE_BITS)?,
            r: fits("the range of r", &r, MAX_RANGE_BITS)?,
        };
        // The sums of the rejection, piece by piece in i128.
        let secret = &spread * b.clone().max(chi.clone());
        if &secret * BigUint::from(mask) * d >= BigUint::one() << 126u32
            || &secret * &secret * d >= BigUint::one() << 127u32
        {
            return Err(parameter(
                "the rejection's sums of a ring element leave 128 bits".into(),
            ));
        }
        // Line 9: both sides are at most (m1 + 1) k (b - 1) times the range of f.
        let consistency = BigUint::from(m1 + 1) * &e1 * ranges.f;
        let table: BigUint = NTT_PRIMES
            .iter()
            .take(MAX_PRIMES)
            .fold(BigUint::one(), |acc, (p, _)| acc * *p);
        if table <= BigUint::from(2u32) * &consistency {
            return Err(parameter(format!(
                "line 9 needs an exact product of {} bits, beyond the basis of {MAX_PRIMES} \
                 primes",
                consistency.bits()
            )));
        }
        let challenges = count_sparse(c.d, c.weight);
        let restart_bits = c.restart_bits();
        let digest = {
            let mut t = Transcript::new(DOMAIN_PARAMS);
            t.append_message(b"choices", &choices.to_bytes());
            t.digest()
        };
        Ok(Self {
            vars: len.trailing_zeros() as usize,
            choices,
            field,
            gamma,
            q,
            q_o,
            bounds,
            ranges,
            consistency,
            challenges,
            restart_bits,
            digest,
        })
    }

    /// The parameters of [`Choices::to_bytes`], checked by [`JindoParams::new`].
    ///
    /// # Errors
    /// As [`Choices::from_bytes`] and [`JindoParams::new`].
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        Self::new(Choices::from_bytes(bytes)?)
    }

    /// The explicit values.
    pub fn choices(&self) -> &Choices {
        &self.choices
    }

    /// The field $\mathbb Z_p$.
    pub fn field(&self) -> &Zp {
        &self.field
    }

    /// The ring degree $d$.
    pub fn degree(&self) -> usize {
        self.choices.d
    }

    /// The slots $\gamma = n_1 = d/k$ of a ring element.
    pub fn slots(&self) -> usize {
        self.gamma
    }

    /// The number of variables $D$, with $N = 2^D$.
    pub fn vars(&self) -> usize {
        self.vars
    }

    /// The number of coefficients $N = m_0 m_1 n_0 n_1$ of a committed polynomial.
    pub fn len(&self) -> usize {
        1 << self.vars
    }

    /// Never: a polynomial has at least one coefficient. (For the `len` convention.)
    pub fn is_empty(&self) -> bool {
        false
    }

    /// $q$.
    pub fn q(&self) -> &BigUint {
        &self.q
    }

    /// $q_o$.
    pub fn q_o(&self) -> &BigUint {
        &self.q_o
    }

    /// The bounds.
    pub fn bounds(&self) -> &Bounds {
        &self.bounds
    }

    /// The ranges of the encodings.
    pub fn ranges(&self) -> &Ranges {
        &self.ranges
    }

    /// The bound on the coefficients of both sides of line 9 of Fig. 7, which the verifier's
    /// exact product covers.
    pub fn consistency_bound(&self) -> &BigUint {
        &self.consistency
    }

    /// The number of challenges, $\binom{d}{w} 2^w$ (kafes-sampling's `count_sparse`).
    pub fn challenge_set_size(&self) -> &BigUint {
        &self.challenges
    }

    /// $\beta$ such that the restart of $\Pi_{\mathrm{Agg}}$'s attempts whose mask has a column
    /// above its norm of Lemma 1 changes the distribution of a proof by at most $2^{-\beta}$
    /// (`crate::pcs`, "Hiding").
    ///
    /// A column of $n$ coefficients of $D_\sigma$ has norm above $\sigma \sqrt{2n}$ with
    /// probability below $(2/e)^{n/2}$ (Lemma 1, item 2, with $k = \sqrt 2$, from Lyubashevsky,
    /// EUROCRYPT 2012, Lemma 4.4), so an attempt restarts for that reason with probability at most
    /// $\epsilon = n_0 \lbrack (2/e)^{(m_1+1)d/2} + (2/e)^{(\mu+\nu)d/2} \rbrack$, the union over
    /// the $n_0$ columns of $\hat{\mathbf F}^*_{m_0}$ and of $\mathbf R_{m_0}$. Run with the same
    /// coins, a prover without the restart, as the paper's (which Theorem 7 covers), gives the
    /// same proof unless an attempt that it reaches draws such a mask, so the distance is at most
    /// $A \epsilon$ for $A$ attempts. This is $2^{-\beta}$ or less for $\beta = \lfloor h \cdot
    /// 0.4426950408 \rfloor - 1 - \lceil \log_2(A n_0) \rceil$, $h = \min\lbrace m_1 + 1, \mu +
    /// \nu \rbrace d/2$, since $A \epsilon \le 2 A n_0 (2/e)^h$ and $\log_2(e/2) > 0.4426950408$.
    /// It is 0 when that difference is negative. A level will ask $\beta \ge \lambda$.
    pub fn restart_error_bits(&self) -> u32 {
        self.restart_bits
    }

    /// The digest of the parameters that the transcript absorbs: SHAKE128 by kafes-transcript of
    /// [`Choices::to_bytes`] under [`DOMAIN_PARAMS`].
    pub fn digest(&self) -> [u8; 32] {
        self.digest
    }

    /// The canonical bytes of the parameters, [`Choices::to_bytes`].
    pub fn to_bytes(&self) -> Vec<u8> {
        self.choices.to_bytes()
    }

    /// The length of an encoded commitment: one version byte and the packed $m_0 \kappa d$
    /// coefficients of $\hat{\mathbf u}$.
    pub fn commitment_bytes(&self) -> usize {
        let c = &self.choices;
        1 + bits::packed_len(c.m0 * c.kappa * c.d, self.ranges.u)
    }

    /// The length of an encoded proof of a batch of `batch` polynomials (`crate::pcs`,
    /// "Encodings").
    pub fn proof_bytes(&self, batch: usize) -> usize {
        let c = &self.choices;
        let fe = self.field.byte_len();
        let r = &self.ranges;
        5 + fe * (batch + batch * c.m0 * self.gamma + self.gamma)
            + bits::packed_len(c.kappa * c.d, r.u)
            + bits::packed_len(c.mu * c.n0 * c.d, r.t_agg)
            + bits::packed_len(c.n0 * c.d, r.z)
            + bits::packed_len((c.m1 + 1) * c.d, r.f)
            + bits::packed_len((c.mu + c.nu) * c.d, r.r)
    }
}

/// A security level, **a stub in this version**: the levels of 128 bits ([`Security::bits128`],
/// to be the default) and 100 bits ([`Security::bits100`]) name what [`JindoParams::derive`] will
/// target once its tables exist.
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

impl JindoParams {
    /// **Stub, not implemented in this version.** The parameter rule will pick, for the field of
    /// $p = b^k + 1$, polynomials of `vars` variables, a level and a batch, the parameters of the
    /// smallest commitment and proof whose Module-SIS and Module-LWE instances the Lattice
    /// Estimator puts at the level, with the knowledge error and the statistical errors of the
    /// masks within it ([`JindoParams::restart_error_bits`] at least $\lambda$ among them). Until
    /// those tables exist it refuses every input: build parameters with [`JindoParams::new`].
    ///
    /// # Errors
    /// Always [`Error::Parameter`].
    pub fn derive(b: u64, k: u32, vars: usize, level: Security, batch: usize) -> Result<Self> {
        Err(parameter(format!(
            "no parameter rule yet (p = {b}^{k} + 1, {vars} variables, {} bits, batch {batch}): \
             the levels await the Lattice Estimator's tables",
            level.lambda()
        )))
    }
}

#[cfg(test)]
pub(crate) mod tests;
