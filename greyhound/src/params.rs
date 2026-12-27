//! The parameters of a commitment, the security levels, and the rule that chooses the
//! parameters for a level.
//!
//! **Levels** ([`Security`]). A level of $\lambda$ bits ([`Security::bits`]) sets three things
//! for the BKZ block size $b_\lambda = \lceil \lambda / 0.292 \rceil$ of the core-SVP model: the root
//! Hermite factor $\delta = \delta_0(b_\lambda)$ of the commitments' Module-SIS estimate, jali's
//! policy for the levels of its LaBRADOR proof (block size $\max(b_\lambda, 346)$, jali's least), and
//! the challenges of the amortized opening, whose set must give $r/|C| \le 2^{-\lambda}$ for the $r =
//! n$ columns ([`crate::challenge`]): the reference's set where it covers $2^{12}$ columns, below
//! 110 bits, and the heavy set above. [`Security::bits128`] is the default, [`Security::bits100`]
//! the alternative, and [`Security::REFERENCE`] the reference's rule, to reproduce its
//! parameters.
//!
//! **The rule** ([`Params::derive`]). For each expansion factor $f = 2, \dots, 16$ the
//! polynomial's coefficients are split into $f$ digits of base $2^b$ with $b = \lceil L/f \rceil$,
//! $L$ the bit length of $q$, so that every digit has at most $b$ bits. For the inner rank
//! $\kappa = 1, \dots, 32$, with
//!
//! - $m = \mathrm{round}(\sqrt{\ell(\kappa + 1)/2})$ ring elements per column and $n = \lceil \ell / m
//!   \rceil$ columns, as the reference,
//! - $v_z = \Vert c \Vert^2 \, n \, S_f / f$, with $S_f$ the sum over the $f$ digits of the largest
//!   square each can take ([`crate::digits::Digits::square_bound`]): for any polynomial, the
//!   largest mean over the coefficients of $z = \sum_i c_i \hat{\mathbf s}_i$ of their second
//!   moments, since $\mathbb E \Vert c s \Vert^2 = \Vert c \Vert^2 \Vert s \Vert^2$ for challenges whose
//!   distribution the automorphisms $X \mapsto X^k$ preserve, as both sets' do,
//! - $b_u = \max(\mathrm{round}(\log_2(4 v_z)/4), \lceil L/16 \rceil)$ and $f_u = \mathrm{round}(L /
//!   b_u)$,
//! - the bound $\beta^2 = N \bigl[ (2^{2b_u}/4 + v_z/2^{2b_u} + \sqrt{v_z}/2^{b_u} + 1/4) m f +
//!   (2^{2b_u}(f_u - 1) + 2^{2(L - (f_u - 1) b_u)})/12 \cdot \kappa n + S_w n \bigr]$, with $S_w$
//!   the same sum for the $f_u$ digits of the evaluations $w_i$,
//!
//! the rule takes the first $\kappa$ for which Module-SIS of rank $\kappa$ is hard for $6 T s
//! 2^{b_u} \beta \cdot$ [`BOUND_MARGIN`] and $r/|C| \le 2^{-\lambda}$, and the first $\kappa_1$ for
//! which Module-SIS of rank $\kappa_1$ is hard for $2 s \beta \cdot$ [`BOUND_MARGIN`], where $T$ is
//! the challenges' bound on the operator norm and $s$ the slack. Of the factors with such ranks,
//! it takes the one whose proof is predicted the smallest: the front end's bytes and jali's
//! `predicted_proof_bytes` for the bound, then the smaller commitment, then the smaller $f$.
//! Factors whose bound exceeds 64 times the smallest are not predicted: they never win, and
//! jali's planner is slow on them.
//!
//! **The bound.** Its first term bounds the expected squared norm of $z_0$ and $z_1$ for any
//! polynomial: $z_0$'s digits at their largest square, and $|z_1| \le (|z| + 2^{b_u - 1})/2^{b_u}$.
//! The digits of $z_0$ do reach their largest square for every challenge when the polynomial's
//! digits are odd multiples of $2^{b_u - 1}$ and $n$ and the number of odd coefficients of a
//! challenge are odd, as the heavy set's 33 are. The second term is the expected squared norm of
//! $\hat t$ for uniform inner commitments, which the commitments of a polynomial chosen without
//! regard to the public matrices are taken to be. The third is the largest squared norm of $\hat w$.
//!
//! **Retries.** The bound holds in expectation over the challenges, for any polynomial (for $\hat
//! t$, under the assumption above), and the norm fluctuates around its expectation: for
//! polynomials whose digit vectors are close to constant, $\Vert z \Vert^2$ is dominated by
//! $|\sum_i c_i(\zeta)|^2$ at the two roots $\zeta$ closest to 1, which is close to exponentially
//! distributed. The prover checks the ranks against the actual norm, and restarts with the next
//! attempt number, new challenges, when it fails ([`crate::eval`]), up to [`ATTEMPTS`] times,
//! which costs at most $\log_2 64 = 6$ bits of the amortization step's soundness.
//!
//! **The reference's rule** ([`Params::derive_first`], `init_polcomctx` of `greyhound.c` of
//! `lattice-dogs/labrador` at 8b6626b) takes the base $b = \lfloor (L + \lfloor f/2 \rfloor) /
//! f \rfloor$, the margin [`NORM_MARGIN`], and the prediction for uniform digits $\beta^2 = N
//! \cdot \lfloor \lfloor (2^{2b_u}/12 + v_z/2^{2b_u}) m f \rfloor + (2^{2b_u}(f_u - 1) + 2^{2(L -
//! (f_u - 1) b_u)})/12 \cdot (\kappa + 1) n \rfloor$ with $v_z = 2^{2b}/12 \cdot n \Vert c
//! \Vert^2$ (the reference truncates to integers where shown), and the first $f = 2, \dots, 8$
//! with ranks of at most 32. It predicts too low for polynomials whose digits are larger than
//! uniform ones, and for $f$ with $f b < L$, whose top digit has more than $b$ bits: honest proofs
//! of such polynomials can be rejected (`tests/completeness.rs`).
//!
//! **Hardness** is the reference's `sis_secure`: rank $k$ is hard for the Euclidean bound $B$
//! when $\log_2 B < \min(\log_2 q,\ 2\sqrt{\log_2 q \log_2 \delta \cdot N k})$, the length of the
//! shortest vector that lattice reduction of root Hermite factor $\delta$ finds in the best
//! sublattice. Here $\log_2 q$ is the exact logarithm (the reference uses $L$, which differs
//! from it by less than $2^{-26}$ for its moduli).
//!
//! **Slack.** The reference sets $s = 2$ (`SLACK`, marked `FIXME`), while its LaBRADOR accepts
//! projections up to $\sqrt{256}\beta$, which by BS23 Lemma 4.1 only guarantees $\sqrt{256/30}
//! \beta \approx 2.92\beta$. jali's LaBRADOR accepts projections up to $\sqrt{337}\beta$ and its
//! extractor guarantees $\sqrt{337/30}\beta \approx 3.35\beta$, so the levels take $s =
//! \sqrt{337/30}$. [`Security::REFERENCE`] takes $s = 2$, which reproduces the reference's
//! parameters.
use crate::challenge::ChallengeSet;
use crate::digits::Digits;
use crate::error::{Error, Result};

/// The degree of the ring $\mathcal R_q = \mathbb Z_q\[X\]/(X^{64} + 1)$.
pub const N: usize = 64;
/// The largest commitment rank the rules try.
pub const MAX_RANK: usize = 32;
/// The largest expansion factor [`Params::derive`] tries.
pub const MAX_EXPANSION: usize = 16;
/// The root Hermite factor of the reference's hardness rule.
pub const REFERENCE_DELTA: f64 = 1.00444;
/// Moduli must be below $2^{62}$ (centred values, digits and sums stay within `i64`).
pub const MAX_MODULUS_BITS: u32 = 62;
/// The core-SVP cost exponent per block: $\lambda$ bits for block size $\lambda / 0.292$.
pub const CORE_SVP: f64 = 0.292;
/// jali's least block size for the levels of its LaBRADOR proof.
pub const LABRADOR_MIN_BLOCK_SIZE: u32 = 346;
/// The prover's attempts at the amortization challenges ([`crate::eval`]): the soundness of the
/// amortization step loses at most $\log_2 64 = 6$ bits.
pub const ATTEMPTS: u8 = 64;
/// The factor on the bound in the choice of the ranks of [`Params::derive`]: the actual norm of
/// a polynomial whose digits all take their largest squares fluctuates around the bound with the
/// challenges, and an attempt whose norm fails the ranks restarts.
pub const BOUND_MARGIN: f64 = 1.05;
/// The factor on the predicted norm in the reference's rule ([`Params::derive_first`], the
/// reference has none): the verifier checks the ranks against the actual norm of the witness,
/// which differs from the prediction by up to 0.1% for uniform polynomials in the runs
/// measured, so a choice at the edge of a rank fails honest proofs. Without it, $q =
/// 93266870910952069$, degree $2^{21}$ and $f = 4$ gave $\kappa = 14$ and an honest proof that the
/// verifier rejected.
pub const NORM_MARGIN: f64 = 1.01;
/// [`Params::derive`] predicts jali's proof only for the expansion factors whose bound is within
/// this factor of the smallest.
pub const PREDICTION_SPREAD: f64 = 64.0;
/// [`Security::bits`] takes the reference's challenges when they give $r/|C| \le 2^{-\lambda}$ for
/// $2^{12}$ columns.
const REFERENCE_COLUMN_BITS: f64 = 12.0;

/// The security rule of the parameter choice, of the verifier's checks and of jali's LaBRADOR
/// proof (module documentation).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Security {
    /// The level in bits: the challenges must give $r/|C| \le 2^{-\lambda}$.
    pub lambda: u32,
    /// The factor by which the norm of an extracted witness of the reduced relation may exceed
    /// the relation's bound.
    pub slack: f64,
    /// The root Hermite factor that lattice reduction is assumed not to reach, for the
    /// commitments.
    pub delta: f64,
    /// jali's policy for the levels of its LaBRADOR proof.
    pub labrador: jali_labrador::Policy,
    /// The challenges of the amortized opening.
    pub challenges: ChallengeSet,
}

impl Security {
    /// The reference's rule: slack 2, $\delta = 1.00444$ (a block size of about 342, 100 bits),
    /// the reference's challenges, and jali's default policy for jali's levels. It reproduces
    /// the reference's parameters with [`Params::derive_first`].
    pub const REFERENCE: Self = Self {
        lambda: 100,
        slack: 2.0,
        delta: REFERENCE_DELTA,
        labrador: jali_labrador::Policy {
            min_block_size: 439,
        },
        challenges: ChallengeSet::REFERENCE,
    };

    /// The level of $\lambda$ bits (module documentation): jali's slack $\sqrt{337/30}$,
    /// $\delta = \delta_0(\lceil \lambda / 0.292 \rceil)$, jali's levels at block size
    /// $\max(\lceil \lambda / 0.292 \rceil, 346)$, and the reference's challenges if they cover
    /// $2^{12}$ columns at $\lambda$ bits, the heavy ones otherwise.
    pub fn bits(lambda: u32) -> Self {
        let block = block_size(lambda);
        let challenges =
            if ChallengeSet::REFERENCE.log2_size >= f64::from(lambda) + REFERENCE_COLUMN_BITS {
                ChallengeSet::REFERENCE
            } else {
                ChallengeSet::HEAVY
            };
        Self {
            lambda,
            slack: (337.0f64 / 30.0).sqrt(),
            delta: Self::delta_for_block_size(block),
            labrador: jali_labrador::Policy {
                min_block_size: block.max(LABRADOR_MIN_BLOCK_SIZE),
            },
            challenges,
        }
    }

    /// 128 bits, the default: block size 439 for the commitments and jali's levels, and the
    /// heavy challenges.
    pub fn bits128() -> Self {
        Self::bits(128)
    }

    /// 100 bits: block size 343 for the commitments, 346 for jali's levels, and the reference's
    /// challenges.
    pub fn bits100() -> Self {
        Self::bits(100)
    }

    /// The root Hermite factor $\delta_0(b)$ of BKZ with block size $b$ (Chen's formula, as jali
    /// computes it): for example $b = 439$, about 128 bits in the core-SVP model $2^{0.292 b}$,
    /// which jali's default policy requires of its own commitments.
    pub fn delta_for_block_size(b: u32) -> f64 {
        use std::f64::consts::{E, PI};
        let b = f64::from(b);
        (b / (2.0 * PI * E) * (PI * b).powf(1.0 / b)).powf(1.0 / (2.0 * (b - 1.0)))
    }

    /// Whether the challenges give $r/|C| \le 2^{-\lambda}$ for `columns` columns.
    pub fn challenges_suffice(&self, columns: usize) -> bool {
        self.challenges.log2_size - (columns.max(1) as f64).log2() >= f64::from(self.lambda)
    }

    /// The level in the transcript: $\lambda$ as `LE32`, the slack and $\delta$ as the `LE64` of
    /// their bits, jali's minimum block size as `LE32`, and the challenges
    /// ([`ChallengeSet::to_bytes`]).
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(35);
        out.extend_from_slice(&self.lambda.to_le_bytes());
        out.extend_from_slice(&self.slack.to_bits().to_le_bytes());
        out.extend_from_slice(&self.delta.to_bits().to_le_bytes());
        out.extend_from_slice(&self.labrador.min_block_size.to_le_bytes());
        out.extend_from_slice(&self.challenges.to_bytes());
        out
    }

    /// The checks of a level: the slack at least 1, $\delta > 1$, and jali's policy at its least
    /// block size or above.
    fn check(&self) -> Result<()> {
        if !(self.slack.is_finite() && self.slack >= 1.0 && self.delta > 1.0) {
            return Err(Error::Parameter(
                "the slack must be at least 1 and delta above 1",
            ));
        }
        if self.labrador.min_block_size < LABRADOR_MIN_BLOCK_SIZE {
            return Err(Error::Parameter("jali's policy below its least block size"));
        }
        Ok(())
    }
}

impl Default for Security {
    fn default() -> Self {
        Self::bits128()
    }
}

/// The BKZ block size of $\lambda$ bits in the core-SVP model, $\lceil \lambda / 0.292 \rceil$.
pub fn block_size(lambda: u32) -> u32 {
    (f64::from(lambda) / CORE_SVP).ceil() as u32
}

/// The bit length of $q$, the reference's `LOGQ` for its moduli $2^{\mathrm{LOGQ}} - c$.
pub fn bit_length(q: u64) -> u32 {
    64 - q.leading_zeros()
}

/// The reference's `sis_secure`: Module-SIS of rank `rank` over $\mathcal R_q$ is hard for the
/// Euclidean bound `norm` (module documentation).
pub fn sis_secure(q: u64, rank: usize, norm: f64, delta: f64) -> bool {
    let logq = (q as f64).log2();
    let maxlog = 2.0 * (logq * delta.log2() * N as f64).sqrt() * (rank as f64).sqrt();
    norm.log2() < maxlog.min(logq)
}

/// The parameters of a commitment to a polynomial of `len` ring elements.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Params {
    /// The modulus, a prime $q \equiv 5 \pmod 8$ below $2^{62}$.
    pub q: u64,
    /// The number of ring elements of the polynomial: its degree is below $64 \ell$.
    pub len: usize,
    /// Ring elements per column ($m$).
    pub m: usize,
    /// Columns ($n$, the reference's `n`; Greyhound's $r$).
    pub n: usize,
    /// Digits of the polynomial ($f$, Greyhound's $\delta_0$).
    pub f: usize,
    /// $\log_2$ of their base ($b$).
    pub b: u32,
    /// Digits of the inner commitments and of the evaluations $w_i$ ($f_u$, Greyhound's $\delta$).
    pub fu: usize,
    /// $\log_2$ of their base ($b_u$), also that of the amortized opening $z = z_0 + 2^{b_u} z_1$.
    pub bu: u32,
    /// The rank of the inner commitments ($\kappa$, Greyhound's $n$).
    pub kappa: usize,
    /// The rank of the outer commitments ($\kappa_1$, Greyhound's $n_1$).
    pub kappa1: usize,
}

/// The reference's prediction of the squared witness norm, with its integer truncations, for
/// challenges of squared norm `challenge_norm_sq` (64 for the reference's). In `u128`: for long
/// polynomials at large moduli it exceeds $2^{64}$ (from about $2^{28.5}$ ring elements at $q =
/// 2^{62} - 171$), where the reference's 64-bit arithmetic overflows. Below $2^{64}$ the value
/// is the same as in 64 bits.
#[allow(clippy::too_many_arguments)]
fn predicted_norm_sq(
    logq: u32,
    m: usize,
    n: usize,
    f: usize,
    b: u32,
    fu: usize,
    bu: u32,
    kappa: usize,
    challenge_norm_sq: u64,
) -> u128 {
    let varz = 2f64.powi(2 * b as i32) / 12.0 * n as f64 * challenge_norm_sq as f64;
    let e2bu = 2f64.powi(2 * bu as i32);
    let mut normsq = ((e2bu / 12.0 + varz / e2bu) * m as f64 * f as f64) as u128;
    let top = 2f64.powi(2 * (logq as i32 - ((fu - 1) * bu as usize) as i32));
    normsq = (normsq as f64 + (e2bu * (fu - 1) as f64 + top) / 12.0 * (kappa + 1) as f64 * n as f64)
        as u128;
    normsq.saturating_mul(N as u128)
}

/// The rule's $v_z$: the largest mean second moment of the coefficients of $z$ for any
/// polynomial (module documentation).
fn worst_varz(q: u64, n: usize, f: usize, b: u32, challenge_norm_sq: u64) -> f64 {
    let poly = Digits::new(b, f).square_bound((q - 1) / 2);
    challenge_norm_sq as f64 * n as f64 * poly / f as f64
}

/// The rule's bound $\beta^2$ on the expected squared norm of the witness for any polynomial
/// (module documentation).
#[allow(clippy::too_many_arguments)]
fn norm_bound_sq(
    q: u64,
    m: usize,
    n: usize,
    f: usize,
    b: u32,
    fu: usize,
    bu: u32,
    kappa: usize,
    challenge_norm_sq: u64,
) -> f64 {
    let logq = bit_length(q);
    let varz = worst_varz(q, n, f, b, challenge_norm_sq);
    let e2bu = 2f64.powi(2 * bu as i32);
    let z = (e2bu / 4.0 + varz / e2bu + varz.sqrt() / 2f64.powi(bu as i32) + 0.25) * (m * f) as f64;
    let top = 2f64.powi(2 * (logq as i32 - ((fu - 1) * bu as usize) as i32));
    let t = (e2bu * (fu - 1) as f64 + top) / 12.0 * (kappa * n) as f64;
    let w = Digits::new(bu, fu).square_bound((q - 1) / 2) * n as f64;
    N as f64 * (z + t + w)
}

/// The checks of the inputs of both rules.
fn check_inputs(len: usize, q: u64, security: &Security) -> Result<()> {
    if q <= 1 << 16 || bit_length(q) > MAX_MODULUS_BITS || q % 8 != 5 {
        return Err(Error::Parameter(
            "the modulus must be 5 mod 8, above 2^16 and below 2^62",
        ));
    }
    if len == 0 || len as u64 > 1 << 40 {
        return Err(Error::Parameter("the length must be in [1, 2^40]"));
    }
    security.check()
}

impl Params {
    /// The parameters of the rule (module documentation) for a polynomial of `len` ring elements
    /// over $\mathcal R_q$ at the level `security`.
    ///
    /// # Errors
    /// [`Error::Parameter`] for $q$ outside $(2^{16}, 2^{62})$, not prime or $q \not\equiv 5
    /// \pmod 8$, `len` outside $[1, 2^{40}]$, a level that fails its checks, or if no expansion
    /// factor gives ranks of at most 32 and a witness that jali proves
    /// ([`Params::predicted_proof_bytes`]).
    pub fn derive(len: usize, q: u64, security: Security) -> Result<Self> {
        check_inputs(len, q, &security)?;
        if !kafes_math::zq::is_prime(q) {
            return Err(Error::Parameter("the modulus must be prime"));
        }
        let mut candidates = Vec::new();
        for f in 2..=MAX_EXPANSION {
            if let Some(params) = Self::candidate(len, q, &security, f)? {
                candidates.push((params, params.norm_bound_sq(&security.challenges)));
            }
        }
        let smallest = candidates
            .iter()
            .map(|(_, bound)| *bound)
            .fold(f64::INFINITY, f64::min);
        if candidates.is_empty() {
            return Err(Error::Parameter(
                "no expansion factor up to 16 gives commitment ranks up to 32",
            ));
        }
        let ring = jali_labrador::Rq::new(q, N)?;
        let mut best: Option<((usize, usize, usize), Self)> = None;
        for (params, bound) in candidates {
            if bound > smallest * PREDICTION_SPREAD * PREDICTION_SPREAD {
                continue;
            }
            let Ok(bytes) = params.predicted_bytes(&ring, &security) else {
                continue;
            };
            let key = (
                bytes,
                crate::commit::Commitment::encoded_len(&params),
                params.f,
            );
            if best.as_ref().is_none_or(|(k, _)| key < *k) {
                best = Some((key, params));
            }
        }
        best.map(|(_, params)| params).ok_or(Error::Parameter(
            "no expansion factor gives a witness that jali proves",
        ))
    }

    /// The rule for the given expansion factor $f$ only (with $b = \lceil L/f \rceil$ and the
    /// bound of the module documentation), instead of the factor of the smallest predicted
    /// proof.
    ///
    /// # Errors
    /// As [`Params::derive`] except that primality is not tested (the public parameters test
    /// it), and [`Error::Parameter`] for $f$ outside $[2, 16]$ or if no ranks up to 32 exist for
    /// this $f$.
    pub fn with_expansion(len: usize, q: u64, security: Security, f: usize) -> Result<Self> {
        check_inputs(len, q, &security)?;
        if !(2..=MAX_EXPANSION).contains(&f) {
            return Err(Error::Parameter("the expansion factor must be in [2, 16]"));
        }
        Self::candidate(len, q, &security, f)?.ok_or(Error::Parameter(
            "no commitment ranks up to 32 for this expansion factor",
        ))
    }

    /// The rule's ranks for one expansion factor.
    fn candidate(len: usize, q: u64, security: &Security, f: usize) -> Result<Option<Self>> {
        let logq = bit_length(q);
        let b = logq.div_ceil(f as u32);
        if (f - 1) * b as usize > MAX_MODULUS_BITS as usize {
            return Ok(None);
        }
        let set = &security.challenges;
        let mut chosen = None;
        for kappa in 1..=MAX_RANK {
            // L (kappa + 1) in u64: a `usize` of 32 bits cannot hold it for long vectors.
            let m = (((len as u64 * (kappa as u64 + 1)) as f64 / 2.0)
                .sqrt()
                .round() as usize)
                .max(1);
            let n = len.div_ceil(m);
            if !security.challenges_suffice(n) {
                continue;
            }
            let varz = worst_varz(q, n, f, b, set.norm_sq());
            // At least ceil(L/16), so that f_u is at most 16.
            let bu = ((0.25 * (4.0 * varz).log2()).round() as u32)
                .clamp(logq.div_ceil(16), MAX_MODULUS_BITS);
            let fu = ((f64::from(logq) / f64::from(bu)).round() as usize).max(1);
            if (fu - 1) * bu as usize > logq as usize {
                continue;
            }
            let bound = norm_bound_sq(q, m, n, f, b, fu, bu, kappa, set.norm_sq());
            let norm = bound.sqrt() * BOUND_MARGIN;
            if sis_secure(
                q,
                kappa,
                6.0 * set.t * security.slack * 2f64.powi(bu as i32) * norm,
                security.delta,
            ) {
                chosen = Some((kappa, m, n, bu, fu, norm));
                break;
            }
        }
        let Some((kappa, m, n, bu, fu, norm)) = chosen else {
            return Ok(None);
        };
        let Some(kappa1) =
            (1..=MAX_RANK).find(|&k| sis_secure(q, k, 2.0 * security.slack * norm, security.delta))
        else {
            return Ok(None);
        };
        let params = Self {
            q,
            len,
            m,
            n,
            f,
            b,
            fu,
            bu,
            kappa,
            kappa1,
        };
        params.validate()?;
        Ok(Some(params))
    }

    /// The parameters of the reference's rule (module documentation): the first $f = 2, \dots,
    /// 8$ with ranks of at most 32, for its uniform prediction. With [`Security::REFERENCE`] it
    /// reproduces the reference's parameters. Its prediction is too low for some polynomials,
    /// whose honest proofs the verifier can reject: it is not meant for use.
    ///
    /// # Errors
    /// As [`Params::with_expansion`], for the factors up to 8.
    pub fn derive_first(len: usize, q: u64, security: Security) -> Result<Self> {
        check_inputs(len, q, &security)?;
        for f in 2..=8usize {
            if let Some(params) = Self::first_candidate(len, q, &security, f)? {
                return Ok(params);
            }
        }
        Err(Error::Parameter(
            "no expansion factor up to 8 gives commitment ranks up to 32",
        ))
    }

    /// One iteration of the reference's loop over $f$.
    fn first_candidate(len: usize, q: u64, security: &Security, f: usize) -> Result<Option<Self>> {
        let logq = bit_length(q);
        let set = &security.challenges;
        let b = (logq + f as u32 / 2) / f as u32;
        let mut chosen = None;
        for kappa in 1..=MAX_RANK {
            // L (kappa + 1) in u64: a `usize` of 32 bits cannot hold it for long vectors.
            let m = ((len as u64 * (kappa as u64 + 1)) as f64 / 2.0)
                .sqrt()
                .round() as usize;
            let m = m.max(1);
            let n = (len as f64 / m as f64).ceil() as usize;
            let varz = 2f64.powi(2 * b as i32) / 12.0 * n as f64 * set.norm_sq() as f64;
            let bu = ((0.25 * (12.0 * varz).log2()).round() as u32).max(1);
            let fu = ((f64::from(logq) / f64::from(bu)).round() as usize).max(1);
            if (fu - 1) * bu as usize > logq as usize {
                continue;
            }
            let normsq = predicted_norm_sq(logq, m, n, f, b, fu, bu, kappa, set.norm_sq());
            let norm = (normsq as f64).sqrt() * NORM_MARGIN;
            if sis_secure(
                q,
                kappa,
                6.0 * set.t * security.slack * 2f64.powi(bu as i32) * norm,
                security.delta,
            ) {
                chosen = Some((kappa, m, n, bu, fu, norm));
                break;
            }
        }
        let Some((kappa, m, n, bu, fu, norm)) = chosen else {
            return Ok(None);
        };
        let Some(kappa1) =
            (1..=MAX_RANK).find(|&k| sis_secure(q, k, 2.0 * security.slack * norm, security.delta))
        else {
            return Ok(None);
        };
        let params = Self {
            q,
            len,
            m,
            n,
            f,
            b,
            fu,
            bu,
            kappa,
            kappa1,
        };
        params.validate()?;
        Ok(Some(params))
    }

    /// The shape conditions on parameters, whoever chose them: $q$ as in [`Params::derive`],
    /// $mn \ge \ell$, bases and digit counts that the integers hold, ranks of 1 to 64, and at
    /// most $2^{32}$ ring elements in any vector.
    ///
    /// # Errors
    /// [`Error::Parameter`] naming the condition.
    pub fn validate(&self) -> Result<()> {
        let bad = |what| Err(Error::Parameter(what));
        if self.q <= 1 << 16 || bit_length(self.q) > MAX_MODULUS_BITS || self.q % 8 != 5 {
            return bad("modulus");
        }
        if self.len == 0 || self.m == 0 || self.n == 0 {
            return bad("lengths");
        }
        if self.m.checked_mul(self.n).is_none_or(|x| x < self.len) {
            return bad("m n must cover the polynomial");
        }
        if !(1..=16).contains(&self.f) || !(1..=MAX_MODULUS_BITS).contains(&self.b) {
            return bad("decomposition of the polynomial");
        }
        if !(1..=16).contains(&self.fu) || !(1..=MAX_MODULUS_BITS).contains(&self.bu) {
            return bad("decomposition of the commitments");
        }
        // The low digits must stay within the bits of i64 (digits::Digits).
        if (self.f - 1) * self.b as usize > 62 || (self.fu - 1) * self.bu as usize > 62 {
            return bad("too many digits for their base");
        }
        if !(1..=64).contains(&self.kappa) || !(1..=64).contains(&self.kappa1) {
            return bad("ranks");
        }
        let lengths = [
            self.m.checked_mul(self.f),
            self.kappa
                .checked_mul(self.fu)
                .and_then(|x| x.checked_mul(self.n)),
            self.fu.checked_mul(self.n),
        ];
        if lengths.iter().any(|x| x.is_none_or(|x| x as u64 > 1 << 32)) {
            return bad("vector lengths");
        }
        Ok(())
    }

    /// The reference's prediction of the squared norm of the witness for challenges of the set
    /// `challenges` (for the reference's challenges, the square of the "Predicted witness norm"
    /// it prints), saturated at `u64::MAX`.
    pub fn predicted_norm_sq(&self, challenges: &ChallengeSet) -> u64 {
        u64::try_from(predicted_norm_sq(
            bit_length(self.q),
            self.m,
            self.n,
            self.f,
            self.b,
            self.fu,
            self.bu,
            self.kappa,
            challenges.norm_sq(),
        ))
        .unwrap_or(u64::MAX)
    }

    /// The rule's bound on the expected squared norm of the witness for any polynomial, with
    /// challenges of the set `challenges` (module documentation).
    pub fn norm_bound_sq(&self, challenges: &ChallengeSet) -> f64 {
        norm_bound_sq(
            self.q,
            self.m,
            self.n,
            self.f,
            self.b,
            self.fu,
            self.bu,
            self.kappa,
            challenges.norm_sq(),
        )
    }

    /// The predicted size of an evaluation proof in bytes, the criterion of [`Params::derive`]:
    /// the front end's ([`crate::FrontProof::encoded_len`]) and jali's prediction of its
    /// LaBRADOR proof (`jali_labrador::predicted_proof_bytes`) for the bound
    /// [`Params::norm_bound_sq`] and the level's policy.
    ///
    /// # Errors
    /// [`Error::Parameter`] for a witness of more than $2^{24}$ coefficients, which jali's
    /// statements do not hold (its planner checks the levels after the first, and
    /// `jali_labrador::Statement::new` the first). [`Error::Labrador`] for a modulus that jali
    /// refuses or a statement for which its planner finds no levels.
    pub fn predicted_proof_bytes(&self, security: &Security) -> Result<usize> {
        self.predicted_bytes(&jali_labrador::Rq::new(self.q, N)?, security)
    }

    /// [`Params::predicted_proof_bytes`] over jali's ring of $q$.
    fn predicted_bytes(
        &self,
        ring: &std::sync::Arc<jali_labrador::Rq>,
        security: &Security,
    ) -> Result<usize> {
        let layout = crate::relation::Layout::choose(&self.witness_lengths());
        if layout
            .r
            .checked_mul(layout.n)
            .and_then(|x| x.checked_mul(N))
            .is_none_or(|x| x > jali_labrador::MAX_WITNESS_COEFFICIENTS)
        {
            return Err(Error::Parameter("the witness exceeds jali's statements"));
        }
        let labrador = jali_labrador::predicted_proof_bytes(
            ring,
            layout.r,
            layout.n,
            self.norm_bound_sq(&security.challenges).ceil() as u128,
            &security.labrador,
        )?;
        Ok(crate::eval::FrontProof::encoded_len(self) + labrador)
    }

    /// The length $mf$ of the decomposed columns and of the amortized opening.
    pub fn z_len(&self) -> usize {
        self.m * self.f
    }

    /// The length $\kappa f_u n$ of the decomposed inner commitments $\hat t$.
    pub fn t_len(&self) -> usize {
        self.kappa * self.fu * self.n
    }

    /// The length $f_u n$ of the decomposed evaluations $\hat w$.
    pub fn w_len(&self) -> usize {
        self.fu * self.n
    }

    /// The lengths of the four witness vectors $z_0, z_1, \hat t, \hat w$ of the reduced relation.
    pub fn witness_lengths(&self) -> [usize; 4] {
        [self.z_len(), self.z_len(), self.t_len(), self.w_len()]
    }

    /// The bits of one residue in the encodings, $\lceil \log_2 q \rceil$.
    pub fn residue_bits(&self) -> u32 {
        bit_length(self.q - 1)
    }

    /// The verifier's checks of the reference (`polcom_reduce`): Module-SIS of rank $\kappa$
    /// hard for $6 T s 2^{b_u} \beta$ and of rank $\kappa_1$ hard for $2 s \beta$, for the bound
    /// $\beta^2$ = `norm_sq` that the proof states and the challenges' $T$.
    ///
    /// # Errors
    /// [`Error::InvalidProof`] naming the commitment that is not binding for that bound.
    pub fn check_norm(&self, norm_sq: u128, security: Security) -> Result<()> {
        let norm = (norm_sq as f64).sqrt();
        if !sis_secure(
            self.q,
            self.kappa,
            6.0 * security.challenges.t * security.slack * 2f64.powi(self.bu as i32) * norm,
            security.delta,
        ) {
            return Err(Error::InvalidProof(
                "inner commitments not binding for the norm",
            ));
        }
        if !sis_secure(
            self.q,
            self.kappa1,
            2.0 * security.slack * norm,
            security.delta,
        ) {
            return Err(Error::InvalidProof(
                "outer commitments not binding for the norm",
            ));
        }
        Ok(())
    }

    /// The size the reference prints as "Proof size" of the evaluation proof: $u_1$ and $u_2$,
    /// $2 \kappa_1 N L$ bits, in bytes.
    pub fn reference_proof_bytes(&self) -> usize {
        2 * self.kappa1 * N * bit_length(self.q) as usize / 8
    }

    /// The canonical encoding: each field as `LE64`, in the order of the struct.
    pub fn to_bytes(&self) -> Vec<u8> {
        let fields = [
            self.q,
            self.len as u64,
            self.m as u64,
            self.n as u64,
            self.f as u64,
            u64::from(self.b),
            self.fu as u64,
            u64::from(self.bu),
            self.kappa as u64,
            self.kappa1 as u64,
        ];
        fields.iter().flat_map(|x| x.to_le_bytes()).collect()
    }

    /// The parameters from [`Params::to_bytes`], validated.
    ///
    /// # Errors
    /// [`Error::Encoding`] for a wrong length or a field out of range; the errors of
    /// [`Params::validate`].
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        if bytes.len() != 80 {
            return Err(Error::Encoding);
        }
        let field = |i: usize| u64::from_le_bytes(bytes[8 * i..8 * i + 8].try_into().expect("8"));
        let small = |i: usize| usize::try_from(field(i)).map_err(|_| Error::Encoding);
        let bits = |i: usize| u32::try_from(field(i)).map_err(|_| Error::Encoding);
        let params = Self {
            q: field(0),
            len: small(1)?,
            m: small(2)?,
            n: small(3)?,
            f: small(4)?,
            b: bits(5)?,
            fu: small(6)?,
            bu: bits(7)?,
            kappa: small(8)?,
            kappa1: small(9)?,
        };
        params.validate()?;
        Ok(params)
    }
}

#[cfg(test)]
mod tests;
