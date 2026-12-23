//! The challenges $c_i$ of the amortized opening, and their two distributions
//! ([`ChallengeSet`]).
//!
//! **Distributions.** A challenge set fixes how many coefficients are $\pm 1$, $\pm 2$ and $\pm 3$
//! (the rest zero) and a bound $T$ on the operator norm. A draw arranges these coefficients
//! uniformly, with uniform signs, by the reference's shuffle (`polyvec_challenge`, `challenge` in
//! `poly.c`): with $w$ nonzero coefficients, for $k = 64 - w, \dots, 63$ a byte $b \bmod 64$ is
//! drawn until $b \le k$, $c_k \gets c_b$ and $c_b$ gets the next value, $\pm 1$ for the first
//! positions $k$, then $\pm 2$, then $\pm 3$, the sign the next bit of a word read in
//! $\lceil w/8 \rceil$ bytes first. The draw is kept if its operator norm $\max_\zeta |c(\zeta)|$
//! over the primitive 128th roots of unity is at most $T$. Each challenge $i$ has its own SHAKE128
//! stream ([`ShakePrg`] with the seed squeezed from the transcript, [`CHALLENGE_DOMAIN`] and the
//! index $i$), where the reference draws them all from one stream: the distribution is the same.
//!
//! - [`ChallengeSet::REFERENCE`]: the reference's, 32 coefficients $\pm 1$ and 8 coefficients
//!   $\pm 2$, $T = 14$. A draw passes with probability 0.1394, and the set has about
//!   $2^{121.15}$ elements. Its challenges are those of kafes-greyhound 0.1.
//! - [`ChallengeSet::HEAVY`]: 30 coefficients $\pm 1$, 11 coefficients $\pm 2$ and 3
//!   coefficients $\pm 3$, $T = 17.5$, for 128 bits: a draw passes with probability 0.1307, and
//!   the set has about $2^{140.44}$ elements, so that $r/|C| \le 2^{-128}$ for up to $2^{12.44}$
//!   (5,556) columns.
//!
//! The sizes are $\binom{64}{w}$ arrangements of the magnitudes times $2^w$ signs, exact, times
//! the probability that a draw passes, estimated from $1.6 \cdot 10^7$ draws by
//! `tools/challenges.py` (standard error $10^{-4}$, $0.002$ bits of the size at two standard
//! errors). Two challenges of a set differ by coefficients of absolute value at
//! most 4 or 6, so their difference is invertible in $\mathcal R_q$ for $q > 32$ or $q > 72$
//! (the paper's Lemma 2.1).
//!
//! **Operator norm.** $|c(\zeta)|^2$ for $\zeta = e^{i\pi(2k+1)/64}$, $k < 32$ (the other 32 roots
//! are their conjugates), is the sum over the nonzero coefficients of $c_j \zeta^j$, with the
//! cosines and sines of multiples of $\pi/64$ from a table of correctly rounded constants, in a
//! fixed order and with no fused operations, so that every platform computes the same bits and
//! keeps the same challenges. **Deviation:** the reference's `poly_fft` reads $c_j + c_j i$ where
//! it should read $c_j + c_{j+32} i$, so its check bounds $\sqrt 2 \max |c_{\mathrm{lo}}(\zeta)|$
//! over the roots of $X^{32} = i$ ($c_{\mathrm{lo}}$ the lower half of $c$) instead of the
//! operator norm; this module bounds the operator norm itself (the tests compare the two). Of
//! 20000 challenges of the reference's `polyvec_challenge`, 16637 (83.2%) had an operator norm
//! above 14, the largest 25.38, and its `poly_opnorm` agreed with $\sqrt 2 \max
//! |c_{\mathrm{lo}}(\zeta)|$ to $10^{-13}$ (measured on an AMD EPYC 9B14).
use crate::params::N;
use kafes_sampling::ShakePrg;
use rand::Rng;

/// The domain of the challenges' streams.
pub const CHALLENGE_DOMAIN: &[u8] = b"kafes-greyhound/v1/challenge";

/// A distribution of challenges (module documentation): the numbers of coefficients $\pm 1$,
/// $\pm 2$ and $\pm 3$, the bound $T$ on the operator norm, and $\log_2$ of the number of
/// challenges that pass it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ChallengeSet {
    /// Coefficients $\pm 1$.
    pub ones: u8,
    /// Coefficients $\pm 2$.
    pub twos: u8,
    /// Coefficients $\pm 3$.
    pub threes: u8,
    /// The bound $T$ on the operator norm.
    pub t: f64,
    /// $\log_2 |C|$: the exact number of draws times the estimated probability that one passes.
    pub log2_size: f64,
}

impl ChallengeSet {
    /// The reference's challenges: 32 coefficients $\pm 1$, 8 coefficients $\pm 2$, $T = 14$,
    /// about $2^{121.15}$ of them (module documentation).
    pub const REFERENCE: Self = Self {
        ones: 32,
        twos: 8,
        threes: 0,
        t: 14.0,
        log2_size: 121.15,
    };

    /// Challenges for 128 bits: 30 coefficients $\pm 1$, 11 coefficients $\pm 2$, 3 coefficients
    /// $\pm 3$, $T = 17.5$, about $2^{140.44}$ of them (module documentation).
    pub const HEAVY: Self = Self {
        ones: 30,
        twos: 11,
        threes: 3,
        t: 17.5,
        log2_size: 140.44,
    };

    /// The number $w$ of nonzero coefficients.
    pub fn nonzero(&self) -> usize {
        usize::from(self.ones) + usize::from(self.twos) + usize::from(self.threes)
    }

    /// $\Vert c \Vert^2$, the same for every challenge of the set.
    pub fn norm_sq(&self) -> u64 {
        u64::from(self.ones) + 4 * u64::from(self.twos) + 9 * u64::from(self.threes)
    }

    /// $\Vert c \Vert_1$, the same for every challenge of the set.
    pub fn l1_norm(&self) -> u64 {
        u64::from(self.ones) + 2 * u64::from(self.twos) + 3 * u64::from(self.threes)
    }

    /// The largest absolute value of a coefficient.
    pub fn max_coefficient(&self) -> u8 {
        if self.threes > 0 {
            3
        } else if self.twos > 0 {
            2
        } else {
            1
        }
    }

    /// The set in the transcript: the three counts, then $T$ as the `LE64` of its bits.
    pub fn to_bytes(&self) -> [u8; 11] {
        let mut out = [0u8; 11];
        out[..3].copy_from_slice(&[self.ones, self.twos, self.threes]);
        out[3..].copy_from_slice(&self.t.to_bits().to_le_bytes());
        out
    }

    /// The magnitude of position $k$ of the shuffle ($64 - w \le k < 64$): $\pm 1$ first, then
    /// $\pm 2$, then $\pm 3$.
    fn magnitude(&self, k: usize) -> i8 {
        if k < N - usize::from(self.twos) - usize::from(self.threes) {
            1
        } else if k < N - usize::from(self.threes) {
            2
        } else {
            3
        }
    }
}

/// $\cos(\pi t / 64)$ for $t = 0, \dots, 32$, correctly rounded to `f64` (from 60-digit decimal
/// arithmetic: $\pi$ by Machin's formula, the cosine by its series).
const COS: [f64; 33] = [
    1.0,
    0.9987954562051724,
    0.9951847266721969,
    0.989176509964781,
    0.9807852804032304,
    0.970031253194544,
    0.9569403357322088,
    0.9415440651830208,
    0.9238795325112867,
    0.9039892931234433,
    0.881921264348355,
    0.8577286100002721,
    0.8314696123025452,
    0.8032075314806449,
    0.773010453362737,
    0.7409511253549591,
    std::f64::consts::FRAC_1_SQRT_2,
    0.6715589548470184,
    0.6343932841636455,
    0.5956993044924334,
    0.5555702330196022,
    0.5141027441932218,
    0.47139673682599764,
    0.4275550934302821,
    0.3826834323650898,
    0.33688985339222005,
    0.2902846772544624,
    0.2429801799032639,
    0.19509032201612828,
    0.14673047445536175,
    0.0980171403295606,
    0.049067674327418015,
    0.0,
];

/// $\cos(\pi t / 64)$ for any $t$, by the symmetries of the cosine (exact sign changes).
fn cos128(t: usize) -> f64 {
    match t % 128 {
        t @ 0..=32 => COS[t],
        t @ 33..=64 => -COS[64 - t],
        t @ 65..=96 => -COS[t - 64],
        t => COS[128 - t],
    }
}

/// $\sin(\pi t / 64) = \cos(\pi (t - 32) / 64)$.
fn sin128(t: usize) -> f64 {
    cos128((t + 96) % 128)
}

/// $\max_\zeta |c(\zeta)|^2$ over the primitive 128th roots of unity: the square of the operator
/// norm of multiplication by $c$ in $\mathbb R\[X\]/(X^{64} + 1)$.
pub fn opnorm_sq(c: &[i8; N]) -> f64 {
    let terms: Vec<(usize, f64)> = c
        .iter()
        .enumerate()
        .filter(|(_, v)| **v != 0)
        .map(|(j, v)| (j, f64::from(*v)))
        .collect();
    let mut best = 0f64;
    for k in 0..N / 2 {
        let (mut re, mut im) = (0f64, 0f64);
        for &(j, v) in &terms {
            let t = ((2 * k + 1) * j) % 128;
            re += v * cos128(t);
            im += v * sin128(t);
        }
        best = best.max(re * re + im * im);
    }
    best
}

/// A challenge: 64 coefficients of a [`ChallengeSet`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Challenge {
    /// The coefficients, index $j$ for $X^j$.
    pub coeffs: [i8; N],
}

/// The bytes of a stream, read in blocks of the SHAKE128 rate.
struct Bytes {
    prg: ShakePrg,
    buf: [u8; 168],
    pos: usize,
}

impl Bytes {
    fn next(&mut self) -> u8 {
        if self.pos == self.buf.len() {
            self.prg.fill_bytes(&mut self.buf);
            self.pos = 0;
        }
        self.pos += 1;
        self.buf[self.pos - 1]
    }
}

impl Challenge {
    /// Challenge `index` of the seed `seed` in the set `set`, with the number of draws it took.
    pub fn sample_counted(set: &ChallengeSet, seed: &[u8; 32], index: u64) -> (Self, u32) {
        let mut bytes = Bytes {
            prg: ShakePrg::new(seed, CHALLENGE_DOMAIN, index),
            buf: [0; 168],
            pos: 168,
        };
        let mut draws = 0;
        loop {
            draws += 1;
            let c = Self::draw(set, &mut bytes);
            if opnorm_sq(&c.coeffs) <= set.t * set.t {
                return (c, draws);
            }
        }
    }

    /// Challenge `index` of the seed `seed` in the set `set`.
    pub fn sample(set: &ChallengeSet, seed: &[u8; 32], index: u64) -> Self {
        Self::sample_counted(set, seed, index).0
    }

    /// One draw of the reference's shuffle, before the operator-norm check.
    fn draw(set: &ChallengeSet, bytes: &mut Bytes) -> Self {
        let w = set.nonzero();
        let mut signs = 0u64;
        for i in 0..w.div_ceil(8) {
            signs |= u64::from(bytes.next()) << (8 * i);
        }
        let mut c = [0i8; N];
        let mut k = N - w;
        while k < N {
            let b = usize::from(bytes.next()) & (N - 1);
            if b <= k {
                c[k] = c[b];
                let v = set.magnitude(k);
                c[b] = if signs & 1 == 1 { -v } else { v };
                signs >>= 1;
                k += 1;
            }
        }
        Self { coeffs: c }
    }

    /// The coefficients as `i64`.
    pub fn to_i64(&self) -> [i64; N] {
        self.coeffs.map(i64::from)
    }

    /// $\Vert c \Vert_1$.
    pub fn l1_norm(&self) -> u64 {
        self.coeffs
            .iter()
            .map(|x| u64::from(x.unsigned_abs()))
            .sum()
    }
}

/// The challenges $c_0, \dots, c_{n-1}$ of a squeezed seed in the set `set`, in parallel.
pub fn challenges(set: &ChallengeSet, seed: &[u8; 32], n: usize) -> Vec<Challenge> {
    use kafes_math::par::prelude::*;
    (0..n as u64)
        .into_par_iter()
        .map(|i| Challenge::sample(set, seed, i))
        .collect()
}

#[cfg(test)]
mod tests;
