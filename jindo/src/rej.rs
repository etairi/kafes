//! The rejection sampling of Jindo's masked aggregation (Fig. 1 of the paper, after Lyubashevsky,
//! Nguyen and Plançon, ePrint 2022/284, Lemma 2.14): exact, on integers of any size.
//!
//! For a secret part $\mathbf v$ and a mask $\mathbf r \leftarrow D_\sigma$, the masked vector
//! $\mathbf z = \mathbf v + \mathbf r$ is accepted with probability $\min\lbrace D_\sigma(\mathbf z)
//! / (M D_\sigma(\mathbf r)), 1 \rbrace = \min\lbrace \exp(-\gamma), 1 \rbrace$, where
//! $$\gamma = \frac{2 \langle \mathbf v, \mathbf r \rangle + \lVert \mathbf v \rVert^2}{2 \sigma^2} +
//! \ln M.$$
//! The paper writes the test as $u > \exp((-2 \langle \mathbf z, \mathbf v \rangle + \lVert \mathbf v
//! \rVert^2) / (2 \sigma^2)) / M$, the same since $-2 \langle \mathbf z, \mathbf v \rangle + \lVert
//! \mathbf v \rVert^2 = -(2 \langle \mathbf v, \mathbf r \rangle + \lVert \mathbf v \rVert^2)$. With
//! $\ln M = a / c$ a fraction, $\gamma$ is a ratio of integers, and the bit comes from an exact
//! Bernoulli trial of $\exp(-\gamma)$ (Canonne, Kamath and Steinke, NeurIPS 2020, Algorithm 1, as
//! `kafes_sampling::gauss::bernoulli_exp` for 128-bit ratios), here on big integers, since the
//! inner products of Jindo's masks reach hundreds of bits.

use crate::error::{Error, Result};
use kafes_sampling::uniform::uniform_below_big;
use num_bigint::{BigInt, BigUint, Sign};
use num_traits::{One, Zero};
use rand::Rng;

/// $\langle \mathbf v, \mathbf r \rangle$ and $\lVert \mathbf v \rVert^2$ of integer vectors given
/// as pieces of equal length (ring elements), exactly: each piece in `i128`, the totals as big
/// integers.
///
/// # Errors
/// [`Error::Shape`] for pieces of different numbers or lengths, and [`Error::Protocol`] if a
/// piece's sums leave `i128`. A piece of $n$ coefficients with $\lvert v_i \rvert \le 2^a$ and
/// $\lvert r_i \rvert \le 2^b$ stays inside for $a + b + \log_2 n < 127$, which the parameters
/// check (`crate::params`).
pub(crate) fn inner_and_norm(v: &[&[i64]], r: &[&[i64]]) -> Result<(BigInt, BigUint)> {
    if v.len() != r.len() {
        return Err(Error::Shape(format!(
            "{} pieces of the secret and {} of the mask",
            v.len(),
            r.len()
        )));
    }
    let overflow = || Error::Protocol("a piece of the rejection's sums leaves 128 bits".into());
    let mut inner = BigInt::zero();
    let mut norm = BigUint::zero();
    for (x, y) in v.iter().zip(r) {
        if x.len() != y.len() {
            return Err(Error::Shape(format!(
                "a piece of {} coefficients of the secret against {} of the mask",
                x.len(),
                y.len()
            )));
        }
        let (mut i, mut n) = (0i128, 0u128);
        for (a, b) in x.iter().zip(y.iter()) {
            let (a, b) = (i128::from(*a), i128::from(*b));
            i = i.checked_add(a * b).ok_or_else(overflow)?;
            n = n
                .checked_add(a.unsigned_abs() * a.unsigned_abs())
                .ok_or_else(overflow)?;
        }
        inner += i;
        norm += n;
    }
    Ok((inner, norm))
}

/// Whether the masked vector is accepted: a bit that is true with probability
/// $\min\lbrace \exp(-\gamma), 1 \rbrace$ for $\gamma = (2 \langle \mathbf v, \mathbf r \rangle +
/// \lVert \mathbf v \rVert^2) / (2 \sigma^2) + a / c$, given `inner` $= \langle \mathbf v, \mathbf
/// r \rangle$, `norm` $= \lVert \mathbf v \rVert^2$, $\sigma$ and $\ln M = a / c$.
///
/// $\gamma = N / D$ with $N = c (2 \langle \mathbf v, \mathbf r \rangle + \lVert \mathbf v
/// \rVert^2) + 2 a \sigma^2$ and $D = 2 c \sigma^2$. A value $N \le 0$ accepts.
///
/// # Errors
/// [`Error::Parameter`] for $c = 0$ or $\sigma = 0$, and the uniform sampler's error (its
/// rejection limit, reached with negligible probability).
pub(crate) fn accept<R: Rng + ?Sized>(
    rng: &mut R,
    inner: &BigInt,
    norm: &BigUint,
    sigma: u64,
    log_m: (u64, u64),
) -> Result<bool> {
    let (a, c) = log_m;
    if c == 0 || sigma == 0 {
        return Err(Error::Parameter(
            "the rejection needs ln M = a / c with c > 0, and sigma > 0".into(),
        ));
    }
    let sigma2 = BigInt::from(sigma) * BigInt::from(sigma);
    let num = BigInt::from(c) * (BigInt::from(2u8) * inner + BigInt::from(norm.clone()))
        + BigInt::from(2u8) * BigInt::from(a) * &sigma2;
    let den = BigInt::from(2u8) * BigInt::from(c) * sigma2;
    match num.sign() {
        Sign::Minus | Sign::NoSign => Ok(true),
        Sign::Plus => bernoulli_exp(rng, num.magnitude(), den.magnitude()),
    }
}

/// A bit that is true with probability exactly $\exp(-\mathit{num}/\mathit{den})$, for any
/// nonnegative big integers with $\mathit{den} > 0$: $\lfloor \gamma \rfloor$ trials of
/// $\exp(-1)$ and one of the remainder, stopping at the first false one.
///
/// # Errors
/// [`Error::Parameter`] for $\mathit{den} = 0$, and the uniform sampler's error.
pub(crate) fn bernoulli_exp<R: Rng + ?Sized>(
    rng: &mut R,
    num: &BigUint,
    den: &BigUint,
) -> Result<bool> {
    if den.is_zero() {
        return Err(Error::Parameter(
            "the denominator of exp(-num/den) is zero".into(),
        ));
    }
    let (mut whole, rest) = (num / den, num % den);
    while !whole.is_zero() {
        if !bernoulli_exp_unit(rng, den, den)? {
            return Ok(false);
        }
        whole -= 1u8;
    }
    bernoulli_exp_unit(rng, &rest, den)
}

/// A bit that is true with probability exactly $\exp(-\gamma)$ for $\gamma = \mathit{num} /
/// \mathit{den} \in [0, 1]$: Bernoulli($\gamma / i$) trials from $i = 1$ up to the first failure,
/// true if that failure comes at an odd $i$ (Canonne, Kamath and Steinke, Algorithm 1).
fn bernoulli_exp_unit<R: Rng + ?Sized>(rng: &mut R, num: &BigUint, den: &BigUint) -> Result<bool> {
    let mut i = BigUint::one();
    loop {
        if uniform_below_big(rng, &(den * &i))? >= *num {
            return Ok(i.bit(0));
        }
        i += 1u8;
    }
}

#[cfg(test)]
mod tests {
    //! The Bernoulli trials against $\exp(-\gamma)$ for exact ratios of small and of wide integers,
    //! the acceptance of a negative exponent, the exact sums of the pieces beyond 128 bits, and the
    //! acceptance rate of the whole test against $1/M$ for masks of $D_\sigma$.
    use super::*;
    use rand::SeedableRng;
    use rand_chacha::ChaCha20Rng;

    /// The frequency of acceptance against exp(-gamma) for a few exact ratios, within 5 standard
    /// deviations of 40000 trials.
    #[test]
    fn bernoulli_exp_has_its_probability() {
        let mut rng = ChaCha20Rng::seed_from_u64(7);
        for (num, den) in [
            (0u64, 1u64),
            (1, 4),
            (1, 1),
            (5, 3),
            (7, 2),
            (123456789, 100000000),
        ] {
            let p = (-(num as f64) / (den as f64)).exp();
            let trials = 40_000;
            let hits = (0..trials)
                .filter(|_| {
                    bernoulli_exp(&mut rng, &BigUint::from(num), &BigUint::from(den)).unwrap()
                })
                .count();
            let sd = (p * (1.0 - p) / trials as f64).sqrt().max(1e-9);
            let f = hits as f64 / trials as f64;
            assert!(
                (f - p).abs() <= 5.0 * sd + 1e-9,
                "{num}/{den}: {f} against {p}"
            );
        }
    }

    /// Ratios far beyond 128 bits keep their probability: exp(-1/2) as (2^300) / (2^301).
    #[test]
    fn wide_ratios() {
        let mut rng = ChaCha20Rng::seed_from_u64(8);
        let num = BigUint::one() << 300u32;
        let den = BigUint::one() << 301u32;
        let trials = 20_000;
        let hits = (0..trials)
            .filter(|_| bernoulli_exp(&mut rng, &num, &den).unwrap())
            .count();
        let p = (-0.5f64).exp();
        let f = hits as f64 / trials as f64;
        let sd = (p * (1.0 - p) / trials as f64).sqrt();
        assert!((f - p).abs() <= 5.0 * sd, "{f} against {p}");
    }

    /// A negative exponent accepts, and the pieces' sums are exact beyond 128 bits in total.
    #[test]
    fn accept_and_sums() {
        let mut rng = ChaCha20Rng::seed_from_u64(9);
        let (inner, norm) = (BigInt::from(-1_000_000i64), BigUint::from(1u8));
        assert!(accept(&mut rng, &inner, &norm, 1, (0, 1)).unwrap());
        let big = vec![i64::MAX / 2; 4];
        let pieces: Vec<&[i64]> = (0..8).map(|_| big.as_slice()).collect();
        let (i, n) = inner_and_norm(&pieces, &pieces).unwrap();
        let one = BigInt::from(i64::MAX / 2);
        assert_eq!(i, &one * &one * 32);
        assert_eq!(BigInt::from(n), &one * &one * 32);
    }

    /// Pieces that do not match, or whose sums leave 128 bits, are errors, not panics, and so are
    /// a zero denominator and a zero sigma.
    #[test]
    fn bad_inputs_are_errors() {
        let mut rng = ChaCha20Rng::seed_from_u64(10);
        let a = [1i64, 2, 3];
        let b = [1i64, 2];
        assert!(matches!(inner_and_norm(&[&a], &[&b]), Err(Error::Shape(_))));
        assert!(matches!(inner_and_norm(&[&a], &[]), Err(Error::Shape(_))));
        let huge = vec![i64::MAX; 8];
        assert!(matches!(
            inner_and_norm(&[&huge], &[&huge]),
            Err(Error::Protocol(_))
        ));
        let one = BigUint::one();
        assert!(bernoulli_exp(&mut rng, &one, &BigUint::zero()).is_err());
        assert!(accept(&mut rng, &BigInt::zero(), &one, 0, (1, 1)).is_err());
        assert!(accept(&mut rng, &BigInt::zero(), &one, 16, (1, 0)).is_err());
    }

    /// The acceptance rate of the test on masks of $D_\sigma$ against $1/M$: for $\sigma$ that
    /// meets Lemma 2.14 of LNP22 for the secret's norm, the rate lies in $[(1 - \epsilon)/M, 1/M]$,
    /// here within 5 standard deviations of 4000 trials, for $\ln M = 1/4$.
    #[test]
    fn acceptance_rate_is_one_in_m() {
        use kafes_sampling::gauss::WideGaussian;
        let mut rng = ChaCha20Rng::seed_from_u64(11);
        let n = 256usize;
        // A secret of norm T = 2^20 sqrt(n) / 2 in every trial, and sigma = 60 T.
        let v: Vec<i64> = (0..n)
            .map(|i| {
                if i.is_multiple_of(2) {
                    1 << 19
                } else {
                    -(1 << 19)
                }
            })
            .collect();
        let t = (1u64 << 19) as f64 * (n as f64).sqrt();
        let sigma = ((60.0 * t) as u64).div_ceil(16) * 16;
        let gauss = WideGaussian::new(sigma).unwrap();
        let trials = 4000;
        let mut accepted = 0;
        for _ in 0..trials {
            let mut r = vec![0i64; n];
            gauss.fill(&mut rng, &mut r).unwrap();
            let (inner, norm) = inner_and_norm(&[&v], &[&r]).unwrap();
            if accept(&mut rng, &inner, &norm, sigma, (1, 4)).unwrap() {
                accepted += 1;
            }
        }
        let p = (-0.25f64).exp();
        let f = f64::from(accepted) / f64::from(trials);
        let sd = (p * (1.0 - p) / f64::from(trials)).sqrt();
        assert!((f - p).abs() <= 5.0 * sd, "{f} against {p}");
    }
}
