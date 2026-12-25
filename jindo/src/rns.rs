//! The ring $\mathcal R_Q = \mathbb Z_Q\[X\]/(X^d + 1)$ for $Q$ a product of distinct NTT primes, held
//! as residues modulo each prime: Jindo's $\mathcal R_q$ and $\mathcal R_{q_o}$, and the larger
//! rings in which its integer products are exact.
//!
//! **The basis.** $Q = p_0 p_1 \cdots p_{L-1}$ for $1 \le L \le$ [`MAX_PRIMES`] distinct primes
//! $p_l \equiv 1 \pmod{2d}$ below $2^{62}$, and $d$ a power of two from [`MIN_DEGREE`] to
//! [`MAX_DEGREE`]. The primes come from kafes-math's [`NTT_PRIMES`] ([`Ring::from_table`],
//! [`Ring::covering`]: the nine primes just below $2^{62}$ with $2^{13} \mid p - 1$, so for every
//! $d \le 4096$), or from [`ntt_primes`], which lists the largest primes $\equiv 1 \pmod{2d}$
//! below $2^{\mathrm{bits}}$ for moduli of other sizes, or from the caller ([`Ring::new`]). Each
//! prime gets the transforms of [`crate::ntt`] for the root $\psi = x^{(p-1)/2d}$ of its least
//! quadratic non-residue $x$ (so $\psi^d = -1$ and $\psi$ has order $2d$).
//!
//! **Elements.** A [`Poly`] holds the coefficients' residues and an [`Eval`] the evaluations of
//! the transforms, both prime by prime ($L d$ words, the residues modulo $p_l$ at $[l d, (l+1)
//! d)$), reduced. The evaluations are in the order of [`crate::ntt`], the evaluation at
//! $\psi_l^{2 \mathrm{rev}(j) + 1}$ at entry $j$, and [`Ring::eval_from_residues`] takes them in
//! the natural order of kafes-math's `NttPlan`, $a(\psi_l^{2j + 1})$ at entry $j$, in which the
//! public matrices are sampled. A [`Prepared`] operand is an [`Eval`] in Montgomery's form (each
//! residue times $2^{64} \bmod p_l$), so that a product with an [`Eval`] costs one Montgomery
//! reduction, and a sum of products one reduction per coefficient: the products of a row of a
//! matrix are summed before their reduction, in a vector kernel for primes below $2^{54}$. The
//! matrices of the commitments are prepared once ([`PreparedMatrix`]).
//!
//! **Integers.** The integer of a residue class is its centered representative in $(-Q/2, Q/2]$,
//! the paper's Section 3.1 ($Q$ is odd, so the range is $[-(Q-1)/2, (Q-1)/2]$). Garner's
//! mixed-radix digits $v_j \in [0, p_j)$ with $X = \sum_j v_j M_j$, $M_j = p_0 \cdots p_{j-1}$,
//! give $X \in [0, Q)$ from the residues, and comparing them with the digits of
//! $\lfloor Q/2 \rfloor$ gives the sign: the centered value is $X$ or $X - Q$. From the digits
//! come the lifts to big integers ([`Ring::lift`]), the exact squared norms ([`Ring::norm2_sq`]),
//! the conversion to another basis ([`Ring::convert`]) and the rounding $\lfloor x/2^k \rceil$
//! ([`Ring::round_pow2`]), all in word arithmetic.
//!
//! **Exact products.** A product in $\mathcal R_Q$ is the integer product in $\mathcal R$ whenever
//! every coefficient of the integer product lies in $(-Q/2, Q/2)$: [`Ring::exact_mul`] and
//! [`Ring::exact_inner`] check $Q > 2B$ for the caller's bound $B$ on those coefficients and lift,
//! and [`Ring::covering`] gives the smallest basis of table primes with $Q > 2B$.

use crate::celpc::check_terms;
use crate::error::{Error, Result};
use crate::ntt::{Ntt, bit_reverse};
use crate::word;
use crate::zp::biguint_of;
use kafes_math::ntt::{MAX_DEGREE, NTT_PRIMES};
use num_bigint::{BigInt, BigUint, Sign};
use num_traits::One;

/// The most primes of a basis: $Q$ below $2^{496}$.
pub(crate) const MAX_PRIMES: usize = 8;

/// The smallest ring degree.
pub(crate) const MIN_DEGREE: usize = 64;

/// The limbs of a magnitude below $Q < 2^{62 \cdot 8}$, with one to spare.
const MAG_LIMBS: usize = MAX_PRIMES + 1;

/// The limbs of a sum of squares of magnitudes below $2^{496}$, for up to $2^{64}$ terms.
const ACC_LIMBS: usize = 2 * MAG_LIMBS + 1;

/// One NTT prime $p < 2^{62}$, $p \equiv 1 \pmod{2d}$, with the constants of Montgomery's reduction
/// for $R = 2^{64}$, of Barrett's reduction of words, and its transforms.
#[derive(Clone, Debug)]
pub(crate) struct Prime {
    p: u64,
    /// $-p^{-1} \bmod 2^{64}$.
    neg_inv: u64,
    /// $2^{128} \bmod p$: Montgomery's product by it is the product by $2^{64}$.
    r2: u64,
    /// $\lfloor 2^{64} / p \rfloor$.
    barrett: u64,
    /// The most products of residues that a sum in 128 bits takes before its Montgomery
    /// reduction: $\lfloor (2^{64} - 1) / p \rfloor$, at least 4, so that the sum stays below
    /// $p 2^{64}$.
    lazy: usize,
    ntt: Ntt,
}

impl Prime {
    /// The prime $p$ (checked by the caller) and its transforms for degree $d$.
    fn new(p: u64, d: usize) -> Result<Self> {
        let ntt = Ntt::new(p, d, root_of_unity(p, d));
        // p^-1 mod 2^64 by Newton's iteration, as in the field.
        let mut x: u64 = 1;
        for _ in 0..6 {
            x = x.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(x)));
        }
        debug_assert_eq!(p.wrapping_mul(x), 1);
        let r = ((1u128 << 64) % u128::from(p)) as u64;
        Ok(Self {
            p,
            neg_inv: x.wrapping_neg(),
            r2: word::mul_mod(r, r, p),
            barrett: ((1u128 << 64) / u128::from(p)) as u64,
            lazy: (u64::MAX / p) as usize,
            ntt,
        })
    }

    /// The prime.
    pub(crate) fn modulus(&self) -> u64 {
        self.p
    }

    /// Montgomery's reduction $t 2^{-64} \bmod p$ in $[0, p)$ of $t < p 2^{64}$: with
    /// $m = t (-p^{-1}) \bmod 2^{64}$, $t + m p$ is divisible by $2^{64}$, below $2 p 2^{64} <
    /// 2^{127}$, and its quotient is below $2p$.
    #[inline(always)]
    fn redc(&self, t: u128) -> u64 {
        let m = (t as u64).wrapping_mul(self.neg_inv);
        let u = ((t + u128::from(m) * u128::from(self.p)) >> 64) as u64;
        if u >= self.p { u - self.p } else { u }
    }

    /// $a b 2^{-64} \bmod p$ for $a < 2^{64}$ and $b < p$.
    #[inline(always)]
    fn mont_mul(&self, a: u64, b: u64) -> u64 {
        self.redc(u128::from(a) * u128::from(b))
    }

    /// $a b \bmod p$ for $a, b < p$: two reductions.
    #[inline(always)]
    fn mul(&self, a: u64, b: u64) -> u64 {
        self.mont_mul(self.mont_mul(a, b), self.r2)
    }

    /// $a 2^{64} \bmod p$ (Montgomery's form) for any word $a$.
    #[inline(always)]
    fn to_mont(&self, a: u64) -> u64 {
        self.mont_mul(a, self.r2)
    }

    #[inline(always)]
    fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }

    #[inline(always)]
    fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { a + self.p - b }
    }

    #[inline(always)]
    fn neg(&self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.p - a }
    }

    /// $x \bmod p$ for a word, by Barrett's reduction: with $m = \lfloor 2^{64}/p \rfloor$, the
    /// estimate $k = \lfloor x m / 2^{64} \rfloor$ is $\lfloor x/p \rfloor$ or one less, as $x/p
    /// - 1 < x m / 2^{64} \le x/p$, so $x - kp$ lies in $[0, 2p)$ and one subtraction reduces it.
    #[inline(always)]
    fn reduce_u64(&self, x: u64) -> u64 {
        let k = ((u128::from(x) * u128::from(self.barrett)) >> 64) as u64;
        let r = x - k * self.p;
        if r >= self.p { r - self.p } else { r }
    }

    /// $x \bmod p$ for a signed word.
    #[inline(always)]
    fn reduce_i64(&self, x: i64) -> u64 {
        let r = self.reduce_u64(x.unsigned_abs());
        if x < 0 { self.neg(r) } else { r }
    }

    /// $x \bmod p$ for a double word $x = h 2^{64} + l$: with $h$ reduced, $(h \bmod p) 2^{64} + l <
    /// p 2^{64}$, whose Montgomery reduction is $x 2^{-64} \bmod p$, and the product by $2^{64}$
    /// in Montgomery's form gives back $x \bmod p$.
    #[inline(always)]
    fn reduce_u128(&self, x: u128) -> u64 {
        let high = self.reduce_u64((x >> 64) as u64);
        self.to_mont(self.redc((u128::from(high) << 64) | (x & u128::from(u64::MAX))))
    }

    /// $x \bmod p$ for a signed double word.
    #[inline(always)]
    fn reduce_i128(&self, x: i128) -> u64 {
        let r = self.reduce_u128(x.unsigned_abs());
        if x < 0 { self.neg(r) } else { r }
    }

    /// $\mathrm{out}_t = 2^{-64} \sum_j x_{j,t} y_{j,t} \bmod p$ for the pairs of residues
    /// $(x_j, y_j)$ (each below $p$), with `acc` as scratch: each sum is reduced once, by
    /// Montgomery's reduction of a sum below $p 2^{64}$. For a prepared $x_j$, in Montgomery's
    /// form, the result is $\sum_j x_j y_j \bmod p$ itself, the sum of the Montgomery products of
    /// the pairs. Primes below $2^{52}$ take [`ifma_sums`] where the processor has AVX-512 IFMA,
    /// for up to [`IFMA_TERMS`] pairs, primes below $2^{54}$ [`split_sums`] for up to
    /// [`SPLIT_TERMS`] pairs at a time, and the others sums in 128 bits, `lazy` products at a
    /// time.
    fn sum_products(&self, pairs: &[(&[u64], &[u64])], out: &mut [u64], acc: &mut Scratch) {
        out.fill(0);
        if self.p < 1 << IFMA_BITS && pairs.len() <= IFMA_TERMS && ifma_sums(pairs, acc) {
            for ((o, a0), a1) in out.iter_mut().zip(&acc.low).zip(&acc.high) {
                let sum = (u128::from(*a1) << IFMA_BITS) + u128::from(*a0);
                *o = self.add(*o, self.redc(sum));
            }
            return;
        }
        if self.p < 1 << SPLIT_BITS {
            for chunk in pairs.chunks(SPLIT_TERMS) {
                split_sums(chunk, acc);
                for ((o, a0), (a1, a2)) in out
                    .iter_mut()
                    .zip(&acc.low)
                    .zip(acc.middle.iter().zip(&acc.high))
                {
                    let sum = (u128::from(*a2) << (2 * HALF_BITS))
                        + (u128::from(*a1) << HALF_BITS)
                        + u128::from(*a0);
                    *o = self.add(*o, self.redc(sum));
                }
            }
            return;
        }
        for chunk in pairs.chunks(self.lazy) {
            acc.wide.fill(0);
            for (x, y) in chunk {
                for ((a, x), y) in acc.wide.iter_mut().zip(x.iter()).zip(y.iter()) {
                    *a += u128::from(*x) * u128::from(*y);
                }
            }
            for (o, a) in out.iter_mut().zip(&acc.wide) {
                *o = self.add(*o, self.redc(*a));
            }
        }
    }

    /// $x \bmod p$ for the integer of little-endian limbs: Horner's rule in $2^{64}$, each step a
    /// product by $2^{64}$ in Montgomery's form.
    fn reduce_limbs(&self, limbs: impl DoubleEndedIterator<Item = u64>) -> u64 {
        limbs.rev().fold(0, |r, limb| {
            self.add(self.to_mont(r), self.reduce_u64(limb))
        })
    }
}

/// The primitive $2d$-th root of unity $x^{(p-1)/2d}$ modulo a prime $p \equiv 1 \pmod{2d}$, for the
/// least quadratic non-residue $x$: $\psi^d = x^{(p-1)/2} = -1$ by Euler's criterion, and $d$ is a
/// power of two, so $\psi$ has order $2d$.
pub(crate) fn root_of_unity(p: u64, d: usize) -> u64 {
    let x = (2..p)
        .find(|x| word::pow_mod(*x, (p - 1) / 2, p) == p - 1)
        .expect("an odd prime has a quadratic non-residue");
    word::pow_mod(x, (p - 1) / (2 * d as u64), p)
}

/// The bits of the halves of residues in [`split_sums`]: residues below $2^{54}$ split into two
/// halves below $2^{27}$, whose products are below $2^{54}$.
const HALF_BITS: u32 = 27;

/// The primes whose sums of products take [`split_sums`]: below $2^{54}$.
const SPLIT_BITS: u32 = 2 * HALF_BITS;

/// The most pairs of one call of [`split_sums`]: the middle sum of $2 \cdot 256$ products below
/// $2^{54}$ stays below $2^{63}$, and the whole sum, below $256 p^2$, below $p 2^{64}$ for a
/// Montgomery reduction.
const SPLIT_TERMS: usize = 256;

/// The scratch of [`Prime::sum_products`]: the three sums of [`split_sums`] and the sums in 128
/// bits, one entry per coefficient.
pub(crate) struct Scratch {
    low: Vec<u64>,
    middle: Vec<u64>,
    high: Vec<u64>,
    wide: Vec<u128>,
}

impl Scratch {
    /// The scratch of degree $d$.
    pub(crate) fn new(d: usize) -> Self {
        Self {
            low: vec![0; d],
            middle: vec![0; d],
            high: vec![0; d],
            wide: vec![0; d],
        }
    }
}

/// $\sum_j x_{j,t} y_{j,t}$ for every $t$, for at most [`SPLIT_TERMS`] pairs of residues below
/// $2^{54}$, as three sums of 64 bits: with $x = x_1 2^{27} + x_0$ and $y = y_1 2^{27} + y_0$, the
/// halves below $2^{27}$, `low` gets $\sum x_0 y_0$, `middle` $\sum (x_1 y_0 + x_0 y_1)$ and `high`
/// $\sum x_1 y_1$, so that the sum is $2^{54} \mathit{high} + 2^{27} \mathit{middle} +
/// \mathit{low}$. Products of factors below $2^{32}$ are the unsigned multiplications of 32-bit
/// lanes into 64 bits of the vector instructions (`vpmuludq`, `umull`), so the loop vectorizes,
/// and it runs in [`kafes_simd::vectorize`], compiled for AVX2 or AVX-512 where the processor
/// has them. The sums are exact integers, the same for every choice.
fn split_sums(pairs: &[(&[u64], &[u64])], acc: &mut Scratch) {
    kafes_simd::vectorize(SplitSums { pairs, acc });
}

/// [`split_sums`] with the given kernels, for the tests.
#[cfg(test)]
pub(crate) fn split_sums_with(
    kernels: kafes_simd::Kernels,
    pairs: &[(&[u64], &[u64])],
    acc: &mut Scratch,
) -> (Vec<u64>, Vec<u64>, Vec<u64>) {
    kafes_simd::vectorize_with(kernels, SplitSums { pairs, acc });
    (acc.low.clone(), acc.middle.clone(), acc.high.clone())
}

/// The loops of [`split_sums`] as a computation of [`kafes_simd::vectorize`]: plain loops, which
/// are compiled with the chosen instructions (a closure given to an iterator adapter would not be).
struct SplitSums<'a, 'b> {
    pairs: &'a [(&'a [u64], &'a [u64])],
    acc: &'b mut Scratch,
}

impl kafes_simd::Vectorize for SplitSums<'_, '_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        const MASK: u64 = (1 << HALF_BITS) - 1;
        let Scratch {
            low, middle, high, ..
        } = self.acc;
        low.fill(0);
        middle.fill(0);
        high.fill(0);
        if cfg!(target_arch = "aarch64") {
            // NEON's widening products, where the compiler leaves the loop scalar.
            kafes_simd::half_products_acc_pairs(self.pairs, low, middle, high);
            return;
        }
        for (x, y) in self.pairs {
            let n = low.len().min(x.len()).min(y.len());
            let (low, middle, high) = (&mut low[..n], &mut middle[..n], &mut high[..n]);
            let (x, y) = (&x[..n], &y[..n]);
            for t in 0..n {
                let (x0, x1) = (x[t] & MASK, (x[t] >> HALF_BITS) & MASK);
                let (y0, y1) = (y[t] & MASK, (y[t] >> HALF_BITS) & MASK);
                low[t] += x0 * y0;
                middle[t] += x1 * y0 + x0 * y1;
                high[t] += x1 * y1;
            }
        }
    }
}

/// The primes whose sums of products take [`ifma_sums`]: below $2^{52}$, the factors of the
/// 52-bit multiplications of AVX-512 IFMA.
const IFMA_BITS: u32 = 52;

/// The most pairs of [`ifma_sums`]: $2^{12}$ halves below $2^{52}$ stay below $2^{64}$, and the
/// whole sum, below $2^{12} p^2$, below $p 2^{64}$ for $p < 2^{52}$.
const IFMA_TERMS: usize = 1 << 12;

/// $\sum_j x_{j,t} y_{j,t}$ for every $t$, for at most [`IFMA_TERMS`] pairs of residues below
/// $2^{52}$, with AVX-512 IFMA (`kafes_simd::vectorize_ifma`): `low` gets $\sum (x y \bmod
/// 2^{52})$ and `high` $\sum \lfloor x y / 2^{52} \rfloor$, so that the sum is $2^{52}
/// \mathit{high} + \mathit{low}$, eight coefficients per instruction. Whether it ran: not where
/// the processor lacks IFMA (or `KAFES_SCALAR` is set), and the caller then sums otherwise, to the
/// same sums.
fn ifma_sums(pairs: &[(&[u64], &[u64])], acc: &mut Scratch) -> bool {
    kafes_simd::vectorize_ifma(IfmaSums { pairs, acc }).is_some()
}

/// [`ifma_sums`] with the given kernels, for the tests: the two sums, if it ran.
#[cfg(test)]
pub(crate) fn ifma_sums_with(
    kernels: kafes_simd::Kernels,
    pairs: &[(&[u64], &[u64])],
    acc: &mut Scratch,
) -> Option<(Vec<u64>, Vec<u64>)> {
    kafes_simd::vectorize_ifma_with(kernels, IfmaSums { pairs, acc })?;
    Some((acc.low.clone(), acc.high.clone()))
}

/// The loops of [`ifma_sums`] as a computation of [`kafes_simd::vectorize_ifma`]: plain loops on
/// the eight lanes of the instructions.
struct IfmaSums<'a, 'b> {
    pairs: &'a [(&'a [u64], &'a [u64])],
    acc: &'b mut Scratch,
}

impl kafes_simd::VectorizeIfma for IfmaSums<'_, '_> {
    type Output = ();

    #[inline(always)]
    fn run(self, ifma: kafes_simd::Ifma) {
        let Scratch { low, high, .. } = self.acc;
        low.fill(0);
        high.fill(0);
        for (x, y) in self.pairs {
            let n = low.len().min(x.len()).min(y.len());
            let (xs, _) = x[..n].as_chunks::<8>();
            let (ys, _) = y[..n].as_chunks::<8>();
            let (lows, _) = low[..n].as_chunks_mut::<8>();
            let (highs, _) = high[..n].as_chunks_mut::<8>();
            for (((l, h), a), b) in lows.iter_mut().zip(highs.iter_mut()).zip(xs).zip(ys) {
                *l = ifma.madd52lo(*l, *a, *b);
                *h = ifma.madd52hi(*h, *a, *b);
            }
        }
    }
}

/// The $\mathrm{count}$ largest primes $p < 2^{\mathrm{bits}}$ with $p \equiv 1 \pmod{2d}$, in
/// descending order, leaving out those in `avoid`: moduli of chosen sizes for [`Ring::new`].
///
/// # Errors
/// [`Error::Parameter`] unless $d$ is a power of two of [`MIN_DEGREE`] to [`MAX_DEGREE`] and
/// $\mathrm{bits} \le 62$, or if fewer than `count` such primes exist.
pub(crate) fn ntt_primes(d: usize, bits: u32, count: usize, avoid: &[u64]) -> Result<Vec<u64>> {
    check_degree(d)?;
    if bits > 62 {
        return Err(Error::Parameter(format!(
            "NTT primes are below 2^62, not 2^{bits}"
        )));
    }
    let step = 2 * d as u64;
    let mut out = Vec::with_capacity(count);
    // The largest m with 1 + m 2d < 2^bits.
    let mut m = (1u64 << bits).saturating_sub(2) / step;
    while out.len() < count && m >= 1 {
        let p = 1 + m * step;
        if word::is_prime(p) && !avoid.contains(&p) {
            out.push(p);
        }
        m -= 1;
    }
    if out.len() < count {
        return Err(Error::Parameter(format!(
            "fewer than {count} primes = 1 mod {step} below 2^{bits}"
        )));
    }
    Ok(out)
}

fn check_degree(d: usize) -> Result<()> {
    if !d.is_power_of_two() || !(MIN_DEGREE..=MAX_DEGREE).contains(&d) {
        return Err(Error::Parameter(format!(
            "the ring degree d = {d} must be a power of two in [{MIN_DEGREE}, {MAX_DEGREE}]"
        )));
    }
    Ok(())
}

/// An element of $\mathcal R_Q$ by the residues of its coefficients, prime by prime.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Poly {
    data: Vec<u64>,
}

/// An element of $\mathcal R_Q$ by the residues of its evaluations (the transforms), prime by
/// prime.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Eval {
    data: Vec<u64>,
}

/// An [`Eval`] in Montgomery's form, the fixed operand of products.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Prepared {
    data: Vec<u64>,
}

/// A matrix of [`Prepared`] entries, row by row.
#[derive(Clone, Debug)]
pub(crate) struct PreparedMatrix {
    rows: usize,
    cols: usize,
    entries: Vec<Prepared>,
}

impl PreparedMatrix {
    /// The number of rows.
    pub(crate) fn rows(&self) -> usize {
        self.rows
    }

    /// The number of columns.
    pub(crate) fn cols(&self) -> usize {
        self.cols
    }
}

impl Poly {
    /// The residues, prime by prime.
    pub(crate) fn residues(&self) -> &[u64] {
        &self.data
    }
}

impl Eval {
    /// The residues, prime by prime.
    pub(crate) fn residues(&self) -> &[u64] {
        &self.data
    }
}

/// The elements that addition and subtraction take: [`Poly`] and [`Eval`].
pub(crate) trait Residues: Sized {
    /// The residues, prime by prime.
    fn data(&self) -> &[u64];
    /// The element of residues.
    fn from_data(data: Vec<u64>) -> Self;
}

impl Residues for Poly {
    fn data(&self) -> &[u64] {
        &self.data
    }
    fn from_data(data: Vec<u64>) -> Self {
        Self { data }
    }
}

impl Residues for Eval {
    fn data(&self) -> &[u64] {
        &self.data
    }
    fn from_data(data: Vec<u64>) -> Self {
        Self { data }
    }
}

/// The ring $\mathcal R_Q = \mathbb Z_Q\[X\]/(X^d + 1)$ over a basis of NTT primes.
#[derive(Clone, Debug)]
pub(crate) struct Ring {
    d: usize,
    primes: Vec<Prime>,
    /// For prime $i$: $M_j \bmod p_i$ in Montgomery's form, for $j < i$.
    prefix: Vec<Vec<u64>>,
    /// For prime $i$: $M_i^{-1} \bmod p_i$ in Montgomery's form.
    inverse: Vec<u64>,
    /// The mixed-radix digits of $\lfloor Q/2 \rfloor = (Q - 1)/2$.
    half: Vec<u64>,
    /// $M_j \bmod 2^{64}$.
    prefix_wrap: Vec<u64>,
    /// $Q \bmod 2^{64}$.
    modulus_wrap: u64,
    /// $Q$ and $\lfloor Q/2 \rfloor$ in 128 bits, for bases of one or two primes ($Q < 2^{124}$):
    /// the lifts of [`Ring::lift_i128`] in words.
    small: Option<(u128, u128)>,
    modulus: BigUint,
}

// The conversions `from_*` are methods of the ring, as kafes-math's `Ring::from_coeffs` is.
#[allow(clippy::wrong_self_convention)]
impl Ring {
    /// The ring of degree $d$ over the given primes.
    ///
    /// # Errors
    /// [`Error::Parameter`] unless $d$ is a power of two of [`MIN_DEGREE`] to [`MAX_DEGREE`] and
    /// the primes are $1$ to [`MAX_PRIMES`] distinct primes $p \equiv 1 \pmod{2d}$ below $2^{62}$.
    pub(crate) fn new(d: usize, primes: &[u64]) -> Result<Self> {
        check_degree(d)?;
        if primes.is_empty() || primes.len() > MAX_PRIMES {
            return Err(Error::Parameter(format!(
                "a basis has 1 to {MAX_PRIMES} primes, not {}",
                primes.len()
            )));
        }
        for (i, &p) in primes.iter().enumerate() {
            if p >= 1 << 62
                || !word::is_prime(p)
                || (p - 1) % (2 * d as u64) != 0
                || primes[..i].contains(&p)
            {
                return Err(Error::Parameter(format!(
                    "{p} is not a new prime = 1 mod 2d = {} below 2^62",
                    2 * d
                )));
            }
        }
        let primes: Vec<Prime> = primes
            .iter()
            .map(|p| Prime::new(*p, d))
            .collect::<Result<_>>()?;
        let k = primes.len();
        let mut prefix = Vec::with_capacity(k);
        let mut inverse = Vec::with_capacity(k);
        for (i, pi) in primes.iter().enumerate() {
            let p = pi.p;
            // M_j mod p for j <= i, by running products.
            let mut running = Vec::with_capacity(i + 1);
            let mut acc = 1 % p;
            for pj in &primes[..=i] {
                running.push(acc);
                acc = word::mul_mod(acc, pj.p, p);
            }
            prefix.push(running[..i].iter().map(|m| pi.to_mont(*m)).collect());
            // M_i is a product of primes other than p, hence invertible modulo p.
            inverse.push(pi.to_mont(word::pow_mod(running[i], p - 2, p)));
        }
        // The digits p_j - 1 of Q - 1, halved from the top with a carry.
        let mut half = vec![0u64; k];
        let mut carry = 0u128;
        for j in (0..k).rev() {
            let p = u128::from(primes[j].p);
            let current = carry * p + (p - 1);
            half[j] = (current / 2) as u64;
            carry = current % 2;
        }
        debug_assert_eq!(carry, 0, "Q - 1 is even");
        let mut prefix_wrap = Vec::with_capacity(k);
        let mut wrap = 1u64;
        for prime in &primes {
            prefix_wrap.push(wrap);
            wrap = wrap.wrapping_mul(prime.p);
        }
        let modulus = primes
            .iter()
            .fold(BigUint::one(), |acc, prime| acc * prime.p);
        let small = (primes.len() <= 2).then(|| {
            let q = primes
                .iter()
                .fold(1u128, |acc, prime| acc * u128::from(prime.p));
            (q, q / 2)
        });
        Ok(Self {
            d,
            primes,
            prefix,
            inverse,
            half,
            prefix_wrap,
            modulus_wrap: wrap,
            small,
            modulus,
        })
    }

    /// The ring of degree $d$ over the first `count` primes of kafes-math's [`NTT_PRIMES`].
    ///
    /// # Errors
    /// As [`Ring::new`].
    pub(crate) fn from_table(d: usize, count: usize) -> Result<Self> {
        if count > MAX_PRIMES {
            return Err(Error::Parameter(format!(
                "a basis has 1 to {MAX_PRIMES} primes, not {count}"
            )));
        }
        let primes: Vec<u64> = NTT_PRIMES.iter().take(count).map(|(p, _)| *p).collect();
        Self::new(d, &primes)
    }

    /// The ring of degree $d$ over the fewest first primes of [`NTT_PRIMES`] whose product $Q$
    /// exceeds $2B$: integers of absolute value at most $B$ are then their own centered
    /// representatives.
    ///
    /// # Errors
    /// [`Error::Parameter`] if [`MAX_PRIMES`] primes do not suffice, or as [`Ring::new`].
    pub(crate) fn covering(d: usize, bound: &BigUint) -> Result<Self> {
        let twice = bound << 1u32;
        let mut product = BigUint::one();
        for (count, (p, _)) in NTT_PRIMES.iter().take(MAX_PRIMES).enumerate() {
            product *= *p;
            if product > twice {
                return Self::from_table(d, count + 1);
            }
        }
        Err(Error::Parameter(format!(
            "no basis of at most {MAX_PRIMES} table primes exceeds twice a bound of {} bits",
            bound.bits()
        )))
    }

    /// The ring of degree $d$ over the fewest primes of [`ntt_primes`]`(d, bits, ..)`, the largest
    /// below $2^{\mathrm{bits}}$, whose product $Q$ exceeds $2B$, as [`Ring::covering`] with primes
    /// of another size.
    ///
    /// # Errors
    /// [`Error::Parameter`] if [`MAX_PRIMES`] primes do not suffice, or as [`ntt_primes`] and
    /// [`Ring::new`].
    pub(crate) fn covering_with(d: usize, bits: u32, bound: &BigUint) -> Result<Self> {
        let twice = bound << 1u32;
        let primes = ntt_primes(d, bits, MAX_PRIMES, &[])?;
        let mut product = BigUint::one();
        for (count, p) in primes.iter().enumerate() {
            product *= *p;
            if product > twice {
                return Self::new(d, &primes[..=count]);
            }
        }
        Err(Error::Parameter(format!(
            "no basis of at most {MAX_PRIMES} primes of {bits} bits exceeds twice a bound of {} \
             bits",
            bound.bits()
        )))
    }

    /// The degree $d$.
    pub(crate) fn degree(&self) -> usize {
        self.d
    }

    /// The primes.
    pub(crate) fn primes(&self) -> impl Iterator<Item = u64> + '_ {
        self.primes.iter().map(Prime::modulus)
    }

    /// The number of primes $L$.
    pub(crate) fn len(&self) -> usize {
        self.primes.len()
    }

    /// $Q$.
    pub(crate) fn modulus(&self) -> &BigUint {
        &self.modulus
    }

    /// Whether $Q > 2B$, so that integers of absolute value at most $B$ are their own centered
    /// representatives.
    pub(crate) fn covers(&self, bound: &BigUint) -> bool {
        self.modulus > (bound << 1u32)
    }

    /// Panic unless the elements have $L d$ residues.
    fn check(&self, data: &[&[u64]]) {
        for x in data {
            assert_eq!(
                x.len(),
                self.primes.len() * self.d,
                "an element of this ring has L d residues"
            );
        }
    }

    /// The residues of prime $l$ within an element.
    fn chunks<'a>(&'a self, data: &'a [u64]) -> impl Iterator<Item = (&'a Prime, &'a [u64])> {
        self.primes.iter().zip(data.chunks_exact(self.d))
    }

    /// Fill an element from a function of (prime, coefficient index).
    fn build(&self, f: impl Fn(&Prime, usize) -> u64) -> Vec<u64> {
        let mut data = Vec::with_capacity(self.primes.len() * self.d);
        for prime in &self.primes {
            data.extend((0..self.d).map(|t| f(prime, t)));
        }
        data
    }

    fn check_len(&self, len: usize) -> Result<()> {
        if len != self.d {
            return Err(Error::Shape(format!(
                "an element of R_Q takes {} coefficients, not {len}",
                self.d
            )));
        }
        Ok(())
    }

    /// Zero.
    pub(crate) fn zero(&self) -> Poly {
        Poly {
            data: vec![0; self.primes.len() * self.d],
        }
    }

    /// The element of residues, prime by prime ($L d$ of them, each below its prime).
    ///
    /// # Errors
    /// [`Error::Shape`] for another number of residues, [`Error::Range`] for a residue that is not
    /// reduced.
    pub(crate) fn from_residues(&self, data: Vec<u64>) -> Result<Poly> {
        self.check_residues(&data)?;
        Ok(Poly { data })
    }

    /// The element of evaluations given prime by prime in the natural order of kafes-math's
    /// `NttPlan` ($a(\psi_l^{2j+1})$ at entry $j$, module documentation), as
    /// [`Ring::from_residues`] checks them: the residues are put in the order of the transforms.
    ///
    /// # Errors
    /// As [`Ring::from_residues`].
    pub(crate) fn eval_from_residues(&self, data: Vec<u64>) -> Result<Eval> {
        self.check_residues(&data)?;
        let d = self.d;
        let mut ordered = vec![0u64; data.len()];
        for (out, natural) in ordered.chunks_exact_mut(d).zip(data.chunks_exact(d)) {
            for (j, o) in out.iter_mut().enumerate() {
                *o = natural[bit_reverse(j, d)];
            }
        }
        Ok(Eval { data: ordered })
    }

    fn check_residues(&self, data: &[u64]) -> Result<()> {
        if data.len() != self.primes.len() * self.d {
            return Err(Error::Shape(format!(
                "an element of R_Q takes {} residues, not {}",
                self.primes.len() * self.d,
                data.len()
            )));
        }
        if self
            .chunks(data)
            .any(|(prime, r)| r.iter().any(|x| *x >= prime.p))
        {
            return Err(Error::Range("a residue must be below its prime".into()));
        }
        Ok(())
    }

    /// The element of signed coefficients.
    ///
    /// # Errors
    /// [`Error::Shape`] unless there are $d$ coefficients.
    pub(crate) fn from_i64(&self, a: &[i64]) -> Result<Poly> {
        self.check_len(a.len())?;
        let d = self.d;
        let mut data = vec![0u64; self.primes.len() * d];
        for (prime, out) in self.primes.iter().zip(data.chunks_exact_mut(d)) {
            let p = prime.p;
            if a.iter().all(|x| x.unsigned_abs() < p) {
                // Coefficients below p in absolute value: x, or p + x for a negative x, in a loop
                // that vectorizes.
                for (o, x) in out.iter_mut().zip(a) {
                    let m = x.unsigned_abs();
                    *o = if *x < 0 { p - m } else { m };
                }
            } else {
                for (o, x) in out.iter_mut().zip(a) {
                    *o = prime.reduce_i64(*x);
                }
            }
        }
        Ok(Poly { data })
    }

    /// The element of non-negative coefficients (the encodings of [`crate::celpc`]).
    ///
    /// # Errors
    /// [`Error::Shape`] unless there are $d$ coefficients.
    pub(crate) fn from_u64(&self, a: &[u64]) -> Result<Poly> {
        self.check_len(a.len())?;
        Ok(Poly {
            data: self.build(|prime, t| prime.reduce_u64(a[t])),
        })
    }

    /// The transforms of the element of non-negative coefficients `a` (the encodings of
    /// [`crate::celpc`]): [`Ring::from_u64`] then [`Ring::ntt_owned`], the coefficients copied as
    /// they are where they lie below the prime, and the transforms in place.
    ///
    /// # Errors
    /// [`Error::Shape`] unless there are $d$ coefficients.
    pub(crate) fn ntt_u64(&self, a: &[u64]) -> Result<Eval> {
        self.check_len(a.len())?;
        let d = self.d;
        let largest = a.iter().fold(0, |m, x| m.max(*x));
        let mut data = vec![0u64; self.primes.len() * d];
        for (prime, out) in self.primes.iter().zip(data.chunks_exact_mut(d)) {
            if largest < prime.p {
                out.copy_from_slice(a);
            } else {
                for (o, x) in out.iter_mut().zip(a) {
                    *o = prime.reduce_u64(*x);
                }
            }
            prime.ntt.forward(out);
        }
        Ok(Eval { data })
    }

    /// [`Ring::leading`] of an element given whole: the element itself where `count` is the
    /// number of primes, its storage kept without a copy.
    ///
    /// # Panics
    /// As [`Ring::leading`].
    pub(crate) fn leading_owned(&self, a: Eval, count: usize) -> Eval {
        if count == self.primes.len() {
            self.check(&[&a.data]);
            a
        } else {
            self.leading(&a, count)
        }
    }

    /// The evaluations of $a$ modulo the first `count` primes of this ring: an element of the ring
    /// of those primes, whose transforms are the same. The residues are copied into an element of
    /// their own size, so that $a$'s storage is freed whole (a smaller allocation in place of the
    /// larger one would leave the heap the rest of it, a hole a kept element of each size).
    ///
    /// # Panics
    /// Unless $a$ is an element of this ring and `count` is at most its number of primes.
    pub(crate) fn leading(&self, a: &Eval, count: usize) -> Eval {
        self.check(&[&a.data]);
        assert!(count <= self.primes.len(), "at most L primes");
        Eval {
            data: a.data[..count * self.d].to_vec(),
        }
    }

    /// The element of signed coefficients of two words.
    ///
    /// # Errors
    /// [`Error::Shape`] unless there are $d$ coefficients.
    pub(crate) fn from_i128(&self, a: &[i128]) -> Result<Poly> {
        self.check_len(a.len())?;
        // Coefficients that fit a word take the reductions of words.
        let mut small = vec![0i64; a.len()];
        let mut fit = true;
        for (s, x) in small.iter_mut().zip(a) {
            fit &= i64::try_from(*x).is_ok();
            *s = *x as i64;
        }
        if fit {
            return self.from_i64(&small);
        }
        Ok(Poly {
            data: self.build(|prime, t| prime.reduce_i128(a[t])),
        })
    }

    /// The element of integer coefficients of any size.
    ///
    /// # Errors
    /// [`Error::Shape`] unless there are $d$ coefficients.
    pub(crate) fn from_bigint(&self, a: &[BigInt]) -> Result<Poly> {
        self.check_len(a.len())?;
        Ok(Poly {
            data: self.build(|prime, t| {
                let r = prime.reduce_limbs(a[t].magnitude().iter_u64_digits());
                if a[t].sign() == Sign::Minus {
                    prime.neg(r)
                } else {
                    r
                }
            }),
        })
    }

    /// $a + b$.
    ///
    /// # Panics
    /// Unless both are elements of this ring.
    pub(crate) fn add<T: Residues>(&self, a: &T, b: &T) -> T {
        self.check(&[a.data(), b.data()]);
        let mut data = Vec::with_capacity(a.data().len());
        for ((prime, x), (_, y)) in self.chunks(a.data()).zip(self.chunks(b.data())) {
            data.extend(x.iter().zip(y).map(|(x, y)| prime.add(*x, *y)));
        }
        T::from_data(data)
    }

    /// $a - b$.
    ///
    /// # Panics
    /// Unless both are elements of this ring.
    pub(crate) fn sub<T: Residues>(&self, a: &T, b: &T) -> T {
        self.check(&[a.data(), b.data()]);
        let mut data = Vec::with_capacity(a.data().len());
        for ((prime, x), (_, y)) in self.chunks(a.data()).zip(self.chunks(b.data())) {
            data.extend(x.iter().zip(y).map(|(x, y)| prime.sub(*x, *y)));
        }
        T::from_data(data)
    }

    /// $-a$.
    ///
    /// # Panics
    /// Unless $a$ is an element of this ring.
    pub(crate) fn neg<T: Residues>(&self, a: &T) -> T {
        self.check(&[a.data()]);
        let mut data = Vec::with_capacity(a.data().len());
        for (prime, x) in self.chunks(a.data()) {
            data.extend(x.iter().map(|x| prime.neg(*x)));
        }
        T::from_data(data)
    }

    /// $c a$ for an integer $c$ (the products by $B_t$ and $B_u$ of the verifier's checks).
    ///
    /// # Panics
    /// Unless $a$ is an element of this ring.
    pub(crate) fn scale<T: Residues>(&self, a: &T, c: i128) -> T {
        self.check(&[a.data()]);
        let mut data = Vec::with_capacity(a.data().len());
        for (prime, x) in self.chunks(a.data()) {
            let c = prime.to_mont(prime.reduce_i128(c));
            data.extend(x.iter().map(|x| prime.mont_mul(*x, c)));
        }
        T::from_data(data)
    }

    /// The transforms of $a$: its evaluations, prime by prime.
    ///
    /// # Panics
    /// Unless $a$ is an element of this ring.
    pub(crate) fn ntt(&self, a: &Poly) -> Eval {
        self.ntt_owned(a.clone())
    }

    /// [`Ring::ntt`] in place.
    ///
    /// # Panics
    /// Unless $a$ is an element of this ring.
    pub(crate) fn ntt_owned(&self, a: Poly) -> Eval {
        self.check(&[&a.data]);
        let mut data = a.data;
        for (prime, chunk) in self.primes.iter().zip(data.chunks_exact_mut(self.d)) {
            prime.ntt.forward(chunk);
        }
        Eval { data }
    }

    /// The element of evaluations $a$.
    ///
    /// # Panics
    /// Unless $a$ is an element of this ring.
    pub(crate) fn intt(&self, a: &Eval) -> Poly {
        self.intt_owned(a.clone())
    }

    /// [`Ring::intt`] in place.
    ///
    /// # Panics
    /// Unless $a$ is an element of this ring.
    pub(crate) fn intt_owned(&self, a: Eval) -> Poly {
        self.check(&[&a.data]);
        let mut data = a.data;
        for (prime, chunk) in self.primes.iter().zip(data.chunks_exact_mut(self.d)) {
            prime.ntt.inverse(chunk);
        }
        Poly { data }
    }

    /// $a$ as the fixed operand of products.
    ///
    /// # Panics
    /// Unless $a$ is an element of this ring.
    pub(crate) fn prepare(&self, a: &Poly) -> Prepared {
        self.prepare_eval(&self.ntt(a))
    }

    /// The evaluations $a$ as the fixed operand of products.
    ///
    /// # Panics
    /// Unless $a$ is an element of this ring.
    pub(crate) fn prepare_eval(&self, a: &Eval) -> Prepared {
        self.check(&[&a.data]);
        let mut data = Vec::with_capacity(a.data.len());
        for (prime, x) in self.chunks(&a.data) {
            data.extend(x.iter().map(|x| prime.to_mont(*x)));
        }
        Prepared { data }
    }

    /// $a b$ on evaluations.
    ///
    /// # Panics
    /// Unless both are elements of this ring.
    pub(crate) fn mul_eval(&self, a: &Eval, b: &Eval) -> Eval {
        self.check(&[&a.data, &b.data]);
        let mut data = Vec::with_capacity(a.data.len());
        for ((prime, x), (_, y)) in self.chunks(&a.data).zip(self.chunks(&b.data)) {
            data.extend(x.iter().zip(y).map(|(x, y)| prime.mul(*x, *y)));
        }
        Eval { data }
    }

    /// $a b$ for a prepared $a$, on evaluations: one reduction per residue.
    ///
    /// # Panics
    /// Unless both are elements of this ring.
    pub(crate) fn mul_prepared(&self, a: &Prepared, b: &Eval) -> Eval {
        let mut acc = Eval {
            data: vec![0; b.data.len()],
        };
        self.mul_add_prepared(&mut acc, a, b);
        acc
    }

    /// $\mathrm{acc} \leftarrow \mathrm{acc} + a b$ for a prepared $a$, on evaluations.
    ///
    /// # Panics
    /// Unless all three are elements of this ring.
    pub(crate) fn mul_add_prepared(&self, acc: &mut Eval, a: &Prepared, b: &Eval) {
        self.check(&[&acc.data, &a.data, &b.data]);
        for ((prime, out), (x, y)) in self
            .primes
            .iter()
            .zip(acc.data.chunks_exact_mut(self.d))
            .zip(a.data.chunks_exact(self.d).zip(b.data.chunks_exact(self.d)))
        {
            for ((o, x), y) in out.iter_mut().zip(x).zip(y) {
                *o = prime.add(*o, prime.mont_mul(*y, *x));
            }
        }
    }

    /// $a b$ in $\mathcal R_Q$, by the transforms.
    ///
    /// # Panics
    /// Unless both are elements of this ring.
    pub(crate) fn mul(&self, a: &Poly, b: &Poly) -> Poly {
        self.intt(&self.mul_eval(&self.ntt(a), &self.ntt(b)))
    }

    /// $\sum_i a_i b_i$ in $\mathcal R_Q$, by the transforms, with one inverse transform.
    ///
    /// # Errors
    /// [`Error::Shape`] unless both vectors have the same length.
    ///
    /// # Panics
    /// Unless the entries are elements of this ring.
    pub(crate) fn inner(&self, a: &[Poly], b: &[Poly]) -> Result<Poly> {
        if a.len() != b.len() {
            return Err(Error::Shape(format!(
                "an inner product of vectors of {} and {} elements",
                a.len(),
                b.len()
            )));
        }
        let xs: Vec<Eval> = a.iter().map(|x| self.ntt(x)).collect();
        let ys: Vec<Eval> = b.iter().map(|y| self.ntt(y)).collect();
        let d = self.d;
        let mut data = vec![0u64; self.primes.len() * d];
        let mut acc = Scratch::new(d);
        for (l, (prime, out)) in self.primes.iter().zip(data.chunks_exact_mut(d)).enumerate() {
            let span = l * d..(l + 1) * d;
            let pairs: Vec<(&[u64], &[u64])> = xs
                .iter()
                .zip(&ys)
                .map(|(x, y)| (&x.data[span.clone()], &y.data[span.clone()]))
                .collect();
            prime.sum_products(&pairs, out, &mut acc);
            // Plain evaluations: the sums times 2^-64, brought back by a product by 2^64.
            for o in out.iter_mut() {
                *o = prime.to_mont(*o);
            }
        }
        Ok(self.intt_owned(Eval { data }))
    }

    /// $\sum_i a_i b_i$ in $\mathcal R_Q$ for prepared $a_i$ and evaluations $b_i$: the products
    /// summed in 128 bits, each sum reduced once, and one inverse transform.
    ///
    /// # Panics
    /// Unless the entries are elements of this ring.
    pub(crate) fn inner_prepared(&self, pairs: &[(&Prepared, &Eval)]) -> Poly {
        let d = self.d;
        for (a, b) in pairs {
            self.check(&[&a.data, &b.data]);
        }
        let mut data = vec![0u64; self.primes.len() * d];
        let mut acc = Scratch::new(d);
        for (l, (prime, out)) in self.primes.iter().zip(data.chunks_exact_mut(d)).enumerate() {
            let span = l * d..(l + 1) * d;
            let terms: Vec<(&[u64], &[u64])> = pairs
                .iter()
                .map(|(a, b)| (&a.data[span.clone()], &b.data[span.clone()]))
                .collect();
            prime.sum_products(&terms, out, &mut acc);
        }
        self.intt_owned(Eval { data })
    }

    /// The matrix of `rows` by `cols` entries, given row by row, prepared for products.
    ///
    /// # Errors
    /// [`Error::Shape`] unless there are `rows` times `cols` entries.
    ///
    /// # Panics
    /// Unless the entries are elements of this ring.
    pub(crate) fn prepare_matrix(
        &self,
        rows: usize,
        cols: usize,
        entries: &[Poly],
    ) -> Result<PreparedMatrix> {
        if entries.len() != rows * cols {
            return Err(Error::Shape(format!(
                "a {rows} by {cols} matrix has {} entries, not {}",
                rows * cols,
                entries.len()
            )));
        }
        Ok(PreparedMatrix {
            rows,
            cols,
            entries: entries.iter().map(|a| self.prepare(a)).collect(),
        })
    }

    /// [`Ring::prepare_matrix`] from evaluations, as for matrices sampled as evaluations.
    ///
    /// # Errors
    /// As [`Ring::prepare_matrix`].
    ///
    /// # Panics
    /// Unless the entries are elements of this ring.
    pub(crate) fn prepare_matrix_eval(
        &self,
        rows: usize,
        cols: usize,
        entries: &[Eval],
    ) -> Result<PreparedMatrix> {
        if entries.len() != rows * cols {
            return Err(Error::Shape(format!(
                "a {rows} by {cols} matrix has {} entries, not {}",
                rows * cols,
                entries.len()
            )));
        }
        Ok(PreparedMatrix {
            rows,
            cols,
            entries: entries.iter().map(|a| self.prepare_eval(a)).collect(),
        })
    }

    /// $M v$: the transforms of $v$, the products with the prepared entries summed row by row in
    /// 128 bits, each sum reduced once, and one inverse transform per row.
    ///
    /// # Errors
    /// [`Error::Shape`] unless $v$ has one entry per column.
    ///
    /// # Panics
    /// Unless the entries are elements of this ring.
    pub(crate) fn mat_vec(&self, m: &PreparedMatrix, v: &[Poly]) -> Result<Vec<Poly>> {
        self.mat_vec_sum(&[(m, v)])
    }

    /// $\sum_k M_k v_k$ for matrices of the same number of rows: as [`Ring::mat_vec`], with the
    /// products of every term summed before the one inverse transform of each row.
    ///
    /// # Errors
    /// [`Error::Shape`] unless each $v_k$ has one entry per column of $M_k$ and the matrices have
    /// the same number of rows.
    ///
    /// # Panics
    /// Unless the entries are elements of this ring.
    pub(crate) fn mat_vec_sum(&self, terms: &[(&PreparedMatrix, &[Poly])]) -> Result<Vec<Poly>> {
        let evals: Vec<Vec<Eval>> = terms
            .iter()
            .map(|(_, v)| v.iter().map(|x| self.ntt(x)).collect())
            .collect();
        let with: Vec<(&PreparedMatrix, &[Eval])> = terms
            .iter()
            .zip(&evals)
            .map(|((m, _), e)| (*m, e.as_slice()))
            .collect();
        self.mat_vec_sum_evals(&with)
    }

    /// [`Ring::mat_vec_sum`] for vectors given by their transforms.
    ///
    /// # Errors
    /// As [`Ring::mat_vec_sum`].
    ///
    /// # Panics
    /// Unless the entries are elements of this ring.
    pub(crate) fn mat_vec_sum_evals(
        &self,
        terms: &[(&PreparedMatrix, &[Eval])],
    ) -> Result<Vec<Poly>> {
        let rows = terms.first().map_or(0, |(m, _)| m.rows);
        for (m, v) in terms {
            if v.len() != m.cols {
                return Err(Error::Shape(format!(
                    "a matrix of {} columns times a vector of {} entries",
                    m.cols,
                    v.len()
                )));
            }
            if m.rows != rows {
                return Err(Error::Shape(format!(
                    "a sum of products of matrices of {} and {} rows",
                    rows, m.rows
                )));
            }
            for x in v.iter() {
                self.check(&[&x.data]);
            }
        }
        let d = self.d;
        let mut acc = Scratch::new(d);
        let mut out = Vec::with_capacity(rows);
        for i in 0..rows {
            let mut data = vec![0u64; self.primes.len() * d];
            for (l, (prime, chunk)) in self.primes.iter().zip(data.chunks_exact_mut(d)).enumerate()
            {
                let span = l * d..(l + 1) * d;
                let pairs: Vec<(&[u64], &[u64])> = terms
                    .iter()
                    .flat_map(|(m, v)| {
                        m.entries[i * m.cols..(i + 1) * m.cols]
                            .iter()
                            .zip(v.iter())
                            .map(|(a, x)| (&a.data[span.clone()], &x.data[span.clone()]))
                    })
                    .collect();
                prime.sum_products(&pairs, chunk, &mut acc);
            }
            out.push(self.intt_owned(Eval { data }));
        }
        Ok(out)
    }

    /// $c a$ for $c = \sum_m s_m X^{t_m}$ given by its terms $(t_m, s_m)$, $t_m < d$ and
    /// $s_m = \pm 1$ (a sparse ternary challenge, in which repeated exponents add up): signed negacyclic
    /// shifts of $a$, $X^t a = \sum_j a_j X^{j+t}$ with $X^d = -1$.
    ///
    /// # Errors
    /// [`Error::Shape`] for an exponent $t \ge d$ or a sign other than $\pm 1$.
    ///
    /// # Panics
    /// Unless $a$ is an element of this ring.
    pub(crate) fn mul_sparse(&self, a: &Poly, c: &[(usize, i8)]) -> Result<Poly> {
        let mut out = self.zero();
        self.mul_sparse_acc(&mut out, a, c)?;
        Ok(out)
    }

    /// $\mathrm{acc} \leftarrow \mathrm{acc} + c a$ for $c$ as in [`Ring::mul_sparse`]: for each term
    /// $(t, s)$, $s a_j$ is added at $j + t$ for $j < d - t$ and subtracted at $j + t - d$ for the
    /// others ($X^d = -1$), two loops of additions or subtractions modulo each prime.
    ///
    /// # Errors
    /// [`Error::Shape`] for an exponent $t \ge d$ or a sign other than $\pm 1$.
    ///
    /// # Panics
    /// Unless $a$ and the accumulator are elements of this ring.
    pub(crate) fn mul_sparse_acc(&self, acc: &mut Poly, a: &Poly, c: &[(usize, i8)]) -> Result<()> {
        self.check(&[&a.data, &acc.data]);
        check_terms(c, self.d)?;
        let d = self.d;
        for ((prime, x), out) in self.chunks(&a.data).zip(acc.data.chunks_exact_mut(d)) {
            let p = prime.p;
            for &(t, sign) in c {
                let (low, high) = out.split_at_mut(t);
                let (head, tail) = x.split_at(d - t);
                if sign > 0 {
                    add_assign_mod(high, head, p);
                    sub_assign_mod(low, tail, p);
                } else {
                    sub_assign_mod(high, head, p);
                    add_assign_mod(low, tail, p);
                }
            }
        }
        Ok(())
    }

    /// The mixed-radix digits of coefficient $t$ of the residues `data`, into `v`, and whether the
    /// centered value is negative ($X > \lfloor Q/2 \rfloor$): Garner's
    /// $v_i = (r_i - \sum_{j<i} v_j M_j) M_i^{-1} \bmod p_i$, in Montgomery's products (each
    /// $v_j < 2^{62}$ multiplies a constant below $p_i$).
    #[inline]
    fn digits(&self, data: &[u64], t: usize, v: &mut [u64; MAX_PRIMES]) -> bool {
        for (i, prime) in self.primes.iter().enumerate() {
            let mut sum = 0;
            for (vj, c) in v[..i].iter().zip(&self.prefix[i]) {
                sum = prime.add(sum, prime.mont_mul(*vj, *c));
            }
            v[i] = prime.mont_mul(prime.sub(data[i * self.d + t], sum), self.inverse[i]);
        }
        for (vj, hj) in v[..self.primes.len()].iter().zip(&self.half).rev() {
            if vj != hj {
                return vj > hj;
            }
        }
        false
    }

    /// The magnitude $|x|$ of the centered value of digits `v` with sign `negative`, into `out`
    /// (little-endian limbs): Horner's rule $X = v_0 + p_0 (v_1 + p_1 (\cdots))$ on the digits of
    /// $X$, or for a negative value on the digits $p_j - 1 - v_j$ of $Q - 1 - X$, plus one, as
    /// $|x| = Q - X$.
    fn magnitude(&self, v: &[u64; MAX_PRIMES], negative: bool, out: &mut [u64; MAG_LIMBS]) {
        out.fill(0);
        let digit = |j: usize| {
            if negative {
                self.primes[j].p - 1 - v[j]
            } else {
                v[j]
            }
        };
        // X < Q < 2^(62 L) takes at most L limbs, and Q - X too.
        let len = self.primes.len().min(MAG_LIMBS);
        for j in (0..self.primes.len()).rev() {
            let p = u128::from(self.primes[j].p);
            let mut carry = u128::from(digit(j));
            for limb in out[..len].iter_mut() {
                let s = u128::from(*limb) * p + carry;
                *limb = s as u64;
                carry = s >> 64;
            }
            debug_assert_eq!(carry, 0);
        }
        if negative {
            for limb in out.iter_mut() {
                let (s, c) = limb.overflowing_add(1);
                *limb = s;
                if !c {
                    break;
                }
            }
        }
    }

    /// The centered representative of coefficient $t$ of $a$, in $(-Q/2, Q/2]$.
    ///
    /// # Panics
    /// Unless $a$ is an element of this ring and $t < d$.
    pub(crate) fn lift_coeff(&self, a: &Poly, t: usize) -> BigInt {
        self.check(&[&a.data]);
        assert!(t < self.d, "a coefficient index below d");
        let mut v = [0u64; MAX_PRIMES];
        let mut m = [0u64; MAG_LIMBS];
        let negative = self.digits(&a.data, t, &mut v);
        self.magnitude(&v, negative, &mut m);
        let sign = if negative { Sign::Minus } else { Sign::Plus };
        BigInt::from_biguint(sign, biguint_of(&m))
    }

    /// The centered representatives of the coefficients of $a$, in $(-Q/2, Q/2]$.
    ///
    /// # Panics
    /// Unless $a$ is an element of this ring.
    pub(crate) fn lift(&self, a: &Poly) -> Vec<BigInt> {
        (0..self.d).map(|t| self.lift_coeff(a, t)).collect()
    }

    /// The centered representatives of the coefficients of $a$ as `i128`, without big integers,
    /// or `None` if one has an absolute value of $2^{127}$ or more.
    ///
    /// # Panics
    /// Unless $a$ is an element of this ring.
    pub(crate) fn lift_i128(&self, a: &Poly) -> Option<Vec<i128>> {
        self.check(&[&a.data]);
        let d = self.d;
        if let Some((q, half)) = self.small {
            // Garner's digits in words: X = v_0 + p_0 v_1 with v_0 = r_0 and v_1 = (r_1 - v_0)
            // p_0^-1 mod p_1, and the centered value X or X - Q.
            let mut out = Vec::with_capacity(d);
            let (low, high) = a.data.split_at(d);
            if let [p0, p1] = &self.primes[..] {
                let (m0, inv) = (self.prefix[1][0], self.inverse[1]);
                for (r0, r1) in low.iter().zip(high) {
                    let v1 = p1.mont_mul(p1.sub(*r1, p1.mont_mul(*r0, m0)), inv);
                    let x = u128::from(*r0) + u128::from(p0.p) * u128::from(v1);
                    out.push(if x > half {
                        x as i128 - q as i128
                    } else {
                        x as i128
                    });
                }
            } else {
                for r in low {
                    let x = u128::from(*r);
                    out.push(if x > half {
                        x as i128 - q as i128
                    } else {
                        x as i128
                    });
                }
            }
            return Some(out);
        }
        let mut v = [0u64; MAX_PRIMES];
        let mut m = [0u64; MAG_LIMBS];
        let mut out = Vec::with_capacity(d);
        for t in 0..d {
            let negative = self.digits(&a.data, t, &mut v);
            self.magnitude(&v, negative, &mut m);
            if m[2..].iter().any(|x| *x != 0) || m[1] >> 63 != 0 {
                return None;
            }
            let x = ((u128::from(m[1]) << 64) | u128::from(m[0])) as i128;
            out.push(if negative { -x } else { x });
        }
        Some(out)
    }

    /// $\lVert a \rVert_2^2$ of the centered representatives, exactly.
    ///
    /// # Panics
    /// Unless $a$ is an element of this ring.
    pub(crate) fn norm2_sq(&self, a: &Poly) -> BigUint {
        self.norm2_sq_all(core::slice::from_ref(a))
    }

    /// $\sum_i \lVert a_i \rVert_2^2$ of the centered representatives, exactly: the squared norm
    /// of the concatenation.
    ///
    /// # Panics
    /// Unless the entries are elements of this ring.
    pub(crate) fn norm2_sq_all(&self, a: &[Poly]) -> BigUint {
        if self.small.is_some() {
            let mut sum = crate::arith::SumSq::default();
            for x in a {
                sum.add_i128(&self.lift_i128(x).expect("Q < 2^124"));
            }
            return sum.value();
        }
        let mut acc = [0u64; ACC_LIMBS];
        let mut v = [0u64; MAX_PRIMES];
        let mut m = [0u64; MAG_LIMBS];
        for x in a {
            self.check(&[&x.data]);
            for t in 0..self.d {
                let negative = self.digits(&x.data, t, &mut v);
                self.magnitude(&v, negative, &mut m);
                add_square(&mut acc, &m);
            }
        }
        biguint_of(&acc)
    }

    /// $\lfloor x/2^k \rceil$ of the centered representative $x$ of each coefficient of $a$, in the
    /// basis of `target` (this ring, or another of the same degree), for $0 \le k \le 63$.
    ///
    /// The rounding is the one of Jindo's reference implementation: the centered remainder
    /// $\rho \equiv x \pmod{2^k}$ in $(-2^{k-1}, 2^{k-1}]$ is subtracted and the difference divided
    /// exactly, so a tie $x \equiv 2^{k-1}$ rounds down. In words: $x \bmod 2^{64}$ is
    /// $\sum_j v_j (M_j \bmod 2^{64})$, less $Q \bmod 2^{64}$ for a negative value, wrapping, which
    /// gives $\rho$, and the residue modulo a prime $p'$ of the target is
    /// $(x \bmod p' - \rho) 2^{-k} \bmod p'$ with $x \bmod p' = \sum_j v_j (M_j \bmod p')$, less
    /// $Q \bmod p'$ for a negative value. For $k = 0$ it is [`Ring::convert`].
    ///
    /// # Errors
    /// [`Error::Parameter`] for $k > 63$, [`Error::Shape`] for a target of another degree.
    ///
    /// # Panics
    /// Unless $a$ is an element of this ring.
    pub(crate) fn round_pow2(&self, a: &Poly, k: u32, target: &Ring) -> Result<Poly> {
        self.check(&[&a.data]);
        if k > 63 {
            return Err(Error::Parameter(format!(
                "rounding divides by 2^k for k <= 63, not k = {k}"
            )));
        }
        if target.d != self.d {
            return Err(Error::Shape(format!(
                "rounding from degree {} to degree {}",
                self.d, target.d
            )));
        }
        // Per target prime: M_j mod p' in Montgomery's form, Q mod p', and 2^-k in Montgomery's
        // form.
        let consts: Vec<(Vec<u64>, u64, u64)> = target
            .primes
            .iter()
            .map(|tp| {
                let q = tp.p;
                let mut prefix = Vec::with_capacity(self.primes.len());
                let mut acc = 1 % q;
                for prime in &self.primes {
                    prefix.push(tp.to_mont(acc));
                    acc = word::mul_mod(acc, prime.p, q);
                }
                let inv_two = q.div_ceil(2);
                let inv_pow = tp.to_mont(word::pow_mod(inv_two, u64::from(k), q));
                (prefix, acc, inv_pow)
            })
            .collect();
        let mask = if k == 0 { 0 } else { u64::MAX >> (64 - k) };
        let half = if k == 0 { 0 } else { 1u64 << (k - 1) };
        let d = self.d;
        let mut data = vec![0u64; target.primes.len() * d];
        let mut v = [0u64; MAX_PRIMES];
        for t in 0..d {
            let negative = self.digits(&a.data, t, &mut v);
            let mut low = v[..self.primes.len()]
                .iter()
                .zip(&self.prefix_wrap)
                .fold(0u64, |s, (vj, m)| s.wrapping_add(vj.wrapping_mul(*m)));
            if negative {
                low = low.wrapping_sub(self.modulus_wrap);
            }
            let r = low & mask;
            // r - 2^k in (-2^(k-1), 0) for r > 2^(k-1), computed in two's complement so that
            // k = 63 does not overflow.
            let rho = if r > half {
                r.wrapping_sub(1u64 << k) as i64
            } else {
                r as i64
            };
            for (l, (tp, (prefix, q_mod, inv_pow))) in target.primes.iter().zip(&consts).enumerate()
            {
                let mut x = 0;
                for (vj, c) in v[..self.primes.len()].iter().zip(prefix) {
                    x = tp.add(x, tp.mont_mul(*vj, *c));
                }
                if negative {
                    x = tp.sub(x, *q_mod);
                }
                data[l * d + t] = tp.mont_mul(tp.sub(x, tp.reduce_i64(rho)), *inv_pow);
            }
        }
        Ok(Poly { data })
    }

    /// $\lfloor x/2^k \rceil$ of the centered representative $x$ of each coefficient of $a$, as
    /// integers, with the ties of [`Ring::round_pow2`] (down), for $0 \le k \le 63$: from the
    /// lifts in `i128` when they lie below $2^{126}$ in absolute value, $(x - \rho)/2^k$ for the
    /// centered remainder $\rho$ of $x$ modulo $2^k$, else from [`Ring::round_pow2`] into this
    /// basis, lifted.
    ///
    /// # Errors
    /// [`Error::Parameter`] for $k > 63$, [`Error::Protocol`] if a rounded value leaves `i128`.
    ///
    /// # Panics
    /// Unless $a$ is an element of this ring.
    pub(crate) fn round_pow2_ints(&self, a: &Poly, k: u32) -> Result<Vec<i128>> {
        if k > 63 {
            return Err(Error::Parameter(format!(
                "rounding divides by 2^k for k <= 63, not k = {k}"
            )));
        }
        // Lifts below 2^126 in absolute value leave room for x - rho in i128.
        let lifted = self
            .lift_i128(a)
            .filter(|x| x.iter().all(|v| v.unsigned_abs() < 1 << 126));
        let Some(mut x) = lifted else {
            return self
                .lift_i128(&self.round_pow2(a, k, self)?)
                .ok_or_else(|| Error::Protocol("a rounded value leaves i128".into()));
        };
        if k > 0 {
            let mask = (1i128 << k) - 1;
            let half = 1i128 << (k - 1);
            for v in x.iter_mut() {
                // The remainder in [0, 2^k), then centered in (-2^(k-1), 2^(k-1)].
                let r = *v & mask;
                let rho = if r > half { r - (1i128 << k) } else { r };
                *v = (*v - rho) >> k;
            }
        }
        Ok(x)
    }

    /// The centered representative of each coefficient of $a$, written in the basis of `target`
    /// (of the same degree): its residues modulo the target's primes.
    ///
    /// # Errors
    /// [`Error::Shape`] for a target of another degree.
    ///
    /// # Panics
    /// Unless $a$ is an element of this ring.
    pub(crate) fn convert(&self, a: &Poly, target: &Ring) -> Result<Poly> {
        self.round_pow2(a, 0, target)
    }

    /// The integer product $a b \in \mathcal R$ of elements whose product has every coefficient
    /// of absolute value at most `bound`: their product in $\mathcal R_Q$, lifted. Whatever the
    /// sizes of the integers that $a$ and $b$ stand for, the product modulo $Q$ is the integer
    /// product modulo $Q$, and with $Q > 2 B$ the lift is exact.
    ///
    /// # Errors
    /// [`Error::Parameter`] unless $Q > 2B$.
    ///
    /// # Panics
    /// Unless both are elements of this ring.
    pub(crate) fn exact_mul(&self, a: &Poly, b: &Poly, bound: &BigUint) -> Result<Vec<BigInt>> {
        self.check_bound(bound)?;
        Ok(self.lift(&self.mul(a, b)))
    }

    /// The integer inner product $\sum_i a_i b_i \in \mathcal R$ of elements whose inner product has
    /// every coefficient of absolute value at most `bound`, as [`Ring::exact_mul`].
    ///
    /// # Errors
    /// [`Error::Parameter`] unless $Q > 2B$, [`Error::Shape`] unless the vectors have the same
    /// length.
    ///
    /// # Panics
    /// Unless the entries are elements of this ring.
    pub(crate) fn exact_inner(
        &self,
        a: &[Poly],
        b: &[Poly],
        bound: &BigUint,
    ) -> Result<Vec<BigInt>> {
        self.check_bound(bound)?;
        Ok(self.lift(&self.inner(a, b)?))
    }

    fn check_bound(&self, bound: &BigUint) -> Result<()> {
        if !self.covers(bound) {
            return Err(Error::Parameter(format!(
                "a basis of {} bits does not cover twice a bound of {} bits",
                self.modulus.bits(),
                bound.bits()
            )));
        }
        Ok(())
    }
}

/// The integer product $a b \in \mathcal R$ of degree $d$ for integer polynomials whose product has
/// every coefficient of absolute value at most `bound`, in the basis of [`Ring::covering`].
///
/// # Errors
/// As [`Ring::covering`], or [`Error::Shape`] unless both have $d$ coefficients.
pub(crate) fn exact_product(
    d: usize,
    a: &[BigInt],
    b: &[BigInt],
    bound: &BigUint,
) -> Result<Vec<BigInt>> {
    let ring = Ring::covering(d, bound)?;
    ring.exact_mul(&ring.from_bigint(a)?, &ring.from_bigint(b)?, bound)
}

/// The terms $(t, \pm 1)$ of a ternary element given by its coefficients (as kafes-sampling's
/// `l1ball::sample_sparse` draws challenges), in increasing order of $t$: the form that
/// [`Ring::mul_sparse`] and `Encoding::mul_sparse` take.
///
/// # Errors
/// [`Error::Shape`] for a coefficient outside $\lbrace -1, 0, 1 \rbrace$.
pub(crate) fn sparse_terms(c: &[i64]) -> Result<Vec<(usize, i8)>> {
    c.iter()
        .enumerate()
        .filter(|(_, x)| **x != 0)
        .map(|(t, x)| match x {
            1 => Ok((t, 1)),
            -1 => Ok((t, -1)),
            _ => Err(Error::Shape(format!(
                "a ternary element has coefficients in {{-1, 0, 1}}, not {x}"
            ))),
        })
        .collect()
}

/// $\mathrm{out} \leftarrow \mathrm{out} + x \bmod p$, entry by entry, for residues below $p <
/// 2^{62}$: a loop that vectorizes.
#[inline(always)]
fn add_assign_mod(out: &mut [u64], x: &[u64], p: u64) {
    for (o, x) in out.iter_mut().zip(x) {
        let s = *o + *x;
        *o = if s >= p { s - p } else { s };
    }
}

/// $\mathrm{out} \leftarrow \mathrm{out} - x \bmod p$, entry by entry, for residues below $p <
/// 2^{62}$.
#[inline(always)]
fn sub_assign_mod(out: &mut [u64], x: &[u64], p: u64) {
    for (o, x) in out.iter_mut().zip(x) {
        let s = *o + p - *x;
        *o = if s >= p { s - p } else { s };
    }
}

/// $\mathrm{acc} \leftarrow \mathrm{acc} + m^2$ on limbs.
fn add_square(acc: &mut [u64; ACC_LIMBS], m: &[u64; MAG_LIMBS]) {
    let len = m.iter().rposition(|x| *x != 0).map_or(0, |i| i + 1);
    if len == 0 {
        return;
    }
    let mut square = [0u64; 2 * MAG_LIMBS];
    for i in 0..len {
        let mut carry = 0u128;
        for j in 0..len {
            let s = u128::from(square[i + j]) + u128::from(m[i]) * u128::from(m[j]) + carry;
            square[i + j] = s as u64;
            carry = s >> 64;
        }
        square[i + len] = carry as u64;
    }
    let mut carry = false;
    for (i, a) in acc.iter_mut().enumerate() {
        let x = if i < 2 * len { square[i] } else { 0 };
        let (s, c1) = a.overflowing_add(x);
        let (s, c2) = s.overflowing_add(u64::from(carry));
        *a = s;
        carry = c1 | c2;
        if i >= 2 * len && !carry {
            break;
        }
    }
    debug_assert!(!carry, "a sum of squares beyond the accumulator");
}

#[cfg(test)]
mod tests;
