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
//! prime gets kafes-math's [`NttPlan`] for the root $\psi = x^{(p-1)/2d}$ of its least quadratic
//! non-residue $x$ (so $\psi^d = -1$ and $\psi$ has order $2d$).
//!
//! **Elements.** A [`Poly`] holds the coefficients' residues and an [`Eval`] the evaluations
//! $a(\psi_l^{2j+1})$ of the transforms, both prime by prime ($L d$ words, the residues modulo
//! $p_l$ at $[l d, (l+1) d)$), reduced. A [`Prepared`] operand is an [`Eval`] in Montgomery's form
//! (each residue times $2^{64} \bmod p_l$), so that its product with an [`Eval`] costs one
//! Montgomery reduction. The matrices of the commitments are prepared once
//! ([`PreparedMatrix`]).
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
use crate::word;
use crate::zp::biguint_of;
use kafes_math::ntt::{MAX_DEGREE, NTT_PRIMES, NttPlan};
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
/// for $R = 2^{64}$ and its transform plan.
#[derive(Clone, Debug)]
pub(crate) struct Prime {
    p: u64,
    /// $-p^{-1} \bmod 2^{64}$.
    neg_inv: u64,
    /// $2^{128} \bmod p$: Montgomery's product by it is the product by $2^{64}$.
    r2: u64,
    plan: NttPlan,
}

impl Prime {
    /// The prime $p$ (checked by the caller) and its plan for degree $d$.
    fn new(p: u64, d: usize) -> Result<Self> {
        let plan = NttPlan::new(p, d, root_of_unity(p, d))?;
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
            plan,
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

    /// $x \bmod p$ for a signed word.
    fn reduce_i64(&self, x: i64) -> u64 {
        let r = x.unsigned_abs() % self.p;
        if x < 0 { self.neg(r) } else { r }
    }

    /// $x \bmod p$ for a signed double word.
    fn reduce_i128(&self, x: i128) -> u64 {
        let r = (x.unsigned_abs() % u128::from(self.p)) as u64;
        if x < 0 { self.neg(r) } else { r }
    }

    /// $x \bmod p$ for the integer of little-endian limbs: Horner's rule in $2^{64}$, each step a
    /// product by $2^{64}$ in Montgomery's form.
    fn reduce_limbs(&self, limbs: impl DoubleEndedIterator<Item = u64>) -> u64 {
        limbs
            .rev()
            .fold(0, |r, limb| self.add(self.to_mont(r), limb % self.p))
    }
}

/// The primitive $2d$-th root of unity $x^{(p-1)/2d}$ modulo a prime $p \equiv 1 \pmod{2d}$, for the
/// least quadratic non-residue $x$: $\psi^d = x^{(p-1)/2} = -1$ by Euler's criterion, and $d$ is a
/// power of two, so $\psi$ has order $2d$.
fn root_of_unity(p: u64, d: usize) -> u64 {
    let x = (2..p)
        .find(|x| word::pow_mod(*x, (p - 1) / 2, p) == p - 1)
        .expect("an odd prime has a quadratic non-residue");
    word::pow_mod(x, (p - 1) / (2 * d as u64), p)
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
        Ok(Self {
            d,
            primes,
            prefix,
            inverse,
            half,
            prefix_wrap,
            modulus_wrap: wrap,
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

    /// The evaluations of residues, prime by prime, as [`Ring::from_residues`] checks them.
    ///
    /// # Errors
    /// As [`Ring::from_residues`].
    pub(crate) fn eval_from_residues(&self, data: Vec<u64>) -> Result<Eval> {
        self.check_residues(&data)?;
        Ok(Eval { data })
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
        Ok(Poly {
            data: self.build(|prime, t| prime.reduce_i64(a[t])),
        })
    }

    /// The element of non-negative coefficients (the encodings of [`crate::celpc`]).
    ///
    /// # Errors
    /// [`Error::Shape`] unless there are $d$ coefficients.
    pub(crate) fn from_u64(&self, a: &[u64]) -> Result<Poly> {
        self.check_len(a.len())?;
        Ok(Poly {
            data: self.build(|prime, t| a[t] % prime.p),
        })
    }

    /// The element of signed coefficients of two words.
    ///
    /// # Errors
    /// [`Error::Shape`] unless there are $d$ coefficients.
    pub(crate) fn from_i128(&self, a: &[i128]) -> Result<Poly> {
        self.check_len(a.len())?;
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
        self.check(&[&a.data]);
        let mut data = a.data.clone();
        for (prime, chunk) in self.primes.iter().zip(data.chunks_exact_mut(self.d)) {
            prime.plan.forward(chunk).expect("a chunk has d residues");
        }
        Eval { data }
    }

    /// The element of evaluations $a$.
    ///
    /// # Panics
    /// Unless $a$ is an element of this ring.
    pub(crate) fn intt(&self, a: &Eval) -> Poly {
        self.check(&[&a.data]);
        let mut data = a.data.clone();
        for (prime, chunk) in self.primes.iter().zip(data.chunks_exact_mut(self.d)) {
            prime.plan.inverse(chunk).expect("a chunk has d residues");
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
        let mut acc = Eval {
            data: vec![0; self.primes.len() * self.d],
        };
        for (x, y) in a.iter().zip(b) {
            self.mul_add_prepared(&mut acc, &self.prepare(x), &self.ntt(y));
        }
        Ok(self.intt(&acc))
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

    /// $M v$: the transforms of $v$, the products with the prepared entries accumulated row by row,
    /// and one inverse transform per row.
    ///
    /// # Errors
    /// [`Error::Shape`] unless $v$ has one entry per column.
    ///
    /// # Panics
    /// Unless the entries are elements of this ring.
    pub(crate) fn mat_vec(&self, m: &PreparedMatrix, v: &[Poly]) -> Result<Vec<Poly>> {
        if v.len() != m.cols {
            return Err(Error::Shape(format!(
                "a matrix of {} columns times a vector of {} entries",
                m.cols,
                v.len()
            )));
        }
        let v: Vec<Eval> = v.iter().map(|x| self.ntt(x)).collect();
        Ok((0..m.rows)
            .map(|i| {
                let mut acc = Eval {
                    data: vec![0; self.primes.len() * self.d],
                };
                for (a, x) in m.entries[i * m.cols..(i + 1) * m.cols].iter().zip(&v) {
                    self.mul_add_prepared(&mut acc, a, x);
                }
                self.intt(&acc)
            })
            .collect())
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
        self.check(&[&a.data]);
        check_terms(c, self.d)?;
        let d = self.d;
        let mut data = vec![0u64; a.data.len()];
        for ((prime, x), out) in self.chunks(&a.data).zip(data.chunks_exact_mut(d)) {
            for &(t, sign) in c {
                for (j, xj) in x.iter().enumerate() {
                    // X^t a_j X^j = a_j X^(j+t), and X^(j+t) = -X^(j+t-d) past the degree.
                    let (m, wrapped) = if j + t < d {
                        (j + t, false)
                    } else {
                        (j + t - d, true)
                    };
                    out[m] = if wrapped == (sign < 0) {
                        prime.add(out[m], *xj)
                    } else {
                        prime.sub(out[m], *xj)
                    };
                }
            }
        }
        Ok(Poly { data })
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
        for j in (0..self.primes.len()).rev() {
            let p = u128::from(self.primes[j].p);
            let mut carry = u128::from(digit(j));
            for limb in out.iter_mut() {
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
