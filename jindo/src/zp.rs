//! The prime field $\mathbb Z_p$ of Jindo, $p = b^k + 1$ of 128 to 1024 bits, with a runtime
//! modulus.
//!
//! Jindo commits to polynomials over $\mathbb F = \mathbb Z_p$ for a prime $p = b^{d/\gamma} + 1$
//! (the paper's Section 4.1 and Lemma 5), and encodes each element as its $k = d/\gamma$ digits of
//! base $b$ ([`crate::celpc`]). This module is the field: [`Zp`] holds $p$, its base $b$, its
//! number of digits $k$ and the constants of Montgomery's multiplication, and [`Fp`] is an
//! element.
//!
//! **Representation.** An element is held in Montgomery's form $a R \bmod p$ with
//! $R = 2^{64n}$, where $n = \lceil \log_2(p + 1) / 64 \rceil$ is the number of 64-bit limbs of
//! $p$, fully reduced, in a fixed array of [`MAX_LIMBS`] limbs whose limbs from $n$ on are zero.
//! So equal elements have equal limbs, and an element of any field fits one type, at the cost of
//! 128 bytes per element. Products are Montgomery's CIOS products on $n$ limbs.
//!
//! **The modulus.** [`Zp::new`] takes $b$ and $k$ and [`Zp::from_modulus`] takes $p$, and both
//! check that $b$ is even with $2 \le b < 2^{64}$ (every field of the paper and of its reference
//! implementation has $b < 2^{32}$), that $p$ has 128 to 1024 bits and that $p$ is prime. The test
//! of primality is a proof: a strong-probable-prime test to the twelve primes from 2 to 37 as
//! bases rejects composites quickly, and Pocklington's criterion then certifies $p$ from the factorization of
//! $p - 1 = b^k$, whose primes are those of the word $b$ ([`Zp::new`] states the criterion).
//!
//! **Encodings.** An element's canonical bytes are its value in $[0, p)$, little-endian, in
//! $\lceil \log_2(p + 1)/8 \rceil$ bytes. Decoding rejects other lengths and values $\ge p$.

use crate::error::{Error, Result};
use crate::word;
use num_bigint::{BigInt, BigUint, Sign};
use num_traits::{One, Zero};
use rand::Rng;

/// The fewest bits of $p$: fields of 128 bits and more, as the paper's Section 1.1 states.
pub(crate) const MIN_BITS: u64 = 128;

/// The most bits of $p$: fields of up to 1024 bits, as the paper's Section 1.1 states.
pub(crate) const MAX_BITS: u64 = 1024;

/// The limbs of an element: $1024 / 64$.
pub(crate) const MAX_LIMBS: usize = 16;

/// The bases of the strong-probable-prime test that runs before the proof of primality.
const MR_BASES: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];

/// The bases $a = 2, 3, \dots$ that Pocklington's criterion tries for each prime factor $q$ of
/// $b$ before giving up. For a prime $p$ a base fails for $q$ only if it is a $q$-th power modulo
/// $p$, which a fraction $1/q$ of the residues are, so in practice one of the first few serves.
const MAX_WITNESS: u64 = 1024;

/// The limbs of an element or of the modulus, least significant first.
type Limbs = [u64; MAX_LIMBS];

/// An element of $\mathbb Z_p$, in Montgomery's form for the [`Zp`] that made it.
///
/// The value is meaningful only together with its field: operations go through [`Zp`]. The zero
/// element is all-zero limbs in every field ([`Fp::ZERO`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default)]
pub struct Fp([u64; MAX_LIMBS]);

impl Fp {
    /// Zero, in every field.
    pub const ZERO: Self = Self([0; MAX_LIMBS]);
}

/// The prime field $\mathbb Z_p$ for $p = b^k + 1$, with $b$ even, $2 \le b < 2^{64}$ and $p$ of
/// 128 to 1024 bits.
#[derive(Clone, Debug)]
pub struct Zp {
    /// $p$, in the first `n` limbs.
    p: Limbs,
    /// $p - 2$, the exponent of inverses.
    p_minus_2: Limbs,
    /// The number of limbs of $p$.
    n: usize,
    /// $-p^{-1} \bmod 2^{64}$.
    neg_inv: u64,
    /// $R^2 \bmod p$ for $R = 2^{64n}$, a plain value: Montgomery's product by it converts a
    /// value to Montgomery's form.
    r2: Limbs,
    /// One, $R \bmod p$.
    one: Fp,
    /// $b$ as an element.
    b_elem: Fp,
    b: u64,
    k: u32,
    bits: u64,
    bytes: usize,
    modulus: BigUint,
}

// The conversions `from_*` are methods of the field, as kafes-math's `Ring::from_coeffs` is a
// method of its ring.
#[allow(clippy::wrong_self_convention)]
impl Zp {
    /// The field of $p = b^k + 1$.
    ///
    /// The checks: $b$ even with $b \ge 2$, $k \ge 1$, $p$ of 128 to 1024 bits, $k$ a power of two
    /// (for $k$ with an odd factor $m > 1$, $b^{k/m} + 1$ divides $p$), and $p$ prime. Primality is
    /// proven by Pocklington's criterion: if for every prime $q \mid p - 1$ some $a_q$ has
    /// $a_q^{p-1} \equiv 1$ and $\gcd(a_q^{(p-1)/q} - 1, p) = 1$, then $p$ is prime. (Proof: for a
    /// prime $r \mid p$, the order of $a_q$ modulo $r$ divides $p - 1$ and not $(p-1)/q$, so the
    /// power of $q$ in $p - 1$ divides $r - 1$. So $p - 1$ divides $r - 1$ and $r = p$.) The primes
    /// $q$ are those of $b$, found by trial division and Pollard's rho with a deterministic
    /// Miller-Rabin test on words, and the bases tried are $a = 2, 3, \dots$ up to 1024.
    ///
    /// # Errors
    /// [`Error::Parameter`] if a check fails, naming it. For a prime $p$ whose small integers up
    /// to 1024 are all $q$-th powers for some $q$ (no field of the tests comes near),
    /// the error says that primality could not be certified.
    pub fn new(b: u64, k: u32) -> Result<Self> {
        if b < 2 || !b.is_multiple_of(2) {
            return Err(Error::Parameter(format!(
                "the base b = {b} of p = b^k + 1 must be even and at least 2"
            )));
        }
        // b >= 2, so p >= 2^k + 1: k above MAX_BITS is too large, and is refused before b^k is
        // formed.
        if k == 0 || u64::from(k) > MAX_BITS {
            return Err(Error::Parameter(format!(
                "the exponent k = {k} of p = b^k + 1 must be in [1, {MAX_BITS}]"
            )));
        }
        let modulus = BigUint::from(b).pow(k) + 1u32;
        let bits = modulus.bits();
        if !(MIN_BITS..=MAX_BITS).contains(&bits) {
            return Err(Error::Parameter(format!(
                "p = b^k + 1 has {bits} bits, outside [{MIN_BITS}, {MAX_BITS}]"
            )));
        }
        if !k.is_power_of_two() {
            return Err(Error::Parameter(format!(
                "p = b^k + 1 is composite: k = {k} has an odd factor"
            )));
        }
        let field = Self::montgomery(modulus, b, k);
        field.certify_prime()?;
        Ok(field)
    }

    /// The field of a prime $p$ with $p - 1 = b^k$, taking the largest such $k$ (a power of two:
    /// integer square roots of $p - 1$ while they are exact), as the reference implementation does.
    ///
    /// # Errors
    /// [`Error::Parameter`] if $p$ is not of 128 to 1024 bits, if $b$ for that $k$ is $2^{64}$ or
    /// more, or as [`Zp::new`].
    pub fn from_modulus(p: &BigUint) -> Result<Self> {
        let bits = p.bits();
        if !(MIN_BITS..=MAX_BITS).contains(&bits) {
            return Err(Error::Parameter(format!(
                "p has {bits} bits, outside [{MIN_BITS}, {MAX_BITS}]"
            )));
        }
        let mut base = p - 1u32;
        let mut k = 1u32;
        loop {
            let root = base.sqrt();
            if &root * &root != base {
                break;
            }
            base = root;
            k *= 2;
        }
        let digits = base.to_u64_digits();
        let b = match digits.as_slice() {
            [b] => *b,
            _ => {
                return Err(Error::Parameter(format!(
                    "p - 1 = b^k with k = {k} needs b of {} bits, more than 64",
                    base.bits()
                )));
            }
        };
        Self::new(b, k)
    }

    /// The constants of Montgomery's arithmetic modulo an odd $p$ of at most [`MAX_LIMBS`] limbs.
    fn montgomery(modulus: BigUint, b: u64, k: u32) -> Self {
        let digits = modulus.to_u64_digits();
        let n = digits.len();
        debug_assert!((1..=MAX_LIMBS).contains(&n) && digits[0] % 2 == 1);
        let mut p = [0u64; MAX_LIMBS];
        p[..n].copy_from_slice(&digits);
        // p0^-1 mod 2^64 by Newton's iteration x <- x (2 - p0 x), which doubles the number of
        // correct low bits: 1 bit for x = 1 (p0 is odd), 64 after six steps.
        let mut x: u64 = 1;
        for _ in 0..6 {
            x = x.wrapping_mul(2u64.wrapping_sub(p[0].wrapping_mul(x)));
        }
        debug_assert_eq!(p[0].wrapping_mul(x), 1);
        let to_limbs = |v: &BigUint| {
            let mut out = [0u64; MAX_LIMBS];
            for (o, d) in out.iter_mut().zip(v.to_u64_digits()) {
                *o = d;
            }
            out
        };
        let r = (BigUint::one() << (64 * n)) % &modulus;
        let r2 = (BigUint::one() << (128 * n)) % &modulus;
        let bits = modulus.bits();
        let mut field = Self {
            p,
            p_minus_2: to_limbs(&(&modulus - 2u32)),
            n,
            neg_inv: x.wrapping_neg(),
            r2: to_limbs(&r2),
            one: Fp(to_limbs(&r)),
            b_elem: Fp::ZERO,
            b,
            k,
            bits,
            bytes: bits.div_ceil(8) as usize,
            modulus,
        };
        field.b_elem = field.from_u64(b);
        field
    }

    /// Reject composites by the strong-probable-prime test to [`MR_BASES`], then prove primality
    /// by Pocklington's criterion with the prime factors of $b$ (see [`Zp::new`]).
    fn certify_prime(&self) -> Result<()> {
        let composite = || {
            Err(Error::Parameter(format!(
                "p = {}^{} + 1 is composite",
                self.b, self.k
            )))
        };
        if !self.strong_probable_prime() {
            return composite();
        }
        let p_minus_1 = &self.modulus - 1u32;
        for q in word::prime_factors(self.b) {
            let exponent = (&p_minus_1 / q).to_u64_digits();
            let mut certified = false;
            for a in 2..=MAX_WITNESS {
                let x = self.pow_limbs(&self.from_u64(a), &exponent);
                if x == self.one {
                    continue;
                }
                if self.pow_u64(&x, q) != self.one {
                    // a^(p-1) != 1: Fermat's little theorem fails.
                    return composite();
                }
                // x != 1, so x - 1 lies in [1, p - 2] (x = 0 failed the line above).
                if gcd(self.to_biguint(&x) - 1u32, self.modulus.clone()) != BigUint::one() {
                    return composite();
                }
                certified = true;
                break;
            }
            if !certified {
                return Err(Error::Parameter(format!(
                    "the primality of p = {}^{} + 1 could not be certified for the factor {q} \
                     of b with bases up to {MAX_WITNESS}",
                    self.b, self.k
                )));
            }
        }
        Ok(())
    }

    /// The strong-probable-prime test of $p$ to every base of [`MR_BASES`].
    fn strong_probable_prime(&self) -> bool {
        // p - 1 = 2^s t with t odd.
        let p_minus_1 = &self.modulus - 1u32;
        let s = p_minus_1.trailing_zeros().unwrap_or(0);
        let t = (&p_minus_1 >> s).to_u64_digits();
        let minus_one = self.neg(&self.one);
        'bases: for a in MR_BASES {
            let mut x = self.pow_limbs(&self.from_u64(a), &t);
            if x == self.one || x == minus_one {
                continue;
            }
            for _ in 1..s {
                x = self.mul(&x, &x);
                if x == minus_one {
                    continue 'bases;
                }
            }
            return false;
        }
        true
    }

    /// $p$.
    pub fn modulus(&self) -> &BigUint {
        &self.modulus
    }

    /// The base $b$ of $p = b^k + 1$.
    pub fn base(&self) -> u64 {
        self.b
    }

    /// The number of digits $k$ of $p = b^k + 1$.
    pub fn digits(&self) -> u32 {
        self.k
    }

    /// The bit length of $p$.
    pub fn bits(&self) -> u64 {
        self.bits
    }

    /// The length of canonical encodings: $\lceil \log_2(p + 1)/8 \rceil$ bytes.
    pub fn byte_len(&self) -> usize {
        self.bytes
    }

    /// The number of 64-bit limbs of $p$.
    pub(crate) fn limbs(&self) -> usize {
        self.n
    }

    /// Zero.
    pub fn zero(&self) -> Fp {
        Fp::ZERO
    }

    /// One.
    pub fn one(&self) -> Fp {
        self.one
    }

    /// The base $b$ as an element.
    pub(crate) fn base_elem(&self) -> Fp {
        self.b_elem
    }

    /// Whether $a = 0$.
    pub fn is_zero(&self, a: &Fp) -> bool {
        *a == Fp::ZERO
    }

    /// Whether `a` can be an element of this field: its limbs from [`Zp::limbs`] on are zero and
    /// its value is below $p$. Elements of another field may fail this check, or pass it as some
    /// element of this one.
    pub(crate) fn is_valid(&self, a: &Fp) -> bool {
        a.0[self.n..].iter().fold(0, |acc, x| acc | x) == 0 && less(&a.0, &self.p, self.n)
    }

    /// $a + b$.
    pub fn add(&self, a: &Fp, b: &Fp) -> Fp {
        match self.n {
            2 => self.add_n(a, b, 2),
            3 => self.add_n(a, b, 3),
            4 => self.add_n(a, b, 4),
            8 => self.add_n(a, b, 8),
            n => self.add_n(a, b, n),
        }
    }

    /// [`Zp::add`] on `n` limbs, inlined into each case of a constant `n`.
    #[inline(always)]
    fn add_n(&self, a: &Fp, b: &Fp, n: usize) -> Fp {
        let mut s = [0u64; MAX_LIMBS];
        let mut carry = false;
        for ((s, x), y) in s[..n].iter_mut().zip(&a.0[..n]).zip(&b.0[..n]) {
            let (t, c1) = x.overflowing_add(*y);
            let (t, c2) = t.overflowing_add(u64::from(carry));
            *s = t;
            carry = c1 | c2;
        }
        // a + b < 2p: one subtraction reduces it, and with a carry the wrapping subtraction on n
        // limbs is exact because the result is below p.
        if carry || !less(&s, &self.p, n) {
            sub_assign(&mut s, &self.p, n);
        }
        Fp(s)
    }

    /// $a - b$.
    pub fn sub(&self, a: &Fp, b: &Fp) -> Fp {
        match self.n {
            2 => self.sub_n(a, b, 2),
            3 => self.sub_n(a, b, 3),
            4 => self.sub_n(a, b, 4),
            8 => self.sub_n(a, b, 8),
            n => self.sub_n(a, b, n),
        }
    }

    /// [`Zp::sub`] on `n` limbs, inlined into each case of a constant `n`.
    #[inline(always)]
    fn sub_n(&self, a: &Fp, b: &Fp, n: usize) -> Fp {
        let mut d = a.0;
        if sub_assign(&mut d, &b.0, n) {
            add_assign(&mut d, &self.p, n);
        }
        Fp(d)
    }

    /// $-a$.
    pub fn neg(&self, a: &Fp) -> Fp {
        if self.is_zero(a) {
            return Fp::ZERO;
        }
        let mut d = self.p;
        sub_assign(&mut d, &a.0, self.n);
        Fp(d)
    }

    /// $a b$.
    pub fn mul(&self, a: &Fp, b: &Fp) -> Fp {
        Fp(self.mont_mul(&a.0, &b.0))
    }

    /// $a^e$ for a word $e$, with $a^0 = 1$.
    pub fn pow_u64(&self, a: &Fp, e: u64) -> Fp {
        self.pow_limbs(a, &[e])
    }

    /// $a^e$ for any $e \ge 0$, with $a^0 = 1$.
    pub fn pow(&self, a: &Fp, e: &BigUint) -> Fp {
        self.pow_limbs(a, &e.to_u64_digits())
    }

    /// $a^e$ for $e$ given by its limbs, least significant first: left-to-right square and
    /// multiply.
    fn pow_limbs(&self, a: &Fp, e: &[u64]) -> Fp {
        let mut r = self.one;
        for limb in e.iter().rev() {
            for bit in (0..64).rev() {
                r = self.mul(&r, &r);
                if (limb >> bit) & 1 == 1 {
                    r = self.mul(&r, a);
                }
            }
        }
        r
    }

    /// $a^{-1}$ for $a \ne 0$ (as $a^{p-2}$), `None` for $a = 0$.
    pub fn inv(&self, a: &Fp) -> Option<Fp> {
        if self.is_zero(a) {
            return None;
        }
        Some(self.pow_limbs(a, &self.p_minus_2[..self.n]))
    }

    /// The element $v$ (every word is below $p$, as $p > 2^{127}$).
    pub fn from_u64(&self, v: u64) -> Fp {
        let mut x = [0u64; MAX_LIMBS];
        x[0] = v;
        self.to_mont(&x)
    }

    /// The element $v \bmod p$.
    pub fn from_u128(&self, v: u128) -> Fp {
        let mut x = [0u64; MAX_LIMBS];
        x[0] = v as u64;
        x[1] = (v >> 64) as u64;
        // p > 2^127, so v < 2^128 < 2p: one subtraction reduces it.
        if !less(&x, &self.p, self.n) {
            sub_assign(&mut x, &self.p, self.n);
        }
        self.to_mont(&x)
    }

    /// The element $v \bmod p$ for a signed word.
    pub fn from_i64(&self, v: i64) -> Fp {
        let a = self.from_u64(v.unsigned_abs());
        if v < 0 { self.neg(&a) } else { a }
    }

    /// The element $v \bmod p$ for a signed double word.
    pub fn from_i128(&self, v: i128) -> Fp {
        let a = self.from_u128(v.unsigned_abs());
        if v < 0 { self.neg(&a) } else { a }
    }

    /// The element $v \bmod p$ for any non-negative integer.
    pub fn reduce_biguint(&self, v: &BigUint) -> Fp {
        let r = if v < &self.modulus {
            v.clone()
        } else {
            v % &self.modulus
        };
        self.to_mont(&limbs_of(&r))
    }

    /// The element $v \bmod p$ for any integer.
    pub fn reduce_bigint(&self, v: &BigInt) -> Fp {
        let a = self.reduce_biguint(v.magnitude());
        if v.sign() == Sign::Minus {
            self.neg(&a)
        } else {
            a
        }
    }

    /// The element of canonical value $v$.
    ///
    /// # Errors
    /// [`Error::Range`] if $v \ge p$.
    pub fn from_biguint(&self, v: &BigUint) -> Result<Fp> {
        if v >= &self.modulus {
            return Err(Error::Range("a field element must be below p".into()));
        }
        Ok(self.to_mont(&limbs_of(v)))
    }

    /// The canonical value of $a$, in $[0, p)$.
    pub fn to_biguint(&self, a: &Fp) -> BigUint {
        biguint_of(&self.canonical(a)[..self.n])
    }

    /// The canonical value of $a$, in $[0, p)$, as limbs (least significant first, the limbs from
    /// [`Zp::limbs`] on zero): Montgomery's reduction of the limbs of $a$, $a R^{-1} \bmod p$, the
    /// product by one without its multiplications.
    #[inline]
    pub(crate) fn canonical(&self, a: &Fp) -> [u64; MAX_LIMBS] {
        // The limbs sliced to a constant length in each case, so that they are copied in place.
        match self.n {
            2 => self.redc_n(&a.0[..2], 2),
            3 => self.redc_n(&a.0[..3], 3),
            4 => self.redc_n(&a.0[..4], 4),
            8 => self.redc_n(&a.0[..8], 8),
            n => self.redc_n(&a.0[..n], n),
        }
    }

    /// Montgomery's reduction $x R^{-1} \bmod p$ in $[0, p)$ of an integer $x < p R$ given by at
    /// most $2n$ limbs (least significant first): for each of the $n$ low limbs, $m p$ with $m =
    /// t_i (-p^{-1}) \bmod 2^{64}$ is added at that limb, which clears it, and the high $n$ limbs
    /// that remain hold $(x + M p)/R < 2p$, which one subtraction reduces.
    fn redc_wide(&self, x: &[u64]) -> Limbs {
        match self.n {
            2 => self.redc_n(x, 2),
            3 => self.redc_n(x, 3),
            4 => self.redc_n(x, 4),
            8 => self.redc_n(x, 8),
            n => self.redc_n(x, n),
        }
    }

    /// [`Zp::redc_wide`] on `n` limbs, inlined into each case of a constant `n`.
    #[inline(always)]
    fn redc_n(&self, x: &[u64], n: usize) -> Limbs {
        debug_assert!(x.len() <= 2 * n);
        let mut t = [0u64; 2 * MAX_LIMBS + 2];
        copy_limbs(&mut t, x, 2 * n);
        self.redc_steps(&mut t, n);
        let mut out = [0u64; MAX_LIMBS];
        out[..n].copy_from_slice(&t[n..2 * n]);
        if t[2 * n] != 0 || !less(&out, &self.p, n) {
            sub_assign(&mut out, &self.p, n);
        }
        out
    }

    /// The $n$ steps of Montgomery's reduction on $t$ (of at most $2n + 1$ limbs, the last below
    /// $2^{63}$): step $i$ adds $m p$ at limb $i$, with $m = t_i (-p^{-1}) \bmod 2^{64}$, which
    /// clears limb $i$. The carry out of limb $i + n$ (at most 1) is held and added with the next
    /// step's at limb $i + n + 1$, the last into limb $2n$, which leaves $(t + M p)/R$ in limbs
    /// $n$ to $2n$.
    #[inline(always)]
    fn redc_steps(&self, t: &mut [u64; 2 * MAX_LIMBS + 2], n: usize) {
        let p = &self.p;
        let mut high = 0u64;
        for i in 0..n {
            let m = u128::from(t[i].wrapping_mul(self.neg_inv));
            let mut carry = 0u64;
            for j in 0..n {
                let s = u128::from(t[i + j]) + m * u128::from(p[j]) + u128::from(carry);
                t[i + j] = s as u64;
                carry = (s >> 64) as u64;
            }
            let s = u128::from(t[i + n]) + u128::from(carry) + u128::from(high);
            t[i + n] = s as u64;
            high = (s >> 64) as u64;
        }
        t[2 * n] += high;
    }

    /// $\sum_j c_j m_{j,u}$ for every index $u$, for elements $c_j$ and vectors $m_j$ of signed
    /// words of one length: the products are summed without reduction, the positive and the
    /// negative ones apart, in $n + 2$ limbs, and each sum is reduced once. The factors are $c_j
    /// R^2 \bmod p$, the Montgomery form of the limbs $c_j R$ of $c_j$, so that Montgomery's
    /// reduction of a sum $\sum_j (c_j R^2) m_{j,u}$ gives $(\sum_j c_j m_{j,u}) R$, the Montgomery
    /// form of the result, as long as the sum stays below $p R$: $J 2^{63} < R$ for $J$ terms,
    /// which holds for $n \ge 2$ limbs and any $J < 2^{65}$.
    ///
    /// # Panics
    /// Unless there are as many vectors as elements, all of one length.
    pub(crate) fn combine_i64(&self, c: &[Fp], m: &[&[i64]]) -> Vec<Fp> {
        assert_eq!(c.len(), m.len(), "one vector per element");
        let n = self.n;
        let len = m.first().map_or(0, |x| x.len());
        assert!(m.iter().all(|x| x.len() == len), "vectors of one length");
        // Per index: the positive sum, then the negative one, w limbs each.
        let w = n + 2;
        let mut sums = vec![0u64; 2 * w * len];
        for (cj, mj) in c.iter().zip(m) {
            let a = self.mont_mul(&cj.0, &self.r2);
            for (sum, x) in sums.chunks_exact_mut(2 * w).zip(mj.iter()) {
                let (pos, neg) = sum.split_at_mut(w);
                let target = if *x >= 0 { pos } else { neg };
                let x = u128::from(x.unsigned_abs());
                let mut carry = 0u64;
                for (t, ai) in target[..n].iter_mut().zip(&a[..n]) {
                    let s = u128::from(*t) + u128::from(*ai) * x + u128::from(carry);
                    *t = s as u64;
                    carry = (s >> 64) as u64;
                }
                let s = u128::from(target[n]) + u128::from(carry);
                target[n] = s as u64;
                target[n + 1] += (s >> 64) as u64;
            }
        }
        sums.chunks_exact(2 * w)
            .map(|sum| {
                let (pos, neg) = sum.split_at(w);
                self.sub(&Fp(self.redc_wide(pos)), &Fp(self.redc_wide(neg)))
            })
            .collect()
    }

    /// $\sum_j c_j x_{j,u}$ for every index $u$, for elements $c_j$ and vectors $x_j$ of elements
    /// of one length: for fields of 2, 3, 4 and 8 limbs the products $c_j x_{j,u}$ of the
    /// Montgomery forms are summed without reduction in $2n + 1$ limbs, and each sum is reduced
    /// once ([`Zp::reduce_sum`]), else each product is reduced. The same elements either way.
    ///
    /// # Panics
    /// Unless there are as many vectors as elements, all of one length.
    pub(crate) fn combine(&self, c: &[Fp], x: &[&[Fp]]) -> Vec<Fp> {
        assert_eq!(c.len(), x.len(), "one vector per element");
        let len = x.first().map_or(0, |v| v.len());
        assert!(x.iter().all(|v| v.len() == len), "vectors of one length");
        match self.n {
            2 => self.combine_n::<2>(c, x, len),
            3 => self.combine_n::<3>(c, x, len),
            4 => self.combine_n::<4>(c, x, len),
            8 => self.combine_n::<8>(c, x, len),
            _ => {
                let mut out = vec![self.zero(); len];
                for (cj, xj) in c.iter().zip(x) {
                    for (o, e) in out.iter_mut().zip(xj.iter()) {
                        *o = self.add(o, &self.mul(cj, e));
                    }
                }
                out
            }
        }
    }

    /// [`Zp::combine`] on `N` limbs: each product $c_j x_{j,u}$ of two values below $p < R$
    /// written in $2N$ limbs by the schoolbook method and added to the sum of its index in $2N +
    /// 1$ limbs, which holds $J p^2 < J R^2$ for $J < 2^{64}$ terms.
    #[allow(clippy::needless_range_loop)] // limb i of one factor and limb j of the other
    fn combine_n<const N: usize>(&self, c: &[Fp], x: &[&[Fp]], len: usize) -> Vec<Fp> {
        /// The indices whose sums a pass over the vectors updates: 256, sums of 18 KiB for four
        /// limbs, which stay in the first-level cache while the vectors stream.
        const CHUNK: usize = 256;
        let w = 2 * N + 1;
        let mut sums = vec![0u64; len * w];
        for (chunk, sums) in sums.chunks_mut(CHUNK * w).enumerate() {
            let span = chunk * CHUNK..(chunk * CHUNK + CHUNK).min(len);
            self.combine_chunk::<N>(c, x, span, sums);
        }
        sums.chunks_exact(w)
            .map(|sum| Fp(self.reduce_sum(sum, c.len() as u64)))
            .collect()
    }

    /// The sums of [`Zp::combine_n`] at the indices `span`, into `sums`.
    #[allow(clippy::needless_range_loop)] // limb i of one factor and limb j of the other
    #[inline(always)]
    fn combine_chunk<const N: usize>(
        &self,
        c: &[Fp],
        x: &[&[Fp]],
        span: core::ops::Range<usize>,
        sums: &mut [u64],
    ) {
        let w = 2 * N + 1;
        for (cj, xj) in c.iter().zip(x) {
            let a = &cj.0;
            for (sum, e) in sums.chunks_exact_mut(w).zip(xj[span.clone()].iter()) {
                let mut t = [0u64; 2 * MAX_LIMBS];
                for i in 0..N {
                    let ai = u128::from(a[i]);
                    let mut carry = 0u64;
                    for j in 0..N {
                        let s = u128::from(t[i + j]) + ai * u128::from(e.0[j]) + u128::from(carry);
                        t[i + j] = s as u64;
                        carry = (s >> 64) as u64;
                    }
                    t[i + N] = carry;
                }
                let mut carry = false;
                for i in 0..2 * N {
                    let (s1, c1) = sum[i].overflowing_add(t[i]);
                    let (s2, c2) = s1.overflowing_add(u64::from(carry));
                    sum[i] = s2;
                    carry = c1 | c2;
                }
                sum[2 * N] += u64::from(carry);
            }
        }
    }

    /// $x R^{-1} \bmod p$ in $[0, p)$ for a sum $x < J p^2$ of $J \ge 1$ products of Montgomery
    /// forms, given by $2n + 1$ limbs: Montgomery's reduction, $u = (x + M p)/R$ for the $M < R$
    /// that clears the low $n$ limbs, is below $J p^2 / R + p < (J + 1) p$, so subtracting $2^s p$
    /// where it is at most $u$, for $s$ from $\lceil \log_2 (J + 1) \rceil - 1$ down to 0, reduces
    /// it.
    fn reduce_sum(&self, x: &[u64], terms: u64) -> Limbs {
        match self.n {
            2 => self.reduce_sum_n(x, terms, 2),
            3 => self.reduce_sum_n(x, terms, 3),
            4 => self.reduce_sum_n(x, terms, 4),
            8 => self.reduce_sum_n(x, terms, 8),
            n => self.reduce_sum_n(x, terms, n),
        }
    }

    /// [`Zp::reduce_sum`] on `n` limbs, inlined into each case of a constant `n`.
    #[inline(always)]
    fn reduce_sum_n(&self, x: &[u64], terms: u64, n: usize) -> Limbs {
        debug_assert_eq!(x.len(), 2 * n + 1);
        let p = &self.p;
        let mut t = [0u64; 2 * MAX_LIMBS + 2];
        copy_limbs(&mut t, x, 2 * n + 1);
        self.redc_steps(&mut t, n);
        // u in n + 1 limbs, below (J + 1) p.
        let mut u = [0u64; MAX_LIMBS + 1];
        u[..=n].copy_from_slice(&t[n..=2 * n]);
        let bits = u64::BITS - terms.leading_zeros();
        for shift in (0..bits).rev() {
            // 2^shift p in n + 1 limbs.
            let mut ps = [0u64; MAX_LIMBS + 1];
            for i in 0..=n {
                let low = if i < n { p[i] << shift } else { 0 };
                let high = if i > 0 && shift > 0 {
                    p[i - 1] >> (64 - shift)
                } else {
                    0
                };
                ps[i] = low | high;
            }
            let at_least = (0..=n)
                .rev()
                .find(|&i| u[i] != ps[i])
                .is_none_or(|i| u[i] > ps[i]);
            if at_least {
                let mut borrow = false;
                for i in 0..=n {
                    let (d1, b1) = u[i].overflowing_sub(ps[i]);
                    let (d2, b2) = d1.overflowing_sub(u64::from(borrow));
                    u[i] = d2;
                    borrow = b1 | b2;
                }
            }
        }
        debug_assert_eq!(u[n], 0);
        let mut out = [0u64; MAX_LIMBS];
        out[..n].copy_from_slice(&u[..n]);
        debug_assert!(less(&out, p, n));
        out
    }

    /// The element of canonical little-endian bytes, exactly [`Zp::byte_len`] of them.
    ///
    /// # Errors
    /// [`Error::Shape`] for another length, [`Error::Range`] if the value is $p$ or more.
    pub fn from_bytes(&self, bytes: &[u8]) -> Result<Fp> {
        if bytes.len() != self.bytes {
            return Err(Error::Shape(format!(
                "a field element takes {} bytes, not {}",
                self.bytes,
                bytes.len()
            )));
        }
        let mut x = [0u64; MAX_LIMBS];
        for (i, byte) in bytes.iter().enumerate() {
            x[i / 8] |= u64::from(*byte) << (8 * (i % 8));
        }
        if !less(&x, &self.p, self.n) {
            return Err(Error::Range(
                "canonical bytes of a field element must encode a value below p".into(),
            ));
        }
        Ok(self.to_mont(&x))
    }

    /// The canonical little-endian bytes of $a$, [`Zp::byte_len`] of them.
    pub fn to_bytes(&self, a: &Fp) -> Vec<u8> {
        let x = self.canonical(a);
        let mut out: Vec<u8> = x[..self.n].iter().flat_map(|l| l.to_le_bytes()).collect();
        // The value is below p < 2^bits, so the bytes past the length are zero.
        debug_assert!(out[self.bytes..].iter().all(|b| *b == 0));
        out.truncate(self.bytes);
        out
    }

    /// A uniform element: kafes-sampling's [`uniform_below_big`] of $p$, which rejects the words
    /// whose value (of $\lceil \log_2 p \rceil$ bits) is $p$ or more, with the same draws on the
    /// limbs of the field.
    ///
    /// [`uniform_below_big`]: kafes_sampling::uniform::uniform_below_big
    ///
    /// # Errors
    /// [`Error::Sampling`] if the source is not uniform (256 rejections in a row).
    pub fn random<R: Rng + ?Sized>(&self, rng: &mut R) -> Result<Fp> {
        // The draws of uniform_below_big on limbs: n words for the bit length of p - 1, which is
        // that of p (an odd prime is no power of two), least significant first, the top word
        // masked, kept if below p.
        let n = self.n;
        let top_mask = u64::MAX >> (64 * n as u64 - self.bits);
        let mut x = [0u64; MAX_LIMBS];
        for _ in 0..kafes_sampling::uniform::MAX_TRIES {
            for limb in x[..n].iter_mut() {
                *limb = rng.next_u64();
            }
            x[n - 1] &= top_mask;
            if less(&x, &self.p, n) {
                return Ok(self.to_mont(&x));
            }
        }
        Err(kafes_sampling::Error::RejectionLimit(kafes_sampling::uniform::MAX_TRIES).into())
    }

    /// A try of [`Zp::random`] on the words `x` of its draw, its first $n$ limbs: the element of
    /// those limbs with the top one masked, if it lies below $p$.
    pub(crate) fn random_try(&self, x: &mut [u64; MAX_LIMBS]) -> Option<Fp> {
        let n = self.n;
        x[n - 1] &= u64::MAX >> (64 * n as u64 - self.bits);
        x[n..].fill(0);
        less(x, &self.p, n).then(|| self.to_mont(x))
    }

    /// A uniform nonzero element: $1 + {}$[`uniform_below_big`] of $p - 1$.
    ///
    /// [`uniform_below_big`]: kafes_sampling::uniform::uniform_below_big
    ///
    /// # Errors
    /// As [`Zp::random`].
    pub fn random_nonzero<R: Rng + ?Sized>(&self, rng: &mut R) -> Result<Fp> {
        let v = kafes_sampling::uniform::uniform_below_big(rng, &(&self.modulus - 1u32))?;
        self.from_biguint(&(v + 1u32))
    }

    /// Montgomery's form $x R \bmod p$ of a plain value $x < p$.
    fn to_mont(&self, x: &Limbs) -> Fp {
        Fp(self.mont_mul(x, &self.r2))
    }

    /// Montgomery's product $x y R^{-1} \bmod p$ of $x, y < p$, by the coarsely integrated
    /// operand scanning (CIOS) method: for each limb $y_i$, add $x y_i$ and then $m p$ with
    /// $m = t_0 (-p^{-1}) \bmod 2^{64}$, which clears the low limb, and shift one limb down. With
    /// $t < 2p$ before a step, $t + x y_i + m p < 2p + 2 \cdot 2^{64} p$, so $t < 2p$ after it,
    /// and one subtraction reduces the result.
    fn mont_mul(&self, x: &Limbs, y: &Limbs) -> Limbs {
        match self.n {
            2 => self.mont_mul_n(x, y, 2),
            3 => self.mont_mul_n(x, y, 3),
            4 => self.mont_mul_n(x, y, 4),
            8 => self.mont_mul_n(x, y, 8),
            n => self.mont_mul_n(x, y, n),
        }
    }

    /// [`Zp::mont_mul`] on `n` limbs, inlined into each case of a constant `n`, whose loops the
    /// compiler then unrolls.
    #[inline(always)]
    #[allow(clippy::needless_range_loop)] // limb i of y and limb j of x, p and t together
    fn mont_mul_n(&self, x: &Limbs, y: &Limbs, n: usize) -> Limbs {
        let p = &self.p;
        let mut t = [0u64; MAX_LIMBS + 2];
        for i in 0..n {
            let yi = u128::from(y[i]);
            let mut carry = 0u64;
            for j in 0..n {
                let s = u128::from(t[j]) + u128::from(x[j]) * yi + u128::from(carry);
                t[j] = s as u64;
                carry = (s >> 64) as u64;
            }
            let s = u128::from(t[n]) + u128::from(carry);
            t[n] = s as u64;
            t[n + 1] = (s >> 64) as u64;
            let m = u128::from(t[0].wrapping_mul(self.neg_inv));
            let s = u128::from(t[0]) + m * u128::from(p[0]);
            let mut carry = (s >> 64) as u64;
            for j in 1..n {
                let s = u128::from(t[j]) + m * u128::from(p[j]) + u128::from(carry);
                t[j - 1] = s as u64;
                carry = (s >> 64) as u64;
            }
            let s = u128::from(t[n]) + u128::from(carry);
            t[n - 1] = s as u64;
            t[n] = t[n + 1] + (s >> 64) as u64;
        }
        let mut out = [0u64; MAX_LIMBS];
        out[..n].copy_from_slice(&t[..n]);
        if t[n] != 0 || !less(&out, p, n) {
            sub_assign(&mut out, p, n);
        }
        out
    }
}

/// The first `count` limbs of `t` from `x`, zero past its end: a loop of `count` steps, which
/// the compiler unrolls for a constant `count`, where a copy of `x.len()` limbs would call
/// `memcpy`.
#[inline(always)]
fn copy_limbs(t: &mut [u64], x: &[u64], count: usize) {
    for (j, tj) in t[..count].iter_mut().enumerate() {
        *tj = x.get(j).copied().unwrap_or(0);
    }
}

/// Whether $x < y$ on the first `n` limbs.
#[inline(always)]
fn less(x: &Limbs, y: &Limbs, n: usize) -> bool {
    for (a, b) in x[..n].iter().zip(&y[..n]).rev() {
        if a != b {
            return a < b;
        }
    }
    false
}

/// $x \leftarrow x - y$ on the first `n` limbs, wrapping, returning the borrow out.
#[inline(always)]
fn sub_assign(x: &mut Limbs, y: &Limbs, n: usize) -> bool {
    let mut borrow = false;
    for (a, b) in x[..n].iter_mut().zip(&y[..n]) {
        let (t, b1) = a.overflowing_sub(*b);
        let (t, b2) = t.overflowing_sub(u64::from(borrow));
        *a = t;
        borrow = b1 | b2;
    }
    borrow
}

/// $x \leftarrow x + y$ on the first `n` limbs, wrapping.
#[inline(always)]
fn add_assign(x: &mut Limbs, y: &Limbs, n: usize) {
    let mut carry = false;
    for (a, b) in x[..n].iter_mut().zip(&y[..n]) {
        let (t, c1) = a.overflowing_add(*b);
        let (t, c2) = t.overflowing_add(u64::from(carry));
        *a = t;
        carry = c1 | c2;
    }
}

/// The limbs of a value below $2^{1024}$.
fn limbs_of(v: &BigUint) -> Limbs {
    let mut out = [0u64; MAX_LIMBS];
    for (o, d) in out.iter_mut().zip(v.iter_u64_digits()) {
        *o = d;
    }
    out
}

/// The integer of little-endian limbs.
pub(crate) fn biguint_of(limbs: &[u64]) -> BigUint {
    BigUint::new(
        limbs
            .iter()
            .flat_map(|l| [*l as u32, (*l >> 32) as u32])
            .collect(),
    )
}

/// $\gcd(a, b)$ by Euclid's algorithm.
fn gcd(mut a: BigUint, mut b: BigUint) -> BigUint {
    while !b.is_zero() {
        let r = &a % &b;
        a = b;
        b = r;
    }
    a
}

/// Integers that convert to elements of any field, modulo $p$: the coefficients that
/// [`crate::celpc`]'s Dcd reads.
pub(crate) trait Integer {
    /// The element $v \bmod p$.
    fn to_field(&self, field: &Zp) -> Fp;
}

impl Integer for i64 {
    fn to_field(&self, field: &Zp) -> Fp {
        field.from_i64(*self)
    }
}

impl Integer for u64 {
    fn to_field(&self, field: &Zp) -> Fp {
        field.from_u64(*self)
    }
}

impl Integer for i128 {
    fn to_field(&self, field: &Zp) -> Fp {
        field.from_i128(*self)
    }
}

impl Integer for BigInt {
    fn to_field(&self, field: &Zp) -> Fp {
        field.reduce_bigint(self)
    }
}

#[cfg(test)]
pub(crate) mod tests;
