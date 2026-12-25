//! Jindo's coefficient encoding of $\mathbb Z_p^\gamma$ into $\mathcal R = \mathbb Z\[X\]/(X^d + 1)$,
//! its decoding, and the ring $\mathbb Z_p\[X\]/(X^\gamma - b)$ in between.
//!
//! For $p = b^k + 1$ and $\gamma = d/k$, reduction modulo $X^\gamma - b$ maps $\mathcal R$ onto
//! $\mathcal R_{X^\gamma - b} = \mathbb Z\[X\]/(X^d + 1, X^\gamma - b) \cong \mathbb Z_p\[X\]/(X^\gamma -
//! b)$, because $X^d + 1 = (X^\gamma)^k + 1 \equiv b^k + 1 = p$ there (the paper's Section 4.1).
//! The coefficient map $\varphi_{\mathrm{Coeff}}(a_0, \dots, a_{\gamma-1}) = \sum_i a_i X^i$
//! identifies $\mathbb Z_p^\gamma$ with that ring as vector spaces (Lemma 5). The encoding is the
//! map of the paper's Fig. 2 (after CELPC, ePrint 2024/306), with plain digits:
//!
//! - **Ecd** ([`Encoding::ecd`]): write each $a_i \in [0, p)$ in base $b$ as $\sum_{j<k} a_{i,j}
//!   b^j$ with digits $a_{i,j} \in [0, b)$, and place digit $j$ of slot $i$ at the coefficient of
//!   $X^{i + \gamma j}$. The one value with no such $k$ digits is $a_i = p - 1 = b^k$, which takes
//!   the digits $(0, \dots, 0, b)$: its top digit is $b$. So every coefficient lies in $[0, b]$
//!   (Lemma 7), and $\mathrm{Ecd}(a) \equiv \varphi_{\mathrm{Coeff}}(a) \pmod{X^\gamma - b}$.
//! - **Dcd** ([`Encoding::dcd`]): for any $a = \sum_{t<d} a_t X^t \in \mathcal R$ with integer
//!   coefficients of any size and sign, $\mathrm{Dcd}(a)_i = \sum_{j<k} a_{i + \gamma j} b^j \bmod
//!   p$, by Horner's rule in $b$ modulo $p$. It is $\varphi_{\mathrm{Coeff}}^{-1}$ of the reduction
//!   modulo $X^\gamma - b$, hence a ring homomorphism from $\mathcal R$ to $\mathbb Z_p\[X\]/(X^\gamma -
//!   b)$, and $\mathrm{Dcd}(\mathrm{Ecd}(v)) = v$. It applies to the encodings, to their masks
//!   and to any product of them.
//! - **$\mathbb Z_p\[X\]/(X^\gamma - b)$** ([`Encoding::mul`], [`Encoding::mul_sparse`]): elements
//!   are their $\gamma$ coefficients, the vectors that Dcd returns. Only products by the encoding
//!   of a scalar act slot by slot (Lemma 8). A product is a convolution of length $\gamma$ in which
//!   $X^\gamma = b$, so the aggregation $\sum_i \alpha_i \hat y^*_i$ of Fig. 6 multiplies in this
//!   ring, not slot by slot.

use crate::error::{Error, Result};
use crate::zp::{Fp, Integer, MAX_LIMBS, Zp};

/// Division of a multi-limb integer by a word $b \ge 2$ with a precomputed reciprocal: Möller and
/// Granlund, *Improved division by invariant integers* (IEEE Trans. Computers 60(2), 2011),
/// Algorithm 4, on the divisor $D = b 2^s$ normalized to its top bit and the dividend shifted by
/// $s$ bits on the fly.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Divisor {
    /// $s$, the leading zeros of $b$.
    shift: u32,
    /// $D = b 2^s$.
    divisor: u64,
    /// $v = \lfloor (2^{128} - 1)/D \rfloor - 2^{64}$.
    reciprocal: u64,
}

impl Divisor {
    /// The divisor $b \ge 2$.
    pub(crate) fn new(b: u64) -> Self {
        debug_assert!(b >= 2);
        let shift = b.leading_zeros();
        let divisor = b << shift;
        Self {
            shift,
            divisor,
            // The quotient lies in [2^64, 2^65) for a normalized D: the cast takes off 2^64.
            reciprocal: (u128::MAX / u128::from(divisor)) as u64,
        }
    }

    /// The quotient and remainder of $U = u_1 2^{64} + u_0$ by $D$, for $u_1 < D$.
    #[inline(always)]
    fn div_2by1(&self, u1: u64, u0: u64) -> (u64, u64) {
        let d = self.divisor;
        // v u1 + U = u1 (v + 2^64) + u0 < 2^128, as u1 < D and v + 2^64 <= (2^128 - 1)/D.
        let q = u128::from(self.reciprocal) * u128::from(u1)
            + ((u128::from(u1) << 64) | u128::from(u0));
        let mut q1 = ((q >> 64) as u64).wrapping_add(1);
        let q0 = q as u64;
        let mut r = u0.wrapping_sub(q1.wrapping_mul(d));
        if r > q0 {
            q1 = q1.wrapping_sub(1);
            r = r.wrapping_add(d);
        }
        if r >= d {
            q1 += 1;
            r -= d;
        }
        (q1, r)
    }

    /// The quotient and remainder of a word $u$ by $b$: $u 2^s$ as two words, whose high one is below
    /// $2^s \le D$, divided by $D$.
    #[inline(always)]
    fn div_word(&self, u: u64) -> (u64, u64) {
        let s = self.shift;
        let (u1, u0) = if s == 0 {
            (0, u)
        } else {
            (u >> (64 - s), u << s)
        };
        let (q, r) = self.div_2by1(u1, u0);
        (q, r >> s)
    }

    /// [`Divisor::div_rem`] on the first `len` limbs of `M` numbers at once, limb by limb, so that
    /// the chains of dependent divisions of the numbers interleave.
    #[inline(always)]
    fn div_rem_many<const M: usize>(&self, x: &mut [[u64; MAX_LIMBS]; M], len: usize) -> [u64; M] {
        let s = self.shift;
        let mut r = [0u64; M];
        if len == 0 {
            return r;
        }
        if s != 0 {
            for (r, x) in r.iter_mut().zip(x.iter()) {
                *r = x[len - 1] >> (64 - s);
            }
        }
        for i in (0..len).rev() {
            for (r, x) in r.iter_mut().zip(x.iter_mut()) {
                let limb = if s == 0 {
                    x[i]
                } else {
                    let low = if i > 0 { x[i - 1] >> (64 - s) } else { 0 };
                    (x[i] << s) | low
                };
                let (q, rem) = self.div_2by1(*r, limb);
                x[i] = q;
                *r = rem;
            }
        }
        r.map(|r| r >> s)
    }

    /// $x \leftarrow \lfloor x / b \rfloor$ on the limbs of $x$ (least significant first), and return
    /// $x \bmod b$. The dividend is divided as $x 2^s$ by $D = b 2^s$, which has the same quotient
    /// and the remainder $(x \bmod b) 2^s$.
    pub(crate) fn div_rem(&self, x: &mut [u64]) -> u64 {
        let s = self.shift;
        let Some(top) = x.last() else {
            return 0;
        };
        // The limb of x 2^s above x's top limb, which is below 2^s <= D.
        let mut r = if s == 0 { 0 } else { top >> (64 - s) };
        for i in (0..x.len()).rev() {
            let limb = if s == 0 {
                x[i]
            } else {
                let low = if i > 0 { x[i - 1] >> (64 - s) } else { 0 };
                (x[i] << s) | low
            };
            let (q, rem) = self.div_2by1(r, limb);
            x[i] = q;
            r = rem;
        }
        r >> s
    }
}

/// Jindo's encoding for a field $\mathbb Z_p$, $p = b^k + 1$, and a ring degree $d$: Ecd, Dcd
/// and the arithmetic of $\mathbb Z_p\[X\]/(X^\gamma - b)$ for $\gamma = d/k$.
#[derive(Clone, Debug)]
pub(crate) struct Encoding {
    field: Zp,
    d: usize,
    gamma: usize,
    k: usize,
    divisor: Divisor,
    /// The divisor $b^2$ when it is below $2^{64}$, for the digits two at a time.
    pairs: Option<Divisor>,
    /// With `pairs`, the limbs of the dividend of each division by $b^2$: those of $\lfloor (p -
    /// 1)/b^{2j} \rfloor$, the largest quotient of $j$ divisions of a value below $p$.
    pair_limbs: Vec<usize>,
    /// $b^j$ for $j < k$, as elements: $X^{i + \gamma j} \equiv b^j X^i \pmod{X^\gamma - b}$.
    b_powers: Vec<Fp>,
}

impl Encoding {
    /// The encoding of `field` into $\mathcal R$ of degree $d$, with $\gamma = d/k$ slots.
    ///
    /// # Errors
    /// [`Error::Parameter`] unless $d$ is a power of two with $k \le d$ ($k$ is a power of two,
    /// so then $k \mid d$).
    pub(crate) fn new(field: &Zp, d: usize) -> Result<Self> {
        let k = field.digits() as usize;
        if !d.is_power_of_two() || d < k {
            return Err(Error::Parameter(format!(
                "the ring degree d = {d} must be a power of two that k = {k} divides"
            )));
        }
        debug_assert!(k.is_power_of_two());
        let mut b_powers = Vec::with_capacity(k);
        let mut power = field.one();
        for _ in 0..k {
            b_powers.push(power);
            power = field.mul(&power, &field.base_elem());
        }
        let pairs = field.base().checked_mul(field.base()).map(Divisor::new);
        let b2 = num_bigint::BigUint::from(field.base()) * field.base();
        let mut top = field.modulus() - 1u32;
        let mut pair_limbs = Vec::with_capacity(k / 2);
        for _ in 0..k / 2 {
            pair_limbs.push((top.bits() as usize).div_ceil(64).max(1));
            top /= &b2;
        }
        Ok(Self {
            field: field.clone(),
            d,
            gamma: d / k,
            k,
            divisor: Divisor::new(field.base()),
            pairs,
            pair_limbs,
            b_powers,
        })
    }

    /// The field.
    pub(crate) fn field(&self) -> &Zp {
        &self.field
    }

    /// The ring degree $d$.
    pub(crate) fn degree(&self) -> usize {
        self.d
    }

    /// The number of slots $\gamma = d/k$.
    pub(crate) fn slots(&self) -> usize {
        self.gamma
    }

    /// The number of digits $k$ of an element.
    pub(crate) fn digits(&self) -> usize {
        self.k
    }

    /// $\mathrm{Ecd}(v)$ for $v \in \mathbb Z_p^\rho$ with $\rho \le \gamma$, the slots from $\rho$
    /// on being zero: $d$ coefficients in $[0, b]$, digit $j$ of slot $i$ at $X^{i + \gamma j}$.
    ///
    /// # Errors
    /// [`Error::Shape`] if $v$ has more than $\gamma$ entries.
    pub(crate) fn ecd(&self, v: &[Fp]) -> Result<Vec<u64>> {
        let mut out = vec![0u64; self.d];
        self.ecd_into(v, &mut out)?;
        Ok(out)
    }

    /// [`Encoding::ecd`] into `out`, which it overwrites.
    ///
    /// # Errors
    /// [`Error::Shape`] if $v$ has more than $\gamma$ entries or `out` does not have $d$.
    pub(crate) fn ecd_into(&self, v: &[Fp], out: &mut [u64]) -> Result<()> {
        if v.len() > self.gamma || out.len() != self.d {
            return Err(Error::Shape(format!(
                "Ecd takes at most {} slots into {} coefficients, not {} into {}",
                self.gamma,
                self.d,
                v.len(),
                out.len()
            )));
        }
        out.fill(0);
        let (groups, rest) = v.as_chunks::<4>();
        let paired = self.pairs.is_some() && self.k >= 2;
        for (g, group) in groups.iter().enumerate() {
            if paired {
                self.digit_pairs_many(group, 4 * g, out);
            } else {
                for (i, a) in group.iter().enumerate() {
                    self.digits_into(a, 4 * g + i, out);
                }
            }
        }
        for (i, a) in rest.iter().enumerate() {
            self.digits_into(a, 4 * groups.len() + i, out);
        }
        Ok(())
    }

    /// [`Encoding::digits_into`] by pairs of digits for `M` slots from slot `first` on, their
    /// divisions by $b^2$ interleaved ([`Divisor::div_rem_many`]) on the limbs that the values
    /// below $p$ can have ([`Encoding::pair_limbs`]).
    #[inline(always)]
    fn digit_pairs_many<const M: usize>(&self, a: &[Fp; M], first: usize, out: &mut [u64]) {
        let pairs = self.pairs.as_ref().expect("b^2 below 2^64");
        let g = self.gamma;
        let mut x = [[0u64; MAX_LIMBS]; M];
        for (x, a) in x.iter_mut().zip(a) {
            *x = self.field.canonical(a);
        }
        for j in 0..self.k / 2 - 1 {
            let r = pairs.div_rem_many(&mut x, self.pair_limbs[j]);
            for (m, r) in r.iter().enumerate() {
                let (high, low) = self.divisor.div_word(*r);
                out[first + m + g * 2 * j] = low;
                out[first + m + g * (2 * j + 1)] = high;
            }
        }
        for (m, x) in x.iter().enumerate() {
            debug_assert!(x[1..].iter().all(|l| *l == 0));
            debug_assert!(x[0] <= self.field.base() * self.field.base());
            let (high, low) = self.divisor.div_word(x[0]);
            out[first + m + g * (self.k - 2)] = low;
            out[first + m + g * (self.k - 1)] = high;
        }
    }

    /// $\mathrm{Ecd}(a) = \mathrm{Ecd}(a, 0, \dots, 0)$ for a scalar $a$: its digits at
    /// $X^{\gamma j}$.
    pub(crate) fn ecd_scalar(&self, a: &Fp) -> Vec<u64> {
        let mut out = vec![0u64; self.d];
        self.digits_into(a, 0, &mut out);
        out
    }

    /// Write the $k$ digits of $a$ at the coefficients $i + \gamma j$ of `out`: $k - 1$ divisions
    /// by $b$ give the digits $0, \dots, k-2$, and the quotient left, at most $b$ (exactly $b$ for
    /// $a = b^k$), is digit $k - 1$. With $b^2 < 2^{64}$ the divisions go by $b^2$, $k/2 - 1$ of
    /// them ($k$ is even), and each remainder, below $b^2$, and the quotient left, at most $b^2$
    /// (exactly $b^2$ for $a = b^k$), split into two digits by a division of a word by $b$: the same
    /// digits, with half the divisions of the number.
    fn digits_into(&self, a: &Fp, i: usize, out: &mut [u64]) {
        let mut x = self.field.canonical(a);
        let mut len = self.field.limbs();
        let g = self.gamma;
        if let Some(pairs) = &self.pairs
            && self.k >= 2
        {
            for j in 0..self.k / 2 - 1 {
                let r = pairs.div_rem(&mut x[..len]);
                while len > 1 && x[len - 1] == 0 {
                    len -= 1;
                }
                let (high, low) = self.divisor.div_word(r);
                out[i + g * 2 * j] = low;
                out[i + g * (2 * j + 1)] = high;
            }
            debug_assert!(len == 1 && x[0] <= self.field.base() * self.field.base());
            let (high, low) = self.divisor.div_word(x[0]);
            out[i + g * (self.k - 2)] = low;
            out[i + g * (self.k - 1)] = high;
            return;
        }
        for j in 0..self.k - 1 {
            out[i + g * j] = self.divisor.div_rem(&mut x[..len]);
            while len > 1 && x[len - 1] == 0 {
                len -= 1;
            }
        }
        debug_assert!(len == 1 && x[0] <= self.field.base());
        out[i + g * (self.k - 1)] = x[0];
    }

    /// $\mathrm{Dcd}(a) \in \mathbb Z_p^\gamma$ for $a \in \mathcal R$ given by its $d$ integer
    /// coefficients: $\mathrm{Dcd}(a)_i = \sum_{j<k} a_{i + \gamma j} b^j \bmod p$.
    ///
    /// # Errors
    /// [`Error::Shape`] unless $a$ has $d$ coefficients.
    pub(crate) fn dcd<T: Integer>(&self, a: &[T]) -> Result<Vec<Fp>> {
        if a.len() != self.d {
            return Err(Error::Shape(format!(
                "Dcd takes {} coefficients, not {}",
                self.d,
                a.len()
            )));
        }
        let field = &self.field;
        let b = field.base_elem();
        Ok((0..self.gamma)
            .map(|i| {
                let mut acc = a[i + self.gamma * (self.k - 1)].to_field(field);
                for j in (0..self.k - 1).rev() {
                    acc = field.add(&field.mul(&acc, &b), &a[i + self.gamma * j].to_field(field));
                }
                acc
            })
            .collect())
    }

    /// $\mathrm{Dcd}$ of an element of $\mathbb Z_p\[X\]/(X^d + 1)$ given by its $d$ coefficients
    /// as field elements, $\sum_{j<k} e_{i + \gamma j} b^j$ for each slot $i$, by Horner's rule:
    /// [`Encoding::dcd`] of integer coefficients is this of their residues.
    ///
    /// # Panics
    /// Unless there are $d$ coefficients.
    pub(crate) fn dcd_elements(&self, e: &[Fp]) -> Vec<Fp> {
        assert_eq!(e.len(), self.d, "Dcd takes d coefficients");
        let field = &self.field;
        let b = field.base_elem();
        (0..self.gamma)
            .map(|i| {
                let mut acc = e[i + self.gamma * (self.k - 1)];
                for j in (0..self.k - 1).rev() {
                    acc = field.add(&field.mul(&acc, &b), &e[i + self.gamma * j]);
                }
                acc
            })
            .collect()
    }

    /// Panic unless every element has $\gamma$ coefficients.
    fn check(&self, elements: &[&[Fp]]) {
        for x in elements {
            assert_eq!(
                x.len(),
                self.gamma,
                "an element of Z_p[X]/(X^gamma - b) has gamma coefficients"
            );
        }
    }

    /// $x + y$ in $\mathbb Z_p\[X\]/(X^\gamma - b)$.
    ///
    /// # Panics
    /// Unless $x$ and $y$ have $\gamma$ coefficients.
    pub(crate) fn add(&self, x: &[Fp], y: &[Fp]) -> Vec<Fp> {
        self.check(&[x, y]);
        x.iter().zip(y).map(|(a, b)| self.field.add(a, b)).collect()
    }

    /// $x - y$ in $\mathbb Z_p\[X\]/(X^\gamma - b)$.
    ///
    /// # Panics
    /// Unless $x$ and $y$ have $\gamma$ coefficients.
    pub(crate) fn sub(&self, x: &[Fp], y: &[Fp]) -> Vec<Fp> {
        self.check(&[x, y]);
        x.iter().zip(y).map(|(a, b)| self.field.sub(a, b)).collect()
    }

    /// $-x$ in $\mathbb Z_p\[X\]/(X^\gamma - b)$.
    ///
    /// # Panics
    /// Unless $x$ has $\gamma$ coefficients.
    pub(crate) fn neg(&self, x: &[Fp]) -> Vec<Fp> {
        self.check(&[x]);
        x.iter().map(|a| self.field.neg(a)).collect()
    }

    /// $s x$ for a scalar $s \in \mathbb Z_p$.
    ///
    /// # Panics
    /// Unless $x$ has $\gamma$ coefficients.
    pub(crate) fn scale(&self, x: &[Fp], s: &Fp) -> Vec<Fp> {
        self.check(&[x]);
        x.iter().map(|a| self.field.mul(a, s)).collect()
    }

    /// $x y$ in $\mathbb Z_p\[X\]/(X^\gamma - b)$: the schoolbook convolution, with the terms of
    /// $X^{\gamma + s}$ folded onto $X^s$ times $b$ ($\gamma^2$ products).
    ///
    /// # Panics
    /// Unless $x$ and $y$ have $\gamma$ coefficients.
    pub(crate) fn mul(&self, x: &[Fp], y: &[Fp]) -> Vec<Fp> {
        self.check(&[x, y]);
        let field = &self.field;
        let g = self.gamma;
        let mut low = vec![Fp::ZERO; g];
        let mut high = vec![Fp::ZERO; g];
        for (i, a) in x.iter().enumerate() {
            if field.is_zero(a) {
                continue;
            }
            for (j, c) in y.iter().enumerate() {
                let t = field.mul(a, c);
                let s = i + j;
                if s < g {
                    low[s] = field.add(&low[s], &t);
                } else {
                    high[s - g] = field.add(&high[s - g], &t);
                }
            }
        }
        let b = field.base_elem();
        low.iter()
            .zip(&high)
            .map(|(l, h)| field.add(l, &field.mul(h, &b)))
            .collect()
    }

    /// $c x$ in $\mathbb Z_p\[X\]/(X^\gamma - b)$ for $c = \sum_m s_m X^{t_m} \in \mathcal R$ given by
    /// its terms $(t_m, s_m)$, $t_m < d$ and $s_m = \pm 1$ (a sparse ternary challenge, in which
    /// repeated exponents add up). With $t = i + \gamma j$, $X^t \equiv b^j X^i$, and $X^i x$ is $x$ shifted
    /// by $i$ with the coefficients that pass $X^{\gamma - 1}$ multiplied by $b$. The terms of one
    /// $j$ are summed as signed shifts of $x$ and $b x$, additions only, and each sum multiplied by
    /// $b^j$ once: at most $(k + 1) \gamma$ products and $w \gamma$ additions for $w$ terms.
    ///
    /// # Errors
    /// [`Error::Shape`] for an exponent $t \ge d$ or a sign other than $\pm 1$.
    ///
    /// # Panics
    /// Unless $x$ has $\gamma$ coefficients.
    pub(crate) fn mul_sparse(&self, x: &[Fp], c: &[(usize, i8)]) -> Result<Vec<Fp>> {
        self.check(&[x]);
        check_terms(c, self.d)?;
        let field = &self.field;
        let g = self.gamma;
        let b = field.base_elem();
        let bx: Vec<Fp> = x.iter().map(|a| field.mul(a, &b)).collect();
        // The sum of the signed shifts of the terms of each j.
        let mut sums: Vec<Option<Vec<Fp>>> = vec![None; self.k];
        for &(t, sign) in c {
            let (i, j) = (t % g, t / g);
            let sum = sums[j].get_or_insert_with(|| vec![Fp::ZERO; g]);
            for (s, o) in sum.iter_mut().enumerate() {
                let term = if s >= i { &x[s - i] } else { &bx[s + g - i] };
                *o = if sign < 0 {
                    field.sub(o, term)
                } else {
                    field.add(o, term)
                };
            }
        }
        let mut out = vec![Fp::ZERO; g];
        for (j, sum) in sums.iter().enumerate() {
            let Some(sum) = sum else { continue };
            for (o, y) in out.iter_mut().zip(sum) {
                let term = if j == 0 {
                    *y
                } else {
                    field.mul(y, &self.b_powers[j])
                };
                *o = field.add(o, &term);
            }
        }
        Ok(out)
    }
}

/// Check the terms $(t, s)$ of a sparse ternary element of $\mathcal R$ of degree $d$.
pub(crate) fn check_terms(c: &[(usize, i8)], d: usize) -> Result<()> {
    for &(t, s) in c {
        if t >= d || (s != 1 && s != -1) {
            return Err(Error::Shape(format!(
                "a term of a sparse ternary element has an exponent below {d} and a sign of \
                 +-1, not ({t}, {s})"
            )));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests;
