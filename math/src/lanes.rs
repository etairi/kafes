//! Several elements of $\mathbb F_{q^K}$ side by side, for the inner loops of a prover, behind the
//! trait [`LaneArith`], in two representations:
//!
//! - **Doubles** ([`LaneField`], [`Doubles`]): $W$ elements per [`Lanes`], coordinate by
//!   coordinate, so that every operation is a loop over $W$ doubles that LLVM vectorizes, and with
//!   [`kafes_simd::vectorize`] around the loops, the processor's widest instructions run them.
//!   [`width`] is the $W$ that suits the vector registers of the instructions in use.
//! - **Words with AVX-512 IFMA** ([`IfmaField`]): eight elements in Montgomery's form, whose
//!   products take the 52-bit multiply-adds of [`kafes_simd::Ifma`] in a computation of
//!   [`kafes_simd::vectorize_ifma`].
//!
//! The results are the field elements of [`Fqk`], exactly: the lanes take canonical elements in
//! ([`LaneArith::load`]) and give canonical elements out ([`LaneArith::sum`]), and in between every
//! value is an integer held exactly. The rest of this documentation is about the doubles, and
//! [`IfmaField`] documents its own arithmetic.
//!
//! **Arithmetic** (as `crate::fma` for the transforms). A coordinate is an integer $x$ in a
//! double, congruent to the element's coordinate modulo $q$, for a prime $2^{16} \le q \lt 2^{50}$.
//! `reduce` takes an integer $|a| \lt 2^{53}$ to $a - cq$ with
//! $c = \mathrm{RN}(\mathrm{RN}(a \cdot \mathrm{RN}(1/q)))$ by one fused operation: the two
//! roundings of $a/q$ are relative errors of $2^{-53}$ each, so
//! $|a/q - c| \le 1/2 + 2^{53} q^{-1} 2^{-51.9} \lt 1/2 + 2^{-14.9}$, and the integer $a - cq$,
//! below $q$ in absolute value, is exact: $|a - cq| \lt 0.5001 q$. A product of reduced
//! coordinates $|x|, |y| \lt 0.5001 q$ is $h = \mathrm{RN}(xy)$ and the exact $l = xy - h$ (a
//! fused operation), then $c$ from $h$ as above: $|h/q| \lt 0.2501 q \lt 2^{48}$, so the roundings
//! of $h/q$ and of $xy$ add less than $0.07$, $|xy/q - c| \lt 0.57$, and the sum
//! $(h - cq) + l = xy - cq$, an integer below $2^{51}$ in absolute value before and after the
//! addition, is exact: below $0.57 q$ ([`LaneField::mul`] then sums such products into each
//! coordinate, as many as [`terms`] counts, and reduces the sum). Sums and differences of two
//! reduced coordinates are reduced again. [`LaneField::new`] checks that every sum stays below
//! $2^{53}$.
//!
//! **Lanes and threads.** The lanes are independent: a computation that runs on several
//! [`Lanes`] at once returns, lane by lane, what the field returns element by element. A lane that
//! holds no element holds zeros and contributes nothing to a sum when its weight is zero.

use crate::fqk::{Ext, Fqk};
use kafes_simd::{Ifma, U64x8};

/// The most elements of a [`Lanes`] that [`LaneField::new`] allows for.
pub const MAX_WIDTH: usize = 8;

/// The width of [`Lanes`] for $\mathbb F_{q^k}$ and the instructions of `kernels`
/// ([`kafes_simd::Kernels::vector_instructions`]): with AVX-512 (32 registers of eight doubles)
/// 8, with AVX2 (16 registers of four) 8 for $k \le 4$ and 4 for $k = 8$, and otherwise (NEON's 32
/// registers of two, or the build's code) 4 for $k \le 4$ and 2 for $k = 8$. A product holds three
/// elements of $k W$ doubles: the widths keep them in the registers or close, as measured on an
/// EPYC Milan (AVX2) for Hachi's sumcheck.
pub fn width(k: usize, kernels: kafes_simd::Kernels) -> usize {
    match (kernels.vector_instructions(), k <= 4) {
        ("avx512", _) | ("avx2+fma", true) => 8,
        ("avx2+fma", false) | (_, true) => 4,
        _ => 2,
    }
}

/// $W$ elements of $\mathbb F_{q^K}$: coordinate $m$ of element $l$ at `[m][l]`, an integer held
/// exactly in a double (module documentation).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Lanes<const K: usize, const W: usize>(pub [[f64; W]; K]);

impl<const K: usize, const W: usize> Lanes<K, W> {
    /// Zero in every lane.
    pub const ZERO: Self = Self([[0.0; W]; K]);
}

/// The products of base coordinates that one coordinate of a product in $\mathbb F_{q^K}$ sums
/// (`fqk`, the Chebyshev rule), counted with their multiplicity and both signs: the most of any
/// coordinate. 7 for $K = 4$, 15 for $K = 8$.
pub const fn terms(k: usize) -> usize {
    let mut counts = [0usize; 8];
    let mut a = 0;
    while a < k {
        let mut b = 0;
        while b < k {
            if a == 0 || b == 0 {
                counts[a + b] += 1;
            } else {
                let s = a + b;
                if s < k {
                    counts[s] += 1;
                } else if s > k {
                    counts[2 * k - s] += 1;
                }
                if a == b {
                    counts[0] += 2;
                } else {
                    counts[a.abs_diff(b)] += 1;
                }
            }
            b += 1;
        }
        a += 1;
    }
    let mut most = 0;
    let mut m = 0;
    while m < k {
        if counts[m] > most {
            most = counts[m];
        }
        m += 1;
    }
    most
}

/// The arithmetic of [`Lanes`] modulo $q$ (module documentation).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LaneField<const K: usize> {
    q: u64,
    p: f64,
    p_inverse: f64,
}

/// `a` reduced: $|a - cq| \lt 0.5001 q$ for an integer $|a| \lt 2^{53}$ (module documentation).
#[inline(always)]
fn reduce(a: f64, p: f64, p_inverse: f64) -> f64 {
    (-(a * p_inverse).round_ties_even()).mul_add(p, a)
}

/// $xy$ modulo $q$ for reduced $x$ and $y$, below $0.57 q$ in absolute value (module
/// documentation).
#[inline(always)]
fn mul_residues(x: f64, y: f64, p: f64, p_inverse: f64) -> f64 {
    let high = x * y;
    let low = x.mul_add(y, -high);
    (-(high * p_inverse).round_ties_even()).mul_add(p, high) + low
}

impl<const K: usize> LaneField<K> {
    /// The lanes of `field`, or `None` unless $2^{16} \le q \lt 2^{50}$ and a coordinate of a
    /// product, [`terms`]$(K)$ products below $0.57 q$, and a sum of [`MAX_WIDTH`] reduced values
    /// stay below $2^{53}$ in absolute value (every $q \lt 2^{50}$ for $K \le 4$, $q \lt 2^{49.9}$
    /// for $K = 8$).
    pub fn new(field: &Fqk<K>) -> Option<Self> {
        let q = field.modulus();
        if !(1 << 16..1 << 50).contains(&q) || K > 8 {
            return None;
        }
        let qf = q as f64;
        let most = (terms(K) as f64 * 0.57).max(MAX_WIDTH as f64 * 0.5001);
        if most * qf >= (1u64 << 53) as f64 {
            return None;
        }
        Some(Self {
            q,
            p: qf,
            p_inverse: 1.0 / qf,
        })
    }

    /// The modulus $q$.
    pub fn modulus(&self) -> u64 {
        self.q
    }

    /// The centered double of a canonical residue $c \lt q$: $c$ or $c - q$, below $q/2$ in
    /// absolute value. The double of $c \lt 2^{52}$ is formed from its bits (the exponent of
    /// $2^{52}$ above them, less $2^{52}$), which vectorizes where a conversion of 64-bit integers
    /// has no instruction (AVX2): the same double.
    #[inline(always)]
    pub fn constant(&self, c: u64) -> f64 {
        debug_assert!(c < self.q);
        let x = f64::from_bits(c | TWO_52_BITS) - TWO_52;
        if x > self.half() { x - self.p } else { x }
    }

    /// $\lfloor q/2 \rfloor$, as a double.
    #[inline(always)]
    fn half(&self) -> f64 {
        (self.q / 2) as f64
    }

    /// The elements `element(l)` for $l \lt W$, canonical, as reduced coordinates.
    #[inline(always)]
    #[allow(clippy::needless_range_loop)] // a transpose: lane l of every coordinate
    pub fn load<const W: usize>(&self, element: impl Fn(usize) -> Ext<K>) -> Lanes<K, W> {
        let mut out = Lanes::ZERO;
        for l in 0..W {
            let x = element(l);
            for m in 0..K {
                out.0[m][l] = self.constant(x.0[m]);
            }
        }
        out
    }

    /// One in every lane.
    #[inline(always)]
    pub fn one<const W: usize>(&self) -> Lanes<K, W> {
        let mut out = Lanes::ZERO;
        out.0[0] = [1.0; W];
        out
    }

    /// $x + y$, lane by lane, reduced.
    #[inline(always)]
    pub fn add<const W: usize>(&self, x: &Lanes<K, W>, y: &Lanes<K, W>) -> Lanes<K, W> {
        let (p, p_inverse) = (self.p, self.p_inverse);
        let mut out = Lanes::ZERO;
        for m in 0..K {
            for l in 0..W {
                out.0[m][l] = reduce(x.0[m][l] + y.0[m][l], p, p_inverse);
            }
        }
        out
    }

    /// $x - y$, lane by lane, reduced.
    #[inline(always)]
    pub fn sub<const W: usize>(&self, x: &Lanes<K, W>, y: &Lanes<K, W>) -> Lanes<K, W> {
        let (p, p_inverse) = (self.p, self.p_inverse);
        let mut out = Lanes::ZERO;
        for m in 0..K {
            for l in 0..W {
                out.0[m][l] = reduce(x.0[m][l] - y.0[m][l], p, p_inverse);
            }
        }
        out
    }

    /// $x - c$ for a base-field constant $c$ given by [`LaneField::constant`]: coordinate 0 only
    /// (Hachi Eq. (7)), reduced.
    #[inline(always)]
    pub fn sub_base<const W: usize>(&self, x: &Lanes<K, W>, c: f64) -> Lanes<K, W> {
        let (p, p_inverse) = (self.p, self.p_inverse);
        let mut out = *x;
        for l in 0..W {
            out.0[0][l] = reduce(x.0[0][l] - c, p, p_inverse);
        }
        out
    }

    /// $xy$, lane by lane, by the Chebyshev rule of [`Fqk::mul`], reduced.
    #[inline(always)]
    pub fn mul<const W: usize>(&self, x: &Lanes<K, W>, y: &Lanes<K, W>) -> Lanes<K, W> {
        let (p, p_inverse) = (self.p, self.p_inverse);
        let mut z = Lanes::ZERO;
        for a in 0..K {
            for b in 0..K {
                let mut product = [0.0; W];
                for l in 0..W {
                    product[l] = mul_residues(x.0[a][l], y.0[b][l], p, p_inverse);
                }
                if a == 0 || b == 0 {
                    // 1 * e_b = e_b, e_a * 1 = e_a.
                    add_into(&mut z.0[a + b], &product, 1.0);
                    continue;
                }
                // e_a e_b = e_{a+b} + e_{|a-b|}, with e_K = 0 and e_{2K-m} = -e_m.
                let s = a + b;
                if s < K {
                    add_into(&mut z.0[s], &product, 1.0);
                } else if s > K {
                    add_into(&mut z.0[2 * K - s], &product, -1.0);
                }
                if a == b {
                    add_into(&mut z.0[0], &product, 2.0);
                } else {
                    add_into(&mut z.0[a.abs_diff(b)], &product, 1.0);
                }
            }
        }
        for coordinate in &mut z.0 {
            for value in coordinate.iter_mut() {
                *value = reduce(*value, p, p_inverse);
            }
        }
        z
    }

    /// The sum of the lanes, canonical.
    #[inline(always)]
    pub fn sum<const W: usize>(&self, x: &Lanes<K, W>) -> Ext<K> {
        let (p, p_inverse) = (self.p, self.p_inverse);
        let mut out = Ext([0u64; K]);
        for m in 0..K {
            let mut total = 0.0;
            for v in &x.0[m] {
                total += *v;
            }
            out.0[m] = self.canonical(reduce(total, p, p_inverse));
        }
        out
    }

    /// The elements of the lanes, canonical.
    #[inline(always)]
    pub fn store<const W: usize>(&self, x: &Lanes<K, W>) -> [Ext<K>; W] {
        core::array::from_fn(|l| Ext(core::array::from_fn(|m| self.canonical(x.0[m][l]))))
    }

    /// The canonical residue of a reduced coordinate, $|x| \lt 0.5001 q$: $x$, or $x + q$ for a
    /// negative one, read from the bits of $x + q + 2^{52}$ (an integer below $2^{52}$ above
    /// $2^{52}$, exactly), which vectorizes where a conversion to 64-bit integers has no
    /// instruction (AVX2).
    #[inline(always)]
    fn canonical(&self, x: f64) -> u64 {
        let shifted = if x < 0.0 { x + self.p } else { x };
        debug_assert!((0.0..self.p).contains(&shifted) && shifted.fract() == 0.0);
        (shifted + TWO_52).to_bits() - TWO_52_BITS
    }
}

/// The arithmetic of several elements of $\mathbb F_{q^K}$ side by side, for the loops that
/// [`kafes_simd::vectorize`] or [`kafes_simd::vectorize_ifma`] compile: [`Doubles`] (the doubles
/// of [`LaneField`], any width) or [`IfmaField`] (eight lanes of 64-bit integers in Montgomery's
/// form, with AVX-512 IFMA). Both take canonical elements in ([`LaneArith::load`]) and give
/// canonical elements out ([`LaneArith::sum`]), and every operation is the field's, so a
/// computation returns the same elements with either. Every method is `#[inline(always)]`.
pub trait LaneArith<const K: usize> {
    /// Several elements, in the working representation.
    type Elem: Copy;
    /// A base-field constant, in the working representation.
    type Base: Copy;

    /// The number of elements of an [`LaneArith::Elem`].
    fn width(&self) -> usize;
    /// Zero in every lane.
    fn zero(&self) -> Self::Elem;
    /// One in every lane.
    fn one(&self) -> Self::Elem;
    /// A canonical residue $c \lt q$ as a constant.
    fn base(&self, c: u64) -> Self::Base;
    /// The canonical elements `element(l)`, one per lane.
    fn load(&self, element: impl Fn(usize) -> Ext<K>) -> Self::Elem;
    /// $x + y$.
    fn add(&self, x: &Self::Elem, y: &Self::Elem) -> Self::Elem;
    /// $x - y$.
    fn sub(&self, x: &Self::Elem, y: &Self::Elem) -> Self::Elem;
    /// $x - c$ for a base-field constant (coordinate 0).
    fn sub_base(&self, x: &Self::Elem, c: Self::Base) -> Self::Elem;
    /// $xy$.
    fn mul(&self, x: &Self::Elem, y: &Self::Elem) -> Self::Elem;
    /// The sum of the lanes, canonical.
    fn sum(&self, x: &Self::Elem) -> Ext<K>;
}

/// [`LaneField`] with $W$ lanes, as a [`LaneArith`].
#[derive(Clone, Copy, Debug)]
pub struct Doubles<'a, const K: usize, const W: usize>(pub &'a LaneField<K>);

impl<const K: usize, const W: usize> LaneArith<K> for Doubles<'_, K, W> {
    type Elem = Lanes<K, W>;
    type Base = f64;

    #[inline(always)]
    fn width(&self) -> usize {
        W
    }

    #[inline(always)]
    fn zero(&self) -> Lanes<K, W> {
        Lanes::ZERO
    }

    #[inline(always)]
    fn one(&self) -> Lanes<K, W> {
        self.0.one()
    }

    #[inline(always)]
    fn base(&self, c: u64) -> f64 {
        self.0.constant(c)
    }

    #[inline(always)]
    fn load(&self, element: impl Fn(usize) -> Ext<K>) -> Lanes<K, W> {
        self.0.load(element)
    }

    #[inline(always)]
    fn add(&self, x: &Lanes<K, W>, y: &Lanes<K, W>) -> Lanes<K, W> {
        self.0.add(x, y)
    }

    #[inline(always)]
    fn sub(&self, x: &Lanes<K, W>, y: &Lanes<K, W>) -> Lanes<K, W> {
        self.0.sub(x, y)
    }

    #[inline(always)]
    fn sub_base(&self, x: &Lanes<K, W>, c: f64) -> Lanes<K, W> {
        self.0.sub_base(x, c)
    }

    #[inline(always)]
    fn mul(&self, x: &Lanes<K, W>, y: &Lanes<K, W>) -> Lanes<K, W> {
        self.0.mul(x, y)
    }

    #[inline(always)]
    fn sum(&self, x: &Lanes<K, W>) -> Ext<K> {
        self.0.sum(x)
    }
}

/// A term of a coordinate of a product in $\mathbb F_{q^K}$ (the Chebyshev rule of [`Fqk::mul`]):
/// $x_a y_b$ as it is (`kind` 0), negated as $x_a (q - y_b)$ (1), or doubled as $(2 x_a) y_b$ (2).
#[derive(Clone, Copy, Debug)]
struct Term {
    a: u8,
    b: u8,
    kind: u8,
}

/// The terms of each coordinate of a product in $\mathbb F_{q^K}$, $K \le 8$, and their numbers
/// (at most [`terms`]$(8) = 15$), in the order of [`Fqk::mul`]'s products.
struct Terms<const K: usize>;

impl<const K: usize> Terms<K> {
    const TABLE: ([[Term; 15]; 8], [usize; 8]) = {
        let mut table = [[Term {
            a: 0,
            b: 0,
            kind: 0,
        }; 15]; 8];
        let mut count = [0usize; 8];
        let mut a = 0;
        while a < K {
            let mut b = 0;
            while b < K {
                // Up to two (coordinate, kind) entries per pair (a, b), usize::MAX for none.
                let mut entries = [(usize::MAX, 0u8); 2];
                if a == 0 || b == 0 {
                    entries[0] = (a + b, 0);
                } else {
                    let s = a + b;
                    if s < K {
                        entries[0] = (s, 0);
                    } else if s > K {
                        entries[0] = (2 * K - s, 1);
                    }
                    entries[1] = if a == b { (0, 2) } else { (a.abs_diff(b), 0) };
                }
                let mut e = 0;
                while e < 2 {
                    let (m, kind) = entries[e];
                    if m != usize::MAX {
                        table[m][count[m]] = Term {
                            a: a as u8,
                            b: b as u8,
                            kind,
                        };
                        count[m] += 1;
                    }
                    e += 1;
                }
                b += 1;
            }
            a += 1;
        }
        (table, count)
    };
}

/// Eight elements of $\mathbb F_{q^K}$ for [`IfmaField`]: coordinate $m$ of lane $l$ at
/// `[m][l]`, $xR \bmod q$ in $[0, q)$ for $R = 2^{52}$.
///
/// Aligned to 64 bytes, a cache line, so that the 64-byte loads and stores of a coordinate never
/// span two lines, on the stack and in buffers (a `Vec` of these starts on a line). With the
/// alignment of `u64`, a buffer's alignment followed the state of the heap, and a sumcheck that
/// worked mostly in such buffers took 13 to 50% longer, from one run to the next, on one thread of
/// an AMD EPYC Genoa.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(C, align(64))]
pub struct IfmaLanes<const K: usize>(pub [U64x8; K]);

impl<const K: usize> core::ops::Index<usize> for IfmaLanes<K> {
    type Output = U64x8;

    #[inline(always)]
    fn index(&self, m: usize) -> &U64x8 {
        &self.0[m]
    }
}

impl<const K: usize> core::ops::IndexMut<usize> for IfmaLanes<K> {
    #[inline(always)]
    fn index_mut(&mut self, m: usize) -> &mut U64x8 {
        &mut self.0[m]
    }
}

/// The bits below $2^{52}$.
const LOW_52: u64 = (1 << 52) - 1;

/// [`LaneArith`] with AVX-512 IFMA: eight lanes of 64-bit integers in Montgomery's form
/// $x \mapsto xR \bmod q$, $R = 2^{52}$, for a prime $q$ with [`terms`]$(K) \cdot q \lt 2^{52}$
/// (every $q \lt 2^{49.1}$ for $K \le 4$, $q \lt 2^{48.09}$ for $K = 8$).
///
/// **Product.** Coordinate $m$ of $xy$ is a sum of products of coordinates (the Chebyshev rule of
/// [`Fqk::mul`]): each enters through VPMADD52LUQ and VPMADD52HUQ, which add the low and the high
/// 52 bits of the 104-bit product of 52-bit operands to two accumulators, a negative term as
/// $x_a (q - y_b)$ and a doubled one as $(2 x_a) y_b$. The sum $T \lt$ [`terms`]$(K)\, q^2 \lt q
/// 2^{52}$ then takes one Montgomery reduction: with $m = -T q^{-1} \bmod 2^{52}$ (VPMADD52LUQ),
/// $(T + mq)/2^{52} \lt 2q$ is the high accumulator, the carry of the low one, the high bits of $mq$
/// (VPMADD52HUQ) and one for a nonzero low part, and one subtraction of $q$ makes it reduced:
/// $\phi(x)\phi(y)R^{-1} = \phi(xy)$. Sums and differences are reduced by one subtraction or
/// addition of $q$, chosen by an unsigned minimum.
#[derive(Clone, Copy, Debug)]
pub struct IfmaField<const K: usize> {
    q: u64,
    /// $-q^{-1} \bmod 2^{52}$.
    q_neg_inv: u64,
    /// $R^2 \bmod q$.
    r2: u64,
    /// $R \bmod q$: one.
    one: u64,
    ifma: Ifma,
}

impl<const K: usize> IfmaField<K> {
    /// Whether the modulus of `field` admits the lanes: [`terms`]$(K) \cdot q \lt 2^{52}$.
    pub fn admits(field: &Fqk<K>) -> bool {
        let q = field.modulus();
        K <= 8 && (terms(K) as u128) * u128::from(q) < 1 << 52
    }

    /// The lanes of `field` with the instructions of `ifma`, if the modulus admits them
    /// ([`IfmaField::admits`]).
    pub fn new(field: &Fqk<K>, ifma: Ifma) -> Option<Self> {
        if !Self::admits(field) {
            return None;
        }
        let q = field.modulus();
        // q^{-1} mod 2^64 by Newton's iteration (q odd), then modulo 2^52.
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(q.wrapping_mul(inv)));
        }
        Some(Self {
            q,
            q_neg_inv: inv.wrapping_neg() & LOW_52,
            r2: ((1u128 << 104) % u128::from(q)) as u64,
            one: ((1u128 << 52) % u128::from(q)) as u64,
            ifma,
        })
    }

    /// $T R^{-1} \bmod q$ for $T \lt q 2^{52}$, one value.
    #[inline(always)]
    fn redc_scalar(&self, t: u128) -> u64 {
        let m = ((t as u64).wrapping_mul(self.q_neg_inv)) & LOW_52;
        let r = ((t + u128::from(m) * u128::from(self.q)) >> 52) as u64;
        if r >= self.q { r - self.q } else { r }
    }

    /// $T R^{-1} \bmod q$ lane by lane for $T = \mathrm{hi} \cdot 2^{52} + \mathrm{lo} \lt q
    /// 2^{52}$, the accumulators of IFMA products (the type's documentation).
    #[inline(always)]
    fn redc(&self, lo: U64x8, hi: U64x8) -> U64x8 {
        let m = self.ifma.madd52lo([0; 8], lo, [self.q_neg_inv; 8]);
        let mut t = [0u64; 8];
        for l in 0..8 {
            t[l] = hi[l] + (lo[l] >> 52) + u64::from(lo[l] & LOW_52 != 0);
        }
        let t = self.ifma.madd52hi(t, m, [self.q; 8]);
        let mut out = [0u64; 8];
        for l in 0..8 {
            out[l] = t[l].min(t[l].wrapping_sub(self.q));
        }
        out
    }

    /// The elements of the lanes, canonical.
    pub fn store(&self, x: &IfmaLanes<K>) -> [Ext<K>; 8] {
        core::array::from_fn(|l| {
            Ext(core::array::from_fn(|m| {
                self.redc_scalar(u128::from(x[m][l]))
            }))
        })
    }
}

impl<const K: usize> LaneArith<K> for IfmaField<K> {
    type Elem = IfmaLanes<K>;
    type Base = u64;

    #[inline(always)]
    fn width(&self) -> usize {
        8
    }

    #[inline(always)]
    fn zero(&self) -> IfmaLanes<K> {
        IfmaLanes([[0; 8]; K])
    }

    #[inline(always)]
    fn one(&self) -> IfmaLanes<K> {
        let mut out = IfmaLanes([[0; 8]; K]);
        out[0] = [self.one; 8];
        out
    }

    #[inline(always)]
    fn base(&self, c: u64) -> u64 {
        debug_assert!(c < self.q);
        self.redc_scalar(u128::from(c) * u128::from(self.r2))
    }

    #[inline(always)]
    #[allow(clippy::needless_range_loop)] // a transpose: lane l of every coordinate
    fn load(&self, element: impl Fn(usize) -> Ext<K>) -> IfmaLanes<K> {
        let mut raw = [[0u64; 8]; K];
        for l in 0..8 {
            let x = element(l);
            for m in 0..K {
                raw[m][l] = x.0[m];
            }
        }
        let r2 = [self.r2; 8];
        let mut out = IfmaLanes([[0u64; 8]; K]);
        for m in 0..K {
            let lo = self.ifma.madd52lo([0; 8], raw[m], r2);
            let hi = self.ifma.madd52hi([0; 8], raw[m], r2);
            out[m] = self.redc(lo, hi);
        }
        out
    }

    #[inline(always)]
    fn add(&self, x: &IfmaLanes<K>, y: &IfmaLanes<K>) -> IfmaLanes<K> {
        let mut out = IfmaLanes([[0; 8]; K]);
        for m in 0..K {
            for l in 0..8 {
                let s = x[m][l] + y[m][l];
                out[m][l] = s.min(s.wrapping_sub(self.q));
            }
        }
        out
    }

    #[inline(always)]
    fn sub(&self, x: &IfmaLanes<K>, y: &IfmaLanes<K>) -> IfmaLanes<K> {
        let mut out = IfmaLanes([[0; 8]; K]);
        for m in 0..K {
            for l in 0..8 {
                let d = x[m][l].wrapping_sub(y[m][l]);
                out[m][l] = d.min(d.wrapping_add(self.q));
            }
        }
        out
    }

    #[inline(always)]
    fn sub_base(&self, x: &IfmaLanes<K>, c: u64) -> IfmaLanes<K> {
        let mut out = *x;
        for l in 0..8 {
            let d = x[0][l].wrapping_sub(c);
            out[0][l] = d.min(d.wrapping_add(self.q));
        }
        out
    }

    /// Coordinate by coordinate, its terms from a table made at compile time, so that two
    /// accumulators are live at a time, written with loops so that all of it is inlined into the
    /// computation that runs it.
    #[inline(always)]
    fn mul(&self, x: &IfmaLanes<K>, y: &IfmaLanes<K>) -> IfmaLanes<K> {
        let (table, count) = &Terms::<K>::TABLE;
        let mut out = IfmaLanes([[0u64; 8]; K]);
        for m in 0..K {
            let (mut lo, mut hi) = ([0u64; 8], [0u64; 8]);
            for term in &table[m][..count[m]] {
                let (a, b) = (term.a as usize, term.b as usize);
                let mut xa = x[a];
                let mut yb = y[b];
                if term.kind == 2 {
                    for v in &mut xa {
                        *v *= 2;
                    }
                } else if term.kind == 1 {
                    for v in &mut yb {
                        *v = self.q - *v;
                    }
                }
                lo = self.ifma.madd52lo(lo, xa, yb);
                hi = self.ifma.madd52hi(hi, xa, yb);
            }
            out[m] = self.redc(lo, hi);
        }
        out
    }

    #[inline(always)]
    fn sum(&self, x: &IfmaLanes<K>) -> Ext<K> {
        let mut out = Ext([0u64; K]);
        for m in 0..K {
            // Eight values below q < 2^49 add up below 2^52.
            let mut total = 0u64;
            for v in &x[m] {
                total += *v;
            }
            out.0[m] = self.redc_scalar(u128::from(total % self.q));
        }
        out
    }
}

/// $2^{52}$ and its bits: a double in $[2^{52}, 2^{53})$ holds the integer below $2^{52}$ above it
/// in its 52 low bits.
const TWO_52: f64 = 4_503_599_627_370_496.0;
const TWO_52_BITS: u64 = 0x4330_0000_0000_0000;

/// `z += sign * product`, lane by lane: exact sums of integers below $2^{53}$
/// ([`LaneField::new`]), and `sign` is $\pm 1$ or 2.
#[inline(always)]
fn add_into<const W: usize>(z: &mut [f64; W], product: &[f64; W], sign: f64) {
    for (z, x) in z.iter_mut().zip(product) {
        *z = sign.mul_add(*x, *z);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::arith::tests::SplitMix;

    /// The lanes of IFMA start on cache lines, each coordinate on its own, in a `Vec` too.
    #[test]
    fn ifma_lanes_are_aligned_to_cache_lines() {
        assert_eq!(core::mem::align_of::<IfmaLanes<4>>(), 64);
        assert_eq!(core::mem::size_of::<IfmaLanes<4>>(), 4 * 64);
        assert_eq!(core::mem::size_of::<IfmaLanes<8>>(), 8 * 64);
        for n in 1..6 {
            let lanes = vec![IfmaLanes::<4>([[0; 8]; 4]); n];
            assert_eq!(lanes.as_ptr() as usize % 64, 0);
            assert_eq!(lanes[n - 1][3].as_ptr() as usize % 64, 0);
        }
    }

    /// Primes $\equiv 5 \pmod 8$: the least above $2^{16}$, $2^{32} - 99$, $2^{48} - 59$, the
    /// largest below the bound of $K = 8$ ($2^{49.904}$) and the largest below $2^{50}$.
    const PRIMES: [u64; 5] = [
        65_557,
        4_294_967_197,
        281_474_976_710_597,
        1_053_473_597_045_669,
        1_125_899_906_842_597,
    ];

    fn elements<const K: usize>(rng: &mut SplitMix, q: u64) -> Vec<Ext<K>> {
        let mut out = vec![
            Ext([0; K]),
            Ext([q - 1; K]),
            Ext([q / 2; K]),
            Ext([q / 2 + 1; K]),
            Ext(core::array::from_fn(
                |m| if m % 2 == 0 { q - 1 } else { q / 2 },
            )),
        ];
        out.extend((0..59).map(|_| Ext(core::array::from_fn(|_| rng.next() % q))));
        out
    }

    fn against_the_field<const K: usize>() {
        let mut rng = SplitMix(11);
        for q in PRIMES {
            let field = Fqk::<K>::new(q).unwrap();
            let Some(lanes) = LaneField::new(&field) else {
                assert!(K == 8 && q == PRIMES[4], "no lanes for q {q} K {K}");
                continue;
            };
            let xs = elements::<K>(&mut rng, q);
            let ys = elements::<K>(&mut rng, q);
            let (xs, ys) = (xs.as_chunks::<MAX_WIDTH>().0, ys.as_chunks::<MAX_WIDTH>().0);
            for (x, y) in xs.iter().zip(ys) {
                let lx = lanes.load::<MAX_WIDTH>(|l| x[l]);
                let ly = lanes.load::<MAX_WIDTH>(|l| y[l]);
                let c = rng.next() % q;
                type Check<'a, const K: usize> = (
                    &'a str,
                    Lanes<K, MAX_WIDTH>,
                    Box<dyn Fn(&Ext<K>, &Ext<K>) -> Ext<K> + 'a>,
                );
                let checks: [Check<'_, K>; 4] = [
                    ("add", lanes.add(&lx, &ly), Box::new(|a, b| field.add(a, b))),
                    ("sub", lanes.sub(&lx, &ly), Box::new(|a, b| field.sub(a, b))),
                    ("mul", lanes.mul(&lx, &ly), Box::new(|a, b| field.mul(a, b))),
                    (
                        "sub_base",
                        lanes.sub_base(&lx, lanes.constant(c)),
                        Box::new(|a, _| field.sub(a, &field.from_base(c))),
                    ),
                ];
                for (name, got, want) in checks {
                    let stored = lanes.store(&got);
                    let mut total = field.zero();
                    for l in 0..MAX_WIDTH {
                        let expected = want(&x[l], &y[l]);
                        assert_eq!(stored[l], expected, "{name} q {q} K {K} lane {l}");
                        total = field.add(&total, &expected);
                    }
                    assert_eq!(lanes.sum(&got), total, "{name} sum q {q} K {K}");
                    // Reduced: every coordinate below 0.5001 q in absolute value.
                    let bound = 0.5001 * q as f64;
                    assert!(
                        got.0
                            .iter()
                            .flatten()
                            .all(|v| v.abs() < bound && v.fract() == 0.0)
                    );
                }
            }
        }
    }

    #[test]
    fn lanes_compute_what_the_field_computes() {
        against_the_field::<1>();
        against_the_field::<2>();
        against_the_field::<4>();
        against_the_field::<8>();
    }

    /// The operations of [`IfmaField`] lane by lane, compared in a computation of
    /// [`kafes_simd::vectorize_ifma`] with the field's, element by element.
    struct IfmaAgainstField<const K: usize> {
        field: Fqk<K>,
        xs: Vec<Ext<K>>,
        ys: Vec<Ext<K>>,
        c: u64,
    }

    impl<const K: usize> kafes_simd::VectorizeIfma for IfmaAgainstField<K> {
        type Output = ();

        #[inline(always)]
        fn run(self, ifma: kafes_simd::Ifma) {
            let field = &self.field;
            let lanes = IfmaField::new(field, ifma).unwrap();
            let (xs, ys) = (self.xs.as_chunks::<8>().0, self.ys.as_chunks::<8>().0);
            for (x, y) in xs.iter().zip(ys) {
                let (lx, ly) = (lanes.load(|l| x[l]), lanes.load(|l| y[l]));
                assert_eq!(lanes.store(&lx), *x, "load");
                let c = lanes.base(self.c);
                let got = [
                    lanes.store(&lanes.add(&lx, &ly)),
                    lanes.store(&lanes.sub(&lx, &ly)),
                    lanes.store(&lanes.mul(&lx, &ly)),
                    lanes.store(&lanes.sub_base(&lx, c)),
                ];
                let mut total = field.zero();
                for l in 0..8 {
                    let want = [
                        field.add(&x[l], &y[l]),
                        field.sub(&x[l], &y[l]),
                        field.mul(&x[l], &y[l]),
                        field.sub(&x[l], &field.from_base(self.c)),
                    ];
                    for (op, (got, want)) in got.iter().zip(want).enumerate() {
                        assert_eq!(got[l], want, "operation {op}, lane {l}, K {K}");
                    }
                    total = field.add(&total, &want[2]);
                }
                assert_eq!(lanes.sum(&lanes.mul(&lx, &ly)), total, "sum, K {K}");
                assert_eq!(lanes.store(&lanes.one()), [field.one(); 8], "one");
            }
        }
    }

    fn ifma_against_the_field<const K: usize>() -> bool {
        let mut rng = SplitMix(13);
        let mut ran = false;
        for q in PRIMES {
            let field = Fqk::<K>::new(q).unwrap();
            if !IfmaField::admits(&field) {
                assert!(terms(K) as u128 * u128::from(q) >= 1 << 52);
                continue;
            }
            let xs = elements::<K>(&mut rng, q);
            let ys = elements::<K>(&mut rng, q);
            let check = IfmaAgainstField {
                c: rng.next() % q,
                field,
                xs,
                ys,
            };
            ran |= kafes_simd::vectorize_ifma(check).is_some();
        }
        ran
    }

    /// [`IfmaField`] against the field, where the processor has AVX-512 IFMA.
    #[test]
    fn ifma_lanes_compute_what_the_field_computes() {
        let ran = [
            ifma_against_the_field::<1>(),
            ifma_against_the_field::<2>(),
            ifma_against_the_field::<4>(),
            ifma_against_the_field::<8>(),
        ];
        println!("IFMA lanes checked: {}", ran.iter().all(|r| *r));
    }

    /// The table of [`Terms`] has, per coordinate, the products of the rule with their
    /// multiplicities (a doubled term counts twice), the most of them [`terms`]$(K)$.
    #[test]
    fn the_table_of_terms_is_the_rule() {
        fn check<const K: usize>() {
            let (table, count) = &Terms::<K>::TABLE;
            let units: Vec<usize> = (0..K)
                .map(|m| {
                    table[m][..count[m]]
                        .iter()
                        .map(|t| if t.kind == 2 { 2 } else { 1 })
                        .sum()
                })
                .collect();
            assert_eq!(units.iter().max().copied(), Some(terms(K)), "K {K}");
            // A pair enters one coordinate if a factor is e_0 or a + b = K (e_K = 0), else two.
            let entries = |a: usize, b: usize| {
                if a == 0 || b == 0 || a + b == K { 1 } else { 2 }
            };
            let pairs: usize = (0..K)
                .map(|a| (0..K).map(|b| entries(a, b)).sum::<usize>())
                .sum();
            assert_eq!(count.iter().sum::<usize>(), pairs, "K {K}");
        }
        check::<1>();
        check::<2>();
        check::<4>();
        check::<8>();
    }

    #[test]
    fn the_terms_of_a_coordinate_are_counted_from_the_rule() {
        assert_eq!(terms(1), 1);
        assert_eq!(terms(2), 3);
        assert_eq!(terms(4), 7);
        assert_eq!(terms(8), 15);
    }
}
