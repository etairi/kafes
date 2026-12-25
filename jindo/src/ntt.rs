//! The negacyclic transforms of the rings of [`crate::rns`], one prime at a time.
//!
//! For a prime $p < 2^{62}$ with $2d \mid p - 1$ and a primitive $2d$-th root of unity $\psi$, the
//! forward transform maps the coefficients of $a \in \mathbb Z_p\[X\]/(X^d + 1)$ to its $d$
//! evaluations $a(\psi^{2 \mathrm{rev}(j) + 1})$, entry $j$ holding the evaluation at the
//! bit-reversed index $\mathrm{rev}(j)$ of $j$ on $\log_2 d$ bits, and the inverse transform maps
//! them back. A negacyclic product is a pointwise product between them, which does not depend on
//! the order of the evaluations, so neither transform permutes. kafes-math's `NttPlan`, which
//! orders the evaluations naturally ($a(\psi^{2j + 1})$ at entry $j$), is the reference of the
//! tests.
//!
//! **Butterflies.** The forward transform is Cooley and Tukey's, with the powers
//! $\psi^{\mathrm{rev}(k)}$ merged into the butterflies (no twist), and the inverse is
//! Gentleman and Sande's with the powers $\psi^{-\mathrm{rev}(k)}$, which undoes the forward stages
//! in reverse order, the last of them with the product by $d^{-1}$. Products by constants are
//! Shoup's, with the constant $\lfloor w 2^{64}/p \rfloor$, and the values are reduced lazily,
//! as Harvey (*Faster arithmetic for number-theoretic transforms*, J. Symbolic Computation 60,
//! 2014) does: a Shoup product $x w - \lfloor x \tilde w / 2^{64} \rfloor p$ of any word $x$ lies
//! in $[0, 2p)$, the forward butterflies keep their values in $[0, 4p)$ and the inverse ones in
//! $[0, 2p)$, which $4p < 2^{64}$ allows, and the last stage brings every value into $[0, p)$. The last two stages
//! of the forward transform and the first two of the inverse run together on blocks of four
//! entries. The transforms run in [`kafes_simd::vectorize`], compiled for AVX2 or AVX-512 where
//! the processor has them: the high halves of the Shoup products stay scalar, and the rest
//! vectorizes. The results are the residues themselves, so they do not depend on how they were
//! computed.
//!
//! **Floating point.** For primes below $2^{51}$ ([`FLOAT_BITS`]) and $d \ge 16$, where the vector
//! instructions have fused multiply-adds (AVX2 or AVX-512 chosen at run time, NEON on AArch64), the
//! transforms run on doubles instead, whose 64-bit lanes the vector instructions multiply. The
//! values are integers below $2^{53}$ in absolute value, so every double is exact, and the residues
//! are signed: a value $x$ stands for $x \bmod p$. A product $y w \bmod p$ for $\lvert y \rvert <
//! 2^{53}$ and $0 \le w < p$ is $r = (h - cp) + l$ with $h = \mathrm{fl}(y w)$, $l = yw - h$ (one
//! fused multiply-add, exact), $c$ the integer nearest to $\mathrm{fl}(y \cdot \mathrm{fl}(w/p))$
//! and $h - cp$ one fused multiply-add: $\lvert c - yw/p \rvert \le 1/2 + \lvert y \rvert 2^{-52}$,
//! so $h - cp$ and $r = yw - cp$ are integers below $2^{53}$, which the operations compute exactly
//! ([`float_mul`]). A value is brought within $(1/2 + 2^{-49}) p$ of 0 by subtracting $c p$ for the
//! integer $c$ nearest to $\mathrm{fl}(x \cdot \mathrm{fl}(1/p))$ ([`float_reduce`]). The forward
//! butterflies reduce $x$ and keep their outputs below $2.0002 p$, the inverse ones reduce their
//! sums and their products, and the last stage brings every value into $[0, p)$, which is the
//! residue: the same results as the integer transforms, which the tests compare.
//!
//! **IFMA.** Where the processor has AVX-512 IFMA, the same primes and degrees from 32 take
//! integer transforms on eight lanes ([`kafes_simd::vectorize_ifma`]) with Shoup's products in 52
//! bits: for $y < 2^{52}$ and $w < p$, $q = \lfloor y w' / 2^{52} \rfloor$ with $w' = \lfloor w
//! 2^{52} / p \rfloor$ (VPMADD52HUQ) gives $y w - q p \in [0, 2p)$, below $2^{52}$, which the low
//! 52 bits of $y w + q (2^{52} - p)$ (two VPMADD52LUQ) are ([`shoup52`]). Every value stays in $[0,
//! 2p)$, below $2^{52}$ for $p < 2^{51}$, each sum and difference brought back by one conditional
//! subtraction of $2p$ (an unsigned minimum), and the last stage brings each into $[0, p)$.

/// A Shoup product $x w \bmod p$ in $[0, 2p)$ for any word $x$, given $w < p < 2^{63}$ and `shoup`
/// $= \lfloor w 2^{64}/p \rfloor$: with $k = \lfloor x\,\mathit{shoup} / 2^{64} \rfloor$, $0 \le
/// x w / p - k < 2$, so $x w - k p \in [0, 2p)$, which the wrapping operations compute exactly.
#[inline(always)]
pub(crate) fn mul_lazy(x: u64, w: u64, shoup: u64, p: u64) -> u64 {
    let k = ((u128::from(x) * u128::from(shoup)) >> 64) as u64;
    x.wrapping_mul(w).wrapping_sub(k.wrapping_mul(p))
}

/// $\lfloor w 2^{64} / p \rfloor$ for $w < p$.
pub(crate) fn shoup(w: u64, p: u64) -> u64 {
    ((u128::from(w) << 64) / u128::from(p)) as u64
}

/// The primes whose transforms may run on doubles (module documentation): below $2^{51}$.
pub(crate) const FLOAT_BITS: u32 = 51;

/// The smallest degree of the transforms on doubles, whose stages run on blocks of 16 entries.
const FLOAT_MIN_DEGREE: usize = 16;

/// The smallest degree of the transforms with IFMA, whose last stages run on groups of eight
/// blocks of four entries.
const IFMA_MIN_DEGREE: usize = 32;

/// The bits of $2^{52}$ as a double: for $x < 2^{52}$, the double of bits $x$ OR these is $2^{52}
/// + x$, exactly.
const TWO52_BITS: u64 = 0x4330_0000_0000_0000;

/// $2^{52}$.
const TWO52: f64 = 4_503_599_627_370_496.0;

/// The double of a word $x < 2^{52}$, exactly: $(2^{52} + x) - 2^{52}$, two operations that
/// vectorize where a conversion of 64-bit integers would not (AVX2).
#[inline(always)]
fn float_of(x: u64) -> f64 {
    f64::from_bits(x | TWO52_BITS) - TWO52
}

/// The word of a double that is an integer in $[0, 2^{52})$: the low bits of $x + 2^{52}$.
#[inline(always)]
fn word_of(x: f64) -> u64 {
    (x + TWO52).to_bits() & ((1 << 52) - 1)
}

/// $x - cp$ for the integer $c$ nearest to $\mathrm{fl}(x \cdot \mathit{inv})$, $\mathit{inv} =
/// \mathrm{fl}(1/p)$: for an integer $\lvert x \rvert \le 8p$ and $p < 2^{51}$ it is congruent to
/// $x$ and within $(1/2 + 2^{-49}) p$ of 0, as $\lvert c - x/p \rvert \le 1/2 + \lvert x/p \rvert
/// 2^{-52}$, computed exactly by one fused multiply-add (module documentation).
#[inline(always)]
fn float_reduce(x: f64, p: f64, inv: f64) -> f64 {
    (-(x * inv).round_ties_even()).mul_add(p, x)
}

/// $y w \bmod p$ as an integer $r \equiv y w$ with $\lvert r \rvert \le (1/2 + \lvert y \rvert
/// 2^{-52} + 2^{-50}) p$, for an integer $\lvert y \rvert < 2^{53}$, $0 \le w < p < 2^{51}$ and
/// $\mathit{wp} = \mathrm{fl}(w/p)$, computed exactly (module documentation).
#[inline(always)]
fn float_mul(y: f64, w: f64, wp: f64, p: f64) -> f64 {
    let h = y * w;
    let l = y.mul_add(w, -h);
    let c = (y * wp).round_ties_even();
    (-c).mul_add(p, h) + l
}

/// $x$ in $[0, p)$ for an integer $x$ with $\lvert x \rvert \le 8p$, $p < 2^{51}$: [`float_reduce`],
/// then $p$ added to a negative value.
#[inline(always)]
fn float_canonical(x: f64, p: f64, inv: f64) -> f64 {
    let r = float_reduce(x, p, inv);
    if r < 0.0 { r + p } else { r }
}

/// The bit-reversal of $j < d$ on $\log_2 d$ bits, for a power of two $d \ge 2$.
pub(crate) fn bit_reverse(j: usize, d: usize) -> usize {
    j.reverse_bits() >> (usize::BITS - d.trailing_zeros())
}

/// The transforms of one prime $p < 2^{62}$ and one power-of-two degree $d \ge 2$.
#[derive(Clone, Debug)]
pub(crate) struct Ntt {
    p: u64,
    d: usize,
    /// $\psi^{\mathrm{rev}(k)}$ at index $k$, with its Shoup constant: stage $m$ of the forward
    /// transform ($m$ blocks) takes the entries $m$ to $2m - 1$.
    forward: Vec<(u64, u64)>,
    /// $\psi^{-\mathrm{rev}(k)}$ at index $k$, with its Shoup constant.
    inverse: Vec<(u64, u64)>,
    /// $d^{-1} \bmod p$ with its Shoup constant.
    scale: (u64, u64),
    /// $\psi^{-\mathrm{rev}(1)} d^{-1} \bmod p$ with its Shoup constant: the last inverse stage
    /// with the product by $d^{-1}$.
    last: (u64, u64),
    /// The tables of the transforms on doubles, for $p < 2^{51}$ and $d \ge 16$.
    float: Option<FloatTables>,
    /// The tables of the transforms with IFMA, for $p < 2^{51}$ and $d \ge 32$.
    ifma: Option<IfmaTables>,
}

/// Eight 64-bit lanes.
type L8 = [u64; 8];

/// The low 52 bits.
const MASK52: u64 = (1 << 52) - 1;

/// The multiplications of 52 bits that the transforms with IFMA take: AVX-512 IFMA
/// ([`kafes_simd::Ifma`]), or their portable definitions, which the tests run anywhere.
trait Mul52: Copy {
    /// $acc + (ab \bmod 2^{52})$ lane by lane, for the low 52 bits of $a$ and $b$.
    fn lo(self, acc: L8, a: L8, b: L8) -> L8;
    /// $acc + \lfloor ab / 2^{52} \rfloor$ lane by lane.
    fn hi(self, acc: L8, a: L8, b: L8) -> L8;
}

impl Mul52 for kafes_simd::Ifma {
    #[inline(always)]
    fn lo(self, acc: L8, a: L8, b: L8) -> L8 {
        self.madd52lo(acc, a, b)
    }

    #[inline(always)]
    fn hi(self, acc: L8, a: L8, b: L8) -> L8 {
        self.madd52hi(acc, a, b)
    }
}

/// [`Mul52`] by the portable definitions of the instructions.
#[cfg(test)]
#[derive(Clone, Copy)]
struct Portable52;

#[cfg(test)]
impl Mul52 for Portable52 {
    fn lo(self, acc: L8, a: L8, b: L8) -> L8 {
        kafes_simd::madd52lo_portable(acc, a, b)
    }

    fn hi(self, acc: L8, a: L8, b: L8) -> L8 {
        kafes_simd::madd52hi_portable(acc, a, b)
    }
}

/// $y w \bmod p$ in $[0, 2p)$ lane by lane for $y < 2^{52}$, $w < p < 2^{51}$, $w' = \lfloor w
/// 2^{52}/p \rfloor$ and $\mathit{negp} = 2^{52} - p$ (module documentation).
#[inline(always)]
fn shoup52<M: Mul52>(m: M, y: L8, w: L8, w52: L8, negp: L8) -> L8 {
    let q = m.hi([0; 8], y, w52);
    let mut t = m.lo(m.lo([0; 8], y, w), q, negp);
    for x in t.iter_mut() {
        *x &= MASK52;
    }
    t
}

/// $a$ less $m$ where it is at least $m$, lane by lane: $[0, 2m) \to [0, m)$.
#[inline(always)]
fn below8(a: L8, m: u64) -> L8 {
    let mut out = [0; 8];
    for i in 0..8 {
        out[i] = a[i].min(a[i].wrapping_sub(m));
    }
    out
}

/// $a + b$ lane by lane.
#[inline(always)]
fn add8(a: L8, b: L8) -> L8 {
    let mut out = [0; 8];
    for i in 0..8 {
        out[i] = a[i] + b[i];
    }
    out
}

/// $a + c - b$ lane by lane, for $b \le a + c$.
#[inline(always)]
fn sub8(a: L8, b: L8, c: u64) -> L8 {
    let mut out = [0; 8];
    for i in 0..8 {
        out[i] = a[i] + c - b[i];
    }
    out
}

/// The butterfly of the forward transforms with IFMA: $x + y w$ and $x - y w$ in $[0, 2p)$ for
/// $x, y$ in $[0, 2p)$.
#[inline(always)]
fn ct52<M: Mul52>(m: M, x: L8, y: L8, w: L8, w52: L8, negp: L8, two_p: u64) -> (L8, L8) {
    let v = shoup52(m, y, w, w52, negp);
    (below8(add8(x, v), two_p), below8(sub8(x, v, two_p), two_p))
}

/// The butterfly of the inverse transforms with IFMA: $x + y$ and $(x - y) w$ in $[0, 2p)$ for $x,
/// y$ in $[0, 2p)$.
#[inline(always)]
fn gs52<M: Mul52>(m: M, x: L8, y: L8, w: L8, w52: L8, negp: L8, two_p: u64) -> (L8, L8) {
    let diff = below8(sub8(x, y, two_p), two_p);
    (below8(add8(x, y), two_p), shoup52(m, diff, w, w52, negp))
}

/// The eight words of group `g` of a table.
#[inline(always)]
fn lanes(v: &[u64], g: usize) -> L8 {
    v[8 * g..8 * g + 8].try_into().expect("eight words")
}

/// The constants of the transforms with IFMA: each twiddle $w$ as $(w, \lfloor w 2^{52} / p
/// \rfloor)$, those of the stages on blocks apart as in [`StageTwiddles`].
#[derive(Clone, Debug)]
struct IfmaTables {
    forward: Vec<(u64, u64)>,
    inverse: Vec<(u64, u64)>,
    scale: (u64, u64),
    last: (u64, u64),
    forward_blocks: StageWords,
    inverse_blocks: StageWords,
}

/// [`StageTwiddles`] in words.
#[derive(Clone, Debug)]
struct StageWords {
    quarter: (Vec<u64>, Vec<u64>),
    even: (Vec<u64>, Vec<u64>),
    odd: (Vec<u64>, Vec<u64>),
}

impl StageWords {
    fn new(table: &[(u64, u64)]) -> Self {
        let d = table.len();
        let split = |range: core::ops::Range<usize>, step: usize| -> (Vec<u64>, Vec<u64>) {
            range.step_by(step).map(|k| table[k]).unzip()
        };
        Self {
            quarter: split(d / 4..d / 2, 1),
            even: split(d / 2..d, 2),
            odd: split(d / 2 + 1..d, 2),
        }
    }
}

impl IfmaTables {
    fn new(p: u64, forward: &[(u64, u64)], inverse: &[(u64, u64)], scale: u64, last: u64) -> Self {
        let pair = |w: u64| (w, ((u128::from(w) << 52) / u128::from(p)) as u64);
        let forward: Vec<(u64, u64)> = forward.iter().map(|(w, _)| pair(*w)).collect();
        let inverse: Vec<(u64, u64)> = inverse.iter().map(|(w, _)| pair(*w)).collect();
        Self {
            forward_blocks: StageWords::new(&forward),
            inverse_blocks: StageWords::new(&inverse),
            forward,
            inverse,
            scale: pair(scale),
            last: pair(last),
        }
    }
}

/// The constants of the transforms on doubles: each twiddle $w$ of [`Ntt`]'s tables as the pair
/// $(w, \mathrm{fl}(w/p))$, and $p$ and $\mathrm{fl}(1/p)$, with the twiddles of the two stages
/// on blocks of four apart, one array per role ([`StageTwiddles`]).
#[derive(Clone, Debug)]
struct FloatTables {
    p: f64,
    inv: f64,
    forward: Vec<(f64, f64)>,
    inverse: Vec<(f64, f64)>,
    scale: (f64, f64),
    last: (f64, f64),
    forward_blocks: StageTwiddles,
    inverse_blocks: StageTwiddles,
}

/// The twiddles of the two stages that run on blocks of four entries, for block $i$: those of
/// half-length 2 at $d/4 + i$ and those of half-length 1 at $d/2 + 2i$ and $d/2 + 2i + 1$, each
/// as $w$ and $\mathrm{fl}(w/p)$ in arrays of their own, which load into vectors block by block.
#[derive(Clone, Debug)]
struct StageTwiddles {
    quarter: (Vec<f64>, Vec<f64>),
    even: (Vec<f64>, Vec<f64>),
    odd: (Vec<f64>, Vec<f64>),
}

impl StageTwiddles {
    fn new(table: &[(f64, f64)]) -> Self {
        let d = table.len();
        let split = |range: core::ops::Range<usize>, step: usize| -> (Vec<f64>, Vec<f64>) {
            range.step_by(step).map(|k| table[k]).unzip()
        };
        Self {
            quarter: split(d / 4..d / 2, 1),
            even: split(d / 2..d, 2),
            odd: split(d / 2 + 1..d, 2),
        }
    }
}

impl FloatTables {
    fn new(p: u64, forward: &[(u64, u64)], inverse: &[(u64, u64)], scale: u64, last: u64) -> Self {
        let pf = p as f64;
        let pair = |w: u64| (w as f64, w as f64 / pf);
        let forward: Vec<(f64, f64)> = forward.iter().map(|(w, _)| pair(*w)).collect();
        let inverse: Vec<(f64, f64)> = inverse.iter().map(|(w, _)| pair(*w)).collect();
        Self {
            p: pf,
            inv: 1.0 / pf,
            forward_blocks: StageTwiddles::new(&forward),
            inverse_blocks: StageTwiddles::new(&inverse),
            forward,
            inverse,
            scale: pair(scale),
            last: pair(last),
        }
    }
}

/// The blocks of four entries that the vectorized loops of the two stages on blocks take at a
/// time: eight, a vector of eight doubles with AVX-512, two with AVX2 and four with NEON.
const BLOCK_GROUP: usize = 8;

impl Ntt {
    /// The transforms of $p < 2^{62}$, a power of two $d \ge 2$ with $2d \mid p - 1$, and a
    /// primitive $2d$-th root of unity $\psi$ modulo $p$, all checked by the caller.
    pub(crate) fn new(p: u64, d: usize, psi: u64) -> Self {
        debug_assert!(p < 1 << 62 && d.is_power_of_two() && d >= 2);
        debug_assert_eq!((p - 1) % (2 * d as u64), 0);
        let inv_psi = crate::word::pow_mod(psi, p - 2, p);
        let powers = |base: u64| -> Vec<u64> {
            let mut out = Vec::with_capacity(d);
            let mut x = 1u64;
            for _ in 0..d {
                out.push(x);
                x = crate::word::mul_mod(x, base, p);
            }
            out
        };
        let table = |base: u64| -> Vec<(u64, u64)> {
            let powers = powers(base);
            let mut out = Vec::with_capacity(d);
            for k in 0..d {
                let w = powers[bit_reverse(k, d)];
                out.push((w, shoup(w, p)));
            }
            out
        };
        let inv_d = crate::word::pow_mod(d as u64 % p, p - 2, p);
        let forward = table(psi);
        let inverse = table(inv_psi);
        let last = crate::word::mul_mod(inverse[1].0, inv_d, p);
        let float = (p < 1 << FLOAT_BITS && d >= FLOAT_MIN_DEGREE)
            .then(|| FloatTables::new(p, &forward, &inverse, inv_d, last));
        let ifma = (p < 1 << FLOAT_BITS && d >= IFMA_MIN_DEGREE)
            .then(|| IfmaTables::new(p, &forward, &inverse, inv_d, last));
        Self {
            p,
            d,
            forward,
            inverse,
            scale: (inv_d, shoup(inv_d, p)),
            last: (last, shoup(last, p)),
            float,
            ifma,
        }
    }

    /// Whether the transforms run on doubles in this process: for $p < 2^{51}$ and $d \ge 16$,
    /// where [`kafes_simd::vectorize`] compiles for AVX2 or AVX-512 (on x86-64, else the fused
    /// multiply-adds would be calls of the library) or on AArch64.
    fn floats(&self, kernels: kafes_simd::Kernels) -> bool {
        self.float.is_some()
            && (cfg!(target_arch = "aarch64") || kernels.vector_instructions() != "build")
    }

    /// The evaluations of the $d$ coefficients of `a`, each below $4p$, in place, in
    /// bit-reversed order (module documentation), each in $[0, p)$, with the vector instructions
    /// of [`kafes_simd::vectorize`].
    pub(crate) fn forward(&self, a: &mut [u64]) {
        self.forward_with(kafes_simd::kernels(), a);
    }

    /// [`Ntt::forward`] with the given kernels (for the tests, which compare every choice): with
    /// IFMA where the kernels and the processor have it, else on doubles where [`Ntt::floats`]
    /// allows, else on words.
    pub(crate) fn forward_with(&self, kernels: kafes_simd::Kernels, a: &mut [u64]) {
        if self.ifma.is_some()
            && kafes_simd::vectorize_ifma_with(kernels, ForwardIfma(self, &mut *a)).is_some()
        {
            return;
        }
        if self.floats(kernels) {
            kafes_simd::vectorize_with(kernels, ForwardFloat(self, a));
        } else {
            kafes_simd::vectorize_with(kernels, Forward(self, a));
        }
    }

    /// [`Ntt::forward`] on words with the given kernels, for the tests.
    #[cfg(test)]
    pub(crate) fn forward_words_with(&self, kernels: kafes_simd::Kernels, a: &mut [u64]) {
        kafes_simd::vectorize_with(kernels, Forward(self, a));
    }

    /// The coefficients of the $d$ evaluations `a` (in the order of [`Ntt::forward`]), each below
    /// $2p$, in place, each in $[0, p)$, with the vector instructions of
    /// [`kafes_simd::vectorize`].
    pub(crate) fn inverse(&self, a: &mut [u64]) {
        self.inverse_with(kafes_simd::kernels(), a);
    }

    /// [`Ntt::inverse`] with the given kernels (for the tests, which compare every choice): with
    /// IFMA where the kernels and the processor have it, else on doubles where [`Ntt::floats`]
    /// allows, else on words.
    pub(crate) fn inverse_with(&self, kernels: kafes_simd::Kernels, a: &mut [u64]) {
        if self.ifma.is_some()
            && kafes_simd::vectorize_ifma_with(kernels, InverseIfma(self, &mut *a)).is_some()
        {
            return;
        }
        if self.floats(kernels) {
            kafes_simd::vectorize_with(kernels, InverseFloat(self, a));
        } else {
            kafes_simd::vectorize_with(kernels, Inverse(self, a));
        }
    }

    /// [`Ntt::inverse`] on words with the given kernels, for the tests.
    #[cfg(test)]
    pub(crate) fn inverse_words_with(&self, kernels: kafes_simd::Kernels, a: &mut [u64]) {
        kafes_simd::vectorize_with(kernels, Inverse(self, a));
    }

    /// The body of [`Ntt::forward`] on doubles (module documentation), for $p < 2^{51}$ and $d
    /// \ge 16$, with the values held as the bits of doubles in `a`: each input below $4p$ is
    /// brought below $2p$ and written as a double, the stages of half-length $d/2$ down to 1 take
    /// inputs below $2.0002 p$ in absolute value (the reduced $x$ within $0.5001 p$ of 0, the
    /// product within $1.5002 p$), and the last stage writes the residues in $[0, p)$ as words.
    #[inline(always)]
    fn forward_float_body(&self, a: &mut [u64]) {
        assert_eq!(a.len(), self.d, "a transform takes d residues");
        let f = self.float.as_ref().expect("the tables on doubles");
        let (p, inv) = (f.p, f.inv);
        let d = self.d;
        let two_p = 2 * self.p;
        for x in a.iter_mut() {
            let y = if *x >= two_p { *x - two_p } else { *x };
            *x = float_of(y).to_bits();
        }
        let (mut half, mut blocks) = (d, 1);
        while blocks < d / 4 {
            half /= 2;
            let twiddles = &f.forward[blocks..2 * blocks];
            if half == 4 {
                // Halves of four entries, two blocks at a time, so that the arithmetic runs on
                // eight lanes (a loop of four would not fill the vectors of AVX-512).
                for (pair, tw) in a
                    .as_chunks_mut::<16>()
                    .0
                    .iter_mut()
                    .zip(twiddles.as_chunks::<2>().0)
                {
                    let mut x = [0f64; 8];
                    let mut y = [0f64; 8];
                    let mut w = [0f64; 8];
                    let mut wp = [0f64; 8];
                    for j in 0..4 {
                        for b in 0..2 {
                            x[4 * b + j] = f64::from_bits(pair[8 * b + j]);
                            y[4 * b + j] = f64::from_bits(pair[8 * b + 4 + j]);
                            (w[4 * b + j], wp[4 * b + j]) = tw[b];
                        }
                    }
                    let mut out = [[0u64; 8]; 2];
                    for l in 0..8 {
                        let u = float_reduce(x[l], p, inv);
                        let v = float_mul(y[l], w[l], wp[l], p);
                        out[0][l] = (u + v).to_bits();
                        out[1][l] = (u - v).to_bits();
                    }
                    for j in 0..4 {
                        for b in 0..2 {
                            pair[8 * b + j] = out[0][4 * b + j];
                            pair[8 * b + 4 + j] = out[1][4 * b + j];
                        }
                    }
                }
            } else {
                for (block, &(w, wp)) in a.chunks_exact_mut(2 * half).zip(twiddles) {
                    let (low, high) = block.split_at_mut(half);
                    for (x, y) in low.iter_mut().zip(high.iter_mut()) {
                        let u = float_reduce(f64::from_bits(*x), p, inv);
                        let v = float_mul(f64::from_bits(*y), w, wp, p);
                        *x = (u + v).to_bits();
                        *y = (u - v).to_bits();
                    }
                }
            }
            blocks *= 2;
        }
        // The stages of half-length 2 (twiddle d/4 + i for block i of four) and 1 (twiddles d/2 +
        // 2i and d/2 + 2i + 1), then each value into [0, p) as a word: groups of blocks, whose
        // entries are gathered by their place in the block so that the arithmetic runs on
        // vectors.
        let t = &f.forward_blocks;
        let (groups, _) = a.as_chunks_mut::<{ 4 * BLOCK_GROUP }>();
        for (g, group) in groups.iter_mut().enumerate() {
            let at = g * BLOCK_GROUP..(g + 1) * BLOCK_GROUP;
            let (w, wp) = (&t.quarter.0[at.clone()], &t.quarter.1[at.clone()]);
            let (w1, wp1) = (&t.even.0[at.clone()], &t.even.1[at.clone()]);
            let (w2, wp2) = (&t.odd.0[at.clone()], &t.odd.1[at]);
            let mut x = [[0f64; BLOCK_GROUP]; 4];
            for b in 0..BLOCK_GROUP {
                for (e, xe) in x.iter_mut().enumerate() {
                    xe[b] = f64::from_bits(group[4 * b + e]);
                }
            }
            let mut out = [[0u64; BLOCK_GROUP]; 4];
            for b in 0..BLOCK_GROUP {
                let (u0, u1) = (float_reduce(x[0][b], p, inv), float_reduce(x[1][b], p, inv));
                let v2 = float_mul(x[2][b], w[b], wp[b], p);
                let v3 = float_mul(x[3][b], w[b], wp[b], p);
                let (a0, a1, a2, a3) = (u0 + v2, u1 + v3, u0 - v2, u1 - v3);
                let (b0, b2) = (float_reduce(a0, p, inv), float_reduce(a2, p, inv));
                let c1 = float_mul(a1, w1[b], wp1[b], p);
                let c3 = float_mul(a3, w2[b], wp2[b], p);
                out[0][b] = word_of(float_canonical(b0 + c1, p, inv));
                out[1][b] = word_of(float_canonical(b0 - c1, p, inv));
                out[2][b] = word_of(float_canonical(b2 + c3, p, inv));
                out[3][b] = word_of(float_canonical(b2 - c3, p, inv));
            }
            for b in 0..BLOCK_GROUP {
                for (e, oe) in out.iter().enumerate() {
                    group[4 * b + e] = oe[b];
                }
            }
        }
        // The blocks after the last group, one by one.
        let done = groups.len() * BLOCK_GROUP;
        let quarter = &f.forward[d / 4..d / 2];
        let pairs = &f.forward[d / 2..d];
        for (i, block) in a.as_chunks_mut::<4>().0.iter_mut().enumerate().skip(done) {
            let (w, wp) = quarter[i];
            let ((w1, wp1), (w2, wp2)) = (pairs[2 * i], pairs[2 * i + 1]);
            let [x0, x1, x2, x3] = [block[0], block[1], block[2], block[3]];
            let (x0, x1, x2, x3) = (
                f64::from_bits(x0),
                f64::from_bits(x1),
                f64::from_bits(x2),
                f64::from_bits(x3),
            );
            let (u0, u1) = (float_reduce(x0, p, inv), float_reduce(x1, p, inv));
            let (v2, v3) = (float_mul(x2, w, wp, p), float_mul(x3, w, wp, p));
            let (a0, a1, a2, a3) = (u0 + v2, u1 + v3, u0 - v2, u1 - v3);
            let (b0, b2) = (float_reduce(a0, p, inv), float_reduce(a2, p, inv));
            let (c1, c3) = (float_mul(a1, w1, wp1, p), float_mul(a3, w2, wp2, p));
            block[0] = word_of(float_canonical(b0 + c1, p, inv));
            block[1] = word_of(float_canonical(b0 - c1, p, inv));
            block[2] = word_of(float_canonical(b2 + c3, p, inv));
            block[3] = word_of(float_canonical(b2 - c3, p, inv));
        }
    }

    /// The body of [`Ntt::inverse`] on doubles (module documentation), for $p < 2^{51}$ and $d
    /// \ge 16$: each input below $2p$ written as a double, the stages of half-length 1 to $d/4$
    /// with their sums and products reduced within $0.5001 p$ of 0 (a product of a difference of
    /// two products, unreduced, could grow by $p/2$ a stage for $p$ near $2^{51}$), the last stage
    /// with the products by $d^{-1}$ and $\psi^{-\mathrm{rev}(1)} d^{-1}$, and the residues in $[0,
    /// p)$ written as words.
    #[inline(always)]
    fn inverse_float_body(&self, a: &mut [u64]) {
        assert_eq!(a.len(), self.d, "a transform takes d residues");
        let f = self.float.as_ref().expect("the tables on doubles");
        let (p, inv) = (f.p, f.inv);
        let d = self.d;
        // The stages of half-length 1 (twiddles d/2 + 2i and d/2 + 2i + 1) and 2 (twiddle d/4 +
        // i) together on blocks of four, from the words: groups of blocks gathered as in the
        // forward transform, then the blocks after the last group one by one.
        let t = &f.inverse_blocks;
        let (groups, _) = a.as_chunks_mut::<{ 4 * BLOCK_GROUP }>();
        for (g, group) in groups.iter_mut().enumerate() {
            let at = g * BLOCK_GROUP..(g + 1) * BLOCK_GROUP;
            let (w, wp) = (&t.quarter.0[at.clone()], &t.quarter.1[at.clone()]);
            let (w1, wp1) = (&t.even.0[at.clone()], &t.even.1[at.clone()]);
            let (w2, wp2) = (&t.odd.0[at.clone()], &t.odd.1[at]);
            let mut x = [[0f64; BLOCK_GROUP]; 4];
            for b in 0..BLOCK_GROUP {
                for (e, xe) in x.iter_mut().enumerate() {
                    xe[b] = float_of(group[4 * b + e]);
                }
            }
            let mut out = [[0f64; BLOCK_GROUP]; 4];
            for b in 0..BLOCK_GROUP {
                let (x0, x1, x2, x3) = (x[0][b], x[1][b], x[2][b], x[3][b]);
                let a0 = float_reduce(x0 + x1, p, inv);
                let a1 = float_reduce(float_mul(x0 - x1, w1[b], wp1[b], p), p, inv);
                let a2 = float_reduce(x2 + x3, p, inv);
                let a3 = float_reduce(float_mul(x2 - x3, w2[b], wp2[b], p), p, inv);
                out[0][b] = float_reduce(a0 + a2, p, inv);
                out[1][b] = float_reduce(a1 + a3, p, inv);
                out[2][b] = float_reduce(float_mul(a0 - a2, w[b], wp[b], p), p, inv);
                out[3][b] = float_reduce(float_mul(a1 - a3, w[b], wp[b], p), p, inv);
            }
            for b in 0..BLOCK_GROUP {
                for (e, oe) in out.iter().enumerate() {
                    group[4 * b + e] = oe[b].to_bits();
                }
            }
        }
        let done = groups.len() * BLOCK_GROUP;
        let pairs = &f.inverse[d / 2..d];
        let quarter = &f.inverse[d / 4..d / 2];
        for (i, block) in a.as_chunks_mut::<4>().0.iter_mut().enumerate().skip(done) {
            let (w, wp) = quarter[i];
            let ((w1, wp1), (w2, wp2)) = (pairs[2 * i], pairs[2 * i + 1]);
            let (x0, x1, x2, x3) = (
                float_of(block[0]),
                float_of(block[1]),
                float_of(block[2]),
                float_of(block[3]),
            );
            let a0 = float_reduce(x0 + x1, p, inv);
            let a1 = float_reduce(float_mul(x0 - x1, w1, wp1, p), p, inv);
            let a2 = float_reduce(x2 + x3, p, inv);
            let a3 = float_reduce(float_mul(x2 - x3, w2, wp2, p), p, inv);
            block[0] = float_reduce(a0 + a2, p, inv).to_bits();
            block[1] = float_reduce(a1 + a3, p, inv).to_bits();
            block[2] = float_reduce(float_mul(a0 - a2, w, wp, p), p, inv).to_bits();
            block[3] = float_reduce(float_mul(a1 - a3, w, wp, p), p, inv).to_bits();
        }
        let (mut half, mut blocks) = (4, d / 8);
        while blocks > 1 {
            let twiddles = &f.inverse[blocks..2 * blocks];
            if half == 4 {
                // Two blocks at a time on eight lanes, as in the forward transform.
                for (pair, tw) in a
                    .as_chunks_mut::<16>()
                    .0
                    .iter_mut()
                    .zip(twiddles.as_chunks::<2>().0)
                {
                    let mut x = [0f64; 8];
                    let mut y = [0f64; 8];
                    let mut w = [0f64; 8];
                    let mut wp = [0f64; 8];
                    for j in 0..4 {
                        for b in 0..2 {
                            x[4 * b + j] = f64::from_bits(pair[8 * b + j]);
                            y[4 * b + j] = f64::from_bits(pair[8 * b + 4 + j]);
                            (w[4 * b + j], wp[4 * b + j]) = tw[b];
                        }
                    }
                    let mut out = [[0u64; 8]; 2];
                    for l in 0..8 {
                        let (u, v) = (x[l], y[l]);
                        out[0][l] = float_reduce(u + v, p, inv).to_bits();
                        out[1][l] =
                            float_reduce(float_mul(u - v, w[l], wp[l], p), p, inv).to_bits();
                    }
                    for j in 0..4 {
                        for b in 0..2 {
                            pair[8 * b + j] = out[0][4 * b + j];
                            pair[8 * b + 4 + j] = out[1][4 * b + j];
                        }
                    }
                }
            } else {
                for (block, &(w, wp)) in a.chunks_exact_mut(2 * half).zip(twiddles) {
                    let (low, high) = block.split_at_mut(half);
                    for (x, y) in low.iter_mut().zip(high.iter_mut()) {
                        let (u, v) = (f64::from_bits(*x), f64::from_bits(*y));
                        *x = float_reduce(u + v, p, inv).to_bits();
                        *y = float_reduce(float_mul(u - v, w, wp, p), p, inv).to_bits();
                    }
                }
            }
            half *= 2;
            blocks /= 2;
        }
        // The last stage, its outputs times d^-1, into [0, p) as words.
        let ((ws, wps), (wl, wpl)) = (f.scale, f.last);
        let (low, high) = a.split_at_mut(half);
        for (x, y) in low.iter_mut().zip(high.iter_mut()) {
            let (u, v) = (f64::from_bits(*x), f64::from_bits(*y));
            let r = float_mul(u + v, ws, wps, p);
            let t = float_mul(u - v, wl, wpl, p);
            *x = word_of(float_canonical(r, p, inv));
            *y = word_of(float_canonical(t, p, inv));
        }
    }

    /// The body of [`Ntt::forward`] with IFMA (module documentation), for $p < 2^{51}$ and $d \ge
    /// 32: each input below $4p$ brought below $2p$, the stages of half-length $d/2$ down to 8 on
    /// eight lanes of a block, that of 4 on two blocks at a time, the last two on groups of eight
    /// blocks gathered by their place in the block, every value in $[0, 2p)$, then each in $[0,
    /// p)$.
    #[inline(always)]
    fn forward_ifma_body<M: Mul52>(&self, m: M, a: &mut [u64]) {
        assert_eq!(a.len(), self.d, "a transform takes d residues");
        let t = self.ifma.as_ref().expect("the tables of IFMA");
        let (p, d) = (self.p, self.d);
        let two_p = 2 * p;
        let negp = [(1u64 << 52) - p; 8];
        for x in a.iter_mut() {
            *x = (*x).min(x.wrapping_sub(two_p));
        }
        let mut blocks = 1;
        while blocks < d / 4 {
            let half = d / (2 * blocks);
            let twiddles = &t.forward[blocks..2 * blocks];
            if half >= 8 {
                for (block, &(w, w52)) in a.chunks_exact_mut(2 * half).zip(twiddles) {
                    let (low, high) = block.split_at_mut(half);
                    let (lows, _) = low.as_chunks_mut::<8>();
                    let (highs, _) = high.as_chunks_mut::<8>();
                    for (x, y) in lows.iter_mut().zip(highs.iter_mut()) {
                        (*x, *y) = ct52(m, *x, *y, [w; 8], [w52; 8], negp, two_p);
                    }
                }
            } else {
                // half = 4: two blocks at a time.
                for (pair, tw) in a
                    .as_chunks_mut::<16>()
                    .0
                    .iter_mut()
                    .zip(twiddles.as_chunks::<2>().0)
                {
                    let (mut x, mut y, mut w, mut w52) = ([0; 8], [0; 8], [0; 8], [0; 8]);
                    for j in 0..4 {
                        for b in 0..2 {
                            x[4 * b + j] = pair[8 * b + j];
                            y[4 * b + j] = pair[8 * b + 4 + j];
                            (w[4 * b + j], w52[4 * b + j]) = tw[b];
                        }
                    }
                    let (u, v) = ct52(m, x, y, w, w52, negp, two_p);
                    for j in 0..4 {
                        for b in 0..2 {
                            pair[8 * b + j] = u[4 * b + j];
                            pair[8 * b + 4 + j] = v[4 * b + j];
                        }
                    }
                }
            }
            blocks *= 2;
        }
        // The stages of half-length 2 and 1 on groups of eight blocks of four.
        let s = &t.forward_blocks;
        for (g, group) in a.as_chunks_mut::<32>().0.iter_mut().enumerate() {
            let (w, w52) = (lanes(&s.quarter.0, g), lanes(&s.quarter.1, g));
            let (w1, w152) = (lanes(&s.even.0, g), lanes(&s.even.1, g));
            let (w2, w252) = (lanes(&s.odd.0, g), lanes(&s.odd.1, g));
            let mut x = [[0u64; 8]; 4];
            for b in 0..8 {
                for (e, xe) in x.iter_mut().enumerate() {
                    xe[b] = group[4 * b + e];
                }
            }
            let (a0, a2) = ct52(m, x[0], x[2], w, w52, negp, two_p);
            let (a1, a3) = ct52(m, x[1], x[3], w, w52, negp, two_p);
            let (b0, b1) = ct52(m, a0, a1, w1, w152, negp, two_p);
            let (b2, b3) = ct52(m, a2, a3, w2, w252, negp, two_p);
            let out = [below8(b0, p), below8(b1, p), below8(b2, p), below8(b3, p)];
            for b in 0..8 {
                for (e, oe) in out.iter().enumerate() {
                    group[4 * b + e] = oe[b];
                }
            }
        }
    }

    /// The body of [`Ntt::inverse`] with IFMA, for $p < 2^{51}$ and $d \ge 32$: the first two
    /// stages on groups of eight blocks, that of half-length 4 on two blocks at a time, the
    /// others on eight lanes of a block, the last with the products by $d^{-1}$ and
    /// $\psi^{-\mathrm{rev}(1)} d^{-1}$, every value in $[0, 2p)$, then each in $[0, p)$.
    #[inline(always)]
    fn inverse_ifma_body<M: Mul52>(&self, m: M, a: &mut [u64]) {
        assert_eq!(a.len(), self.d, "a transform takes d residues");
        let t = self.ifma.as_ref().expect("the tables of IFMA");
        let (p, d) = (self.p, self.d);
        let two_p = 2 * p;
        let negp = [(1u64 << 52) - p; 8];
        let s = &t.inverse_blocks;
        for (g, group) in a.as_chunks_mut::<32>().0.iter_mut().enumerate() {
            let (w, w52) = (lanes(&s.quarter.0, g), lanes(&s.quarter.1, g));
            let (w1, w152) = (lanes(&s.even.0, g), lanes(&s.even.1, g));
            let (w2, w252) = (lanes(&s.odd.0, g), lanes(&s.odd.1, g));
            let mut x = [[0u64; 8]; 4];
            for b in 0..8 {
                for (e, xe) in x.iter_mut().enumerate() {
                    xe[b] = group[4 * b + e];
                }
            }
            let (a0, a1) = gs52(m, x[0], x[1], w1, w152, negp, two_p);
            let (a2, a3) = gs52(m, x[2], x[3], w2, w252, negp, two_p);
            let (b0, b2) = gs52(m, a0, a2, w, w52, negp, two_p);
            let (b1, b3) = gs52(m, a1, a3, w, w52, negp, two_p);
            let out = [b0, b1, b2, b3];
            for b in 0..8 {
                for (e, oe) in out.iter().enumerate() {
                    group[4 * b + e] = oe[b];
                }
            }
        }
        let (mut half, mut blocks) = (4, d / 8);
        while blocks > 1 {
            let twiddles = &t.inverse[blocks..2 * blocks];
            if half >= 8 {
                for (block, &(w, w52)) in a.chunks_exact_mut(2 * half).zip(twiddles) {
                    let (low, high) = block.split_at_mut(half);
                    let (lows, _) = low.as_chunks_mut::<8>();
                    let (highs, _) = high.as_chunks_mut::<8>();
                    for (x, y) in lows.iter_mut().zip(highs.iter_mut()) {
                        (*x, *y) = gs52(m, *x, *y, [w; 8], [w52; 8], negp, two_p);
                    }
                }
            } else {
                for (pair, tw) in a
                    .as_chunks_mut::<16>()
                    .0
                    .iter_mut()
                    .zip(twiddles.as_chunks::<2>().0)
                {
                    let (mut x, mut y, mut w, mut w52) = ([0; 8], [0; 8], [0; 8], [0; 8]);
                    for j in 0..4 {
                        for b in 0..2 {
                            x[4 * b + j] = pair[8 * b + j];
                            y[4 * b + j] = pair[8 * b + 4 + j];
                            (w[4 * b + j], w52[4 * b + j]) = tw[b];
                        }
                    }
                    let (u, v) = gs52(m, x, y, w, w52, negp, two_p);
                    for j in 0..4 {
                        for b in 0..2 {
                            pair[8 * b + j] = u[4 * b + j];
                            pair[8 * b + 4 + j] = v[4 * b + j];
                        }
                    }
                }
            }
            half *= 2;
            blocks /= 2;
        }
        // The last stage: (x + y) d^-1 and (x - y) psi^-rev(1) d^-1, in [0, p).
        let ((ws, ws52), (wl, wl52)) = (t.scale, t.last);
        let (low, high) = a.split_at_mut(half);
        let (lows, _) = low.as_chunks_mut::<8>();
        let (highs, _) = high.as_chunks_mut::<8>();
        for (x, y) in lows.iter_mut().zip(highs.iter_mut()) {
            let sum = below8(add8(*x, *y), two_p);
            let diff = below8(sub8(*x, *y, two_p), two_p);
            *x = below8(shoup52(m, sum, [ws; 8], [ws52; 8], negp), p);
            *y = below8(shoup52(m, diff, [wl; 8], [wl52; 8], negp), p);
        }
    }

    /// The body of [`Ntt::forward`]: the stages of half-length $d/2$ down to 4, then the last two
    /// stages and the final reduction together on blocks of four entries.
    #[inline(always)]
    fn forward_body(&self, a: &mut [u64]) {
        assert_eq!(a.len(), self.d, "a transform takes d residues");
        let (p, d) = (self.p, self.d);
        let two_p = 2 * p;
        let fused = if d >= 4 { d / 4 } else { d };
        let (mut half, mut blocks) = (d, 1);
        while blocks < fused {
            half /= 2;
            let twiddles = &self.forward[blocks..2 * blocks];
            for (block, &(w, s)) in a.chunks_exact_mut(2 * half).zip(twiddles) {
                let (low, high) = block.split_at_mut(half);
                for (x, y) in low.iter_mut().zip(high.iter_mut()) {
                    // u in [0, 2p) and v in [0, 2p), so both outputs lie in [0, 4p).
                    let u = if *x >= two_p { *x - two_p } else { *x };
                    let v = mul_lazy(*y, w, s, p);
                    *x = u + v;
                    *y = u + two_p - v;
                }
            }
            blocks *= 2;
        }
        if d < 4 {
            for x in a.iter_mut() {
                let y = if *x >= two_p { *x - two_p } else { *x };
                *x = if y >= p { y - p } else { y };
            }
            return;
        }
        // The stage of half-length 2 (twiddle d/4 + i for block i of four) and that of 1
        // (twiddles d/2 + 2i and d/2 + 2i + 1), then each entry from [0, 4p) into [0, p).
        let quarter = &self.forward[d / 4..d / 2];
        let pairs = &self.forward[d / 2..d];
        for ((block, &(w, s)), twiddles) in a
            .as_chunks_mut::<4>()
            .0
            .iter_mut()
            .zip(quarter)
            .zip(pairs.as_chunks::<2>().0)
        {
            let [(w1, s1), (w2, s2)] = *twiddles;
            let [x0, x1, x2, x3] = *block;
            let u0 = if x0 >= two_p { x0 - two_p } else { x0 };
            let u1 = if x1 >= two_p { x1 - two_p } else { x1 };
            let v2 = mul_lazy(x2, w, s, p);
            let v3 = mul_lazy(x3, w, s, p);
            let (a0, a1, a2, a3) = (u0 + v2, u1 + v3, u0 + two_p - v2, u1 + two_p - v3);
            let b0 = if a0 >= two_p { a0 - two_p } else { a0 };
            let b2 = if a2 >= two_p { a2 - two_p } else { a2 };
            let c1 = mul_lazy(a1, w1, s1, p);
            let c3 = mul_lazy(a3, w2, s2, p);
            let out = [b0 + c1, b0 + two_p - c1, b2 + c3, b2 + two_p - c3];
            for (x, y) in block.iter_mut().zip(out) {
                let z = if y >= two_p { y - two_p } else { y };
                *x = if z >= p { z - p } else { z };
            }
        }
    }

    /// The body of [`Ntt::inverse`]: the stages of half-length 1 and 2 together on blocks of four
    /// entries, the stages up to half-length $d/4$, then the last stage with the product by
    /// $d^{-1}$ and the final reduction.
    #[inline(always)]
    fn inverse_body(&self, a: &mut [u64]) {
        assert_eq!(a.len(), self.d, "a transform takes d residues");
        let (p, d) = (self.p, self.d);
        let two_p = 2 * p;
        let (mut half, mut blocks) = (1, d / 2);
        if d >= 4 {
            let pairs = &self.inverse[d / 2..d];
            let quarter = &self.inverse[d / 4..d / 2];
            for ((block, twiddles), &(w, s)) in a
                .as_chunks_mut::<4>()
                .0
                .iter_mut()
                .zip(pairs.as_chunks::<2>().0)
                .zip(quarter)
            {
                // Inputs in [0, 2p): each butterfly keeps its outputs in [0, 2p).
                let [(w1, s1), (w2, s2)] = *twiddles;
                let [x0, x1, x2, x3] = *block;
                let s01 = x0 + x1;
                let s23 = x2 + x3;
                let a0 = if s01 >= two_p { s01 - two_p } else { s01 };
                let a1 = mul_lazy(x0 + two_p - x1, w1, s1, p);
                let a2 = if s23 >= two_p { s23 - two_p } else { s23 };
                let a3 = mul_lazy(x2 + two_p - x3, w2, s2, p);
                let s02 = a0 + a2;
                let s13 = a1 + a3;
                block[0] = if s02 >= two_p { s02 - two_p } else { s02 };
                block[1] = if s13 >= two_p { s13 - two_p } else { s13 };
                block[2] = mul_lazy(a0 + two_p - a2, w, s, p);
                block[3] = mul_lazy(a1 + two_p - a3, w, s, p);
            }
            half = 4;
            blocks = d / 8;
        }
        while blocks > 1 {
            let twiddles = &self.inverse[blocks..2 * blocks];
            for (block, &(w, s)) in a.chunks_exact_mut(2 * half).zip(twiddles) {
                let (low, high) = block.split_at_mut(half);
                for (x, y) in low.iter_mut().zip(high.iter_mut()) {
                    // Both inputs lie in [0, 2p), and so do both outputs.
                    let (u, v) = (*x, *y);
                    let sum = u + v;
                    *x = if sum >= two_p { sum - two_p } else { sum };
                    *y = mul_lazy(u + two_p - v, w, s, p);
                }
            }
            half *= 2;
            blocks /= 2;
        }
        let (ws, ss) = self.scale;
        if blocks == 1 {
            // The last stage, its outputs times d^-1: x + y by d^-1 and (x - y) psi^-rev(1) by
            // psi^-rev(1) d^-1, each from [0, 2p) into [0, p).
            let (wl, sl) = self.last;
            let (low, high) = a.split_at_mut(half);
            for (x, y) in low.iter_mut().zip(high.iter_mut()) {
                let (u, v) = (*x, *y);
                let r = mul_lazy(u + v, ws, ss, p);
                let t = mul_lazy(u + two_p - v, wl, sl, p);
                *x = if r >= p { r - p } else { r };
                *y = if t >= p { t - p } else { t };
            }
        } else {
            for x in a.iter_mut() {
                let y = mul_lazy(*x, ws, ss, p);
                *x = if y >= p { y - p } else { y };
            }
        }
    }
}

/// [`Ntt::forward_body`] as a computation of [`kafes_simd::vectorize`].
struct Forward<'a, 'b>(&'a Ntt, &'b mut [u64]);

impl kafes_simd::Vectorize for Forward<'_, '_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        self.0.forward_body(self.1);
    }
}

/// [`Ntt::inverse_body`] as a computation of [`kafes_simd::vectorize`].
struct Inverse<'a, 'b>(&'a Ntt, &'b mut [u64]);

impl kafes_simd::Vectorize for Inverse<'_, '_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        self.0.inverse_body(self.1);
    }
}

/// [`Ntt::forward_ifma_body`] as a computation of [`kafes_simd::vectorize_ifma`].
struct ForwardIfma<'a, 'b>(&'a Ntt, &'b mut [u64]);

impl kafes_simd::VectorizeIfma for ForwardIfma<'_, '_> {
    type Output = ();

    #[inline(always)]
    fn run(self, ifma: kafes_simd::Ifma) {
        self.0.forward_ifma_body(ifma, self.1);
    }
}

/// [`Ntt::inverse_ifma_body`] as a computation of [`kafes_simd::vectorize_ifma`].
struct InverseIfma<'a, 'b>(&'a Ntt, &'b mut [u64]);

impl kafes_simd::VectorizeIfma for InverseIfma<'_, '_> {
    type Output = ();

    #[inline(always)]
    fn run(self, ifma: kafes_simd::Ifma) {
        self.0.inverse_ifma_body(ifma, self.1);
    }
}

/// [`Ntt::forward_float_body`] as a computation of [`kafes_simd::vectorize`].
struct ForwardFloat<'a, 'b>(&'a Ntt, &'b mut [u64]);

impl kafes_simd::Vectorize for ForwardFloat<'_, '_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        self.0.forward_float_body(self.1);
    }
}

/// [`Ntt::inverse_float_body`] as a computation of [`kafes_simd::vectorize`].
struct InverseFloat<'a, 'b>(&'a Ntt, &'b mut [u64]);

impl kafes_simd::Vectorize for InverseFloat<'_, '_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        self.0.inverse_float_body(self.1);
    }
}

#[cfg(test)]
mod tests {
    //! The transforms against kafes-math's `NttPlan` (natural order) at every degree from 2 to 4096
    //! for primes of 40 to 62 bits, on random residues and at the largest inputs, the round trips,
    //! and the lazy Shoup product against the exact product at the edges.
    use super::*;
    use crate::rns::{ntt_primes, root_of_unity};
    use kafes_math::ntt::{NTT_PRIMES, NttPlan};
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha20Rng;

    /// A transform in place with the given kernels.
    type Transform = fn(&Ntt, kafes_simd::Kernels, &mut [u64]);

    #[test]
    fn lazy_products_lie_below_twice_the_prime() {
        let mut rng = ChaCha20Rng::seed_from_u64(40);
        for p in [3u64, 65537, (1 << 61) - 1, NTT_PRIMES[0].0] {
            for _ in 0..2000 {
                let w = rng.next_u64() % p;
                let x = match rng.next_u64() % 4 {
                    0 => u64::MAX,
                    1 => 4 * p - 1,
                    _ => rng.next_u64(),
                };
                let r = mul_lazy(x, w, shoup(w, p), p);
                assert!(r < 2 * p);
                assert_eq!(
                    u128::from(r) % u128::from(p),
                    u128::from(x) * u128::from(w) % u128::from(p)
                );
            }
        }
    }

    #[test]
    fn transforms_match_the_natural_order_of_nttplan() {
        let mut rng = ChaCha20Rng::seed_from_u64(41);
        let mut cases: Vec<(u64, usize)> = Vec::new();
        for log_d in 1..=12 {
            let d = 1usize << log_d;
            cases.push((NTT_PRIMES[0].0, d));
            cases.push((NTT_PRIMES[8].0, d));
        }
        for d in [64usize, 512, 1024] {
            for bits in [40u32, 51, 54, 62] {
                for p in ntt_primes(d, bits, 2, &[]).unwrap() {
                    cases.push((p, d));
                }
            }
        }
        for (p, d) in cases {
            let psi = root_of_unity(p, d);
            let ntt = Ntt::new(p, d, psi);
            let plan = NttPlan::new(p, d, psi).unwrap();
            for round in 0..4 {
                let a: Vec<u64> = (0..d)
                    .map(|j| match round {
                        0 => p - 1,
                        1 if j % 2 == 0 => 0,
                        _ => rng.next_u64() % p,
                    })
                    .collect();
                let mut natural = a.clone();
                plan.forward(&mut natural).unwrap();
                // Each choice of instructions, on doubles where it may (`Ntt::floats`) and on
                // words.
                let paths: [(Transform, Transform); 2] = [
                    (Ntt::forward_with, Ntt::inverse_with),
                    (Ntt::forward_words_with, Ntt::inverse_words_with),
                ];
                for kernels in kafes_simd::vectorize_choices() {
                    for (forward, inverse) in paths {
                        let mut fast = a.clone();
                        forward(&ntt, kernels, &mut fast);
                        for (j, x) in fast.iter().enumerate() {
                            assert_eq!(*x, natural[bit_reverse(j, d)], "p {p}, d {d}, entry {j}");
                        }
                        inverse(&ntt, kernels, &mut fast);
                        assert_eq!(fast, a, "p {p}, d {d}");
                        // Unreduced inputs, below 4p forward and below 2p backward, transform as
                        // their residues.
                        let mut fast: Vec<u64> = a.iter().map(|x| x + 3 * p).collect();
                        forward(&ntt, kernels, &mut fast);
                        for (j, x) in fast.iter().enumerate() {
                            assert_eq!(*x, natural[bit_reverse(j, d)]);
                        }
                        let mut wide: Vec<u64> = fast.iter().map(|x| x + p).collect();
                        inverse(&ntt, kernels, &mut wide);
                        assert_eq!(wide, a, "p {p}, d {d}");
                    }
                }
            }
        }
    }

    /// The transforms with IFMA against kafes-math's `NttPlan`, by the portable definitions of the
    /// instructions (here) and by the instructions where the processor has them (the dispatch of
    /// `forward_with` with the process's kernels): primes up to the largest below $2^{51}$,
    /// degrees from 32, inputs at the edges and unreduced inputs.
    #[test]
    fn transforms_with_ifma_match_the_natural_order_of_nttplan() {
        let mut rng = ChaCha20Rng::seed_from_u64(43);
        let mut cases: Vec<(u64, usize)> = Vec::new();
        for d in [32usize, 64, 512, 1024, 4096] {
            for bits in [20u32, 40, 50, 51] {
                for p in ntt_primes(d.max(64), bits, 2, &[]).unwrap() {
                    cases.push((p, d));
                }
            }
        }
        for (p, d) in cases {
            let psi = root_of_unity(p, d);
            let ntt = Ntt::new(p, d, psi);
            assert!(ntt.ifma.is_some());
            let plan = NttPlan::new(p, d, psi).unwrap();
            for round in 0..4 {
                let a: Vec<u64> = (0..d)
                    .map(|j| match round {
                        0 => p - 1,
                        1 if j % 2 == 0 => 0,
                        _ => rng.next_u64() % p,
                    })
                    .collect();
                let mut natural = a.clone();
                plan.forward(&mut natural).unwrap();
                let mut x = a.clone();
                ntt.forward_ifma_body(Portable52, &mut x);
                for (j, v) in x.iter().enumerate() {
                    assert_eq!(*v, natural[bit_reverse(j, d)], "p {p}, d {d}, entry {j}");
                }
                ntt.inverse_ifma_body(Portable52, &mut x);
                assert_eq!(x, a, "p {p}, d {d}");
                let mut x: Vec<u64> = a.iter().map(|v| v + 3 * p).collect();
                ntt.forward_ifma_body(Portable52, &mut x);
                for (j, v) in x.iter().enumerate() {
                    assert_eq!(*v, natural[bit_reverse(j, d)]);
                }
                let mut wide: Vec<u64> = x.iter().map(|v| v + p).collect();
                ntt.inverse_ifma_body(Portable52, &mut wide);
                assert_eq!(wide, a, "p {p}, d {d}");
                // With the instructions where the processor has them.
                let mut x = a.clone();
                ntt.forward_with(kafes_simd::kernels(), &mut x);
                for (j, v) in x.iter().enumerate() {
                    assert_eq!(*v, natural[bit_reverse(j, d)]);
                }
                ntt.inverse_with(kafes_simd::kernels(), &mut x);
                assert_eq!(x, a);
            }
        }
    }

    /// The transforms on doubles run where the instructions allow: for primes below $2^{51}$ and
    /// $d \ge 16$, with AVX2 or AVX-512 on x86-64 and always on AArch64.
    #[test]
    fn transforms_on_doubles_take_primes_below_2_51() {
        let small = ntt_primes(64, 51, 1, &[]).unwrap()[0];
        let large = ntt_primes(64, 52, 1, &[]).unwrap()[0];
        assert!(
            Ntt::new(small, 64, root_of_unity(small, 64))
                .float
                .is_some()
        );
        assert!(
            Ntt::new(large, 64, root_of_unity(large, 64))
                .float
                .is_none()
        );
        // A prime = 1 mod 128 is one = 1 mod 16 too, for d = 8.
        let p = ntt_primes(64, 40, 1, &[]).unwrap()[0];
        assert!(Ntt::new(p, 8, root_of_unity(p, 8)).float.is_none());
        let ntt = Ntt::new(small, 64, root_of_unity(small, 64));
        assert_eq!(
            ntt.floats(kafes_simd::Kernels::PORTABLE),
            cfg!(target_arch = "aarch64")
        );
    }

    /// The product and the reduction on doubles against exact products modulo $p$ in 128 bits,
    /// at random and at the edges: primes up to the largest below $2^{51}$, factors $\lvert y
    /// \rvert$ up to $2^{53} - 1$, $w$ from 0 to $p - 1$ and values $\lvert x \rvert$ up to $8p$, with
    /// the bounds of the module documentation on the results.
    #[test]
    fn products_and_reductions_on_doubles_are_exact() {
        let mut rng = ChaCha20Rng::seed_from_u64(42);
        let mut primes = vec![(1u64 << 51) - 1, (1 << 51) - 3, 2251799813640193, 65537, 3];
        primes.extend(ntt_primes(1024, 51, 3, &[]).unwrap());
        primes.extend(ntt_primes(1024, 44, 2, &[]).unwrap());
        let edge_y = (1i64 << 53) - 1;
        for p in primes {
            let pf = p as f64;
            let inv = 1.0 / pf;
            let pi = i128::from(p);
            for round in 0..20_000 {
                let w = match round % 5 {
                    0 => 0,
                    1 => p - 1,
                    _ => rng.next_u64() % p,
                };
                let y: i64 = match round % 7 {
                    0 => edge_y,
                    1 => -edge_y,
                    2 => 0,
                    3 => (rng.next_u64() % (4 * p)) as i64 - 2 * p as i64,
                    _ => (rng.next_u64() >> 11) as i64 * if round % 2 == 0 { 1 } else { -1 },
                };
                let (wf, wp) = (w as f64, w as f64 / pf);
                let r = float_mul(y as f64, wf, wp, pf);
                assert_eq!(r, r.trunc(), "an integer");
                let ri = r as i128;
                assert_eq!(
                    (ri - i128::from(y) * i128::from(w)).rem_euclid(pi),
                    0,
                    "p {p}, y {y}, w {w}"
                );
                // |r| <= (1/2 + |y| 2^-52 + 2^-50) p.
                let bound =
                    (0.5 + (y.unsigned_abs() as f64) / 4_503_599_627_370_496.0 + 1e-15) * pf;
                assert!((r.abs()) <= bound, "p {p}, y {y}, w {w}, r {r}");
                let x: i64 = match round % 3 {
                    0 => 8 * p as i64,
                    1 => -8 * (p as i64),
                    _ => (rng.next_u64() % (16 * p)) as i64 - 8 * p as i64,
                };
                if x.unsigned_abs() < 1 << 53 {
                    let t = float_reduce(x as f64, pf, inv);
                    assert_eq!(t, t.trunc());
                    assert_eq!((t as i128 - i128::from(x)).rem_euclid(pi), 0);
                    assert!(t.abs() <= (0.5 + 1.0 / 562_949_953_421_312.0) * pf);
                    let c = float_canonical(x as f64, pf, inv);
                    assert_eq!(c as i128, i128::from(x).rem_euclid(pi));
                    assert_eq!(word_of(c), c as u64);
                }
            }
            for x in [0u64, 1, p - 1, 2 * p - 1] {
                if x < 1 << 52 {
                    assert_eq!(float_of(x), x as f64);
                    assert_eq!(word_of(float_of(x)), x);
                }
            }
        }
    }
}
