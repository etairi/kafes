//! The relation of one fold on its successor witness (paper, Section 7, Fig. 5), its quotient
//! lift (Eqs. (111) to (114)) and the batched row of the fused sum-check (Eq. (123)), for both
//! opening methods.
//!
//! **Rows** (in the order of `crate::schedule::Row`), each over its own ring and read on the
//! witness of `crate::schedule::Layout`, with $e_i$ recomposed from its digits $\hat e$ in base
//! $b_1$ and $z_j = \sum_v b_z^v \hat z_{j,v}$:
//! 1. Fold evaluation. Under the evaluation trace, in $\mathcal R_{q,d_A}$ (Eq. (103)): $\sum_i c_i
//!    e_i - \sum_x a_x \sum_u b^u z_{x\delta_{com} + u} = 0$, $a_x = \widetilde{eq}(\rho_{pos}, x)$
//!    embedded in $\mathcal R_{q,d_A}^H$. Under packing, the carrier row in $S_E =
//!    E\[Y\]/(Y^{d_{car}} + 1)$ (Eq. (102)): $\sum_i c_i(Y) e_i(Y) - L(\mathbf G \mathbf z)(Y) = 0$,
//!    with $c_i \in S$, $e_i(Y) = \sum_{t,j} \beta_t e_{i,t,j} Y^j$ and $L(\mathbf G \mathbf z)(Y) =
//!    \sum_{x,a,j} \widetilde{eq}(\mathbf r_{pos}, x) \widetilde{eq}(\mathbf r_{pack}, a) (\mathbf G
//!    \mathbf z)_x\[a + s j\] Y^j$, $s = d_A/d_{car}$ (`crate::packing`). Its coefficients lie in
//!    $E$, and it is held by its $k$ planes over $\mathbb F_q$.
//! 2. Inner consistency, $n_A$ rows in $\mathcal R_{q,d_A}$ (Eqs. (64) and (104)): $\sum_j \mathbf
//!    A\[a\]\[j\] z_j - \sum_i c^A_i t_{i,a} = 0$, with $t_{i,a} = \sum_u b_1^u \hat t_{i,a,u}$ and
//!    $c^A_i = \iota(c_i)$ under packing, $c_i$ under the trace.
//! 3. Outer consistency, $n_B$ rows per slice in $\mathcal R_{q,d_B}$ (Eq. (105)): $\mathbf B
//!    \mathbf x_{B,s} = \mathbf u_s$, the input $\mathbf x_{B,s}$ read from $\hat{\mathbf t}$.
//! 4. Opening consistency, $n_D$ rows in $\mathcal R_{q,d_D}$ (Eq. (106)): $\mathbf D \hat{\mathbf
//!    e} = \mathbf v$, $\hat{\mathbf e}$ in the layout of Eq. (346) with $(D, d) = (d_{op}, d_D)$.
//! 5. At a compressed level, the chains (Eq. (47), `crate::compress`): the targets $\mathbf u_s$
//!    of the outer rows and $\mathbf v$ of the opening rows become the recompositions $\sum_u 2^u
//!    \xi_{v + s_0 u}$ of the first digits of their chains, and each chain adds the rows of
//!    $\mathbf K_1 \hat{\boldsymbol\xi}_1 = \mathbf G \hat{\boldsymbol\xi}_2$ in $\mathcal
//!    R_{q,d_1}$ and of $\mathbf K_2 \hat{\boldsymbol\xi}_2 = \mathbf p$ in $\mathcal R_{q,d_2}$,
//!    with the payload $\mathbf p$ as the only public target of its path.
//! 6. The scalar row, over $E$. Under the trace (Eq. (101) with one claim): $\theta
//!    \sum_{i,\ell,\nu} \chi_{blk}(i) b_1^\ell T_{\rho_{pack}}(X^\nu) \hat e_{i,\ell,\nu} = T$, the
//!    value that the tensor reduction left. Under packing (Eqs. (94) and (100) with one claim,
//!    whose weight is $\vartheta = 1$): $\sum_{i,\ell,t,j} \widetilde{eq}(\mathbf r_{blk}, i)
//!    b_1^\ell \beta_t \widetilde{eq}(\mathbf r_{tail}, j) \hat e_{i,\ell,t,j} = v_{root}$, the
//!    claimed value.
//!
//! **Normal form and quotients.** Every ring row is $\sum_c A_c(X) W_c(X) - Y(X)$ with public
//! multipliers $A_c$ of degree below $d_r$ and witness polynomials $W_c$ that read one witness
//! entry per coefficient (Eqs. (108) to (110)). In row 1 under the trace the occurrences are $(i,
//! \ell)$ with $A = b_1^\ell c_i$ and $W$ the digit plane $\ell$ of $e_i$ across its native blocks,
//! and $(x, u, v)$ with $A = -b^u b_z^v a_x$ and $W = \hat z_{x\delta_{com} + u, v}$. Under
//! packing they are $(i, \ell, t)$ with $A = b_1^\ell \beta_t c_i(Y)$ and $W$ the digit plane
//! $\ell$ of coordinate plane $t$ of $e_i$, and the response enters through $L$, a linear map
//! from $\mathcal R_{q,d_A}^M$ to $S_E$ rather than a product in one ring: coefficient $a + s j$ of
//! $(\mathbf G \mathbf z)_x$ has the weight $-\widetilde{eq}(\mathbf r_{pos}, x)
//! \widetilde{eq}(\mathbf r_{pack}, a) Y^j$. In row 2 the occurrences are $(j, v)$ with $A = b_z^v \mathbf A\[a\]\[j\]$,
//! and $(i, u)$ with $A = -b_1^u c^A_i$ and $W$ the digit plane $u$ of $t_{i,a}$. Rows 3 and 4 and
//! the rows of the chains have one occurrence per column, and the recompositions of the chains'
//! digits enter as $Y$ does, with the weights $-2^u$. Summed over the digits, the unreduced
//! products are those of the recomposed elements, and the recompositions are of degree below
//! $d_r$, so the prover computes $P = \sum_c A_c W_c$ in $\mathbb Z_q\[X\]$ by exact products in
//! the ring of degree $2 d_r$, and the quotient of Eq. (111), $P - Y = (X^{d_r} + 1) Q$, is the
//! upper half of $P$ (the lower half minus $Y$ equals it when the row holds). The carrier row is
//! one polynomial over $E$ whose planes are polynomials over $\mathbb F_q$, as $c_i$ has base-field
//! coefficients: plane $t$ is $P_t = \sum_i c_i e_{i,t} - L(\mathbf G \mathbf z)_t$, $L(\mathbf G
//! \mathbf z)$ has degree below $d_{car}$, so its quotient $Q_{car} = \sum_t \beta_t Q_t$ has the
//! planes $Q_t$, the upper halves of $\sum_i c_i e_{i,t}$, and its modulus factor stays
//! $\alpha^{d_{car}} + 1$ (Eq. (113)). At $\alpha$ each row becomes the field identity of Eqs.
//! (112) to (114), whose weight on a witness entry at position $j$ of $W_c$ is $A_c(\alpha)
//! \alpha^j$, with $\iota(c_i)(\alpha) = c_i(\alpha^s)$ in the inner rows under packing, and on
//! quotient digit $u$, plane $t$, coefficient $k$ is $-(\alpha^{d_r} + 1) b_q^u \beta_t \alpha^k$,
//! one plane ($\beta_0 = 1$) for every row but the carrier row (App. C.2).
//!
//! **Batched row** (Eq. (123)). With $\omega_r = \widetilde{eq}(\tau_1, r)$ over the rows, the
//! carrier row being one row, $m(x) = \sum_r \omega_r M(\alpha)\[r, x\]$ and $V = \sum_r \omega_r
//! y_r(\alpha)$. The prover builds the whole vector $m$ ([`Public::weights`], [`Public::table`]),
//! and the verifier evaluates its multilinear extension at the end of the fused sum-check from
//! the factors of its weights (`crate::structured`, the paper's App. B and C), both from the same
//! parts ([`Public::batched`]): the row weights, the factors of the opening method, the gadget
//! powers and the matrices at $\alpha$, whose evaluation is the verifier's work linear in the
//! matrices (App. C.4).

use crate::commit;
use crate::compress::{self, ChainWitness};
use crate::ctx::Ctx;
use crate::field::{self, DEGREE, E};
use crate::lanes::Combination;
use crate::mle;
use crate::packing;
use crate::schedule::{FoldGeometry, Path, Row};
use crate::setup::View;
use crate::trace;
use crate::{Error, Result};
use kafes_math::decompose::g_inv_rows;
use kafes_math::par::loops::*;
use kafes_math::{Ext, Fqk, Poly, Ring, Subfield};
use kafes_simd::Kernels;

/// The public data of one fold's relation (module documentation).
#[derive(Clone, Debug)]
pub(crate) struct Public<'a> {
    /// The fold.
    pub(crate) fold: &'a FoldGeometry,
    /// $\mathbf A$, $n_A \times m_A$ at $d_A$.
    pub(crate) a: View<'a>,
    /// $\mathbf B$, $n_B \times m_B$ at $d_B$.
    pub(crate) b: View<'a>,
    /// $\mathbf D$, $n_D \times m_D$ at $d_D$.
    pub(crate) d: View<'a>,
    /// The fold challenges $c_i$, one per block: under packing elements of the subring $S$, of
    /// $d_{car}$ signed coefficients, which act on $\mathcal R_{q,d_A}$ as $\iota(c_i)$, and under
    /// the trace elements of $\mathcal R_{q,d_A}$, of $d_A$ signed coefficients.
    pub(crate) challenges: &'a [Vec<i64>],
    /// The weights of the point that the fold opens.
    pub(crate) point: Point<'a>,
    /// The payload of the commitment that the fold opens: $\mathbf u$, or its chain's.
    pub(crate) commitment: &'a [u64],
    /// The opening payload: $\mathbf v = \mathbf D \hat{\mathbf e}$, or its chain's.
    pub(crate) opening: &'a [u64],
    /// The target of the scalar row: $T$ under the trace, $v_{root}$ under packing.
    pub(crate) target: E,
    /// At a compressed level, the maps $\mathbf K_j$ of both chains (`ChainMaps`).
    pub(crate) chains: Option<ChainMaps<'a>>,
}

/// The weights of the point that a fold opens, by its opening method.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Point<'a> {
    /// Direct coefficient packing: the weights of the claim's point $\mathbf r$ on its four axes.
    Packing(&'a packing::Weights),
    /// The evaluation trace: the weights of the reduced point $\rho$, the subfield of $\mathcal
    /// R_{q,d_A}$ that embeds $a_x$, and $\theta$.
    Trace {
        /// $a_x$, $\chi_{blk}(i)$ and $T_{\rho_{pack}}(X^\nu)$.
        weights: &'a trace::Weights,
        /// $\mathcal R_{q,d_A}^H$.
        sub: &'a Subfield<DEGREE>,
        /// $\theta$.
        theta: E,
    },
}

/// The parts of the weights that the opening method fixes (module documentation, rows 1, 2 and
/// 6), at $\alpha$.
pub(crate) struct Factors {
    /// $c_i(\alpha)$, as $c_i$ acts in the fold row.
    pub(crate) fold_challenges: Vec<E>,
    /// $c^A_i(\alpha)$, as $c_i$ acts in the inner rows: $c_i(\alpha^s)$ under packing.
    pub(crate) inner_challenges: Vec<E>,
    /// The fold row's weight on position $x$ of the response: $a_x(\alpha)$ under the trace,
    /// $\widetilde{eq}(\mathbf r_{pos}, x)$ under packing.
    pub(crate) positions: Vec<E>,
    /// The fold row's weight on coefficient $\kappa < d_A$ of a response element: $\alpha^\kappa$
    /// under the trace, $\widetilde{eq}(\mathbf r_{pack}, a) \alpha^j$ for $\kappa = a + s j$ under
    /// packing.
    pub(crate) coefficients: Vec<E>,
    /// The fold row's weight on coordinate $\nu < d_{op}$ of a partial: $\alpha^\nu$ under the
    /// trace, $\beta_t \alpha^j$ for $\nu = t d_{car} + j$ under packing.
    pub(crate) fold_partial: Vec<E>,
    /// The scalar row's weight on coordinate $\nu$ of a partial: $T_{\rho_{pack}}(X^\nu)$ under the
    /// trace, $\beta_t \widetilde{eq}(\mathbf r_{tail}, j)$ under packing.
    pub(crate) scalar_partial: Vec<E>,
    /// The scalar row's weight on partial $i$: $\theta \chi_{blk}(i)$ under the trace,
    /// $\widetilde{eq}(\mathbf r_{blk}, i)$ under packing.
    pub(crate) scalar_blocks: Vec<E>,
}

/// What the batched row's table ([`Public::table`]) and its structured evaluation
/// (`crate::structured`) share, at $\alpha$ and $\tau_1$: the row weights, the powers of $\alpha$,
/// the factors of the opening method, the gadget powers, the matrices at $\alpha$ with the weights
/// of their rows, and the target $V$.
pub(crate) struct Batched {
    /// $\omega_r = \widetilde{eq}(\tau_1, r)$.
    pub(crate) omega: Vec<E>,
    /// $1, \alpha, \alpha^2, \dots$, past the largest degree of a row.
    pub(crate) apow: Vec<E>,
    /// The factors of the opening method.
    pub(crate) factors: Factors,
    /// The powers of $b$, $b_z$, $b_1$ and the quotient base.
    pub(crate) b_com: Vec<E>,
    pub(crate) b_z: Vec<E>,
    pub(crate) b_1: Vec<E>,
    pub(crate) b_q: Vec<E>,
    /// $\omega$ of the fold row.
    pub(crate) fold_weight: E,
    /// $\omega$ of the inner rows.
    pub(crate) inner: Vec<E>,
    /// $\sum_a \omega_{Inner(a)} \mathbf A\[a\]\[j\](\alpha)$, by column $j$ of $\mathbf A$.
    pub(crate) columns: Vec<E>,
    /// $\sum_r \omega_{Opening(r)} \mathbf D\[r\]\[j\](\alpha)$, by column $j$ of $\mathbf D$.
    pub(crate) openings: Vec<E>,
    /// $\mathbf B\[r\]\[j\](\alpha)$.
    pub(crate) outer: Vec<Vec<E>>,
    /// At a compressed level, the entries of the chains' maps at $\alpha$, by path and stage.
    pub(crate) maps: Option<[[Vec<Vec<E>>; 2]; 2]>,
    /// $V$.
    pub(crate) target: E,
}

/// The basis $\beta = (1, e_1, \dots, e_{k-1})$ of $E$ over $\mathbb F_q$, as elements of $E$.
pub(crate) fn basis(field: &Fqk<DEGREE>) -> [E; DEGREE] {
    core::array::from_fn(|t| {
        let mut x = Ext([0u64; DEGREE]);
        x.0[t] = 1;
        field.reduce(&x)
    })
}

/// The maps of the two chains of a compressed fold, by path (`crate::schedule::Path::ALL`) and
/// stage: $(\mathbf F_1, \mathbf F_2)$ and $(\mathbf H_1, \mathbf H_2)$.
pub(crate) type ChainMaps<'a> = [[View<'a>; 2]; 2];

/// $1, x, \dots, x^{n-1}$.
pub(crate) fn powers(field: &Fqk<DEGREE>, x: &E, n: usize) -> Vec<E> {
    let mut out = Vec::with_capacity(n);
    let mut p = field.one();
    for _ in 0..n {
        out.push(p);
        p = field.mul(&p, x);
    }
    out
}

/// $\sum_k p_k \alpha^k$ for residues $p_k$ and the canonical powers of $\alpha$, at most $2^{11}$
/// terms: each product of a residue and a coordinate is below $2^{64}$, its high and low 32 bits
/// are summed apart (each sum below $2^{43}$), and $2^{32} \equiv 99$ joins them.
pub(crate) fn at_residues(_field: &Fqk<DEGREE>, alpha: &[E], p: &[u64]) -> E {
    if p.iter().all(|c| *c < field::P32) {
        return dot(p, alpha);
    }
    let p: Vec<u64> = p.iter().map(|c| c % field::P32).collect();
    dot(&p, alpha)
}

/// [`at_residues`] for residues below $q$: the products of a residue and the four coordinates of
/// a power side by side, which the compiler takes as one vector multiplication.
#[inline(always)]
fn dot(p: &[u64], alpha: &[E]) -> E {
    debug_assert!(p.len() <= 1 << 11, "a ring element of degree at most 2^11");
    let mut lo = [0u64; DEGREE];
    let mut hi = [0u64; DEGREE];
    for (c, a) in p.iter().zip(alpha) {
        for t in 0..DEGREE {
            let x = (*c & 0xffff_ffff) * (a.0[t] & 0xffff_ffff);
            lo[t] += x & 0xffff_ffff;
            hi[t] += x >> 32;
        }
    }
    let mut out = [0u64; DEGREE];
    for t in 0..DEGREE {
        out[t] = field::reduce64(hi[t] * 99 + lo[t]);
    }
    Ext(out)
}

/// The powers of $\alpha$ cut into 16-bit halves for [`dot_halves`]: coordinate $t$ of
/// $\alpha^k$ has its low half at $t$ and its high half at $4 + t$ of entry $k$.
fn halves(alpha: &[E]) -> Vec<[u32; 2 * DEGREE]> {
    let mut out = vec![[0u32; 2 * DEGREE]; alpha.len()];
    for (h, a) in out.iter_mut().zip(alpha) {
        for t in 0..DEGREE {
            h[t] = (a.0[t] & 0xffff) as u32;
            h[DEGREE + t] = (a.0[t] >> 16) as u32;
        }
    }
    out
}

/// [`dot`] by kafes-simd's widening dot products on the halves of the powers ([`halves`]), with
/// the kernels `kernels`: a product of a residue, below $2^{32}$, and a half, below $2^{16}$, is
/// below $2^{48}$, and a sum of at most $2^{11}$ of them below $2^{59}$, so the sums of the low and
/// of the high halves are exact, and coordinate $t$ is the high sum times $2^{16}$ plus the low
/// sum, modulo $q$. The same values as [`dot`] for residues below $q$. With NEON this runs as
/// widening multiply-accumulates, where the compiler keeps [`dot`] scalar.
#[inline(always)]
fn dot_halves(kernels: Kernels, p: &[u64], halves: &[[u32; 2 * DEGREE]]) -> E {
    debug_assert!(p.len() <= 1 << 11, "a ring element of degree at most 2^11");
    let sums = kafes_simd::dot_u32x8_with(kernels, p, halves);
    let mut out = [0u64; DEGREE];
    for t in 0..DEGREE {
        out[t] = field::reduce64((field::reduce64(sums[DEGREE + t]) << 16) + sums[t]);
    }
    Ext(out)
}

/// The powers of $\alpha$ as a kernel of the evaluation at $\alpha$ takes them: their halves for
/// [`dot_halves`] where the processor runs kafes-simd's NEON dot products (`Kernels::dot_neon`),
/// else themselves for [`dot`].
enum Powers<'a> {
    Whole(&'a [E]),
    Halves(Kernels, Vec<[u32; 2 * DEGREE]>),
}

impl<'a> Powers<'a> {
    /// The powers for the kernels `kernels`.
    fn new(kernels: Kernels, alpha: &'a [E]) -> Self {
        if kernels.dot_neon {
            Powers::Halves(kernels, halves(alpha))
        } else {
            Powers::Whole(alpha)
        }
    }

    /// $\sum_k p_k \alpha^k$ for residues below $q$.
    #[inline(always)]
    fn at(&self, p: &[u64]) -> E {
        match self {
            Powers::Whole(alpha) => dot(p, alpha),
            Powers::Halves(kernels, halves) => dot_halves(*kernels, p, halves),
        }
    }
}

/// The entries of a row of a matrix at $\alpha$ ([`Powers::at`]), on a range of its columns, in
/// `kafes_simd::vectorize`.
struct RowAt<'a> {
    powers: &'a Powers<'a>,
    view: &'a View<'a>,
    row: usize,
    first: usize,
    out: &'a mut [E],
}

impl kafes_simd::Vectorize for RowAt<'_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        for (j, out) in self.out.iter_mut().enumerate() {
            *out = self.powers.at(self.view.entry(self.row, self.first + j));
        }
    }
}

/// $\sum_k c_k \alpha^k$ for signed $c_k$ (a sparse challenge).
fn at_signed(field: &Fqk<DEGREE>, alpha: &[E], c: &[i64]) -> E {
    let zq = field.zq();
    c.iter().zip(alpha).fold(field.zero(), |acc, (x, a)| {
        if *x == 0 {
            acc
        } else {
            field.add(&acc, &field.scale(a, zq.from_i64(*x)))
        }
    })
}

/// The values at $\alpha$ of the entries of a matrix (canonical residues, as the setup has them).
///
/// The kernel runs with AVX2 at most: with AVX-512 a verification took 3% longer at
/// $2^{20}$ evaluations on a Sapphire Rapids and on a Genoa, and with AVX2 as long as with
/// AVX2 everywhere (`docs/performance.md`).
pub(crate) fn matrix_at(_field: &Fqk<DEGREE>, alpha: &[E], m: &View<'_>) -> Vec<Vec<E>> {
    let mut kernels = kafes_simd::kernels();
    kernels.vectorize_avx512 = false;
    let powers = Powers::new(kernels, alpha);
    (0..m.rows())
        .map(|row| {
            let mut out = vec![Ext([0u64; DEGREE]); m.cols()];
            out.par_chunks_mut(64).enumerate().for_each(|(c, out)| {
                let view = m;
                kafes_simd::vectorize_with(
                    kernels,
                    RowAt {
                        powers: &powers,
                        view,
                        row,
                        first: 64 * c,
                        out,
                    },
                );
            });
            out
        })
        .collect()
}

/// The entries at $\alpha$ of several views of the setup's stream ([`matrix_at`] of each), with
/// the work of the longest: the views are prefixes of one stream, row by row (Eq. (35)), so entry
/// $(i, j)$ of a view of degree $d$ is the chunk $i m + j$ of the stream cut into runs of $d$, and
/// a chunk of degree $2d$ at $\alpha$ is the chunk $2c$ of degree $d$ plus $\alpha^d$ times the
/// chunk $2c + 1$. The chunks of the least degree are evaluated once over the longest view, those
/// of each larger degree derived from them, exactly, so each view gets the values of
/// [`matrix_at`]. Views that are not prefixes of the longest one's stream take [`matrix_at`].
/// `alpha` holds the powers of $\alpha$ up to the largest degree.
pub(crate) fn matrices_at(
    field: &Fqk<DEGREE>,
    alpha: &[E],
    views: &[&View<'_>],
) -> Vec<Vec<Vec<E>>> {
    let longest = views
        .iter()
        .map(|v| v.coefficients())
        .max_by_key(|c| c.len());
    let shared = |v: &View<'_>| {
        longest.is_some_and(|l| {
            let c = v.coefficients();
            c.is_empty() || (c.len() <= l.len() && core::ptr::eq(c.as_ptr(), l.as_ptr()))
        })
    };
    let (Some(stream), Some(low), Some(high)) = (
        longest,
        views.iter().map(|v| v.d()).min(),
        views.iter().map(|v| v.d()).max(),
    ) else {
        return Vec::new();
    };
    if !views.iter().all(|v| shared(v)) || alpha.len() <= high / 2 {
        return views.iter().map(|v| matrix_at(field, alpha, v)).collect();
    }
    // The chunks of degree `d` that the views of degree `d` or more need.
    let reach = |d: usize| {
        views
            .iter()
            .filter(|v| v.d() >= d)
            .map(|v| v.coefficients().len() / d)
            .max()
            .unwrap_or(0)
    };
    let mut kernels = kafes_simd::kernels();
    kernels.vectorize_avx512 = false;
    let powers = Powers::new(kernels, alpha);
    let mut base = vec![Ext([0u64; DEGREE]); reach(low)];
    base.par_chunks_mut(64).enumerate().for_each(|(c, out)| {
        kafes_simd::vectorize_with(
            kernels,
            ChunksAt {
                powers: &powers,
                stream,
                d: low,
                first: 64 * c,
                out,
            },
        );
    });
    let mut chunks = vec![(low, base)];
    let mut d = low;
    while d < high {
        let previous = &chunks[chunks.len() - 1].1;
        let shift = &alpha[d];
        let next: Vec<E> = (0..reach(2 * d))
            .into_par_iter()
            .map(|c| field::add(&previous[2 * c], &field::mul(shift, &previous[2 * c + 1])))
            .collect();
        d *= 2;
        chunks.push((d, next));
    }
    views
        .iter()
        .map(|v| {
            let values = &chunks
                .iter()
                .find(|(d, _)| *d == v.d())
                .expect(
                    "every degree of the views is a power of two between the least and the largest",
                )
                .1;
            (0..v.rows())
                .map(|i| values[i * v.cols()..(i + 1) * v.cols()].to_vec())
                .collect()
        })
        .collect()
}

/// The chunks of `d` residues of a stream at $\alpha$ ([`Powers::at`]) from chunk `first` on, in
/// `kafes_simd::vectorize`.
struct ChunksAt<'a> {
    powers: &'a Powers<'a>,
    stream: &'a [u64],
    d: usize,
    first: usize,
    out: &'a mut [E],
}

impl kafes_simd::Vectorize for ChunksAt<'_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        for (j, out) in self.out.iter_mut().enumerate() {
            let at = (self.first + j) * self.d;
            *out = self.powers.at(&self.stream[at..at + self.d]);
        }
    }
}

/// $\sum_r w_r x_{r,j}$ for every column $j$ of the rows $x_r$.
fn combine_rows(weights: &[E], rows: &[Vec<E>], width: usize) -> Vec<E> {
    (0..width)
        .into_par_iter()
        .map(|j| {
            weights
                .iter()
                .zip(rows)
                .fold(Ext([0u64; DEGREE]), |acc, (w, row)| {
                    field::add(&acc, &field::mul(w, &row[j]))
                })
        })
        .collect()
}

/// The residues of $b^0, \dots, b^{n-1}$ as elements of $E$.
fn base_powers(field: &Fqk<DEGREE>, b: u64, n: usize) -> Vec<E> {
    powers(field, &field.from_base(b), n)
}

impl Public<'_> {
    /// Checks the lengths of everything that [`Public::weights`] reads by index: the payloads
    /// (whose rows give the targets of the outer and opening rows, so that a longer payload would
    /// add to other rows' targets and a shorter one would leave targets at zero), the challenges,
    /// the weights of the point and the matrices.
    ///
    /// # Errors
    /// [`Error::Shape`] naming the first input of another length.
    fn check(&self, tau1: &[E]) -> Result<()> {
        let f = self.fold;
        let g = &f.input;
        let o = f.outer();
        let shape = |what: &str, len: usize, want: usize| {
            if len == want {
                Ok(())
            } else {
                Err(Error::Shape(format!(
                    "the relation's weights: {what} of {len} where the fold has {want}"
                )))
            }
        };
        shape(
            "a commitment payload",
            self.commitment.len(),
            o.payload_len(),
        )?;
        shape(
            "an opening payload",
            self.opening.len(),
            f.opening_payload_len(),
        )?;
        match (f.chains(), self.chains) {
            (None, None) => {}
            (Some(chains), Some(maps)) => {
                for (chain, maps) in chains.iter().zip(&maps) {
                    for (stage, m) in chain.stages.iter().zip(maps) {
                        shape("the rows of a chain's map", m.rows(), stage.rank)?;
                        shape("a row of a chain's map", m.cols(), stage.width)?;
                    }
                }
            }
            _ => {
                return Err(Error::Shape(
                    "the relation's weights: chain maps that do not match the level's compression"
                        .into(),
                ));
            }
        }
        shape("challenges", self.challenges.len(), g.blocks)?;
        let challenge_degree = g.subring().unwrap_or(g.d_a);
        for c in self.challenges {
            shape("a challenge", c.len(), challenge_degree)?;
        }
        match (self.point, g.subring()) {
            (Point::Packing(w), Some(d_car)) => {
                shape("low-coefficient weights", w.pack.len(), g.d_a / d_car)?;
                shape("carrier weights", w.tail.len(), d_car)?;
                shape("position weights", w.positions.len(), g.block)?;
                shape("block weights", w.blocks.len(), g.blocks)?;
            }
            (Point::Trace { weights, sub, .. }, None) => {
                shape("position weights", weights.positions.len(), g.block)?;
                shape("block weights", weights.blocks.len(), g.blocks)?;
                shape("trace weights", weights.trace.len(), g.d_a)?;
                shape("the subfield's degree", sub.ring().degree(), g.d_a)?;
            }
            _ => {
                return Err(Error::Shape(
                    "the relation's weights: a point of another opening method than the fold's"
                        .into(),
                ));
            }
        }
        shape("row weights", tau1.len(), f.layout.row_variables)?;
        for (name, m, rows, cols) in [
            ("A", self.a, g.n_a, g.width),
            ("B", self.b, o.n_b, o.width),
            ("D", self.d, f.n_d, f.d_width),
        ] {
            shape(&format!("the rows of {name}"), m.rows(), rows)?;
            if m.rows() > 0 {
                shape(&format!("a row of {name}"), m.cols(), cols)?;
            }
        }
        Ok(())
    }

    /// The parts of the weights that the opening method fixes, at the powers `apow` of $\alpha$
    /// (module documentation).
    fn factors(&self, field: &Fqk<DEGREE>, apow: &[E]) -> Factors {
        let g = &self.fold.input;
        let d_a = g.d_a;
        let fold_challenges: Vec<E> = self
            .challenges
            .iter()
            .map(|c| at_signed(field, apow, c))
            .collect();
        match self.point {
            Point::Trace {
                weights,
                sub,
                theta,
            } => Factors {
                inner_challenges: fold_challenges.clone(),
                fold_challenges,
                positions: weights
                    .positions
                    .iter()
                    .map(|p| at_residues(field, apow, &sub.embed(p).0))
                    .collect(),
                coefficients: apow[..d_a].to_vec(),
                fold_partial: apow[..d_a].to_vec(),
                scalar_partial: weights.trace.clone(),
                scalar_blocks: weights
                    .blocks
                    .iter()
                    .map(|chi| field.mul(&theta, chi))
                    .collect(),
            },
            Point::Packing(w) => {
                let d_car = w.tail.len();
                let stride = d_a / d_car;
                let beta = basis(field);
                // c_i(alpha^s), the value of iota(c_i) at alpha (Eq. (114)).
                let inner_challenges = self
                    .challenges
                    .iter()
                    .map(|c| at_signed(field, apow, &packing::embed(c, d_a)))
                    .collect();
                Factors {
                    fold_challenges,
                    inner_challenges,
                    positions: w.positions.clone(),
                    coefficients: (0..d_a)
                        .map(|kappa| field.mul(&w.pack[kappa % stride], &apow[kappa / stride]))
                        .collect(),
                    fold_partial: (0..DEGREE * d_car)
                        .map(|nu| field.mul(&beta[nu / d_car], &apow[nu % d_car]))
                        .collect(),
                    scalar_partial: (0..DEGREE * d_car)
                        .map(|nu| field.mul(&beta[nu / d_car], &w.tail[nu % d_car]))
                        .collect(),
                    scalar_blocks: w.blocks.clone(),
                }
            }
        }
    }

    /// The batched row $m$ ($2^{\mu'}$ entries) and its target $V$ at $\alpha$ and $\tau_1$
    /// (module documentation). Every weight is placed at the witness address of its entry
    /// (`crate::schedule::Layout`).
    ///
    /// # Errors
    /// [`Error::Shape`] if a payload, the challenges, the weights of the point, $\tau_1$ or a
    /// matrix has another length than the fold's, or the point is of another opening method
    /// ([`Public::check`]).
    pub(crate) fn weights(
        &self,
        field: &Fqk<DEGREE>,
        alpha: &E,
        tau1: &[E],
    ) -> Result<(Vec<E>, E)> {
        let batched = self.batched(field, alpha, tau1)?;
        let m = self.table(field, &batched);
        Ok((m, batched.target))
    }

    /// The parts of the batched row at $\alpha$ and $\tau_1$ that its table and its structured
    /// evaluation share, with its target $V$ ([`Batched`]).
    ///
    /// # Errors
    /// As [`Public::weights`].
    pub(crate) fn batched(&self, field: &Fqk<DEGREE>, alpha: &E, tau1: &[E]) -> Result<Batched> {
        self.check(tau1)?;
        let f = self.fold;
        let g = &f.input;
        let o = f.outer();
        let lay = &f.layout;
        let (d_a, d_b, d_d) = (g.d_a, o.d_b, f.d_d);
        let omega = mle::eq_table(field, tau1);
        let row = |r: Row| omega[f.row_index(r)];
        let scalar_row = lay.rows.len();
        let top = lay.rows.iter().map(|r| r.degree).max().unwrap_or(d_a);
        let apow = powers(field, alpha, top.max(d_a) + 1);
        let factors = self.factors(field, &apow);
        // Every matrix of the fold at alpha, from the shared prefixes of the setup's stream.
        let mut views = vec![&self.a, &self.d, &self.b];
        if let Some(maps) = &self.chains {
            views.extend(maps.iter().flatten());
        }
        let mut at = matrices_at(field, &apow, &views).into_iter();
        let mut next = || at.next().expect("one value per view");
        let (a_at, d_at, outer) = (next(), next(), next());
        let maps = self.chains.map(|_| [[next(), next()], [next(), next()]]);
        let inner: Vec<E> = (0..g.n_a).map(|a| row(Row::Inner(a))).collect();
        let columns = combine_rows(&inner, &a_at, g.width);
        let opening: Vec<E> = (0..f.n_d).map(|r| row(Row::Opening(r))).collect();
        let openings = combine_rows(&opening, &d_at, f.d_width);

        // The targets: the scalar row's, and the payloads, as the outer and opening rows' targets
        // or, at a compressed level, as the targets of the chains' last rows.
        let mut target = field.mul(&omega[scalar_row], &self.target);
        match (f.chains(), &maps) {
            (Some(chains), Some(maps)) => {
                let payloads = [self.commitment, self.opening];
                for (path, ((chain, maps), payload)) in Path::ALL
                    .into_iter()
                    .zip(chains.iter().zip(maps).zip(payloads))
                {
                    let stage = &chain.stages[1];
                    let d_j = stage.degree;
                    for r in 0..maps[1].len() {
                        let w = row(Row::Chain(path, 1, r));
                        let y = at_residues(field, &apow, &payload[r * d_j..(r + 1) * d_j]);
                        target = field.add(&target, &field.mul(&w, &y));
                    }
                }
            }
            _ => {
                for s in 0..o.slices {
                    for r in 0..o.n_b {
                        let at = o.image_element(s, r) * d_b;
                        let y = at_residues(field, &apow, &self.commitment[at..at + d_b]);
                        target = field.add(&target, &field.mul(&row(Row::Outer(s, r)), &y));
                    }
                }
                for (r, w) in opening.iter().enumerate() {
                    let y = at_residues(field, &apow, &self.opening[r * d_d..(r + 1) * d_d]);
                    target = field.add(&target, &field.mul(w, &y));
                }
            }
        }
        Ok(Batched {
            fold_weight: row(Row::Fold),
            b_com: base_powers(field, g.base.unwrap_or(1), g.delta_com),
            b_z: base_powers(field, f.b_fold, f.delta_fold),
            b_1: base_powers(field, o.b_open, o.delta_open),
            b_q: base_powers(field, f.b_quot, f.delta_quot),
            omega,
            apow,
            factors,
            inner,
            columns,
            openings,
            outer,
            maps,
            target,
        })
    }

    /// The batched row $m$ from its parts ([`Public::weights`]), $2^{\mu'}$ entries.
    pub(crate) fn table(&self, field: &Fqk<DEGREE>, b: &Batched) -> Vec<E> {
        let f = self.fold;
        let g = &f.input;
        let o = f.outer();
        let lay = &f.layout;
        let (d_a, d_b, d_d) = (g.d_a, o.d_b, f.d_d);
        let row = |r: Row| b.omega[f.row_index(r)];
        let scalar_row = lay.rows.len();
        let (apow, factors) = (&b.apow, &b.factors);
        let mut m = vec![field.zero(); 1 << lay.variables];

        // z-hat: digit v of column j = (x, u) of the response, by position x. The inner rows read
        // coefficient kappa with alpha^kappa, the fold row with its own factor (module
        // documentation).
        let per_position = g.delta_com * f.delta_fold * d_a;
        m[f.z_at(0, 0)..f.z_at(g.width, 0)]
            .par_chunks_mut(per_position)
            .enumerate()
            .for_each(|(x, out)| {
                let first = f.z_at(g.column(x, 0), 0);
                let fold = field::mul(&b.fold_weight, &factors.positions[x]);
                for (u, bu) in b.b_com.iter().enumerate() {
                    let j = g.column(x, u);
                    let col = b.columns[j];
                    let fold_u = field::mul(&fold, bu);
                    for (v, bv) in b.b_z.iter().enumerate() {
                        let at = f.z_at(j, v) - first;
                        let (cv, fv) = (field::mul(&col, bv), field::mul(&fold_u, bv));
                        // cv alpha^k - fv coefficients[k].
                        let terms = [
                            (cv, &apow[..d_a]),
                            (field.neg(&fv), &factors.coefficients[..d_a]),
                        ];
                        let out = &mut out[at..at + d_a];
                        kafes_simd::vectorize(Combination { terms: &terms, out });
                    }
                }
            });

        // e-hat: digit l of native block y of partial i, by partial.
        let scalar = b.omega[scalar_row];
        let per_partial = f.natives() * o.delta_open * d_d;
        m[f.e_at(0, 0, 0)..f.e_at(g.blocks, 0, 0)]
            .par_chunks_mut(per_partial)
            .enumerate()
            .for_each(|(i, out)| {
                let first = f.e_at(i, 0, 0);
                let fold = field::mul(&b.fold_weight, &factors.fold_challenges[i]);
                let chi = field::mul(&scalar, &factors.scalar_blocks[i]);
                for y in 0..f.natives() {
                    for (l, bl) in b.b_1.iter().enumerate() {
                        let at = f.e_at(i, y, l) - first;
                        let column = f.partial_element(i, y, l);
                        let fold_l = field::mul(&fold, bl);
                        let chi_l = field::mul(&chi, bl);
                        // Coordinate nu = y d_D + k of the partial: native block y, coefficient k.
                        let native = y * d_d..(y + 1) * d_d;
                        let terms = [
                            (fold_l, &factors.fold_partial[native.clone()]),
                            (b.openings[column], &apow[..d_d]),
                            (chi_l, &factors.scalar_partial[native]),
                        ];
                        let out = &mut out[at..at + d_d];
                        kafes_simd::vectorize(Combination { terms: &terms, out });
                    }
                }
            });

        // t-hat: digit u of native block y of row a of the image of block i, by block.
        m[f.t_at(0, 0, 0, 0)..f.t_at(g.blocks, 0, 0, 0)]
            .par_chunks_mut(o.per_block * d_b)
            .enumerate()
            .for_each(|(i, out)| {
                let first = f.t_at(i, 0, 0, 0);
                let s = o.slice(i);
                for (a, w_inner) in b.inner.iter().enumerate() {
                    let inner_i = field.neg(&field::mul(w_inner, &factors.inner_challenges[i]));
                    for y in 0..o.natives {
                        for (u, bu) in b.b_1.iter().enumerate() {
                            let at = f.t_at(i, a, y, u) - first;
                            let column = o.column(i, a, y, u);
                            let mut b_sum = field.zero();
                            for (r, b_row) in b.outer.iter().enumerate() {
                                let w = row(Row::Outer(s, r));
                                b_sum = field::add(&b_sum, &field::mul(&w, &b_row[column]));
                            }
                            // Coefficient y d_B + k of the image row: native block y, so the
                            // weight is (inner_u alpha^(y d_B) + b_sum) alpha^k.
                            let inner_u = field::mul(&inner_i, bu);
                            let c = field::add(&field::mul(&inner_u, &apow[y * d_b]), &b_sum);
                            let terms = [(c, &apow[..d_b])];
                            let out = &mut out[at..at + d_b];
                            kafes_simd::vectorize(Combination { terms: &terms, out });
                        }
                    }
                }
            });

        // The quotient digits of every ring row, plane t with the factor beta_t (Eq. (113)).
        let beta = basis(field);
        for (r, ring_row) in lay.rows.iter().enumerate() {
            let d_r = ring_row.degree;
            let lift = field.add(&apow[d_r], &field.one());
            let w = field.neg(&field.mul(&b.omega[r], &lift));
            for (u, bq) in b.b_q.iter().enumerate() {
                let wu = field.mul(&w, bq);
                for (t, beta_t) in beta.iter().enumerate().take(ring_row.planes) {
                    let at = f.quotient_at(r, u) + t * d_r;
                    let wt = field.mul(&wu, beta_t);
                    for (slot, power) in m[at..at + d_r].iter_mut().zip(apow) {
                        *slot = field::mul(&wt, power);
                    }
                }
            }
        }
        if let (Some(chains), Some(maps)) = (f.chains(), &b.maps) {
            self.chain_table(field, b, &mut m, chains, maps);
        }
        m
    }

    /// The weights of the chains of a compressed fold (module documentation, row 5), added to
    /// `m`: the recomposition of the first digits in the outer and opening rows, the maps of both
    /// stages at $\alpha$ (`maps`), and the recomposition of the second digits in the first
    /// stage's rows.
    fn chain_table(
        &self,
        field: &Fqk<DEGREE>,
        b: &Batched,
        m: &mut [E],
        chains: [&compress::Chain; 2],
        maps: &[[Vec<Vec<E>>; 2]; 2],
    ) {
        let f = self.fold;
        let apow = &b.apow;
        let row = |r: Row| b.omega[f.row_index(r)];
        let two = base_powers(field, 2, compress::BITS);
        let add = |m: &mut [E], at: usize, w: &E| m[at] = field.add(&m[at], w);
        for ((path, chain), rows) in Path::ALL
            .into_iter()
            .zip(chains)
            .zip(&self.chain_targets(b))
        {
            let first = &chain.stages[0];
            for (element, d, w) in rows {
                let w = field.neg(w);
                for (k, power) in apow[..*d].iter().enumerate() {
                    let wk = field.mul(&w, power);
                    for (u, two_u) in two.iter().enumerate() {
                        let at = f.chain_at(path, 0, first.digit(element * d + k, u));
                        add(m, at, &field.mul(&wk, two_u));
                    }
                }
            }
        }
        for ((path, chain), maps) in Path::ALL.into_iter().zip(chains).zip(maps) {
            for (j, (stage, map)) in chain.stages.iter().zip(maps).enumerate() {
                let d_j = stage.degree;
                for (r, map_row) in map.iter().enumerate() {
                    let w = row(Row::Chain(path, j, r));
                    // K_j xi_j: coefficient k of the digits' ring element c.
                    for (c, entry) in map_row.iter().enumerate() {
                        let wc = field.mul(&w, entry);
                        for (k, power) in apow[..d_j].iter().enumerate() {
                            add(m, f.chain_at(path, j, c * d_j + k), &field.mul(&wc, power));
                        }
                    }
                    if j == 0 {
                        // - G xi_2: coefficient r d_1 + k of the first image.
                        let next = &chain.stages[1];
                        let w = field.neg(&w);
                        for (k, power) in apow[..d_j].iter().enumerate() {
                            let wk = field.mul(&w, power);
                            for (u, two_u) in two.iter().enumerate() {
                                let at = f.chain_at(path, 1, next.digit(r * d_j + k, u));
                                add(m, at, &field.mul(&wk, two_u));
                            }
                        }
                    }
                }
            }
        }
    }

    /// The rows whose targets the first digits of each path's chain recompose: (element of the
    /// image, its degree, the row's weight), the outer path first.
    pub(crate) fn chain_targets(&self, b: &Batched) -> [Vec<(usize, usize, E)>; 2] {
        let f = self.fold;
        let o = f.outer();
        let row = |r: Row| b.omega[f.row_index(r)];
        let mut targets: [Vec<(usize, usize, E)>; 2] = [Vec::new(), Vec::new()];
        for s in 0..o.slices {
            for r in 0..o.n_b {
                targets[0].push((o.image_element(s, r), o.d_b, row(Row::Outer(s, r))));
            }
        }
        for r in 0..f.n_d {
            targets[1].push((r, f.d_d, row(Row::Opening(r))));
        }
        targets
    }
}

/// The prover's elements of one fold, recomposed or as digits: the response, the partial
/// evaluations and their digits, the inner images and their digits.
pub(crate) struct Private<'a> {
    /// $\mathbf z$, $m_A$ elements of $d_A$ signed coefficients.
    pub(crate) response: &'a [i64],
    /// The coordinates of the partial evaluations $e_i$, $d_{op}$ residues each: the coefficients
    /// of $e_i \in \mathcal R_{q,d_A}$ under the trace, $e_{i,t,j}$ at $t d_{car} + j$ under
    /// packing.
    pub(crate) partials: &'a [Vec<u64>],
    /// $\hat{\mathbf e}$ in the witness order.
    pub(crate) partial_digits: &'a [i64],
    /// $\mathbf t_i$.
    pub(crate) images: &'a [Vec<Poly>],
    /// $\hat{\mathbf t}$ in the witness order.
    pub(crate) image_digits: &'a [i64],
    /// At a compressed level, the chains of both paths (`crate::schedule::Path::ALL`).
    pub(crate) chains: Option<[&'a ChainWitness; 2]>,
}

/// The unreduced $\sum_t a_t b_t$ in $\mathbb Z_q\[X\]$ for factors of degree below $d$, by exact
/// products in `ring2`, of degree $2d$.
fn unreduced(ring2: &Ring, a: &[Poly], b: &[Poly]) -> Result<Poly> {
    Ok(ring2.inner_padded(a, b)?)
}

/// [`unreduced`] of every row of `m` with `v`, each factor padded to degree $2d$ with zeros, so that
/// `Ring::mat_vec` transforms each entry of `v` once for all the rows: the same products.
fn unreduced_rows(ring2: &Ring, m: &View<'_>, v: &[Poly]) -> Result<Vec<Poly>> {
    let n = ring2.degree();
    let pad = |p: &[u64]| {
        let mut c = p.to_vec();
        c.resize(n, 0);
        Poly(c)
    };
    let v: Vec<Poly> = v.par_iter().map(|p| pad(&p.0)).collect();
    let m: Vec<Vec<Poly>> = (0..m.rows())
        .map(|i| {
            (0..m.cols())
                .into_par_iter()
                .map(|j| pad(m.entry(i, j)))
                .collect()
        })
        .collect();
    Ok(ring2.mat_vec(&m, &v)?)
}

/// The quotients $Q_r$ of every ring row (module documentation), $p_r d_r$ residues each, plane
/// $t$ from $t d_r$ on, in the order of the rows.
///
/// # Errors
/// [`Error::Shape`] for a point of another opening method than the fold's, arithmetic errors
/// (none for inputs of the fold's shapes).
pub(crate) fn quotients(
    ctx: &Ctx,
    public: &Public<'_>,
    private: &Private<'_>,
) -> Result<Vec<Vec<u64>>> {
    let f = public.fold;
    let g = &f.input;
    let o = f.outer();
    let (d_a, d_b, d_d) = (g.d_a, o.d_b, f.d_d);
    let ring = ctx.ring(d_a)?;
    let ring2 = ctx.ring(2 * d_a)?;
    let high = |p: Poly, d: usize| p.0[d..2 * d].to_vec();
    let z = commit::polys(ring, private.response)?;
    // The challenges as they act on R_{q,d_A}: iota(c_i) under packing.
    let ambient: Vec<Poly> = f
        .ambient(public.challenges)
        .iter()
        .map(|c| Ok(ring.from_i64(c)?))
        .collect::<Result<_>>()?;
    let mut out = Vec::with_capacity(f.layout.rows.len());

    // The fold row.
    match (public.point, g.subring()) {
        (Point::Trace { weights, sub, .. }, None) => {
            // sum_i c_i e_i - sum_x a_x (G z)_x in R_{q,d_A}.
            let zq = ctx.zq();
            let b_com: Vec<u64> = (0..g.delta_com)
                .map(|u| zq.pow(g.base.unwrap_or(1), u as u64))
                .collect();
            let gz = (0..g.block)
                .map(|x| {
                    b_com
                        .iter()
                        .enumerate()
                        .try_fold(ring.zero(), |acc, (u, b)| {
                            ring.add(&acc, &ring.scalar_mul(*b, &z[g.column(x, u)])?)
                        })
                })
                .collect::<kafes_math::Result<Vec<_>>>()?;
            // a_x embedded in the subfield has seven nonzero coefficients (`crate::trace`): its
            // products with G z, of degree below d_A, do not wrap in the ring of degree 2 d_A.
            let positions = trace::embedded(sub, ring2, &weights.positions)?;
            let mut right = ring2.zero();
            for (a, gz) in positions.iter().zip(&gz) {
                let mut padded = gz.0.clone();
                padded.resize(2 * d_a, 0);
                ring2.add_sparse_product(&mut right, a, &Poly(padded))?;
            }
            let partials: Vec<Poly> = private.partials.iter().map(|e| Poly(e.clone())).collect();
            let left = unreduced(ring2, &ambient, &partials)?;
            out.push(high(ring2.sub(&left, &right)?, d_a));
        }
        (Point::Packing(_), Some(d_car)) => {
            // Plane t of sum_i c_i e_i - L(G z), whose quotient is the upper half of sum_i c_i
            // e_{i,t}, as L(G z) has degree below d_car (module documentation).
            let ring_c = ctx.ring(d_car)?;
            let ring_c2 = ctx.ring(2 * d_car)?;
            let challenges: Vec<Poly> = public
                .challenges
                .iter()
                .map(|c| Ok(ring_c.from_i64(c)?))
                .collect::<Result<_>>()?;
            let mut quotient = Vec::with_capacity(DEGREE * d_car);
            for t in 0..DEGREE {
                let plane: Vec<Poly> = private
                    .partials
                    .iter()
                    .map(|e| Poly(e[t * d_car..(t + 1) * d_car].to_vec()))
                    .collect();
                quotient.extend(high(unreduced(ring_c2, &challenges, &plane)?, d_car));
            }
            out.push(quotient);
        }
        _ => {
            return Err(Error::Shape(
                "the quotients: a point of another opening method than the fold's".into(),
            ));
        }
    }

    // The inner rows: sum_j A[a][j] z_j - sum_i c^A_i t_{i,a}.
    let lefts = unreduced_rows(ring2, &public.a, &z)?;
    for (a, left) in lefts.into_iter().enumerate() {
        let images: Vec<Poly> = private.images.iter().map(|t| t[a].clone()).collect();
        let right = unreduced(ring2, &ambient, &images)?;
        out.push(high(ring2.sub(&left, &right)?, d_a));
    }

    // The outer rows: B x_{B,s}, x_{B,s} the digit elements of slice s.
    let ring_b = ctx.ring(d_b)?;
    let ring_b2 = ctx.ring(2 * d_b)?;
    for s in 0..o.slices {
        let start = o.slice_start(s) * d_b;
        let x = commit::polys(ring_b, &private.image_digits[start..start + o.width * d_b])?;
        for row in unreduced_rows(ring_b2, &public.b, &x)? {
            out.push(high(row, d_b));
        }
    }

    // The opening rows: D e-hat.
    let ring_d = ctx.ring(d_d)?;
    let ring_d2 = ctx.ring(2 * d_d)?;
    let e = commit::polys(ring_d, private.partial_digits)?;
    for row in unreduced_rows(ring_d2, &public.d, &e)? {
        out.push(high(row, d_d));
    }

    // The chains: K_j xi_j, by stage, the outer path first.
    match (f.chains(), public.chains, private.chains) {
        (None, None, None) => {}
        (Some(chains), Some(maps), Some(witnesses)) => {
            for j in 0..2 {
                for ((chain, maps), witness) in chains.iter().zip(maps).zip(witnesses) {
                    let d_j = chain.stages[j].degree;
                    let ring_j = ctx.ring(d_j)?;
                    let ring_j2 = ctx.ring(2 * d_j)?;
                    let xi = commit::polys(ring_j, &witness.digits[j])?;
                    for row in unreduced_rows(ring_j2, &maps[j], &xi)? {
                        out.push(high(row, d_j));
                    }
                }
            }
        }
        _ => {
            return Err(Error::Shape(
                "the quotients: chains that do not match the level's compression".into(),
            ));
        }
    }
    Ok(out)
}

/// The digits of the quotients, one vector per ring row in the order of the rows: digit $u$ of
/// residue $v$ of the quotient of row $r$ at $u p_r d_r + v$, so that digit $u$ of coefficient
/// $k$ of plane $t$ is at $(u p_r + t) d_r + k$ (Eq. (348),
/// `crate::schedule::FoldGeometry::quotient_at`).
///
/// # Errors
/// Arithmetic errors (none for the fold's bases).
pub(crate) fn quotient_digits(
    ctx: &Ctx,
    fold: &FoldGeometry,
    quotients: &[Vec<u64>],
) -> Result<Vec<Vec<i64>>> {
    quotients
        .iter()
        .map(|q| {
            let mut digits = vec![0i64; fold.delta_quot * q.len()];
            let mut scratch = vec![0i64; q.len()];
            g_inv_rows(
                ctx.zq(),
                fold.b_quot,
                fold.delta_quot,
                q,
                &mut digits,
                &mut scratch,
            )?;
            Ok(digits)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::P32;
    use crate::setup::Setup;

    /// [`matrices_at`] gives every view the values of [`matrix_at`]: views of degrees 8 to 128 of
    /// one stream, of several shapes, at a random point, the shortest views of the least degree,
    /// a degree that no view has between two that some have, and an empty view.
    #[test]
    fn shared_chunks_give_the_matrices_at_alpha() {
        let field = field::p32().unwrap();
        let setup = Setup::new(&[7u8; 32], P32, 1 << 14).unwrap();
        let rings: Vec<Ring> = [8usize, 16, 64, 128]
            .iter()
            .map(|d| Ring::new(P32, *d).unwrap())
            .collect();
        let alpha = crate::testing::points(3, 1)[0];
        let apow = powers(&field, &alpha, 129);
        let shapes = [
            (0usize, 2usize, 3usize),
            (1, 4, 5),
            (2, 3, 7),
            (3, 2, 33),
            (0, 1, 1),
        ];
        let mut views: Vec<View<'_>> = shapes
            .iter()
            .map(|(r, rows, cols)| setup.view(&rings[*r], *rows, *cols).unwrap())
            .collect();
        views.push(setup.view(&rings[1], 0, 9).unwrap());
        let refs: Vec<&View<'_>> = views.iter().collect();
        let got = matrices_at(&field, &apow, &refs);
        for (view, values) in views.iter().zip(&got) {
            assert_eq!(
                values,
                &matrix_at(&field, &apow, view),
                "{} x {}",
                view.rows(),
                view.cols()
            );
        }
    }

    /// The evaluation at $\alpha$ on the halves of the powers ([`dot_halves`]) is [`dot`], with
    /// kafes-simd's NEON dot products and without them: residues and powers at random and at
    /// $q - 1$, for sums of 1 to $2^{11}$ terms.
    #[test]
    fn the_dot_products_on_halves_are_the_dot_products() {
        let field = field::p32().unwrap();
        let mut neon = Kernels::PORTABLE;
        neon.dot_neon = true;
        for (trial, len) in [1usize, 2, 7, 64, 2047, 2048].into_iter().enumerate() {
            let alpha = crate::testing::points(10 + trial as u8, 1)[0];
            let mut apow = powers(&field, &alpha, len);
            let mut p = crate::testing::residues(20 + trial as u8, len);
            if trial % 2 == 0 {
                apow.iter_mut().for_each(|a| *a = Ext([P32 - 1; DEGREE]));
                p.iter_mut().for_each(|c| *c = P32 - 1);
            }
            let want = dot(&p, &apow);
            let halves = halves(&apow);
            for kernels in [Kernels::PORTABLE, neon, kafes_simd::kernels()] {
                assert_eq!(dot_halves(kernels, &p, &halves), want, "{len} terms");
            }
        }
    }

    /// Timings of the evaluations at $\alpha$ of a stream of $2^{21}$ residues in chunks of 2048:
    /// [`dot`], and [`dot_halves`] with and without NEON. Run with `--ignored --nocapture`.
    #[test]
    #[ignore = "timings: run with --ignored --nocapture"]
    fn timings_of_the_dot_products() {
        let field = field::p32().unwrap();
        let apow = powers(&field, &crate::testing::points(30, 1)[0], 2048);
        let halves = halves(&apow);
        let stream = crate::testing::residues(31, 1 << 21);
        let mut neon = Kernels::PORTABLE;
        neon.dot_neon = true;
        let time = |f: &dyn Fn(&[u64]) -> E| {
            let mut best = f64::MAX;
            for _ in 0..5 {
                let start = std::time::Instant::now();
                let mut acc = 0u64;
                for chunk in stream.chunks(2048) {
                    acc = acc.wrapping_add(f(chunk).0[0]);
                }
                std::hint::black_box(acc);
                best = best.min(start.elapsed().as_secs_f64());
            }
            best * 1e9 / stream.len() as f64
        };
        let whole = time(&|c: &[u64]| dot(c, &apow));
        let portable = time(&|c: &[u64]| dot_halves(Kernels::PORTABLE, c, &halves));
        let with_neon = time(&|c: &[u64]| dot_halves(neon, c, &halves));
        println!(
            "ns per residue: dot {whole:.3}, halves portable {portable:.3}, halves with NEON (if \
             present) {with_neon:.3}"
        );
    }
}
