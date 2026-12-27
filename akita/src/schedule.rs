//! Schedules (paper, Section 4.2 and Fig. 4): the public parameters of every level of an
//! opening, checked once ([`Schedule::plan`]) and expanded into the geometry that the prover and
//! the verifier read ([`Plan`]).
//!
//! **Levels.** An opening runs the folds $h = 0, \dots, t - 1$ and then the terminal. Fold $h$
//! opens a commitment to a vector of $2^{\ell_h}$ base-field entries: the root polynomial at
//! $h = 0$ ($\ell_0$ = [`Schedule::variables`]), the successor witness $w^{(h)}$ of fold $h - 1$
//! after it. Its [`Level`] gives the shape of that commitment (the matrices $\mathbf A$ and
//! $\mathbf B$, the blocks, the opening base) and the parameters of the fold itself (the
//! challenge family, the response digits, the matrix $\mathbf D$, the quotient digits, the range
//! $b^\star$ of the successor witness and the nonces). Fold $t - 1$ binds the inner state of the
//! [`Terminal`] instead of committing to its successor (paper, Section 8.2).
//!
//! **What this version supports.** One opening group with one claim, the opening methods of the
//! paper's analysed policy (its Eq. (127), [`OpeningMethod`]): direct coefficient packing at the
//! folds of levels 0 and 1, and the evaluation trace (with the tensor reduction, as $k = 4$) at
//! every later fold and at the terminal. Every level checks its ring rows by the quotient lift and
//! its responses by the coefficient route, and either compresses its payloads ($L_F = L_H = 2$,
//! the chains of `crate::compress`) or sends them as they are ($L_F = L_H = 0$), with the root
//! compressed and compression stopping at most once, never to resume (the paper's family (F2)).
//! Every count of ring elements is a power of two, so that blocks and slices are never partial.
//!
//! **The analysed family** (paper, Section 9.3). [`Schedule::check`] refuses every schedule
//! outside (F1) to (F3) that a [`Schedule`] can express: an opening method other than Eq. (127)'s
//! at some fold (F1), a root that is not compressed or compression that resumes after it stopped
//! (F2). (F3) holds by construction, as every fold uses the quotient lift. The crate has no
//! Euclidean route, no setup offloading and no quotient-free folds, so the other clauses of (F1)
//! to (F3) have nothing to refuse.
//!
//! **Geometry** ([`Geometry`], [`FoldGeometry`]). A vector of $2^\ell$ entries packs into $N =
//! 2^\ell / d_A$ elements of $\mathcal R_{q,d_A}$, in $B = N/M$ blocks of $M$. Under direct
//! coefficient packing, element $n$ has coefficient $c$ equal to entry $n d_A + c$ (Eq. (56)).
//! Under the evaluation trace, groups of $k = 4$ entries form elements of $E$, and $d_A/k$ of
//! those form one ring element by $\psi$. A full-field source (the root) is decomposed in base $b$
//! into $\delta_{com} = \lceil \log_b q \rceil$ digits, so $\mathbf A$ has $m_A = M \delta_{com}$
//! columns, and a digit source (every later level) is used as it is, $m_A = M$. One block
//! contributes $g_B = n_A (d_A/d_B) \delta_{open}$ elements of $\mathcal R_{q,d_B}$ to the outer
//! commitment, and $\mathbf B$ has $m_B = (B/S_B) g_B$ columns. One partial evaluation has
//! $d_{op}$ base-field coordinates, $k d_{car}$ under packing and $d_A$ under the trace (Eq.
//! (68)), and the partials take $m_D = B (d_{op}/d_D) \delta_{open}$ columns of $\mathbf D$
//! (Eq. (69)). A compressed level adds the chains of the outer image of its commitment, of $S_B
//! n_B d_B$ residues, and of the fold's opening image, of $n_D d_D$ residues, each at most 2048
//! (8 KiB). The successor witness is laid out by [`Layout`].
//!
//! **Bounds** ([`Schedule::check`]). Every size is computed with checked arithmetic, and a
//! schedule whose sizes do not fit `usize` is refused. Two bounds keep the integers of the
//! protocol meaningful. The certified response envelope of Eq. (77), $\beta^{cert}_{fold} =
//! (b^\star/2)(b_z^{\delta_f} - 1)/(b_z - 1)$, must be below $q/2$: the range check certifies only
//! that each digit of $\hat{\mathbf z}$ lies in $A_{b^\star}$, and above $q/2$ two such digit
//! vectors recompose to integers that agree modulo $q$, so that the relation leaves $\mathbf z$
//! unconstrained modulo $q$ and $\mathbf A$ binds nothing (the terminal's bound has the same
//! condition). And the sums of the response, at most $B \lVert c \rVert_1 \max |s|$ in absolute
//! value for sources of at most $\max |s|$, must fit `i64`, where the prover computes them. The
//! bound $\max |s|$ is $b/2$ for the root's digits, and for a successor witness of digits in
//! $A_{b^\star}$ it is $b^\star/2$ under packing, which keeps the digits as they are, and
//! $b^\star$ under the trace, whose packed coefficients are sums of two digits (Eq. (22)).

use crate::challenges::Family;
use crate::compress::{self, Chain};
use crate::field::{DEGREE, P32};
use crate::{Error, Result};
use kafes_math::decompose::num_digits;

/// The largest ring degree of a relation row: its quotient lives in the ring of twice the degree,
/// and kafes-math's rings go to 4096.
pub(crate) const MAX_ROW_DEGREE: usize = 2048;

/// The largest commitment base $b$ of the root: from $2^{32}$ on, $\delta_{com} = 1$ and the
/// digits are the residues themselves.
pub(crate) const MAX_BASE: u64 = 1 << 32;

/// The most response digits $\delta_f$: the certified envelope is below $q/2$ only for fewer.
pub(crate) const MAX_FOLD_DIGITS: usize = 32;

/// The most ring and scalar rows of one fold's relation ($n_{rel}$).
pub(crate) const MAX_RELATION_ROWS: usize = 1 << 16;

/// The smallest degree $d_{car}$ of a challenge subring, the smallest degree of a [`Family`].
pub(crate) const MIN_SUBRING: usize = 4;

/// The opening method of a fold (paper, Sections 5.3 and 8.1): how the commitment that the fold
/// opens packs its entries into ring elements, which partial evaluations the fold binds, and where
/// its challenges lie.
///
/// The method is not free. The paper's analysed policy, its Eq. (127), opens the nonterminal folds
/// of levels 0 and 1 by direct coefficient packing and every later fold and the terminal by the
/// evaluation trace, and [`Schedule::check`] refuses any other choice (the family (F1) of the
/// paper's Section 9.3).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum OpeningMethod {
    /// Direct coefficient packing (Sections 4.4 and 5.3): each run of $d_A$ entries fills the
    /// monomials of one element of $\mathcal R_{q,d_A}$ (Eq. (56)), the fold binds partial
    /// evaluations in the carrier ring $E\[Y\]/(Y^{d_{car}} + 1)$ (Eq. (57)), and its challenges lie
    /// in the subring $S = \mathbb F_q\[Y\]/(Y^{d_{car}} + 1)$, which acts on $\mathcal R_{q,d_A}$ by
    /// $\iota : Y \mapsto X^{k h_{car}}$ (Eq. (38)), with $d_A = k h_{car} d_{car}$ (Eq. (55)). The
    /// claim is opened directly, without a tensor reduction.
    Packing {
        /// $d_{car}$, the degree of the challenge subring and of the carrier ring: a power of two
        /// from 4 with $k d_{car}$ dividing $d_A$, so that $h_{car} = d_A/(k d_{car})$ is a power of
        /// two.
        d_car: usize,
    },
    /// The evaluation trace (Sections 3.7, 5.2 and 5.3): the tensor reduction, then partial
    /// evaluations in $\mathcal R_{q,d_A}$ bound through the trace packing $\psi$ and challenges in
    /// the whole ring.
    Trace,
}

/// The parameters of one nonterminal fold and of the commitment it opens.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Level {
    /// $d_A$, the ring degree of the inner commitment $\mathbf A$, of the response and, under the
    /// evaluation trace, of the fold challenges: a power of two from 8 to 2048.
    pub d_a: usize,
    /// The opening method: [`OpeningMethod::Packing`] at levels 0 and 1, [`OpeningMethod::Trace`]
    /// after them (Eq. (127)).
    pub method: OpeningMethod,
    /// $n_A$, the rows of $\mathbf A$.
    pub n_a: usize,
    /// $M$, the ring elements of one block: a power of two.
    pub block: usize,
    /// $b_1$, the base of the digits of the inner images and of the partial evaluations.
    pub b_open: u64,
    /// $d_B$, the ring degree of the outer commitment $\mathbf B$, a power of two dividing $d_A$.
    pub d_b: usize,
    /// $n_B$, the rows of $\mathbf B$.
    pub n_b: usize,
    /// $S_B$, the slices of the outer commitment: a power of two, at most the number of blocks.
    pub slices: usize,
    /// The family of the fold challenges, at ring degree $d_{car}$ under packing and $d_A$ under
    /// the evaluation trace.
    pub family: Family,
    /// $b_z$, the base of the response digits.
    pub b_fold: u64,
    /// $\delta_f$, the digits of each response coefficient, from 1 to 32. With $b^\star$ and
    /// $b_z$ they fix the certified envelope of Eq. (77), which must be below $q/2$ (module
    /// documentation).
    pub fold_digits: usize,
    /// $d_D$, the ring degree of the opening commitment $\mathbf D$: a power of two dividing the
    /// width $d_{op}$ of a partial evaluation, $k d_{car}$ under packing and $d_A$ under the trace
    /// (Eq. (68)).
    pub d_d: usize,
    /// $n_D$, the rows of $\mathbf D$.
    pub n_d: usize,
    /// The base of the quotient digits.
    pub b_quot: u64,
    /// $b^\star \in \lbrace 4, 8, 16, 32, 64 \rbrace$: the range check of this fold certifies that
    /// every entry of the successor witness lies in $\lbrace -b^\star/2, \dots, b^\star/2 - 1
    /// \rbrace$. The bases $b_1$, $b_z$ and the quotient base are powers of two at most
    /// $b^\star$.
    pub b_range: u64,
    /// $N_{try}$, the nonces from which the prover may pick the fold challenges (at least one).
    pub nonces: u32,
    /// $L_F = L_H = 2$ (paper, Section 4.5): the outer image of the commitment that this fold
    /// opens and the fold's opening image are each compressed by two binary maps into a payload
    /// of 32 residues, 128 bytes, the shapes of the paper's Table 10, and the fold's relation
    /// checks both chains. Each image must then have at most 2048 residues (8 KiB). Without it
    /// ($L_F = L_H = 0$) both images are sent as they are. The root is compressed, and once a
    /// level is not, no later level is (the paper's family (F2)).
    pub compressed: bool,
}

/// The parameters of the terminal (paper, Section 8.2): the inner commitment $\mathbf A_{term}$
/// of the last successor witness, its blocks, the fold challenges and the bound on the revealed
/// response. The terminal opens its claim by the evaluation trace (Eq. (127)).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Terminal {
    /// $d_{A,term}$: a power of two from 8 to 2048.
    pub d_a: usize,
    /// $n_{A,term}$, the rows of $\mathbf A_{term}$.
    pub n_a: usize,
    /// $M_{term}$, the ring elements of one block: a power of two.
    pub block: usize,
    /// The family of the fold challenges, at ring degree $d_{A,term}$.
    pub family: Family,
    /// The bound on $\lVert z \rVert_\infty$ that the verifier checks on the revealed response,
    /// below $q/2$.
    pub bound: u64,
    /// $N_{try}$, the nonces from which the prover may pick the fold challenges (at least one).
    pub nonces: u32,
}

/// A schedule: the root polynomial's size, the commitment base of the root, the folds and the
/// terminal (paper, Section 4.2).
///
/// An opening runs the folds $h = 0, \dots, t - 1$ and then the terminal. Fold $h$ opens a
/// commitment to a vector of $2^{\ell_h}$ base-field entries: the root polynomial at $h = 0$, the
/// successor witness of fold $h - 1$ after it, whose length the schedule fixes. Its [`Level`]
/// gives the shape of that commitment and the parameters of the fold. The last fold binds the
/// inner state of the [`Terminal`] instead of committing to its successor. This version supports
/// one claim, direct coefficient packing at levels 0 and 1 and the evaluation trace after them
/// and at the terminal, the quotient lift at every level, and payloads compressed from the root
/// on until the compression stops. A vector of $2^\ell$ entries packs into $2^\ell / d_A$ ring
/// elements of degree $d_A$, in blocks of $M$, so $2^\ell$ must be a multiple of $d_A M$.
/// [`Schedule::check`] lists the other conditions.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Schedule {
    /// $\ell_0$: the root polynomial has $2^{\ell_0}$ evaluations over $\mathbb F_q$.
    pub variables: usize,
    /// $b$, the base in which the root commitment decomposes the packed coefficients: a power of
    /// two from 2 to $2^{32}$.
    pub base: u64,
    /// The folds, at least one.
    pub levels: Vec<Level>,
    /// The terminal.
    pub terminal: Terminal,
}

/// The outer commitment of a [`Geometry`]: $\mathbf B$ on the digits of the inner images.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Outer {
    /// $n_A$, the rows of the images.
    pub(crate) n_a: usize,
    /// $d_A/d_B$, the native blocks of one image coefficient vector.
    pub(crate) natives: usize,
    /// $b_1$.
    pub(crate) b_open: u64,
    /// $\delta_{open} = \lceil \log_{b_1} q \rceil$.
    pub(crate) delta_open: usize,
    /// $d_B$.
    pub(crate) d_b: usize,
    /// $n_B$.
    pub(crate) n_b: usize,
    /// $S_B$.
    pub(crate) slices: usize,
    /// $g_B = n_A (d_A/d_B) \delta_{open}$, the elements of $\mathcal R_{q,d_B}$ of one block.
    pub(crate) per_block: usize,
    /// $B/S_B$, the blocks of one slice.
    pub(crate) slice_blocks: usize,
    /// $m_B = (B/S_B) g_B$, the columns of $\mathbf B$.
    pub(crate) width: usize,
    /// The chain $\mathbf F_1, \mathbf F_2$ of a compressed commitment, on the outer image.
    pub(crate) chain: Option<Chain>,
}

impl Outer {
    /// The element of $\hat{\mathbf t}$ (of degree $d_B$) that holds digit $u < \delta_{open}$ of
    /// native block $y < d_A/d_B$ of row $a < n_A$ of the image of block $i$: $((i n_A + a)
    /// (d_A/d_B) + y) \delta_{open} + u$ (paper, Eq. (346) and App. L.1). This order is both the
    /// order of the outer commitment's input and that of the successor witness.
    pub(crate) fn element(&self, i: usize, a: usize, y: usize, u: usize) -> usize {
        ((i * self.n_a + a) * self.natives + y) * self.delta_open + u
    }

    /// The slice of block $i$, $\lfloor i/(B/S_B) \rfloor$.
    pub(crate) fn slice(&self, i: usize) -> usize {
        i / self.slice_blocks
    }

    /// The first element of $\hat{\mathbf t}$ in the input $\mathbf x_{B,s}$ of slice $s$: the
    /// input is the $m_B$ elements from $s m_B$ on (Eq. (44)).
    pub(crate) fn slice_start(&self, s: usize) -> usize {
        s * self.width
    }

    /// The column of $\mathbf B$ that takes the element [`Outer::element`] of its slice's input.
    pub(crate) fn column(&self, i: usize, a: usize, y: usize, u: usize) -> usize {
        self.element(i, a, y, u) - self.slice_start(self.slice(i))
    }

    /// The element of the outer image $\mathbf u$ (of degree $d_B$) of row $r < n_B$ of slice
    /// $s$: $s n_B + r$, by slice, row and coefficient (Eq. (45)).
    pub(crate) fn image_element(&self, s: usize, r: usize) -> usize {
        s * self.n_b + r
    }

    /// The residues of the outer image, $S_B n_B d_B$.
    pub(crate) fn image_len(&self) -> usize {
        self.slices * self.n_b * self.d_b
    }

    /// The residues of the payload: the outer image, or the payload of its chain (32).
    pub(crate) fn payload_len(&self) -> usize {
        self.chain.as_ref().map_or(self.image_len(), Chain::payload)
    }
}

/// The shape of one commitment: the vector it binds, its blocks, $\mathbf A$ and, except at the
/// terminal, $\mathbf B$ (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Geometry {
    /// $\ell$: the vector has $2^\ell$ base-field entries.
    pub(crate) variables: usize,
    /// $d_A$.
    pub(crate) d_a: usize,
    /// $n_A$.
    pub(crate) n_a: usize,
    /// $M$.
    pub(crate) block: usize,
    /// $B = 2^\ell / (d_A M)$.
    pub(crate) blocks: usize,
    /// The base $b$ of a full-field source, `None` for a digit source.
    pub(crate) base: Option<u64>,
    /// $\delta_{com}$: $\lceil \log_b q \rceil$, or 1 for a digit source.
    pub(crate) delta_com: usize,
    /// $m_A = M \delta_{com}$, the columns of $\mathbf A$.
    pub(crate) width: usize,
    /// How the vector packs into ring elements and the fold opens it: the method of the level, or
    /// the evaluation trace at the terminal.
    pub(crate) method: OpeningMethod,
    /// The outer commitment, `None` at the terminal.
    pub(crate) outer: Option<Outer>,
}

impl Geometry {
    /// $d_{car}$ under packing, `None` under the evaluation trace.
    pub(crate) fn subring(&self) -> Option<usize> {
        match self.method {
            OpeningMethod::Packing { d_car } => Some(d_car),
            OpeningMethod::Trace => None,
        }
    }

    /// $d_{op}$, the base-field coordinates of one partial evaluation: $k d_{car}$ under packing,
    /// $d_A$ under the evaluation trace (Eq. (68)).
    pub(crate) fn partial_width(&self) -> usize {
        self.subring().map_or(self.d_a, |d_car| DEGREE * d_car)
    }

    /// The variables of the packing axis under the evaluation trace, $\log_2(d_A/k)$, the lowest
    /// of a reduced point (`crate::trace`).
    pub(crate) fn pack_variables(&self) -> usize {
        (self.d_a / DEGREE).trailing_zeros() as usize
    }

    /// The variables of the position in a block, $\log_2 M$.
    pub(crate) fn position_variables(&self) -> usize {
        self.block.trailing_zeros() as usize
    }

    /// The column of $\mathbf A$ (and of a source block $\mathbf s_i$, and of the response) that
    /// holds digit $u < \delta_{com}$ of the element at position $x < M$ of a block: $x
    /// \delta_{com} + u$ (Section 4.5, $\mathbf s_i = \mathbf G^{-1}_{b,M}(\mathbf f_i)$).
    pub(crate) fn column(&self, x: usize, u: usize) -> usize {
        x * self.delta_com + u
    }
}

/// The two paths of a fold that compression shortens (Section 4.5): the outer image of the
/// commitment that the fold opens, by $\mathbf F_1, \mathbf F_2$, and the fold's opening image,
/// by $\mathbf H_1, \mathbf H_2$.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Path {
    /// The outer image $\mathbf u$.
    Outer,
    /// The opening image $\mathbf v$.
    Opening,
}

impl Path {
    /// Both paths, the outer one first, as the relation orders them (Fig. 5).
    pub(crate) const ALL: [Path; 2] = [Path::Outer, Path::Opening];

    /// The place of the path in [`Path::ALL`].
    pub(crate) fn index(self) -> usize {
        match self {
            Path::Outer => 0,
            Path::Opening => 1,
        }
    }
}

/// The kinds of ring rows of one fold's relation, in the paper's order (Fig. 5): the fold
/// evaluation, the $n_A$ inner rows, the $S_B n_B$ outer rows (by slice, then row), the $n_D$
/// opening rows and, at a compressed level, the rows of the chains by stage (Eq. (47)): the
/// first stage's rows of the outer chain, then of the opening chain, then the second stage's
/// rows in the same order. The scalar row follows them and has no quotient.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Row {
    /// Under the evaluation trace $\sum_i c_i e_i = \mathbf a^\top \mathbf G \mathbf z$ in
    /// $\mathcal R_{q,d_A}$ (Eq. (103)), and under packing the carrier row $\sum_i c_i e_i =
    /// L(\mathbf G \mathbf z)$ in $E\[Y\]/(Y^{d_{car}} + 1)$, held by its $k$ planes over
    /// $\mathbb F_q$ (Eq. (102)).
    Fold,
    /// Row $a$ of $\sum_i c^A_i \mathbf t_i = \mathbf A \mathbf z$ in $\mathcal R_{q,d_A}$, with
    /// $c^A_i = \iota(c_i)$ under packing and $c_i$ under the trace (Eqs. (64) and (104)).
    Inner(usize),
    /// Row $\rho$ of $\mathbf B \mathbf x_{B,s} = \mathbf u_s$ in $\mathcal R_{q,d_B}$, slice $s$
    /// (Eq. (105)).
    Outer(usize, usize),
    /// Row $\rho$ of $\mathbf D \hat{\mathbf e} = \mathbf v$ in $\mathcal R_{q,d_D}$ (Eq. (106)).
    Opening(usize),
    /// Row $\rho$ of stage $j \in \lbrace 0, 1 \rbrace$ of a path's chain in $\mathcal R_{q,d_{j+1}}$:
    /// $\mathbf K_1 \hat{\boldsymbol\xi}_1 = \mathbf G \hat{\boldsymbol\xi}_2$ for $j = 0$ and
    /// $\mathbf K_2 \hat{\boldsymbol\xi}_2 = \mathbf p$ for $j = 1$ (Eq. (47)).
    Chain(Path, usize, usize),
}

/// The successor witness of one fold (paper, Eq. (76), App. L.2): without compression
/// $w^{(h+1)} = \hat{\mathbf z} \Vert \hat{\mathbf e} \Vert \hat{\mathbf t} \Vert \hat{\mathbf
/// Q}_{main}$, and at a compressed level followed by, for each stage $j$ of the chains, the
/// digits $\hat{\boldsymbol\xi}_j$ of the outer chain, those of the opening chain and the
/// quotient digits of the stage's rows, padded with zeros to $2^{\mu'}$ entries. Every segment is
/// a run of ring elements, the coefficients of each element consecutive, so that coefficient $k$
/// of an element is at the element's first address plus $k$. The first addresses are
/// [`FoldGeometry::z_at`] ($\hat{\mathbf z}$, from 0, elements of degree $d_A$),
/// [`FoldGeometry::e_at`] ($\hat{\mathbf e}$, from [`Layout::e`], degree $d_D$),
/// [`FoldGeometry::t_at`] ($\hat{\mathbf t}$, from [`Layout::t`], degree $d_B$),
/// [`FoldGeometry::quotient_at`] (the quotient digits of the rows in the order of [`Row`], each
/// row's digits of its own degree $d_r$ and its $p_r$ planes, Eq. (348)) and
/// [`FoldGeometry::chain_at`] (the digits of a stage,
/// as `crate::compress::Stage::digit` orders them, of degree $d_j$). The formulas of the element
/// indices are written once, in [`FoldGeometry::response_element`],
/// [`FoldGeometry::partial_element`], [`Outer::element`] and `Stage::digit`, which the prover's
/// decompositions, the relation's weights and the tests all call. The scheduled zero alignment of
/// App. L.2 is left out: the structured evaluation of the batched row (`crate::structured`) takes
/// the carries of windows that start off the boundaries of their ring elements.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Layout {
    /// The offset of $\hat{\mathbf e}$.
    pub(crate) e: usize,
    /// The offset of $\hat{\mathbf t}$.
    pub(crate) t: usize,
    /// The ring rows with their shapes and the offsets of their quotient digits.
    pub(crate) rows: Vec<RingRow>,
    /// At a compressed level, the offsets of the digits of stage $j$ of each path's chain, by
    /// path ([`Path::index`]) and stage.
    pub(crate) chains: Option<[[usize; 2]; 2]>,
    /// The entries before the zero padding.
    pub(crate) len: usize,
    /// $\mu' = \lceil \log_2 \mathit{len} \rceil$.
    pub(crate) variables: usize,
    /// $n_{rel}$, the ring rows and the scalar row.
    pub(crate) relation_rows: usize,
    /// $s_{rel} = \lceil \log_2 n_{rel} \rceil$.
    pub(crate) row_variables: usize,
}

/// One ring row of a fold's relation in its successor witness: its kind, its ring degree $d_r$,
/// the coordinates $p_r$ over $\mathbb F_q$ of each of its coefficients (paper, App. L.2), and the
/// offset of its quotient digits. Every row has $p_r = 1$ but the carrier row of a packing fold,
/// whose coefficients lie in $E$ and have $p_r = k$ (Eq. (113)).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct RingRow {
    /// The kind.
    pub(crate) row: Row,
    /// $d_r$.
    pub(crate) degree: usize,
    /// $p_r$.
    pub(crate) planes: usize,
    /// The offset of the quotient digits, $\delta_{quot} p_r d_r$ entries.
    pub(crate) offset: usize,
}

/// One fold: the shape of the commitment it opens and its own parameters (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct FoldGeometry {
    /// The commitment that the fold opens (with its outer commitment).
    pub(crate) input: Geometry,
    /// The fold challenges.
    pub(crate) family: Family,
    /// $b_z$.
    pub(crate) b_fold: u64,
    /// $\delta_f$.
    pub(crate) delta_fold: usize,
    /// $d_D$.
    pub(crate) d_d: usize,
    /// $n_D$.
    pub(crate) n_d: usize,
    /// $m_D = B (d_{op}/d_D) \delta_{open}$.
    pub(crate) d_width: usize,
    /// The base of the quotient digits.
    pub(crate) b_quot: u64,
    /// $\delta_{quot} = \lceil \log_{b_{quot}} q \rceil$.
    pub(crate) delta_quot: usize,
    /// $b^\star$.
    pub(crate) b_range: u64,
    /// $N_{try}$.
    pub(crate) nonces: u32,
    /// The chain $\mathbf H_1, \mathbf H_2$ of a compressed level, on the opening image.
    pub(crate) opening_chain: Option<Chain>,
    /// The successor witness.
    pub(crate) layout: Layout,
}

impl FoldGeometry {
    /// The outer commitment of the input (present at every fold).
    pub(crate) fn outer(&self) -> &Outer {
        self.input
            .outer
            .as_ref()
            .expect("a fold opens a commitment with an outer matrix")
    }

    /// $d_{op}/d_D$, the native blocks of one partial evaluation.
    pub(crate) fn natives(&self) -> usize {
        self.input.partial_width() / self.d_d
    }

    /// The fold challenges as they act on the source blocks, $c^A_i$ (Eq. (73)): $\iota(c_i)$
    /// under packing (`crate::packing::embed`), $c_i$ under the evaluation trace.
    pub(crate) fn ambient(&self, challenges: &[Vec<i64>]) -> Vec<Vec<i64>> {
        match self.input.method {
            OpeningMethod::Packing { .. } => challenges
                .iter()
                .map(|c| crate::packing::embed(c, self.input.d_a))
                .collect(),
            OpeningMethod::Trace => challenges.to_vec(),
        }
    }

    /// The element of $\hat{\mathbf z}$ (of degree $d_A$) that holds digit $v < \delta_f$ of
    /// column $j < m_A$ of the response: $j \delta_f + v$ (paper, Eq. (347), with $j = x
    /// \delta_{com} + u_{com}$ from [`Geometry::column`]).
    pub(crate) fn response_element(&self, j: usize, v: usize) -> usize {
        j * self.delta_fold + v
    }

    /// The element of $\hat{\mathbf e}$ (of degree $d_D$), and the column of $\mathbf D$, that
    /// holds digit $\ell < \delta_{open}$ of native block $y < d_{op}/d_D$ of partial $i < B$: $(i
    /// (d_{op}/d_D) + y) \delta_{open} + \ell$ (paper, Eq. (346)). Native block $y$ holds the
    /// coordinates $y d_D, \dots, (y + 1) d_D - 1$ of the partial, its coefficients under the
    /// trace and its coordinates $e_{i,t,j}$ at $t d_{car} + j$ under packing (Eq. (58)).
    pub(crate) fn partial_element(&self, i: usize, y: usize, l: usize) -> usize {
        (i * self.natives() + y) * self.outer().delta_open + l
    }

    /// The witness address of coefficient 0 of the element [`FoldGeometry::response_element`].
    pub(crate) fn z_at(&self, j: usize, v: usize) -> usize {
        self.response_element(j, v) * self.input.d_a
    }

    /// The witness address of coefficient 0 of the element [`FoldGeometry::partial_element`].
    pub(crate) fn e_at(&self, i: usize, y: usize, l: usize) -> usize {
        self.layout.e + self.partial_element(i, y, l) * self.d_d
    }

    /// The witness address of coefficient 0 of the element [`Outer::element`].
    pub(crate) fn t_at(&self, i: usize, a: usize, y: usize, u: usize) -> usize {
        let o = self.outer();
        self.layout.t + o.element(i, a, y, u) * o.d_b
    }

    /// The witness address of coefficient 0 of plane 0 of digit $u < \delta_{quot}$ of the quotient
    /// of ring row $r$ (in the order of [`Layout::rows`]): its row's offset plus $u p_r d_r$, so
    /// that coefficient $k$ of plane $t$ is $t d_r + k$ further (paper, Eq. (348)).
    pub(crate) fn quotient_at(&self, r: usize, u: usize) -> usize {
        let row = &self.layout.rows[r];
        row.offset + u * row.planes * row.degree
    }

    /// The residues of the opening image $\mathbf v$, $n_D d_D$.
    pub(crate) fn opening_len(&self) -> usize {
        self.n_d * self.d_d
    }

    /// The residues of the opening payload: the opening image, or the payload of its chain (32).
    pub(crate) fn opening_payload_len(&self) -> usize {
        self.opening_chain
            .as_ref()
            .map_or(self.opening_len(), Chain::payload)
    }

    /// The chains of a compressed level, by path ([`Path::ALL`]), or `None`.
    pub(crate) fn chains(&self) -> Option<[&Chain; 2]> {
        match (&self.outer().chain, &self.opening_chain) {
            (Some(outer), Some(opening)) => Some([outer, opening]),
            _ => None,
        }
    }

    /// The witness address of position `position` among the digits of stage $j$ of the chain of
    /// `path` (`crate::compress::Stage::digit`, and the padding after the digits).
    ///
    /// # Panics
    /// At a level without compression.
    pub(crate) fn chain_at(&self, path: Path, j: usize, position: usize) -> usize {
        let chains = self
            .layout
            .chains
            .expect("the chains of a compressed level");
        chains[path.index()][j] + position
    }

    /// The index of a ring row in the order of the relation (Fig. 5, [`Row`]), its place in
    /// [`Layout::rows`] and in the row weights $\widetilde{eq}(\tau_1, \cdot)$: the fold row,
    /// then the $n_A$ inner rows, the outer rows by slice and row, the $n_D$ opening rows.
    pub(crate) fn row_index(&self, row: Row) -> usize {
        let o = self.outer();
        match row {
            Row::Fold => 0,
            Row::Inner(a) => 1 + a,
            Row::Outer(s, r) => 1 + self.input.n_a + o.image_element(s, r),
            Row::Opening(r) => 1 + self.input.n_a + o.slices * o.n_b + r,
            Row::Chain(path, j, r) => {
                let chains = self.chains().expect("a chain row at a compressed level");
                let mut index = 1 + self.input.n_a + o.slices * o.n_b + self.n_d;
                for stage in 0..j {
                    index += chains.iter().map(|c| c.stages[stage].rank).sum::<usize>();
                }
                if path == Path::Opening {
                    index += chains[0].stages[j].rank;
                }
                index + r
            }
        }
    }
}

/// The terminal: the shape of the inner state it checks, the challenges and the bound.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct TerminalGeometry {
    /// The inner commitment of the last successor witness (no outer commitment).
    pub(crate) input: Geometry,
    /// The fold challenges.
    pub(crate) family: Family,
    /// The bound on $\lVert z \rVert_\infty$.
    pub(crate) bound: u64,
    /// $N_{try}$.
    pub(crate) nonces: u32,
}

/// A checked schedule with its geometry: every fold, the terminal, and the length of the setup
/// stream that the matrices read.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Plan {
    /// The schedule.
    pub(crate) schedule: Schedule,
    /// The folds.
    pub(crate) folds: Vec<FoldGeometry>,
    /// The terminal.
    pub(crate) terminal: TerminalGeometry,
    /// $N_{setup}$, the power of two that covers every matrix view (Eq. (34)).
    pub(crate) setup_len: usize,
}

impl Plan {
    /// Every ring degree of a matrix or a relation row, without repetition: the rings that the
    /// prover and the verifier work in, with the rings of twice those degrees for the quotients.
    /// The degree $d_{car}$ of a packing fold's carrier row is among them.
    pub(crate) fn degrees(&self) -> Vec<usize> {
        let mut out = Vec::new();
        for f in &self.folds {
            let outer = f.outer();
            out.extend([f.input.d_a, outer.d_b, f.d_d]);
            out.extend(f.input.subring());
            if f.chains().is_some() {
                out.extend(compress::DEGREES);
            }
        }
        out.push(self.terminal.input.d_a);
        out.sort_unstable();
        out.dedup();
        out
    }
}

/// $\lceil \log_2 n \rceil$ for $1 \le n \le 2^{63}$.
fn ceil_log2(n: usize) -> Option<usize> {
    n.checked_next_power_of_two()
        .map(|p| p.trailing_zeros() as usize)
}

/// Whether `d` is a power of two in $\[8, 2048\]$, a degree that the trace packing ($k = 4$ divides
/// $d/2$) and the quotients (rings of degree $2d$) take. Packing asks more, $k d_{car} \mid d_A$
/// with $d_{car} \ge 4$, so $d_A \ge 16$ there.
fn packing_degree(d: usize) -> bool {
    d.is_power_of_two() && (2 * DEGREE..=MAX_ROW_DEGREE).contains(&d)
}

/// Whether `b` is a power of two from 2 to $b^\star$.
fn digit_base(b: u64, b_range: u64) -> bool {
    b.is_power_of_two() && (2..=b_range).contains(&b)
}

/// The product of `factors`, or a message naming `what` if it does not fit `usize`.
fn product(what: &str, factors: &[usize]) -> core::result::Result<usize, String> {
    factors
        .iter()
        .try_fold(1usize, |p, f| p.checked_mul(*f))
        .ok_or_else(|| format!("{what} does not fit usize"))
}

/// The sum of `terms`, or a message naming `what` if it does not fit `usize`.
fn sum(what: &str, terms: &[usize]) -> core::result::Result<usize, String> {
    terms
        .iter()
        .try_fold(0usize, |s, t| s.checked_add(*t))
        .ok_or_else(|| format!("{what} does not fit usize"))
}

/// The certified response envelope of Eq. (77), $\beta^{cert}_{fold} = (b^\star/2) \sum_{v <
/// \delta_f} b_z^v$: the largest absolute value of an integer that $\delta_f$ digits of
/// $A_{b^\star}$ recompose to in base $b_z$. `None` if it does not fit `u128`.
pub(crate) fn certified_envelope(b_range: u64, b_fold: u64, digits: usize) -> Option<u128> {
    let mut s = 0u128;
    for _ in 0..digits {
        s = s.checked_mul(u128::from(b_fold))?.checked_add(1)?;
    }
    s.checked_mul(u128::from(b_range / 2))
}

/// Whether the sums of a response, at most $B \omega s$ in absolute value for $B$ blocks,
/// challenges of $\ell_1$ norm $\omega$ and sources of at most $s$, fit `i64`.
fn response_fits(blocks: usize, family: &Family, source: u64) -> bool {
    (blocks as u128)
        .checked_mul(u128::from(family.l1()))
        .and_then(|x| x.checked_mul(u128::from(source)))
        .is_some_and(|x| x <= i64::MAX as u128)
}

impl Schedule {
    /// The bytes that bind the schedule in the transcript: every parameter as a little-endian
    /// 64-bit word, in the order of the fields, an opening method as two words (0 and 0 for the
    /// evaluation trace, 1 and $d_{car}$ for packing), a family as its degree, $n_1$ and $n_2$.
    pub(crate) fn descriptor(&self) -> Vec<u8> {
        let mut words: Vec<u64> = vec![
            P32,
            DEGREE as u64,
            self.variables as u64,
            self.base,
            self.levels.len() as u64,
        ];
        let family = |f: &Family| [f.degree() as u64, f.ones() as u64, f.twos() as u64];
        for l in &self.levels {
            let method = match l.method {
                OpeningMethod::Trace => [0, 0],
                OpeningMethod::Packing { d_car } => [1, d_car as u64],
            };
            words.push(l.d_a as u64);
            words.extend(method);
            words.extend([
                l.n_a as u64,
                l.block as u64,
                l.b_open,
                l.d_b as u64,
                l.n_b as u64,
                l.slices as u64,
            ]);
            words.extend(family(&l.family));
            words.extend([
                l.b_fold,
                l.fold_digits as u64,
                l.d_d as u64,
                l.n_d as u64,
                l.b_quot,
                l.b_range,
                u64::from(l.nonces),
                u64::from(l.compressed),
            ]);
        }
        let t = &self.terminal;
        words.extend([t.d_a as u64, t.n_a as u64, t.block as u64]);
        words.extend(family(&t.family));
        words.extend([t.bound, u64::from(t.nonces)]);
        words.iter().flat_map(|w| w.to_le_bytes()).collect()
    }

    /// Checks that this version can run the schedule and that the schedule lies in the paper's
    /// analysed family (F1) to (F3), as far as a [`Schedule`] can leave it (module
    /// documentation).
    ///
    /// # Errors
    /// [`Error::Parameter`] for a schedule that this version cannot run or that lies outside the
    /// family, named by the message: no fold, an opening method other than packing at levels 0
    /// and 1 and the evaluation trace after them (F1), a root that is not compressed or a level
    /// compressed after one that is not (F2), a ring degree that is not a power of two in range
    /// or does not divide where it must ($d_B \mid d_A$, $d_D \mid d_{op}$, $k d_{car} \mid d_A$), a
    /// vector too short for its blocks, a family at another degree than its ring ($d_{car}$
    /// under packing, $d_A$ under the trace), a base that is not a power of two at most
    /// $b^\star$ (or, for the root's $b$, at most $2^{32}$), a $b^\star$ outside $\lbrace 4, \dots,
    /// 64 \rbrace$, a zero rank or count, response digits outside $\[1, 32\]$, a certified
    /// response envelope or a terminal bound not below $q/2$, a response whose sums could leave
    /// `i64`, a compressed image of more than 2048 residues, more than $2^{16}$ relation rows, a
    /// level of $2^\ell$ entries that do not fit `isize`, or a size that does not fit `usize`
    /// (module documentation).
    pub fn check(&self) -> Result<()> {
        self.plan().map(|_| ())
    }

    /// Checks the schedule and computes its geometry (module documentation).
    ///
    /// # Errors
    /// As [`Schedule::check`].
    pub(crate) fn plan(&self) -> Result<Plan> {
        let err = |m: String| Err(Error::Parameter(m));
        if self.levels.is_empty() {
            return err("a schedule needs at least one fold before the terminal".into());
        }
        if !self.base.is_power_of_two() || !(2..=MAX_BASE).contains(&self.base) {
            return err(format!(
                "a commitment base of {} is not a power of two in [2, 2^32]",
                self.base
            ));
        }
        self.analysed()?;
        let mut variables = self.variables;
        // The largest absolute value of a source coefficient of the next fold: the root's digits,
        // then the coefficients of the previous successor witness as its next level packs them.
        let mut source = self.base / 2;
        let mut folds = Vec::with_capacity(self.levels.len());
        let mut setup = 0usize;
        for (h, l) in self.levels.iter().enumerate() {
            let what = |m: &str| format!("level {h}: {m}");
            let fail = |m: String| Error::Parameter(what(&m));
            if !packing_degree(l.d_a) {
                return err(what("d_A is not a power of two in [8, 2048]"));
            }
            // The challenge ring and the width d_op of a partial (Eqs. (55) and (68)).
            let (challenge_degree, d_op) = match l.method {
                OpeningMethod::Packing { d_car } => {
                    if !d_car.is_power_of_two()
                        || d_car < MIN_SUBRING
                        || !l.d_a.is_multiple_of(DEGREE * d_car)
                    {
                        return err(what(&format!(
                            "d_car = {d_car} is not a power of two from 4 with k d_car dividing d_A"
                        )));
                    }
                    (d_car, DEGREE * d_car)
                }
                OpeningMethod::Trace => (l.d_a, l.d_a),
            };
            if !l.d_b.is_power_of_two() || l.d_b < 2 || !l.d_a.is_multiple_of(l.d_b) {
                return err(what(&format!(
                    "d_B = {} is not a power of two dividing d_A",
                    l.d_b
                )));
            }
            if !l.d_d.is_power_of_two() || l.d_d < 2 || !d_op.is_multiple_of(l.d_d) {
                return err(what(&format!(
                    "d_D = {} is not a power of two dividing the width {d_op} of a partial",
                    l.d_d
                )));
            }
            if l.family.degree() != challenge_degree {
                return err(what(match l.method {
                    OpeningMethod::Packing { .. } => "the challenge family is not at degree d_car",
                    OpeningMethod::Trace => "the challenge family is not at degree d_A",
                }));
            }
            if ![4, 8, 16, 32, 64].contains(&l.b_range) {
                return err(what("b* is not one of 4, 8, 16, 32, 64"));
            }
            for (name, b) in [
                ("b_1", l.b_open),
                ("b_z", l.b_fold),
                ("the quotient base", l.b_quot),
            ] {
                if !digit_base(b, l.b_range) {
                    return err(what(&format!(
                        "{name} = {b} is not a power of two in [2, b*]"
                    )));
                }
            }
            if l.n_a == 0 || l.n_b == 0 || l.n_d == 0 || l.nonces == 0 {
                return err(what("a rank or the nonces are zero"));
            }
            if !(1..=MAX_FOLD_DIGITS).contains(&l.fold_digits) {
                return err(what("the response digits are not in [1, 32]"));
            }
            if !certified_envelope(l.b_range, l.b_fold, l.fold_digits)
                .and_then(|e| e.checked_mul(2))
                .is_some_and(|e| e < u128::from(P32))
            {
                return err(what(
                    "the certified response envelope (b*/2)(b_z^delta_f - 1)/(b_z - 1) is not below q/2",
                ));
            }
            let base = (h == 0).then_some(self.base);
            let input = geometry(variables, l.d_a, l.n_a, l.block, base, l.method).map_err(fail)?;
            if !l.slices.is_power_of_two() || l.slices > input.blocks {
                return err(what(
                    "S_B is not a power of two at most the number of blocks",
                ));
            }
            if !response_fits(input.blocks, &l.family, source) {
                return err(what("the sums of the response could leave i64"));
            }
            let delta_open = num_digits(P32, l.b_open)?;
            let natives = l.d_a / l.d_b;
            let per_block = product("g_B", &[l.n_a, natives, delta_open]).map_err(fail)?;
            let slice_blocks = input.blocks / l.slices;
            let outer = Outer {
                n_a: l.n_a,
                natives,
                b_open: l.b_open,
                delta_open,
                d_b: l.d_b,
                n_b: l.n_b,
                slices: l.slices,
                per_block,
                slice_blocks,
                width: product("m_B", &[slice_blocks, per_block]).map_err(fail)?,
                chain: None,
            };
            let opening_len = product("the opening image", &[l.n_d, l.d_d]).map_err(fail)?;
            let chains = if l.compressed {
                Some([
                    Chain::new(outer.image_len()).map_err(fail)?,
                    Chain::new(opening_len).map_err(fail)?,
                ])
            } else {
                None
            };
            let outer = Outer {
                chain: chains.as_ref().map(|[f, _]| f.clone()),
                ..outer
            };
            let input = Geometry {
                outer: Some(outer.clone()),
                ..input
            };
            let delta_quot = num_digits(P32, l.b_quot)?;
            let d_width =
                product("m_D", &[input.blocks, d_op / l.d_d, delta_open]).map_err(fail)?;
            // The successor witness.
            let z_len = product("z", &[input.width, l.fold_digits, l.d_a]).map_err(fail)?;
            let e_len = product("e", &[input.blocks, d_op, delta_open]).map_err(fail)?;
            let t_len = product("t", &[input.blocks, l.n_a, l.d_a, delta_open]).map_err(fail)?;
            let outer_rows = product("the outer rows", &[l.slices, l.n_b]).map_err(fail)?;
            let chain_rows: usize = chains
                .iter()
                .flatten()
                .flat_map(|c| c.stages.iter().map(|s| s.rank))
                .sum();
            let ring_rows = sum(
                "the relation rows",
                &[1, l.n_a, outer_rows, l.n_d, chain_rows],
            )
            .map_err(fail)?;
            if ring_rows >= MAX_RELATION_ROWS {
                return err(what("the relation has more than 2^16 rows"));
            }
            // The fold row: the carrier row of k planes at d_car under packing (Eq. (113)).
            let fold_row = match l.method {
                OpeningMethod::Packing { d_car } => (Row::Fold, d_car, DEGREE),
                OpeningMethod::Trace => (Row::Fold, l.d_a, 1),
            };
            let mut rows = vec![fold_row];
            rows.extend((0..l.n_a).map(|a| (Row::Inner(a), l.d_a, 1)));
            for s in 0..l.slices {
                rows.extend((0..l.n_b).map(|r| (Row::Outer(s, r), l.d_b, 1)));
            }
            rows.extend((0..l.n_d).map(|r| (Row::Opening(r), l.d_d, 1)));
            let mut offset = sum("the witness", &[z_len, e_len, t_len]).map_err(fail)?;
            let mut placed = Vec::with_capacity(ring_rows);
            for (row, degree, planes) in rows {
                placed.push(RingRow {
                    row,
                    degree,
                    planes,
                    offset,
                });
                offset =
                    sum("the witness", &[offset, delta_quot * planes * degree]).map_err(fail)?;
            }
            // The chains by stage: both paths' digits, then the stage's rows with their quotients.
            let mut chain_offsets = None;
            if let Some(chains) = &chains {
                let mut offsets = [[0usize; 2]; 2];
                for j in 0..2 {
                    for (p, chain) in chains.iter().enumerate() {
                        offsets[p][j] = offset;
                        offset = sum("the witness", &[offset, chain.stages[j].digits()])
                            .map_err(fail)?;
                    }
                    for (path, chain) in Path::ALL.into_iter().zip(chains) {
                        let stage = &chain.stages[j];
                        for r in 0..stage.rank {
                            placed.push(RingRow {
                                row: Row::Chain(path, j, r),
                                degree: stage.degree,
                                planes: 1,
                                offset,
                            });
                            offset = sum("the witness", &[offset, delta_quot * stage.degree])
                                .map_err(fail)?;
                        }
                    }
                }
                chain_offsets = Some(offsets);
            }
            let relation_rows = placed.len() + 1;
            let layout = Layout {
                e: z_len,
                t: z_len + e_len,
                rows: placed,
                chains: chain_offsets,
                len: offset,
                variables: ceil_log2(offset)
                    .ok_or_else(|| fail("the witness is longer than 2^63".into()))?,
                relation_rows,
                row_variables: ceil_log2(relation_rows).expect("at most 2^16 rows"),
            };
            for (name, factors) in [
                ("the view of A", [l.n_a, input.width, l.d_a]),
                ("the view of B", [l.n_b, outer.width, l.d_b]),
                ("the view of D", [l.n_d, d_width, l.d_d]),
            ] {
                setup = setup.max(product(name, &factors).map_err(fail)?);
            }
            for chain in chains.iter().flatten() {
                setup = setup.max(chain.view());
            }
            variables = layout.variables;
            // The next level packs the digits of A_{b*}: as they are under packing, by pairs
            // under the trace (Eq. (22)).
            source = match self.levels.get(h + 1).map(|next| next.method) {
                Some(OpeningMethod::Packing { .. }) => l.b_range / 2,
                Some(OpeningMethod::Trace) | None => l.b_range,
            };
            folds.push(FoldGeometry {
                input,
                family: l.family,
                b_fold: l.b_fold,
                delta_fold: l.fold_digits,
                d_d: l.d_d,
                n_d: l.n_d,
                d_width,
                b_quot: l.b_quot,
                delta_quot,
                b_range: l.b_range,
                nonces: l.nonces,
                opening_chain: chains.map(|[_, h]| h),
                layout,
            });
        }
        let t = &self.terminal;
        let what = |m: &str| format!("terminal: {m}");
        if !packing_degree(t.d_a) {
            return err(what("d_A is not a power of two in [8, 2048]"));
        }
        if t.family.degree() != t.d_a {
            return err(what("the challenge family is not at degree d_A"));
        }
        if t.n_a == 0 || t.nonces == 0 {
            return err(what("the rank or the nonces are zero"));
        }
        if u128::from(t.bound) * 2 >= u128::from(P32) {
            return err(what("the response bound is not below q/2"));
        }
        let input = geometry(variables, t.d_a, t.n_a, t.block, None, OpeningMethod::Trace)
            .map_err(|m| Error::Parameter(what(&m)))?;
        if !response_fits(input.blocks, &t.family, source) {
            return err(what("the sums of the response could leave i64"));
        }
        setup = setup.max(
            product("the view of A", &[t.n_a, input.width, t.d_a])
                .map_err(|m| Error::Parameter(what(&m)))?,
        );
        Ok(Plan {
            schedule: self.clone(),
            folds,
            terminal: TerminalGeometry {
                input,
                family: t.family,
                bound: t.bound,
                nonces: t.nonces,
            },
            setup_len: setup
                .checked_next_power_of_two()
                .ok_or_else(|| Error::Parameter("the setup stream is longer than 2^63".into()))?,
        })
    }

    /// Checks that the schedule lies in the paper's analysed family (Section 9.3) as far as a
    /// [`Schedule`] can leave it: (F1) the opening methods of Eq. (127), direct coefficient
    /// packing at the folds of levels 0 and 1 and the evaluation trace at every later fold, and
    /// (F2) a compressed root, with compression that may stop once and never resumes. (F3) asks
    /// that the quotient-lift folds form a prefix, which holds as every fold lifts.
    ///
    /// # Errors
    /// [`Error::Parameter`] naming the first level outside the family.
    fn analysed(&self) -> Result<()> {
        for (h, l) in self.levels.iter().enumerate() {
            let packing = matches!(l.method, OpeningMethod::Packing { .. });
            if packing != (h < 2) {
                return Err(Error::Parameter(format!(
                    "level {h}: the paper's family (F1) opens the folds of levels 0 and 1 by direct \
                     coefficient packing and every later fold by the evaluation trace (Eq. (127))"
                )));
            }
        }
        if !self.levels[0].compressed {
            return Err(Error::Parameter(
                "level 0: the paper's family (F2) compresses the root".into(),
            ));
        }
        if let Some(h) = (1..self.levels.len())
            .find(|h| self.levels[*h].compressed && !self.levels[*h - 1].compressed)
        {
            return Err(Error::Parameter(format!(
                "level {h}: compression resumes after it stopped, outside the paper's family (F2)"
            )));
        }
        Ok(())
    }
}

/// The geometry of a commitment to $2^\ell$ entries (without its outer commitment) packed by
/// `method`, or the reason it does not exist.
fn geometry(
    variables: usize,
    d_a: usize,
    n_a: usize,
    block: usize,
    base: Option<u64>,
    method: OpeningMethod,
) -> core::result::Result<Geometry, String> {
    if !block.is_power_of_two() {
        return Err(format!(
            "a block of {block} ring elements is not a power of two"
        ));
    }
    let need = d_a.trailing_zeros() as usize + block.trailing_zeros() as usize;
    if variables >= usize::BITS as usize - 1 {
        return Err(format!("2^{variables} entries do not fit isize"));
    }
    if variables < need {
        return Err(format!(
            "2^{variables} entries do not fill one block of {block} ring elements of degree {d_a}"
        ));
    }
    let delta_com = match base {
        Some(b) => num_digits(P32, b).map_err(|e| e.to_string())?,
        None => 1,
    };
    Ok(Geometry {
        variables,
        d_a,
        n_a,
        block,
        blocks: 1 << (variables - need),
        base,
        delta_com,
        width: product("m_A", &[block, delta_com])?,
        method,
        outer: None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::challenges::{D16, D64};
    use crate::testing::{four_levels, three_levels, two_levels};

    /// The schedules of the tests: one, two and three folds, with every pattern of compression
    /// that the family (F2) allows after the compressed root.
    fn schedules() -> Vec<Schedule> {
        vec![
            two_levels(),
            three_levels(false),
            three_levels(true),
            four_levels([false, false]),
            four_levels([true, false]),
            four_levels([true, true]),
        ]
    }

    /// The segments of every successor witness tile it: every element of every segment, from the
    /// address of the formulas over its ring degree, covers each entry before the padding exactly
    /// once. The rows are in the order of [`FoldGeometry::row_index`], slice $s$ of $\mathbf B$
    /// reads the elements $\[s m_B, (s + 1) m_B)$ of $\hat{\mathbf t}$, $\mathbf D$ one column
    /// per element of $\hat{\mathbf e}$, every digit of a chain is at a position below its
    /// stage's digits, and the quotient of the carrier row takes $k$ planes at $d_{car}$.
    #[test]
    fn the_layout_tiles_the_witness() {
        for schedule in schedules() {
            let plan = schedule.plan().unwrap();
            for (h, fold) in plan.folds.iter().enumerate() {
                let (g, o, lay) = (&fold.input, fold.outer(), &fold.layout);
                let mut covered = vec![0u8; lay.len];
                let mut cover = |at: usize, d: usize| {
                    for x in &mut covered[at..at + d] {
                        *x += 1;
                    }
                };
                for x in 0..g.block {
                    for u in 0..g.delta_com {
                        for v in 0..fold.delta_fold {
                            cover(fold.z_at(g.column(x, u), v), g.d_a);
                        }
                    }
                }
                for i in 0..g.blocks {
                    for y in 0..fold.natives() {
                        for l in 0..o.delta_open {
                            cover(fold.e_at(i, y, l), fold.d_d);
                            assert!(fold.partial_element(i, y, l) < fold.d_width);
                        }
                    }
                    for a in 0..g.n_a {
                        for y in 0..o.natives {
                            for u in 0..o.delta_open {
                                cover(fold.t_at(i, a, y, u), o.d_b);
                                let c = o.column(i, a, y, u);
                                assert!(c < o.width);
                                assert_eq!(o.slice_start(o.slice(i)) + c, o.element(i, a, y, u));
                            }
                        }
                    }
                }
                for (r, row) in lay.rows.iter().enumerate() {
                    for u in 0..fold.delta_quot {
                        cover(fold.quotient_at(r, u), row.planes * row.degree);
                    }
                }
                if let Some(chains) = fold.chains() {
                    for (path, chain) in Path::ALL.into_iter().zip(chains) {
                        for (j, stage) in chain.stages.iter().enumerate() {
                            for c in 0..stage.width {
                                cover(fold.chain_at(path, j, c * stage.degree), stage.degree);
                            }
                            for v in [0, stage.input - 1] {
                                for u in [0, compress::BITS - 1] {
                                    assert!(stage.digit(v, u) < stage.digits());
                                }
                            }
                        }
                    }
                    assert_eq!(
                        o.payload_len(),
                        compress::Chain::new(o.image_len()).unwrap().payload()
                    );
                }
                assert_eq!(fold.chains().is_some(), lay.chains.is_some());
                assert!(covered.iter().all(|c| *c == 1), "fold {h}");
                for (r, row) in lay.rows.iter().enumerate() {
                    assert_eq!(fold.row_index(row.row), r, "fold {h}");
                    let carrier = row.row == Row::Fold && g.subring().is_some();
                    assert_eq!(row.planes, if carrier { DEGREE } else { 1 }, "fold {h}");
                }
                let fold_degree = g.subring().unwrap_or(g.d_a);
                assert_eq!(lay.rows[0].degree, fold_degree, "fold {h}");
                assert_eq!(lay.relation_rows, lay.rows.len() + 1);
            }
        }
    }

    /// Addresses of Eqs. (346), (347) and (348) by hand, on the root of the two-level test
    /// schedule: $d_A = 128$, $n_A = 2$, $\delta_{com} = 8$, $\delta_f = 3$, $d_B = 32$ (four
    /// native blocks of an image), $d_D = 32$ with $d_{op} = k d_{car} = 64$ (two native blocks of
    /// a partial), $\delta_{open} = 8$, and the carrier row's quotient of 4 planes at $d_{car} =
    /// 16$ with $\delta_{quot} = 8$.
    #[test]
    fn the_addresses_are_those_of_the_paper() {
        let plan = two_levels().plan().unwrap();
        let fold = &plan.folds[0];
        let lay = &fold.layout;
        // Eq. (347): (delta_f (delta_com x + u_com) + u_fold) d_A.
        assert_eq!(
            fold.z_at(fold.input.column(3, 5), 2),
            (3 * (8 * 3 + 5) + 2) * 128
        );
        // Eq. (346) for the partials: ((j s + y) delta + u) d, j the partial, s = d_op / d_D.
        assert_eq!(fold.natives(), 2);
        assert_eq!(fold.e_at(5, 1, 6), lay.e + ((5 * 2 + 1) * 8 + 6) * 32);
        assert_eq!(fold.d_width, 8 * 2 * 8);
        // Eq. (346) for the images: j = (block, row), so j = 2 i + a, s = d_A / d_B = 4.
        assert_eq!(
            fold.t_at(3, 1, 1, 7),
            lay.t + (((3 * 2 + 1) * 4 + 1) * 8 + 7) * 32
        );
        // Block 5 is in the second slice of four blocks, and its row 0, native block 0, digit 0
        // is column (5 - 4) g_B of B, g_B = 2 * 4 * 8.
        assert_eq!(fold.outer().column(5, 0, 0, 0), 64);
        // Eq. (348) for the carrier row, after z, e and t: digit u, plane t, coefficient k at
        // (u p_r + t) d_r + k with p_r = 4 and d_r = 16.
        let carrier = lay.rows[0];
        assert_eq!((carrier.degree, carrier.planes), (16, 4));
        assert_eq!(carrier.offset, lay.t + 8 * 2 * 128 * 8);
        assert_eq!(
            fold.quotient_at(0, 2) + 3 * 16 + 5,
            carrier.offset + (2 * 4 + 3) * 16 + 5
        );
        // The first inner row's quotient follows the carrier's 8 digits of 4 planes.
        assert_eq!(lay.rows[1].offset, carrier.offset + 8 * 4 * 16);
    }

    fn refused(schedule: &Schedule, what: &str) -> bool {
        matches!(schedule.plan(), Err(Error::Parameter(m)) if m.contains(what))
    }

    /// The paper's family (F1) and (F2): packing exactly at the folds of levels 0 and 1, the
    /// evaluation trace after them, a compressed root, and compression that stops at most once.
    #[test]
    fn schedules_outside_the_family_are_refused() {
        for schedule in schedules() {
            assert!(schedule.check().is_ok());
        }
        let mut s = two_levels();
        s.levels[0].method = OpeningMethod::Trace;
        s.levels[0].family = D64;
        s.levels[0].d_d = 128;
        assert!(refused(&s, "(F1)"));
        let mut s = three_levels(false);
        s.levels[1].method = OpeningMethod::Trace;
        s.levels[1].family = D64;
        assert!(refused(&s, "level 1: the paper's family (F1)"));
        let mut s = four_levels([false, false]);
        s.levels[2].method = OpeningMethod::Packing { d_car: 16 };
        s.levels[2].family = D16;
        assert!(refused(&s, "level 2: the paper's family (F1)"));
        let mut s = two_levels();
        s.levels[0].compressed = false;
        assert!(refused(&s, "(F2) compresses the root"));
        let s = four_levels([false, true]);
        assert!(refused(&s, "level 2: compression resumes"));
        // (F1) is checked before the families: a trace at level 0 is refused whatever its family.
        let mut s = two_levels();
        s.levels[0].method = OpeningMethod::Trace;
        assert!(refused(&s, "(F1)"));
    }

    /// The geometry of a packing level (Eqs. (55) and (68)): $d_{car}$ a power of two from 4 with
    /// $k d_{car} \mid d_A$, $d_D \mid k d_{car}$ and the family at degree $d_{car}$.
    #[test]
    fn the_packing_geometry_is_checked() {
        let with = |change: &dyn Fn(&mut Level)| {
            let mut s = two_levels();
            change(&mut s.levels[0]);
            s
        };
        for d_car in [0, 2, 12, 64, 128] {
            let s = with(&|l| l.method = OpeningMethod::Packing { d_car });
            assert!(refused(&s, "d_car"), "d_car = {d_car}");
        }
        // d_D = 128 divides d_A but not d_op = 64.
        assert!(refused(
            &with(&|l| l.d_d = 128),
            "the width 64 of a partial"
        ));
        assert!(refused(&with(&|l| l.family = D64), "not at degree d_car"));
        // d_car = 32 (h_car = 1) with a family at 32 is fine, and doubles the partials.
        let s = with(&|l| {
            l.method = OpeningMethod::Packing { d_car: 32 };
            l.family = Family::new(32, 8, 4).unwrap();
        });
        let plan = s.plan().unwrap();
        assert_eq!(plan.folds[0].input.partial_width(), 128);
        assert_eq!(plan.folds[0].layout.rows[0].degree, 32);
        assert!(plan.degrees().contains(&32));
        // The trace's d_op is d_A, at the third fold.
        let plan = four_levels([false, false]).plan().unwrap();
        assert_eq!(plan.folds[2].input.partial_width(), 64);
        assert_eq!(plan.folds[1].input.partial_width(), 64);
        assert!(plan.degrees().contains(&16));
    }

    /// The certified envelope of Eq. (77) below $q/2$: the largest response digits on each side of
    /// the bound, at $b_z = b^\star = 16$ and at $b_z = b^\star = 64$.
    #[test]
    fn the_certified_envelope_stays_below_half_q() {
        assert_eq!(certified_envelope(16, 16, 8), Some(8 * 286_331_153));
        assert!(2 * 8 * 286_331_153 > u128::from(P32));
        for (b, accepted) in [(16u64, 7usize), (64, 5)] {
            let mut s = two_levels();
            s.levels[0].b_range = b;
            s.levels[0].b_fold = b;
            s.levels[0].fold_digits = accepted;
            assert!(s.plan().is_ok(), "b = {b}, {accepted} digits");
            s.levels[0].fold_digits = accepted + 1;
            assert!(refused(&s, "certified response envelope"), "b = {b}");
        }
        let mut s = two_levels();
        for digits in [0, 33, usize::MAX] {
            s.levels[0].fold_digits = digits;
            assert!(refused(&s, "response digits"), "{digits} digits");
        }
    }

    /// The root's base is a power of two from 2 to $2^{32}$.
    #[test]
    fn the_base_is_bounded() {
        let mut s = two_levels();
        for base in [2, 1 << 32] {
            s.base = base;
            assert!(s.plan().is_ok(), "base {base}");
        }
        for base in [0, 1, 3, 12, (1 << 32) + 2, 1 << 33, u64::MAX] {
            s.base = base;
            assert!(refused(&s, "commitment base"), "base {base}");
        }
    }

    /// A compressed level's images have at most 2048 residues (8 KiB, Table 10), and its payloads
    /// are 32 residues.
    #[test]
    fn compressed_images_are_at_most_8_kib() {
        let plan = two_levels().plan().unwrap();
        let fold = &plan.folds[0];
        assert_eq!(
            (fold.outer().payload_len(), fold.opening_payload_len()),
            (32, 32)
        );
        // The root's outer image: 2 slices of n_B rows of degree 32, the opening image n_D rows.
        let mut s = two_levels();
        s.levels[0].n_b = 32;
        assert!(s.plan().is_ok());
        s.levels[0].n_b = 33;
        assert!(refused(&s, "is not in [1, 2048]"));
        let mut s = two_levels();
        s.levels[0].n_d = 64;
        assert!(s.plan().is_ok());
        s.levels[0].n_d = 65;
        assert!(refused(&s, "is not in [1, 2048]"));
        // The second level's outer image: 1 slice of n_B rows of degree 64, fine once compression
        // has stopped there.
        let mut s = three_levels(true);
        s.levels[1].n_b = 32;
        assert!(s.plan().is_ok());
        s.levels[1].n_b = 33;
        assert!(refused(&s, "level 1: a compressed image of 2112 residues"));
        s.levels[1].compressed = false;
        assert!(s.plan().is_ok());
    }

    /// Sizes that do not fit `usize` or `isize`, too many rows and responses whose sums could
    /// leave `i64` are refused before anything is allocated, and the terminal's bound is below
    /// $q/2$.
    #[test]
    fn overflows_are_refused() {
        let mut s = two_levels();
        s.levels[0].n_a = usize::MAX / 4;
        assert!(refused(&s, "does not fit usize"));
        let mut s = three_levels(false);
        s.levels[1].n_b = 1 << 16;
        assert!(refused(&s, "more than 2^16 rows"));
        // 2^33 blocks of challenges of l1 norm 16 on digits of 2^31: 2^68, beyond 2^63. Where
        // `usize` has 32 bits, the 2^40 entries do not fit `isize`, which is refused first.
        let mut s = two_levels();
        s.variables = 40;
        s.base = 1 << 32;
        s.levels[0].block = 1;
        let reason = if usize::BITS == 64 {
            "could leave i64"
        } else {
            "do not fit isize"
        };
        assert!(refused(&s, reason));
        s.variables = usize::BITS as usize - 1;
        assert!(refused(&s, "do not fit isize"));
        let mut s = two_levels();
        s.terminal.bound = (P32 - 1) / 2;
        assert!(s.plan().is_ok());
        s.terminal.bound = P32.div_ceil(2);
        assert!(refused(&s, "below q/2"));
    }
}
