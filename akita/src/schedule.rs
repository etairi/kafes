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
//! **What this version supports.** One opening group with one claim, the evaluation-trace
//! opening at every level (with the tensor reduction, as $k = 4$), the quotient lift at every
//! level, the coefficient route, and payloads sent without compression ($L_F = L_H = 0$). The
//! paper's analysed policy (its Eq. (127)) puts direct coefficient packing at levels 0 and 1 and
//! compresses the root, which are not implemented yet. Every count of ring elements is a power
//! of two, so that blocks and slices are never partial.
//!
//! **Geometry** ([`Geometry`], [`FoldGeometry`]). With $k = 4$, a vector of $2^\ell$ entries packs
//! into $N = 2^\ell / d_A$ elements of $\mathcal R_{q,d_A}$ (groups of $k$ entries form elements of
//! $E$, and $d_A/k$ of those form one ring element by $\psi$), in $B = N/M$ blocks of $M$. A
//! full-field source (the root) is decomposed in base $b$ into $\delta_{com} = \lceil \log_b q
//! \rceil$ digits, so $\mathbf A$ has $m_A = M \delta_{com}$ columns, and a digit source (every
//! later level) is used as it is, $m_A = M$. One block contributes $g_B = n_A (d_A/d_B) \delta_{open}$
//! elements of $\mathcal R_{q,d_B}$ to the outer commitment, and $\mathbf B$ has $m_B = (B/S_B)
//! g_B$ columns. The partial evaluations take $m_D = B (d_A/d_D) \delta_{open}$ columns of
//! $\mathbf D$. The successor witness is laid out by [`Layout`].

use crate::challenges::Family;
use crate::field::{DEGREE, P32};
use crate::{Error, Result};
use kafes_math::decompose::num_digits;

/// The largest ring degree of a relation row: its quotient lives in the ring of twice the degree,
/// and kafes-math's rings go to 4096.
pub(crate) const MAX_ROW_DEGREE: usize = 2048;

/// The parameters of one nonterminal fold and of the commitment it opens.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Level {
    /// $d_A$, the ring degree of the inner commitment $\mathbf A$, of the fold challenges and of
    /// the response: a power of two from 8 to 2048.
    pub d_a: usize,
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
    /// The family of the fold challenges, at ring degree $d_A$.
    pub family: Family,
    /// $b_z$, the base of the response digits.
    pub b_fold: u64,
    /// $\delta_f$, the digits of each response coefficient.
    pub fold_digits: usize,
    /// $d_D$, the ring degree of the opening commitment $\mathbf D$, a power of two dividing $d_A$.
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
}

/// The parameters of the terminal (paper, Section 8.2): the inner commitment $\mathbf A_{term}$
/// of the last successor witness, its blocks, the fold challenges and the bound on the revealed
/// response.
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
    /// The bound on $\lVert z \rVert_\infty$ that the verifier checks on the revealed response.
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
/// one claim, the evaluation-trace opening and the quotient lift at every level, and payloads
/// sent without compression. With $k = 4$, a vector of $2^\ell$ entries packs into $2^\ell /
/// d_A$ ring elements of degree $d_A$, in blocks of $M$, so $2^\ell$ must be a multiple of
/// $d_A M$. [`Schedule::check`] lists the other conditions.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Schedule {
    /// $\ell_0$: the root polynomial has $2^{\ell_0}$ evaluations over $\mathbb F_q$.
    pub variables: usize,
    /// $b$, the base in which the root commitment decomposes the packed coefficients.
    pub base: u64,
    /// The folds, at least one.
    pub levels: Vec<Level>,
    /// The terminal.
    pub terminal: Terminal,
}

/// The outer commitment of a [`Geometry`]: $\mathbf B$ on the digits of the inner images.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Outer {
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
    /// The outer commitment, `None` at the terminal.
    pub(crate) outer: Option<Outer>,
}

impl Geometry {
    /// The variables of the packing axis, $\log_2(d_A/k)$, the lowest of a point.
    pub(crate) fn pack_variables(&self) -> usize {
        (self.d_a / DEGREE).trailing_zeros() as usize
    }

    /// The variables of the position in a block, $\log_2 M$.
    pub(crate) fn position_variables(&self) -> usize {
        self.block.trailing_zeros() as usize
    }
}

/// The kinds of ring rows of one fold's relation, in the paper's order (Fig. 5): the fold
/// evaluation, the $n_A$ inner rows, the $S_B n_B$ outer rows (by slice, then row), the $n_D$
/// opening rows. The scalar row follows them and has no quotient.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Row {
    /// $\sum_i c_i e_i = \mathbf a^\top \mathbf G \mathbf z$ in $\mathcal R_{q,d_A}$ (Eq. (103)).
    Fold,
    /// Row $a$ of $\sum_i c_i \mathbf t_i = \mathbf A \mathbf z$ in $\mathcal R_{q,d_A}$ (Eq. (104)).
    Inner(usize),
    /// Row $\rho$ of $\mathbf B \mathbf x_{B,s} = \mathbf u_s$ in $\mathcal R_{q,d_B}$, slice $s$
    /// (Eq. (105)).
    Outer(usize, usize),
    /// Row $\rho$ of $\mathbf D \hat{\mathbf e} = \mathbf v$ in $\mathcal R_{q,d_D}$ (Eq. (106)).
    Opening(usize),
}

/// The successor witness $w^{(h+1)} = \hat{\mathbf z} \Vert \hat{\mathbf e} \Vert \hat{\mathbf t}
/// \Vert \hat{\mathbf Q}$ of one fold (paper, Eq. (76) without compression, App. L.2), padded with
/// zeros to $2^{\mu'}$ entries:
/// - $\hat{\mathbf z}$ at 0: column $j < m_A$, digit $v < \delta_f$, coefficient $k < d_A$ at
///   $(j \delta_f + v) d_A + k$ (Eq. (347), $j = \delta_{com} x + u_{com}$).
/// - $\hat{\mathbf e}$: partial $i$, native block $y < d_A/d_D$, digit $\ell < \delta_{open}$,
///   coefficient $k < d_D$ at $((i (d_A/d_D) + y) \delta_{open} + \ell) d_D + k$ (Eq. (346)).
/// - $\hat{\mathbf t}$: block $i$, row $a$, native block $y < d_A/d_B$, digit $u$, coefficient
///   $k < d_B$ at $(((i n_A + a)(d_A/d_B) + y) \delta_{open} + u) d_B + k$ (Eq. (346), which is
///   the order of the outer commitment's input, App. L.1).
/// - $\hat{\mathbf Q}$: row by row in the order of [`Row`], digit $u < \delta_{quot}$ and
///   coefficient $k < d_r$ of row $r$ at $u d_r + k$ (Eq. (348)).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Layout {
    /// The offset of $\hat{\mathbf e}$.
    pub(crate) e: usize,
    /// The offset of $\hat{\mathbf t}$.
    pub(crate) t: usize,
    /// The ring rows with their degrees and the offsets of their quotient digits.
    pub(crate) rows: Vec<(Row, usize, usize)>,
    /// The entries before the zero padding.
    pub(crate) len: usize,
    /// $\mu' = \lceil \log_2 \mathit{len} \rceil$.
    pub(crate) variables: usize,
    /// $n_{rel}$, the ring rows and the scalar row.
    pub(crate) relation_rows: usize,
    /// $s_{rel} = \lceil \log_2 n_{rel} \rceil$.
    pub(crate) row_variables: usize,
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
    /// $m_D = B (d_A/d_D) \delta_{open}$.
    pub(crate) d_width: usize,
    /// The base of the quotient digits.
    pub(crate) b_quot: u64,
    /// $\delta_{quot} = \lceil \log_{b_{quot}} q \rceil$.
    pub(crate) delta_quot: usize,
    /// $b^\star$.
    pub(crate) b_range: u64,
    /// $N_{try}$.
    pub(crate) nonces: u32,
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
    pub(crate) fn degrees(&self) -> Vec<usize> {
        let mut out = Vec::new();
        for f in &self.folds {
            let outer = f.outer();
            out.extend([f.input.d_a, outer.d_b, f.d_d]);
        }
        out.push(self.terminal.input.d_a);
        out.sort_unstable();
        out.dedup();
        out
    }
}

/// $\lceil \log_2 n \rceil$ for $n \ge 1$.
fn ceil_log2(n: usize) -> usize {
    n.next_power_of_two().trailing_zeros() as usize
}

/// Whether `d` is a power of two in $\[8, 2048\]$, a degree that the trace packing ($k = 4$ divides
/// $d/2$) and the quotients (rings of degree $2d$) take.
fn packing_degree(d: usize) -> bool {
    d.is_power_of_two() && (2 * DEGREE..=MAX_ROW_DEGREE).contains(&d)
}

/// Whether `b` is a power of two from 2 to $b^\star$.
fn digit_base(b: u64, b_range: u64) -> bool {
    b.is_power_of_two() && (2..=b_range).contains(&b)
}

impl Schedule {
    /// The bytes that bind the schedule in the transcript: every parameter as a little-endian
    /// 64-bit word, in the order of the fields, a family as its degree, $n_1$ and $n_2$.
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
            words.extend([
                l.d_a as u64,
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
            ]);
        }
        let t = &self.terminal;
        words.extend([t.d_a as u64, t.n_a as u64, t.block as u64]);
        words.extend(family(&t.family));
        words.extend([t.bound, u64::from(t.nonces)]);
        words.iter().flat_map(|w| w.to_le_bytes()).collect()
    }

    /// Checks that this version can run the schedule.
    ///
    /// # Errors
    /// [`Error::Parameter`] for a schedule that this version cannot run, named by the message:
    /// no fold, a ring degree that is not a power of two in range or does not divide $d_A$, a
    /// vector too short for its blocks, a family at another degree than $d_A$, a base that is
    /// not a power of two at most $b^\star$, a $b^\star$ outside $\lbrace 4, \dots, 64 \rbrace$, a
    /// zero rank or count, a terminal bound not below $q/2$.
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
        if self.base < 2 {
            return err(format!("a commitment base of {} is below 2", self.base));
        }
        let mut variables = self.variables;
        let mut folds = Vec::with_capacity(self.levels.len());
        let mut setup = 0usize;
        for (h, l) in self.levels.iter().enumerate() {
            let what = |m: &str| format!("level {h}: {m}");
            if !packing_degree(l.d_a) {
                return err(what("d_A is not a power of two in [8, 2048]"));
            }
            for (name, d) in [("d_B", l.d_b), ("d_D", l.d_d)] {
                if !d.is_power_of_two() || d < 2 || !l.d_a.is_multiple_of(d) {
                    return err(what(&format!(
                        "{name} = {d} is not a power of two dividing d_A"
                    )));
                }
            }
            if l.family.degree() != l.d_a {
                return err(what("the challenge family is not at degree d_A"));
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
            if l.n_a == 0 || l.n_b == 0 || l.n_d == 0 || l.fold_digits == 0 || l.nonces == 0 {
                return err(what("a rank, the response digits or the nonces are zero"));
            }
            let base = (h == 0).then_some(self.base);
            let input = geometry(variables, l.d_a, l.n_a, l.block, base)
                .map_err(|m| Error::Parameter(what(&m)))?;
            if !l.slices.is_power_of_two() || l.slices > input.blocks {
                return err(what(
                    "S_B is not a power of two at most the number of blocks",
                ));
            }
            let delta_open = num_digits(P32, l.b_open)?;
            let per_block = l.n_a * (l.d_a / l.d_b) * delta_open;
            let slice_blocks = input.blocks / l.slices;
            let outer = Outer {
                b_open: l.b_open,
                delta_open,
                d_b: l.d_b,
                n_b: l.n_b,
                slices: l.slices,
                per_block,
                slice_blocks,
                width: slice_blocks * per_block,
            };
            let input = Geometry {
                outer: Some(outer.clone()),
                ..input
            };
            let delta_quot = num_digits(P32, l.b_quot)?;
            let d_width = input.blocks * (l.d_a / l.d_d) * delta_open;
            // The successor witness.
            let z_len = input.width * l.fold_digits * l.d_a;
            let e_len = input.blocks * l.d_a * delta_open;
            let t_len = input.blocks * l.n_a * l.d_a * delta_open;
            let mut rows = vec![(Row::Fold, l.d_a)];
            rows.extend((0..l.n_a).map(|a| (Row::Inner(a), l.d_a)));
            for s in 0..l.slices {
                rows.extend((0..l.n_b).map(|r| (Row::Outer(s, r), l.d_b)));
            }
            rows.extend((0..l.n_d).map(|r| (Row::Opening(r), l.d_d)));
            let mut offset = z_len + e_len + t_len;
            let rows: Vec<(Row, usize, usize)> = rows
                .into_iter()
                .map(|(row, d)| {
                    let at = offset;
                    offset += delta_quot * d;
                    (row, d, at)
                })
                .collect();
            let relation_rows = rows.len() + 1;
            let layout = Layout {
                e: z_len,
                t: z_len + e_len,
                rows,
                len: offset,
                variables: ceil_log2(offset),
                relation_rows,
                row_variables: ceil_log2(relation_rows),
            };
            setup = setup
                .max(l.n_a * input.width * l.d_a)
                .max(l.n_b * outer.width * l.d_b)
                .max(l.n_d * d_width * l.d_d);
            variables = layout.variables;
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
        if t.bound >= P32 / 2 {
            return err(what("the response bound is not below q/2"));
        }
        let input = geometry(variables, t.d_a, t.n_a, t.block, None)
            .map_err(|m| Error::Parameter(what(&m)))?;
        setup = setup.max(t.n_a * input.width * t.d_a);
        Ok(Plan {
            schedule: self.clone(),
            folds,
            terminal: TerminalGeometry {
                input,
                family: t.family,
                bound: t.bound,
                nonces: t.nonces,
            },
            setup_len: setup.next_power_of_two(),
        })
    }
}

/// The geometry of a commitment to $2^\ell$ entries (without its outer commitment), or the reason
/// it does not exist.
fn geometry(
    variables: usize,
    d_a: usize,
    n_a: usize,
    block: usize,
    base: Option<u64>,
) -> core::result::Result<Geometry, String> {
    if !block.is_power_of_two() {
        return Err(format!(
            "a block of {block} ring elements is not a power of two"
        ));
    }
    let need = d_a.trailing_zeros() as usize + block.trailing_zeros() as usize;
    if variables >= usize::BITS as usize - 1 || variables < need {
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
        width: block * delta_com,
        outer: None,
    })
}
