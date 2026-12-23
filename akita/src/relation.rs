//! The relation of one fold on its successor witness (paper, Section 7, Fig. 5), its quotient
//! lift (Eqs. (111) and (112)) and the batched row of the fused sum-check (Eq. (123)).
//!
//! **Rows** (in the order of `crate::schedule::Row`), each over its own ring and read on the
//! witness of `crate::schedule::Layout`:
//! 1. Fold evaluation in $\mathcal R_{q,d_A}$ (Eq. (103)): $\sum_i c_i e_i - \sum_x a_x \sum_u b^u
//!    z_{x\delta_{com} + u} = 0$, with $e_i = \sum_\ell b_1^\ell \hat e_{i,\ell}$ and $z_j = \sum_v
//!    b_z^v \hat z_{j,v}$, $a_x = \widetilde{eq}(\rho_{pos}, x)$ embedded in $\mathcal
//!    R_{q,d_A}^H$.
//! 2. Inner consistency, $n_A$ rows in $\mathcal R_{q,d_A}$ (Eq. (104)): $\sum_j \mathbf A\[a\]\[j\]
//!    z_j - \sum_i c_i t_{i,a} = 0$, with $t_{i,a} = \sum_u b_1^u \hat t_{i,a,u}$.
//! 3. Outer consistency, $n_B$ rows per slice in $\mathcal R_{q,d_B}$ (Eq. (105)): $\mathbf B
//!    \mathbf x_{B,s} = \mathbf u_s$, the input $\mathbf x_{B,s}$ read from $\hat{\mathbf t}$.
//! 4. Opening consistency, $n_D$ rows in $\mathcal R_{q,d_D}$ (Eq. (106)): $\mathbf D \hat{\mathbf
//!    e} = \mathbf v$.
//! 5. At a compressed level, the chains (Eq. (47), `crate::compress`): the targets $\mathbf u_s$
//!    of the outer rows and $\mathbf v$ of the opening rows become the recompositions $\sum_u 2^u
//!    \xi_{v + s_0 u}$ of the first digits of their chains, and each chain adds the rows of
//!    $\mathbf K_1 \hat{\boldsymbol\xi}_1 = \mathbf G \hat{\boldsymbol\xi}_2$ in $\mathcal
//!    R_{q,d_1}$ and of $\mathbf K_2 \hat{\boldsymbol\xi}_2 = \mathbf p$ in $\mathcal R_{q,d_2}$,
//!    with the payload $\mathbf p$ as the only public target of its path.
//! 6. The scalar row, over $E$ (Eq. (101) with one claim): $\theta \sum_{i,\ell,\nu}
//!    \chi_{blk}(i) b_1^\ell T_{\rho_{pack}}(X^\nu) \hat e_{i,\ell,\nu} = T$, the value that the
//!    tensor reduction left.
//!
//! **Normal form and quotients.** Every ring row is $\sum_c A_c(X) W_c(X) - Y(X)$ with public
//! multipliers $A_c$ of degree below $d_r$ and witness polynomials $W_c$ that read one witness
//! entry per coefficient (Eqs. (108) to (110)). In row 1 the occurrences are $(i, \ell)$ with
//! $A = b_1^\ell c_i$ and $W$ the digit plane $\ell$ of $e_i$ across its native blocks, and
//! $(x, u, v)$ with $A = -b^u b_z^v a_x$ and $W = \hat z_{x\delta_{com} + u, v}$. In row 2 they
//! are $(j, v)$ with $A = b_z^v \mathbf A\[a\]\[j\]$, and $(i, u)$ with $A = -b_1^u c_i$ and $W$
//! the digit plane $u$ of $t_{i,a}$. Rows 3 and 4 and the rows of the chains have one occurrence
//! per column, and the recompositions of the chains' digits enter as $Y$ does, with the weights
//! $-2^u$. Summed over the digits, the unreduced products are those of the recomposed elements,
//! and the recompositions are of degree below $d_r$, so the prover computes
//! $P = \sum_c A_c W_c$ in $\mathbb Z_q\[X\]$ by exact products in the ring of degree $2 d_r$, and
//! the quotient of Eq. (111), $P - Y = (X^{d_r} + 1) Q$, is the upper half of $P$ (the lower half
//! minus $Y$ equals it when the row holds). At $\alpha$ the row becomes the field identity of
//! Eq. (112), whose weight on a witness entry at position $j$ of $W_c$ is $A_c(\alpha) \alpha^j$,
//! and on quotient digit $u$, coefficient $k$ is $-(\alpha^{d_r} + 1) b_q^u \alpha^k$.
//!
//! **Batched row** (Eq. (123)). With $\omega_r = \widetilde{eq}(\tau_1, r)$ over the rows,
//! $m(x) = \sum_r \omega_r M(\alpha)\[r, x\]$ and $V = \sum_r \omega_r y_r(\alpha)$. Both sides
//! build the whole vector $m$ ([`Public::weights`]): the verifier's work is linear in the witness
//! and in the matrices, the brute-force evaluation that the paper's App. B and C replace by a
//! structured one.

use crate::commit;
use crate::compress::{self, ChainWitness};
use crate::ctx::Ctx;
use crate::field::{DEGREE, E};
use crate::mle;
use crate::schedule::{FoldGeometry, Path, Row};
use crate::{Error, Result};
use kafes_math::decompose::g_inv_rows;
use kafes_math::par::prelude::*;
use kafes_math::{Fqk, Poly, Ring, Subfield};

/// The public data of one fold's relation (module documentation).
#[derive(Clone, Debug)]
pub(crate) struct Public<'a> {
    /// The fold.
    pub(crate) fold: &'a FoldGeometry,
    /// $\mathbf A$, $n_A \times m_A$ at $d_A$.
    pub(crate) a: &'a [Vec<Poly>],
    /// $\mathbf B$, $n_B \times m_B$ at $d_B$.
    pub(crate) b: &'a [Vec<Poly>],
    /// $\mathbf D$, $n_D \times m_D$ at $d_D$.
    pub(crate) d: &'a [Vec<Poly>],
    /// The fold challenges $c_i$, one per block, $d_A$ signed coefficients each.
    pub(crate) challenges: &'a [Vec<i64>],
    /// $\widetilde{eq}(\rho_{pos}, x)$ for $x < M$.
    pub(crate) positions: &'a [E],
    /// $\chi_{blk}(i) = \widetilde{eq}(\rho_{blk}, i)$ for $i < B$.
    pub(crate) blocks: &'a [E],
    /// $T_{\rho_{pack}}(X^\nu)$ for $\nu < d_A$.
    pub(crate) trace: &'a [E],
    /// $\theta$.
    pub(crate) theta: E,
    /// The payload of the commitment that the fold opens: $\mathbf u$, or its chain's.
    pub(crate) commitment: &'a [u64],
    /// The opening payload: $\mathbf v = \mathbf D \hat{\mathbf e}$, or its chain's.
    pub(crate) opening: &'a [u64],
    /// The target $T$ of the scalar row.
    pub(crate) target: E,
    /// At a compressed level, the maps $\mathbf K_j$ of both chains (`ChainMaps`).
    pub(crate) chains: Option<&'a ChainMaps>,
}

/// The maps of the two chains of a compressed fold, by path (`crate::schedule::Path::ALL`) and
/// stage: $(\mathbf F_1, \mathbf F_2)$ and $(\mathbf H_1, \mathbf H_2)$.
pub(crate) type ChainMaps = [[Vec<Vec<Poly>>; 2]; 2];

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

/// $\sum_k p_k \alpha^k$ for residues $p_k$ and the powers of $\alpha$.
pub(crate) fn at_residues(field: &Fqk<DEGREE>, alpha: &[E], p: &[u64]) -> E {
    p.iter().zip(alpha).fold(field.zero(), |acc, (c, a)| {
        if *c == 0 {
            acc
        } else {
            field.add(&acc, &field.scale(a, *c))
        }
    })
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

/// The values at $\alpha$ of the entries of a matrix.
fn matrix_at(field: &Fqk<DEGREE>, alpha: &[E], m: &[Vec<Poly>]) -> Vec<Vec<E>> {
    m.iter()
        .map(|row| {
            row.par_iter()
                .map(|p| at_residues(field, alpha, &p.0))
                .collect()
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
                for (chain, maps) in chains.iter().zip(maps) {
                    for (stage, m) in chain.stages.iter().zip(maps) {
                        shape("the rows of a chain's map", m.len(), stage.rank)?;
                        for row in m {
                            shape("a row of a chain's map", row.len(), stage.width)?;
                        }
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
        for c in self.challenges {
            shape("a challenge", c.len(), g.d_a)?;
        }
        shape("position weights", self.positions.len(), g.block)?;
        shape("block weights", self.blocks.len(), g.blocks)?;
        shape("trace weights", self.trace.len(), g.d_a)?;
        shape("row weights", tau1.len(), f.layout.row_variables)?;
        for (name, m, rows, cols) in [
            ("A", self.a, g.n_a, g.width),
            ("B", self.b, o.n_b, o.width),
            ("D", self.d, f.n_d, f.d_width),
        ] {
            shape(&format!("the rows of {name}"), m.len(), rows)?;
            for row in m {
                shape(&format!("a row of {name}"), row.len(), cols)?;
            }
        }
        Ok(())
    }

    /// The batched row $m$ ($2^{\mu'}$ entries) and its target $V$ at $\alpha$ and $\tau_1$
    /// (module documentation), `sub` the subfield of $\mathcal R_{q,d_A}$. Every weight is placed
    /// at the witness address of its entry (`crate::schedule::Layout`).
    ///
    /// # Errors
    /// [`Error::Shape`] if a payload, the challenges, the weights of the point, $\tau_1$ or a
    /// matrix has another length than the fold's ([`Public::check`]).
    pub(crate) fn weights(
        &self,
        field: &Fqk<DEGREE>,
        sub: &Subfield<DEGREE>,
        alpha: &E,
        tau1: &[E],
    ) -> Result<(Vec<E>, E)> {
        self.check(tau1)?;
        let f = self.fold;
        let g = &f.input;
        let o = f.outer();
        let lay = &f.layout;
        let (d_a, d_b, d_d) = (g.d_a, o.d_b, f.d_d);
        let omega = mle::eq_table(field, tau1);
        let row = |r: Row| omega[f.row_index(r)];
        let scalar_row = lay.rows.len();
        let top = lay.rows.iter().map(|(_, d_r, _)| *d_r).max().unwrap_or(d_a);
        let apow = powers(field, alpha, top.max(d_a) + 1);
        let c_at: Vec<E> = self
            .challenges
            .iter()
            .map(|c| at_signed(field, &apow, c))
            .collect();
        let b_com = base_powers(field, g.base.unwrap_or(1), g.delta_com);
        let b_z = base_powers(field, f.b_fold, f.delta_fold);
        let b_1 = base_powers(field, o.b_open, o.delta_open);
        let b_q = base_powers(field, f.b_quot, f.delta_quot);
        let mut m = vec![field.zero(); 1 << lay.variables];

        // z-hat: digit v of column j = (x, u) of the response, by position x.
        let a_at = matrix_at(field, &apow, self.a);
        let positions_at: Vec<E> = self
            .positions
            .iter()
            .map(|p| at_residues(field, &apow, &sub.embed(p).0))
            .collect();
        let fold_weight = row(Row::Fold);
        let inner: Vec<E> = (0..g.n_a).map(|a| row(Row::Inner(a))).collect();
        let per_position = g.delta_com * f.delta_fold * d_a;
        m[f.z_at(0, 0)..f.z_at(g.width, 0)]
            .par_chunks_mut(per_position)
            .enumerate()
            .for_each(|(x, out)| {
                let first = f.z_at(g.column(x, 0), 0);
                let fold = field.mul(&fold_weight, &positions_at[x]);
                for (u, bu) in b_com.iter().enumerate() {
                    let j = g.column(x, u);
                    let mut col = field.neg(&field.mul(&fold, bu));
                    for (w, a_row) in inner.iter().zip(&a_at) {
                        col = field.add(&col, &field.mul(w, &a_row[j]));
                    }
                    for (v, bv) in b_z.iter().enumerate() {
                        let at = f.z_at(j, v) - first;
                        let cv = field.mul(&col, bv);
                        for (slot, power) in out[at..at + d_a].iter_mut().zip(&apow) {
                            *slot = field.mul(&cv, power);
                        }
                    }
                }
            });

        // e-hat: digit l of native block y of partial i, by partial.
        let d_at = matrix_at(field, &apow, self.d);
        let opening: Vec<E> = (0..f.n_d).map(|r| row(Row::Opening(r))).collect();
        let d_sum: Vec<E> = (0..f.d_width)
            .map(|j| {
                opening
                    .iter()
                    .zip(&d_at)
                    .fold(field.zero(), |acc, (w, d_row)| {
                        field.add(&acc, &field.mul(w, &d_row[j]))
                    })
            })
            .collect();
        let scalar = field.mul(&omega[scalar_row], &self.theta);
        let per_partial = f.natives() * o.delta_open * d_d;
        m[f.e_at(0, 0, 0)..f.e_at(g.blocks, 0, 0)]
            .par_chunks_mut(per_partial)
            .enumerate()
            .for_each(|(i, out)| {
                let first = f.e_at(i, 0, 0);
                let fold = field.mul(&fold_weight, &c_at[i]);
                let chi = field.mul(&scalar, &self.blocks[i]);
                for y in 0..f.natives() {
                    for (l, bl) in b_1.iter().enumerate() {
                        let at = f.e_at(i, y, l) - first;
                        let column = f.partial_element(i, y, l);
                        let fold_l = field.mul(&fold, bl);
                        let chi_l = field.mul(&chi, bl);
                        for (k, slot) in out[at..at + d_d].iter_mut().enumerate() {
                            // Coefficient nu of the partial: native block y, coefficient k.
                            let nu = y * d_d + k;
                            let mut w = field.mul(&fold_l, &apow[nu]);
                            w = field.add(&w, &field.mul(&d_sum[column], &apow[k]));
                            w = field.add(&w, &field.mul(&chi_l, &self.trace[nu]));
                            *slot = w;
                        }
                    }
                }
            });

        // t-hat: digit u of native block y of row a of the image of block i, by block.
        let b_at = matrix_at(field, &apow, self.b);
        m[f.t_at(0, 0, 0, 0)..f.t_at(g.blocks, 0, 0, 0)]
            .par_chunks_mut(o.per_block * d_b)
            .enumerate()
            .for_each(|(i, out)| {
                let first = f.t_at(i, 0, 0, 0);
                let s = o.slice(i);
                for (a, w_inner) in inner.iter().enumerate() {
                    let inner_i = field.neg(&field.mul(w_inner, &c_at[i]));
                    for y in 0..o.natives {
                        for (u, bu) in b_1.iter().enumerate() {
                            let at = f.t_at(i, a, y, u) - first;
                            let column = o.column(i, a, y, u);
                            let mut b_sum = field.zero();
                            for (r, b_row) in b_at.iter().enumerate() {
                                let w = row(Row::Outer(s, r));
                                b_sum = field.add(&b_sum, &field.mul(&w, &b_row[column]));
                            }
                            let inner_u = field.mul(&inner_i, bu);
                            for (k, slot) in out[at..at + d_b].iter_mut().enumerate() {
                                // Coefficient y d_B + k of the image row: native block y.
                                *slot = field.add(
                                    &field.mul(&inner_u, &apow[y * d_b + k]),
                                    &field.mul(&b_sum, &apow[k]),
                                );
                            }
                        }
                    }
                }
            });

        // The quotient digits of every ring row.
        for (r, (_, d_r, _)) in lay.rows.iter().enumerate() {
            let lift = field.add(&apow[*d_r], &field.one());
            let w = field.neg(&field.mul(&omega[r], &lift));
            for (u, bq) in b_q.iter().enumerate() {
                let at = f.quotient_at(r, u);
                let wu = field.mul(&w, bq);
                for (slot, power) in m[at..at + d_r].iter_mut().zip(&apow) {
                    *slot = field.mul(&wu, power);
                }
            }
        }

        // The targets: T, and the payloads, as the outer and opening rows' targets or, at a
        // compressed level, as the targets of the chains' last rows.
        let mut target = field.mul(&omega[scalar_row], &self.target);
        match (f.chains(), self.chains) {
            (Some(chains), Some(maps)) => {
                let chained = self.chain_weights(field, &apow, &omega, &mut m, chains, maps);
                target = field.add(&target, &chained);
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
        Ok((m, target))
    }

    /// The weights of the chains of a compressed fold (module documentation, row 5), added to
    /// `m`, and the targets of their last rows, for the row weights `omega` and the payloads
    /// `payloads` by path: the recomposition of the first digits in the outer and opening rows,
    /// the maps of both stages, and the recomposition of the second digits in the first stage's
    /// rows.
    fn chain_weights(
        &self,
        field: &Fqk<DEGREE>,
        apow: &[E],
        omega: &[E],
        m: &mut [E],
        chains: [&compress::Chain; 2],
        maps: &ChainMaps,
    ) -> E {
        let f = self.fold;
        let o = f.outer();
        let row = |r: Row| omega[f.row_index(r)];
        let two = base_powers(field, 2, compress::BITS);
        let add = |m: &mut [E], at: usize, w: &E| m[at] = field.add(&m[at], w);
        // The rows whose targets the first digits recompose, by path: (element of the image, its
        // degree, the row's weight).
        let mut targets: [Vec<(usize, usize, E)>; 2] = [Vec::new(), Vec::new()];
        for s in 0..o.slices {
            for r in 0..o.n_b {
                targets[0].push((o.image_element(s, r), o.d_b, row(Row::Outer(s, r))));
            }
        }
        for r in 0..f.n_d {
            targets[1].push((r, f.d_d, row(Row::Opening(r))));
        }
        for ((path, chain), rows) in Path::ALL.into_iter().zip(chains).zip(&targets) {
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
        let payloads = [self.commitment, self.opening];
        let mut target = field.zero();
        for ((path, chain), (maps, payload)) in Path::ALL
            .into_iter()
            .zip(chains)
            .zip(maps.iter().zip(payloads))
        {
            for (j, (stage, map)) in chain.stages.iter().zip(maps).enumerate() {
                let d_j = stage.degree;
                for (r, map_row) in matrix_at(field, apow, map).iter().enumerate() {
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
                    } else {
                        let y = at_residues(field, apow, &payload[r * d_j..(r + 1) * d_j]);
                        target = field.add(&target, &field.mul(&w, &y));
                    }
                }
            }
        }
        target
    }
}

/// The prover's elements of one fold, recomposed or as digits: the response, the partial
/// evaluations and their digits, the inner images and their digits.
pub(crate) struct Private<'a> {
    /// $\mathbf z$, $m_A$ elements of $d_A$ signed coefficients.
    pub(crate) response: &'a [i64],
    /// The partial evaluations $e_i$.
    pub(crate) partials: &'a [Poly],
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

/// The quotients $Q_r$ of every ring row (module documentation), $d_r$ residues each, in the
/// order of the rows.
///
/// # Errors
/// Arithmetic errors (none for inputs of the fold's shapes).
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
    let sub = ctx.subfield(d_a)?;
    let zq = ctx.zq();
    let high = |p: Poly, d: usize| p.0[d..2 * d].to_vec();
    let z = commit::polys(ring, private.response)?;
    let challenges: Vec<Poly> = public
        .challenges
        .iter()
        .map(|c| Ok(ring.from_i64(c)?))
        .collect::<Result<_>>()?;
    let mut out = Vec::with_capacity(f.layout.rows.len());

    // The fold row: sum_i c_i e_i - sum_x a_x (G z)_x.
    let ring2 = ctx.ring(2 * d_a)?;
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
    let positions: Vec<Poly> = public.positions.iter().map(|p| sub.embed(p)).collect();
    let left = unreduced(ring2, &challenges, private.partials)?;
    let right = unreduced(ring2, &positions, &gz)?;
    out.push(high(ring2.sub(&left, &right)?, d_a));

    // The inner rows: sum_j A[a][j] z_j - sum_i c_i t_{i,a}.
    for (a, row) in public.a.iter().enumerate() {
        let images: Vec<Poly> = private.images.iter().map(|t| t[a].clone()).collect();
        let left = unreduced(ring2, row, &z)?;
        let right = unreduced(ring2, &challenges, &images)?;
        out.push(high(ring2.sub(&left, &right)?, d_a));
    }

    // The outer rows: B x_{B,s}, x_{B,s} the digit elements of slice s.
    let ring_b = ctx.ring(d_b)?;
    let ring_b2 = ctx.ring(2 * d_b)?;
    for s in 0..o.slices {
        let start = o.slice_start(s) * d_b;
        let x = commit::polys(ring_b, &private.image_digits[start..start + o.width * d_b])?;
        for row in public.b {
            out.push(high(unreduced(ring_b2, row, &x)?, d_b));
        }
    }

    // The opening rows: D e-hat.
    let ring_d = ctx.ring(d_d)?;
    let ring_d2 = ctx.ring(2 * d_d)?;
    let e = commit::polys(ring_d, private.partial_digits)?;
    for row in public.d {
        out.push(high(unreduced(ring_d2, row, &e)?, d_d));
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
                    for row in &maps[j] {
                        out.push(high(unreduced(ring_j2, row, &xi)?, d_j));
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
/// the quotient of row $r$ as its element $u$ (`crate::schedule::FoldGeometry::quotient_at`).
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
