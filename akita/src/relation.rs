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
//! 5. The scalar row, over $E$ (Eq. (101) with one claim): $\theta \sum_{i,\ell,\nu}
//!    \chi_{blk}(i) b_1^\ell T_{\rho_{pack}}(X^\nu) \hat e_{i,\ell,\nu} = T$, the value that the
//!    tensor reduction left.
//!
//! **Normal form and quotients.** Every ring row is $\sum_c A_c(X) W_c(X) - Y(X)$ with public
//! multipliers $A_c$ of degree below $d_r$ and witness polynomials $W_c$ that read one witness
//! entry per coefficient (Eqs. (108) to (110)). In row 1 the occurrences are $(i, \ell)$ with
//! $A = b_1^\ell c_i$ and $W$ the digit plane $\ell$ of $e_i$ across its native blocks, and
//! $(x, u, v)$ with $A = -b^u b_z^v a_x$ and $W = \hat z_{x\delta_{com} + u, v}$. In row 2 they
//! are $(j, v)$ with $A = b_z^v \mathbf A\[a\]\[j\]$, and $(i, u)$ with $A = -b_1^u c_i$ and $W$
//! the digit plane $u$ of $t_{i,a}$. Rows 3 and 4 have one occurrence per column. Summed over the
//! digits,
//! the unreduced products are those of the recomposed elements, so the prover computes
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

use crate::Result;
use crate::ctx::Ctx;
use crate::field::{DEGREE, E};
use crate::mle;
use crate::schedule::FoldGeometry;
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
    /// The payload $\mathbf u$ of the commitment that the fold opens.
    pub(crate) commitment: &'a [u64],
    /// The payload $\mathbf v = \mathbf D \hat{\mathbf e}$.
    pub(crate) opening: &'a [u64],
    /// The target $T$ of the scalar row.
    pub(crate) target: E,
}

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
pub(crate) fn at(field: &Fqk<DEGREE>, alpha: &[E], p: &[u64]) -> E {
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
        .map(|row| row.par_iter().map(|p| at(field, alpha, &p.0)).collect())
        .collect()
}

/// The residues of $b^0, \dots, b^{n-1}$ as elements of $E$.
fn base_powers(field: &Fqk<DEGREE>, b: u64, n: usize) -> Vec<E> {
    powers(field, &field.from_base(b), n)
}

impl Public<'_> {
    /// The batched row $m$ ($2^{\mu'}$ entries) and its target $V$ at $\alpha$ and $\tau_1$
    /// (module documentation), `sub` the subfield of $\mathcal R_{q,d_A}$.
    pub(crate) fn weights(
        &self,
        field: &Fqk<DEGREE>,
        sub: &Subfield<DEGREE>,
        alpha: &E,
        tau1: &[E],
    ) -> (Vec<E>, E) {
        let f = self.fold;
        let g = &f.input;
        let o = f.outer();
        let lay = &f.layout;
        let (d_a, d_b, d_d) = (g.d_a, o.d_b, f.d_d);
        let omega = mle::eq_table(field, tau1);
        let inner_row = |a: usize| 1 + a;
        let outer_row = |s: usize, r: usize| 1 + g.n_a + s * o.n_b + r;
        let opening_row = |r: usize| 1 + g.n_a + o.slices * o.n_b + r;
        let scalar_row = lay.rows.len();
        let apow = powers(field, alpha, d_a + 1);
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

        // z-hat: column j = x delta_com + u, digit v, coefficient k.
        let a_at = matrix_at(field, &apow, self.a);
        let positions_at: Vec<E> = self
            .positions
            .iter()
            .map(|p| at(field, &apow, &sub.embed(p).0))
            .collect();
        let fold_weight = omega[0];
        let z_len = g.width * f.delta_fold * d_a;
        m[..z_len]
            .par_chunks_mut(f.delta_fold * d_a)
            .enumerate()
            .for_each(|(j, out)| {
                let (x, u) = (j / g.delta_com, j % g.delta_com);
                let fold = field.mul(&field.mul(&fold_weight, &positions_at[x]), &b_com[u]);
                let mut col = field.neg(&fold);
                for (a, row) in a_at.iter().enumerate() {
                    col = field.add(&col, &field.mul(&omega[inner_row(a)], &row[j]));
                }
                for (v, plane) in out.chunks_exact_mut(d_a).enumerate() {
                    let cv = field.mul(&col, &b_z[v]);
                    for (slot, power) in plane.iter_mut().zip(&apow) {
                        *slot = field.mul(&cv, power);
                    }
                }
            });

        // e-hat: partial i, native block y, digit l, coefficient k.
        let s_d = d_a / d_d;
        let d_at = matrix_at(field, &apow, self.d);
        let d_sum: Vec<E> = (0..f.d_width)
            .map(|j| {
                d_at.iter().enumerate().fold(field.zero(), |acc, (r, row)| {
                    field.add(&acc, &field.mul(&omega[opening_row(r)], &row[j]))
                })
            })
            .collect();
        let scalar = field.mul(&omega[scalar_row], &self.theta);
        let per_partial = s_d * o.delta_open * d_d;
        m[lay.e..lay.e + g.blocks * per_partial]
            .par_chunks_mut(per_partial)
            .enumerate()
            .for_each(|(i, out)| {
                let fold = field.mul(&fold_weight, &c_at[i]);
                let chi = field.mul(&scalar, &self.blocks[i]);
                for (y, native) in out.chunks_exact_mut(o.delta_open * d_d).enumerate() {
                    for (l, plane) in native.chunks_exact_mut(d_d).enumerate() {
                        let j = (i * s_d + y) * o.delta_open + l;
                        let fold_l = field.mul(&fold, &b_1[l]);
                        let chi_l = field.mul(&chi, &b_1[l]);
                        for (k, slot) in plane.iter_mut().enumerate() {
                            let nu = y * d_d + k;
                            let mut w = field.mul(&fold_l, &apow[nu]);
                            w = field.add(&w, &field.mul(&d_sum[j], &apow[k]));
                            w = field.add(&w, &field.mul(&chi_l, &self.trace[nu]));
                            *slot = w;
                        }
                    }
                }
            });

        // t-hat: block i, row a, native block y, digit u, coefficient k.
        let s_b = d_a / d_b;
        let b_at = matrix_at(field, &apow, self.b);
        let per_block = o.per_block * d_b;
        m[lay.t..lay.t + g.blocks * per_block]
            .par_chunks_mut(per_block)
            .enumerate()
            .for_each(|(i, out)| {
                let s = i / o.slice_blocks;
                let first = s * o.slice_blocks * o.per_block;
                for (local, plane) in out.chunks_exact_mut(d_b).enumerate() {
                    let (a, rest) = (local / (s_b * o.delta_open), local % (s_b * o.delta_open));
                    let (y, u) = (rest / o.delta_open, rest % o.delta_open);
                    let column = i * o.per_block + local - first;
                    let mut b_sum = field.zero();
                    for (r, row) in b_at.iter().enumerate() {
                        b_sum =
                            field.add(&b_sum, &field.mul(&omega[outer_row(s, r)], &row[column]));
                    }
                    let inner =
                        field.neg(&field.mul(&field.mul(&omega[inner_row(a)], &c_at[i]), &b_1[u]));
                    for (k, slot) in plane.iter_mut().enumerate() {
                        *slot = field.add(
                            &field.mul(&inner, &apow[y * d_b + k]),
                            &field.mul(&b_sum, &apow[k]),
                        );
                    }
                }
            });

        // The quotient digits of every ring row.
        for (r, (_, d_r, offset)) in lay.rows.iter().enumerate() {
            let lift = field.add(&apow[*d_r], &field.one());
            let w = field.neg(&field.mul(&omega[r], &lift));
            for (u, plane) in m[*offset..*offset + f.delta_quot * d_r]
                .chunks_exact_mut(*d_r)
                .enumerate()
            {
                let wu = field.mul(&w, &b_q[u]);
                for (slot, power) in plane.iter_mut().zip(&apow) {
                    *slot = field.mul(&wu, power);
                }
            }
        }

        // The targets: the outer payload, the opening payload and T.
        let mut target = field.mul(&omega[scalar_row], &self.target);
        for (index, row) in self.commitment.chunks_exact(d_b).enumerate() {
            let (s, r) = (index / o.n_b, index % o.n_b);
            let y = at(field, &apow, row);
            target = field.add(&target, &field.mul(&omega[outer_row(s, r)], &y));
        }
        for (r, row) in self.opening.chunks_exact(d_d).enumerate() {
            let y = at(field, &apow, row);
            target = field.add(&target, &field.mul(&omega[opening_row(r)], &y));
        }
        (m, target)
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
    let z = crate::commit::polys(ring, private.response)?;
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
    let gz = z
        .chunks_exact(g.delta_com)
        .map(|digits| {
            digits
                .iter()
                .zip(&b_com)
                .try_fold(ring.zero(), |acc, (x, b)| {
                    ring.add(&acc, &ring.scalar_mul(*b, x)?)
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
    for slice in private.image_digits.chunks_exact(o.width * d_b) {
        let x = crate::commit::polys(ring_b, slice)?;
        for row in public.b {
            out.push(high(unreduced(ring_b2, row, &x)?, d_b));
        }
    }

    // The opening rows: D e-hat.
    let ring_d = ctx.ring(d_d)?;
    let ring_d2 = ctx.ring(2 * d_d)?;
    let e = crate::commit::polys(ring_d, private.partial_digits)?;
    for row in public.d {
        out.push(high(unreduced(ring_d2, row, &e)?, d_d));
    }
    Ok(out)
}

/// The digits of the quotients in the witness order: digit $u$, coefficient $k$ of row $r$ at $u
/// d_r + k$, rows one after the other.
///
/// # Errors
/// Arithmetic errors (none for the fold's bases).
pub(crate) fn quotient_digits(
    ctx: &Ctx,
    fold: &FoldGeometry,
    quotients: &[Vec<u64>],
) -> Result<Vec<i64>> {
    let mut out = Vec::new();
    for q in quotients {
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
        out.extend(digits);
    }
    Ok(out)
}
