//! The two-tier commitment (paper, Section 4.5 and Fig. 3), without compression: the payload is
//! the outer image itself ($L_F = 0$, Eq. (46)).
//!
//! **Packing** (evaluation trace, Sections 2.5 and 3.7). A vector $f$ of $2^\ell$ residues is read
//! as $\bar f \in E^{2^{\ell - 2}}$, $\bar f\[u\] = \sum_{y < 4} f\[4u + y\] \beta_y$ in the
//! ring-subfield basis $\beta$ (the head variables of the tensor reduction are the two lowest),
//! and each run of $d_A/k$ consecutive elements of $\bar f$ becomes one ring element $F_j =
//! \psi(\bar f\[j d_A/k\], \dots)$ by kafes-math's $\psi$, Hachi's packing map, whose trace identity
//! (Hachi, Theorem 2) is the paper's Eq. (10). Block $i$ is $\mathbf f_i = (F_{iM + x})_{x < M}$.
//!
//! **Sources.** A full-field source is decomposed, $\mathbf s_i = \mathbf G_{b,M}^{-1}(\mathbf
//! f_i)$, digit $u$ of $F_{iM + x}$ in column $x \delta_{com} + u$. A digit source is used as it
//! is, $\mathbf s_i = \mathbf f_i$ (its packed coefficients are sums of two digits, Eq. (22)).
//!
//! **Images.** $\mathbf t_i = \mathbf A \mathbf s_i$, $\hat{\mathbf t}_i = \mathbf
//! G_{b_1,n_A}^{-1}(\mathbf t_i)$ in the order of the outer input (App. L.1), slice $s$ of the
//! blocks gives $\mathbf u_s = \mathbf B \mathbf x_{B,s}$, and the payload is $\mathbf u = (\mathbf
//! u_0 \Vert \dots \Vert \mathbf u_{S_B - 1})$ by slice, row and coefficient (Eq. (45)).

use crate::ctx::Ctx;
use crate::field::{DEGREE, E};
use crate::schedule::Geometry;
use crate::{Error, Result};
use kafes_math::decompose::g_inv_rows;
use kafes_math::par::prelude::*;
use kafes_math::{Ext, Poly, Ring, Subfield};

/// The prover's side of one commitment (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Committed {
    /// The committed vector, $2^\ell$ residues.
    pub(crate) vector: Vec<u64>,
    /// The packed ring elements $F_j$, $N = BM$ of them.
    pub(crate) packed: Vec<Poly>,
    /// The source blocks $\mathbf s_i$ as signed coefficients: column $j$, coefficient $k$ at $j
    /// d_A + k$ of entry $i$.
    pub(crate) sources: Vec<Vec<i64>>,
    /// The inner images $\mathbf t_i = \mathbf A \mathbf s_i$.
    pub(crate) images: Vec<Vec<Poly>>,
    /// $\hat{\mathbf t}$ in the order of the successor witness (`crate::schedule::Layout`), empty
    /// at the terminal.
    pub(crate) digits: Vec<i64>,
    /// The payload $\mathbf u$, empty at the terminal.
    pub(crate) payload: Vec<u64>,
}

/// The elements of $\bar f$: entry $u$ has the coordinates $f\[4u\], \dots, f\[4u + 3\]$.
pub(crate) fn packed_field(vector: &[u64]) -> Vec<E> {
    vector
        .as_chunks::<DEGREE>()
        .0
        .iter()
        .map(|c| Ext(*c))
        .collect()
}

/// The ring elements $F_j = \psi(\bar f\[j d/k\], \dots, \bar f\[(j + 1) d/k - 1\])$ of a vector
/// (module documentation), $d$ the degree of `sub`.
///
/// # Errors
/// [`Error::Shape`] unless the vector fills whole ring elements.
pub(crate) fn pack(sub: &Subfield<DEGREE>, vector: &[u64]) -> Result<Vec<Poly>> {
    let d = sub.ring().degree();
    if !vector.len().is_multiple_of(d) {
        return Err(Error::Shape(format!(
            "{} entries do not fill ring elements of degree {d}",
            vector.len()
        )));
    }
    let bar = packed_field(vector);
    Ok(bar
        .par_chunks(d / DEGREE)
        .map(|run| sub.psi(run))
        .collect::<kafes_math::Result<Vec<_>>>()?)
}

/// The source block $\mathbf s_i$ of the ring elements `block` (module documentation), as signed
/// coefficients.
fn source(ring: &Ring, g: &Geometry, block: &[Poly]) -> Result<Vec<i64>> {
    let d = ring.degree();
    let mut out = vec![0i64; g.width * d];
    match g.base {
        Some(b) => {
            let mut scratch = vec![0i64; d];
            for (x, f) in block.iter().enumerate() {
                let at = x * g.delta_com * d;
                g_inv_rows(
                    ring.zq(),
                    b,
                    g.delta_com,
                    &f.0,
                    &mut out[at..at + g.delta_com * d],
                    &mut scratch,
                )?;
            }
        }
        None => {
            for (x, f) in block.iter().enumerate() {
                out[x * d..(x + 1) * d].copy_from_slice(&ring.to_centered(f)?);
            }
        }
    }
    Ok(out)
}

/// Ring elements of degree $d$ from signed coefficients, $d$ consecutive per element.
pub(crate) fn polys(ring: &Ring, coefficients: &[i64]) -> Result<Vec<Poly>> {
    coefficients
        .chunks_exact(ring.degree())
        .map(|c| Ok(ring.from_i64(c)?))
        .collect()
}

/// $\max_j |x_j|$.
pub(crate) fn inf_norm(x: &[i64]) -> u64 {
    x.iter().map(|c| c.unsigned_abs()).max().unwrap_or(0)
}

/// Commits to `vector` under `g` (module documentation): the packed elements, the source blocks,
/// the inner images and, when `g` has an outer commitment, the digits and the payload.
///
/// # Errors
/// [`Error::Shape`] unless the vector has $2^\ell$ entries, and arithmetic errors.
pub(crate) fn commit(ctx: &Ctx, g: &Geometry, vector: Vec<u64>) -> Result<Committed> {
    if vector.len() != 1 << g.variables {
        return Err(Error::Shape(format!(
            "a commitment to 2^{} entries, not {}",
            g.variables,
            vector.len()
        )));
    }
    let ring = ctx.ring(g.d_a)?;
    let packed = pack(ctx.subfield(g.d_a)?, &vector)?;
    let sources = packed
        .par_chunks(g.block)
        .map(|block| source(ring, g, block))
        .collect::<Result<Vec<_>>>()?;
    let a = ctx.setup.matrix(ring, g.n_a, g.width)?;
    let images = sources
        .par_iter()
        .map(|s| Ok(ring.mat_vec_short(&a, &polys(ring, s)?, inf_norm(s))?))
        .collect::<Result<Vec<_>>>()?;
    let (digits, payload) = match &g.outer {
        None => (Vec::new(), Vec::new()),
        Some(o) => {
            let digits = outer_digits(ring, o.b_open, o.delta_open, o.d_b, &images)?;
            let ring_b = ctx.ring(o.d_b)?;
            let b = ctx.setup.matrix(ring_b, o.n_b, o.width)?;
            let slice_len = o.width * o.d_b;
            let mut payload = Vec::with_capacity(o.slices * o.n_b * o.d_b);
            for slice in digits.chunks_exact(slice_len) {
                let x = polys(ring_b, slice)?;
                for row in ring_b.mat_vec_short(&b, &x, inf_norm(slice))? {
                    payload.extend(row.0);
                }
            }
            (digits, payload)
        }
    };
    Ok(Committed {
        vector,
        packed,
        sources,
        images,
        digits,
        payload,
    })
}

/// $\hat{\mathbf t}$ in the witness order: block $i$, row $a$, native block $y < d_A/d_B$, digit
/// $u < \delta$, coefficient $k < d_B$ at $(((i n_A + a)(d_A/d_B) + y) \delta + u) d_B + k$.
fn outer_digits(
    ring: &Ring,
    b_open: u64,
    delta: usize,
    d_b: usize,
    images: &[Vec<Poly>],
) -> Result<Vec<i64>> {
    let rows: Vec<&Poly> = images.iter().flatten().collect();
    let per_row = ring.degree() * delta;
    let mut out = vec![0i64; rows.len() * per_row];
    out.par_chunks_mut(per_row)
        .zip(rows.par_iter())
        .try_for_each(|(out, t)| -> Result<()> {
            let mut scratch = vec![0i64; d_b];
            for (y, chunk) in t.0.chunks_exact(d_b).enumerate() {
                let at = y * delta * d_b;
                g_inv_rows(
                    ring.zq(),
                    b_open,
                    delta,
                    chunk,
                    &mut out[at..at + delta * d_b],
                    &mut scratch,
                )?;
            }
            Ok(())
        })?;
    Ok(out)
}
