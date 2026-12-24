//! The evaluation-trace opening (paper, Sections 2.5, 5.3 and 7.1): the weights that a reduced
//! point $\rho$ gives a commitment's blocks, positions and packed coordinates, and the partial
//! evaluations.
//!
//! **Point.** The packed vector $\bar f$ of a commitment (`crate::commit`) is indexed by $(iM +
//! x)(d_A/k) + u$ for block $i$, position $x$ and packed coordinate $u$, so in the little-endian
//! order the point $\rho$ of the tensor reduction splits as $(\rho_{pack}, \rho_{pos},
//! \rho_{blk})$, lowest variables first (the paper writes Eq. (65) in the other order).
//!
//! **Weights** ([`Weights`]). $a_x = \widetilde{eq}(\rho_{pos}, x)$, $\chi_{blk}(i) =
//! \widetilde{eq}(\rho_{blk}, i)$ (Eq. (95)), $\check\chi_{pack} = \psi((\widetilde{eq}(\rho_{pack},
//! u))_u)$ (Eq. (96)) and the functional $T_{\rho_{pack}}(Z) = (k/d_A) \mathrm{Tr}_H(Z
//! \sigma_{-1}(\check\chi_{pack}))$ (Eq. (97)), which kafes-math's `Subfield::e_map` computes and
//! which is $\mathbb F_q$-linear, so it is given by its values on the monomials $X^\nu$
//! ([`trace_weights`]). By Hachi's Theorem 2, $T(\psi(\mathbf a)) = \sum_u a_u
//! \widetilde{eq}(\rho_{pack}, u)$, and $T$ is $E$-linear, so with the partials $e_i = \sum_x a_x
//! F_{iM + x}$ (Eq. (66)) the scalar row $\sum_i \chi_{blk}(i) T(e_i) = \tilde{\bar f}(\rho)$ holds
//! (Eq. (98)).

use crate::field::{DEGREE, E};
use crate::mle;
use crate::schedule::Geometry;
use crate::{Error, Result};
use kafes_math::par::prelude::*;
use kafes_math::{Ext, Fqk, Poly, Ring, Sparse, Subfield};

/// The weights of a reduced point on one commitment (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Weights {
    /// $a_x = \widetilde{eq}(\rho_{pos}, x)$, $x < M$.
    pub(crate) positions: Vec<E>,
    /// $\chi_{blk}(i)$, $i < B$.
    pub(crate) blocks: Vec<E>,
    /// $T_{\rho_{pack}}(X^\nu)$, $\nu < d_A$.
    pub(crate) trace: Vec<E>,
}

impl Weights {
    /// The weights of the point $\rho$ on a commitment of geometry `g`, `sub` the subfield of
    /// $\mathcal R_{q,d_A}$.
    ///
    /// # Errors
    /// [`Error::Shape`] unless $\rho$ has $\ell - 2$ coordinates.
    pub(crate) fn new(
        field: &Fqk<DEGREE>,
        sub: &Subfield<DEGREE>,
        g: &Geometry,
        rho: &[E],
    ) -> Result<Self> {
        let (pack, pos) = (g.pack_variables(), g.position_variables());
        if rho.len() + crate::tensor::HEAD != g.variables || rho.len() < pack + pos {
            return Err(Error::Shape(format!(
                "a reduced point of {} coordinates for a vector of 2^{} entries",
                rho.len(),
                g.variables
            )));
        }
        let chi = sub.psi(&mle::eq_table(field, &rho[..pack]))?;
        Ok(Self {
            positions: mle::eq_table(field, &rho[pack..pack + pos]),
            blocks: mle::eq_table(field, &rho[pack + pos..]),
            trace: trace_weights(sub.ring(), &chi)?,
        })
    }

    /// $T_{\rho_{pack}}(Z) = \sum_\nu Z_\nu T_{\rho_{pack}}(X^\nu)$.
    pub(crate) fn trace_of(&self, field: &Fqk<DEGREE>, z: &Poly) -> E {
        z.0.iter()
            .zip(&self.trace)
            .fold(field.zero(), |acc, (c, t)| {
                field.add(&acc, &field.scale(t, *c))
            })
    }
}

/// $T(X^\nu) = (k/d) \mathrm{Tr}_H(X^\nu \sigma_{-1}(\check\chi))$ for $\nu < d$: with $y = X^\nu w$,
/// $w = \sigma_{-1}(\check\chi)$, its coordinates are $y_0$ and $(y_{ms} - y_{(2k - m)s})/2$, $s =
/// d/(2k)$ (the closed form of kafes-math's `Subfield::e_map`), where $y_p = w_{p - \nu}$ for $p
/// \ge \nu$ and $-w_{p - \nu + d}$ otherwise.
///
/// # Errors
/// [`Error::Math`] unless `chi` has $d$ coefficients.
pub(crate) fn trace_weights(ring: &Ring, chi: &Poly) -> Result<Vec<E>> {
    let d = ring.degree();
    let zq = ring.zq();
    let w = ring.automorphism(chi, -1)?;
    let step = d / (2 * DEGREE);
    let inv2 = zq.inv(2).expect("q is odd");
    let y = |p: usize, nu: usize| {
        if p >= nu {
            w.0[p - nu]
        } else {
            zq.neg(w.0[p + d - nu])
        }
    };
    Ok((0..d)
        .map(|nu| {
            Ext(core::array::from_fn(|m| {
                if m == 0 {
                    y(0, nu)
                } else {
                    let diff = zq.sub(y(m * step, nu), y((2 * DEGREE - m) * step, nu));
                    zq.mul(diff, inv2)
                }
            }))
        })
        .collect())
}

/// The partial evaluations $e_i = \sum_x a_x F_{iM + x}$, one per block (Eq. (66)), $a_x$
/// embedded in $\mathcal R_q^H$. An embedded element has at most $2k - 1 = 7$ nonzero coefficients
/// ($a_0$ and $\pm a_m$ at the positions $m d/(2k)$ and $(2k - m) d/(2k)$), so each product is
/// a sparse one (kafes-math's `Ring::add_sparse_product`), the same element as the transform's.
///
/// # Errors
/// Arithmetic errors (none for elements of degree $d_A$).
pub(crate) fn partials(
    sub: &Subfield<DEGREE>,
    packed: &[Poly],
    positions: &[E],
) -> Result<Vec<Poly>> {
    let ring = sub.ring();
    let a = embedded(sub, ring, positions)?;
    packed
        .par_chunks(positions.len())
        .map(|block| {
            let mut acc = ring.zero();
            for (f, ax) in block.iter().zip(&a) {
                ring.add_sparse_product(&mut acc, ax, f)?;
            }
            Ok(acc)
        })
        .collect()
}

/// The elements $a_x$ embedded in $\mathcal R_q^H$ as sparse elements of `ring`, of the degree of
/// the subfield's ring or above (the same coefficients, the others zero), for `Ring::sparse`.
///
/// # Errors
/// Arithmetic errors (none for a ring of a degree at least the subfield's).
pub(crate) fn embedded(sub: &Subfield<DEGREE>, ring: &Ring, xs: &[E]) -> Result<Vec<Sparse>> {
    let zq = ring.zq();
    xs.iter()
        .map(|x| {
            let mut c: Vec<i64> = sub.embed(x).0.iter().map(|c| zq.to_centered(*c)).collect();
            c.resize(ring.degree(), 0);
            Ok(ring.sparse(&c)?)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commit::{pack, packed_field};
    use crate::field::{P32, p32};
    use crate::schedule::Geometry;
    use kafes_sampling::ShakePrg;
    use kafes_sampling::uniform::uniform_mod_q;

    fn residues(seed: u8, n: usize) -> Vec<u64> {
        let mut prg = ShakePrg::new(&[seed; 32], b"kafes-akita/test/trace", 0);
        uniform_mod_q(&mut prg, P32, n).unwrap()
    }

    #[test]
    fn the_trace_weights_are_the_functional_on_monomials() {
        let field = p32().unwrap();
        for d in [8usize, 16, 64, 256] {
            let ring = Ring::new(P32, d).unwrap();
            let sub = Subfield::<DEGREE>::new(&ring).unwrap();
            let chi = ring.from_coeffs(&residues(d as u8, d)).unwrap();
            let weights = trace_weights(&ring, &chi).unwrap();
            let z = ring.from_coeffs(&residues(d as u8 + 1, d)).unwrap();
            let direct = sub.extract(&sub.e_map(&z, &chi).unwrap()).unwrap();
            let by_weights = z.0.iter().zip(&weights).fold(field.zero(), |acc, (c, t)| {
                field.add(&acc, &field.scale(t, *c))
            });
            assert_eq!(by_weights, direct, "d = {d}");
        }
    }

    /// The sparse products of the partials are the transform's products.
    #[test]
    fn the_partials_are_sums_of_ring_products() {
        let field = p32().unwrap();
        for d in [8usize, 64, 128] {
            let ring = Ring::new(P32, d).unwrap();
            let sub = Subfield::<DEGREE>::new(&ring).unwrap();
            let packed: Vec<Poly> = (0..12)
                .map(|i| ring.from_coeffs(&residues(i, d)).unwrap())
                .collect();
            let positions: Vec<E> = residues(50, 4 * DEGREE)
                .as_chunks::<DEGREE>()
                .0
                .iter()
                .map(|c| field.reduce(&Ext(*c)))
                .collect();
            let want: Vec<Poly> = packed
                .chunks(4)
                .map(|block| {
                    block
                        .iter()
                        .zip(&positions)
                        .fold(ring.zero(), |acc, (f, p)| {
                            ring.add(&acc, &ring.mul(&sub.embed(p), f).unwrap())
                                .unwrap()
                        })
                })
                .collect();
            assert_eq!(
                partials(&sub, &packed, &positions).unwrap(),
                want,
                "d = {d}"
            );
        }
    }

    /// The scalar row: $\sum_i \chi_{blk}(i) T(e_i)$ is the packed vector's extension at $\rho$.
    #[test]
    fn the_partials_open_the_packed_vector() {
        let field = p32().unwrap();
        for (d, block, blocks) in [(8usize, 2usize, 4usize), (64, 4, 2), (32, 1, 8)] {
            let ring = Ring::new(P32, d).unwrap();
            let sub = Subfield::<DEGREE>::new(&ring).unwrap();
            let n = d * block * blocks;
            let variables = n.trailing_zeros() as usize;
            let g = Geometry {
                variables,
                d_a: d,
                n_a: 1,
                block,
                blocks,
                base: None,
                delta_com: 1,
                width: block,
                method: crate::schedule::OpeningMethod::Trace,
                outer: None,
            };
            let f = residues(3, n);
            let rho: Vec<E> = residues(4, (variables - 2) * DEGREE)
                .as_chunks::<DEGREE>()
                .0
                .iter()
                .map(|c| Ext(*c))
                .collect();
            let w = Weights::new(&field, &sub, &g, &rho).unwrap();
            let packed = pack(&sub, &f).unwrap();
            let e = partials(&sub, &packed, &w.positions).unwrap();
            let row = e
                .iter()
                .zip(&w.blocks)
                .fold(field.zero(), |acc, (ei, chi)| {
                    field.add(&acc, &field.mul(chi, &w.trace_of(&field, ei)))
                });
            let want = mle::evaluate(&field, &packed_field(&f), &rho);
            assert_eq!(row, want, "d = {d}, M = {block}, B = {blocks}");
        }
    }
}
