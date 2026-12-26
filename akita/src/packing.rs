//! Direct coefficient packing (paper, Sections 4.4 and 5.3, Eqs. (37) to (39) and (55) to (64)):
//! the opening of the folds of levels 0 and 1 (Eq. (127)).
//!
//! **Rings** (Eqs. (37), (38), (39) and (55)). With $d_A = k h_{car} d_{car}$ for powers of two, the
//! challenge subring $S = \mathbb F_q\[Y\]/(Y^{d_{car}} + 1)$, the carrier ring $S_E =
//! E\[Y\]/(Y^{d_{car}} + 1)$ and the A ring $R = \mathbb F_q\[X\]/(X^{d_A} + 1)$, and the embedding
//! $\iota : S \to R$, $Y \mapsto X^s$ with the stride $s = k h_{car} = d_A/d_{car}$, which puts the
//! coefficients of an element of $S$ at the positions of $R$ divisible by $s$ ([`embed`]). As
//! $(X^s)^{d_{car}} = X^{d_A} = -1$, $\iota$ is a ring map, $R = \bigoplus_{a < s} X^a \iota(S)$
//! (Eq. (39)), and $\iota$ keeps the $\ell_1$, $\ell_2$ and $\ell_\infty$ norms (Lemma 4.2).
//!
//! **Point** ([`Weights`]). Entry $(iM + x) d_A + a + s j$ of the committed vector is coefficient
//! $a + s j$ of the element at position $x$ of block $i$ (Eq. (56), `crate::commit`), for $a < s$
//! and $j < d_{car}$. In the little-endian order the point $\mathbf r$ therefore splits as
//! $(\mathbf r_{pack}, \mathbf r_{tail}, \mathbf r_{pos}, \mathbf r_{blk})$, lowest variables
//! first, of $\log_2 s$, $\log_2 d_{car}$, $\log_2 M$ and $\log_2 B$ coordinates, the order of the
//! reference implementation.
//!
//! **Partials** ([`partials`], Eqs. (57) and (58)). For each block, $e_i(Y) = \sum_x \sum_a \sum_j
//! \widetilde{eq}(\mathbf r_{pos}, x) \widetilde{eq}(\mathbf r_{pack}, a) f_{i,x,a,j} Y^j \in S_E$,
//! which contracts the position and low-coefficient axes and keeps the carrier axis $j$. Written
//! $e_i(Y) = \sum_j (\sum_t \beta_t e_{i,t,j}) Y^j$ in the ring-subfield basis $\beta$ of $E$, a
//! partial has $k d_{car}$ base-field coordinates, $e_{i,t,j}$ at $t d_{car} + j$: block, then
//! extension coordinate $t$, then carrier coordinate $j$, the paper's canonical order.
//!
//! **Scalar opening** ([`scalar_opening`], Eq. (59)). $\sum_i \widetilde{eq}(\mathbf r_{blk}, i)
//! \sum_j \widetilde{eq}(\mathbf r_{tail}, j) \sum_t \beta_t e_{i,t,j} = \tilde f(\mathbf r)$, as
//! $\widetilde{eq}(\mathbf r, \cdot)$ factors over the four axes. It needs neither a trace nor a
//! tensor reduction. On the digits $\hat e_{i,\ell,t,j}$ of base $b_1$ it is the row of Eq. (94).
//!
//! **One challenge in two rings** (Eqs. (60) to (64)). A fold challenge $c_i \in S$ acts on the
//! source blocks as $\iota(c_i)$, and the contraction $L$ of Eq. (57) is $S$-linear, $L(\iota(c) F) =
//! c L(F)$ (Eq. (61)): multiplication by $X^s$ advances the carrier index $j$ and keeps the low
//! index $a$, and a wrap past $X^{d_A}$ has the sign of a wrap past $Y^{d_{car}}$. So the response
//! $\mathbf z = \sum_i \iota(c_i) \mathbf s_i$ satisfies the carrier row $L(\mathbf G \mathbf z) =
//! \sum_i c_i e_i$ in $S_E$ (Eq. (63)), while the rows of $\mathbf A$ stay over $R$ with
//! $\iota(c_i)$ (Eq. (64)). A challenge outside $\iota(S)$ has no such identity, which the tests
//! show.

use crate::field::{DEGREE, E};
use crate::mle;
use crate::schedule::Geometry;
use crate::{Error, Result};
use kafes_math::fqk::LazySum;
use kafes_math::par::loops::*;
use kafes_math::{Ext, Fqk};

/// The weights of a point on a commitment packed by coefficients (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Weights {
    /// $\widetilde{eq}(\mathbf r_{pack}, a)$, $a < s$.
    pub(crate) pack: Vec<E>,
    /// $\widetilde{eq}(\mathbf r_{tail}, j)$, $j < d_{car}$.
    pub(crate) tail: Vec<E>,
    /// $\widetilde{eq}(\mathbf r_{pos}, x)$, $x < M$.
    pub(crate) positions: Vec<E>,
    /// $\widetilde{eq}(\mathbf r_{blk}, i)$, $i < B$.
    pub(crate) blocks: Vec<E>,
}

impl Weights {
    /// The weights of the point $\mathbf r$ on a commitment of geometry `g`.
    ///
    /// # Errors
    /// [`Error::Shape`] for a geometry of the evaluation trace or unless $\mathbf r$ has $\ell$
    /// coordinates.
    pub(crate) fn new(field: &Fqk<DEGREE>, g: &Geometry, point: &[E]) -> Result<Self> {
        let d_car = g.subring().ok_or_else(|| {
            Error::Shape("the packing weights of a commitment packed by the trace".into())
        })?;
        let pack = (g.d_a / d_car).trailing_zeros() as usize;
        let tail = d_car.trailing_zeros() as usize;
        let position = g.block.trailing_zeros() as usize;
        if point.len() != g.variables || point.len() < pack + tail + position {
            return Err(Error::Shape(format!(
                "a point of {} coordinates for a vector of 2^{} entries",
                point.len(),
                g.variables
            )));
        }
        let (r_pack, rest) = point.split_at(pack);
        let (r_tail, rest) = rest.split_at(tail);
        let (r_pos, r_blk) = rest.split_at(position);
        Ok(Self {
            pack: mle::eq_table(field, r_pack),
            tail: mle::eq_table(field, r_tail),
            positions: mle::eq_table(field, r_pos),
            blocks: mle::eq_table(field, r_blk),
        })
    }
}

/// $\sum_t \beta_t e_{i,t,j}$, the carrier coefficient $j$ of a partial given by its $k d_{car}$
/// coordinates (Eq. (58)).
pub(crate) fn coefficient(partial: &[u64], d_car: usize, j: usize) -> E {
    Ext(core::array::from_fn(|t| partial[t * d_car + j]))
}

/// The coordinates of the partial evaluations of the ring elements `packed` (Eqs. (57) and (58)):
/// one vector of $k d_{car}$ residues per block of `g`, $e_{i,t,j}$ at $t d_{car} + j$.
///
/// # Panics
/// For a geometry of the evaluation trace, or elements that are not of degree $d_A$.
pub(crate) fn partials<P: AsRef<[u64]> + Sync>(
    field: &Fqk<DEGREE>,
    g: &Geometry,
    packed: &[P],
    w: &Weights,
) -> Vec<Vec<u64>> {
    let d_car = g.subring().expect("a commitment packed by coefficients");
    let stride = g.d_a / d_car;
    // eq(r_pos, x) eq(r_pack, a) at x stride + a.
    let weights: Vec<E> = w
        .positions
        .iter()
        .flat_map(|p| w.pack.iter().map(move |a| field.mul(p, a)))
        .collect();
    packed
        .par_chunks(g.block)
        .map(|block| {
            let mut out = vec![0u64; DEGREE * d_car];
            for j in 0..d_car {
                let mut sum = LazySum::new(field);
                for (x, f) in block.iter().enumerate() {
                    let run = &f.as_ref()[stride * j..stride * (j + 1)];
                    for (c, weight) in run.iter().zip(&weights[x * stride..(x + 1) * stride]) {
                        sum.add(*c, weight);
                    }
                }
                let e = sum.finish();
                for (t, c) in e.0.iter().enumerate() {
                    out[t * d_car + j] = *c;
                }
            }
            out
        })
        .collect()
}

/// The scalar opening of Eq. (59), $\sum_i \widetilde{eq}(\mathbf r_{blk}, i) \sum_j
/// \widetilde{eq}(\mathbf r_{tail}, j) \sum_t \beta_t e_{i,t,j}$, from the coordinates of the
/// partials.
pub(crate) fn scalar_opening(field: &Fqk<DEGREE>, w: &Weights, partials: &[Vec<u64>]) -> E {
    let d_car = w.tail.len();
    partials
        .iter()
        .zip(&w.blocks)
        .fold(field.zero(), |acc, (e, chi)| {
            let inner = w.tail.iter().enumerate().fold(field.zero(), |acc, (j, t)| {
                field.add(&acc, &field.mul(t, &coefficient(e, d_car, j)))
            });
            field.add(&acc, &field.mul(chi, &inner))
        })
}

/// $\iota(c) = c(X^s)$: the $d_A$ coefficients of the element of $S$ with the $d_{car}$ signed
/// coefficients `c`, coefficient $m$ at $s m$ for $s = d_A/d_{car}$ (Eq. (38)).
pub(crate) fn embed(c: &[i64], d_a: usize) -> Vec<i64> {
    let stride = d_a / c.len();
    let mut out = vec![0i64; d_a];
    for (m, x) in c.iter().enumerate() {
        out[stride * m] = *x;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::challenges::{D16, D64, draw_coordinates};
    use crate::commit::coefficients;
    use crate::field::{P32, p32};
    use crate::schedule::OpeningMethod;
    use crate::testing::{points, residues};
    use kafes_math::{Poly, Ring};

    fn geometry(d_a: usize, d_car: usize, block: usize, blocks: usize) -> Geometry {
        let n = d_a * block * blocks;
        Geometry {
            variables: n.trailing_zeros() as usize,
            d_a,
            n_a: 1,
            block,
            blocks,
            base: None,
            delta_com: 1,
            width: block,
            method: OpeningMethod::Packing { d_car },
            outer: None,
        }
    }

    /// The scalar opening of Eq. (59) is the vector's extension at the point, at strides $s = k
    /// h_{car}$ of 4, 8 and 32, and the coordinates of every partial are those of Eq. (57) summed
    /// term by term, at $t d_{car} + j$.
    #[test]
    fn the_partials_open_the_claim() {
        let field = p32().unwrap();
        for (d_a, d_car, block, blocks) in [
            (16usize, 4usize, 2usize, 4usize),
            (64, 16, 4, 2),
            (128, 16, 1, 8),
            (256, 64, 2, 2),
            (2048, 64, 1, 2),
        ] {
            let g = geometry(d_a, d_car, block, blocks);
            let f = residues(d_a as u8, 1 << g.variables);
            let r = points(d_car as u8, g.variables);
            let w = Weights::new(&field, &g, &r).unwrap();
            let e = partials(&field, &g, &coefficients(&f, d_a).unwrap(), &w);
            assert_eq!(e.len(), blocks);
            let table: Vec<E> = f.iter().map(|x| field.from_base(*x)).collect();
            let want = mle::evaluate(&field, &table, &r);
            assert_eq!(
                scalar_opening(&field, &w, &e),
                want,
                "d_A = {d_a}, d_car = {d_car}"
            );
            // Eq. (57) term by term at one block and carrier coefficient.
            let stride = d_a / d_car;
            let (i, j) = (blocks - 1, d_car / 2 + 1);
            let mut sum = field.zero();
            for x in 0..block {
                for a in 0..stride {
                    let entry = f[(i * block + x) * d_a + a + stride * j];
                    let weight = field.mul(&w.positions[x], &w.pack[a]);
                    sum = field.add(&sum, &field.scale(&weight, entry));
                }
            }
            assert_eq!(coefficient(&e[i], d_car, j), sum, "d_A = {d_a}");
        }
    }

    /// The negacyclic product in $S_E$ of an element of $S$ and an element of $S_E$.
    fn carrier_product(field: &Fqk<DEGREE>, c: &[i64], e: &[E]) -> Vec<E> {
        let d = c.len();
        let zq = field.zq();
        let mut out = vec![field.zero(); d];
        for (m, cm) in c.iter().enumerate() {
            for (j, ej) in e.iter().enumerate() {
                let term = field.scale(ej, zq.from_i64(*cm));
                if m + j < d {
                    out[m + j] = field.add(&out[m + j], &term);
                } else {
                    out[m + j - d] = field.sub(&out[m + j - d], &term);
                }
            }
        }
        out
    }

    /// Eq. (61): $L(\iota(c) F) = c L(F)$ in $S_E$ for challenges of the subring, at strides 4, 8
    /// and 4 with $d_{car} = 64$, so the carrier row holds for the response of challenges of
    /// $\iota(S)$. A challenge shifted off the stride, $X \iota(c)$, of the same norms but outside
    /// $\iota(S)$, breaks the identity.
    #[test]
    fn the_contraction_is_linear_over_the_subring() {
        let field = p32().unwrap();
        for (d_a, d_car, family) in [(64usize, 16usize, D16), (128, 16, D16), (256, 64, D64)] {
            let ring = Ring::new(P32, d_a).unwrap();
            let g = geometry(d_a, d_car, 2, 1);
            let f = residues(3, 2 * d_a);
            let packed: Vec<Poly> = coefficients(&f, d_a)
                .unwrap()
                .into_iter()
                .map(|c| Poly(c.to_vec()))
                .collect();
            let w = Weights::new(&field, &g, &points(4, g.variables)).unwrap();
            let contract = |elements: &[Poly]| -> Vec<E> {
                let e = partials(&field, &g, elements, &w);
                (0..d_car).map(|j| coefficient(&e[0], d_car, j)).collect()
            };
            let before = contract(&packed);
            for c in draw_coordinates(&[d_a as u8; 32], &family, None, 3).unwrap() {
                let embedded = embed(&c, d_a);
                let multiplier = ring.from_i64(&embedded).unwrap();
                let folded: Vec<Poly> = packed
                    .iter()
                    .map(|p| ring.mul(&multiplier, p).unwrap())
                    .collect();
                assert_eq!(
                    contract(&folded),
                    carrier_product(&field, &c, &before),
                    "d_A = {d_a}"
                );
                // X iota(c) lies outside iota(S), and L of its product is neither c L(F) nor zero.
                let shifted = ring.mul_monomial(&multiplier, 1).unwrap();
                let off: Vec<Poly> = packed
                    .iter()
                    .map(|p| ring.mul(&shifted, p).unwrap())
                    .collect();
                assert_ne!(contract(&off), carrier_product(&field, &c, &before));
                let zero = vec![0i64; d_car];
                assert_ne!(contract(&off), carrier_product(&field, &zero, &before));
            }
        }
    }

    /// Lemma 4.2: $\iota$ is a ring map from $S$ into $R$ that puts the coefficients of $c$ at the
    /// multiples of the stride and keeps the norms.
    #[test]
    fn the_embedding_is_a_ring_map_that_keeps_the_norms() {
        for (d_a, d_car) in [(64usize, 16usize), (128, 16), (2048, 64)] {
            let (s, r) = (Ring::new(P32, d_car).unwrap(), Ring::new(P32, d_a).unwrap());
            let family = if d_car == 16 { D16 } else { D64 };
            let c = draw_coordinates(&[5; 32], &family, None, 2).unwrap();
            let (a, b) = (embed(&c[0], d_a), embed(&c[1], d_a));
            let stride = d_a / d_car;
            assert!(
                a.iter()
                    .enumerate()
                    .all(|(k, x)| *x == 0 || k % stride == 0)
            );
            let l1 = |x: &[i64]| x.iter().map(|c| c.unsigned_abs()).sum::<u64>();
            let linf = |x: &[i64]| x.iter().map(|c| c.unsigned_abs()).max();
            assert_eq!((l1(&a), linf(&a)), (l1(&c[0]), linf(&c[0])));
            let product = s
                .mul(&s.from_i64(&c[0]).unwrap(), &s.from_i64(&c[1]).unwrap())
                .unwrap();
            let centered = s.to_centered(&product).unwrap();
            let embedded = r
                .mul(&r.from_i64(&a).unwrap(), &r.from_i64(&b).unwrap())
                .unwrap();
            assert_eq!(r.from_i64(&embed(&centered, d_a)).unwrap(), embedded);
        }
    }

    #[test]
    fn the_weights_refuse_other_points_and_the_trace() {
        let field = p32().unwrap();
        let g = geometry(64, 16, 4, 2);
        assert!(Weights::new(&field, &g, &points(1, g.variables - 1)).is_err());
        assert!(Weights::new(&field, &g, &points(1, g.variables + 1)).is_err());
        let trace = Geometry {
            method: OpeningMethod::Trace,
            ..g
        };
        assert!(Weights::new(&field, &trace, &points(1, trace.variables)).is_err());
    }
}
