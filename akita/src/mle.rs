//! Multilinear helpers over $E$ in the paper's little-endian variable order (Section 3.4 and
//! App. B.1): a table of $2^\mu$ values is indexed by the address $x = \sum_j x_j 2^j$, so that
//! variable $j$ is bit $j$ of the address, and binding variable $0$ pairs the entries $2y$ and
//! $2y + 1$. kafes-hachi's tables take the opposite order (the first variable as the most
//! significant bit), so the two must not be mixed.

use kafes_math::par::prelude::*;
use kafes_math::{Ext, Fqk};

/// The pairs (or entries) below which the loops here run on the calling thread: Rayon's dispatch
/// costs more than it saves on smaller tables.
pub(crate) const PARALLEL_FROM: usize = 1 << 10;

/// $\widetilde{eq}(\mathbf a, \mathbf b) = \prod_j (a_j b_j + (1 - a_j)(1 - b_j))$ for points of
/// equal length.
pub(crate) fn eq_eval<const K: usize>(field: &Fqk<K>, a: &[Ext<K>], b: &[Ext<K>]) -> Ext<K> {
    debug_assert_eq!(a.len(), b.len(), "points of one length");
    let one = field.one();
    a.iter().zip(b).fold(one, |acc, (x, y)| {
        let both = field.mul(x, y);
        let neither = field.mul(&field.sub(&one, x), &field.sub(&one, y));
        field.mul(&acc, &field.add(&both, &neither))
    })
}

/// The table $(\widetilde{eq}(\mathbf r, x))_{x < 2^\mu}$ of a point $\mathbf r \in E^\mu$, entry
/// $x$ at its little-endian address: $\prod_j r_j$ over the bits $x_j = 1$ times $\prod_j (1 -
/// r_j)$ over the bits $x_j = 0$. Variable $j$ doubles the table: the entries with bit $j$ set are
/// the previous ones times $r_j$, the others times $1 - r_j$.
pub(crate) fn eq_table<const K: usize>(field: &Fqk<K>, point: &[Ext<K>]) -> Vec<Ext<K>> {
    let mut table = Vec::with_capacity(1 << point.len());
    table.push(field.one());
    for r in point {
        let n = table.len();
        table.resize(2 * n, field.zero());
        let (low, high) = table.split_at_mut(n);
        low.par_iter_mut()
            .zip(high.par_iter_mut())
            .with_min_len(PARALLEL_FROM)
            .for_each(|(lo, hi)| {
                *hi = field.mul(lo, r);
                *lo = field.sub(lo, hi);
            });
    }
    table
}

/// The table with variable $0$ bound to $r$: entry $y$ is $f\[2y\] + r (f\[2y + 1\] - f\[2y\])$, for a
/// table of even length.
pub(crate) fn bind_low<const K: usize>(
    field: &Fqk<K>,
    table: &[Ext<K>],
    r: &Ext<K>,
) -> Vec<Ext<K>> {
    debug_assert!(table.len().is_multiple_of(2), "a table of even length");
    table
        .par_chunks(2)
        .with_min_len(PARALLEL_FROM)
        .map(|pair| field.add(&pair[0], &field.mul(r, &field.sub(&pair[1], &pair[0]))))
        .collect()
}

/// The multilinear extension of a table of $2^\mu$ values at $\mathbf r \in E^\mu$, binding
/// variable $0$ (the least significant bit of the address) first.
pub(crate) fn evaluate<const K: usize>(
    field: &Fqk<K>,
    table: &[Ext<K>],
    point: &[Ext<K>],
) -> Ext<K> {
    debug_assert_eq!(table.len(), 1 << point.len(), "a table of 2^mu values");
    let mut current = table.to_vec();
    for r in point {
        current = bind_low(field, &current, r);
    }
    current.first().copied().unwrap_or_else(|| field.zero())
}

/// $\sum_x a_x b_x$ over two tables of one length.
pub(crate) fn inner<const K: usize>(field: &Fqk<K>, a: &[Ext<K>], b: &[Ext<K>]) -> Ext<K> {
    debug_assert_eq!(a.len(), b.len(), "tables of one length");
    a.iter().zip(b).fold(field.zero(), |acc, (x, y)| {
        field.add(&acc, &field.mul(x, y))
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::{DEGREE, E, p32};
    use kafes_sampling::ShakePrg;
    use kafes_sampling::uniform::uniform_mod_q;

    fn random(field: &Fqk<DEGREE>, seed: u8, count: usize) -> Vec<E> {
        let mut prg = ShakePrg::new(&[seed; 32], b"kafes-akita/test/mle", 0);
        uniform_mod_q(&mut prg, field.modulus(), count * DEGREE)
            .unwrap()
            .as_chunks::<DEGREE>()
            .0
            .iter()
            .map(|c| Ext(*c))
            .collect()
    }

    #[test]
    fn the_eq_table_is_little_endian() {
        let field = p32().unwrap();
        for mu in 0..8 {
            let point = random(&field, mu as u8, mu);
            let table = eq_table(&field, &point);
            assert_eq!(table.len(), 1 << mu);
            for (x, value) in table.iter().enumerate() {
                // Bit j of x against coordinate j of the point.
                let bits: Vec<E> = (0..mu)
                    .map(|j| field.from_base(((x >> j) & 1) as u64))
                    .collect();
                assert_eq!(*value, eq_eval(&field, &point, &bits), "mu = {mu}, x = {x}");
            }
            // The table sums to one.
            let sum = table.iter().fold(field.zero(), |a, b| field.add(&a, b));
            assert_eq!(sum, field.one());
        }
    }

    #[test]
    fn evaluation_binds_the_low_bit_first() {
        let field = p32().unwrap();
        for mu in 0..9 {
            let table = random(&field, 100 + mu as u8, 1 << mu);
            let point = random(&field, 200 + mu as u8, mu);
            let by_folds = evaluate(&field, &table, &point);
            let by_eq = inner(&field, &table, &eq_table(&field, &point));
            assert_eq!(by_folds, by_eq, "mu = {mu}");
            // At a Boolean point the extension is the entry at that address.
            for x in [0usize, (1 << mu) - 1, (1 << mu) / 3] {
                let bits: Vec<E> = (0..mu)
                    .map(|j| field.from_base(((x >> j) & 1) as u64))
                    .collect();
                assert_eq!(
                    evaluate(&field, &table, &bits),
                    table[x],
                    "mu = {mu}, x = {x}"
                );
            }
        }
    }

    /// The paper's Eq. (25): the extension of $\ell \mapsto \alpha^\ell$ over $\ell < 2^\mu$ at
    /// $\mathbf y$ is $\prod_j (1 + y_j (\alpha^{2^j} - 1))$, variable $j$ with the power
    /// $\alpha^{2^j}$, as little-endian addresses give.
    #[test]
    fn powers_have_the_product_form_of_eq_25() {
        let field = p32().unwrap();
        let alpha = random(&field, 7, 1)[0];
        for mu in 0..8 {
            let y = random(&field, 8 + mu as u8, mu);
            let mut powers = Vec::with_capacity(1 << mu);
            let mut p = field.one();
            for _ in 0..1usize << mu {
                powers.push(p);
                p = field.mul(&p, &alpha);
            }
            let mut want = field.one();
            let mut a = alpha;
            for yj in &y {
                let factor = field.add(&field.one(), &field.mul(yj, &field.sub(&a, &field.one())));
                want = field.mul(&want, &factor);
                a = field.square(&a);
            }
            assert_eq!(evaluate(&field, &powers, &y), want, "mu = {mu}");
        }
    }
}
