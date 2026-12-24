//! Multilinear helpers over $E$ in the paper's little-endian variable order (Section 3.4 and
//! App. B.1): a table of $2^\mu$ values is indexed by the address $x = \sum_j x_j 2^j$, so that
//! variable $j$ is bit $j$ of the address, and binding variable $0$ pairs the entries $2y$ and
//! $2y + 1$. kafes-hachi's tables take the opposite order (the first variable as the most
//! significant bit), so the two must not be mixed.

use crate::field::{self, DEGREE, E};
use crate::lanes::{LANES, Lanes};
use core::ops::Range;
use kafes_math::par::prelude::*;
use kafes_math::{Ext, Fqk};
use kafes_simd::Kernels;

/// The pairs (or entries) below which the loops here run on the calling thread: Rayon's dispatch
/// costs more than it saves on smaller tables.
pub(crate) const PARALLEL_FROM: usize = 1 << 10;

/// $\widetilde{eq}(\mathbf a, \mathbf b) = \prod_j (a_j b_j + (1 - a_j)(1 - b_j))$ for points of
/// equal length.
pub(crate) fn eq_eval(field: &Fqk<DEGREE>, a: &[E], b: &[E]) -> E {
    debug_assert_eq!(a.len(), b.len(), "points of one length");
    let one = field.one();
    a.iter().zip(b).fold(one, |acc, (x, y)| {
        let both = field.mul(x, y);
        let neither = field.mul(&field.sub(&one, x), &field.sub(&one, y));
        field.mul(&acc, &field.add(&both, &neither))
    })
}

/// The table $(\widetilde{eq}(\mathbf r, x))_{x < 2^\mu}$ of a point $\mathbf r \in E^\mu$ of
/// canonical coordinates, entry $x$ at its little-endian address: $\prod_j r_j$ over the bits $x_j =
/// 1$ times $\prod_j (1 - r_j)$ over the bits $x_j = 0$. Variable $j$ doubles the table: the entries
/// with bit $j$ set are the previous ones times $r_j$, the others times $1 - r_j$.
pub(crate) fn eq_table(field: &Fqk<DEGREE>, point: &[E]) -> Vec<E> {
    eq_table_from(field, field.one(), point)
}

/// $c \, \widetilde{eq}(\mathbf r, x)$ for every $x$ ([`eq_table`] started from $c$ in place of 1),
/// for canonical $c$ and $\mathbf r$.
pub(crate) fn eq_table_from(field: &Fqk<DEGREE>, c: E, point: &[E]) -> Vec<E> {
    eq_table_with(kafes_simd::kernels(), field, c, point)
}

/// [`eq_table_from`] with the given vector kernels (`kafes_simd::vectorize_with`), for the tests.
pub(crate) fn eq_table_with(kernels: Kernels, field: &Fqk<DEGREE>, c: E, point: &[E]) -> Vec<E> {
    let mut table = Vec::with_capacity(1 << point.len());
    table.push(field.reduce(&c));
    for r in point {
        let n = table.len();
        table.resize(2 * n, field.zero());
        let (low, high) = table.split_at_mut(n);
        low.par_chunks_mut(CHUNK)
            .zip(high.par_chunks_mut(CHUNK))
            .for_each(|(low, high)| {
                kafes_simd::vectorize_with(kernels, EqStep { low, high, r });
            });
    }
    table
}

/// The entries of a table that one task of the loops here takes, in lanes (`crate::lanes`).
pub(crate) const CHUNK: usize = 1 << 12;

/// One variable of [`eq_table_with`] on a chunk: `high` $= r \cdot$ `low`, then `low` $-$= `high`.
struct EqStep<'a> {
    low: &'a mut [E],
    high: &'a mut [E],
    r: &'a E,
}

impl kafes_simd::Vectorize for EqStep<'_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        let r = Lanes::splat(self.r);
        let n = self.low.len();
        let mut i = 0;
        while i + LANES <= n {
            let lo = Lanes::gather(self.low, i, 1);
            let hi = lo.mul(&r);
            hi.scatter(&mut self.high[i..i + LANES]);
            lo.sub(&hi).scatter(&mut self.low[i..i + LANES]);
            i += LANES;
        }
        while i < n {
            self.high[i] = field::mul(&self.low[i], self.r);
            self.low[i] = field::sub(&self.low[i], &self.high[i]);
            i += 1;
        }
    }
}

/// The table with variable $0$ bound to $r$: entry $y$ is $f\[2y\] + r (f\[2y + 1\] - f\[2y\])$, for a
/// table of even length and canonical entries.
pub(crate) fn bind_low(_field: &Fqk<DEGREE>, table: &[E], r: &E) -> Vec<E> {
    bind_with(kafes_simd::kernels(), table, r)
}

/// [`bind_low`] with the given vector kernels (`kafes_simd::vectorize_with`), for the tests.
pub(crate) fn bind_with(kernels: Kernels, table: &[E], r: &E) -> Vec<E> {
    let mut out = Vec::new();
    bind_into(kernels, table, r, &mut out);
    out
}

/// [`bind_with`] into `out`, whose allocation is kept: `out` becomes the bound table, without a
/// new allocation once it has held a table at least that long (the rounds of a sum-check bind
/// into two tables in turn, so that a large table's pages are written only once).
pub(crate) fn bind_into(kernels: Kernels, table: &[E], r: &E, out: &mut Vec<E>) {
    debug_assert!(table.len().is_multiple_of(2), "a table of even length");
    let half = table.len() / 2;
    if out.len() < half {
        out.resize(half, Ext([0u64; DEGREE]));
    } else {
        out.truncate(half);
    }
    out.par_chunks_mut(CHUNK).enumerate().for_each(|(c, out)| {
        let table = &table[2 * c * CHUNK..2 * (c * CHUNK + out.len())];
        kafes_simd::vectorize_with(kernels, Bind { table, r, out });
    });
}

/// [`bind_with`] on a chunk: `out[y]` from the pair $(2y, 2y + 1)$ of `table`.
struct Bind<'a> {
    table: &'a [E],
    r: &'a E,
    out: &'a mut [E],
}

impl kafes_simd::Vectorize for Bind<'_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        let r = Lanes::splat(self.r);
        let n = self.out.len();
        let mut y = 0;
        while y + LANES <= n {
            let a = Lanes::gather(self.table, 2 * y, 2);
            let b = Lanes::gather(self.table, 2 * y + 1, 2);
            a.add(&r.mul(&b.sub(&a)))
                .scatter(&mut self.out[y..y + LANES]);
            y += LANES;
        }
        while y < n {
            let (a, b) = (&self.table[2 * y], &self.table[2 * y + 1]);
            self.out[y] = field::add(a, &field::mul(self.r, &field::sub(b, a)));
            y += 1;
        }
    }
}

/// The multilinear extension of a table of $2^\mu$ canonical values at $\mathbf r \in E^\mu$,
/// binding variable $0$ (the least significant bit of the address) first.
pub(crate) fn evaluate(field: &Fqk<DEGREE>, table: &[E], point: &[E]) -> E {
    debug_assert_eq!(table.len(), 1 << point.len(), "a table of 2^mu values");
    let mut current = table.to_vec();
    for r in point {
        current = bind_low(field, &current, r);
    }
    current.first().copied().unwrap_or_else(|| field.zero())
}

/// $\widetilde{eq}(\mathbf r, x)$ for any address $x < 2^\mu$ of a point $\mathbf r \in E^\mu$: the
/// tables of the low and the high half of its coordinates, whose entries at the two halves of the
/// address multiply to it ([`EqAt::at`]).
pub(crate) struct EqAt {
    low: Vec<E>,
    high: Vec<E>,
    split: usize,
}

impl EqAt {
    /// The tables of `point`.
    pub(crate) fn new(field: &Fqk<DEGREE>, point: &[E]) -> Self {
        let split = point.len() / 2;
        Self {
            low: eq_table(field, &point[..split]),
            high: eq_table(field, &point[split..]),
            split,
        }
    }

    /// $\widetilde{eq}(\mathbf r, x)$, or zero for an address beyond the point's $2^\mu$.
    #[inline(always)]
    pub(crate) fn at(&self, x: usize) -> E {
        let mask = (1 << self.split) - 1;
        match self.high.get(x >> self.split) {
            Some(high) => field::mul(&self.low[x & mask], high),
            None => Ext([0u64; DEGREE]),
        }
    }

    /// [`EqAt::at`] of the addresses $x, \dots, x + 7$ in lanes, for $x$ a multiple of
    /// [`LANES`]: one product in lanes when the low table holds them all.
    #[allow(clippy::needless_range_loop)] // a transpose: lane l of every coordinate
    #[inline(always)]
    pub(crate) fn lanes(&self, x: usize) -> Lanes {
        if self.split >= 3 {
            let mask = (1 << self.split) - 1;
            let low = Lanes::gather(&self.low, x & mask, 1);
            return match self.high.get(x >> self.split) {
                Some(high) => low.mul(&Lanes::splat(high)),
                None => Lanes::zero(),
            };
        }
        let mut out = Lanes::zero();
        for l in 0..LANES {
            let e = self.at(x + l);
            for t in 0..DEGREE {
                out.0[t][l] = e.0[t];
            }
        }
        out
    }
}

/// $\sum_{x \in [lo, hi)} \widetilde{eq}(\mathbf a, x) \widetilde{eq}(\mathbf b, x)$ for points of
/// one length $\mu$ and $hi \le 2^\mu$ (paper, App. C.2, the restricted equality weight). On a
/// Boolean $x$ the product is $\prod_j w_j(x_j)$ with $w_j(0) = (1 - a_j)(1 - b_j)$ and $w_j(1) =
/// a_j b_j$, and the sum over the interval is the difference of two prefix sums ([`prefix_sum`]),
/// $O(\mu)$ operations each, without a table.
pub(crate) fn paired_interval(field: &Fqk<DEGREE>, a: &[E], b: &[E], span: Range<usize>) -> E {
    debug_assert_eq!(a.len(), b.len(), "points of one length");
    let one = field.one();
    let weights: Vec<[E; 2]> = a
        .iter()
        .zip(b)
        .map(|(x, y)| {
            let neither = field.mul(&field.sub(&one, x), &field.sub(&one, y));
            [neither, field.mul(x, y)]
        })
        .collect();
    field.sub(
        &prefix_sum(field, &weights, span.end),
        &prefix_sum(field, &weights, span.start),
    )
}

/// $\sum_{x < n} \prod_j w_j(x_j)$ for bit weights $w_j$ of $\mu$ bits and $n \le 2^\mu$: an
/// $x < n$ agrees with $n$ above the highest bit $j$ where they differ, where $n_j = 1$ and $x_j =
/// 0$, and is free below it, so the sum is $\sum_{j : n_j = 1} \prod_{t > j} w_t(n_t) \, w_j(0)
/// \prod_{t < j} (w_t(0) + w_t(1))$.
fn prefix_sum(field: &Fqk<DEGREE>, w: &[[E; 2]], n: usize) -> E {
    let mu = w.len();
    let mut totals = Vec::with_capacity(mu + 1);
    totals.push(field.one());
    for (j, [w0, w1]) in w.iter().enumerate() {
        totals.push(field.mul(&totals[j], &field.add(w0, w1)));
    }
    if n >> mu != 0 {
        debug_assert_eq!(n, 1 << mu, "at most 2^mu");
        return totals[mu];
    }
    let (mut sum, mut high) = (field.zero(), field.one());
    for j in (0..mu).rev() {
        let bit = (n >> j) & 1;
        if bit == 1 {
            sum = field.add(&sum, &field.mul(&high, &field.mul(&w[j][0], &totals[j])));
        }
        high = field.mul(&high, &w[j][bit]);
    }
    sum
}

/// $\sum_x a_x b_x$ over two tables of one length.
pub(crate) fn inner(field: &Fqk<DEGREE>, a: &[E], b: &[E]) -> E {
    debug_assert_eq!(a.len(), b.len(), "tables of one length");
    a.iter().zip(b).fold(field.zero(), |acc, (x, y)| {
        field.add(&acc, &field.mul(x, y))
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::p32;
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

    /// Point evaluations of eq are the entries of the table, zero beyond it, and a table started
    /// from c is c times the table.
    #[test]
    fn point_evaluations_are_the_entries_of_the_table() {
        let field = p32().unwrap();
        for mu in [0usize, 1, 2, 5, 8] {
            let point = random(&field, 50 + mu as u8, mu);
            let table = eq_table(&field, &point);
            let at = EqAt::new(&field, &point);
            for (x, value) in table.iter().enumerate() {
                assert_eq!(at.at(x), *value, "mu = {mu}, x = {x}");
            }
            assert_eq!(at.at(1 << mu), field.zero());
            let c = random(&field, 60, 1)[0];
            let scaled = eq_table_from(&field, c, &point);
            for (x, value) in table.iter().enumerate() {
                assert_eq!(scaled[x], field.mul(&c, value), "mu = {mu}, x = {x}");
            }
        }
    }

    /// The restricted equality weight over intervals is the sum of the products of the tables, for
    /// empty, aligned, unaligned and whole intervals.
    #[test]
    fn paired_intervals_are_sums_of_products() {
        let field = p32().unwrap();
        for mu in [0usize, 1, 3, 6, 9] {
            let a = random(&field, 70 + mu as u8, mu);
            let b = random(&field, 80 + mu as u8, mu);
            let (ta, tb) = (eq_table(&field, &a), eq_table(&field, &b));
            let n = 1usize << mu;
            for (lo, hi) in [
                (0, 0),
                (0, n),
                (0, n / 2),
                (n / 3, n),
                (n / 5, 2 * n / 3),
                (n / 2, n / 2),
            ] {
                let want = (lo..hi).fold(field.zero(), |acc, x| {
                    field.add(&acc, &field.mul(&ta[x], &tb[x]))
                });
                assert_eq!(
                    paired_interval(&field, &a, &b, lo..hi),
                    want,
                    "mu = {mu}, {lo}..{hi}"
                );
            }
        }
    }

    /// The tables and the bindings of every choice of vector instructions are those of the
    /// field's arithmetic, at lengths below, at and above a lane and a chunk.
    #[test]
    fn every_choice_of_kernels_gives_the_same_tables() {
        let field = p32().unwrap();
        for mu in [1usize, 3, 4, 13, 14] {
            let point = random(&field, 90 + mu as u8, mu);
            let c = random(&field, 91, 1)[0];
            let table = random(&field, 92 + mu as u8, 1 << mu);
            let r = random(&field, 93, 1)[0];
            let mut eq = vec![c];
            for x in &point {
                let high: Vec<E> = eq.iter().map(|e| field.mul(e, x)).collect();
                let low: Vec<E> = eq.iter().zip(&high).map(|(e, h)| field.sub(e, h)).collect();
                eq = [low, high].concat();
            }
            let bound: Vec<E> = table
                .chunks(2)
                .map(|p| field.add(&p[0], &field.mul(&r, &field.sub(&p[1], &p[0]))))
                .collect();
            for kernels in kafes_simd::vectorize_choices() {
                assert_eq!(eq_table_with(kernels, &field, c, &point), eq, "mu = {mu}");
                assert_eq!(bind_with(kernels, &table, &r), bound, "mu = {mu}");
            }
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
