//! The tables of the fused relation sum-check of a fold (`crate::fold`, step 4) and their rounds:
//! the summand $p = \tilde w m + k \tilde w (\tilde w + 1)$ of degree 3 over the successor witness
//! $w$, the batched row $m$ and the range weights $k$, in the standard format.
//!
//! **Rounds** (`crate::sumcheck::Rounds`). The round polynomials are those of the generic engine
//! on the terms $w m$, $k w w$ and $k w$, computed from the structure: at each node $z$ of a pair,
//! $p = w(z)(m(z) + (w(z) + 1) k(z))$, two products. Before the first round binds it the witness
//! is a table of small integers, its digits, and the first round sums $c_1 m(z) + c_2 k(z)$ for
//! the integers $c_1 = w(z)$ and $c_2 = w(z)(w(z) + 1)$ and the coordinates of $m$ and $k$, by
//! pairs of digits when they are few, exactly in `i128`, reduced once per node. The bound of
//! [`SMALL`] keeps every term within `i64`, and a witness with larger entries takes the products
//! in $E$ from the first round on. The first binding gives $w(r) = w_0 + r (w_1 - w_0)$ from the
//! integers.
//!
//! **The weights $k$** ([`Weights`]) are $\gamma \widetilde{eq}(r_{virt}, \cdot)$ and a sparse part on
//! the positions $I_{bin}$ of the chains' digits (`crate::fold`, step 4), and are never written
//! out: binding the variable of an equality factor $\widetilde{eq}(\rho_j, \cdot)$ at $r$ leaves
//! the factor $\rho_j r + (1 - \rho_j)(1 - r)$, so after $j$ rounds $k$ is $c_j
//! \widetilde{eq}(\rho_{\ge j}, \cdot)$ plus the bound sparse part. A round reads the equality weight
//! of each pair from two short tables (`crate::mle::EqAt`), and the summand is linear in $k$, so the
//! sparse part adds its own sum over its few pairs.

use crate::Result;
use crate::field::{self, DEGREE, E, P32};
use crate::lanes::{LANES, Lanes, Sums};
use crate::mle::{self, CHUNK, EqAt, PARALLEL_FROM};
use crate::sumcheck::Rounds;
use kafes_math::par::loops::*;
use kafes_math::{Ext, Fqk};
use kafes_simd::Kernels;

/// The largest $|w|$ of the integer first round: with at most four nodes, $|c_1| < 2^{13}$,
/// $|c_2| < 2^{26}$ and the coordinates extended over the integers are below $2^{34}$ in absolute
/// value, so that each term $c_1 m_t(z) + c_2 k_t(z)$ is below $2^{61}$.
const SMALL: i64 = 1 << 10;

/// The nodes of a round: the degree 3 of the summand and one more.
const NODES: usize = 4;

/// The witness: its digits before the first round, elements of $E$ after it.
enum Witness {
    Small(Vec<i64>),
    Field(Vec<E>),
}

/// The range weights $k = c \, \widetilde{eq}(\rho, \cdot) + S$ (module documentation): the scale $c$,
/// the point $\rho$ of the variables still free, and the sparse part $S$ by address, sorted, with
/// no address twice.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Weights {
    scale: E,
    point: Vec<E>,
    sparse: Vec<(usize, E)>,
}

impl Weights {
    /// $c \, \widetilde{eq}(\rho, \cdot) + S$ for canonical $c$ and $\rho$ and the sparse part
    /// `sparse` (addresses below $2^{|\rho|}$, in any order, the values of an address that appears
    /// twice added).
    pub(crate) fn new(scale: E, point: Vec<E>, mut sparse: Vec<(usize, E)>) -> Self {
        sparse.sort_by_key(|(x, _)| *x);
        let mut merged: Vec<(usize, E)> = Vec::with_capacity(sparse.len());
        for (x, v) in sparse {
            match merged.last_mut() {
                Some((y, w)) if *y == x => *w = field::add(w, &v),
                _ => merged.push((x, v)),
            }
        }
        Self {
            scale,
            point,
            sparse: merged,
        }
    }

    /// The table of $k$, $2^{|\rho|}$ entries (for the tests).
    #[cfg(test)]
    pub(crate) fn table(&self, field: &Fqk<DEGREE>) -> Vec<E> {
        let mut k = mle::eq_table_from(field, self.scale, &self.point);
        for (x, v) in &self.sparse {
            k[*x] = field.add(&k[*x], v);
        }
        k
    }

    /// The factors of the pair $(2y, 2y + 1)$ of the current round: $k(2y + b) = c_b E(y) + S(2y +
    /// b)$ with $c_0 = c (1 - \rho_0)$, $c_1 = c \rho_0$ and $E(y) = \widetilde{eq}(\rho_{\ge 1}, y)$,
    /// whose tables are returned.
    fn round(&self, field: &Fqk<DEGREE>) -> ([E; 2], EqAt) {
        let rho = self.point[0];
        let one_minus = field::sub(&field.one(), &rho);
        let scales = [
            field::mul(&self.scale, &one_minus),
            field::mul(&self.scale, &rho),
        ];
        (scales, EqAt::new(field, &self.point[1..]))
    }

    /// The weights bound at $r$ in their first variable.
    fn bind(&mut self, field: &Fqk<DEGREE>, r: &E) {
        let rho = self.point.remove(0);
        // rho r + (1 - rho)(1 - r).
        let one = field.one();
        let both = field::mul(&rho, r);
        let neither = field::mul(&field::sub(&one, &rho), &field::sub(&one, r));
        self.scale = field::mul(&self.scale, &field::add(&both, &neither));
        let mut bound: Vec<(usize, E)> = Vec::with_capacity(self.sparse.len());
        let mut i = 0;
        while i < self.sparse.len() {
            let y = self.sparse[i].0 >> 1;
            let (mut a, mut b) = (field.zero(), field.zero());
            while i < self.sparse.len() && self.sparse[i].0 >> 1 == y {
                let (x, v) = self.sparse[i];
                if x & 1 == 0 {
                    a = v;
                } else {
                    b = v;
                }
                i += 1;
            }
            bound.push((y, field::add(&a, &field::mul(r, &field::sub(&b, &a)))));
        }
        self.sparse = bound;
    }

    /// $k$ after the last round.
    fn value(&self) -> E {
        match self.sparse.first() {
            Some((0, v)) => field::add(&self.scale, v),
            _ => self.scale,
        }
    }
}

/// The tables $(w, m)$ and the weights $k$ of the fused sum-check (module documentation).
pub(crate) struct Fused {
    w: Witness,
    m: Vec<E>,
    k: Weights,
    variables: usize,
    /// The tables that the next binding of $w$ and $m$ writes into, kept between rounds
    /// (`crate::mle::bind_into`).
    spare: [Vec<E>; 2],
    /// The vector kernels of the rounds and bindings (`kafes_simd::kernels`, or a choice of the
    /// tests).
    kernels: Kernels,
}

impl Fused {
    /// The tables of the witness `w` (signed entries, read modulo $q$, taken as it is when they are
    /// small) and the batched row `m`, of one power-of-two length, and the range weights `k` over
    /// as many variables.
    ///
    /// # Errors
    /// [`crate::Error::Shape`] for tables of different lengths, a length that is not a power of
    /// two, or weights over another number of variables.
    pub(crate) fn new(field: &Fqk<DEGREE>, w: Vec<i64>, m: Vec<E>, k: Weights) -> Result<Self> {
        let n = w.len();
        if !n.is_power_of_two()
            || m.len() != n
            || 1usize.checked_shl(k.point.len() as u32) != Some(n)
            || k.sparse.last().is_some_and(|(x, _)| *x >= n)
        {
            return Err(crate::Error::Shape(
                "the tables of a summand have one power-of-two length".into(),
            ));
        }
        let small = w.iter().all(|x| x.unsigned_abs() <= SMALL as u64);
        let w = if small {
            Witness::Small(w)
        } else {
            Witness::Field(w.iter().map(|x| field::from_i64(field, *x)).collect())
        };
        Ok(Self {
            w,
            m,
            k,
            variables: n.trailing_zeros() as usize,
            spare: [Vec::new(), Vec::new()],
            kernels: kafes_simd::kernels(),
        })
    }

    /// The tables with the given vector kernels (for the tests).
    #[cfg(test)]
    fn with_kernels(mut self, kernels: Kernels) -> Self {
        self.kernels = kernels;
        self
    }

    /// The witness at entry $x$.
    fn witness(&self, x: usize) -> E {
        match &self.w {
            Witness::Small(w) => small_element(w[x]),
            Witness::Field(w) => w[x],
        }
    }

    /// The sum of $S(z) w(z) (w(z) + 1)$ over the pairs that the sparse part $S$ of $k$ meets, at
    /// the nodes: the share of $S$ in the round, which is linear in $k$.
    fn sparse_values(&self, field: &Fqk<DEGREE>, nodes: usize) -> Vec<E> {
        let mut out = vec![field.zero(); nodes];
        let sparse = &self.k.sparse;
        let mut i = 0;
        while i < sparse.len() {
            let y = sparse[i].0 >> 1;
            let (mut sa, mut sb) = (field.zero(), field.zero());
            while i < sparse.len() && sparse[i].0 >> 1 == y {
                let (x, v) = sparse[i];
                if x & 1 == 0 {
                    sa = v;
                } else {
                    sb = v;
                }
                i += 1;
            }
            let (wa, wb) = (self.witness(2 * y), self.witness(2 * y + 1));
            let (dw, ds) = (field::sub(&wb, &wa), field::sub(&sb, &sa));
            let (mut wz, mut sz) = (wa, sa);
            for (z, slot) in out.iter_mut().enumerate() {
                if z > 0 {
                    wz = field::add(&wz, &dw);
                    sz = field::add(&sz, &ds);
                }
                let u = field::add(&field::mul(&wz, &wz), &wz);
                *slot = field::add(slot, &field::mul(&sz, &u));
            }
        }
        out
    }
}

/// $p$ at the nodes of the first round from sums by pairs of digits, when there are few: with
/// $m(z) = (1 - z) m_0 + z m_1$ and $k(z) = (1 - z) c_0 E + z c_1 E$ for the equality weight $E$ of
/// the pair, the node value of a pair depends on its digits $(w_0, w_1)$ and on $m_0$, $m_1$ and
/// $E$ linearly, so their sums over the pairs of each pair of digits (unreduced on words, canonical
/// coordinates below $2^{32}$ and fewer than $2^{31}$ pairs) give the round with $O(1)$ work per
/// pair of digits, the sparse part of $k$ apart. `None` when the pairs of digits are too many for
/// that to pay.
fn class_values(w: &[i64], m: &[E], scales: &[E; 2], eq: &EqAt, nodes: usize) -> Option<Vec<E>> {
    let pairs = w.len() / 2;
    let (low, high) = (w.iter().min()?, w.iter().max()?);
    let classes = usize::try_from(high - low).ok()? + 1;
    if classes.checked_mul(classes)? > pairs / 4 {
        return None;
    }
    let cells = classes * classes;
    // Per pair of digits: the sums of m_0, m_1 and E, coordinate by coordinate.
    let zero = || vec![[[0u64; DEGREE]; 3]; cells];
    let sums = (0..pairs)
        .into_par_iter()
        .with_min_len(PARALLEL_FROM)
        .fold(zero, |mut sums, y| {
            let a = (w[2 * y] - low) as usize;
            let b = (w[2 * y + 1] - low) as usize;
            let e = eq.at(y);
            let cell = &mut sums[a * classes + b];
            for t in 0..DEGREE {
                cell[0][t] += m[2 * y].0[t];
                cell[1][t] += m[2 * y + 1].0[t];
                cell[2][t] += e.0[t];
            }
            sums
        })
        .reduce(zero, |mut a, b| {
            for (x, y) in a.iter_mut().zip(&b) {
                for (u, v) in x.iter_mut().zip(y) {
                    for t in 0..DEGREE {
                        u[t] += v[t];
                    }
                }
            }
            a
        });
    // The node values from the sums, exactly over the integers: each sum reduced below q, the
    // weights k_0 = c_0 E and k_1 = c_1 E in E, and the small integers c_1 = w(z), c_2 = w(z)(w(z)
    // + 1), (1 - z) and z as factors.
    let q = i128::from(P32);
    let mut acc = vec![[0i128; DEGREE]; nodes];
    for (cell, s) in sums.iter().enumerate() {
        if s.iter().all(|x| x.iter().all(|c| *c == 0)) {
            continue;
        }
        let (wa, wb) = ((cell / classes) as i64 + low, (cell % classes) as i64 + low);
        let e = Ext(s[2].map(|c| c % P32));
        let (ka, kb) = (field::mul(&scales[0], &e), field::mul(&scales[1], &e));
        let r: [[i128; DEGREE]; 4] = [
            s[0].map(|c| i128::from(c % P32)),
            s[1].map(|c| i128::from(c % P32)),
            ka.0.map(i128::from),
            kb.0.map(i128::from),
        ];
        for (z, slot) in acc.iter_mut().enumerate() {
            let z = z as i64;
            let c1 = i128::from(wa + z * (wb - wa));
            let c2 = c1 * (c1 + 1) % q;
            let (one_minus, z) = (i128::from(1 - z), i128::from(z));
            for t in 0..DEGREE {
                let m = one_minus * r[0][t] + z * r[1][t];
                let k = one_minus * r[2][t] + z * r[3][t];
                slot[t] = (slot[t] + (c1 % q) * (m % q) + c2 * (k % q)) % q;
            }
        }
    }
    Some(
        acc.iter()
            .map(|a| Ext(a.map(|c| c.rem_euclid(q) as u64)))
            .collect(),
    )
}

/// $p$ at the nodes $z = 0, \dots,$ `nodes` $- 1$ of the pairs of the first round, from the digits
/// pair by pair (module documentation), the sparse part of $k$ apart.
fn small_values(w: &[i64], m: &[E], scales: &[E; 2], eq: &EqAt, nodes: usize) -> Vec<E> {
    let pairs = w.len() / 2;
    let zero = || vec![[0i128; DEGREE]; nodes];
    let sums = (0..pairs)
        .into_par_iter()
        .with_min_len(PARALLEL_FROM)
        .fold(zero, |mut acc, y| {
            let (wa, wb) = (w[2 * y], w[2 * y + 1]);
            let dw = wb - wa;
            let e = eq.at(y);
            let (ka, kb) = (field::mul(&scales[0], &e), field::mul(&scales[1], &e));
            let (ma, mb) = (&m[2 * y].0, &m[2 * y + 1].0);
            for t in 0..DEGREE {
                let (mut mz, dm) = (ma[t] as i64, mb[t] as i64 - ma[t] as i64);
                let (mut kz, dk) = (ka.0[t] as i64, kb.0[t] as i64 - ka.0[t] as i64);
                let mut c1 = wa;
                for slot in acc.iter_mut() {
                    let c2 = c1 * (c1 + 1);
                    slot[t] += i128::from(c1 * mz + c2 * kz);
                    c1 += dw;
                    mz += dm;
                    kz += dk;
                }
            }
            acc
        })
        .reduce(zero, |mut a, b| {
            for (x, y) in a.iter_mut().zip(&b) {
                for t in 0..DEGREE {
                    x[t] += y[t];
                }
            }
            a
        });
    sums.iter()
        .map(|s| {
            let mut out = [0u64; DEGREE];
            for t in 0..DEGREE {
                out[t] = s[t].rem_euclid(i128::from(P32)) as u64;
            }
            Ext(out)
        })
        .collect()
}

/// $p$ at the nodes of the pairs of a later round, in $E$: two products a node and the products of
/// the equality weight by $c_0$ and $c_1$, in lanes on chunks of pairs (`crate::lanes`), with the
/// given vector kernels, the sparse part of $k$ apart.
fn field_values(kernels: Kernels, w: &[E], m: &[E], scales: &[E; 2], eq: &EqAt) -> Vec<E> {
    let pairs = w.len() / 2;
    let chunks = pairs.div_ceil(CHUNK);
    (0..chunks)
        .into_par_iter()
        .map(|c| {
            let pairs = c * CHUNK..((c + 1) * CHUNK).min(pairs);
            let sums = kafes_simd::vectorize_with(
                kernels,
                Round {
                    w,
                    m,
                    scales,
                    eq,
                    pairs,
                },
            );
            sums.map(|s| s.total())
        })
        .reduce(
            || [Ext([0u64; DEGREE]); NODES],
            |mut a, b| {
                for (x, y) in a.iter_mut().zip(&b) {
                    *x = field::add(x, y);
                }
                a
            },
        )
        .to_vec()
}

/// [`field_values`] on a chunk of pairs, which starts at a multiple of [`LANES`]: the sums at the
/// nodes, unreduced in lanes.
struct Round<'a> {
    w: &'a [E],
    m: &'a [E],
    scales: &'a [E; 2],
    eq: &'a EqAt,
    pairs: core::ops::Range<usize>,
}

impl kafes_simd::Vectorize for Round<'_> {
    type Output = [Sums; NODES];

    #[inline(always)]
    fn run(self) -> [Sums; NODES] {
        let (w, m) = (self.w, self.m);
        let (c0, c1) = (Lanes::splat(&self.scales[0]), Lanes::splat(&self.scales[1]));
        let mut acc = [Sums::zero(); NODES];
        let mut y = self.pairs.start;
        while y + LANES <= self.pairs.end {
            let (wa, wb) = (Lanes::gather(w, 2 * y, 2), Lanes::gather(w, 2 * y + 1, 2));
            let (ma, mb) = (Lanes::gather(m, 2 * y, 2), Lanes::gather(m, 2 * y + 1, 2));
            let e = self.eq.lanes(y);
            let (ka, kb) = (c0.mul(&e), c1.mul(&e));
            let (dw, dm, dk) = (wb.sub(&wa), mb.sub(&ma), kb.sub(&ka));
            let (mut wz, mut mz, mut kz) = (wa, ma, ka);
            for (z, sums) in acc.iter_mut().enumerate() {
                if z > 0 {
                    wz = wz.add(&dw);
                    mz = mz.add(&dm);
                    kz = kz.add(&dk);
                }
                // m + (w + 1) k = m + w k + k.
                let g = mz.add(&wz.mul(&kz)).add(&kz);
                sums.add(&wz.mul(&g));
            }
            y += LANES;
        }
        while y < self.pairs.end {
            let (wa, wb) = (w[2 * y], w[2 * y + 1]);
            let (ma, mb) = (m[2 * y], m[2 * y + 1]);
            let e = self.eq.at(y);
            let (ka, kb) = (
                field::mul(&self.scales[0], &e),
                field::mul(&self.scales[1], &e),
            );
            let (dw, dm, dk) = (
                field::sub(&wb, &wa),
                field::sub(&mb, &ma),
                field::sub(&kb, &ka),
            );
            let (mut wz, mut mz, mut kz) = (wa, ma, ka);
            for (z, sums) in acc.iter_mut().enumerate() {
                if z > 0 {
                    wz = field::add(&wz, &dw);
                    mz = field::add(&mz, &dm);
                    kz = field::add(&kz, &dk);
                }
                let g = field::add(&field::add(&mz, &field::mul(&wz, &kz)), &kz);
                sums.add_one(&field::mul(&wz, &g));
            }
            y += 1;
        }
        acc
    }
}

impl Rounds<DEGREE> for Fused {
    fn variables(&self) -> usize {
        self.variables
    }

    fn degree(&self) -> usize {
        3
    }

    fn values(&self, field: &Fqk<DEGREE>, weights: Option<&[E]>, nodes: usize) -> Vec<E> {
        debug_assert!(weights.is_none(), "the standard format");
        let (scales, eq) = self.k.round(field);
        let dense = match &self.w {
            Witness::Small(w) if nodes <= NODES => class_values(w, &self.m, &scales, &eq, nodes)
                .unwrap_or_else(|| small_values(w, &self.m, &scales, &eq, nodes)),
            Witness::Small(w) => {
                let w: Vec<E> = w.iter().map(|x| small_element(*x)).collect();
                field_values(self.kernels, &w, &self.m, &scales, &eq)
            }
            Witness::Field(w) => field_values(self.kernels, w, &self.m, &scales, &eq),
        };
        let sparse = self.sparse_values(field, nodes);
        dense
            .iter()
            .zip(&sparse)
            .map(|(a, b)| field::add(a, b))
            .collect()
    }

    fn bind(&mut self, field: &Fqk<DEGREE>, r: &E) {
        let [spare_w, spare_m] = &mut self.spare;
        match &mut self.w {
            Witness::Small(w) => {
                let bound = w
                    .par_chunks(2)
                    .with_min_len(PARALLEL_FROM)
                    .map(|p| {
                        let d = field.zq().from_i64(p[1] - p[0]);
                        field::add(&small_element(p[0]), &field::scale(r, d))
                    })
                    .collect();
                self.w = Witness::Field(bound);
            }
            Witness::Field(w) => {
                mle::bind_into(self.kernels, w, r, spare_w);
                core::mem::swap(w, spare_w);
            }
        }
        mle::bind_into(self.kernels, &self.m, r, spare_m);
        core::mem::swap(&mut self.m, spare_m);
        self.k.bind(field, r);
        self.variables = self.variables.saturating_sub(1);
    }

    fn evaluations(&self) -> Vec<E> {
        vec![self.witness(0), self.m[0], self.k.value()]
    }

    fn combine(&self, field: &Fqk<DEGREE>, values: &[E]) -> Result<E> {
        let [w, m, k] = values else {
            return Err(crate::Error::Shape("a factor names no value".into()));
        };
        // w m + k w w + k w, the terms of `crate::fold`.
        let ww = field.mul(w, w);
        Ok(field.add(
            &field.add(&field.mul(w, m), &field.mul(k, &ww)),
            &field.mul(k, w),
        ))
    }
}

/// The element of $E$ of a small signed integer.
fn small_element(x: i64) -> E {
    let mut out = [0u64; DEGREE];
    out[0] = x.rem_euclid(P32 as i64) as u64;
    Ext(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::p32;
    use crate::fs::Fs;
    use crate::sumcheck::{self, Shape, Summand, Term};
    use crate::testing::{digits, points};

    /// The fused tables prove with the messages, the point and the table values of the generic
    /// engine on the terms $w m$, $k w w$ and $k w$ with the table of the weights, for digits of
    /// every range, with and without a sparse part (at the ends of the table, on both entries of
    /// a pair and on one), for a witness beyond the integer bound, without the checks of the
    /// claim, and for every choice of vector instructions.
    #[test]
    fn the_fused_rounds_are_the_generic_ones() {
        let field = p32().unwrap();
        for (mu, b, big, sparse) in [
            (1usize, 4u64, false, false),
            (2, 4, false, true),
            (5, 16, false, true),
            (8, 64, false, false),
            (6, 8, true, true),
            (14, 8, false, true),
        ] {
            let n = 1usize << mu;
            let mut w = digits(mu as u8, b, n);
            if big {
                w[3] = 1 << 40;
                w[0] = -(1 << 20);
            }
            let m = points(10 + mu as u8, n);
            let rho = points(20 + mu as u8, mu);
            let gamma = points(30 + mu as u8, 1)[0];
            let entries = if sparse {
                let s = points(40 + mu as u8, 5);
                vec![
                    (0, s[0]),
                    (n - 1, s[1]),
                    (n / 2, s[2]),
                    (n / 2 + 1, s[3]),
                    (n / 2, s[4]),
                ]
            } else {
                Vec::new()
            };
            let k = Weights::new(gamma, rho, entries);
            let table: Vec<E> = w.iter().map(|x| field::from_i64(&field, *x)).collect();
            let terms: Vec<Term<DEGREE>> = [vec![0, 1], vec![2, 0, 0], vec![2, 0]]
                .into_iter()
                .map(|factors| Term {
                    coefficient: field.one(),
                    factors,
                })
                .collect();
            let generic = Summand::new(vec![table, m.clone(), k.table(&field)], terms).unwrap();
            let claim = (0..n).fold(field.zero(), |acc, x| {
                field.add(&acc, &generic.value(&field, x))
            });
            let shape = Shape::standard(mu, 3);
            for strict in [true, false] {
                let claim = if strict { claim } else { field.one() };
                let mut generic_fs = Fs::new(&[1; 32]);
                let summand = generic.clone();
                let want = if strict {
                    sumcheck::prove(&field, &mut generic_fs, &shape, &claim, summand).unwrap()
                } else {
                    sumcheck::prove_relaxed(&field, &mut generic_fs, &shape, &claim, summand)
                        .unwrap()
                };
                for kernels in kafes_simd::vectorize_choices() {
                    let mut fused_fs = Fs::new(&[1; 32]);
                    let fused = Fused::new(&field, w.clone(), m.clone(), k.clone())
                        .unwrap()
                        .with_kernels(kernels);
                    let got = sumcheck::prove_rounds(
                        &field,
                        &mut fused_fs,
                        &shape,
                        &claim,
                        fused,
                        strict,
                    )
                    .unwrap();
                    assert_eq!(got, want, "mu = {mu}, b = {b}, strict = {strict}");
                    assert_eq!(generic_fs.digest(), fused_fs.digest());
                }
            }
        }
    }
}
