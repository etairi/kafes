//! The tables of the fused relation sum-check of a fold (`crate::fold`, step 4) and their rounds:
//! the summand $p = \tilde w m + k \tilde w (\tilde w + 1)$ of degree 3 over the successor witness
//! $w$, the batched row $m$ and the range weights $k$, in the standard format.
//!
//! **Rounds** (`crate::sumcheck::Rounds`). The round polynomials are those of the generic engine
//! on the terms $w m$, $k w w$ and $k w$, computed from the structure: at each node $z$ of a pair,
//! $p = w(z)(m(z) + (w(z) + 1) k(z))$, two products. Before the first round binds it the witness
//! is a table of small integers, its digits, and the first round sums $c_1 m(z) + c_2 k(z)$ for
//! the integers $c_1 = w(z)$ and $c_2 = w(z)(w(z) + 1)$ and the coordinates of $m$ and $k$ extended
//! over the integers, exactly in `i128`, reduced once per node: no product in $E$. The bound of
//! [`SMALL`] keeps every term within `i64`, and a witness with larger entries takes the products
//! in $E$ from the first round on. The first binding gives $w(r) = w_0 + r (w_1 - w_0)$ from the
//! integers.

use crate::Result;
use crate::field::{self, DEGREE, E, P32};
use crate::lanes::{LANES, Lanes, Sums};
use crate::mle::{self, CHUNK, PARALLEL_FROM};
use crate::sumcheck::Rounds;
use kafes_math::par::prelude::*;
use kafes_math::{Ext, Fqk};
use kafes_simd::Kernels;

/// The largest $|w|$ of the integer first round: with at most four nodes, $|c_1| < 2^{13}$,
/// $|c_2| < 2^{26}$ and the coordinates extended over the integers are below $2^{34}$ in absolute
/// value, so that each term $c_1 m_t(z) + c_2 k_t(z)$ is below $2^{61}$.
const SMALL: i64 = 1 << 10;

/// The most nodes of the integer first round (the degree 3 of the summand and one more).
const SMALL_NODES: usize = 4;

/// The witness: its digits before the first round, elements of $E$ after it.
enum Witness {
    Small(Vec<i64>),
    Field(Vec<E>),
}

/// The tables $(w, m, k)$ of the fused sum-check (module documentation).
pub(crate) struct Fused {
    w: Witness,
    m: Vec<E>,
    k: Vec<E>,
    variables: usize,
    /// The tables that the next binding of $w$, $m$ and $k$ writes into, kept between rounds
    /// (`crate::mle::bind_into`).
    spare: [Vec<E>; 3],
    /// The values of the next round, when the binding computed them in its pass ([`Bound`]).
    next: Option<Vec<E>>,
    /// The vector kernels of the rounds and bindings (`kafes_simd::kernels`, or a choice of the
    /// tests).
    kernels: Kernels,
}

impl Fused {
    /// The tables of the witness `w` (signed entries, read modulo $q$), the batched row `m` and the
    /// range weights `k`, of one power-of-two length.
    ///
    /// # Errors
    /// [`crate::Error::Shape`] for tables of different lengths or a length that is not a power of
    /// two.
    pub(crate) fn new(field: &Fqk<DEGREE>, w: &[i64], m: Vec<E>, k: Vec<E>) -> Result<Self> {
        let n = w.len();
        if !n.is_power_of_two() || m.len() != n || k.len() != n {
            return Err(crate::Error::Shape(
                "the tables of a summand have one power-of-two length".into(),
            ));
        }
        let small = w.iter().all(|x| x.unsigned_abs() <= SMALL as u64);
        let w = if small {
            Witness::Small(w.to_vec())
        } else {
            Witness::Field(w.iter().map(|x| field::from_i64(field, *x)).collect())
        };
        Ok(Self {
            w,
            m,
            k,
            variables: n.trailing_zeros() as usize,
            spare: [Vec::new(), Vec::new(), Vec::new()],
            next: None,
            kernels: kafes_simd::kernels(),
        })
    }

    /// The tables with the given vector kernels (for the tests).
    #[cfg(test)]
    fn with_kernels(mut self, kernels: Kernels) -> Self {
        self.kernels = kernels;
        self
    }
}

/// $p$ at the nodes of the first round from sums by pairs of digits, when there are few: with
/// $m(z) = (1 - z) m_0 + z m_1$ and the same for $k$, the node value of a pair depends on its
/// digits $(w_0, w_1)$ and on $m_0, m_1, k_0, k_1$ linearly, so the sums of $m_0, m_1, k_0, k_1$
/// over the pairs of each pair of digits (unreduced on words, canonical coordinates below $2^{32}$
/// and fewer than $2^{31}$ pairs) give the round with $O(1)$ work per pair of digits. `None` when
/// the pairs of digits are too many for that to pay.
fn class_values(w: &[i64], m: &[E], k: &[E], nodes: usize) -> Option<Vec<E>> {
    let pairs = w.len() / 2;
    let (low, high) = (w.iter().min()?, w.iter().max()?);
    let classes = usize::try_from(high - low).ok()? + 1;
    if classes.checked_mul(classes)? > pairs / 4 {
        return None;
    }
    let cells = classes * classes;
    // Per pair of digits: the sums of m_0, m_1, k_0, k_1, coordinate by coordinate.
    let zero = || vec![[[0u64; DEGREE]; 4]; cells];
    let sums = (0..pairs)
        .into_par_iter()
        .with_min_len(PARALLEL_FROM)
        .fold(zero, |mut sums, y| {
            let a = (w[2 * y] - low) as usize;
            let b = (w[2 * y + 1] - low) as usize;
            let cell = &mut sums[a * classes + b];
            for t in 0..DEGREE {
                cell[0][t] += m[2 * y].0[t];
                cell[1][t] += m[2 * y + 1].0[t];
                cell[2][t] += k[2 * y].0[t];
                cell[3][t] += k[2 * y + 1].0[t];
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
    // The node values from the sums, exactly over the integers: each sum reduced below q, and the
    // small integers c_1 = w(z), c_2 = w(z)(w(z) + 1), (1 - z) and z as factors.
    let q = i128::from(P32);
    let mut acc = vec![[0i128; DEGREE]; nodes];
    for (cell, s) in sums.iter().enumerate() {
        let (wa, wb) = ((cell / classes) as i64 + low, (cell % classes) as i64 + low);
        let r: [[i128; DEGREE]; 4] = s.map(|x| x.map(|c| i128::from(c % P32)));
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
/// (module documentation).
fn small_values(w: &[i64], m: &[E], k: &[E], nodes: usize) -> Vec<E> {
    let pairs = w.len() / 2;
    let zero = || vec![[0i128; DEGREE]; nodes];
    let sums = (0..pairs)
        .into_par_iter()
        .with_min_len(PARALLEL_FROM)
        .fold(zero, |mut acc, y| {
            let (wa, wb) = (w[2 * y], w[2 * y + 1]);
            let dw = wb - wa;
            let (ma, mb, ka, kb) = (&m[2 * y].0, &m[2 * y + 1].0, &k[2 * y].0, &k[2 * y + 1].0);
            for t in 0..DEGREE {
                let (mut mz, dm) = (ma[t] as i64, mb[t] as i64 - ma[t] as i64);
                let (mut kz, dk) = (ka[t] as i64, kb[t] as i64 - ka[t] as i64);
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
            kafes_math::Ext(out)
        })
        .collect()
}

/// The nodes of a round of the fused sum-check: its degree 3 and one more.
const NODES: usize = 4;

/// $p$ at the nodes of the pairs of a later round, in $E$: two products a node, in lanes on
/// chunks of pairs (`crate::lanes`), with the given vector kernels.
fn field_values(kernels: Kernels, w: &[E], m: &[E], k: &[E], nodes: usize) -> Vec<E> {
    debug_assert_eq!(nodes, NODES, "the nodes of degree 3");
    let pairs = w.len() / 2;
    let chunks = pairs.div_ceil(CHUNK);
    (0..chunks)
        .into_par_iter()
        .map(|c| {
            let pairs = c * CHUNK..((c + 1) * CHUNK).min(pairs);
            let sums = kafes_simd::vectorize_with(kernels, Round { w, m, k, pairs });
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

/// [`field_values`] on a chunk of pairs: the sums at the nodes, unreduced in lanes.
struct Round<'a> {
    w: &'a [E],
    m: &'a [E],
    k: &'a [E],
    pairs: core::ops::Range<usize>,
}

impl kafes_simd::Vectorize for Round<'_> {
    type Output = [Sums; NODES];

    #[inline(always)]
    fn run(self) -> [Sums; NODES] {
        let (w, m, k) = (self.w, self.m, self.k);
        let mut acc = [Sums::zero(); NODES];
        let mut y = self.pairs.start;
        while y + LANES <= self.pairs.end {
            let (wa, wb) = (Lanes::gather(w, 2 * y, 2), Lanes::gather(w, 2 * y + 1, 2));
            let (ma, mb) = (Lanes::gather(m, 2 * y, 2), Lanes::gather(m, 2 * y + 1, 2));
            let (ka, kb) = (Lanes::gather(k, 2 * y, 2), Lanes::gather(k, 2 * y + 1, 2));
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
            let (ma, mb, ka, kb) = (m[2 * y], m[2 * y + 1], k[2 * y], k[2 * y + 1]);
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

/// The tables $(w, m, k)$ bound at $r$ into `outs` and the values of the next round on them, in
/// one pass over chunks of the next round's pairs ([`Bound`]): the pair $y$ of the next round is the
/// binding of the entries $4y, \dots, 4y + 3$, the same values as [`field_values`] on the bound
/// tables.
fn bind_round(kernels: Kernels, tables: [&[E]; 3], r: &E, outs: [&mut Vec<E>; 3]) -> Vec<E> {
    let half = tables[0].len() / 2;
    let [ow, om, ok] = outs;
    for out in [&mut *ow, &mut *om, &mut *ok] {
        if out.len() < half {
            out.resize(half, Ext([0u64; DEGREE]));
        } else {
            out.truncate(half);
        }
    }
    let [w, m, k] = tables;
    ow.par_chunks_mut(2 * CHUNK)
        .zip(om.par_chunks_mut(2 * CHUNK))
        .zip(ok.par_chunks_mut(2 * CHUNK))
        .enumerate()
        .map(|(c, ((ow, om), ok))| {
            let at = 4 * c * CHUNK..4 * c * CHUNK + 2 * ow.len();
            let round = Bound {
                tables: [&w[at.clone()], &m[at.clone()], &k[at]],
                r,
                outs: [ow, om, ok],
            };
            kafes_simd::vectorize_with(kernels, round).map(|s| s.total())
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

/// [`bind_round`] on a chunk: the bound entries of `tables` in `outs`, and the sums at the nodes of
/// the next round's pairs on them, unreduced in lanes.
struct Bound<'a> {
    tables: [&'a [E]; 3],
    r: &'a E,
    outs: [&'a mut [E]; 3],
}

impl kafes_simd::Vectorize for Bound<'_> {
    type Output = [Sums; NODES];

    #[inline(always)]
    fn run(self) -> [Sums; NODES] {
        let [w, m, k] = self.tables;
        let [ow, om, ok] = self.outs;
        let pairs = ow.len() / 2;
        let rr = Lanes::splat(self.r);
        let bind = |t: &[E], y: usize, half: usize| {
            let a = Lanes::gather(t, 4 * y + 2 * half, 4);
            let b = Lanes::gather(t, 4 * y + 2 * half + 1, 4);
            a.add(&rr.mul(&b.sub(&a)))
        };
        let mut acc = [Sums::zero(); NODES];
        let mut y = 0;
        while y + LANES <= pairs {
            let (wa, wb) = (bind(w, y, 0), bind(w, y, 1));
            let (ma, mb) = (bind(m, y, 0), bind(m, y, 1));
            let (ka, kb) = (bind(k, y, 0), bind(k, y, 1));
            for l in 0..LANES {
                for (out, (a, b)) in [
                    (&mut *ow, (&wa, &wb)),
                    (&mut *om, (&ma, &mb)),
                    (&mut *ok, (&ka, &kb)),
                ] {
                    for t in 0..DEGREE {
                        out[2 * (y + l)].0[t] = a.0[t][l];
                        out[2 * (y + l) + 1].0[t] = b.0[t][l];
                    }
                }
            }
            let (dw, dm, dk) = (wb.sub(&wa), mb.sub(&ma), kb.sub(&ka));
            let (mut wz, mut mz, mut kz) = (wa, ma, ka);
            for (z, sums) in acc.iter_mut().enumerate() {
                if z > 0 {
                    wz = wz.add(&dw);
                    mz = mz.add(&dm);
                    kz = kz.add(&dk);
                }
                let g = mz.add(&wz.mul(&kz)).add(&kz);
                sums.add(&wz.mul(&g));
            }
            y += LANES;
        }
        while y < pairs {
            let mut pair = [[Ext([0u64; DEGREE]); 2]; 3];
            for (i, t) in [w, m, k].into_iter().enumerate() {
                for half in 0..2 {
                    let (a, b) = (&t[4 * y + 2 * half], &t[4 * y + 2 * half + 1]);
                    pair[i][half] = field::add(a, &field::mul(self.r, &field::sub(b, a)));
                }
            }
            for (out, p) in [&mut *ow, &mut *om, &mut *ok].into_iter().zip(&pair) {
                out[2 * y] = p[0];
                out[2 * y + 1] = p[1];
            }
            let [[wa, wb], [ma, mb], [ka, kb]] = pair;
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

    fn values(&self, _field: &Fqk<DEGREE>, weights: Option<&[E]>, nodes: usize) -> Vec<E> {
        debug_assert!(weights.is_none(), "the standard format");
        if let Some(values) = &self.next
            && nodes == NODES
        {
            return values.clone();
        }
        match &self.w {
            Witness::Small(w) if nodes <= SMALL_NODES => class_values(w, &self.m, &self.k, nodes)
                .unwrap_or_else(|| small_values(w, &self.m, &self.k, nodes)),
            Witness::Small(w) => {
                let w: Vec<E> = w.iter().map(|x| small_element(*x)).collect();
                field_values(self.kernels, &w, &self.m, &self.k, nodes)
            }
            Witness::Field(w) => field_values(self.kernels, w, &self.m, &self.k, nodes),
        }
    }

    fn bind(&mut self, field: &Fqk<DEGREE>, r: &E) {
        let [spare_w, spare_m, spare_k] = &mut self.spare;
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
            Witness::Field(w) if w.len() >= 4 => {
                // The binding and the next round's values in one pass.
                let values = bind_round(
                    self.kernels,
                    [w, &self.m, &self.k],
                    r,
                    [spare_w, spare_m, spare_k],
                );
                core::mem::swap(w, spare_w);
                core::mem::swap(&mut self.m, spare_m);
                core::mem::swap(&mut self.k, spare_k);
                self.next = Some(values);
                self.variables = self.variables.saturating_sub(1);
                return;
            }
            Witness::Field(w) => {
                mle::bind_into(self.kernels, w, r, spare_w);
                core::mem::swap(w, spare_w);
            }
        }
        mle::bind_into(self.kernels, &self.m, r, spare_m);
        core::mem::swap(&mut self.m, spare_m);
        mle::bind_into(self.kernels, &self.k, r, spare_k);
        core::mem::swap(&mut self.k, spare_k);
        self.next = None;
        self.variables = self.variables.saturating_sub(1);
    }

    fn evaluations(&self) -> Vec<E> {
        let w = match &self.w {
            Witness::Small(w) => small_element(w[0]),
            Witness::Field(w) => w[0],
        };
        vec![w, self.m[0], self.k[0]]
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
    kafes_math::Ext(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::p32;
    use crate::fs::Fs;
    use crate::sumcheck::{self, Shape, Summand, Term};
    use crate::testing::{digits, points};

    /// The fused tables prove with the messages, the point and the table values of the generic
    /// engine on the terms $w m$, $k w w$ and $k w$, for digits of every range, for a witness
    /// beyond the integer bound and without the checks of the claim.
    #[test]
    fn the_fused_rounds_are_the_generic_ones() {
        let field = p32().unwrap();
        for (mu, b, big) in [
            (1usize, 4u64, false),
            (5, 16, false),
            (8, 64, false),
            (6, 8, true),
        ] {
            let mut w = digits(mu as u8, b, 1 << mu);
            if big {
                w[3] = 1 << 40;
                w[0] = -(1 << 20);
            }
            let m = points(10 + mu as u8, 1 << mu);
            let k = points(20 + mu as u8, 1 << mu);
            let table: Vec<E> = w.iter().map(|x| field::from_i64(&field, *x)).collect();
            let terms: Vec<Term<DEGREE>> = [vec![0, 1], vec![2, 0, 0], vec![2, 0]]
                .into_iter()
                .map(|factors| Term {
                    coefficient: field.one(),
                    factors,
                })
                .collect();
            let generic = Summand::new(vec![table, m.clone(), k.clone()], terms).unwrap();
            let claim = (0..1usize << mu).fold(field.zero(), |acc, x| {
                field.add(&acc, &generic.value(&field, x))
            });
            let shape = Shape::standard(mu, 3);
            for strict in [true, false] {
                let claim = if strict { claim } else { field.one() };
                let mut generic_fs = Fs::new(&[1; 32]);
                let want = if strict {
                    sumcheck::prove(&field, &mut generic_fs, &shape, &claim, generic.clone())
                        .unwrap()
                } else {
                    let summand = generic.clone();
                    sumcheck::prove_relaxed(&field, &mut generic_fs, &shape, &claim, summand)
                        .unwrap()
                };
                for kernels in kafes_simd::vectorize_choices() {
                    let mut fused_fs = Fs::new(&[1; 32]);
                    let fused = Fused::new(&field, &w, m.clone(), k.clone())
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
