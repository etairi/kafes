//! The structured evaluation of a fold's batched row at the end of its fused sum-check (paper,
//! Section 7.5, App. B and C): $\tilde m(r_2) = \sum_x m(x) \widetilde{eq}(r_2, x)$ from the
//! factors of the row's weights, without the $2^{\mu'}$ entries of its table.
//!
//! **Windows.** Every weight of the batched row (`crate::relation`) is a product of factors of
//! logical coordinates (a block, a position, a digit, a row) and of a profile over the coefficients
//! of one ring element of degree $d = 2^s$, placed at the $d$ consecutive witness addresses of that
//! element ([`crate::schedule::Layout`]). For a window of $d$ addresses from $o = q d + \rho$,
//! $\rho < d$, address $o + k$ has the low bits $(\rho + k) \bmod d$ and the high part $q$ or $q +
//! 1$ (a carry), so that
//! $$\sum_{k < d} g_k \widetilde{eq}(r, o + k) = G_0 \widetilde{eq}(r_{hi}, q) + G_1
//! \widetilde{eq}(r_{hi}, q + 1), \quad G_0 = \sum_{k < d - \rho} g_k \widetilde{eq}(r_{lo}, \rho +
//! k), \quad G_1 = \sum_{k \ge d - \rho} g_k \widetilde{eq}(r_{lo}, \rho + k - d),$$
//! with $r_{lo}$ the low $s$ coordinates of $r$ (App. B.1, the offset as a carry). $G_0$ and $G_1$
//! depend only on the profile and on $\rho$, which is the same for every element of a segment, so
//! each element costs two lookups of $\widetilde{eq}(r_{hi}, \cdot)$ (`crate::mle::EqAt`) and the
//! products by its factors. The evaluation therefore costs $O(d)$ per profile and $O(1)$ per ring
//! element of the witness, its elements a $d$-th of its entries, plus the evaluations of the
//! matrices at $\alpha$ that the row's target needs as well (`crate::relation::Batched`), the
//! scan of App. C.4.
//!
//! **Segments** (`crate::relation`, module documentation): $\hat{\mathbf z}$ with the profiles
//! $\alpha^k$ and the fold row's coefficient weights, $\hat{\mathbf e}$ with $\alpha^k$ and the
//! fold and scalar rows' weights on each native block, $\hat{\mathbf t}$ with $\alpha^k$, the
//! quotient digits with $\alpha^k$ at their row's degree, and at a compressed level the digits of
//! the chains with $\alpha^k$ at the degrees of their maps. The sum over the segments is the
//! multilinear extension of the table at $r_2$, the same element of $E$ as the evaluation of the
//! table, which the tests compare.

use crate::field::{self, DEGREE, E};
use crate::mle::{self, EqAt};
use crate::relation::{Batched, Public, basis};
use crate::schedule::{Path, Row};
use kafes_math::{Ext, Fqk};

/// $\widetilde{eq}(r, \cdot)$ over windows of $d = 2^s$ consecutive addresses (module
/// documentation): the table of the low $s$ coordinates and point evaluations of the others.
struct Windows {
    d: usize,
    s: usize,
    low: Vec<E>,
    high: EqAt,
}

impl Windows {
    /// The windows of degree $d \le 2^{|r|}$ at the point $r$.
    fn new(field: &Fqk<DEGREE>, r: &[E], d: usize) -> Self {
        let s = d.trailing_zeros() as usize;
        Self {
            d,
            s,
            low: mle::eq_table(field, &r[..s]),
            high: EqAt::new(field, &r[s..]),
        }
    }

    /// $G_0$ and $G_1$ of the profile `g` ($d$ values) for windows from a residue $\rho$ modulo $d$.
    fn split(&self, g: &[E], rho: usize) -> [E; 2] {
        let zero = Ext([0u64; DEGREE]);
        let mut out = [zero; 2];
        for (k, gk) in g.iter().enumerate() {
            let at = rho + k;
            let (half, at) = if at < self.d {
                (0, at)
            } else {
                (1, at - self.d)
            };
            out[half] = field::add(&out[half], &field::mul(gk, &self.low[at]));
        }
        out
    }

    /// $\sum_k g_k \widetilde{eq}(r, o + k)$ from the split of $g$ at $o \bmod d$.
    fn at(&self, split: &[E; 2], start: usize) -> E {
        let q = start >> self.s;
        let low = field::mul(&split[0], &self.high.at(q));
        if split[1].0.iter().all(|c| *c == 0) {
            return low;
        }
        field::add(&low, &field::mul(&split[1], &self.high.at(q + 1)))
    }
}

/// A profile over the coefficients of a window, with its splits by residue.
struct Profile<'a> {
    values: &'a [E],
    splits: Vec<(usize, [E; 2])>,
}

impl<'a> Profile<'a> {
    fn new(values: &'a [E]) -> Self {
        Self {
            values,
            splits: Vec::new(),
        }
    }

    /// $\sum_k g_k \widetilde{eq}(r, o + k)$ for the window of the profile's length from `start`.
    fn at(&mut self, windows: &Windows, start: usize) -> E {
        debug_assert_eq!(self.values.len(), windows.d, "a profile of one window");
        let rho = start & (windows.d - 1);
        let split = match self.splits.iter().find(|(r, _)| *r == rho) {
            Some((_, split)) => *split,
            None => {
                let split = windows.split(self.values, rho);
                self.splits.push((rho, split));
                split
            }
        };
        windows.at(&split, start)
    }
}

/// The windows of every degree that a fold's witness uses, made once each.
struct Degrees<'p> {
    field: &'p Fqk<DEGREE>,
    point: &'p [E],
    windows: Vec<Windows>,
}

impl Degrees<'_> {
    fn get(&mut self, d: usize) -> &Windows {
        if let Some(i) = self.windows.iter().position(|w| w.d == d) {
            return &self.windows[i];
        }
        self.windows.push(Windows::new(self.field, self.point, d));
        self.windows.last().expect("just pushed")
    }
}

impl Public<'_> {
    /// $\tilde m(r_2)$, the multilinear extension of the batched row of [`Public::table`] at the
    /// point `r2` of the fused sum-check, from its parts `b` (module documentation).
    pub(crate) fn evaluate(&self, field: &Fqk<DEGREE>, b: &Batched, r2: &[E]) -> E {
        let f = self.fold;
        let g = &f.input;
        let o = f.outer();
        let lay = &f.layout;
        debug_assert_eq!(r2.len(), lay.variables, "a point of the witness");
        let (d_a, d_b, d_d) = (g.d_a, o.d_b, f.d_d);
        let (apow, factors) = (&b.apow, &b.factors);
        let row = |r: Row| b.omega[f.row_index(r)];
        let mut degrees = Degrees {
            field,
            point: r2,
            windows: Vec::new(),
        };
        let mut total = field.zero();

        // z-hat: column j = (x, u), digit v, the profiles alpha^k and the fold row's coefficient
        // weights.
        let windows = degrees.get(d_a);
        let (mut powers, mut coefficients) = (
            Profile::new(&apow[..d_a]),
            Profile::new(&factors.coefficients[..d_a]),
        );
        for (x, position) in factors.positions[..g.block].iter().enumerate() {
            let fold = field::mul(&b.fold_weight, position);
            for (u, bu) in b.b_com.iter().enumerate() {
                let j = g.column(x, u);
                let fold_u = field::mul(&fold, bu);
                for (v, bv) in b.b_z.iter().enumerate() {
                    let start = f.z_at(j, v);
                    let by_powers = field::mul(&b.columns[j], &powers.at(windows, start));
                    let by_fold = field::mul(&fold_u, &coefficients.at(windows, start));
                    total = field::add(&total, &field::mul(bv, &field::sub(&by_powers, &by_fold)));
                }
            }
        }

        // e-hat: digit l of native block y of partial i, the profiles alpha^k and the fold and
        // scalar rows' weights on native block y.
        let windows = degrees.get(d_d);
        let mut powers = Profile::new(&apow[..d_d]);
        let natives = f.natives();
        let mut fold_partial: Vec<Profile<'_>> = (0..natives)
            .map(|y| Profile::new(&factors.fold_partial[y * d_d..(y + 1) * d_d]))
            .collect();
        let mut scalar_partial: Vec<Profile<'_>> = (0..natives)
            .map(|y| Profile::new(&factors.scalar_partial[y * d_d..(y + 1) * d_d]))
            .collect();
        let scalar = b.omega[lay.rows.len()];
        for i in 0..g.blocks {
            let fold = field::mul(&b.fold_weight, &factors.fold_challenges[i]);
            let chi = field::mul(&scalar, &factors.scalar_blocks[i]);
            for y in 0..natives {
                for (l, bl) in b.b_1.iter().enumerate() {
                    let start = f.e_at(i, y, l);
                    let column = f.partial_element(i, y, l);
                    let by_fold =
                        field::mul(&field::mul(&fold, bl), &fold_partial[y].at(windows, start));
                    let by_d = field::mul(&b.openings[column], &powers.at(windows, start));
                    let by_scalar =
                        field::mul(&field::mul(&chi, bl), &scalar_partial[y].at(windows, start));
                    total = field::add(
                        &total,
                        &field::add(&field::add(&by_fold, &by_d), &by_scalar),
                    );
                }
            }
        }

        // t-hat: digit u of native block y of row a of the image of block i, the profile alpha^k
        // with the factor inner_u alpha^(y d_B) + b_sum (`Public::table`).
        let windows = degrees.get(d_b);
        let mut powers = Profile::new(&apow[..d_b]);
        for (i, challenge) in factors.inner_challenges[..g.blocks].iter().enumerate() {
            let s = o.slice(i);
            for (a, w_inner) in b.inner.iter().enumerate() {
                let inner_i = field.neg(&field::mul(w_inner, challenge));
                for y in 0..o.natives {
                    for (u, bu) in b.b_1.iter().enumerate() {
                        let column = o.column(i, a, y, u);
                        let mut b_sum = field.zero();
                        for (r, b_row) in b.outer.iter().enumerate() {
                            b_sum = field::add(
                                &b_sum,
                                &field::mul(&row(Row::Outer(s, r)), &b_row[column]),
                            );
                        }
                        let inner_u = field::mul(&inner_i, bu);
                        let c = field::add(&field::mul(&inner_u, &apow[y * d_b]), &b_sum);
                        let start = f.t_at(i, a, y, u);
                        total = field::add(&total, &field::mul(&c, &powers.at(windows, start)));
                    }
                }
            }
        }

        // The quotient digits of every ring row: plane t of digit u, the profile alpha^k at the
        // row's degree with the factor -omega_r (alpha^(d_r) + 1) b_q^u beta_t.
        let beta = basis(field);
        let mut by_degree: Vec<(usize, Profile<'_>)> = Vec::new();
        for (r, ring_row) in lay.rows.iter().enumerate() {
            let d_r = ring_row.degree;
            let lift = field.add(&apow[d_r], &field.one());
            let w = field.neg(&field.mul(&b.omega[r], &lift));
            let windows = degrees.get(d_r);
            let profile = match by_degree.iter().position(|(d, _)| *d == d_r) {
                Some(i) => &mut by_degree[i].1,
                None => {
                    by_degree.push((d_r, Profile::new(&apow[..d_r])));
                    &mut by_degree.last_mut().expect("just pushed").1
                }
            };
            for (u, bq) in b.b_q.iter().enumerate() {
                let wu = field.mul(&w, bq);
                for (t, beta_t) in beta.iter().enumerate().take(ring_row.planes) {
                    let start = f.quotient_at(r, u) + t * d_r;
                    let wt = field.mul(&wu, beta_t);
                    total = field::add(&total, &field::mul(&wt, &profile.at(windows, start)));
                }
            }
        }

        // The chains (`Public::chain_table`): the first digits in the outer and opening rows, the
        // maps of both stages, and the second digits in the first stage's rows, each with the
        // profile alpha^k at its degree.
        if let (Some(chains), Some(maps)) = (f.chains(), &b.maps) {
            let two: Vec<E> = (0..crate::compress::BITS)
                .map(|u| field.from_base(1 << u))
                .collect();
            let targets = self.chain_targets(b);
            for ((path, chain), rows) in Path::ALL.into_iter().zip(chains).zip(&targets) {
                let first = &chain.stages[0];
                for (element, d, w) in rows {
                    let windows = degrees.get(*d);
                    let mut powers = Profile::new(&apow[..*d]);
                    let w = field.neg(w);
                    for (u, two_u) in two.iter().enumerate() {
                        let start = f.chain_at(path, 0, first.digit(element * d, u));
                        let wu = field.mul(&w, two_u);
                        total = field::add(&total, &field::mul(&wu, &powers.at(windows, start)));
                    }
                }
            }
            for ((path, chain), maps) in Path::ALL.into_iter().zip(chains).zip(maps) {
                for (j, (stage, map)) in chain.stages.iter().zip(maps).enumerate() {
                    let d_j = stage.degree;
                    let windows = degrees.get(d_j);
                    let mut powers = Profile::new(&apow[..d_j]);
                    for (r, map_row) in map.iter().enumerate() {
                        let w = row(Row::Chain(path, j, r));
                        for (c, entry) in map_row.iter().enumerate() {
                            let start = f.chain_at(path, j, c * d_j);
                            let wc = field::mul(&w, entry);
                            total =
                                field::add(&total, &field::mul(&wc, &powers.at(windows, start)));
                        }
                        if j == 0 {
                            let next = &chain.stages[1];
                            let w = field.neg(&w);
                            for (u, two_u) in two.iter().enumerate() {
                                let start = f.chain_at(path, 1, next.digit(r * d_j, u));
                                let wu = field.mul(&w, two_u);
                                total = field::add(
                                    &total,
                                    &field::mul(&wu, &powers.at(windows, start)),
                                );
                            }
                        }
                    }
                }
            }
        }
        total
    }
}

#[cfg(test)]
mod tests {
    use crate::challenges::{D64, Family};
    use crate::fold::tests::Honest;
    use crate::mle;
    use crate::schedule::{Level, OpeningMethod, Schedule, Terminal};
    use crate::security::Security;
    use crate::testing::{four_levels, points, three_levels, two_levels};

    /// A schedule whose segments start off the boundaries of their ring elements: the root's
    /// partials take 16 coordinates in base 8 (11 digits), so that the images' digits of degree 64
    /// start at an odd multiple of 16, and the quotients and chains follow rows of other degrees.
    /// Its successor witness of 2^17 entries makes 32 terminal blocks.
    fn unaligned() -> Schedule {
        let level = Level {
            d_a: 64,
            method: OpeningMethod::Packing { d_car: 4 },
            n_a: 1,
            block: 64,
            b_open: 8,
            d_b: 64,
            n_b: 1,
            slices: 1,
            family: Family::new(4, 2, 1).unwrap(),
            b_fold: 16,
            fold_digits: 2,
            d_d: 16,
            n_d: 1,
            b_quot: 16,
            b_range: 16,
            nonces: 16,
            compressed: true,
        };
        Schedule {
            variables: 12,
            base: 16,
            levels: vec![level],
            terminal: Terminal {
                d_a: 64,
                n_a: 1,
                block: 64,
                family: D64,
                bound: 32 * D64.l1() * 16,
                nonces: 16,
            },
        }
    }

    /// The structured evaluation is the table's extension at random points, at folds of both
    /// opening methods, with and without compression, at a layout off the boundaries of its ring
    /// elements and at the folds of the smallest preset.
    #[test]
    fn the_structured_evaluation_is_the_tables_extension() {
        let mut cases = vec![
            (two_levels(), 0),
            (three_levels(false), 0),
            (three_levels(true), 1),
            (four_levels([false, false]), 2),
            (four_levels([true, true]), 2),
            (unaligned(), 0),
        ];
        let preset = Schedule::preset(16, Security::bits100()).unwrap();
        for h in 0..preset.levels.len() {
            cases.push((preset.clone(), h));
        }
        let mut aligned_everywhere = true;
        for (i, (schedule, h)) in cases.into_iter().enumerate() {
            let honest = Honest::new(&schedule, h);
            let fold = honest.fold();
            let field = &honest.ctx.field;
            let public = honest.public();
            let lay = &fold.layout;
            aligned_everywhere &= lay.t.is_multiple_of(fold.outer().d_b);
            for trial in 0..2u8 {
                let seed = 10 * i as u8 + trial;
                let alpha = points(seed.wrapping_add(100), 1)[0];
                let tau1 = points(seed.wrapping_add(150), lay.row_variables);
                let r2 = points(seed.wrapping_add(200), lay.variables);
                let b = public.batched(field, &alpha, &tau1).unwrap();
                let (m, target) = public.weights(field, &alpha, &tau1).unwrap();
                assert_eq!(target, b.target);
                assert_eq!(
                    public.evaluate(field, &b, &r2),
                    mle::evaluate(field, &m, &r2),
                    "case {i}, fold {h}, trial {trial}"
                );
            }
        }
        assert!(
            !aligned_everywhere,
            "one case starts its images off a boundary"
        );
    }
}
