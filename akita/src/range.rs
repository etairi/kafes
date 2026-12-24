//! The digit range check by a product tree (paper, Sections 2.3 and 6.1): every entry $w(x)$ of
//! the successor witness lies in $A_{b^\star} = \lbrace -b^\star/2, \dots, b^\star/2 - 1 \rbrace$.
//!
//! **Pairing.** $(w - j)(w + j + 1) = w(w + 1) - j(j + 1)$, so with $s(x) = w(x)(w(x) + 1)$ the
//! statement is $Q_{sq}(s(x)) = 0$ for every $x$, $Q_{sq}(s) = \prod_{j < b^\star/2} (s - j(j + 1))$
//! (Eq. (79)), checked as $\sum_x \widetilde{eq}(\tau_0, x) Q_{sq}(s(x)) = 0$ (Eq. (80)). The
//! values $s(x)$ are never committed: the check ends with a claim $s_{claim} = \tilde s(r_{virt})$
//! on their extension, which the fold's fused sum-check binds to the witness.
//!
//! **Tree** ([`arities`]). The factors of $Q_{sq}$ are grouped into leaf polynomials $L_c$ of
//! degree $a_{S-1}$ (four consecutive roots, two for $b^\star = 4$), and the leaf polynomials into
//! a tree whose internal levels multiply 2 or 4 children: the arities $(a_0, \dots, a_{S-1})$ are
//! (2) for $b^\star = 4$, (4) for 8, (2, 4) for 16, (4, 4) for 32 and (2, 4, 4) for 64, the
//! paper's $(d_0, \dots, d_{S-1})$. Stage $i < S - 1$ proves, for every node $p$ of level $i$, that
//! $p(x)$ is the product of its children on the cube, all nodes batched by weights $W_p$, by one
//! equality-factored sum-check of degree $a_i + 1$ over the tables of the children, and outputs
//! the children's values at its point. The verifier checks its final value against them, the
//! prover's values are absorbed, and one challenge $\gamma$ gives the next weights $1, \gamma,
//! \gamma^2, \dots$ (the reference implementation's batching, which the paper leaves open, with
//! the error $(n_{i+1} - 1)/|E|$ of Eq. (187)). The last stage proves $\sum_x \widetilde{eq}(\tau,
//! x) P(\tilde s(x))$ for $P = \sum_c W_c L_c$, a polynomial of degree $a_{S-1}$ in the single
//! table $\tilde s$, and ends with the prover's $s_{claim}$, against which the verifier checks
//! $P(s_{claim})$. The first stage starts from the claim 0 at $\tau_0$ with the single weight 1.
//!
//! **The prover's tables** ([`Stage`]). Every table of a stage is a function of the witness's
//! digits: of $s(x)$, which takes one value per class $j = w$ for $w \ge 0$ and $j = -w - 1$
//! otherwise ($s = j(j + 1)$ either way). While few classes meet many pairs, a stage holds its
//! tables as a vector of classes and a list of values per class, and a round sums the weights
//! $\widetilde{eq}(\tau_{>j}, y)$ of the pairs of each pair of classes before it evaluates the
//! summand once per pair of classes. Binding a round gives the pairs of classes as the new classes,
//! each with its bound values, and once they are too many for that to pay the tables are written
//! out entry by entry. The round polynomials are those of the summand, so the messages are those
//! of the generic engine (`crate::sumcheck::Summand`), which the tests compare.
//!
//! The shape of the tree, the leaf polynomials of four consecutive roots and the batching by
//! powers of $\gamma$ follow the reference implementation (github.com/LayerZero-Labs/akita at
//! commit c0cb822f28b7b9efe85b1924b029d36e13cdf516, file crates/akita-types/src/proof/stage1.rs,
//! `product_stage_arities`, `leaf_factor_count` and `leaf_degree` at lines 214 to 257,
//! `leaf_coeffs` at 369 to 375, `interstage_batch_weights` at 395 to 404, `stage1_root_values`
//! and `poly_coeffs_from_roots` at 443 to 465), which is licensed under Apache-2.0 OR MIT and used
//! here under the MIT License, Copyright (c) 2025 a16z. The code here is written anew on the
//! crate's sum-check engine and transcript.

use crate::error::VerifyError;
use crate::field::{self, DEGREE, E, P32};
use crate::fs::Fs;
use crate::lanes::{LANES, Lanes, Sums};
use crate::mle::{self, CHUNK, PARALLEL_FROM};
use crate::sumcheck::{self, Rounds, Shape};
#[cfg(test)]
use crate::sumcheck::{Summand, Term};
use crate::{Error, Result};
use kafes_math::par::prelude::*;
use kafes_math::{Ext, Fqk};
use kafes_simd::Kernels;

/// The arities of the product tree for $b^\star$ (module documentation).
///
/// # Errors
/// [`Error::Parameter`] unless $b^\star \in \lbrace 4, 8, 16, 32, 64 \rbrace$.
pub(crate) fn arities(b_range: u64) -> Result<&'static [usize]> {
    Ok(match b_range {
        4 => &[2],
        8 => &[4],
        16 => &[2, 4],
        32 => &[4, 4],
        64 => &[2, 4, 4],
        _ => {
            return Err(Error::Parameter(format!(
                "a range of {b_range} is not one of 4, 8, 16, 32, 64"
            )));
        }
    })
}

/// One product stage: its sum-check and the children's values at its point.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct StageProof {
    /// The equality-factored sum-check.
    pub(crate) sumcheck: sumcheck::Proof<DEGREE>,
    /// The values of the children's tables at the stage's point.
    pub(crate) children: Vec<E>,
}

/// The messages of one range check.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct RangeProof {
    /// The product stages, $S - 1$ of them.
    pub(crate) stages: Vec<StageProof>,
    /// The last stage, on $\tilde s$.
    pub(crate) leaf: sumcheck::Proof<DEGREE>,
    /// $s_{claim} = \tilde s(r_{virt})$.
    pub(crate) image: E,
}

/// The leaf polynomials $L_c(s) = \prod_j (s - j(j + 1))$ over the roots $j$ of leaf $c$, by their
/// coefficients (lowest first).
fn leaves(field: &Fqk<DEGREE>, b_range: u64, arity: usize) -> Vec<Vec<E>> {
    let zq = field.zq();
    let roots: Vec<u64> = (0..b_range / 2).map(|j| zq.reduce(j * (j + 1))).collect();
    roots
        .chunks(arity)
        .map(|chunk| {
            let mut coefficients = vec![field.one()];
            for root in chunk {
                // (c_0 + c_1 s + ...) (s - root)
                let mut next = vec![field.zero(); coefficients.len() + 1];
                for (k, c) in coefficients.iter().enumerate() {
                    next[k + 1] = field.add(&next[k + 1], c);
                    next[k] = field.sub(&next[k], &field.scale(c, *root));
                }
                coefficients = next;
            }
            coefficients
        })
        .collect()
}

/// $\sum_k c_k s^k$.
fn horner(field: &Fqk<DEGREE>, coefficients: &[E], s: &E) -> E {
    coefficients
        .iter()
        .rev()
        .fold(field.zero(), |acc, c| field.add(&field.mul(&acc, s), c))
}

/// $\sum_c W_c L_c$.
fn batched_leaf(field: &Fqk<DEGREE>, weights: &[E], leaves: &[Vec<E>]) -> Vec<E> {
    let len = leaves.iter().map(Vec::len).max().unwrap_or(0);
    let mut out = vec![field.zero(); len];
    for (w, leaf) in weights.iter().zip(leaves) {
        for (o, c) in out.iter_mut().zip(leaf) {
            *o = field.add(o, &field.mul(w, c));
        }
    }
    out
}

/// $1, \gamma, \dots, \gamma^{n-1}$.
fn powers(field: &Fqk<DEGREE>, gamma: &E, n: usize) -> Vec<E> {
    let mut out = Vec::with_capacity(n);
    let mut p = field.one();
    for _ in 0..n {
        out.push(p);
        p = field.mul(&p, gamma);
    }
    out
}

/// The terms $W_p \prod_{c \in \mathrm{children}(p)} N_c$ of a product stage with arity `arity`:
/// parent $p$ has the children $p \cdot \mathit{arity}, \dots$.
#[cfg(test)]
fn product_terms(weights: &[E], arity: usize) -> Vec<Term<DEGREE>> {
    weights
        .iter()
        .enumerate()
        .map(|(p, w)| Term {
            coefficient: *w,
            factors: (p * arity..(p + 1) * arity).collect(),
        })
        .collect()
}

/// The terms $\sum_k P_k \tilde s^k$ of the last stage.
#[cfg(test)]
fn leaf_terms(polynomial: &[E]) -> Vec<Term<DEGREE>> {
    polynomial
        .iter()
        .enumerate()
        .map(|(k, c)| Term {
            coefficient: *c,
            factors: vec![0; k],
        })
        .collect()
}

/// The most classes of digits for which a stage starts from its classes ([`Stage`]).
const MAX_CLASSES: usize = 1 << 12;

/// The summand of a stage: $\sum_p W_p \prod_c N_c$ over the children of each parent, or the
/// polynomial $P$ of the last stage in its single table $\tilde s$.
#[derive(Clone, Debug)]
enum Kind {
    /// A product stage: the weights $W_p$ and the arity, parent $p$ with the tables $p a, \dots,
    /// (p + 1) a - 1$.
    Product { weights: Vec<E>, arity: usize },
    /// The last stage: the coefficients of $P$, lowest first.
    Leaf { polynomial: Vec<E> },
}

/// The tables of a stage: by classes, `index[x]` the class of entry $x$ and `values[c][j]` the value
/// of table $c$ on class $j$, or entry by entry (module documentation).
#[derive(Clone, Debug)]
enum Tables {
    Classes {
        index: Vec<u32>,
        classes: usize,
        values: Vec<Vec<E>>,
    },
    Dense(Vec<Vec<E>>),
}

/// One stage of the range check as the sum-check engine runs it (module documentation).
pub(crate) struct Stage {
    tables: Tables,
    kind: Kind,
    variables: usize,
    /// The vector kernels of the dense rounds and bindings (`kafes_simd::kernels`, or a choice of
    /// the tests).
    kernels: Kernels,
    /// The tables that the next binding of dense tables writes into, kept between rounds
    /// (`crate::mle::bind_into`).
    spare: Vec<Vec<E>>,
}

/// Whether $C$ classes pay against `pairs` pairs: $C^2$ sums of pairs of classes against the
/// pairs, with room for the cost of the weights' sums.
fn classes_pay(classes: usize, pairs: usize) -> bool {
    classes
        .checked_mul(classes)
        .is_some_and(|c| c <= pairs / 4 && c <= 1 << 31)
}

impl Stage {
    /// The stage of `kind` on `tables`, over `variables` variables.
    fn new(tables: Tables, kind: Kind, variables: usize, kernels: Kernels) -> Self {
        let mut stage = Self {
            tables,
            kind,
            variables,
            kernels,
            spare: Vec::new(),
        };
        stage.settle();
        stage
    }

    /// Writes the tables out entry by entry once their classes no longer pay for this round.
    fn settle(&mut self) {
        let Tables::Classes {
            index,
            classes,
            values,
        } = &self.tables
        else {
            return;
        };
        let pairs = index.len() / 2;
        if pairs > 0 && classes_pay(*classes, pairs) {
            return;
        }
        let dense = values
            .iter()
            .map(|v| index.par_iter().map(|j| v[*j as usize]).collect())
            .collect();
        self.tables = Tables::Dense(dense);
    }

    /// The number of tables.
    fn count(&self) -> usize {
        match &self.tables {
            Tables::Classes { values, .. } => values.len(),
            Tables::Dense(t) => t.len(),
        }
    }

    /// Adds $w \, p(z)$ for the nodes $z$ to `acc` (one row per parent, or one row for the last
    /// stage), $p$ the summand on the line through the table values `a` and `b` (module
    /// documentation), `at` a scratch row of the tables' values at a node.
    #[inline(always)]
    fn accumulate(&self, w: &E, a: &[E], b: &[E], at: &mut [E], acc: &mut [Vec<E>]) {
        let nodes = acc[0].len();
        match &self.kind {
            Kind::Product { arity, .. } => {
                at.copy_from_slice(a);
                for z in 0..nodes {
                    if z > 0 {
                        for (c, slot) in at.iter_mut().enumerate() {
                            *slot = field::add(slot, &field::sub(&b[c], &a[c]));
                        }
                    }
                    for (p, row) in acc.iter_mut().enumerate() {
                        let mut product = *w;
                        for v in &at[p * arity..(p + 1) * arity] {
                            product = field::mul(&product, v);
                        }
                        row[z] = field::add(&row[z], &product);
                    }
                }
            }
            Kind::Leaf { polynomial } => {
                let delta = field::sub(&b[0], &a[0]);
                let mut s = a[0];
                for (z, slot) in acc[0].iter_mut().enumerate() {
                    if z > 0 {
                        s = field::add(&s, &delta);
                    }
                    let mut value = Ext([0u64; DEGREE]);
                    for c in polynomial.iter().rev() {
                        value = field::add(&field::mul(&value, &s), c);
                    }
                    *slot = field::add(slot, &field::mul(w, &value));
                }
            }
        }
    }

    /// The rows of [`Stage::accumulate`] summed into the round's values: $\sum_p W_p$ times the row
    /// of parent $p$, or the row of the last stage.
    fn finish(&self, field: &Fqk<DEGREE>, acc: &[Vec<E>]) -> Vec<E> {
        match &self.kind {
            Kind::Product { weights, .. } => (0..acc[0].len())
                .map(|z| {
                    weights.iter().zip(acc).fold(field.zero(), |sum, (w, row)| {
                        field.add(&sum, &field.mul(w, &row[z]))
                    })
                })
                .collect(),
            Kind::Leaf { .. } => acc[0].clone(),
        }
    }

    /// The rows of [`Stage::accumulate`]: one per parent, or one.
    fn rows(&self) -> usize {
        match &self.kind {
            Kind::Product { weights, .. } => weights.len(),
            Kind::Leaf { .. } => 1,
        }
    }
}

/// A dense round of a stage on a chunk of pairs, in lanes (`crate::lanes`): the sums of
/// [`Stage::accumulate`] at every row and node, unreduced, row $p$ and node $z$ at $p n + z$.
struct DenseRound<'a> {
    stage: &'a Stage,
    tables: &'a [Vec<E>],
    weights: Option<&'a [E]>,
    /// The coefficients of $P$ in every lane, for the last stage.
    coefficients: &'a [Lanes],
    pairs: core::ops::Range<usize>,
    nodes: usize,
}

impl kafes_simd::Vectorize for DenseRound<'_> {
    type Output = Vec<Sums>;

    #[inline(always)]
    fn run(self) -> Vec<Sums> {
        let (tables, nodes) = (self.tables, self.nodes);
        let rows = self.stage.rows();
        let mut acc = vec![Sums::zero(); rows * nodes];
        let one = Lanes::splat(&Ext([1, 0, 0, 0]));
        let mut y = self.pairs.start;
        match &self.stage.kind {
            Kind::Leaf { .. } => {
                let s = &tables[0];
                while y + LANES <= self.pairs.end {
                    let a = Lanes::gather(s, 2 * y, 2);
                    let d = Lanes::gather(s, 2 * y + 1, 2).sub(&a);
                    let w = weight_lanes(self.weights, y, &one);
                    let mut sz = a;
                    for (z, sums) in acc[..nodes].iter_mut().enumerate() {
                        if z > 0 {
                            sz = sz.add(&d);
                        }
                        let mut value = Lanes::zero();
                        for c in self.coefficients.iter().rev() {
                            value = value.mul(&sz).add(c);
                        }
                        sums.add(&w.mul(&value));
                    }
                    y += LANES;
                }
            }
            Kind::Product { arity, .. } => {
                let count = tables.len();
                let mut at = vec![Lanes::zero(); count];
                let mut delta = vec![Lanes::zero(); count];
                while y + LANES <= self.pairs.end {
                    for c in 0..count {
                        at[c] = Lanes::gather(&tables[c], 2 * y, 2);
                        delta[c] = Lanes::gather(&tables[c], 2 * y + 1, 2).sub(&at[c]);
                    }
                    let w = weight_lanes(self.weights, y, &one);
                    for z in 0..nodes {
                        if z > 0 {
                            for c in 0..count {
                                at[c] = at[c].add(&delta[c]);
                            }
                        }
                        for p in 0..rows {
                            let mut product = w;
                            for value in &at[p * arity..(p + 1) * arity] {
                                product = product.mul(value);
                            }
                            acc[p * nodes + z].add(&product);
                        }
                    }
                    y += LANES;
                }
            }
        }
        // The last pairs one at a time.
        let count = tables.len();
        let field_one = Ext([1, 0, 0, 0]);
        let mut rest = vec![vec![Ext([0u64; DEGREE]); nodes]; rows];
        let (mut a, mut b, mut at) = (
            vec![field_one; count],
            vec![field_one; count],
            vec![field_one; count],
        );
        while y < self.pairs.end {
            for c in 0..count {
                a[c] = tables[c][2 * y];
                b[c] = tables[c][2 * y + 1];
            }
            let w = self.weights.map_or(field_one, |w| w[y]);
            self.stage.accumulate(&w, &a, &b, &mut at, &mut rest);
            y += 1;
        }
        for (p, row) in rest.iter().enumerate() {
            for (z, x) in row.iter().enumerate() {
                acc[p * nodes + z].add_one(x);
            }
        }
        acc
    }
}

/// The weights $w_y$ of the lanes from `y`, or 1 without weights.
#[inline(always)]
fn weight_lanes(weights: Option<&[E]>, y: usize, one: &Lanes) -> Lanes {
    match weights {
        Some(w) => Lanes::gather(w, y, 1),
        None => *one,
    }
}

/// Adds rows of sums.
fn add_rows(mut a: Vec<Vec<E>>, b: Vec<Vec<E>>) -> Vec<Vec<E>> {
    for (x, y) in a.iter_mut().zip(&b) {
        for (u, v) in x.iter_mut().zip(y) {
            *u = field::add(u, v);
        }
    }
    a
}

impl Rounds<DEGREE> for Stage {
    fn variables(&self) -> usize {
        self.variables
    }

    fn degree(&self) -> usize {
        match &self.kind {
            Kind::Product { arity, .. } => *arity,
            Kind::Leaf { polynomial } => polynomial.len().saturating_sub(1),
        }
    }

    fn values(&self, field: &Fqk<DEGREE>, weights: Option<&[E]>, nodes: usize) -> Vec<E> {
        let one = [field.one()];
        let weight = |y: usize| weights.map_or(&one[0], |w| &w[y]);
        let count = self.count();
        let rows = self.rows();
        let zero = || vec![vec![field.zero(); nodes]; rows];
        let acc = match &self.tables {
            Tables::Classes {
                index,
                classes,
                values,
            } => {
                // The weights of the pairs of each pair of classes, summed on words (canonical
                // coordinates below 2^32, at most 2^31 of them, so the sums stay below 2^63).
                let cells = classes * classes;
                let pairs = index.len() / 2;
                let sums = (0..pairs)
                    .into_par_iter()
                    .with_min_len(PARALLEL_FROM)
                    .fold(
                        || vec![[0u64; DEGREE]; cells],
                        |mut sums, y| {
                            let cell = index[2 * y] as usize * classes + index[2 * y + 1] as usize;
                            let w = weight(y);
                            for t in 0..DEGREE {
                                sums[cell][t] += w.0[t];
                            }
                            sums
                        },
                    )
                    .reduce(
                        || vec![[0u64; DEGREE]; cells],
                        |mut a, b| {
                            for (x, y) in a.iter_mut().zip(&b) {
                                for t in 0..DEGREE {
                                    x[t] += y[t];
                                }
                            }
                            a
                        },
                    );
                let mut acc = zero();
                let (mut a, mut b, mut at) = (
                    vec![field.zero(); count],
                    vec![field.zero(); count],
                    vec![field.zero(); count],
                );
                for (cell, sum) in sums.iter().enumerate() {
                    if sum.iter().all(|x| *x == 0) {
                        continue;
                    }
                    let w = Ext(sum.map(field::reduce64));
                    let (ja, jb) = (cell / classes, cell % classes);
                    for (c, v) in values.iter().enumerate() {
                        a[c] = v[ja];
                        b[c] = v[jb];
                    }
                    self.accumulate(&w, &a, &b, &mut at, &mut acc);
                }
                acc
            }
            Tables::Dense(tables) => {
                let pairs = tables[0].len() / 2;
                let coefficients: Vec<Lanes> = match &self.kind {
                    Kind::Leaf { polynomial } => polynomial.iter().map(Lanes::splat).collect(),
                    Kind::Product { .. } => Vec::new(),
                };
                (0..pairs.div_ceil(CHUNK))
                    .into_par_iter()
                    .map(|c| {
                        let round = DenseRound {
                            stage: self,
                            tables,
                            weights,
                            coefficients: &coefficients,
                            pairs: c * CHUNK..((c + 1) * CHUNK).min(pairs),
                            nodes,
                        };
                        let sums = kafes_simd::vectorize_with(self.kernels, round);
                        let mut acc = zero();
                        for (p, row) in acc.iter_mut().enumerate() {
                            for (z, slot) in row.iter_mut().enumerate() {
                                *slot = sums[p * nodes + z].total();
                            }
                        }
                        acc
                    })
                    .reduce(zero, add_rows)
            }
        };
        self.finish(field, &acc)
    }

    fn bind(&mut self, _field: &Fqk<DEGREE>, r: &E) {
        self.tables = match core::mem::replace(&mut self.tables, Tables::Dense(Vec::new())) {
            Tables::Classes {
                index,
                classes,
                values,
            } => {
                // The pairs of classes are the new classes, with their bound values.
                let values = values
                    .iter()
                    .map(|v| {
                        let mut bound = Vec::with_capacity(classes * classes);
                        for a in v {
                            for b in v {
                                bound.push(field::add(a, &field::mul(r, &field::sub(b, a))));
                            }
                        }
                        bound
                    })
                    .collect();
                let index = index
                    .par_chunks(2)
                    .with_min_len(PARALLEL_FROM)
                    .map(|p| p[0] * classes as u32 + p[1])
                    .collect();
                Tables::Classes {
                    index,
                    classes: classes * classes,
                    values,
                }
            }
            Tables::Dense(mut tables) => {
                self.spare.resize(tables.len(), Vec::new());
                for (t, spare) in tables.iter_mut().zip(self.spare.iter_mut()) {
                    mle::bind_into(self.kernels, t, r, spare);
                    core::mem::swap(t, spare);
                }
                Tables::Dense(tables)
            }
        };
        self.variables = self.variables.saturating_sub(1);
        self.settle();
    }

    fn evaluations(&self) -> Vec<E> {
        match &self.tables {
            Tables::Classes { index, values, .. } => {
                values.iter().map(|v| v[index[0] as usize]).collect()
            }
            Tables::Dense(t) => t.iter().map(|t| t[0]).collect(),
        }
    }

    fn combine(&self, field: &Fqk<DEGREE>, values: &[E]) -> Result<E> {
        if values.len() != self.count() {
            return Err(Error::Shape("a factor names no value".into()));
        }
        Ok(match &self.kind {
            Kind::Product { weights, arity } => {
                weights
                    .iter()
                    .enumerate()
                    .fold(field.zero(), |sum, (p, w)| {
                        let product = values[p * arity..(p + 1) * arity]
                            .iter()
                            .fold(*w, |acc, v| field.mul(&acc, v));
                        field.add(&sum, &product)
                    })
            }
            Kind::Leaf { polynomial } => horner(field, polynomial, &values[0]),
        })
    }
}

/// The class of a digit $w$: $w$ for $w \ge 0$, $-w - 1$ otherwise, with $s = w(w + 1) = j(j + 1)$.
fn class(w: i64) -> u64 {
    if w >= 0 { w as u64 } else { (-(w + 1)) as u64 }
}

/// The tables of the range check's stages, by classes when the classes of `w` pay for the first
/// round, entry by entry otherwise: the values of $s$ and of the node tables of the levels below
/// the root, the leaves last (module documentation).
fn stage_tables(
    field: &Fqk<DEGREE>,
    w: &[i64],
    leaves: &[Vec<E>],
    arities: &[usize],
) -> (Tables, Vec<Tables>) {
    let classes = w
        .iter()
        .map(|x| class(*x))
        .max()
        .map_or(0, |c| c as usize + 1);
    let by_classes = classes <= MAX_CLASSES && classes_pay(classes, w.len() / 2);
    let zq = field.zq();
    // The values of s, by class or by entry, and how a level of node tables is formed from them.
    let s: Vec<E> = if by_classes {
        (0..classes as u64)
            .map(|j| field.from_base(j * (j + 1) % P32))
            .collect()
    } else {
        w.par_iter()
            .map(|x| field.from_base(zq.from_i128(i128::from(*x) * (i128::from(*x) + 1))))
            .collect()
    };
    let mut levels: Vec<Vec<Vec<E>>> = Vec::with_capacity(arities.len());
    if arities.len() > 1 {
        levels.push(
            leaves
                .iter()
                .map(|l| s.par_iter().map(|x| horner(field, l, x)).collect())
                .collect(),
        );
        for arity in arities[1..arities.len() - 1].iter().rev() {
            let below = levels.last().expect("a level below");
            let above = below
                .chunks(*arity)
                .map(|children| {
                    (0..s.len())
                        .into_par_iter()
                        .map(|x| {
                            children
                                .iter()
                                .fold(field.one(), |p, c| field.mul(&p, &c[x]))
                        })
                        .collect()
                })
                .collect();
            levels.push(above);
        }
        levels.reverse();
    }
    let wrap = |values: Vec<Vec<E>>| {
        if by_classes {
            Tables::Classes {
                index: w.par_iter().map(|x| class(*x) as u32).collect(),
                classes,
                values,
            }
        } else {
            Tables::Dense(values)
        }
    };
    let stages = levels.into_iter().map(wrap).collect();
    (wrap(vec![s]), stages)
}

/// The prover's range check of the witness `w` (signed entries, $2^{\mu'}$ of them) at the range
/// point $\tau_0$ (module documentation). With `strict` off, the sum-checks are run without
/// checking the claims, as a cheating prover would (for the tests).
///
/// # Errors
/// [`Error::Parameter`] for an unsupported $b^\star$, [`Error::Shape`] for a witness of another
/// length, [`Error::Protocol`] (strict only) for an entry out of range, sampling errors.
pub(crate) fn prove(
    field: &Fqk<DEGREE>,
    fs: &mut Fs,
    b_range: u64,
    w: &[i64],
    tau0: &[E],
    strict: bool,
) -> Result<(RangeProof, Vec<E>, E)> {
    prove_with(kafes_simd::kernels(), field, fs, b_range, w, tau0, strict)
}

/// [`prove`] with the given vector kernels (`kafes_simd::vectorize_with`), for the tests.
fn prove_with(
    kernels: Kernels,
    field: &Fqk<DEGREE>,
    fs: &mut Fs,
    b_range: u64,
    w: &[i64],
    tau0: &[E],
    strict: bool,
) -> Result<(RangeProof, Vec<E>, E)> {
    let arities = arities(b_range)?;
    if w.len() != 1usize.checked_shl(tau0.len() as u32).unwrap_or(0) {
        return Err(Error::Shape(format!(
            "a range check of {} entries at a point of {} coordinates",
            w.len(),
            tau0.len()
        )));
    }
    let leaf_arity = arities[arities.len() - 1];
    let leaves = leaves(field, b_range, leaf_arity);
    let (s, mut levels) = stage_tables(field, w, &leaves, arities);
    let mut claim = field.zero();
    let mut weights = vec![field.one()];
    let mut tau = tau0.to_vec();
    let mut stages = Vec::with_capacity(arities.len() - 1);
    for (i, arity) in arities[..arities.len() - 1].iter().enumerate() {
        let tables = core::mem::replace(&mut levels[i], Tables::Dense(Vec::new()));
        let kind = Kind::Product {
            weights: weights.clone(),
            arity: *arity,
        };
        let stage = Stage::new(tables, kind, tau.len(), kernels);
        let shape = Shape::eq_factored(tau, arity + 1);
        let (sumcheck, opening) = sumcheck::prove_rounds(field, fs, &shape, &claim, stage, strict)?;
        let children = opening.evaluations;
        fs.absorb(b"akita/range/children", field, &children);
        let gamma = fs.field_challenge(b"akita/range/gamma", field)?;
        weights = powers(field, &gamma, children.len());
        claim = sumcheck_combine(field, &weights, &children);
        tau = opening.reduction.point;
        stages.push(StageProof { sumcheck, children });
    }
    let polynomial = batched_leaf(field, &weights, &leaves);
    let stage = Stage::new(s, Kind::Leaf { polynomial }, tau.len(), kernels);
    let shape = Shape::eq_factored(tau, leaf_arity + 1);
    let (leaf, opening) = sumcheck::prove_rounds(field, fs, &shape, &claim, stage, strict)?;
    let image = opening.evaluations[0];
    fs.absorb(b"akita/range/image", field, &[image]);
    Ok((
        RangeProof {
            stages,
            leaf,
            image,
        },
        opening.reduction.point,
        image,
    ))
}

/// $\sum_c W_c v_c$.
fn sumcheck_combine(field: &Fqk<DEGREE>, weights: &[E], values: &[E]) -> E {
    weights
        .iter()
        .zip(values)
        .fold(field.zero(), |acc, (w, v)| {
            field.add(&acc, &field.mul(w, v))
        })
}

/// Replays the range check at the range point $\tau_0$ and returns $(r_{virt}, s_{claim})$ (module
/// documentation).
///
/// # Errors
/// [`VerifyError::Malformed`] for a proof of the wrong shape, [`VerifyError::Check`] if a stage's
/// final value is not given by the next values, and the errors of the sum-checks.
pub(crate) fn verify(
    field: &Fqk<DEGREE>,
    fs: &mut Fs,
    b_range: u64,
    tau0: &[E],
    proof: &RangeProof,
) -> core::result::Result<(Vec<E>, E), VerifyError> {
    let arities = arities(b_range)?;
    if proof.stages.len() + 1 != arities.len() {
        return Err(VerifyError::Malformed(format!(
            "{} product stages where the range has {}",
            proof.stages.len(),
            arities.len() - 1
        )));
    }
    let leaf_arity = arities[arities.len() - 1];
    let leaves = leaves(field, b_range, leaf_arity);
    let mut claim = field.zero();
    let mut weights = vec![field.one()];
    let mut tau = tau0.to_vec();
    for (stage, arity) in proof.stages.iter().zip(arities) {
        let expected = weights.len() * arity;
        if stage.children.len() != expected
            || !stage.children.iter().all(|x| field::is_canonical(field, x))
        {
            return Err(VerifyError::Malformed(format!(
                "a range stage with {} child values where {expected} canonical ones are expected",
                stage.children.len()
            )));
        }
        let shape = Shape::eq_factored(tau, arity + 1);
        let reduction = sumcheck::verify(field, fs, &shape, &claim, &stage.sumcheck)?;
        let products: Vec<E> = stage
            .children
            .chunks(*arity)
            .map(|c| c.iter().fold(field.one(), |p, x| field.mul(&p, x)))
            .collect();
        if sumcheck_combine(field, &weights, &products) != reduction.value {
            return Err(VerifyError::Check(
                "a range stage does not end on the product of its children".into(),
            ));
        }
        fs.absorb(b"akita/range/children", field, &stage.children);
        let gamma = fs.field_challenge(b"akita/range/gamma", field)?;
        weights = powers(field, &gamma, stage.children.len());
        claim = sumcheck_combine(field, &weights, &stage.children);
        tau = reduction.point;
    }
    if weights.len() != leaves.len() {
        return Err(VerifyError::Malformed(
            "the last range stage does not meet the leaves".into(),
        ));
    }
    if !field::is_canonical(field, &proof.image) {
        return Err(VerifyError::Malformed(
            "the range image is not canonical".into(),
        ));
    }
    let polynomial = batched_leaf(field, &weights, &leaves);
    let shape = Shape::eq_factored(tau, leaf_arity + 1);
    let reduction = sumcheck::verify(field, fs, &shape, &claim, &proof.leaf)?;
    if horner(field, &polynomial, &proof.image) != reduction.value {
        return Err(VerifyError::Check(
            "the last range stage does not end on its polynomial at the range image".into(),
        ));
    }
    fs.absorb(b"akita/range/image", field, &[proof.image]);
    Ok((reduction.point, proof.image))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::p32;
    use crate::mle;
    use kafes_sampling::ShakePrg;
    use kafes_sampling::uniform::{uniform_below, uniform_mod_q};

    /// $2^\mu$ entries of $A_{b^\star}$ from a stream.
    fn digits(seed: u8, b_range: u64, mu: usize) -> Vec<i64> {
        let mut prg = ShakePrg::new(&[seed; 32], b"kafes-akita/test/range", 0);
        (0..1usize << mu)
            .map(|_| uniform_below(&mut prg, b_range).unwrap() as i64 - (b_range / 2) as i64)
            .collect()
    }

    fn point(field: &Fqk<DEGREE>, seed: u8, mu: usize) -> Vec<E> {
        let mut prg = ShakePrg::new(&[seed; 32], b"kafes-akita/test/range-point", 0);
        uniform_mod_q(&mut prg, field.modulus(), mu * DEGREE)
            .unwrap()
            .as_chunks::<DEGREE>()
            .0
            .iter()
            .map(|c| kafes_math::Ext(*c))
            .collect()
    }

    /// The range check of 0.1.0 on the generic engine (`Summand`), for comparison.
    fn prove_generic(
        field: &Fqk<DEGREE>,
        fs: &mut Fs,
        b_range: u64,
        w: &[i64],
        tau0: &[E],
        strict: bool,
    ) -> Result<(RangeProof, Vec<E>, E)> {
        let arities = arities(b_range)?;
        let zq = field.zq();
        let s: Vec<E> = w
            .iter()
            .map(|x| field.from_base(zq.from_i128(i128::from(*x) * (i128::from(*x) + 1))))
            .collect();
        let leaf_arity = arities[arities.len() - 1];
        let leaves = leaves(field, b_range, leaf_arity);
        let mut levels: Vec<Vec<Vec<E>>> = Vec::with_capacity(arities.len());
        if arities.len() > 1 {
            levels.push(
                leaves
                    .iter()
                    .map(|l| s.iter().map(|x| horner(field, l, x)).collect())
                    .collect(),
            );
            for arity in arities[1..arities.len() - 1].iter().rev() {
                let below = levels.last().unwrap();
                let above = below
                    .chunks(*arity)
                    .map(|children| {
                        (0..s.len())
                            .map(|x| {
                                children
                                    .iter()
                                    .fold(field.one(), |p, c| field.mul(&p, &c[x]))
                            })
                            .collect()
                    })
                    .collect();
                levels.push(above);
            }
            levels.reverse();
        }
        let run = |fs: &mut Fs, shape: &Shape<DEGREE>, claim: &E, summand: Summand<DEGREE>| {
            if strict {
                sumcheck::prove(field, fs, shape, claim, summand)
            } else {
                sumcheck::prove_relaxed(field, fs, shape, claim, summand)
            }
        };
        let mut claim = field.zero();
        let mut weights = vec![field.one()];
        let mut tau = tau0.to_vec();
        let mut stages = Vec::new();
        for (i, arity) in arities[..arities.len() - 1].iter().enumerate() {
            let tables = core::mem::take(&mut levels[i]);
            let summand = Summand::new(tables, product_terms(&weights, *arity))?;
            let shape = Shape::eq_factored(tau, arity + 1);
            let (sumcheck, opening) = run(fs, &shape, &claim, summand)?;
            let children = opening.evaluations;
            fs.absorb(b"akita/range/children", field, &children);
            let gamma = fs.field_challenge(b"akita/range/gamma", field)?;
            weights = powers(field, &gamma, children.len());
            claim = sumcheck_combine(field, &weights, &children);
            tau = opening.reduction.point;
            stages.push(StageProof { sumcheck, children });
        }
        let polynomial = batched_leaf(field, &weights, &leaves);
        let summand = Summand::new(vec![s], leaf_terms(&polynomial))?;
        let shape = Shape::eq_factored(tau, leaf_arity + 1);
        let (leaf, opening) = run(fs, &shape, &claim, summand)?;
        let image = opening.evaluations[0];
        fs.absorb(b"akita/range/image", field, &[image]);
        Ok((
            RangeProof {
                stages,
                leaf,
                image,
            },
            opening.reduction.point,
            image,
        ))
    }

    /// The stages by classes give the proof, the point, the image and the transcript of the
    /// generic engine, for every range, at sizes where the classes pay for no round, for some
    /// rounds and for many, and for digits out of the range with the checks off (a cheating
    /// prover), among them digits with too many classes.
    #[test]
    fn the_stages_by_classes_are_the_generic_engine() {
        let field = p32().unwrap();
        for b in [4u64, 8, 16, 32, 64] {
            for mu in [1usize, 3, 7, 12, 14] {
                for cheat in [None, Some(3 * b as i64), Some(-5000)] {
                    let mut w = digits(b as u8 + mu as u8, b, mu);
                    if let Some(x) = cheat {
                        w[(1 << mu) - 1] = x;
                    }
                    let tau0 = point(&field, 40 + mu as u8, mu);
                    let strict = cheat.is_none();
                    let mut a = Fs::new(&[8; 32]);
                    let want = prove_generic(&field, &mut a, b, &w, &tau0, strict).unwrap();
                    for kernels in kafes_simd::vectorize_choices() {
                        let mut c = Fs::new(&[8; 32]);
                        let got =
                            prove_with(kernels, &field, &mut c, b, &w, &tau0, strict).unwrap();
                        assert_eq!(got, want, "b* = {b}, mu = {mu}, {cheat:?}");
                        assert_eq!(a.digest(), c.digest());
                    }
                }
            }
        }
    }

    #[test]
    fn the_trees_have_the_papers_shapes() {
        let field = p32().unwrap();
        for (b, nodes) in [
            (4u64, vec![1usize, 2]),
            (8, vec![1, 4]),
            (16, vec![1, 2, 8]),
            (32, vec![1, 4, 16]),
            (64, vec![1, 2, 8, 32]),
        ] {
            let a = arities(b).unwrap();
            let mut counts = vec![1usize];
            for arity in a {
                counts.push(counts.last().unwrap() * arity);
            }
            assert_eq!(counts, nodes, "b* = {b}");
            // The leaves multiply to Q_sq, whose roots are j(j + 1).
            let leaves = leaves(&field, b, a[a.len() - 1]);
            assert_eq!(leaves.len() * a[a.len() - 1], b as usize / 2);
            for j in 0..b / 2 {
                let s = field.from_base(j * (j + 1));
                let q: E = leaves
                    .iter()
                    .fold(field.one(), |p, l| field.mul(&p, &horner(&field, l, &s)));
                assert!(field.is_zero(&q));
            }
            assert!(!field.is_zero(&leaves.iter().fold(field.one(), |p, l| {
                field.mul(&p, &horner(&field, l, &field.from_base(b * (b + 1))))
            })));
        }
        assert!(arities(2).is_err() && arities(128).is_err() && arities(12).is_err());
    }

    #[test]
    fn digits_in_range_pass_and_the_claim_is_the_extension_of_s() {
        let field = p32().unwrap();
        for b in [4u64, 8, 16, 32, 64] {
            for mu in [1usize, 4, 7] {
                let w = digits(b as u8 + mu as u8, b, mu);
                let tau0 = point(&field, mu as u8, mu);
                let mut prover = Fs::new(&[5; 32]);
                let (proof, r_virt, image) =
                    prove(&field, &mut prover, b, &w, &tau0, true).unwrap();
                let mut verifier = Fs::new(&[5; 32]);
                let (r, claim) = verify(&field, &mut verifier, b, &tau0, &proof).unwrap();
                assert_eq!((r.clone(), claim), (r_virt, image), "b* = {b}, mu = {mu}");
                assert_eq!(prover.digest(), verifier.digest());
                let s: Vec<E> = w
                    .iter()
                    .map(|x| field.from_base(field.zq().from_i64(x * (x + 1))))
                    .collect();
                assert_eq!(mle::evaluate(&field, &s, &r), image, "b* = {b}, mu = {mu}");
            }
        }
    }

    #[test]
    fn a_digit_out_of_range_is_rejected() {
        let field = p32().unwrap();
        for b in [4u64, 8, 16, 32, 64] {
            let mu = 6;
            let tau0 = point(&field, 3, mu);
            let half = (b / 2) as i64;
            for (at, bad) in [(0usize, half), (17, -half - 1), (63, 3 * half), (40, -1000)] {
                let mut w = digits(b as u8, b, mu);
                w[at] = bad;
                // The honest prover refuses, and a prover that runs the sum-checks anyway is
                // rejected.
                assert!(prove(&field, &mut Fs::new(&[6; 32]), b, &w, &tau0, true).is_err());
                let (proof, _, _) =
                    prove(&field, &mut Fs::new(&[6; 32]), b, &w, &tau0, false).unwrap();
                assert!(
                    verify(&field, &mut Fs::new(&[6; 32]), b, &tau0, &proof).is_err(),
                    "b* = {b}, entry {at} = {bad}"
                );
            }
        }
    }

    #[test]
    fn every_message_is_bound() {
        let field = p32().unwrap();
        for b in [8u64, 64] {
            let mu = 5;
            let w = digits(11, b, mu);
            let tau0 = point(&field, 12, mu);
            let (proof, _, _) = prove(&field, &mut Fs::new(&[7; 32]), b, &w, &tau0, true).unwrap();
            let bump = |x: &mut E| x.0[1] = (x.0[1] + 1) % field.modulus();
            let rejects =
                |p: &RangeProof| verify(&field, &mut Fs::new(&[7; 32]), b, &tau0, p).is_err();
            for s in 0..proof.stages.len() {
                for r in 0..mu {
                    let mut bad = proof.clone();
                    bump(&mut bad.stages[s].sumcheck.rounds[r][0]);
                    assert!(rejects(&bad), "b* = {b}, stage {s}, round {r}");
                }
                for c in 0..proof.stages[s].children.len() {
                    let mut bad = proof.clone();
                    bump(&mut bad.stages[s].children[c]);
                    assert!(rejects(&bad), "b* = {b}, stage {s}, child {c}");
                }
            }
            for r in 0..mu {
                for k in 0..proof.leaf.rounds[r].len() {
                    let mut bad = proof.clone();
                    bump(&mut bad.leaf.rounds[r][k]);
                    assert!(rejects(&bad), "b* = {b}, leaf round {r}, coefficient {k}");
                }
            }
            let mut bad = proof.clone();
            bump(&mut bad.image);
            assert!(rejects(&bad), "b* = {b}, image");
        }
    }
}
