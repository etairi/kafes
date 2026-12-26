//! One nonterminal fold (paper, Section 5 and Fig. 4) for one claim, opened by direct coefficient
//! packing or by the evaluation trace (`crate::schedule::OpeningMethod`), with the quotient lift,
//! and payloads sent as they are or compressed (`crate::compress`).
//!
//! **Messages and challenges**, in transcript order:
//! 0. Under the evaluation trace, the tensor reduction of the claim $\tilde f(\mathbf r) = v$
//!    (`crate::tensor`), which leaves $\rho$, $\theta$ and the value $T$. Under packing the claim
//!    is opened directly, at $\mathbf r$, with nothing sent.
//! 1. The partial evaluations, $e_i = \sum_x a_x F_{iM + x}$ in $\mathcal R_{q,d_A}$ under the
//!    trace (Eq. (66), `crate::trace`) and $e_i(Y)$ in $E\[Y\]/(Y^{d_{car}} + 1)$ under packing
//!    (Eq. (57), `crate::packing`), are decomposed in base $b_1$, $\hat{\mathbf e}$, and the
//!    prover sends the opening payload: $\mathbf v = \mathbf D \hat{\mathbf e}$ (Eq. (70)), or at a
//!    compressed level the payload of its chain $\mathbf H_1, \mathbf H_2$.
//! 2. The scalar weights (Eqs. (71) and (72) under packing, their counterpart of Section 5.4 under
//!    the trace): with one claim the only weight is $\vartheta = 1$ and no challenge is drawn
//!    (Section 5.6), so the scalar row's target is $v_{root} = v$ under packing (without padding,
//!    $\phi = 1$) and $T$ under the trace.
//!    The prover sends a nonce $n < N_{try}$, and the fold challenges, one per block, are drawn
//!    from one seed under that nonce (`crate::challenges`): $c_i \in C_{d_{car}}$ in the subring,
//!    which acts on the source blocks as $c^A_i = \iota(c_i)$, under packing, and $c_i = c^A_i \in
//!    C_{d_A}$ under the trace. The prover keeps the first nonce whose response $\mathbf z =
//!    \sum_i c^A_i \mathbf s_i$ (Eq. (73)) has $\delta_f$ balanced digits in base $b_z$,
//!    $\hat{\mathbf z}$ (Eq. (74)).
//! 3. The successor witness $w = \hat{\mathbf z} \Vert \hat{\mathbf e} \Vert \hat{\mathbf t}
//!    \Vert \hat{\mathbf Q}$ and, at a compressed level, the digits of both chains and their
//!    quotients (`crate::schedule::Layout`), with the quotients of `crate::relation`, is
//!    committed under the next level's shape and its payload sent, or, at the last fold, the
//!    prover sends the terminal's inner state $\mathbf t_i = \mathbf A_{term} \mathbf s_i$ of
//!    its blocks (Section 8.2).
//! 4. The verifier draws $\alpha \in E$, $\tau_0 \in E^{\mu'}$ and $\tau_1 \in E^{s_{rel}}$, the
//!    range check of `crate::range` leaves $s_{claim} = \tilde s(r_{virt})$, the verifier draws
//!    $\zeta_{bin}$ at a compressed level ($\zeta_{bin} = 0$ otherwise) and $\gamma$, and one
//!    standard sum-check of degree 3 proves (Eq. (125))
//!    $$V + \gamma s_{claim} = \sum_x \tilde w(x) m(x) + \left(\gamma \widetilde{eq}(r_{virt}, x) +
//!    \zeta_{bin} \widetilde{eq}_{I_{bin}}(r_{virt}, x)\right) \tilde w(x)(\tilde w(x) + 1),$$
//!    with $m$ and $V$ the batched row of `crate::relation` and $\widetilde{eq}_{I_{bin}}$ the
//!    extension of $x \mapsto 1_{I_{bin}}(x) \widetilde{eq}(r_{virt}, x)$ over the positions
//!    $I_{bin}$ of the chains' digits, which the term restricts to $\lbrace -1, 0 \rbrace$
//!    (Remark 6.2). The prover sends $v_W = \tilde w(r_2)$, and the verifier checks the last round
//!    with $m(r_2)$ and the weights of the second term at $r_2$, which it computes.
//! 5. The claim $\tilde w(r_2) = v_W$ passes to the next level, which opens it by its own method:
//!    a packing fold can lead to a fold of the trace or to the terminal without any bridge
//!    (Section 8.1).

use crate::commit::{self, Committed, Sources, with_sources};
use crate::compress::{self, ChainWitness};
use crate::ctx::Ctx;
use crate::error::VerifyError;
use crate::field::{self, DEGREE, E};
use crate::fs::Fs;
use crate::fused::{Fused, Weights};
use crate::mle;
use crate::packing;
use crate::range::{self, RangeProof};
use crate::relation::{self, ChainMaps, Point, Private, Public};
use crate::schedule::{FoldGeometry, OpeningMethod, Path, Plan};
use crate::setup::View;
use crate::sumcheck::{self, Shape};
use crate::tensor::{self, TensorProof};
use crate::trace;
use crate::{Error, Result};
use core::ops::Range;
use kafes_math::decompose::{g_inv_rows, j_inv_scalar, representable_range};
use kafes_math::par::loops::*;
use kafes_math::{Fqk, Ring, Zq};
use kafes_simd::Kernels;

/// An opening claim $\tilde f(\mathbf r) = v$ on the vector that a level's commitment binds.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Claim {
    /// $\mathbf r$.
    pub(crate) point: Vec<E>,
    /// $v$.
    pub(crate) value: E,
}

/// The prover's messages of one fold (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct FoldProof {
    /// Step 0: the tensor reduction under the evaluation trace, `None` under packing.
    pub(crate) tensor: Option<TensorProof>,
    /// The opening payload: $\mathbf v = \mathbf D \hat{\mathbf e}$, $n_D d_D$ residues by row
    /// and coefficient, or at a compressed level the 32 residues of its chain's payload.
    pub(crate) opening: Vec<u64>,
    /// The nonce of the fold challenges.
    pub(crate) nonce: u32,
    /// The successor's payload ($S_B n_B d_B$ residues, or 32 for a compressed successor), or at
    /// the last fold the terminal's inner state ($B n_A d_A$ residues, block, row and
    /// coefficient).
    pub(crate) next: Vec<u64>,
    /// The range check of the successor witness.
    pub(crate) range: RangeProof,
    /// The fused sum-check.
    pub(crate) relation: sumcheck::Proof<DEGREE>,
    /// $v_W = \tilde w(r_2)$.
    pub(crate) value: E,
}

/// A deviation of a cheating prover, for the tests, at fold `h`. Every cheating fold runs its
/// sum-checks without checking their claims.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) enum Cheat {
    /// The honest prover.
    None,
    /// The response kept, but one digit of it moved out of the range while the recomposition
    /// stays.
    Digit(usize),
    /// One added to a coefficient of the fold row's quotient: the carrier row's under packing.
    Quotient(usize),
    /// A false claim. Under the trace the column partials are moved to pass their check, and the
    /// scalar row rejects. Under packing the partials stay those of the vector, and the scalar
    /// row rejects.
    Value(usize),
    /// Digits of the chain of the path that are not binary: the chain of the commitment that fold
    /// `h` opens, made when that commitment is, or fold `h`'s opening chain. Every row of the
    /// relation holds.
    Binary(usize, Path),
    /// One added to a coordinate of partial 0 before its digits and the opening payload are
    /// formed, which breaks the fold row and the scalar row.
    Partial(usize),
    /// A false claim at a packing fold, with the coordinates of carrier coefficient 0 of partial
    /// 0 moved so that the scalar opening gives it: the scalar row holds and the carrier row
    /// rejects.
    Carrier(usize),
    /// The response of a packing fold folds block 0 by $X \iota(c_0)$, a challenge of the same
    /// norms outside $\iota(S)$, instead of $\iota(c_0)$.
    Subring(usize),
}

impl Cheat {
    /// Whether the cheat deviates at fold `h`, whose sum-checks then do not check their claims.
    fn at(self, h: usize) -> bool {
        match self {
            Cheat::None => false,
            Cheat::Digit(c)
            | Cheat::Quotient(c)
            | Cheat::Value(c)
            | Cheat::Binary(c, _)
            | Cheat::Partial(c)
            | Cheat::Carrier(c)
            | Cheat::Subring(c) => c == h,
        }
    }
}

/// The weights of the point that a fold opens, by its opening method.
enum Opened {
    /// The weights of the claim's point (`crate::packing`).
    Packing(packing::Weights),
    /// The weights of the reduced point and $\theta$ (`crate::trace`, `crate::tensor`).
    Trace {
        /// The weights of $\rho$.
        weights: trace::Weights,
        /// $\theta$.
        theta: E,
    },
}

impl Opened {
    /// The point of the relation (`crate::relation::Point`).
    ///
    /// # Errors
    /// [`Error::Parameter`] if the context has no subfield of degree $d_A$ for a fold of the
    /// trace.
    fn point<'a>(&'a self, ctx: &'a Ctx, d_a: usize) -> Result<Point<'a>> {
        Ok(match self {
            Opened::Packing(w) => Point::Packing(w),
            Opened::Trace { weights, theta } => Point::Trace {
                weights,
                sub: ctx.subfield(d_a)?,
                theta: *theta,
            },
        })
    }
}

/// $\hat{\mathbf e}$: the coordinates of every partial cut into native blocks of $d_D$, each
/// decomposed in base $b_1$, digit $\ell$ of native block $y$ of partial $i$ as the element
/// [`FoldGeometry::partial_element`].
fn partial_digits(zq: &Zq, fold: &FoldGeometry, partials: &[Vec<u64>]) -> Result<Vec<i64>> {
    let o = fold.outer();
    let (d_d, delta) = (fold.d_d, o.delta_open);
    // The elements of one partial: its native blocks and their digits, consecutive.
    let per = fold.natives() * delta;
    let mut out = vec![0i64; partials.len() * per * d_d];
    out.par_chunks_mut(per * d_d)
        .zip(partials.par_iter())
        .enumerate()
        .try_for_each(|(i, (out, e))| -> Result<()> {
            let first = fold.partial_element(i, 0, 0);
            debug_assert_eq!(first, i * per, "the partials are consecutive");
            let mut scratch = vec![0i64; d_d];
            for (y, chunk) in e.chunks_exact(d_d).enumerate() {
                let at = (fold.partial_element(i, y, 0) - first) * d_d;
                g_inv_rows(
                    zq,
                    o.b_open,
                    delta,
                    chunk,
                    &mut out[at..at + delta * d_d],
                    &mut scratch,
                )?;
            }
            Ok(())
        })?;
    Ok(out)
}

/// $\mathbf v = \mathbf D \hat{\mathbf e}$ as $n_D d_D$ residues.
fn opening_image(ctx: &Ctx, ring_d: &Ring, d: &View<'_>, digits: &[i64]) -> Result<Vec<u64>> {
    let norm = commit::inf_norm(digits);
    Ok(commit::products(ctx, ring_d, d, &[digits], norm)?
        .into_iter()
        .flatten()
        .flat_map(|p| p.0)
        .collect())
}

/// $\mathbf z = \sum_i c_i \mathbf s_i$ over the integers, $m_A$ elements of $d_A$ coefficients.
///
/// # Errors
/// [`Error::Parameter`] if the sums could leave `i64`: each coefficient is at most $\sum_i \lVert
/// c_i \rVert_1 \lVert \mathbf s_i \rVert_\infty$ in absolute value, which must fit (for a checked
/// schedule it does), [`Error::Shape`] for challenges and sources of other numbers or lengths.
pub(crate) fn response<T: Copy + Into<i64> + Sync>(
    ring: &Ring,
    challenges: &[Vec<i64>],
    sources: &[Vec<T>],
) -> Result<Vec<i64>> {
    let d = ring.degree();
    let width = sources.first().map_or(0, Vec::len);
    if challenges.len() != sources.len() || sources.iter().any(|s| s.len() != width) {
        return Err(Error::Shape(format!(
            "{} challenges for {} source blocks of unequal lengths",
            challenges.len(),
            sources.len()
        )));
    }
    let bound = challenges
        .iter()
        .zip(sources)
        .try_fold(0u128, |acc, (c, s)| {
            let l1 = c.iter().map(|x| u128::from(x.unsigned_abs())).sum::<u128>();
            acc.checked_add(l1.checked_mul(u128::from(commit::inf_norm(s)))?)
        });
    if !bound.is_some_and(|b| b <= i64::MAX as u128) {
        return Err(Error::Parameter(
            "the sums of the response could leave i64".into(),
        ));
    }
    if bound.is_some_and(|b| b <= i32::MAX as u128) && d.is_multiple_of(BLOCK) {
        return Ok(response_i32(kafes_simd::kernels(), d, challenges, sources));
    }
    let sparse = challenges
        .iter()
        .map(|c| Ok(ring.sparse(c)?))
        .collect::<Result<Vec<_>>>()?;
    let mut z = vec![0i64; width];
    z.par_chunks_mut(d)
        .enumerate()
        .try_for_each(|(j, out)| -> Result<()> {
            let mut wide = vec![0i64; d];
            for (c, s) in sparse.iter().zip(sources) {
                for (w, x) in wide.iter_mut().zip(&s[j * d..(j + 1) * d]) {
                    *w = (*x).into();
                }
                ring.add_sparse_product_signed(out, c, &wide)?;
            }
            Ok(())
        })?;
    Ok(z)
}

/// The coefficients of a response that [`Sparse`] sums in registers at once.
const BLOCK: usize = 64;

/// [`response`] in `i32`, when its bound fits: for each column, the rows of every source block are
/// doubled negacyclically, $(-a_0, \dots, -a_{d-1}, a_0, \dots, a_{d-1})$, so that the term $c X^j a$
/// is $c$ times the $d$ entries from $d - j$ (as kafes-math's `Ring::add_sparse_product_signed_with`
/// takes them), and each [`BLOCK`] coefficients of the column take every term of every challenge in
/// registers ([`Sparse`], in `kafes_simd::vectorize_with`), the terms of each challenge grouped by
/// coefficient so that the loops do not branch. The sums are integers, the same in any order, and
/// every partial sum is within the bound.
fn response_i32<T: Copy + Into<i64> + Sync>(
    kernels: Kernels,
    d: usize,
    challenges: &[Vec<i64>],
    sources: &[Vec<T>],
) -> Vec<i64> {
    let terms: Vec<Terms> = challenges.iter().map(|c| Terms::new(c)).collect();
    let width = sources.first().map_or(0, Vec::len);
    let mut z = vec![0i64; width];
    z.par_chunks_mut(d).enumerate().for_each_init(
        || vec![0i32; sources.len() * 2 * d],
        |doubled, (j, out)| {
            for (s, buffer) in sources.iter().zip(doubled.chunks_exact_mut(2 * d)) {
                let (low, high) = buffer.split_at_mut(d);
                for ((x, l), h) in s[j * d..(j + 1) * d].iter().zip(low).zip(high) {
                    let x: i64 = (*x).into();
                    *l = -(x as i32);
                    *h = x as i32;
                }
            }
            kafes_simd::vectorize_with(
                kernels,
                Sparse {
                    d,
                    terms: &terms,
                    doubled,
                    out,
                },
            );
        },
    );
    z
}

/// The nonzero coefficients of a challenge by value: the positions of the coefficients 1, -1, 2
/// and -2, and the other coefficients with their positions.
struct Terms {
    plus_one: Vec<usize>,
    minus_one: Vec<usize>,
    plus_two: Vec<usize>,
    minus_two: Vec<usize>,
    other: Vec<(usize, i32)>,
}

impl Terms {
    fn new(c: &[i64]) -> Self {
        let mut terms = Self {
            plus_one: Vec::new(),
            minus_one: Vec::new(),
            plus_two: Vec::new(),
            minus_two: Vec::new(),
            other: Vec::new(),
        };
        for (k, x) in c.iter().enumerate() {
            match *x {
                0 => {}
                1 => terms.plus_one.push(k),
                -1 => terms.minus_one.push(k),
                2 => terms.plus_two.push(k),
                -2 => terms.minus_two.push(k),
                x => terms.other.push((k, x as i32)),
            }
        }
        terms
    }
}

/// One column of [`response_i32`]: `out` from the doubled rows of the column of every block.
struct Sparse<'a> {
    d: usize,
    terms: &'a [Terms],
    doubled: &'a [i32],
    out: &'a mut [i64],
}

impl kafes_simd::Vectorize for Sparse<'_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        let d = self.d;
        let mut at = 0;
        while at < d {
            let mut sums = [0i32; BLOCK];
            for (i, terms) in self.terms.iter().enumerate() {
                let row = &self.doubled[i * 2 * d..(i + 1) * 2 * d];
                for position in &terms.plus_one {
                    let w = &row[d - position + at..][..BLOCK];
                    for k in 0..BLOCK {
                        sums[k] += w[k];
                    }
                }
                for position in &terms.minus_one {
                    let w = &row[d - position + at..][..BLOCK];
                    for k in 0..BLOCK {
                        sums[k] -= w[k];
                    }
                }
                for position in &terms.plus_two {
                    let w = &row[d - position + at..][..BLOCK];
                    for k in 0..BLOCK {
                        sums[k] += 2 * w[k];
                    }
                }
                for position in &terms.minus_two {
                    let w = &row[d - position + at..][..BLOCK];
                    for k in 0..BLOCK {
                        sums[k] -= 2 * w[k];
                    }
                }
                for (position, c) in &terms.other {
                    let w = &row[d - position + at..][..BLOCK];
                    for k in 0..BLOCK {
                        sums[k] += c * w[k];
                    }
                }
            }
            for k in 0..BLOCK {
                self.out[at + k] = i64::from(sums[k]);
            }
            at += BLOCK;
        }
    }
}

/// $X c$ in $\mathcal R_{q,d}$, the negacyclic shift of the signed coefficients `c` by one.
fn shift(c: &[i64]) -> Vec<i64> {
    let d = c.len();
    (0..d)
        .map(|k| if k == 0 { -c[d - 1] } else { c[k - 1] })
        .collect()
}

/// The nonce, the fold challenges and the response (step 2): the first nonce below $N_{try}$
/// whose response has $\delta_f$ digits in base $b_z$, with `fs` advanced past its challenges.
/// The challenges are returned as drawn, in the subring under packing, and the response is that
/// of $c^A_i$ ([`FoldGeometry::ambient`]), with block 0 folded by $X c^A_0$ when `off_subring`.
fn respond(
    ring: &Ring,
    fold: &FoldGeometry,
    fs: &mut Fs,
    sources: &Sources,
    off_subring: bool,
) -> Result<(u32, Vec<Vec<i64>>, Vec<i64>)> {
    let (min, max) = representable_range(fold.b_fold, fold.delta_fold);
    for nonce in 0..fold.nonces {
        let mut trial = fs.clone();
        trial.absorb_bytes(b"akita/fold/nonce", &nonce.to_le_bytes());
        let challenges = trial.fold_challenges(
            b"akita/fold/challenges",
            &fold.family,
            None,
            fold.input.blocks,
        )?;
        let mut ambient = fold.ambient(&challenges);
        if off_subring {
            ambient[0] = shift(&ambient[0]);
        }
        let z = with_sources!(sources, s => response(ring, &ambient, s))?;
        if z.iter().all(|c| (min..=max).contains(&i128::from(*c))) {
            *fs = trial;
            return Ok((nonce, challenges, z));
        }
    }
    Err(Error::Protocol(format!(
        "no nonce below {} gives a response of {} digits in base {}",
        fold.nonces, fold.delta_fold, fold.b_fold
    )))
}

/// $\hat{\mathbf z}$: every coefficient of the response decomposed into $\delta_f$ balanced digits
/// of base $b_z$, digit $v$ of column $j$ as the element [`FoldGeometry::response_element`].
fn response_digits(fold: &FoldGeometry, z: &[i64]) -> Result<Vec<i64>> {
    let d = fold.input.d_a;
    let delta = fold.delta_fold;
    let b = fold.b_fold;
    let mut out = vec![0i64; z.len() * delta];
    let (min, max) = representable_range(b, delta);
    if !b.is_power_of_two() || !z.iter().all(|c| (min..=max).contains(&i128::from(*c))) {
        out.par_chunks_mut(delta * d)
            .zip(z.par_chunks(d))
            .enumerate()
            .try_for_each(|(j, (out, column))| -> Result<()> {
                let first = fold.response_element(j, 0);
                debug_assert_eq!(first, j * delta, "the columns are consecutive");
                let mut digits = vec![0i64; delta];
                for (k, c) in column.iter().enumerate() {
                    j_inv_scalar(b, delta, *c, &mut digits)?;
                    for (v, x) in digits.iter().enumerate() {
                        out[(fold.response_element(j, v) - first) * d + k] = *x;
                    }
                }
                Ok(())
            })?;
        return Ok(out);
    }
    // The balanced digits of `j_inv_scalar` for a power of two b, a digit plane at a time: the
    // digit is the residue modulo b moved into [-b/2, b/2 - 1], and the running value is reduced
    // by it and divided by b, in i64 as the values are representable.
    let (mask, bits, high) = (b as i64 - 1, b.trailing_zeros(), (b as i64 - 1) / 2);
    out.par_chunks_mut(delta * d)
        .zip(z.par_chunks(d))
        .enumerate()
        .for_each(|(j, (out, column))| {
            let first = fold.response_element(j, 0);
            debug_assert_eq!(first, j * delta, "the columns are consecutive");
            let mut rest = column.to_vec();
            for v in 0..delta {
                let at = (fold.response_element(j, v) - first) * d;
                for (digit, x) in out[at..at + d].iter_mut().zip(rest.iter_mut()) {
                    let r = *x & mask;
                    let a = if r > high { r - mask - 1 } else { r };
                    *digit = a;
                    *x = (*x - a) >> bits;
                }
            }
            debug_assert!(rest.iter().all(|x| *x == 0), "representable coefficients");
        });
    Ok(out)
}

/// The public matrices of a fold: $\mathbf A$, $\mathbf B$, $\mathbf D$, as views of the setup.
fn matrices<'a>(ctx: &'a Ctx, fold: &FoldGeometry) -> Result<[View<'a>; 3]> {
    let g = &fold.input;
    let o = fold.outer();
    Ok([
        ctx.setup.view(ctx.ring(g.d_a)?, g.n_a, g.width)?,
        ctx.setup.view(ctx.ring(o.d_b)?, o.n_b, o.width)?,
        ctx.setup
            .view(ctx.ring(fold.d_d)?, fold.n_d, fold.d_width)?,
    ])
}

/// The maps of the chains of a compressed fold, by path and stage, or `None`.
fn chain_maps<'a>(ctx: &'a Ctx, fold: &FoldGeometry) -> Result<Option<ChainMaps<'a>>> {
    let Some(chains) = fold.chains() else {
        return Ok(None);
    };
    let map = |j: usize, p: usize| {
        let stage = &chains[p].stages[j];
        ctx.setup
            .view(ctx.ring(stage.degree)?, stage.rank, stage.width)
    };
    Ok(Some([[map(0, 0)?, map(1, 0)?], [map(0, 1)?, map(1, 1)?]]))
}

/// $I_{bin}$ (Remark 6.2): the witness addresses of the digits of both stages of both chains,
/// their padding included, at a compressed level, and nothing otherwise.
fn binary_spans(fold: &FoldGeometry) -> Vec<Range<usize>> {
    let Some(chains) = fold.chains() else {
        return Vec::new();
    };
    let mut out = Vec::with_capacity(4);
    for (path, chain) in Path::ALL.into_iter().zip(chains) {
        for (j, stage) in chain.stages.iter().enumerate() {
            let at = fold.chain_at(path, j, 0);
            out.push(at..at + stage.digits());
        }
    }
    out
}

/// $\zeta_{bin}$, drawn at a compressed level only (module documentation, step 4).
///
/// # Errors
/// A sampling error.
fn binariness(fs: &mut Fs, field: &Fqk<DEGREE>, fold: &FoldGeometry) -> Result<Option<E>> {
    match fold.chains() {
        Some(_) => Ok(Some(fs.field_challenge(b"akita/fold/zeta-bin", field)?)),
        None => Ok(None),
    }
}

/// The weights of the second term of the fused sum-check, $k(x) = \widetilde{eq}(r_{virt}, x)
/// (\gamma + \zeta_{bin} 1_{I_{bin}}(x))$, whose extension is $\gamma \widetilde{eq}(r_{virt},
/// \cdot) + \zeta_{bin} \widetilde{eq}_{I_{bin}}(r_{virt}, \cdot)$: the equality table scaled by
/// $\gamma$ and a sparse part on $I_{bin}$ (`crate::fused::Weights`), never written out.
fn range_weights(
    field: &Fqk<DEGREE>,
    fold: &FoldGeometry,
    r_virt: &[E],
    gamma: &E,
    zeta: Option<&E>,
) -> Weights {
    let sparse = match zeta {
        Some(zeta) => {
            let eq = mle::EqAt::new(field, r_virt);
            binary_spans(fold)
                .into_iter()
                .flatten()
                .map(|x| (x, field::mul(&eq.at(x), zeta)))
                .collect()
        }
        None => Vec::new(),
    };
    Weights::new(*gamma, r_virt.to_vec(), sparse)
}

/// The successor witness of `fold` from its segments (`crate::schedule::Layout`): $\hat{\mathbf
/// z}$, $\hat{\mathbf e}$, $\hat{\mathbf t}$, the quotient digits of every ring row and, at a
/// compressed level, the digits of both chains, each from the witness address of its first
/// element, and zeros up to $2^{\mu'}$ entries.
pub(crate) fn witness(
    fold: &FoldGeometry,
    z: &[i64],
    e: &[i64],
    t: &[i64],
    quotients: &[Vec<i64>],
    chains: Option<[&ChainWitness; 2]>,
) -> Vec<i64> {
    let lay = &fold.layout;
    debug_assert_eq!(z.len(), lay.e, "z-hat fills its segment");
    debug_assert_eq!(e.len(), lay.t - lay.e, "e-hat fills its segment");
    debug_assert_eq!(
        t.len(),
        fold.quotient_at(0, 0) - lay.t,
        "t-hat fills its segment"
    );
    debug_assert_eq!(quotients.len(), lay.rows.len(), "one quotient per ring row");
    let mut w = vec![0i64; 1 << lay.variables];
    let mut put = |at: usize, part: &[i64]| w[at..at + part.len()].copy_from_slice(part);
    put(fold.z_at(0, 0), z);
    put(fold.e_at(0, 0, 0), e);
    put(fold.t_at(0, 0, 0, 0), t);
    for (r, q) in quotients.iter().enumerate() {
        debug_assert_eq!(
            q.len(),
            fold.delta_quot * lay.rows[r].planes * lay.rows[r].degree,
            "a quotient fills its row"
        );
        put(fold.quotient_at(r, 0), q);
    }
    if let (Some(shapes), Some(chains)) = (fold.chains(), chains) {
        for ((path, shape), chain) in Path::ALL.into_iter().zip(shapes).zip(chains) {
            for (j, digits) in chain.digits.iter().enumerate() {
                debug_assert_eq!(digits.len(), shape.stages[j].digits(), "a stage's digits");
                put(fold.chain_at(path, j, 0), digits);
            }
        }
    }
    w
}

/// The length of the successor's message: its payload, or the terminal's inner state.
fn next_len(plan: &Plan, h: usize) -> usize {
    match plan.folds.get(h + 1) {
        Some(next) => next.outer().payload_len(),
        None => {
            let g = &plan.terminal.input;
            g.blocks * g.n_a * g.d_a
        }
    }
}

/// The coordinates of carrier coefficient 0 of partial 0 moved so that the scalar opening gives
/// `value` (for [`Cheat::Carrier`]).
///
/// # Errors
/// [`Error::Protocol`] if the weight of that coefficient is zero.
fn move_partials(
    field: &Fqk<DEGREE>,
    w: &packing::Weights,
    partials: &mut [Vec<u64>],
    value: &E,
) -> Result<()> {
    let d_car = w.tail.len();
    let now = packing::scalar_opening(field, w, partials);
    let weight = field.mul(&w.blocks[0], &w.tail[0]);
    let inverse = field
        .inv(&weight)
        .ok_or_else(|| Error::Protocol("a weight of zero".into()))?;
    let shift = field.mul(&field.sub(value, &now), &inverse);
    let zq = field.zq();
    for (t, c) in shift.0.iter().enumerate() {
        partials[0][t * d_car] = zq.add(partials[0][t * d_car], *c);
    }
    Ok(())
}

/// Fold `h` of the prover on the commitment `input` and the claim (module documentation): its
/// messages, the successor's commitment (or the terminal's state) and the next claim.
///
/// # Errors
/// [`Error::Protocol`] for a false claim or when no nonce gives a short enough response,
/// arithmetic and sampling errors.
pub(crate) fn prove(
    ctx: &Ctx,
    plan: &Plan,
    h: usize,
    fs: &mut Fs,
    input: &Committed,
    claim: &Claim,
    cheat: Cheat,
) -> Result<(FoldProof, Committed, Claim)> {
    let fold = &plan.folds[h];
    let g = &fold.input;
    let lay = &fold.layout;
    let field = &ctx.field;
    let zq = ctx.zq();
    let ring = ctx.ring(g.d_a)?;
    let strict = !cheat.at(h);

    // 0 and 1. The opening of the claim and the partial evaluations.
    let (tensor, opened, mut partials, target) = match g.method {
        OpeningMethod::Packing { .. } => {
            let weights = packing::Weights::new(field, g, &claim.point)?;
            let partials = packing::partials(field, g, &input.elements(g.d_a), &weights);
            let opens = packing::scalar_opening(field, &weights, &partials);
            if strict && opens != field.reduce(&claim.value) {
                return Err(Error::Protocol(
                    "the claimed value is not the polynomial's at the point".into(),
                ));
            }
            // One claim: the weight 1 and the target v_root = v (Eqs. (71) and (72)).
            (
                None,
                Opened::Packing(weights),
                partials,
                field.reduce(&claim.value),
            )
        }
        OpeningMethod::Trace => {
            let (tensor, reduced) =
                tensor::prove(field, fs, &input.vector, &claim.point, &claim.value, strict)?;
            let sub = ctx.subfield(g.d_a)?;
            let weights = trace::Weights::new(field, sub, g, &reduced.point)?;
            let partials = trace::partials(sub, &input.packed, &weights.positions)?
                .into_iter()
                .map(|p| p.0)
                .collect();
            let opened = Opened::Trace {
                weights,
                theta: reduced.theta,
            };
            (Some(tensor), opened, partials, reduced.value)
        }
    };
    match (cheat, &opened) {
        (Cheat::Partial(c), _) if c == h => partials[0][1] = zq.add(partials[0][1], 1),
        (Cheat::Carrier(c), Opened::Packing(w)) if c == h => {
            move_partials(field, w, &mut partials, &target)?;
        }
        (Cheat::Carrier(c) | Cheat::Subring(c), Opened::Trace { .. }) if c == h => {
            return Err(Error::Protocol(
                "a cheat of the subring at a fold of the evaluation trace".into(),
            ));
        }
        _ => {}
    }

    // 1. The partials bound by D and, at a compressed level, by its chain.
    let e_digits = partial_digits(zq, fold, &partials)?;
    let [a, b, d] = matrices(ctx, fold)?;
    let image = opening_image(ctx, ctx.ring(fold.d_d)?, &d, &e_digits)?;
    let opening_chain = match &fold.opening_chain {
        Some(c) => {
            let cheating = cheat == Cheat::Binary(h, Path::Opening);
            Some(compress::compress_with(ctx, c, &image, cheating)?)
        }
        None => None,
    };
    let opening = match &opening_chain {
        Some(c) => c.payload().to_vec(),
        None => image,
    };
    fs.absorb_residues(b"akita/fold/opening", zq.modulus(), &opening);

    // 2. The nonce, the fold challenges and the response.
    let off_subring = cheat == Cheat::Subring(h);
    let (nonce, challenges, z) = respond(ring, fold, fs, &input.sources, off_subring)?;
    let mut z_digits = response_digits(fold, &z)?;

    // 3. The successor witness and its commitment.
    let maps = chain_maps(ctx, fold)?;
    let chains = match (&input.chain, &opening_chain) {
        (Some(outer), Some(opening)) => Some([outer, opening]),
        _ => None,
    };
    let public = Public {
        fold,
        a,
        b,
        d,
        challenges: &challenges,
        point: opened.point(ctx, g.d_a)?,
        commitment: &input.payload,
        opening: &opening,
        target,
        chains: maps,
    };
    let private = Private {
        response: &z,
        partials: &partials,
        partial_digits: &e_digits,
        images: &input.images,
        image_digits: &input.digits,
        chains,
    };
    let mut quotients = relation::quotients(ctx, &public, &private)?;
    match cheat {
        Cheat::Quotient(c) if c == h => quotients[0][0] = zq.add(quotients[0][0], 1),
        Cheat::Digit(c) if c == h && fold.delta_fold > 1 => {
            // Digits 0 and 1 of coefficient 0 of column 0: + t b_z and - t keep the response.
            let t = fold.b_range as i64;
            z_digits[fold.z_at(0, 0)] += t * fold.b_fold as i64;
            z_digits[fold.z_at(0, 1)] -= t;
        }
        _ => {}
    }
    let q_digits = relation::quotient_digits(ctx, fold, &quotients)?;
    let w = witness(fold, &z_digits, &e_digits, &input.digits, &q_digits, chains);
    let vector: Vec<u64> = w.iter().map(|x| zq.from_i64(*x)).collect();
    let (successor, next) = match plan.folds.get(h + 1) {
        Some(next) => {
            let cheating = cheat == Cheat::Binary(h + 1, Path::Outer);
            let c = commit::commit_with(ctx, &next.input, vector, cheating)?;
            let payload = c.payload.clone();
            (c, payload)
        }
        None => {
            let c = commit::commit(ctx, &plan.terminal.input, vector)?;
            let state = c
                .images
                .iter()
                .flatten()
                .flat_map(|p| p.0.clone())
                .collect();
            (c, state)
        }
    };
    fs.absorb_residues(b"akita/fold/next", zq.modulus(), &next);

    // 4. Ring reduction, range check, binariness and the fused sum-check.
    let alpha = fs.field_challenge(b"akita/fold/alpha", field)?;
    let tau0 = fs.field_challenges(b"akita/fold/tau0", field, lay.variables)?;
    let tau1 = fs.field_challenges(b"akita/fold/tau1", field, lay.row_variables)?;
    let (range, r_virt, image) = range::prove(field, fs, fold.b_range, &w, &tau0, strict)?;
    let zeta = binariness(fs, field, fold)?;
    let gamma = fs.field_challenge(b"akita/fold/gamma", field)?;
    let (m, row_target) = public.weights(field, &alpha, &tau1)?;
    let sum = field.add(&row_target, &field.mul(&gamma, &image));
    let k = range_weights(field, fold, &r_virt, &gamma, zeta.as_ref());
    let tables = Fused::new(field, w, m, k)?;
    let shape = Shape::standard(lay.variables, 3);
    let (relation, fused) = sumcheck::prove_rounds(field, fs, &shape, &sum, tables, strict)?;
    let value = fused.evaluations[0];
    fs.absorb(b"akita/fold/value", field, &[value]);
    Ok((
        FoldProof {
            tensor,
            opening,
            nonce,
            next,
            range,
            relation,
            value,
        },
        successor,
        Claim {
            point: fused.reduction.point,
            value,
        },
    ))
}

/// Whether every residue is below $q$.
pub(crate) fn canonical(q: u64, xs: &[u64]) -> bool {
    xs.iter().all(|x| *x < q)
}

/// Fold `h` of the verifier on the payload `commitment` of the commitment it opens and the claim
/// (module documentation): the next claim, on the vector that `proof.next` binds.
///
/// # Errors
/// [`VerifyError::Malformed`] for messages of the wrong shape or not canonical,
/// [`VerifyError::Check`] for a failed check, and the errors of the sub-protocols.
pub(crate) fn verify(
    ctx: &Ctx,
    plan: &Plan,
    h: usize,
    fs: &mut Fs,
    commitment: &[u64],
    claim: &Claim,
    proof: &FoldProof,
) -> core::result::Result<Claim, VerifyError> {
    replay(ctx, plan, h, fs, commitment, claim, proof).map_err(|e| e.at(&format!("fold {h}")))
}

/// [`verify`] without the fold's index on its errors.
fn replay(
    ctx: &Ctx,
    plan: &Plan,
    h: usize,
    fs: &mut Fs,
    commitment: &[u64],
    claim: &Claim,
    proof: &FoldProof,
) -> core::result::Result<Claim, VerifyError> {
    let fold = &plan.folds[h];
    let g = &fold.input;
    let o = fold.outer();
    let lay = &fold.layout;
    let field = &ctx.field;
    let q = ctx.zq().modulus();
    let malformed = |m: &str| Err(VerifyError::Malformed(m.into()));
    if claim.point.len() != g.variables {
        return malformed("a claim at a point of the wrong length");
    }
    if commitment.len() != o.payload_len() || !canonical(q, commitment) {
        return malformed("a commitment payload of the wrong shape");
    }

    // 0. The opening of the claim: directly under packing, by the tensor reduction under the
    // trace. With one claim the scalar row's target is v under packing and T under the trace.
    let (opened, target) = match (g.method, &proof.tensor) {
        (OpeningMethod::Packing { .. }, None) => {
            let weights = packing::Weights::new(field, g, &claim.point)?;
            (Opened::Packing(weights), field.reduce(&claim.value))
        }
        (OpeningMethod::Trace, Some(tensor)) => {
            let reduced = tensor::verify(field, fs, &claim.point, &claim.value, tensor)?;
            let weights = trace::Weights::new(field, ctx.subfield(g.d_a)?, g, &reduced.point)?;
            let opened = Opened::Trace {
                weights,
                theta: reduced.theta,
            };
            (opened, reduced.value)
        }
        (OpeningMethod::Packing { .. }, Some(_)) => {
            return malformed("a tensor reduction at a fold that packs by coefficients");
        }
        (OpeningMethod::Trace, None) => {
            return malformed("a fold of the evaluation trace without its tensor reduction");
        }
    };

    // 1. The opening payload.
    if proof.opening.len() != fold.opening_payload_len() || !canonical(q, &proof.opening) {
        return malformed("an opening payload of the wrong shape");
    }
    fs.absorb_residues(b"akita/fold/opening", q, &proof.opening);

    // 2. The nonce and the fold challenges.
    if proof.nonce >= fold.nonces {
        return malformed("a nonce outside the schedule's set");
    }
    fs.absorb_bytes(b"akita/fold/nonce", &proof.nonce.to_le_bytes());
    let challenges = fs.fold_challenges(b"akita/fold/challenges", &fold.family, None, g.blocks)?;

    // 3. The successor.
    if proof.next.len() != next_len(plan, h) || !canonical(q, &proof.next) {
        return malformed("a successor message of the wrong shape");
    }
    fs.absorb_residues(b"akita/fold/next", q, &proof.next);

    // 4. Ring reduction, range check, binariness and the fused sum-check.
    let alpha = fs.field_challenge(b"akita/fold/alpha", field)?;
    let tau0 = fs.field_challenges(b"akita/fold/tau0", field, lay.variables)?;
    let tau1 = fs.field_challenges(b"akita/fold/tau1", field, lay.row_variables)?;
    let (r_virt, image) = range::verify(field, fs, fold.b_range, &tau0, &proof.range)?;
    let zeta = binariness(fs, field, fold)?;
    let gamma = fs.field_challenge(b"akita/fold/gamma", field)?;
    let [a, b, d] = matrices(ctx, fold)?;
    let maps = chain_maps(ctx, fold)?;
    let public = Public {
        fold,
        a,
        b,
        d,
        challenges: &challenges,
        point: opened.point(ctx, g.d_a)?,
        commitment,
        opening: &proof.opening,
        target,
        chains: maps,
    };
    let batched = public.batched(field, &alpha, &tau1)?;
    let sum = field.add(&batched.target, &field.mul(&gamma, &image));
    let shape = Shape::standard(lay.variables, 3);
    let reduction = sumcheck::verify(field, fs, &shape, &sum, &proof.relation)?;
    if !field::is_canonical(field, &proof.value) {
        return malformed("a witness value that is not canonical");
    }
    let r2 = reduction.point;
    // m(r_2) from the factors of the row (`crate::structured`), not from its table.
    let m_at = public.evaluate(field, &batched, &r2);
    // k(r_2) = gamma eq(r_virt, r_2) + zeta sum over I_bin of eq(r_virt, x) eq(r_2, x), the sum
    // over each interval of I_bin from its ends.
    let mut k_at = field.mul(&gamma, &mle::eq_eval(field, &r_virt, &r2));
    if let Some(zeta) = &zeta {
        let restricted = binary_spans(fold)
            .into_iter()
            .fold(field.zero(), |acc, span| {
                field.add(&acc, &mle::paired_interval(field, &r_virt, &r2, span))
            });
        k_at = field.add(&k_at, &field.mul(zeta, &restricted));
    }
    let w = proof.value;
    let range_part = field.mul(&k_at, &field.mul(&w, &field.add(&w, &field.one())));
    if field.add(&field.mul(&w, &m_at), &range_part) != reduction.value {
        return Err(VerifyError::Check(
            "the fused sum-check does not end on the relation and the range claim".into(),
        ));
    }
    fs.absorb(b"akita/fold/value", field, &[proof.value]);
    Ok(Claim {
        point: r2,
        value: proof.value,
    })
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::challenges::draw_coordinates;
    use crate::schedule::{Row, Schedule};
    use crate::testing::{SEED, digits, four_levels, points, residues, three_levels, two_levels};

    /// An honest fold `h` of a schedule, built step by step without the transcript (random point,
    /// theta and challenges).
    pub(crate) struct Honest {
        pub(crate) ctx: Ctx,
        plan: Plan,
        h: usize,
        challenges: Vec<Vec<i64>>,
        opened: Opened,
        target: E,
        input: Committed,
        partials: Vec<Vec<u64>>,
        e_digits: Vec<i64>,
        /// The opening payload.
        opening: Vec<u64>,
        opening_chain: Option<ChainWitness>,
        z: Vec<i64>,
        z_digits: Vec<i64>,
    }

    impl Honest {
        pub(crate) fn new(schedule: &Schedule, h: usize) -> Self {
            let plan = schedule.plan().unwrap();
            let ctx = Ctx::new(&plan, &SEED).unwrap();
            let fold = &plan.folds[h];
            let g = &fold.input;
            let field = &ctx.field;
            let zq = ctx.zq();
            let ring = ctx.ring(g.d_a).unwrap();
            let n = 1 << g.variables;
            let vector: Vec<u64> = match h {
                0 => residues(1, n),
                _ => digits(2, plan.folds[h - 1].b_range, n)
                    .iter()
                    .map(|x| zq.from_i64(*x))
                    .collect(),
            };
            let input = commit::commit(&ctx, g, vector).unwrap();
            let (opened, partials, target) = match g.method {
                OpeningMethod::Packing { .. } => {
                    let w = packing::Weights::new(field, g, &points(3, g.variables)).unwrap();
                    let partials = packing::partials(field, g, &input.elements(g.d_a), &w);
                    let target = packing::scalar_opening(field, &w, &partials);
                    (Opened::Packing(w), partials, target)
                }
                OpeningMethod::Trace => {
                    let sub = ctx.subfield(g.d_a).unwrap();
                    let weights =
                        trace::Weights::new(field, sub, g, &points(3, g.variables - 2)).unwrap();
                    let theta = points(4, 1)[0];
                    let partials = trace::partials(sub, &input.packed, &weights.positions).unwrap();
                    let row =
                        partials
                            .iter()
                            .zip(&weights.blocks)
                            .fold(field.zero(), |acc, (e, chi)| {
                                field.add(&acc, &field.mul(chi, &weights.trace_of(field, e)))
                            });
                    let partials = partials.into_iter().map(|p| p.0).collect();
                    (
                        Opened::Trace { weights, theta },
                        partials,
                        field.mul(&theta, &row),
                    )
                }
            };
            let e_digits = partial_digits(zq, fold, &partials).unwrap();
            let [_, _, d] = matrices(&ctx, fold).unwrap();
            let image = opening_image(&ctx, ctx.ring(fold.d_d).unwrap(), &d, &e_digits).unwrap();
            let opening_chain = fold
                .opening_chain
                .as_ref()
                .map(|c| compress::compress(&ctx, c, &image).unwrap());
            let opening = opening_chain
                .as_ref()
                .map_or(image, |c| c.payload().to_vec());
            let challenges = draw_coordinates(&[5; 32], &fold.family, None, g.blocks).unwrap();
            let ambient = fold.ambient(&challenges);
            let z = with_sources!(&input.sources, s => response(ring, &ambient, s)).unwrap();
            let z_digits = response_digits(fold, &z).unwrap();
            Self {
                ctx,
                plan,
                h,
                challenges,
                opened,
                target,
                input,
                partials,
                e_digits,
                opening,
                opening_chain,
                z,
                z_digits,
            }
        }

        pub(crate) fn fold(&self) -> &FoldGeometry {
            &self.plan.folds[self.h]
        }

        /// The digits of the partials and the opening payload again, after the partials changed.
        fn rebind(&mut self) {
            let fold = &self.plan.folds[self.h];
            self.e_digits = partial_digits(self.ctx.zq(), fold, &self.partials).unwrap();
            let ring_d = self.ctx.ring(fold.d_d).unwrap();
            let [_, _, d] = matrices(&self.ctx, fold).unwrap();
            let image = opening_image(&self.ctx, ring_d, &d, &self.e_digits).unwrap();
            self.opening_chain = fold
                .opening_chain
                .as_ref()
                .map(|c| compress::compress(&self.ctx, c, &image).unwrap());
            self.opening = self
                .opening_chain
                .as_ref()
                .map_or(image, |c| c.payload().to_vec());
        }

        /// The rows of the relation that do not hold on the witness, at one $\alpha$.
        fn broken(&self) -> Vec<usize> {
            let w = self.witness();
            self.rows_held(&self.public(), &w, &points(6, 1)[0])
                .iter()
                .enumerate()
                .filter(|(_, held)| !**held)
                .map(|(r, _)| r)
                .collect()
        }

        pub(crate) fn public(&self) -> Public<'_> {
            let [a, b, d] = matrices(&self.ctx, self.fold()).unwrap();
            Public {
                fold: self.fold(),
                a,
                b,
                d,
                challenges: &self.challenges,
                point: self.opened.point(&self.ctx, self.fold().input.d_a).unwrap(),
                commitment: &self.input.payload,
                opening: &self.opening,
                target: self.target,
                chains: chain_maps(&self.ctx, self.fold()).unwrap(),
            }
        }

        fn chains(&self) -> Option<[&ChainWitness; 2]> {
            match (&self.input.chain, &self.opening_chain) {
                (Some(outer), Some(opening)) => Some([outer, opening]),
                _ => None,
            }
        }

        fn private(&self) -> Private<'_> {
            Private {
                response: &self.z,
                partials: &self.partials,
                partial_digits: &self.e_digits,
                images: &self.input.images,
                image_digits: &self.input.digits,
                chains: self.chains(),
            }
        }

        /// The successor witness, with the quotients of the honest rows.
        fn witness(&self) -> Vec<i64> {
            let quotients =
                relation::quotients(&self.ctx, &self.public(), &self.private()).unwrap();
            let q_digits = relation::quotient_digits(&self.ctx, self.fold(), &quotients).unwrap();
            witness(
                self.fold(),
                &self.z_digits,
                &self.e_digits,
                &self.input.digits,
                &q_digits,
                self.chains(),
            )
        }

        /// Which relation rows hold on the witness `w`: row $r$ by its own weights, with $\tau_1$
        /// the bits of $r$, so that $\widetilde{eq}(\tau_1, \cdot)$ is the unit vector of $r$.
        fn rows_held(&self, public: &Public<'_>, w: &[i64], alpha: &E) -> Vec<bool> {
            let field = &self.ctx.field;
            let fold = public.fold;
            let table: Vec<E> = w.iter().map(|x| field::from_i64(field, *x)).collect();
            (0..fold.layout.relation_rows)
                .map(|r| {
                    let tau1: Vec<E> = (0..fold.layout.row_variables)
                        .map(|j| field.from_base(((r >> j) & 1) as u64))
                        .collect();
                    let (m, v) = public.weights(field, alpha, &tau1).unwrap();
                    mle::inner(field, &table, &m) == v
                })
                .collect()
        }
    }

    /// The folds of the tests: both packing folds of the test schedules, at $h_{car} = 2$ and 1,
    /// with and without compression, and the fold of the evaluation trace at level 2, with and
    /// without compression.
    fn honest_folds() -> Vec<(Schedule, usize)> {
        vec![
            (two_levels(), 0),
            (three_levels(false), 0),
            (three_levels(false), 1),
            (three_levels(true), 1),
            (four_levels([false, false]), 2),
            (four_levels([true, true]), 2),
        ]
    }

    /// The witness of an honest fold: every row of the relation holds on it, and one entry changed
    /// breaks exactly the rows that read it, at folds of both methods, with and without
    /// compression. Under packing a partial digit of any coordinate plane and a quotient digit of
    /// any plane of the carrier row are read where Eqs. (94), (113) and App. C.2 read them.
    #[test]
    fn every_row_holds_and_reads_exactly_its_entries() {
        for (schedule, h) in honest_folds() {
            let honest = Honest::new(&schedule, h);
            let fold = honest.fold();
            let (g, o, lay) = (&fold.input, fold.outer(), &fold.layout);
            let public = honest.public();
            let w = honest.witness();
            assert_eq!(w.len(), 1 << lay.variables);
            let alpha = points(6, 1)[0];
            let what = format!("schedule of {} folds, fold {h}", honest.plan.folds.len());
            assert!(
                honest.rows_held(&public, &w, &alpha).iter().all(|x| *x),
                "{what}"
            );

            let inner: Vec<usize> = (0..g.n_a).map(|a| fold.row_index(Row::Inner(a))).collect();
            let outer = |s: usize| -> Vec<usize> {
                (0..o.n_b)
                    .map(|r| fold.row_index(Row::Outer(s, r)))
                    .collect()
            };
            let openings: Vec<usize> = (0..fold.n_d)
                .map(|r| fold.row_index(Row::Opening(r)))
                .collect();
            let scalar = lay.relation_rows - 1;
            let expect = |at: usize, broken: &[usize], name: &str| {
                let mut changed = w.clone();
                changed[at] += 1;
                let held = honest.rows_held(&public, &changed, &alpha);
                for (r, h) in held.iter().enumerate() {
                    assert_eq!(*h, !broken.contains(&r), "{what}: {name}, row {r}");
                }
            };
            let mut fold_and_inner = vec![fold.row_index(Row::Fold)];
            fold_and_inner.extend(&inner);
            expect(fold.z_at(0, 0), &fold_and_inner, "the first response digit");
            expect(lay.e - 1, &fold_and_inner, "the last response digit");
            let mut partial_rows = vec![fold.row_index(Row::Fold), scalar];
            partial_rows.extend(&openings);
            expect(
                fold.e_at(1, 0, 0) + 3,
                &partial_rows,
                "a digit of partial 1",
            );
            expect(lay.t - 1, &partial_rows, "the last partial digit");
            if let Some(d_car) = g.subring() {
                // Coordinate (t, j) = (3, 5) of partial 2: native block (3 d_car + 5) / d_D.
                let nu = 3 * d_car + 5;
                let at = fold.e_at(2, nu / fold.d_d, 1) + nu % fold.d_d;
                expect(at, &partial_rows, "a digit of the last coordinate plane");
            }
            // Block i, row a of the images: the inner row a and the outer rows of i's slice.
            for (i, a) in [(0usize, 0usize), (g.blocks - 1, g.n_a - 1)] {
                let mut broken = vec![inner[a]];
                broken.extend(outer(o.slice(i)));
                expect(
                    fold.t_at(i, a, 0, 0) + 5,
                    &broken,
                    &format!("an image digit of block {i}, row {a}"),
                );
            }
            for (r, row) in lay.rows.iter().enumerate() {
                expect(
                    fold.quotient_at(r, 1) + 1,
                    &[r],
                    &format!("a quotient digit of row {r}"),
                );
                // The last plane of the last digit: one plane but at the carrier row.
                let last = fold.quotient_at(r, fold.delta_quot - 1) + (row.planes - 1) * row.degree;
                expect(
                    last + row.degree - 1,
                    &[r],
                    &format!("the last quotient digit of row {r}"),
                );
            }
            if let Some(chains) = fold.chains() {
                // A first digit: the row whose target it recomposes and the first map.
                let first = &chains[0].stages[0];
                let k1 = |path: Path| fold.row_index(Row::Chain(path, 0, 0));
                let k2 = |path: Path| fold.row_index(Row::Chain(path, 1, 0));
                expect(
                    fold.chain_at(Path::Outer, 0, first.digit(0, 0)),
                    &[outer(0)[0], k1(Path::Outer)],
                    "the first digit of the outer chain",
                );
                expect(
                    fold.chain_at(Path::Outer, 0, first.digit(first.input - 1, 31)),
                    &[*outer(o.slices - 1).last().unwrap(), k1(Path::Outer)],
                    "the last digit of the outer image's last coefficient",
                );
                let first = &chains[1].stages[0];
                expect(
                    fold.chain_at(
                        Path::Opening,
                        0,
                        first.digit((fold.n_d - 1) * fold.d_d + 2, 3),
                    ),
                    &[openings[fold.n_d - 1], k1(Path::Opening)],
                    "a first digit of the opening chain's last row",
                );
                // A second digit: the recomposition in the first map's row and the second map.
                for (path, chain) in Path::ALL.into_iter().zip(chains) {
                    let second = &chain.stages[1];
                    expect(
                        fold.chain_at(path, 1, second.digit(5, 7)),
                        &[k1(path), k2(path)],
                        &format!("a second digit of the {path:?} chain"),
                    );
                }
            }
            if lay.len < w.len() {
                expect(lay.len, &[], "a padding entry");
            }
        }
    }

    /// A chain whose first digits are not binary but recompose its image, with its second stage
    /// following them (`compress::compress_with`): every row of the relation holds and every
    /// entry lies in the range, so only the binariness term of the fused sum-check sees it, as
    /// $\sum_{x \in I_{bin}} \widetilde{eq}(r, x) w(x)(w(x) + 1) \ne 0$.
    #[test]
    fn only_the_binariness_term_sees_digits_that_are_not_binary() {
        for (schedule, h, path) in [
            (two_levels(), 0, Path::Outer),
            (two_levels(), 0, Path::Opening),
            (four_levels([true, true]), 2, Path::Outer),
            (four_levels([true, true]), 2, Path::Opening),
        ] {
            let mut honest = Honest::new(&schedule, h);
            let fold = honest.plan.folds[h].clone();
            let field = honest.ctx.field.clone();
            let r = points(9, fold.layout.variables);
            let binary = |w: &[i64]| {
                let eq = mle::eq_table(&field, &r);
                binary_spans(&fold)
                    .into_iter()
                    .flatten()
                    .fold(field.zero(), |acc, x| {
                        let s = field::from_i64(&field, w[x] * (w[x] + 1));
                        field.add(&acc, &field.mul(&eq[x], &s))
                    })
            };
            assert!(field.is_zero(&binary(&honest.witness())));
            match path {
                Path::Outer => {
                    let chain = fold.outer().chain.as_ref().unwrap();
                    let digits = &honest.input.chain.as_ref().unwrap().digits[0];
                    let image = recompose(digits, chain.source());
                    let cheat = compress::compress_with(&honest.ctx, chain, &image, true).unwrap();
                    honest.input.payload = cheat.payload().to_vec();
                    honest.input.chain = Some(cheat);
                }
                Path::Opening => {
                    let chain = fold.opening_chain.as_ref().unwrap();
                    let digits = &honest.opening_chain.as_ref().unwrap().digits[0];
                    let image = recompose(digits, chain.source());
                    let cheat = compress::compress_with(&honest.ctx, chain, &image, true).unwrap();
                    honest.opening = cheat.payload().to_vec();
                    honest.opening_chain = Some(cheat);
                }
            }
            let w = honest.witness();
            let alpha = points(6, 1)[0];
            assert!(
                honest
                    .rows_held(&honest.public(), &w, &alpha)
                    .iter()
                    .all(|x| *x),
                "{path:?}"
            );
            let half = (fold.b_range / 2) as i64;
            assert!(w.iter().all(|x| (-half..half).contains(x)), "{path:?}");
            assert!(w.contains(&-2), "{path:?}");
            assert!(!field.is_zero(&binary(&w)), "{path:?}");
        }
    }

    /// The residues that the first `len` coefficients' digits of a chain recompose to.
    fn recompose(digits: &[i64], len: usize) -> Vec<u64> {
        (0..len)
            .map(|v| {
                let x: i128 = (0..compress::BITS)
                    .map(|u| i128::from(digits[v + len * u]) << u)
                    .sum();
                x.rem_euclid(i128::from(crate::field::P32)) as u64
            })
            .collect()
    }

    /// The weights read the payloads' rows by index, so they refuse payloads, challenges and
    /// weights of other lengths: a longer payload would add to the targets of other rows and a
    /// shorter one would leave targets at zero. At a packing fold they also refuse challenges of
    /// the whole ring $\mathcal R_{q,d_A}$, which lie outside the subring, and the weights of a
    /// point of the evaluation trace.
    #[test]
    fn the_weights_refuse_inputs_of_other_lengths() {
        let honest = Honest::new(&two_levels(), 0);
        let field = &honest.ctx.field;
        let alpha = points(6, 1)[0];
        let tau1 = points(7, honest.fold().layout.row_variables);
        assert!(honest.public().weights(field, &alpha, &tau1).is_ok());
        let mut long = honest.input.payload.clone();
        long.push(1);
        let short = &honest.input.payload[..honest.input.payload.len() - 1];
        let mut opening_long = honest.opening.clone();
        opening_long.push(1);
        let opening_short = &honest.opening[..honest.opening.len() - 1];
        let fewer = &honest.challenges[1..];
        let ambient = honest.fold().ambient(&honest.challenges);
        let refused = |public: Public<'_>| {
            matches!(public.weights(field, &alpha, &tau1), Err(Error::Shape(_)))
        };
        assert!(refused(Public {
            commitment: &long,
            ..honest.public()
        }));
        assert!(refused(Public {
            commitment: short,
            ..honest.public()
        }));
        assert!(refused(Public {
            opening: &opening_long,
            ..honest.public()
        }));
        assert!(refused(Public {
            opening: opening_short,
            ..honest.public()
        }));
        assert!(refused(Public {
            challenges: fewer,
            ..honest.public()
        }));
        assert!(refused(Public {
            challenges: &ambient,
            ..honest.public()
        }));
        assert!(matches!(
            honest.public().weights(field, &alpha, &tau1[1..]),
            Err(Error::Shape(_))
        ));
        // A point of the trace at a packing fold, and of packing at a fold of the trace.
        let trace = Honest::new(&four_levels([false, false]), 2);
        let foreign = Public {
            point: trace.public().point,
            ..honest.public()
        };
        assert!(matches!(
            foreign.weights(field, &alpha, &tau1),
            Err(Error::Shape(_))
        ));
        assert!(matches!(
            relation::quotients(&honest.ctx, &foreign, &honest.private()),
            Err(Error::Shape(_))
        ));
        let foreign = Public {
            point: honest.public().point,
            ..trace.public()
        };
        let tau1 = points(7, trace.fold().layout.row_variables);
        assert!(matches!(
            foreign.weights(field, &alpha, &tau1),
            Err(Error::Shape(_))
        ));
    }

    /// The rows that each deviation of a packing fold breaks, on the witness of the fold alone, at
    /// $h_{car} = 2$ with compression and at $h_{car} = 1$ without. A false value with the true
    /// partials breaks the scalar row only (Eq. (94)). Partials moved so that their scalar
    /// opening gives the false value break the carrier row only, as the opening rows bind the
    /// moved partials (Eq. (63)). One coordinate of a partial changed breaks the carrier row and
    /// the scalar row. A response folded at block 0 by $X \iota(c_0)$, outside $\iota(S)$, breaks
    /// the carrier row and the inner rows (Eqs. (63) and (64)).
    #[test]
    fn each_deviation_of_a_packing_fold_breaks_its_rows() {
        for (schedule, h) in [(two_levels(), 0), (three_levels(false), 1)] {
            let base = Honest::new(&schedule, h);
            let fold = base.fold().clone();
            let field = base.ctx.field.clone();
            let carrier = fold.row_index(Row::Fold);
            let scalar = fold.layout.relation_rows - 1;
            assert!(base.broken().is_empty(), "fold {h}");
            let false_value = field.add(&base.target, &field.one());

            let mut value = Honest::new(&schedule, h);
            value.target = false_value;
            assert_eq!(value.broken(), vec![scalar], "fold {h}: a false value");

            let mut moved = Honest::new(&schedule, h);
            moved.target = false_value;
            let Opened::Packing(w) = &moved.opened else {
                panic!("a packing fold")
            };
            move_partials(&field, w, &mut moved.partials, &moved.target).unwrap();
            moved.rebind();
            assert_eq!(moved.broken(), vec![carrier], "fold {h}: moved partials");

            let mut changed = Honest::new(&schedule, h);
            changed.partials[3][7] = changed.ctx.zq().add(changed.partials[3][7], 1);
            changed.rebind();
            assert_eq!(
                changed.broken(),
                vec![carrier, scalar],
                "fold {h}: a changed coordinate"
            );

            let mut off = Honest::new(&schedule, h);
            let mut ambient = fold.ambient(&off.challenges);
            ambient[0] = shift(&ambient[0]);
            let ring = off.ctx.ring(fold.input.d_a).unwrap();
            off.z = with_sources!(&off.input.sources, s => response(ring, &ambient, s)).unwrap();
            off.z_digits = response_digits(&fold, &off.z).unwrap();
            let mut want = vec![carrier];
            want.extend((0..fold.input.n_a).map(|a| fold.row_index(Row::Inner(a))));
            assert_eq!(off.broken(), want, "fold {h}: a challenge off the subring");
        }
    }

    /// The fold challenges of a packing fold are members of the subring's family, at degree
    /// $d_{car}$, and act on the source blocks as $\iota(c_i)$, whose coefficients sit at the
    /// multiples of the stride $k h_{car}$ (Step 2.3), at $h_{car} = 2$ and 1. The prover and the
    /// verifier draw the same ones.
    #[test]
    fn the_challenges_of_a_packing_fold_lie_in_the_subring() {
        for (schedule, h) in [(two_levels(), 0), (three_levels(false), 1)] {
            let plan = schedule.plan().unwrap();
            let fold = &plan.folds[h];
            let g = &fold.input;
            let d_car = g.subring().unwrap();
            assert_eq!(fold.family.degree(), d_car);
            let mut prover = Fs::new(&[3; 32]);
            let mut verifier = prover.clone();
            let c = prover
                .fold_challenges(b"akita/fold/challenges", &fold.family, None, g.blocks)
                .unwrap();
            let again = verifier
                .fold_challenges(b"akita/fold/challenges", &fold.family, None, g.blocks)
                .unwrap();
            assert_eq!(c, again);
            assert_eq!(c.len(), g.blocks);
            let stride = g.d_a / d_car;
            for (c, ambient) in c.iter().zip(fold.ambient(&c)) {
                assert!(fold.family.contains(c), "fold {h}");
                assert_eq!(ambient.len(), g.d_a);
                for (k, x) in ambient.iter().enumerate() {
                    let want = if k % stride == 0 { c[k / stride] } else { 0 };
                    assert_eq!(*x, want, "fold {h}, coefficient {k}");
                }
            }
        }
    }

    /// The fold of the evaluation trace at level 2, alone: an honest fold verifies, and a false
    /// claim with column partials moved to pass their check is rejected by the scalar row through
    /// the fused sum-check. So is a false claim at a packing fold, where the scalar row alone
    /// sees it, and one whose partials are moved to open it, where the carrier row alone sees it.
    #[test]
    fn a_single_fold_rejects_a_false_claim_by_either_method() {
        for (schedule, h, cheat) in [
            (four_levels([false, false]), 2, Cheat::Value(2)),
            (three_levels(false), 1, Cheat::Value(1)),
            (three_levels(false), 1, Cheat::Carrier(1)),
        ] {
            let plan = schedule.plan().unwrap();
            let ctx = Ctx::new(&plan, &SEED).unwrap();
            let field = &ctx.field;
            let g = &plan.folds[h].input;
            let w: Vec<u64> = digits(8, plan.folds[h - 1].b_range, 1 << g.variables)
                .iter()
                .map(|x| ctx.zq().from_i64(*x))
                .collect();
            let table: Vec<E> = w.iter().map(|x| field.from_base(*x)).collect();
            let input = commit::commit(&ctx, g, w).unwrap();
            let point = points(9, g.variables);
            let value = mle::evaluate(field, &table, &point);
            let claim = Claim { point, value };
            let run = |claim: &Claim, cheat: Cheat| {
                let mut fs = Fs::new(&[4; 32]);
                let (proof, _, _) =
                    prove(&ctx, &plan, h, &mut fs.clone(), &input, claim, cheat).unwrap();
                verify(&ctx, &plan, h, &mut fs, &input.payload, claim, &proof)
            };
            run(&claim, Cheat::None).unwrap();
            let false_claim = Claim {
                value: field.add(&claim.value, &field.one()),
                ..claim.clone()
            };
            assert!(
                prove(
                    &ctx,
                    &plan,
                    h,
                    &mut Fs::new(&[4; 32]),
                    &input,
                    &false_claim,
                    Cheat::None
                )
                .is_err(),
                "the honest prover refuses at fold {h}"
            );
            let verdict = run(&false_claim, cheat);
            assert!(
                matches!(&verdict, Err(VerifyError::Check(m)) if m.contains(&format!("fold {h}: the fused sum-check"))),
                "{cheat:?}: {verdict:?}"
            );
        }
    }

    /// The digits of a response by planes are those of `j_inv_scalar`, at the ends of the
    /// representable window and inside it, for every base and digit count of the presets.
    #[test]
    fn the_response_digits_are_the_balanced_digits() {
        let schedule = Schedule::preset(16, crate::Security::bits100()).unwrap();
        let plan = schedule.plan().unwrap();
        for fold in &plan.folds {
            let (min, max) = representable_range(fold.b_fold, fold.delta_fold);
            let d = fold.input.d_a;
            let mut z: Vec<i64> = (0..2 * d as i64)
                .map(|x| (x * 7919) % (max as i64 + 1))
                .collect();
            z[0] = min as i64;
            z[1] = max as i64;
            z[2] = -(z[5]);
            let got = response_digits(fold, &z).unwrap();
            let mut digits = vec![0i64; fold.delta_fold];
            for (k, c) in z.iter().enumerate() {
                j_inv_scalar(fold.b_fold, fold.delta_fold, *c, &mut digits).unwrap();
                let (j, k) = (k / d, k % d);
                for (v, x) in digits.iter().enumerate() {
                    assert_eq!(
                        got[fold.z_at(j, v) + k],
                        *x,
                        "coefficient {k} of column {j}"
                    );
                }
            }
        }
    }

    /// The response in `i32` is the sum in `i64` of kafes-math's sparse products, for every choice
    /// of vector instructions, with coefficients of 1, 2 and others.
    #[test]
    fn the_response_in_i32_is_the_sum_of_the_sparse_products() {
        for (d, blocks) in [(64usize, 3usize), (128, 5), (512, 2)] {
            let ring = Ring::new(crate::field::P32, d).unwrap();
            let family = crate::challenges::Family::new(d, 9, 5).unwrap();
            let mut c = draw_coordinates(&[d as u8; 32], &family, None, blocks).unwrap();
            c[0][3] = 7;
            c[blocks - 1][d - 1] = -5;
            let sources: Vec<Vec<i64>> = (0..blocks).map(|i| digits(i as u8, 64, 6 * d)).collect();
            let mut want = vec![0i64; 6 * d];
            for (ci, s) in c.iter().zip(&sources) {
                let sparse = ring.sparse(ci).unwrap();
                for (j, out) in want.chunks_mut(d).enumerate() {
                    ring.add_sparse_product_signed(out, &sparse, &s[j * d..(j + 1) * d])
                        .unwrap();
                }
            }
            for kernels in kafes_simd::vectorize_choices() {
                assert_eq!(response_i32(kernels, d, &c, &sources), want, "d = {d}");
            }
            assert_eq!(response(&ring, &c, &sources).unwrap(), want);
        }
    }

    /// The response refuses sources whose sums could leave `i64`.
    #[test]
    fn the_response_refuses_sums_beyond_i64() {
        let ring = Ring::new(crate::field::P32, 64).unwrap();
        let c = draw_coordinates(&[1; 32], &crate::challenges::D64, None, 2).unwrap();
        // |c|_1 = 51, so two blocks of sources of 2^57 give sums up to 102 * 2^57 > 2^63.
        let big = vec![vec![1i64 << 57; 64]; 2];
        assert!(matches!(
            response(&ring, &c, &big),
            Err(Error::Parameter(_))
        ));
        let fine = vec![vec![1i64 << 50; 64]; 2];
        assert!(response(&ring, &c, &fine).is_ok());
        assert!(matches!(
            response(&ring, &c[..1], &fine),
            Err(Error::Shape(_))
        ));
    }
}
