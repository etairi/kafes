//! One nonterminal fold (paper, Section 5 and Fig. 4) for one claim, with the evaluation-trace
//! opening, the quotient lift and payloads sent without compression.
//!
//! **Messages and challenges**, in transcript order:
//! 0. The tensor reduction of the claim $\tilde f(\mathbf r) = v$ (`crate::tensor`), which leaves
//!    $\rho$, $\theta$ and the value $T$.
//! 1. The partial evaluations $e_i = \sum_x a_x F_{iM + x}$ (Eq. (66)) are decomposed in base
//!    $b_1$, $\hat{\mathbf e}$, and the prover sends $\mathbf v = \mathbf D \hat{\mathbf e}$
//!    (Eq. (70) with $L_H = 0$).
//! 2. The prover sends a nonce $n < N_{try}$, and the fold challenges $c_i \in C_{d_A}$, one per
//!    block, are drawn from one seed under that nonce (`crate::challenges`). The prover keeps the
//!    first nonce whose response $\mathbf z = \sum_i c_i \mathbf s_i$ (Eq. (73)) has $\delta_f$
//!    balanced digits in base $b_z$, $\hat{\mathbf z}$ (Eq. (74)).
//! 3. The successor witness $w = \hat{\mathbf z} \Vert \hat{\mathbf e} \Vert \hat{\mathbf t}
//!    \Vert \hat{\mathbf Q}$ (`crate::schedule::Layout`), with the quotients of
//!    `crate::relation`, is committed under the next level's shape and its payload sent, or, at
//!    the last fold, the prover sends the terminal's inner state $\mathbf t_i = \mathbf
//!    A_{term} \mathbf s_i$ of its blocks (Section 8.2).
//! 4. The verifier draws $\alpha \in E$, $\tau_0 \in E^{\mu'}$ and $\tau_1 \in E^{s_{rel}}$, the
//!    range check of `crate::range` leaves $s_{claim} = \tilde s(r_{virt})$, the verifier draws
//!    $\gamma$, and one standard sum-check of degree 3 proves (Eq. (125) with $\zeta_{bin} = 0$)
//!    $$V + \gamma s_{claim} = \sum_x \tilde w(x) m(x) + \gamma \widetilde{eq}(r_{virt}, x)
//!    \tilde w(x)(\tilde w(x) + 1),$$
//!    with $m$ and $V$ the batched row of `crate::relation`. The prover sends $v_W = \tilde
//!    w(r_2)$, and the verifier checks the last round with $m(r_2)$, which it computes.
//! 5. The claim $\tilde w(r_2) = v_W$ passes to the next level.

use crate::commit::{self, Committed};
use crate::ctx::Ctx;
use crate::error::VerifyError;
use crate::field::{self, DEGREE, E};
use crate::fs::Fs;
use crate::mle;
use crate::range::{self, RangeProof};
use crate::relation::{self, Private, Public};
use crate::schedule::{FoldGeometry, Plan};
use crate::sumcheck::{self, Shape, Summand, Term};
use crate::tensor::{self, TensorProof};
use crate::trace::{self, Weights};
use crate::{Error, Result};
use kafes_math::decompose::{g_inv_rows, j_inv_scalar, representable_range};
use kafes_math::par::prelude::*;
use kafes_math::{Fqk, Poly, Ring};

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
    /// Step 0.
    pub(crate) tensor: TensorProof,
    /// $\mathbf v = \mathbf D \hat{\mathbf e}$, $n_D d_D$ residues by row and coefficient.
    pub(crate) opening: Vec<u64>,
    /// The nonce of the fold challenges.
    pub(crate) nonce: u32,
    /// The successor's payload ($S_B n_B d_B$ residues), or at the last fold the terminal's
    /// inner state ($B n_A d_A$ residues, block, row and coefficient).
    pub(crate) next: Vec<u64>,
    /// The range check of the successor witness.
    pub(crate) range: RangeProof,
    /// The fused sum-check.
    pub(crate) relation: sumcheck::Proof<DEGREE>,
    /// $v_W = \tilde w(r_2)$.
    pub(crate) value: E,
}

/// A deviation of a cheating prover, for the tests: at fold `h`, keep the response but move one
/// digit of it out of the range while the recomposition stays ([`Cheat::Digit`]), add one to a
/// coefficient of the fold row's quotient ([`Cheat::Quotient`]), or open a false claim with
/// column partials that pass their check ([`Cheat::Value`]). The cheating fold runs its
/// sum-checks without checking their claims.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) enum Cheat {
    /// The honest prover.
    None,
    /// Out-of-range response digits at fold `h`.
    Digit(usize),
    /// A wrong quotient at fold `h`.
    Quotient(usize),
    /// A false claim at fold `h`.
    Value(usize),
}

/// $\hat{\mathbf e}$: every partial cut into native blocks of $d_D$ coefficients, each decomposed
/// in base $b_1$, digit $\ell$ of native block $y$ of partial $i$ as the element
/// [`FoldGeometry::partial_element`].
fn partial_digits(ring: &Ring, fold: &FoldGeometry, partials: &[Poly]) -> Result<Vec<i64>> {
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
            for (y, chunk) in e.0.chunks_exact(d_d).enumerate() {
                let at = (fold.partial_element(i, y, 0) - first) * d_d;
                g_inv_rows(
                    ring.zq(),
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
fn opening_image(ring_d: &Ring, d: &[Vec<Poly>], digits: &[i64]) -> Result<Vec<u64>> {
    let e = commit::polys(ring_d, digits)?;
    Ok(ring_d
        .mat_vec_short(d, &e, commit::inf_norm(digits))?
        .into_iter()
        .flat_map(|p| p.0)
        .collect())
}

/// $\mathbf z = \sum_i c_i \mathbf s_i$ over the integers, $m_A$ elements of $d_A$ coefficients.
///
/// # Errors
/// [`Error::Parameter`] if the sums could leave `i64`: each coefficient is at most $\sum_i \lVert
/// c_i \rVert_1 \lVert \mathbf s_i \rVert_\infty$ in absolute value, which must fit (for a checked
/// schedule it does), [`Error::Shape`] for challenges and sources of other numbers or lengths.
pub(crate) fn response(
    ring: &Ring,
    challenges: &[Vec<i64>],
    sources: &[Vec<i64>],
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
    let sparse = challenges
        .iter()
        .map(|c| Ok(ring.sparse(c)?))
        .collect::<Result<Vec<_>>>()?;
    let mut z = vec![0i64; width];
    z.par_chunks_mut(d)
        .enumerate()
        .try_for_each(|(j, out)| -> Result<()> {
            for (c, s) in sparse.iter().zip(sources) {
                ring.add_sparse_product_signed(out, c, &s[j * d..(j + 1) * d])?;
            }
            Ok(())
        })?;
    Ok(z)
}

/// The nonce, the fold challenges and the response (step 2): the first nonce below $N_{try}$
/// whose response has $\delta_f$ digits in base $b_z$, with `fs` advanced past its challenges.
fn respond(
    ring: &Ring,
    fold: &FoldGeometry,
    fs: &mut Fs,
    sources: &[Vec<i64>],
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
        let z = response(ring, &challenges, sources)?;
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
    let mut out = vec![0i64; z.len() * delta];
    out.par_chunks_mut(delta * d)
        .zip(z.par_chunks(d))
        .enumerate()
        .try_for_each(|(j, (out, column))| -> Result<()> {
            let first = fold.response_element(j, 0);
            debug_assert_eq!(first, j * delta, "the columns are consecutive");
            let mut digits = vec![0i64; delta];
            for (k, c) in column.iter().enumerate() {
                j_inv_scalar(fold.b_fold, delta, *c, &mut digits)?;
                for (v, x) in digits.iter().enumerate() {
                    out[(fold.response_element(j, v) - first) * d + k] = *x;
                }
            }
            Ok(())
        })?;
    Ok(out)
}

/// The public matrices of a fold: $\mathbf A$, $\mathbf B$, $\mathbf D$.
fn matrices(ctx: &Ctx, fold: &FoldGeometry) -> Result<[Vec<Vec<Poly>>; 3]> {
    let g = &fold.input;
    let o = fold.outer();
    Ok([
        ctx.setup.matrix(ctx.ring(g.d_a)?, g.n_a, g.width)?,
        ctx.setup.matrix(ctx.ring(o.d_b)?, o.n_b, o.width)?,
        ctx.setup
            .matrix(ctx.ring(fold.d_d)?, fold.n_d, fold.d_width)?,
    ])
}

/// The summand of the fused sum-check: $\tilde w m + \gamma \widetilde{eq}(r_{virt}, \cdot) \tilde
/// w (\tilde w + 1)$ over the tables $(w, m, \widetilde{eq}(r_{virt}, \cdot))$.
fn fused_terms(field: &Fqk<DEGREE>, gamma: &E) -> Vec<Term<DEGREE>> {
    vec![
        Term {
            coefficient: field.one(),
            factors: vec![0, 1],
        },
        Term {
            coefficient: *gamma,
            factors: vec![2, 0, 0],
        },
        Term {
            coefficient: *gamma,
            factors: vec![2, 0],
        },
    ]
}

/// The successor witness of `fold` from its segments (`crate::schedule::Layout`): $\hat{\mathbf
/// z}$, $\hat{\mathbf e}$, $\hat{\mathbf t}$ and the quotient digits of every ring row, each from
/// the witness address of its first element, and zeros up to $2^{\mu'}$ entries.
pub(crate) fn witness(
    fold: &FoldGeometry,
    z: &[i64],
    e: &[i64],
    t: &[i64],
    quotients: &[Vec<i64>],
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
            fold.delta_quot * lay.rows[r].1,
            "a quotient fills its row"
        );
        put(fold.quotient_at(r, 0), q);
    }
    w
}

/// The length of the successor's message: its payload, or the terminal's inner state.
fn next_len(plan: &Plan, h: usize) -> usize {
    match plan.folds.get(h + 1) {
        Some(next) => next.outer().image_len(),
        None => {
            let g = &plan.terminal.input;
            g.blocks * g.n_a * g.d_a
        }
    }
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
    let sub = ctx.subfield(g.d_a)?;
    let strict = !matches!(cheat, Cheat::Digit(c) | Cheat::Quotient(c) | Cheat::Value(c) if c == h);

    // 0. The tensor reduction.
    let (tensor, reduced) =
        tensor::prove(field, fs, &input.vector, &claim.point, &claim.value, strict)?;
    let weights = Weights::new(field, sub, g, &reduced.point)?;

    // 1. The partial evaluations, bound by D.
    let partials = trace::partials(sub, &input.packed, &weights.positions)?;
    let e_digits = partial_digits(ring, fold, &partials)?;
    let [a, b, d] = matrices(ctx, fold)?;
    let opening = opening_image(ctx.ring(fold.d_d)?, &d, &e_digits)?;
    fs.absorb_residues(b"akita/fold/opening", zq.modulus(), &opening);

    // 2. The nonce, the fold challenges and the response.
    let (nonce, challenges, z) = respond(ring, fold, fs, &input.sources)?;
    let mut z_digits = response_digits(fold, &z)?;

    // 3. The successor witness and its commitment.
    let public = Public {
        fold,
        a: &a,
        b: &b,
        d: &d,
        challenges: &challenges,
        positions: &weights.positions,
        blocks: &weights.blocks,
        trace: &weights.trace,
        theta: reduced.theta,
        commitment: &input.payload,
        opening: &opening,
        target: reduced.value,
    };
    let private = Private {
        response: &z,
        partials: &partials,
        partial_digits: &e_digits,
        images: &input.images,
        image_digits: &input.digits,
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
    let w = witness(fold, &z_digits, &e_digits, &input.digits, &q_digits);
    let vector: Vec<u64> = w.iter().map(|x| zq.from_i64(*x)).collect();
    let (successor, next) = match plan.folds.get(h + 1) {
        Some(next) => {
            let c = commit::commit(ctx, &next.input, vector)?;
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

    // 4. Ring reduction, range check and the fused sum-check.
    let alpha = fs.field_challenge(b"akita/fold/alpha", field)?;
    let tau0 = fs.field_challenges(b"akita/fold/tau0", field, lay.variables)?;
    let tau1 = fs.field_challenges(b"akita/fold/tau1", field, lay.row_variables)?;
    let (range, r_virt, image) = range::prove(field, fs, fold.b_range, &w, &tau0, strict)?;
    let gamma = fs.field_challenge(b"akita/fold/gamma", field)?;
    let (m, target) = public.weights(field, sub, &alpha, &tau1)?;
    let sum = field.add(&target, &field.mul(&gamma, &image));
    let table: Vec<E> = w.par_iter().map(|x| field::from_i64(field, *x)).collect();
    let summand = Summand::new(
        vec![table, m, mle::eq_table(field, &r_virt)],
        fused_terms(field, &gamma),
    )?;
    let shape = Shape::standard(lay.variables, 3);
    let (relation, opened) = if strict {
        sumcheck::prove(field, fs, &shape, &sum, summand)?
    } else {
        sumcheck::prove_relaxed(field, fs, &shape, &sum, summand)?
    };
    let value = opened.evaluations[0];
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
            point: opened.reduction.point,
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
    let sub = ctx.subfield(g.d_a)?;
    let malformed = |m: &str| Err(VerifyError::Malformed(m.into()));
    if claim.point.len() != g.variables {
        return malformed("a claim at a point of the wrong length");
    }
    if commitment.len() != o.image_len() || !canonical(q, commitment) {
        return malformed("a commitment payload of the wrong shape");
    }

    // 0. The tensor reduction.
    let reduced = tensor::verify(field, fs, &claim.point, &claim.value, &proof.tensor)?;
    let weights = Weights::new(field, sub, g, &reduced.point)?;

    // 1. The opening payload.
    if proof.opening.len() != fold.opening_len() || !canonical(q, &proof.opening) {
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

    // 4. Ring reduction, range check and the fused sum-check.
    let alpha = fs.field_challenge(b"akita/fold/alpha", field)?;
    let tau0 = fs.field_challenges(b"akita/fold/tau0", field, lay.variables)?;
    let tau1 = fs.field_challenges(b"akita/fold/tau1", field, lay.row_variables)?;
    let (r_virt, image) = range::verify(field, fs, fold.b_range, &tau0, &proof.range)?;
    let gamma = fs.field_challenge(b"akita/fold/gamma", field)?;
    let [a, b, d] = matrices(ctx, fold)?;
    let public = Public {
        fold,
        a: &a,
        b: &b,
        d: &d,
        challenges: &challenges,
        positions: &weights.positions,
        blocks: &weights.blocks,
        trace: &weights.trace,
        theta: reduced.theta,
        commitment,
        opening: &proof.opening,
        target: reduced.value,
    };
    let (m, target) = public.weights(field, sub, &alpha, &tau1)?;
    let sum = field.add(&target, &field.mul(&gamma, &image));
    let shape = Shape::standard(lay.variables, 3);
    let reduction = sumcheck::verify(field, fs, &shape, &sum, &proof.relation)?;
    if !field::is_canonical(field, &proof.value) {
        return malformed("a witness value that is not canonical");
    }
    let r2 = reduction.point;
    let m_at = mle::evaluate(field, &m, &r2);
    let eq_at = mle::eq_eval(field, &r_virt, &r2);
    let w = proof.value;
    let range_part = field.mul(
        &field.mul(&gamma, &eq_at),
        &field.mul(&w, &field.add(&w, &field.one())),
    );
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
mod tests {
    use super::*;
    use crate::challenges::draw_coordinates;
    use crate::schedule::{Row, Schedule};
    use crate::testing::{SEED, digits, points, residues, three_levels, two_levels};

    /// An honest fold `h` of a schedule, built step by step without the transcript (random point,
    /// theta and challenges).
    struct Honest {
        ctx: Ctx,
        plan: Plan,
        h: usize,
        matrices: [Vec<Vec<Poly>>; 3],
        challenges: Vec<Vec<i64>>,
        weights: Weights,
        theta: E,
        target: E,
        input: Committed,
        partials: Vec<Poly>,
        e_digits: Vec<i64>,
        opening: Vec<u64>,
        z: Vec<i64>,
        z_digits: Vec<i64>,
    }

    impl Honest {
        fn new(schedule: &Schedule, h: usize) -> Self {
            let plan = schedule.plan().unwrap();
            let ctx = Ctx::new(&plan, &SEED).unwrap();
            let fold = &plan.folds[h];
            let g = &fold.input;
            let field = &ctx.field;
            let zq = ctx.zq();
            let ring = ctx.ring(g.d_a).unwrap();
            let sub = ctx.subfield(g.d_a).unwrap();
            let n = 1 << g.variables;
            let vector: Vec<u64> = match h {
                0 => residues(1, n),
                _ => digits(2, plan.folds[h - 1].b_range, n)
                    .iter()
                    .map(|x| zq.from_i64(*x))
                    .collect(),
            };
            let input = commit::commit(&ctx, g, vector).unwrap();
            let weights = Weights::new(field, sub, g, &points(3, g.variables - 2)).unwrap();
            let theta = points(4, 1)[0];
            let partials = trace::partials(sub, &input.packed, &weights.positions).unwrap();
            let row = partials
                .iter()
                .zip(&weights.blocks)
                .fold(field.zero(), |acc, (e, chi)| {
                    field.add(&acc, &field.mul(chi, &weights.trace_of(field, e)))
                });
            let e_digits = partial_digits(ring, fold, &partials).unwrap();
            let matrices = matrices(&ctx, fold).unwrap();
            let opening =
                opening_image(ctx.ring(fold.d_d).unwrap(), &matrices[2], &e_digits).unwrap();
            let challenges = draw_coordinates(&[5; 32], &fold.family, None, g.blocks).unwrap();
            let z = response(ring, &challenges, &input.sources).unwrap();
            let z_digits = response_digits(fold, &z).unwrap();
            let target = field.mul(&theta, &row);
            Self {
                ctx,
                plan,
                h,
                matrices,
                challenges,
                weights,
                theta,
                target,
                input,
                partials,
                e_digits,
                opening,
                z,
                z_digits,
            }
        }

        fn fold(&self) -> &FoldGeometry {
            &self.plan.folds[self.h]
        }

        fn public(&self) -> Public<'_> {
            let [a, b, d] = &self.matrices;
            Public {
                fold: self.fold(),
                a,
                b,
                d,
                challenges: &self.challenges,
                positions: &self.weights.positions,
                blocks: &self.weights.blocks,
                trace: &self.weights.trace,
                theta: self.theta,
                commitment: &self.input.payload,
                opening: &self.opening,
                target: self.target,
            }
        }

        fn private(&self) -> Private<'_> {
            Private {
                response: &self.z,
                partials: &self.partials,
                partial_digits: &self.e_digits,
                images: &self.input.images,
                image_digits: &self.input.digits,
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
            )
        }

        /// Which relation rows hold on the witness `w`: row $r$ by its own weights, with $\tau_1$
        /// the bits of $r$, so that $\widetilde{eq}(\tau_1, \cdot)$ is the unit vector of $r$.
        fn rows_held(&self, public: &Public<'_>, w: &[i64], alpha: &E) -> Vec<bool> {
            let field = &self.ctx.field;
            let fold = public.fold;
            let sub = self.ctx.subfield(fold.input.d_a).unwrap();
            let table: Vec<E> = w.iter().map(|x| field::from_i64(field, *x)).collect();
            (0..fold.layout.relation_rows)
                .map(|r| {
                    let tau1: Vec<E> = (0..fold.layout.row_variables)
                        .map(|j| field.from_base(((r >> j) & 1) as u64))
                        .collect();
                    let (m, v) = public.weights(field, sub, alpha, &tau1).unwrap();
                    mle::inner(field, &table, &m) == v
                })
                .collect()
        }
    }

    /// The witness of an honest fold: every row of the relation holds on it, and one entry changed
    /// breaks exactly the rows that read it.
    #[test]
    fn every_row_holds_and_reads_exactly_its_entries() {
        for (schedule, h) in [(two_levels(), 0), (three_levels(), 0), (three_levels(), 1)] {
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
            for r in 0..lay.rows.len() {
                expect(
                    fold.quotient_at(r, 1) + 1,
                    &[r],
                    &format!("a quotient digit of row {r}"),
                );
            }
            if lay.len < w.len() {
                expect(lay.len, &[], "a padding entry");
            }
        }
    }

    /// The weights read the payloads' rows by index, so they refuse payloads, challenges and
    /// weights of other lengths: a longer payload would add to the targets of other rows and a
    /// shorter one would leave targets at zero.
    #[test]
    fn the_weights_refuse_inputs_of_other_lengths() {
        let honest = Honest::new(&two_levels(), 0);
        let field = &honest.ctx.field;
        let sub = honest.ctx.subfield(honest.fold().input.d_a).unwrap();
        let alpha = points(6, 1)[0];
        let tau1 = points(7, honest.fold().layout.row_variables);
        assert!(honest.public().weights(field, sub, &alpha, &tau1).is_ok());
        let mut long = honest.input.payload.clone();
        long.push(1);
        let short = &honest.input.payload[..honest.input.payload.len() - 1];
        let mut opening_long = honest.opening.clone();
        opening_long.push(1);
        let opening_short = &honest.opening[..honest.opening.len() - 1];
        let fewer = &honest.challenges[1..];
        let refused = |public: Public<'_>| {
            matches!(
                public.weights(field, sub, &alpha, &tau1),
                Err(Error::Shape(_))
            )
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
        assert!(matches!(
            honest.public().weights(field, sub, &alpha, &tau1[1..]),
            Err(Error::Shape(_))
        ));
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
