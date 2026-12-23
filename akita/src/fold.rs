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

/// The digits of the partials: partial $i$, native block $y < d_A/d_D$, digit $\ell$, coefficient
/// $k$ at $((i (d_A/d_D) + y) \delta_{open} + \ell) d_D + k$.
fn partial_digits(ring: &Ring, fold: &FoldGeometry, partials: &[Poly]) -> Result<Vec<i64>> {
    let o = fold.outer();
    let (d_d, delta) = (fold.d_d, o.delta_open);
    let per = ring.degree() * delta;
    let mut out = vec![0i64; partials.len() * per];
    out.par_chunks_mut(per)
        .zip(partials.par_iter())
        .try_for_each(|(out, e)| -> Result<()> {
            let mut scratch = vec![0i64; d_d];
            for (y, chunk) in e.0.chunks_exact(d_d).enumerate() {
                let at = y * delta * d_d;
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
pub(crate) fn response(
    ring: &Ring,
    challenges: &[Vec<i64>],
    sources: &[Vec<i64>],
) -> Result<Vec<i64>> {
    let d = ring.degree();
    let width = sources.first().map_or(0, Vec::len);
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

/// $\hat{\mathbf z}$: column $j$, digit $v$, coefficient $k$ at $(j \delta_f + v) d_A + k$.
fn response_digits(fold: &FoldGeometry, z: &[i64]) -> Result<Vec<i64>> {
    let d = fold.input.d_a;
    let delta = fold.delta_fold;
    let mut out = vec![0i64; z.len() * delta];
    out.par_chunks_mut(delta * d)
        .zip(z.par_chunks(d))
        .try_for_each(|(out, column)| -> Result<()> {
            let mut digits = vec![0i64; delta];
            for (k, c) in column.iter().enumerate() {
                j_inv_scalar(fold.b_fold, delta, *c, &mut digits)?;
                for (v, x) in digits.iter().enumerate() {
                    out[v * d + k] = *x;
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

/// The length of the successor's message: its payload, or the terminal's inner state.
fn next_len(plan: &Plan, h: usize) -> usize {
    match plan.folds.get(h + 1) {
        Some(next) => {
            let o = next.outer();
            o.slices * o.n_b * o.d_b
        }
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
            z_digits[0] += t * fold.b_fold as i64;
            z_digits[g.d_a] -= t;
        }
        _ => {}
    }
    let q_digits = relation::quotient_digits(ctx, fold, &quotients)?;
    let mut w = Vec::with_capacity(1 << lay.variables);
    for part in [&z_digits, &e_digits, &input.digits, &q_digits] {
        w.extend_from_slice(part);
    }
    debug_assert_eq!(w.len(), lay.len, "the witness has the layout's length");
    w.resize(1 << lay.variables, 0);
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
    let (m, target) = public.weights(field, sub, &alpha, &tau1);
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
    if commitment.len() != o.slices * o.n_b * o.d_b || !canonical(q, commitment) {
        return malformed("a commitment payload of the wrong shape");
    }

    // 0. The tensor reduction.
    let reduced = tensor::verify(field, fs, &claim.point, &claim.value, &proof.tensor)?;
    let weights = Weights::new(field, sub, g, &reduced.point)?;

    // 1. The opening payload.
    if proof.opening.len() != fold.n_d * fold.d_d || !canonical(q, &proof.opening) {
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
    let (m, target) = public.weights(field, sub, &alpha, &tau1);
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
    use crate::testing::{SEED, digits, points, residues, three_levels, two_levels};

    /// Which relation rows hold on the witness `w`: row $r$ by its own weights, with $\tau_1$ the
    /// bits of $r$, so that $\widetilde{eq}(\tau_1, \cdot)$ is the unit vector of $r$.
    fn rows_held(ctx: &Ctx, public: &Public<'_>, w: &[i64], alpha: &E) -> Vec<bool> {
        let field = &ctx.field;
        let fold = public.fold;
        let sub = ctx.subfield(fold.input.d_a).unwrap();
        let table: Vec<E> = w.iter().map(|x| field::from_i64(field, *x)).collect();
        (0..fold.layout.relation_rows)
            .map(|r| {
                let tau1: Vec<E> = (0..fold.layout.row_variables)
                    .map(|j| field.from_base(((r >> j) & 1) as u64))
                    .collect();
                let (m, v) = public.weights(field, sub, alpha, &tau1);
                mle::inner(field, &table, &m) == v
            })
            .collect()
    }

    /// The witness of an honest fold, built step by step without the transcript (random point,
    /// theta and challenges): every row of the relation holds on it, and one entry changed breaks
    /// exactly the rows that read it.
    #[test]
    fn every_row_holds_and_reads_exactly_its_entries() {
        for (schedule, h) in [(two_levels(), 0), (three_levels(), 0), (three_levels(), 1)] {
            let plan = schedule.plan().unwrap();
            let ctx = Ctx::new(&plan, &SEED).unwrap();
            let fold = &plan.folds[h];
            let (g, o, lay) = (&fold.input, fold.outer(), &fold.layout);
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
            let [a, b, d] = matrices(&ctx, fold).unwrap();
            let opening = opening_image(ctx.ring(fold.d_d).unwrap(), &d, &e_digits).unwrap();
            let challenges = draw_coordinates(&[5; 32], &fold.family, None, g.blocks).unwrap();
            let z = response(ring, &challenges, &input.sources).unwrap();
            let z_digits = response_digits(fold, &z).unwrap();
            let public = Public {
                fold,
                a: &a,
                b: &b,
                d: &d,
                challenges: &challenges,
                positions: &weights.positions,
                blocks: &weights.blocks,
                trace: &weights.trace,
                theta,
                commitment: &input.payload,
                opening: &opening,
                target: field.mul(&theta, &row),
            };
            let private = Private {
                response: &z,
                partials: &partials,
                partial_digits: &e_digits,
                images: &input.images,
                image_digits: &input.digits,
            };
            let quotients = relation::quotients(&ctx, &public, &private).unwrap();
            let q_digits = relation::quotient_digits(&ctx, fold, &quotients).unwrap();
            let mut w = Vec::new();
            for part in [&z_digits, &e_digits, &input.digits, &q_digits] {
                w.extend_from_slice(part);
            }
            assert_eq!(w.len(), lay.len);
            w.resize(1 << lay.variables, 0);
            let alpha = points(6, 1)[0];
            let what = format!("schedule of {} folds, fold {h}", plan.folds.len());
            assert!(
                rows_held(&ctx, &public, &w, &alpha).iter().all(|x| *x),
                "{what}"
            );

            let rows = lay.relation_rows;
            let inner: Vec<usize> = (1..=g.n_a).collect();
            let outer = |s: usize| -> Vec<usize> {
                (0..o.n_b).map(|r| 1 + g.n_a + s * o.n_b + r).collect()
            };
            let openings: Vec<usize> = (0..fold.n_d)
                .map(|r| 1 + g.n_a + o.slices * o.n_b + r)
                .collect();
            let scalar = rows - 1;
            let expect = |at: usize, broken: &[usize], name: &str| {
                let mut changed = w.clone();
                changed[at] += 1;
                let held = rows_held(&ctx, &public, &changed, &alpha);
                for (r, h) in held.iter().enumerate() {
                    assert_eq!(*h, !broken.contains(&r), "{what}: {name}, row {r}");
                }
            };
            let mut fold_and_inner = vec![0];
            fold_and_inner.extend(&inner);
            expect(0, &fold_and_inner, "the first response digit");
            expect(lay.e - 1, &fold_and_inner, "the last response digit");
            let per_partial = (g.d_a / fold.d_d) * o.delta_open * fold.d_d;
            let mut partial_rows = vec![0, scalar];
            partial_rows.extend(&openings);
            expect(
                lay.e + per_partial + 3,
                &partial_rows,
                "a digit of partial 1",
            );
            expect(lay.t - 1, &partial_rows, "the last partial digit");
            // Block i, row a of the images: the inner row a and the outer rows of i's slice.
            let per_block = o.per_block * o.d_b;
            let per_row = (g.d_a / o.d_b) * o.delta_open * o.d_b;
            for (i, a) in [(0usize, 0usize), (g.blocks - 1, g.n_a - 1)] {
                let mut broken = vec![inner[a]];
                broken.extend(outer(i / o.slice_blocks));
                let at = lay.t + i * per_block + a * per_row + 5;
                expect(
                    at,
                    &broken,
                    &format!("an image digit of block {i}, row {a}"),
                );
            }
            for (r, (_, d_r, offset)) in lay.rows.iter().enumerate() {
                expect(
                    offset + d_r + 1,
                    &[r],
                    &format!("a quotient digit of row {r}"),
                );
            }
            if lay.len < w.len() {
                expect(lay.len, &[], "a padding entry");
            }
        }
    }
}
