//! The terminal (paper, Section 8.2): the last fold bound the inner state $\mathbf t_i = \mathbf
//! A_{term} \mathbf s_i$ of the blocks of its successor witness, and the terminal opens the claim
//! on that witness by revealing its partial evaluations and its response, checked directly.
//!
//! **Messages and checks.**
//! 1. The tensor reduction of the claim (`crate::tensor`), which leaves $\rho$, $\theta$ and $T$.
//! 2. The prover sends the partials $e_i = \sum_x a_x F_{iM + x}$ in the clear.
//! 3. The prover sends a nonce $n < N_{try}$, under which the fold challenges $c_i \in
//!    C_{d_{A,term}}$ are drawn, and keeps the first nonce whose response $\mathbf z = \sum_i c_i
//!    \mathbf s_i$ meets the bound $\lVert \mathbf z \rVert_\infty \le \beta_{term}$.
//! 4. The prover sends $\mathbf z$, and the verifier checks the bound, $\mathbf A_{term} \mathbf z
//!    = \sum_i c_i \mathbf t_i$ (Eq. (128)), $\sum_i c_i e_i = \sum_x a_x z_x$ (Eq. (129), the
//!    source being the witness's digits, $\mathbf G = \mathbf I$), and $\theta \sum_i
//!    \chi_{blk}(i) T_{\rho_{pack}}(e_i) = T$ (Eq. (130)).
//!
//! Every $\mathbf t_i$ and every $e_i$ is sent: the variant of Eq. (131), which replaces the last
//! of each by a digest, is not implemented.

use crate::commit::{self, Committed, with_sources};
use crate::ctx::Ctx;
use crate::error::VerifyError;
use crate::fold::{self, Claim, canonical};
use crate::fs::Fs;
use crate::schedule::Plan;
use crate::tensor::{self, TensorProof};
use crate::trace::{self, Weights};
use crate::{Error, Result};
use kafes_math::Poly;

/// The prover's messages of the terminal (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct TerminalProof {
    /// Step 1.
    pub(crate) tensor: TensorProof,
    /// The partials $e_i$, $B d_A$ residues by block and coefficient.
    pub(crate) partials: Vec<u64>,
    /// The nonce of the fold challenges.
    pub(crate) nonce: u32,
    /// $\mathbf z$, $M d_A$ signed coefficients by element and coefficient.
    pub(crate) response: Vec<i64>,
}

/// The terminal of the prover on the inner state `state` of the last successor witness and the
/// claim on it.
///
/// # Errors
/// [`Error::Protocol`] for a false claim or when no nonce gives a response within the bound,
/// arithmetic and sampling errors.
pub(crate) fn prove(
    ctx: &Ctx,
    plan: &Plan,
    fs: &mut Fs,
    state: &Committed,
    claim: &Claim,
) -> Result<TerminalProof> {
    let t = &plan.terminal;
    let g = &t.input;
    let field = &ctx.field;
    let q = ctx.zq().modulus();
    let ring = ctx.ring(g.d_a)?;
    let sub = ctx.subfield(g.d_a)?;
    let (tensor, reduced) =
        tensor::prove(field, fs, &state.vector, &claim.point, &claim.value, true)?;
    let weights = Weights::new(field, sub, g, &reduced.point)?;
    let partials: Vec<u64> = trace::partials(sub, &state.packed, &weights.positions)?
        .into_iter()
        .flat_map(|p| p.0)
        .collect();
    fs.absorb_residues(b"akita/terminal/partials", q, &partials);
    for nonce in 0..t.nonces {
        let mut trial = fs.clone();
        trial.absorb_bytes(b"akita/terminal/nonce", &nonce.to_le_bytes());
        let challenges =
            trial.fold_challenges(b"akita/terminal/challenges", &t.family, None, g.blocks)?;
        let z = with_sources!(&state.sources, s => fold::response(ring, &challenges, s))?;
        if commit::inf_norm(&z) <= t.bound {
            let residues: Vec<u64> = z.iter().map(|c| ctx.zq().from_i64(*c)).collect();
            trial.absorb_residues(b"akita/terminal/response", q, &residues);
            *fs = trial;
            return Ok(TerminalProof {
                tensor,
                partials,
                nonce,
                response: z,
            });
        }
    }
    Err(Error::Protocol(format!(
        "no nonce below {} gives a terminal response within {}",
        t.nonces, t.bound
    )))
}

/// The terminal of the verifier on the inner state `state` that the last fold sent ($B n_A d_A$
/// residues) and the claim on the last successor witness (module documentation).
///
/// # Errors
/// [`VerifyError::Malformed`] for messages of the wrong shape, [`VerifyError::Check`] for a failed
/// check, and the errors of the tensor reduction.
pub(crate) fn verify(
    ctx: &Ctx,
    plan: &Plan,
    fs: &mut Fs,
    state: &[u64],
    claim: &Claim,
    proof: &TerminalProof,
) -> core::result::Result<(), VerifyError> {
    replay(ctx, plan, fs, state, claim, proof).map_err(|e| e.at("terminal"))
}

/// [`verify`] without the place on its errors.
fn replay(
    ctx: &Ctx,
    plan: &Plan,
    fs: &mut Fs,
    state: &[u64],
    claim: &Claim,
    proof: &TerminalProof,
) -> core::result::Result<(), VerifyError> {
    let t = &plan.terminal;
    let g = &t.input;
    let field = &ctx.field;
    let zq = ctx.zq();
    let q = zq.modulus();
    let d = g.d_a;
    let ring = ctx.ring(d)?;
    let sub = ctx.subfield(d)?;
    let malformed = |m: &str| Err(VerifyError::Malformed(m.into()));
    let check = |m: &str| Err(VerifyError::Check(m.into()));
    if claim.point.len() != g.variables {
        return malformed("a claim at a point of the wrong length");
    }
    if state.len() != g.blocks * g.n_a * d || !canonical(q, state) {
        return malformed("an inner state of the wrong shape");
    }
    let reduced = tensor::verify(field, fs, &claim.point, &claim.value, &proof.tensor)?;
    let weights = Weights::new(field, sub, g, &reduced.point)?;
    if proof.partials.len() != g.blocks * d || !canonical(q, &proof.partials) {
        return malformed("partials of the wrong shape");
    }
    fs.absorb_residues(b"akita/terminal/partials", q, &proof.partials);
    if proof.nonce >= t.nonces {
        return malformed("a nonce outside the schedule's set");
    }
    fs.absorb_bytes(b"akita/terminal/nonce", &proof.nonce.to_le_bytes());
    let challenges = fs.fold_challenges(b"akita/terminal/challenges", &t.family, None, g.blocks)?;
    if proof.response.len() != g.width * d {
        return malformed("a response of the wrong length");
    }
    if commit::inf_norm(&proof.response) > t.bound {
        return check("the response is above its bound");
    }
    let residues: Vec<u64> = proof.response.iter().map(|c| zq.from_i64(*c)).collect();
    fs.absorb_residues(b"akita/terminal/response", q, &residues);

    let z = commit::polys(ring, &proof.response)?;
    let partials: Vec<Poly> = proof
        .partials
        .chunks_exact(d)
        .map(|c| Poly(c.to_vec()))
        .collect();
    let sparse = challenges
        .iter()
        .map(|c| ring.sparse(c))
        .collect::<kafes_math::Result<Vec<_>>>()?;
    // Eq. (128): A z = sum_i c_i t_i, with A in the transform domain of the context, as the
    // commitments take it (`commit::products`).
    let a = ctx.setup.view(ring, g.n_a, g.width)?;
    let az: Vec<Poly> = commit::products(ctx, ring, &a, &[&proof.response], t.bound)?
        .pop()
        .unwrap_or_default();
    for (row, want) in az.iter().enumerate() {
        let mut sum = ring.zero();
        for (i, c) in sparse.iter().enumerate() {
            let at = (i * g.n_a + row) * d;
            ring.add_sparse_product(&mut sum, c, &Poly(state[at..at + d].to_vec()))?;
        }
        if sum != *want {
            return check("A z is not the challenges' combination of the inner state");
        }
    }
    // Eq. (129): sum_i c_i e_i = sum_x a_x z_x.
    let mut left = ring.zero();
    for (c, e) in sparse.iter().zip(&partials) {
        ring.add_sparse_product(&mut left, c, e)?;
    }
    let mut right = ring.zero();
    for (p, zx) in trace::embedded(sub, ring, &weights.positions)?
        .iter()
        .zip(&z)
    {
        ring.add_sparse_product(&mut right, p, zx)?;
    }
    if left != right {
        return check("the partials do not fold to the response");
    }
    // Eq. (130): theta sum_i chi_blk(i) T(e_i) = T.
    let row = partials
        .iter()
        .zip(&weights.blocks)
        .fold(field.zero(), |acc, (e, chi)| {
            field.add(&acc, &field.mul(chi, &weights.trace_of(field, e)))
        });
    if field.mul(&reduced.theta, &row) != reduced.value {
        return check("the partials do not open the claimed value");
    }
    Ok(())
}
