//! The polynomial commitment scheme (paper, Fig. 7): setup, commitment, opening and verification
//! on a [`Schedule`].
//!
//! **Setup** ([`Akita::new`]). The schedule is checked and its geometry computed, and the setup
//! stream is expanded from the public seed to the length that every matrix view needs.
//!
//! **Commitment** ([`Akita::commit`]). The root polynomial's $2^{\ell_0}$ evaluations over
//! $\mathbb F_q$, at little-endian addresses (variable $j$ is bit $j$), are committed under the
//! root's shape (`crate::commit`). The [`Commitment`] is the payload, the outer image $\mathbf u$
//! or at a compressed root the 32 residues of its chain (`crate::compress`), the
//! [`Opening`] the prover's state.
//!
//! **Opening** ([`Akita::prove`], [`Akita::verify`]). Both sides start a transcript from the
//! caller's 32-byte context and absorb the setup seed, the schedule, the payload, the point
//! $\mathbf r \in E^{\ell_0}$ and the claimed value $v = \tilde f(\mathbf r)$ (the preamble of
//! Section 5.6). Then every fold runs (`crate::fold`), each on the claim that the previous one
//! left, and the terminal ends the proof (`crate::terminal`).
//!
//! **Security.** The schedules of [`Schedule::preset`] carry the level of 100 bits
//! (`crate::security`), and no other schedule carries a claim. The tests use small schedules chosen
//! for speed.

use crate::commit::{self, Committed};
use crate::ctx::Ctx;
use crate::error::VerifyError;
use crate::field::{self, DEGREE, E};
use crate::fold::{self, Cheat, Claim, FoldProof};
use crate::fs::Fs;
use crate::schedule::{Plan, Schedule};
use crate::terminal::{self, TerminalProof};
use crate::{Error, Result};

/// The scheme on one schedule and one setup (paper, Fig. 7): [`Akita::new`] checks the schedule
/// and expands the public matrices from the seed, [`Akita::commit`] commits to the evaluations of
/// a polynomial, and [`Akita::prove`] and [`Akita::verify`] prove and check an opening at a point
/// of $E^{\ell_0}$ under a 32-byte context that binds the proof to its place in the caller's
/// protocol. Only the schedules of [`Schedule::preset`] carry a security claim.
#[derive(Clone, Debug)]
pub struct Akita {
    pub(crate) plan: Plan,
    pub(crate) ctx: Ctx,
}

/// A commitment under the root's shape: the outer image $\mathbf u$, $S_B n_B d_B$ residues by
/// slice, row and coefficient (paper, App. L.1), or at a compressed root the payload of its
/// chain, 32 residues (128 bytes).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Commitment {
    payload: Vec<u64>,
}

impl Commitment {
    /// The payload.
    pub fn payload(&self) -> &[u64] {
        &self.payload
    }

    /// The commitment with a decoded payload (`crate::encode`).
    pub(crate) fn from_payload(payload: Vec<u64>) -> Self {
        Self { payload }
    }
}

/// The prover's state of a commitment: the evaluations, their packed and decomposed forms, the
/// inner images and their digits.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Opening {
    committed: Committed,
}

/// A proof of one opening: the messages of every fold and of the terminal.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Proof {
    pub(crate) folds: Vec<FoldProof>,
    pub(crate) terminal: TerminalProof,
}

impl Akita {
    /// The scheme on `schedule` with the setup stream of `seed`.
    ///
    /// # Errors
    /// [`Error::Parameter`] for a schedule that this version cannot run
    /// ([`Schedule::check`]), a sampling error of the setup.
    pub fn new(schedule: &Schedule, seed: &[u8; 32]) -> Result<Self> {
        let plan = schedule.plan()?;
        let ctx = Ctx::new(&plan, seed)?;
        Ok(Self { plan, ctx })
    }

    /// The schedule.
    pub fn schedule(&self) -> &Schedule {
        &self.plan.schedule
    }

    /// The number of variables $\ell_0$ of the root polynomial.
    pub fn variables(&self) -> usize {
        self.plan.schedule.variables
    }

    /// Commits to the $2^{\ell_0}$ evaluations of a multilinear polynomial over $\mathbb F_q$
    /// (residues, read modulo $q$), entry $x$ the value at the little-endian bits of $x$.
    ///
    /// # Errors
    /// [`Error::Shape`] for another number of evaluations, arithmetic errors.
    pub fn commit(&self, evaluations: &[u64]) -> Result<(Commitment, Opening)> {
        let zq = self.ctx.zq();
        let vector: Vec<u64> = evaluations.iter().map(|x| zq.reduce(*x)).collect();
        let committed = commit::commit(&self.ctx, &self.plan.folds[0].input, vector)?;
        Ok((
            Commitment {
                payload: committed.payload.clone(),
            },
            Opening { committed },
        ))
    }

    /// [`Akita::commit`] with a deviation for the tests ([`Cheat::Binary`] at fold 0 and the
    /// outer path gives the commitment a chain whose first digits are not binary).
    #[cfg(test)]
    pub(crate) fn commit_with(
        &self,
        evaluations: &[u64],
        cheat: Cheat,
    ) -> Result<(Commitment, Opening)> {
        let zq = self.ctx.zq();
        let vector: Vec<u64> = evaluations.iter().map(|x| zq.reduce(*x)).collect();
        let cheating = cheat == Cheat::Binary(0, crate::schedule::Path::Outer);
        let committed =
            commit::commit_with(&self.ctx, &self.plan.folds[0].input, vector, cheating)?;
        Ok((
            Commitment {
                payload: committed.payload.clone(),
            },
            Opening { committed },
        ))
    }

    /// $\tilde f(\mathbf r)$ for the evaluations of $f$ (read modulo $q$) and a point of
    /// $E^{\ell_0}$.
    ///
    /// # Errors
    /// [`Error::Shape`] unless there are $2^{\ell}$ evaluations for a point of $\ell$ coordinates.
    pub fn evaluate(&self, evaluations: &[u64], point: &[E]) -> Result<E> {
        let field = &self.ctx.field;
        if evaluations.len() != 1usize.checked_shl(point.len() as u32).unwrap_or(0) {
            return Err(Error::Shape(format!(
                "{} evaluations at a point of {} coordinates",
                evaluations.len(),
                point.len()
            )));
        }
        let table: Vec<E> = evaluations.iter().map(|x| field.from_base(*x)).collect();
        let point: Vec<E> = point.iter().map(|x| field.reduce(x)).collect();
        Ok(crate::mle::evaluate(field, &table, &point))
    }

    /// The transcript of an opening after its preamble (module documentation).
    fn preamble(&self, context: &[u8; 32], commitment: &Commitment, point: &[E], value: &E) -> Fs {
        let field = &self.ctx.field;
        let mut fs = Fs::new(context);
        fs.absorb_bytes(b"akita/setup", self.ctx.setup.seed());
        fs.absorb_bytes(b"akita/schedule", &self.plan.schedule.descriptor());
        fs.absorb_residues(b"akita/commitment", field.modulus(), &commitment.payload);
        fs.absorb(b"akita/point", field, point);
        fs.absorb(b"akita/value", field, &[*value]);
        fs
    }

    /// Proves $\tilde f(\mathbf r) = v$ for the polynomial of `opening`, under `context`.
    ///
    /// # Errors
    /// [`Error::Shape`] for a point of the wrong length or an opening of another commitment,
    /// [`Error::Protocol`] for a false claim or when a fold's nonces are exhausted, arithmetic and
    /// sampling errors.
    pub fn prove(
        &self,
        context: &[u8; 32],
        commitment: &Commitment,
        opening: &Opening,
        point: &[E],
        value: &E,
    ) -> Result<Proof> {
        self.prove_with(context, commitment, opening, point, value, Cheat::None)
    }

    /// [`Akita::prove`] with a deviation for the tests.
    pub(crate) fn prove_with(
        &self,
        context: &[u8; 32],
        commitment: &Commitment,
        opening: &Opening,
        point: &[E],
        value: &E,
        cheat: Cheat,
    ) -> Result<Proof> {
        if point.len() != self.variables() {
            return Err(Error::Shape(format!(
                "a point of {} coordinates for a polynomial of {} variables",
                point.len(),
                self.variables()
            )));
        }
        if opening.committed.payload != commitment.payload {
            return Err(Error::Shape(
                "the opening is not that of the commitment".into(),
            ));
        }
        let mut fs = self.preamble(context, commitment, point, value);
        // The arithmetic of the hot loops takes canonical coordinates (`crate::field::mul`).
        let mut claim = Claim {
            point: point.iter().map(|x| self.ctx.field.reduce(x)).collect(),
            value: self.ctx.field.reduce(value),
        };
        let mut folds = Vec::with_capacity(self.plan.folds.len());
        let mut owned: Option<Committed> = None;
        for h in 0..self.plan.folds.len() {
            let input = owned.as_ref().unwrap_or(&opening.committed);
            let (proof, next, next_claim) =
                fold::prove(&self.ctx, &self.plan, h, &mut fs, input, &claim, cheat)?;
            folds.push(proof);
            owned = Some(next);
            claim = next_claim;
        }
        let state = owned.expect("a schedule has a fold");
        let terminal = terminal::prove(&self.ctx, &self.plan, &mut fs, &state, &claim)?;
        Ok(Proof { folds, terminal })
    }

    /// Verifies a proof of $\tilde f(\mathbf r) = v$ for the polynomial that `commitment` binds,
    /// under `context`.
    ///
    /// # Errors
    /// [`VerifyError::Malformed`] for a proof, point, value or commitment of the wrong shape,
    /// [`VerifyError::Check`] for a failed check.
    pub fn verify(
        &self,
        context: &[u8; 32],
        commitment: &Commitment,
        point: &[E],
        value: &E,
        proof: &Proof,
    ) -> core::result::Result<(), VerifyError> {
        let field = &self.ctx.field;
        if point.len() != self.variables()
            || !point.iter().all(|x| field::is_canonical(field, x))
            || !field::is_canonical(field, value)
        {
            return Err(VerifyError::Malformed(
                "a point or a value of the wrong shape or not canonical".into(),
            ));
        }
        if proof.folds.len() != self.plan.folds.len() {
            return Err(VerifyError::Malformed(format!(
                "{} folds where the schedule has {}",
                proof.folds.len(),
                self.plan.folds.len()
            )));
        }
        let mut fs = self.preamble(context, commitment, point, value);
        let mut claim = Claim {
            point: point.to_vec(),
            value: *value,
        };
        let mut payload: &[u64] = &commitment.payload;
        for (h, fold_proof) in proof.folds.iter().enumerate() {
            claim = fold::verify(
                &self.ctx, &self.plan, h, &mut fs, payload, &claim, fold_proof,
            )?;
            payload = &fold_proof.next;
        }
        terminal::verify(
            &self.ctx,
            &self.plan,
            &mut fs,
            payload,
            &claim,
            &proof.terminal,
        )
    }
}

/// The degree $k = 4$ of $E$ over $\mathbb F_q$.
pub const EXTENSION_DEGREE: usize = DEGREE;

#[cfg(test)]
mod tests;
