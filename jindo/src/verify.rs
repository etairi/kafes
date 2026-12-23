//! The verifier of the evaluation proof, [`JindoPcs::verify`] (`crate::pcs`, "Verifier").

use crate::arith::{SumSq, dense};
use crate::bits;
use crate::error::{Check, VerifyError};
use crate::fs;
use crate::pcs::{Commitment, JindoPcs, Proof, failed, inner};
use crate::rns::Poly;
use crate::zp::Fp;
use num_bigint::BigUint;

type Verdict = core::result::Result<(), VerifyError>;

/// The challenges of a proof: $x^*$, $\alpha$ and $\mathbf c$, each challenge of $\mathcal C$ as
/// its terms.
pub(crate) struct Coins {
    pub(crate) x_star: Fp,
    pub(crate) alphas: Vec<Vec<(usize, i8)>>,
    pub(crate) challenges: Vec<Vec<(usize, i8)>>,
}

impl JindoPcs {
    /// Verifies that the polynomials committed in `commitments`, a batch of $L' \le L$, take the
    /// `values` at `point`, with the proof `proof` made under `context` (`crate::pcs`,
    /// "Verifier"). It never panics on its inputs.
    ///
    /// # Errors
    /// [`VerifyError::Malformed`] for a statement or a proof of the wrong shape or out of range,
    /// [`VerifyError::Check`] naming the first check that fails.
    pub fn verify(
        &self,
        commitments: &[Commitment],
        point: &[Fp],
        values: &[Fp],
        proof: &Proof,
        context: &[u8; 32],
    ) -> Verdict {
        let c = self.params.choices();
        let batch = commitments.len();
        if batch == 0 || batch > c.batch {
            return Err(VerifyError::Malformed(format!(
                "a batch of {batch} polynomials, not 1 to {}",
                c.batch
            )));
        }
        for commitment in commitments {
            self.check_commitment(commitment)?;
        }
        self.check_field_elements("point", point, self.params.vars())?;
        self.check_field_elements("values", values, batch)?;
        self.check_proof(proof, batch)?;
        let coins = self.coins(commitments, point, values, proof, context)?;
        self.checks(commitments, point, values, proof, &coins)
    }

    /// The challenges of a proof, from the transcript of the statement and the proof's messages
    /// ([`crate::fs`]), for a statement and a proof of the right shapes and ranges.
    pub(crate) fn coins(
        &self,
        commitments: &[Commitment],
        point: &[Fp],
        values: &[Fp],
        proof: &Proof,
        context: &[u8; 32],
    ) -> core::result::Result<Coins, VerifyError> {
        let c = self.params.choices();
        let field = self.field();
        let (m0, _, n0) = self.shape3();
        let d = c.d;
        let ranges = self.params.ranges();
        let batch = commitments.len();
        let refs: Vec<&Commitment> = commitments.iter().collect();
        let mut fs = self.statement(context, &refs, point, values);
        fs.fields(fs::LABEL_BLINDED, field, &proof.blinded);
        let x_star = fs.nonzero(fs::LABEL_X_STAR, field)?;
        fs.fields(
            fs::LABEL_SUB_EVALUATIONS,
            field,
            &proof.sub_evaluations.concat(),
        );
        fs.attempt(proof.attempt);
        fs.message(
            fs::LABEL_MASK_COMMITMENT,
            &bits::pack(proof.mask_commitment.iter().flatten(), ranges.u),
        );
        fs.fields(fs::LABEL_MASK_EVALUATION, field, &proof.mask_evaluation);
        let alphas = fs.challenges(fs::LABEL_ALPHA, batch * m0, d, c.weight)?;
        fs.message(
            fs::LABEL_T_HAT,
            &bits::pack(proof.t_hat.iter().flatten(), ranges.t_agg),
        );
        fs.message(fs::LABEL_Z, &bits::pack(proof.z.iter().flatten(), ranges.z));
        let challenges = fs.challenges(fs::LABEL_C, n0, d, c.weight)?;
        Ok(Coins {
            x_star,
            alphas,
            challenges,
        })
    }

    /// The checks of the verifier (`crate::pcs`, "Verifier") on a statement and a proof of the
    /// right shapes and ranges, with the challenges `coins`.
    pub(crate) fn checks(
        &self,
        commitments: &[Commitment],
        point: &[Fp],
        values: &[Fp],
        proof: &Proof,
        coins: &Coins,
    ) -> Verdict {
        let c = self.params.choices();
        let field = self.field();
        let (m0, _, _) = self.shape3();
        let (d, g) = (c.d, self.params.slots());
        let Coins {
            x_star,
            alphas,
            challenges,
        } = coins;
        let v = self.vectors(point)?;

        // 1. The split check of every polynomial.
        for (iota, (y, y_g)) in values.iter().zip(&proof.blinded).enumerate() {
            let left = field.add(y, &field.mul(x_star, y_g));
            let right = (0..m0).fold(field.zero(), |acc, i| {
                let e = inner(field, &proof.sub_evaluations[iota * m0 + i], &v.w1);
                field.add(&acc, &field.mul(&v.v0[i], &e))
            });
            if left != right {
                return Err(failed(Check::Split { polynomial: iota }));
            }
        }

        // 2. h = A f + B r - B_t sum_k c_k t-hat_k mod q, and the norm of (f, r, h).
        let ring_q = &self.setup.ring_q;
        let to_q = |x: &[i128]| ring_q.from_i128(x);
        let f_q = proof
            .f
            .iter()
            .map(|x| to_q(x))
            .collect::<Result<Vec<Poly>, _>>()?;
        let r_q = proof
            .r
            .iter()
            .map(|x| to_q(x))
            .collect::<Result<Vec<Poly>, _>>()?;
        let mut h = self.setup.inner(&f_q, &r_q)?;
        let bt = 1i128 << c.log_bt;
        for (j, hj) in h.iter_mut().enumerate() {
            let mut sum = ring_q.zero();
            for (k, ck) in challenges.iter().enumerate() {
                let t = to_q(&proof.t_hat[k * c.mu + j])?;
                sum = ring_q.add(&sum, &ring_q.mul_sparse(&t, ck)?);
            }
            *hj = ring_q.sub(hj, &ring_q.scale(&sum, bt));
        }
        let mut norm = SumSq::default();
        for x in proof.f.iter().chain(&proof.r) {
            norm.add_i128(x);
        }
        let quad = &self.params.bounds().quad;
        if ring_q.norm2_sq_all(&h) + norm.value() > quad * quad {
            return Err(failed(Check::InnerNorm));
        }

        // 3. s = D t-hat - B_u u-hat mod q_o, and the norm of (s, t-hat).
        let ring_qo = &self.setup.ring_qo;
        let t_qo = proof
            .t_hat
            .iter()
            .map(|x| ring_qo.from_i128(x))
            .collect::<Result<Vec<Poly>, _>>()?;
        let mut s = ring_qo.mat_vec(&self.setup.d, &t_qo)?;
        let bu = 1i128 << c.log_bu;
        for (j, sj) in s.iter_mut().enumerate() {
            let mut u = ring_qo.from_i128(&proof.mask_commitment[j])?;
            for (alpha, commitment) in alphas.chunks_exact(m0).zip(commitments) {
                for (i, a) in alpha.iter().enumerate() {
                    let ui = ring_qo.from_i128(&commitment.u[i * c.kappa + j])?;
                    u = ring_qo.add(&u, &ring_qo.mul_sparse(&ui, a)?);
                }
            }
            *sj = ring_qo.sub(sj, &ring_qo.scale(&u, bu));
        }
        let mut norm = SumSq::default();
        for x in &proof.t_hat {
            norm.add_i128(x);
        }
        let quad_o = &self.params.bounds().quad_o;
        if ring_qo.norm2_sq_all(&s) + norm.value() > quad_o * quad_o {
            return Err(failed(Check::OuterNorm));
        }

        // 4. Line 9 over the integers, in a basis above twice both sides' bound.
        let ring = &self.setup.ring_exact;
        let bound: &BigUint = self.params.consistency_bound();
        let v1_hat =
            v.v1.iter()
                .chain(core::iter::once(x_star))
                .map(|x| ring.from_u64(&self.encoding.ecd_scalar(x)))
                .collect::<Result<Vec<Poly>, _>>()?;
        let f_exact = proof
            .f
            .iter()
            .map(|x| ring.from_i128(x))
            .collect::<Result<Vec<Poly>, _>>()?;
        let c_exact = challenges
            .iter()
            .map(|ck| ring.from_i64(&dense(ck, d)))
            .collect::<Result<Vec<Poly>, _>>()?;
        let z_exact = proof
            .z
            .iter()
            .map(|x| ring.from_i128(x))
            .collect::<Result<Vec<Poly>, _>>()?;
        if ring.exact_inner(&v1_hat, &f_exact, bound)?
            != ring.exact_inner(&c_exact, &z_exact, bound)?
        {
            return Err(failed(Check::Consistency));
        }

        // 5. Line 10 on the decodings: sum_k w0_k Dcd(z_k) = Dcd(y*).
        let mut left = vec![field.zero(); g];
        for (k, zk) in proof.z.iter().enumerate() {
            let decoded = self.encoding.dcd(zk)?;
            for (o, x) in left.iter_mut().zip(&decoded) {
                *o = field.add(o, &field.mul(&v.w0[k], x));
            }
        }
        let mut right = proof.mask_evaluation.clone();
        for (alpha, y) in alphas.iter().zip(&proof.sub_evaluations) {
            right = self
                .encoding
                .add(&right, &self.encoding.mul_sparse(y, alpha)?);
        }
        if left != right {
            return Err(failed(Check::QuadraticForm));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    //! The checks on an honest proof with its own challenges, each changed so that one check
    //! fails: line 9 is checked over the integers (a change of $\mathbf z$ by a multiple of $q$
    //! keeps it modulo $q$ but is rejected), line 10 rejects a changed mask evaluation, and the
    //! norms reject a changed response.
    use super::*;
    use crate::params::{JindoParams, tests::toy};

    fn honest() -> (JindoPcs, Vec<Commitment>, Vec<Fp>, Vec<Fp>, Proof) {
        let pcs =
            JindoPcs::new(JindoParams::new(toy(4294967276, 8, 2)).unwrap(), &[1; 32]).unwrap();
        let field = pcs.field().clone();
        let n = pcs.params().len();
        let mut openings = Vec::new();
        let mut commitments = Vec::new();
        for i in 0..2u64 {
            let coeffs: Vec<Fp> = (0..n as u64).map(|j| field.from_u64(j * j + i)).collect();
            let (c, o) = pcs.commit(&coeffs, &[i as u8 + 2; 32]).unwrap();
            commitments.push(c);
            openings.push(o);
        }
        let point: Vec<Fp> = (0..pcs.params().vars() as u64)
            .map(|j| field.from_u64(3 * j + 5))
            .collect();
        let refs: Vec<&crate::pcs::Opening> = openings.iter().collect();
        let (values, proof) = pcs.prove(&refs, &point, &[0; 32], &[9; 32]).unwrap();
        (pcs, commitments, point, values, proof)
    }

    #[test]
    fn each_check_fires_on_its_own() {
        let (pcs, commitments, point, values, proof) = honest();
        let coins = pcs
            .coins(&commitments, &point, &values, &proof, &[0; 32])
            .unwrap();
        let check = |p: &Proof| pcs.checks(&commitments, &point, &values, p, &coins);
        assert_eq!(check(&proof), Ok(()));
        let field = pcs.field();

        // z changed by q in one coefficient: line 9 still holds modulo q, not over the integers.
        let q = i128::try_from(pcs.params().q()).unwrap();
        let mut changed = proof.clone();
        changed.z[0][3] += q;
        let ring = &pcs.setup.ring_q;
        let v = pcs.vectors(&point).unwrap();
        let v1_hat: Vec<Poly> =
            v.v1.iter()
                .chain(core::iter::once(&coins.x_star))
                .map(|x| ring.from_u64(&pcs.encoding.ecd_scalar(x)).unwrap())
                .collect();
        let f: Vec<Poly> = changed
            .f
            .iter()
            .map(|x| ring.from_i128(x).unwrap())
            .collect();
        let c: Vec<Poly> = coins
            .challenges
            .iter()
            .map(|ck| ring.from_i64(&dense(ck, pcs.params().degree())).unwrap())
            .collect();
        let z: Vec<Poly> = changed
            .z
            .iter()
            .map(|x| ring.from_i128(x).unwrap())
            .collect();
        assert_eq!(
            ring.inner(&v1_hat, &f).unwrap(),
            ring.inner(&c, &z).unwrap()
        );
        assert_eq!(check(&changed), Err(VerifyError::Check(Check::Consistency)));

        // z changed by one: line 9.
        let mut changed = proof.clone();
        changed.z[1][0] -= 1;
        assert_eq!(check(&changed), Err(VerifyError::Check(Check::Consistency)));

        // The mask evaluation changed: line 10.
        let mut changed = proof.clone();
        changed.mask_evaluation[2] = field.add(&changed.mask_evaluation[2], &field.one());
        assert_eq!(
            check(&changed),
            Err(VerifyError::Check(Check::QuadraticForm))
        );

        // A response changed: the inner norm, as A f or B' r_1 moves by a uniform-looking element.
        let mut changed = proof.clone();
        changed.f[0][0] += 1;
        assert_eq!(check(&changed), Err(VerifyError::Check(Check::InnerNorm)));
        let mut changed = proof.clone();
        changed.r[0][5] -= 1;
        assert_eq!(check(&changed), Err(VerifyError::Check(Check::InnerNorm)));
        // The identity block r_2 of r (r = (r_1, r_2) for B = [B' | I]) enters h as it is: a
        // change of r_2 moves h by as much and verifies while the norm stays within the bound
        // (`crate::pcs`, "Limits"), a change of the size of the bound does not.
        let nu = pcs.params().choices().nu;
        let mut changed = proof.clone();
        changed.r[nu][5] -= 1;
        assert_eq!(check(&changed), Ok(()));
        let mut changed = proof.clone();
        changed.r[nu][5] += i128::try_from(&pcs.params().bounds().quad).unwrap();
        assert_eq!(check(&changed), Err(VerifyError::Check(Check::InnerNorm)));

        // A value changed: the split check of that polynomial.
        let mut values2 = values.clone();
        values2[1] = field.add(&values2[1], &field.one());
        assert_eq!(
            pcs.checks(&commitments, &point, &values2, &proof, &coins),
            Err(VerifyError::Check(Check::Split { polynomial: 1 }))
        );

        // A commitment changed far beyond the rounding: the outer norm.
        let mut commitments2 = commitments.clone();
        let range = pcs.params().ranges().u as i128;
        let x = &mut commitments2[0].u[0][7];
        *x = if *x > 0 { *x - range } else { *x + range };
        assert_eq!(
            pcs.checks(&commitments2, &point, &values, &proof, &coins),
            Err(VerifyError::Check(Check::OuterNorm))
        );
    }
}
