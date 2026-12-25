//! The verifier of the evaluation proof, [`JindoPcs::verify`] (`crate::pcs`, "Verifier").

use crate::arith::{
    SumSq, dense, digits_acc_wrapping, roots_at_most, scalar_digits, sparse_acc_wrapping,
};
use crate::bits;
use crate::error::{Check, VerifyError};
use crate::fs;
use crate::pcs::{Commitment, JindoPcs, Proof, failed, inner};
use crate::rns::Poly;
use crate::zp::Fp;
use num_bigint::BigUint;
use num_traits::Zero;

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

    /// $\mathbf h = \mathbf A \mathbf f^* + \mathbf B \mathbf r - B_t \sum_k c_k \hat{\mathbf t}_k
    /// \bmod q$ (line 5 of Fig. 7) for a proof of the right shapes and ranges and its challenges
    /// $\mathbf c$.
    pub(crate) fn residual(
        &self,
        proof: &Proof,
        challenges: &[Vec<(usize, i8)>],
    ) -> core::result::Result<Vec<Poly>, VerifyError> {
        let c = self.params.choices();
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
                ring_q.mul_sparse_acc(&mut sum, &t, ck)?;
            }
            *hj = ring_q.sub(hj, &ring_q.scale(&sum, bt));
        }
        Ok(h)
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

        // 2. h = A f + B r - B_t sum_k c_k t-hat_k mod q, and the Euclidean norms of f, r and h
        // sum to at most B-bar (line 7).
        let h = self.residual(proof, challenges)?;
        let mut norm_f = SumSq::default();
        for x in &proof.f {
            norm_f.add_i128(x);
        }
        let mut norm_r = SumSq::default();
        for x in &proof.r {
            norm_r.add_i128(x);
        }
        let norm_h = self.setup.ring_q.norm2_sq_all(&h);
        if !roots_at_most(
            &norm_f.value(),
            &norm_r.value(),
            &norm_h,
            &self.params.bounds().quad,
        ) {
            return Err(failed(Check::InnerNorm));
        }

        // 3. s = D t-hat - B_u u-hat mod q_o, and the norms of s and t-hat sum to at most
        // B-bar_o (line 8).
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
                    ring_qo.mul_sparse_acc(&mut u, &ui, a)?;
                }
            }
            *sj = ring_qo.sub(sj, &ring_qo.scale(&u, bu));
        }
        let mut norm_t = SumSq::default();
        for x in &proof.t_hat {
            norm_t.add_i128(x);
        }
        if !roots_at_most(
            &ring_qo.norm2_sq_all(&s),
            &norm_t.value(),
            &BigUint::zero(),
            &self.params.bounds().quad_o,
        ) {
            return Err(failed(Check::OuterNorm));
        }

        // 4. Line 9 over the integers: in i128 where both sides lie below 2^126 (their partial
        // sums too, so the arithmetic modulo 2^128 is exact), else in a basis above twice their
        // bound.
        let bound: &BigUint = self.params.consistency_bound();
        if bound.bits() <= 126 {
            let mut left = vec![0i128; d];
            for (x, f) in v.v1.iter().chain(core::iter::once(x_star)).zip(&proof.f) {
                let digits = scalar_digits(&self.encoding.ecd_scalar(x), g);
                digits_acc_wrapping(&mut left, &digits, g, f);
            }
            let mut right = vec![0i128; d];
            for (ck, zk) in challenges.iter().zip(&proof.z) {
                sparse_acc_wrapping(&mut right, ck, zk);
            }
            if left != right {
                return Err(failed(Check::Consistency));
            }
        } else {
            self.consistency_in_basis(proof, &v, x_star, challenges)?;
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

    /// Line 9 of Fig. 7 over the integers in the basis `ring_exact`, above twice the bound of both
    /// sides ([`crate::JindoParams::consistency_bound`]): exact products by the transforms.
    fn consistency_in_basis(
        &self,
        proof: &Proof,
        v: &crate::pcs::Vectors,
        x_star: &Fp,
        challenges: &[Vec<(usize, i8)>],
    ) -> Verdict {
        let d = self.params.degree();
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
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    //! The checks on an honest proof with its own challenges, each changed so that one check
    //! fails: line 9 is checked over the integers (a change of $\mathbf z$ by a multiple of $q$
    //! keeps it modulo $q$ but is rejected), line 10 rejects a changed mask evaluation, the norms
    //! reject a changed response, and line 7 bounds the sum of the norms, not the norm of the
    //! concatenation.
    use super::*;
    use crate::arith::lift_i128;
    use crate::params::{JindoParams, tests::toy};
    use rand::SeedableRng;
    use rand_chacha::ChaCha20Rng;

    fn honest() -> (JindoPcs, Vec<Commitment>, Vec<Fp>, Vec<Fp>, Proof) {
        let pcs =
            JindoPcs::new(JindoParams::new(toy(4294967276, 8, 2)).unwrap(), &[1; 32]).unwrap();
        let field = pcs.field().clone();
        let n = pcs.params().len();
        let mut openings = Vec::new();
        let mut commitments = Vec::new();
        for i in 0..2u64 {
            let coeffs: Vec<Fp> = (0..n as u64).map(|j| field.from_u64(j * j + i)).collect();
            let mut rng = ChaCha20Rng::seed_from_u64(i + 2);
            let (c, o) = pcs.commit(&coeffs, &mut rng).unwrap();
            commitments.push(c);
            openings.push(o);
        }
        let point: Vec<Fp> = (0..pcs.params().vars() as u64)
            .map(|j| field.from_u64(3 * j + 5))
            .collect();
        let refs: Vec<&crate::pcs::Opening> = openings.iter().collect();
        let mut rng = ChaCha20Rng::seed_from_u64(9);
        let (values, proof) = pcs.prove(&refs, &point, &[0; 32], &mut rng).unwrap();
        (pcs, commitments, point, values, proof)
    }

    /// The squared norm of integer ring elements.
    fn norm_sq(x: &[Vec<i128>]) -> BigUint {
        let mut s = SumSq::default();
        for e in x {
            s.add_i128(e);
        }
        s.value()
    }

    /// Line 7 bounds $\lVert \mathbf f^* \rVert_2 + \lVert \mathbf r \rVert_2 + \lVert \mathbf h
    /// \rVert_2$, as the paper's Fig. 7, not $\lVert (\mathbf f^*, \mathbf r, \mathbf h) \rVert_2$.
    /// A change $\delta$ of the identity block $\mathbf r_2$ of $\mathbf r$ moves $\mathbf h$ by
    /// $\delta$, so a prover can split $\mathbf h_0 = \mathbf A \mathbf f^* + \mathbf B' \mathbf
    /// r_1 - B_t \hat{\mathbf T} \mathbf c$ between them: with $\mathbf r_2 = -\lfloor \mathbf h_0
    /// / 2 \rfloor$, a bound on the concatenation would let $\lVert \mathbf h_0 \rVert_2$, which
    /// the Module-SIS argument of binding sees, reach $\sqrt 2 \bar B$. Here the honest proof's
    /// $\mathbf r_2$ becomes $\mathbf y - \lfloor \mathbf h_0 / 2 \rfloor$ for $\mathbf y$ of
    /// coefficients $\pm t$ with $2 t \sqrt{\mu d}$ a little above $\bar B$: the concatenation
    /// stays within $\bar B$, the sum does not, and the verifier rejects.
    #[test]
    fn line_7_bounds_the_sum_of_the_norms() {
        let (pcs, commitments, point, values, proof) = honest();
        let coins = pcs
            .coins(&commitments, &point, &values, &proof, &[0; 32])
            .unwrap();
        let ring = &pcs.setup.ring_q;
        let c = pcs.params().choices();
        let (nu, mu, d) = (c.nu, c.mu, c.d);
        let quad = &pcs.params().bounds().quad;
        let lift = |h: &[Poly]| -> Vec<Vec<i128>> {
            h.iter().map(|x| lift_i128(ring, x).unwrap()).collect()
        };
        let h = lift(&pcs.residual(&proof, &coins.challenges).unwrap());
        let h0: Vec<Vec<i128>> = h
            .iter()
            .zip(&proof.r[nu..])
            .map(|(h, r2)| h.iter().zip(r2).map(|(a, b)| a - b).collect())
            .collect();
        let root = BigUint::from(mu * d).sqrt();
        let t = i128::try_from(quad / (2u32 * &root) + 2u32).unwrap();
        let mut attacked = proof.clone();
        for (j, r2) in attacked.r[nu..].iter_mut().enumerate() {
            for (i, x) in r2.iter_mut().enumerate() {
                let y = if (i + j) % 2 == 0 { t } else { -t };
                *x = y - h0[j][i].div_euclid(2);
            }
        }
        // h moves by the change of r_2.
        let h1 = lift(&pcs.residual(&attacked, &coins.challenges).unwrap());
        for ((h1, h0), r2) in h1.iter().zip(&h0).zip(&attacked.r[nu..]) {
            for ((a, b), e) in h1.iter().zip(h0).zip(r2) {
                assert_eq!(*a, b + e);
            }
        }
        assert!(
            attacked
                .r
                .iter()
                .flatten()
                .all(|x| x.unsigned_abs() <= pcs.params().ranges().r)
        );
        let (f, r, h1) = (norm_sq(&attacked.f), norm_sq(&attacked.r), norm_sq(&h1));
        // The concatenation is within the bound, the sum is not.
        assert!(&f + &r + &h1 <= quad * quad);
        assert!(!roots_at_most(&f, &r, &h1, quad));
        let check = |p: &Proof| pcs.checks(&commitments, &point, &values, p, &coins);
        assert_eq!(check(&attacked), Err(VerifyError::Check(Check::InnerNorm)));
        assert_eq!(
            pcs.verify(&commitments, &point, &values, &attacked, &[0; 32]),
            Err(VerifyError::Check(Check::InnerNorm))
        );
    }

    /// Two evaluations of one commitment whose points have the same $\mathbf w_0$, here one point
    /// under two contexts and so two $x^*$, reveal the blinding $\sum_k w_{0,k} g_{i,k,\cdot}$ and
    /// with it $\mathrm{Dcd}(\hat y_i)$, which the coefficients determine beyond the value
    /// (`crate::pcs`, "Limits"). Under one context a second proof draws the same $x^*$ and shows the
    /// same sub-evaluations, so it reveals nothing new there.
    #[test]
    fn evaluations_with_one_w0_reveal_the_sub_evaluations() {
        let pcs =
            JindoPcs::new(JindoParams::new(toy(4294967276, 8, 1)).unwrap(), &[1; 32]).unwrap();
        let field = pcs.field().clone();
        let n = pcs.params().len();
        let coeffs: Vec<Fp> = (0..n as u64).map(|j| field.from_u64(7 * j + 1)).collect();
        let (commitment, opening) = pcs
            .commit(&coeffs, &mut ChaCha20Rng::seed_from_u64(20))
            .unwrap();
        let point: Vec<Fp> = (0..pcs.params().vars() as u64)
            .map(|j| field.from_u64(j + 11))
            .collect();
        let commitments = [commitment];
        let prove = |context: &[u8; 32], seed: u64| {
            let mut rng = ChaCha20Rng::seed_from_u64(seed);
            let (values, proof) = pcs.prove(&[&opening], &point, context, &mut rng).unwrap();
            let coins = pcs
                .coins(&commitments, &point, &values, &proof, context)
                .unwrap();
            (proof, coins.x_star)
        };
        let (p1, x1) = prove(&[0; 32], 21);
        let (p2, x2) = prove(&[0; 32], 22);
        assert_ne!(p1, p2);
        assert_eq!(x1, x2);
        assert_eq!(p1.sub_evaluations, p2.sub_evaluations);
        let (p3, x3) = prove(&[1; 32], 23);
        assert_ne!(x1, x3);
        let v = pcs.vectors(&point).unwrap();
        let (m0, m1, n0) = pcs.shape3();
        let size = m1 * n0 * pcs.params().slots();
        let inv = field.inv(&field.sub(&x1, &x3)).unwrap();
        for i in 0..m0 {
            let expected = pcs.row_sums(&coeffs[i * size..(i + 1) * size], &v);
            let recovered: Vec<Fp> = p1.sub_evaluations[i]
                .iter()
                .zip(&p3.sub_evaluations[i])
                .map(|(y1, y3)| {
                    let blinding = field.mul(&field.sub(y1, y3), &inv);
                    field.sub(y1, &field.mul(&x1, &blinding))
                })
                .collect();
            assert_eq!(recovered, expected);
        }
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
        // change of r_2 moves h by as much and verifies while the sum of the norms stays within
        // the bound (`crate::pcs`, "Limits"), a change of the size of the bound does not.
        let nu = pcs.params().choices().nu;
        let mut changed = proof.clone();
        changed.r[nu][5] -= 1;
        assert_eq!(check(&changed), Ok(()));
        let mut changed = proof.clone();
        changed.r[nu][5] += i128::try_from(&pcs.params().bounds().quad).unwrap();
        assert_eq!(check(&changed), Err(VerifyError::Check(Check::InnerNorm)));

        // Line 9 in the basis of exact products, as where the bound leaves i128: the honest proof
        // holds there, and a change of z by q or by one does not.
        assert!(pcs.params().consistency_bound().bits() <= 126);
        let v = pcs.vectors(&point).unwrap();
        let basis = |p: &Proof| pcs.consistency_in_basis(p, &v, &coins.x_star, &coins.challenges);
        assert_eq!(basis(&proof), Ok(()));
        let mut changed = proof.clone();
        changed.z[0][3] += q;
        assert_eq!(basis(&changed), Err(VerifyError::Check(Check::Consistency)));
        let mut changed = proof.clone();
        changed.z[1][0] -= 1;
        assert_eq!(basis(&changed), Err(VerifyError::Check(Check::Consistency)));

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
