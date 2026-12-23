//! The prover of the evaluation proof, [`JindoPcs::prove`]: $\Pi_{\mathrm{Split}}$,
//! $\Pi_{\mathrm{Agg}}$ with its masks and attempts, and $\Pi_{\mathrm{Quad}}$ (`crate::pcs`).

use crate::arith::{
    SumSq, digits_acc, lift_i128, scalar_digits, sparse_acc_i64, sparse_acc_i128, sparse_acc_wide,
};
use crate::bits;
use crate::error::{Error, Result};
use crate::fs::{self, Fs};
use crate::pcs::{
    Commitment, DOMAIN_ATTEMPT, DOMAIN_MASK, DOMAIN_REJ, JindoPcs, Opening, Proof, Vectors, inner,
};
use crate::rej;
use crate::zp::Fp;
use kafes_math::par::prelude::*;
use kafes_sampling::ShakePrg;
use num_bigint::BigUint;
use rand::{CryptoRng, Rng};

/// The accepted attempt of $\Pi_{\mathrm{Agg}}$.
struct Aggregate {
    attempt: u16,
    mask_commitment: Vec<Vec<i128>>,
    mask_evaluation: Vec<Fp>,
    t_hat: Vec<Vec<i128>>,
    /// The masked $\hat{\mathbf F}^*$, entry $(j, k)$ at $k (m_1 + 1) + j$.
    f: Vec<Vec<i64>>,
    /// The masked $\mathbf R$, entry $(j, k)$ at $k (\nu + \mu) + j$.
    r: Vec<Vec<i64>>,
}

/// The key of an attempt (`crate::pcs`, "Randomness"): 32 bytes of the stream `(key,
/// DOMAIN_ATTEMPT ‖ digest, 0)` for the proof's key.
fn attempt_key(key: &[u8; 32], digest: &[u8; 32]) -> [u8; 32] {
    let mut domain = DOMAIN_ATTEMPT.to_vec();
    domain.extend_from_slice(digest);
    let mut out = [0u8; 32];
    ShakePrg::new(key, &domain, 0).fill_bytes(&mut out);
    out
}

impl JindoPcs {
    /// The transcript after the statement, which the prover and the verifier share
    /// ([`crate::fs`]).
    pub(crate) fn statement(
        &self,
        context: &[u8; 32],
        commitments: &[&Commitment],
        point: &[Fp],
        values: &[Fp],
    ) -> Fs {
        let field = self.field();
        let mut fs = Fs::new(context);
        fs.message(fs::LABEL_PARAMS, &self.params.digest());
        fs.message(fs::LABEL_SETUP, &self.setup.seed);
        fs.message(fs::LABEL_BATCH, &(commitments.len() as u64).to_le_bytes());
        for c in commitments {
            fs.message(fs::LABEL_COMMITMENT, &self.commitment_bytes_unchecked(c));
        }
        fs.fields(fs::LABEL_POINT, field, point);
        fs.fields(fs::LABEL_VALUES, field, values);
        fs
    }

    /// Check that an opening has the shape and the ranges of these parameters.
    fn check_opening(&self, opening: &Opening) -> Result<()> {
        self.check_coefficients(&opening.coeffs)?;
        self.check_commitment(&opening.commitment)
            .map_err(|e| Error::Shape(format!("{e}")))?;
        let c = self.params.choices();
        let (m0, _, n0) = self.shape3();
        let (d, g) = (c.d, self.params.slots());
        let width = c.nu + c.mu;
        let field = self.field();
        let t_range = self.params.ranges().t;
        if opening.blinders.len() != m0 * n0 * g
            || opening.blinders.iter().any(|x| !field.is_valid(x))
            || opening.r.len() != m0 * n0 * width
            || opening
                .r
                .iter()
                .any(|x| x.len() != d || x.iter().any(|y| y.unsigned_abs() > c.chi))
            || opening.t_hat.len() != m0 * c.mu * n0
            || opening
                .t_hat
                .iter()
                .any(|x| x.len() != d || x.iter().any(|y| y.unsigned_abs() > t_range))
        {
            return Err(Error::Shape("an opening of other parameters".into()));
        }
        Ok(())
    }

    /// $\sum_k w_{0,k} g_{k,\cdot} \in \mathbb F^\gamma$ for the $n_0 \gamma$ blinders of a
    /// sub-polynomial.
    fn blinder_sums(&self, blinders: &[Fp], v: &Vectors) -> Vec<Fp> {
        let field = self.field();
        let g = self.params.slots();
        let mut out = vec![field.zero(); g];
        for (k, w) in v.w0.iter().enumerate() {
            for (o, x) in out.iter_mut().zip(&blinders[k * g..(k + 1) * g]) {
                *o = field.add(o, &field.mul(w, x));
            }
        }
        out
    }

    /// Proves the values at `point` of the polynomials of the openings, a batch of $L' \le L$
    /// (`crate::pcs`, "Evaluation proof"): returns the values $f_\iota(\mathbf x)$ and the proof.
    /// `context` binds the proof to the caller's transcript, and the masks come from the
    /// cryptographic random source `rng` (`crate::pcs`, "Randomness"), whose output must stay
    /// secret: the masks hide the polynomials in the proof only while they are secret.
    ///
    /// # Errors
    /// [`Error::Shape`] or [`Error::Range`] for an empty or too large batch, a point of the wrong
    /// length or another field, or openings of other parameters. [`Error::Protocol`] if no
    /// attempt of $\Pi_{\mathrm{Agg}}$ is accepted within the maximum.
    pub fn prove<R: CryptoRng + ?Sized>(
        &self,
        openings: &[&Opening],
        point: &[Fp],
        context: &[u8; 32],
        rng: &mut R,
    ) -> Result<(Vec<Fp>, Proof)> {
        let c = self.params.choices();
        let batch = openings.len();
        if batch == 0 || batch > c.batch {
            return Err(Error::Shape(format!(
                "a batch of {batch} polynomials, not 1 to {}",
                c.batch
            )));
        }
        for opening in openings {
            self.check_opening(opening)?;
        }
        let field = self.field();
        let v = self.vectors(point)?;
        let (m0, m1, n0) = self.shape3();
        let g = self.params.slots();
        let size = m1 * n0 * g;
        let mut key = [0u8; 32];
        rng.fill_bytes(&mut key);

        // Pi_Split: the values, the blinded values, then x*, then the sub-evaluations.
        let mut values = Vec::with_capacity(batch);
        let mut blinded = Vec::with_capacity(batch);
        let mut parts = Vec::with_capacity(batch * m0);
        for opening in openings {
            let (mut y, mut y_g) = (field.zero(), field.zero());
            for i in 0..m0 {
                let a = self.row_sums(&opening.coeffs[i * size..(i + 1) * size], &v);
                let s = self.blinder_sums(&opening.blinders[i * n0 * g..(i + 1) * n0 * g], &v);
                y = field.add(&y, &field.mul(&v.v0[i], &inner(field, &a, &v.w1)));
                y_g = field.add(&y_g, &field.mul(&v.v0[i], &inner(field, &s, &v.w1)));
                parts.push((a, s));
            }
            values.push(y);
            blinded.push(y_g);
        }
        let commitments: Vec<&Commitment> = openings.iter().map(|o| &o.commitment).collect();
        let mut fs = self.statement(context, &commitments, point, &values);
        fs.fields(fs::LABEL_BLINDED, field, &blinded);
        let x_star = fs.nonzero(fs::LABEL_X_STAR, field)?;
        let sub_evaluations: Vec<Vec<Fp>> = parts
            .iter()
            .map(|(a, s)| {
                a.iter()
                    .zip(s)
                    .map(|(a, s)| field.add(a, &field.mul(&x_star, s)))
                    .collect()
            })
            .collect();
        fs.fields(fs::LABEL_SUB_EVALUATIONS, field, &sub_evaluations.concat());

        // Pi_Agg.
        let agg = self.aggregate(openings, &v, &x_star, &mut fs, &key)?;

        // Pi_Quad: t-hat and z, then c, then f and r.
        let r_ranges = self.params.ranges();
        let digits_v1: Vec<Vec<u64>> =
            v.v1.iter()
                .map(|x| scalar_digits(&self.encoding.ecd_scalar(x), g))
                .collect();
        let digits_x = scalar_digits(&self.encoding.ecd_scalar(&x_star), g);
        let d = c.d;
        let z: Vec<Vec<i128>> = (0..n0)
            .into_par_iter()
            .map(|k| {
                let mut acc = vec![0i128; d];
                for j in 0..=m1 {
                    let digits = if j < m1 { &digits_v1[j] } else { &digits_x };
                    digits_acc(&mut acc, digits, g, &agg.f[k * (m1 + 1) + j]);
                }
                acc
            })
            .collect();
        fs.message(
            fs::LABEL_T_HAT,
            &bits::pack(agg.t_hat.iter().flatten(), r_ranges.t_agg),
        );
        fs.message(fs::LABEL_Z, &bits::pack(z.iter().flatten(), r_ranges.z));
        let challenges = fs.challenges(fs::LABEL_C, n0, d, c.weight)?;
        let width = c.nu + c.mu;
        let respond = |rows: usize, entries: &[Vec<i64>]| -> Vec<Vec<i128>> {
            (0..rows)
                .into_par_iter()
                .map(|j| {
                    let mut acc = vec![0i128; d];
                    for (k, ck) in challenges.iter().enumerate() {
                        sparse_acc_wide(&mut acc, ck, &entries[k * rows + j]);
                    }
                    acc
                })
                .collect()
        };
        let f = respond(m1 + 1, &agg.f);
        let r = respond(width, &agg.r);
        let proof = Proof {
            attempt: agg.attempt,
            blinded,
            sub_evaluations,
            mask_commitment: agg.mask_commitment,
            mask_evaluation: agg.mask_evaluation,
            t_hat: agg.t_hat,
            z,
            f,
            r,
        };
        self.check_proof(&proof, batch)
            .map_err(|e| Error::Protocol(format!("the honest proof leaves its ranges: {e}")))?;
        Ok((values, proof))
    }

    /// The attempts of $\Pi_{\mathrm{Agg}}$ (`crate::pcs`, "Evaluation proof" and "Randomness")
    /// with the proof's `key`: the transcript `fs` gains the accepted attempt's counter and
    /// messages and $\alpha$.
    fn aggregate(
        &self,
        openings: &[&Opening],
        v: &Vectors,
        x_star: &Fp,
        fs: &mut Fs,
        key: &[u8; 32],
    ) -> Result<Aggregate> {
        let c = self.params.choices();
        let field = self.field();
        let (m0, m1, n0) = self.shape3();
        let (d, g) = (c.d, self.params.slots());
        let width = c.nu + c.mu;
        let size = m1 * n0 * g;
        let ranges = self.params.ranges();
        // The columns of every sub-polynomial's matrix, its randomness and its t-hat, at index
        // iota m0 + i.
        let encoded: Vec<Vec<Vec<i64>>> = openings
            .iter()
            .flat_map(|o| (0..m0).map(move |i| (o, i)))
            .collect::<Vec<_>>()
            .into_par_iter()
            .map(|(o, i)| {
                self.columns(
                    &o.coeffs[i * size..(i + 1) * size],
                    &o.blinders[i * n0 * g..(i + 1) * n0 * g],
                )
                .into_iter()
                .flatten()
                .collect()
            })
            .collect();
        let rs: Vec<&[Vec<i64>]> = openings
            .iter()
            .flat_map(|o| (0..m0).map(move |i| &o.r[i * n0 * width..(i + 1) * n0 * width]))
            .collect();
        let ts: Vec<&[Vec<i128>]> = openings
            .iter()
            .flat_map(|o| (0..m0).map(move |i| &o.t_hat[i * c.mu * n0..(i + 1) * c.mu * n0]))
            .collect();
        // The norms of Lemma 1 for a column of the mask: 2 sigma^2 n for n coefficients. An
        // attempt with a column above them restarts (`crate::pcs`, "Hiding", for what that costs).
        let sigma_sq = BigUint::from(c.sigma) * BigUint::from(c.sigma);
        let bound_f = &sigma_sq * BigUint::from(2 * (m1 + 1) * d);
        let bound_r = &sigma_sq * BigUint::from(2 * width * d);
        let elements = (m1 + 1) * n0 + width * n0;
        for attempt in 0..c.attempts {
            let attempt = attempt as u16;
            let mut fa = fs.clone();
            fa.attempt(attempt);
            let akey = attempt_key(key, &fa.digest());
            let masks = (0..elements)
                .into_par_iter()
                .map(|e| {
                    let mut prg = ShakePrg::new(&akey, DOMAIN_MASK, e as u64);
                    let mut x = vec![0i64; d];
                    self.gauss.fill(&mut prg, &mut x)?;
                    Ok(x)
                })
                .collect::<Result<Vec<Vec<i64>>>>()?;
            let (mf, mr) = masks.split_at((m1 + 1) * n0);
            let within = (0..n0).all(|k| {
                let mut f = SumSq::default();
                for x in &mf[k * (m1 + 1)..(k + 1) * (m1 + 1)] {
                    f.add_i64(x);
                }
                let mut r = SumSq::default();
                for x in &mr[k * width..(k + 1) * width] {
                    r.add_i64(x);
                }
                f.value() <= bound_f && r.value() <= bound_r
            });
            if !within {
                continue;
            }
            // The mask's commitment and evaluation.
            let t_mask = (0..n0)
                .into_par_iter()
                .map(|k| {
                    self.inner_rounded(
                        &mf[k * (m1 + 1)..(k + 1) * (m1 + 1)],
                        &mr[k * width..(k + 1) * width],
                    )
                })
                .collect::<Result<Vec<_>>>()?
                .concat();
            let u_mask = self.outer_rounded(&t_mask)?;
            let ring_qo = &self.setup.ring_qo;
            let mask_commitment = u_mask
                .iter()
                .map(|u| lift_i128(ring_qo, u))
                .collect::<Result<Vec<_>>>()?;
            let t_mask = t_mask
                .iter()
                .map(|t| lift_i128(ring_qo, t))
                .collect::<Result<Vec<_>>>()?;
            let mut mask_evaluation = vec![field.zero(); g];
            for k in 0..n0 {
                let mut column = vec![field.zero(); g];
                for j in 0..=m1 {
                    let coef = if j < m1 { &v.v1[j] } else { x_star };
                    let decoded = self.encoding.dcd(&mf[k * (m1 + 1) + j])?;
                    for (o, x) in column.iter_mut().zip(&decoded) {
                        *o = field.add(o, &field.mul(coef, x));
                    }
                }
                for (o, x) in mask_evaluation.iter_mut().zip(&column) {
                    *o = field.add(o, &field.mul(&v.w0[k], x));
                }
            }
            fa.message(
                fs::LABEL_MASK_COMMITMENT,
                &bits::pack(mask_commitment.iter().flatten(), ranges.u),
            );
            fa.fields(fs::LABEL_MASK_EVALUATION, field, &mask_evaluation);
            let alphas = fa.challenges(fs::LABEL_ALPHA, openings.len() * m0, d, c.weight)?;
            // The aggregates, without and with the mask.
            let aggregate = |entries: &[&[Vec<i64>]], count: usize| -> Vec<Vec<i64>> {
                (0..count)
                    .into_par_iter()
                    .map(|e| {
                        let mut acc = vec![0i64; d];
                        for (alpha, x) in alphas.iter().zip(entries) {
                            sparse_acc_i64(&mut acc, alpha, &x[e]);
                        }
                        acc
                    })
                    .collect()
            };
            let encoded_refs: Vec<&[Vec<i64>]> = encoded.iter().map(Vec::as_slice).collect();
            let vf = aggregate(&encoded_refs, (m1 + 1) * n0);
            let vr = aggregate(&rs, width * n0);
            let t_hat: Vec<Vec<i128>> = (0..c.mu * n0)
                .map(|e| {
                    let mut acc = t_mask[e].clone();
                    for (alpha, t) in alphas.iter().zip(&ts) {
                        sparse_acc_i128(&mut acc, alpha, &t[e]);
                    }
                    acc
                })
                .collect();
            // Rej on the stacked secret part against the stacked mask.
            let secret: Vec<&[i64]> = vf.iter().chain(&vr).map(Vec::as_slice).collect();
            let mask: Vec<&[i64]> = mf.iter().chain(mr).map(Vec::as_slice).collect();
            let (product, norm) = rej::inner_and_norm(&secret, &mask)?;
            let mut prg = ShakePrg::new(&akey, DOMAIN_REJ, 0);
            if !rej::accept(&mut prg, &product, &norm, c.sigma, c.log_m)? {
                continue;
            }
            let add = |a: &[Vec<i64>], b: &[Vec<i64>]| -> Vec<Vec<i64>> {
                a.iter()
                    .zip(b)
                    .map(|(x, y)| x.iter().zip(y).map(|(x, y)| x + y).collect())
                    .collect()
            };
            *fs = fa;
            return Ok(Aggregate {
                attempt,
                mask_commitment,
                mask_evaluation,
                t_hat,
                f: add(&vf, mf),
                r: add(&vr, mr),
            });
        }
        Err(Error::Protocol(format!(
            "no attempt of the aggregation was accepted in {}",
            c.attempts
        )))
    }
}
