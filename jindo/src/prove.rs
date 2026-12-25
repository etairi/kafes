//! The prover of the evaluation proof, [`JindoPcs::prove`]: $\Pi_{\mathrm{Split}}$,
//! $\Pi_{\mathrm{Agg}}$ with its masks and attempts, and $\Pi_{\mathrm{Quad}}$ (`crate::pcs`).

use crate::arith::{SumSq, dense, digits_acc, lift_i64, lift_i128, scalar_digits, sparse_combine};
use crate::bits;
use crate::error::{Error, Result};
use crate::fs::{self, Fs};
use crate::mask::LaneWords;
use crate::pcs::{
    Commitment, DOMAIN_ATTEMPT, DOMAIN_MASK, DOMAIN_REJ, Hats, JindoPcs, Opening, Proof, Vectors,
    inner,
};
use crate::rej;
use crate::rns::{Eval, Prepared, Ring};
use crate::zp::Fp;
use kafes_math::par::loops::*;
use kafes_sampling::{ShakePrg, ShakePrgLanes};
use num_bigint::BigUint;
use rand::{CryptoRng, Rng};

/// The masks of an attempt whose streams are squeezed together, [`ShakePrgLanes`]' lanes: 24,
/// which calls of the widest Keccak kernels of kafes-simd cover whole, three of the eight-state
/// kernel of AVX-512F, six of the four-state kernel of AVX2, eight of the three-state kernel of
/// AArch64 and twelve of the two-state ones. Each mask is that of its own stream, whatever the
/// lanes.
const MASK_LANES: usize = 24;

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
    /// The `elements` masks of an attempt of key `akey` (`crate::pcs`, "Randomness"): element $e$
    /// from kafes-sampling's `WideGaussian` on the stream `(akey, DOMAIN_MASK, e)`, the streams of
    /// [`MASK_LANES`] consecutive elements squeezed together, each read in its order, and the
    /// samples taken by [`crate::mask::MaskSampler`], which gives the same.
    fn masks(&self, akey: &[u8; 32], elements: usize) -> Result<Vec<Vec<i64>>> {
        let d = self.params.degree();
        let groups = (0..elements.div_ceil(MASK_LANES))
            .into_par_iter()
            .map(|group| {
                let first = group * MASK_LANES;
                let indices: Vec<u64> = (first..elements.min(first + MASK_LANES))
                    .map(|e| e as u64)
                    .collect();
                let mut words = LaneWords::new(ShakePrgLanes::new(akey, DOMAIN_MASK, &indices));
                self.mask.fill(&mut words, d)
            })
            .collect::<Result<Vec<Vec<Vec<i64>>>>>()?;
        Ok(groups.into_iter().flatten().collect())
    }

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

    /// Whether `opening` keeps the transforms of the aggregates for these parameters: then
    /// [`JindoPcs::commit`] made it with them, and its values lie in their ranges.
    fn has_hats(&self, opening: &Opening) -> bool {
        opening
            .hats
            .as_ref()
            .is_some_and(|h| self.setup.cached && h.digest == self.params.digest())
    }

    /// Check that an opening has the shape and the ranges of these parameters: its shape alone
    /// for an opening of [`JindoPcs::commit`] with them, which keeps their digest with its
    /// transforms (`crate::pcs::Hats`), and every value otherwise.
    fn check_opening(&self, opening: &Opening) -> Result<()> {
        if self.has_hats(opening) {
            let c = self.params.choices();
            let (m0, m1, n0) = self.shape3();
            let width = c.nu + c.mu;
            let hats = opening.hats.as_ref().expect("checked");
            if opening.coeffs.len() != self.params.len()
                || opening.blinders.len() != m0 * n0 * self.params.slots()
                || opening.r.len() != m0 * n0 * width
                || opening.t_hat.len() != m0 * c.mu * n0
                || opening.commitment.u.len() != m0 * c.kappa
                || hats.f.len() != m0 * n0 * (m1 + 1)
                || hats.r.len() != m0 * n0 * width
                || hats.t.len() != m0 * c.mu * n0
            {
                return Err(Error::Shape("an opening of other parameters".into()));
            }
            return Ok(());
        }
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
        let parts: Vec<(Vec<Fp>, Vec<Fp>)> = (0..batch * m0)
            .into_par_iter()
            .map(|e| {
                let (opening, i) = (openings[e / m0], e % m0);
                (
                    self.row_sums(&opening.coeffs[i * size..(i + 1) * size], &v),
                    self.blinder_sums(&opening.blinders[i * n0 * g..(i + 1) * n0 * g], &v),
                )
            })
            .collect();
        for subs in parts.chunks_exact(m0) {
            let (mut y, mut y_g) = (field.zero(), field.zero());
            for ((a, s), v0) in subs.iter().zip(&v.v0) {
                y = field.add(&y, &field.mul(v0, &inner(field, a, &v.w1)));
                y_g = field.add(&y_g, &field.mul(v0, &inner(field, s, &v.w1)));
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
                    let row: Vec<&[i64]> =
                        (0..n0).map(|k| entries[k * rows + j].as_slice()).collect();
                    sparse_combine(&challenges, &row)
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

    /// The transforms of the aggregates (`crate::pcs::Hats`) of an opening that does not keep
    /// them: the encodings of every sub-polynomial's columns, its randomness and its
    /// $\hat{\mathbf t}$, transformed in the bases `ring_agg` and `ring_agg_t` of the set-up.
    fn hats(&self, opening: &Opening) -> Result<Hats> {
        let (m0, m1, n0) = self.shape3();
        let g = self.params.slots();
        let size = m1 * n0 * g;
        let (ring_agg, ring_agg_t) = (&self.setup.ring_agg, &self.setup.ring_agg_t);
        let f = (0..m0)
            .into_par_iter()
            .map(|i| {
                self.columns(
                    &opening.coeffs[i * size..(i + 1) * size],
                    &opening.blinders[i * n0 * g..(i + 1) * n0 * g],
                )
                .iter()
                .flatten()
                .map(|x| Ok(ring_agg.ntt_owned(ring_agg.from_i64(x)?)))
                .collect::<Result<Vec<Eval>>>()
            })
            .collect::<Result<Vec<_>>>()?
            .concat();
        let r = opening
            .r
            .par_iter()
            .map(|x| Ok(ring_agg.ntt_owned(ring_agg.from_i64(x)?)))
            .collect::<Result<Vec<Eval>>>()?;
        let t = opening
            .t_hat
            .par_iter()
            .map(|x| Ok(ring_agg_t.ntt_owned(ring_agg_t.from_i128(x)?)))
            .collect::<Result<Vec<Eval>>>()?;
        Ok(Hats {
            digest: self.params.digest(),
            f,
            r,
            t,
        })
    }

    /// The attempts of $\Pi_{\mathrm{Agg}}$ (`crate::pcs`, "Evaluation proof" and "Randomness")
    /// with the proof's `key`: the transcript `fs` gains the accepted attempt's counter and
    /// messages and $\alpha$.
    ///
    /// The aggregates $\sum \alpha_{\iota,i} \hat{\mathbf F}^*_{\iota,i}$, $\sum \alpha_{\iota,i}
    /// \mathbf R_{\iota,i}$ and $\sum \alpha_{\iota,i} \hat{\mathbf t}_{\iota,i}$ are integer
    /// products, computed exactly in the bases `ring_agg` and `ring_agg_t` of the set-up, which
    /// cover their bounds: the transforms of the sub-polynomials' entries once per proof, and in
    /// each attempt those of $\alpha$, one sum of products per entry and its inverse transform.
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
        let d = c.d;
        let width = c.nu + c.mu;
        let ranges = self.params.ranges();
        let (ring_agg, ring_agg_t) = (&self.setup.ring_agg, &self.setup.ring_agg_t);
        // The transforms of the columns of every sub-polynomial's matrix, its randomness and its
        // t-hat, at index iota m0 + i: an opening's own, or computed here.
        let computed = openings
            .iter()
            .map(|o| {
                if self.has_hats(o) {
                    Ok(None)
                } else {
                    self.hats(o).map(Some)
                }
            })
            .collect::<Result<Vec<Option<Hats>>>>()?;
        let hats: Vec<&Hats> = openings
            .iter()
            .zip(&computed)
            .map(|(o, h)| h.as_ref().or(o.hats.as_ref()).expect("kept or computed"))
            .collect();
        let entries = (m1 + 1) * n0;
        let subs: Vec<(&Hats, usize)> = hats
            .iter()
            .flat_map(|h| (0..m0).map(move |i| (*h, i)))
            .collect();
        let f_hat: Vec<&[Eval]> = subs
            .iter()
            .map(|(h, i)| &h.f[i * entries..(i + 1) * entries])
            .collect();
        let r_hat: Vec<&[Eval]> = subs
            .iter()
            .map(|(h, i)| &h.r[i * n0 * width..(i + 1) * n0 * width])
            .collect();
        let t_hat_hat: Vec<&[Eval]> = subs
            .iter()
            .map(|(h, i)| &h.t[i * c.mu * n0..(i + 1) * c.mu * n0])
            .collect();
        // The norms of Lemma 1 for a column of the mask: 2 sigma^2 n for n coefficients. An
        // attempt with a column above them restarts (`crate::pcs`, "Hiding", for what that costs).
        let sigma_sq = BigUint::from(c.sigma) * BigUint::from(c.sigma);
        let bound_f = &sigma_sq * BigUint::from(2 * (m1 + 1) * d);
        let bound_r = &sigma_sq * BigUint::from(2 * width * d);
        let elements = (m1 + 1) * n0 + width * n0;
        // The factors of the decoded mask columns in the mask's evaluation: w0_k v1_j, and w0_k x*
        // for the blinding row.
        let factors: Vec<Fp> = (0..n0)
            .flat_map(|k| {
                (0..=m1).map(move |j| {
                    let coef = if j < m1 { &v.v1[j] } else { x_star };
                    field.mul(&v.w0[k], coef)
                })
            })
            .collect();
        for attempt in 0..c.attempts {
            let attempt = attempt as u16;
            let mut fa = fs.clone();
            fa.attempt(attempt);
            let akey = attempt_key(key, &fa.digest());
            let masks = self.masks(&akey, elements)?;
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
            let mask_commitment = self.outer_rounded(&t_mask)?;
            // sum_k w0_k sum_j v1_j Dcd(mask entry (j, k)), with x* for v1_j of the blinding row,
            // is Dcd of sum_(k, j) w0_k v1_j (entry (j, k)) with field coefficients, as the
            // decoding is linear.
            let columns: Vec<&[i64]> = mf.iter().map(Vec::as_slice).collect();
            let mask_evaluation = self
                .encoding
                .dcd_elements(&field.combine_i64(&factors, &columns));
            fa.message(
                fs::LABEL_MASK_COMMITMENT,
                &bits::pack(mask_commitment.iter().flatten(), ranges.u),
            );
            fa.fields(fs::LABEL_MASK_EVALUATION, field, &mask_evaluation);
            let alphas = fa.challenges(fs::LABEL_ALPHA, openings.len() * m0, d, c.weight)?;
            // The aggregates, without and with the mask.
            let prepared = |ring: &Ring| -> Result<Vec<Prepared>> {
                alphas
                    .iter()
                    .map(|a| Ok(ring.prepare(&ring.from_i64(&dense(a, d))?)))
                    .collect()
            };
            let (alpha_f, alpha_t) = (prepared(ring_agg)?, prepared(ring_agg_t)?);
            let aggregate = |hats: &[&[Eval]], count: usize| -> Result<Vec<Vec<i64>>> {
                (0..count)
                    .into_par_iter()
                    .map(|e| {
                        let pairs: Vec<(&Prepared, &Eval)> =
                            alpha_f.iter().zip(hats).map(|(a, h)| (a, &h[e])).collect();
                        lift_i64(ring_agg, &ring_agg.inner_prepared(&pairs))
                    })
                    .collect()
            };
            let vf = aggregate(&f_hat, (m1 + 1) * n0)?;
            let vr = aggregate(&r_hat, width * n0)?;
            let t_hat = (0..c.mu * n0)
                .into_par_iter()
                .map(|e| {
                    let pairs: Vec<(&Prepared, &Eval)> = alpha_t
                        .iter()
                        .zip(&t_hat_hat)
                        .map(|(a, h)| (a, &h[e]))
                        .collect();
                    let mut acc = lift_i128(ring_agg_t, &ring_agg_t.inner_prepared(&pairs))?;
                    for (a, x) in acc.iter_mut().zip(&t_mask[e]) {
                        *a += x;
                    }
                    Ok(acc)
                })
                .collect::<Result<Vec<Vec<i128>>>>()?;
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

#[cfg(test)]
mod tests {
    //! A proof does not depend on where the transforms of its aggregates come from: an opening's
    //! own, the prover's when the opening has none, or bases of 50-bit primes where the set-up
    //! keeps none.
    use super::*;
    use crate::params::{JindoParams, tests::toy};
    use crate::setup::Setup;
    use rand::SeedableRng;
    use rand_chacha::ChaCha20Rng;

    #[test]
    fn proofs_do_not_depend_on_the_kept_transforms() {
        let params = JindoParams::new(toy(4294967276, 8, 2)).unwrap();
        let seed = [1; 32];
        let pcs = JindoPcs::new(params.clone(), &seed).unwrap();
        assert!(pcs.setup.cached);
        let mut uncached = pcs.clone();
        uncached.setup = Setup::with_cache(&params, &seed, false).unwrap();
        assert!(!uncached.setup.cached);
        let field = pcs.field().clone();
        let n = params.len();
        let mut openings = Vec::new();
        let mut plain = Vec::new();
        for i in 0..2u64 {
            let coeffs: Vec<Fp> = (0..n as u64).map(|j| field.from_u64(7 * j + i)).collect();
            let (c, o) = pcs
                .commit(&coeffs, &mut ChaCha20Rng::seed_from_u64(i + 30))
                .unwrap();
            let (c2, o2) = uncached
                .commit(&coeffs, &mut ChaCha20Rng::seed_from_u64(i + 30))
                .unwrap();
            assert_eq!(c, c2);
            assert!(o.hats.is_some() && o2.hats.is_none());
            let mut stripped = o.clone();
            stripped.hats = None;
            assert_eq!(stripped, o2);
            openings.push(o);
            plain.push(o2);
        }
        let point: Vec<Fp> = (0..params.vars() as u64)
            .map(|j| field.from_u64(j + 3))
            .collect();
        let prove = |pcs: &JindoPcs, openings: &[Opening]| {
            let refs: Vec<&Opening> = openings.iter().collect();
            pcs.prove(&refs, &point, &[0; 32], &mut ChaCha20Rng::seed_from_u64(40))
                .unwrap()
        };
        let kept = prove(&pcs, &openings);
        assert_eq!(prove(&pcs, &plain), kept);
        assert_eq!(prove(&uncached, &plain), kept);
        assert_eq!(prove(&uncached, &openings), kept);
    }
}
