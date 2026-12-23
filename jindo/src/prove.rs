//! The prover of the evaluation proof, [`JindoPcs::prove`]: $\Pi_{\mathrm{Split}}$,
//! $\Pi_{\mathrm{Agg}}$ with its masks and attempts, and $\Pi_{\mathrm{Quad}}$ (`crate::pcs`).

use crate::arith::{SumSq, dense, digits_acc, lift_i64, lift_i128, scalar_digits, sparse_acc_wide};
use crate::bits;
use crate::error::{Error, Result};
use crate::fs::{self, Fs};
use crate::pcs::{
    Commitment, DOMAIN_ATTEMPT, DOMAIN_MASK, DOMAIN_REJ, JindoPcs, Opening, Proof, Vectors, inner,
};
use crate::rej;
use crate::rns::{Eval, Prepared, Ring};
use crate::zp::Fp;
use core::convert::Infallible;
use kafes_math::par::prelude::*;
use kafes_sampling::{ShakePrg, ShakePrgLanes};
use num_bigint::BigUint;
use rand::{CryptoRng, Rng, TryRng};

/// The masks of an attempt whose streams are squeezed together, [`ShakePrgLanes`]' lanes: eight,
/// the states of the widest Keccak kernel of kafes-simd (AVX-512F, two of four with AVX2, four of
/// two with NEON).
const MASK_LANES: usize = 8;

/// The streams of a [`ShakePrgLanes`], each read in order as a [`ShakePrg`] of the same seed,
/// domain and index reads its own: a squeeze gives every stream its next block, which waits in
/// that stream's buffer until it is read.
struct LaneStreams {
    prg: ShakePrgLanes,
    buffers: Vec<Vec<u8>>,
    read: Vec<usize>,
    blocks: Vec<[u8; ShakePrgLanes::BLOCK]>,
}

impl LaneStreams {
    fn new(prg: ShakePrgLanes) -> Self {
        let lanes = prg.lanes();
        Self {
            prg,
            buffers: vec![Vec::new(); lanes],
            read: vec![0; lanes],
            blocks: vec![[0; ShakePrgLanes::BLOCK]; lanes],
        }
    }

    /// The next `dst.len()` bytes of stream `lane`.
    fn take(&mut self, lane: usize, dst: &mut [u8]) {
        let mut filled = 0;
        while filled < dst.len() {
            if self.read[lane] == self.buffers[lane].len() {
                self.prg.squeeze(&mut self.blocks);
                for ((buffer, read), block) in self
                    .buffers
                    .iter_mut()
                    .zip(self.read.iter_mut())
                    .zip(&self.blocks)
                {
                    // Drop what the stream has read, keep what it has not.
                    buffer.drain(..*read);
                    *read = 0;
                    buffer.extend_from_slice(block);
                }
            }
            let available = &self.buffers[lane][self.read[lane]..];
            let n = available.len().min(dst.len() - filled);
            dst[filled..filled + n].copy_from_slice(&available[..n]);
            self.read[lane] += n;
            filled += n;
        }
    }
}

/// One stream of [`LaneStreams`] as a random source, read as [`ShakePrg`] reads: `next_u64` the
/// next 8 bytes little-endian, `next_u32` the next 4, `fill_bytes` the next `dst.len()`.
struct Lane<'a> {
    streams: &'a mut LaneStreams,
    lane: usize,
}

impl TryRng for Lane<'_> {
    type Error = Infallible;

    fn try_next_u32(&mut self) -> core::result::Result<u32, Infallible> {
        let mut bytes = [0u8; 4];
        self.streams.take(self.lane, &mut bytes);
        Ok(u32::from_le_bytes(bytes))
    }

    fn try_next_u64(&mut self) -> core::result::Result<u64, Infallible> {
        let (buffer, read) = (
            &self.streams.buffers[self.lane],
            self.streams.read[self.lane],
        );
        if let Some(bytes) = buffer.get(read..read + 8) {
            let word = u64::from_le_bytes(bytes.try_into().expect("eight bytes"));
            self.streams.read[self.lane] += 8;
            return Ok(word);
        }
        let mut bytes = [0u8; 8];
        self.streams.take(self.lane, &mut bytes);
        Ok(u64::from_le_bytes(bytes))
    }

    fn try_fill_bytes(&mut self, dst: &mut [u8]) -> core::result::Result<(), Infallible> {
        self.streams.take(self.lane, dst);
        Ok(())
    }
}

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
    /// [`MASK_LANES`] consecutive elements squeezed together, each read in its order.
    fn masks(&self, akey: &[u8; 32], elements: usize) -> Result<Vec<Vec<i64>>> {
        let d = self.params.degree();
        let groups = (0..elements.div_ceil(MASK_LANES))
            .into_par_iter()
            .map(|group| {
                let first = group * MASK_LANES;
                let indices: Vec<u64> = (first..elements.min(first + MASK_LANES))
                    .map(|e| e as u64)
                    .collect();
                let mut streams = LaneStreams::new(ShakePrgLanes::new(akey, DOMAIN_MASK, &indices));
                let mut out = vec![vec![0i64; d]; indices.len()];
                // Coefficient by coefficient across the lanes, so that the buffers stay short.
                for t in 0..d {
                    for (lane, x) in out.iter_mut().enumerate() {
                        let mut source = Lane {
                            streams: &mut streams,
                            lane,
                        };
                        x[t] = self.gauss.sample(&mut source)?;
                    }
                }
                Ok(out)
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
        let (d, g) = (c.d, self.params.slots());
        let width = c.nu + c.mu;
        let size = m1 * n0 * g;
        let ranges = self.params.ranges();
        let (ring_agg, ring_agg_t) = (&self.setup.ring_agg, &self.setup.ring_agg_t);
        // The transforms of the columns of every sub-polynomial's matrix, its randomness and its
        // t-hat, at index iota m0 + i.
        let subs: Vec<(&Opening, usize)> = openings
            .iter()
            .flat_map(|o| (0..m0).map(move |i| (*o, i)))
            .collect();
        let f_hat = subs
            .par_iter()
            .map(|(o, i)| {
                self.columns(
                    &o.coeffs[i * size..(i + 1) * size],
                    &o.blinders[i * n0 * g..(i + 1) * n0 * g],
                )
                .iter()
                .flatten()
                .map(|x| Ok(ring_agg.ntt(&ring_agg.from_i64(x)?)))
                .collect::<Result<Vec<Eval>>>()
            })
            .collect::<Result<Vec<_>>>()?;
        let r_hat = subs
            .par_iter()
            .map(|(o, i)| {
                o.r[i * n0 * width..(i + 1) * n0 * width]
                    .iter()
                    .map(|x| Ok(ring_agg.ntt(&ring_agg.from_i64(x)?)))
                    .collect::<Result<Vec<Eval>>>()
            })
            .collect::<Result<Vec<_>>>()?;
        let t_hat_hat = subs
            .par_iter()
            .map(|(o, i)| {
                o.t_hat[i * c.mu * n0..(i + 1) * c.mu * n0]
                    .iter()
                    .map(|x| Ok(ring_agg_t.ntt(&ring_agg_t.from_i128(x)?)))
                    .collect::<Result<Vec<Eval>>>()
            })
            .collect::<Result<Vec<_>>>()?;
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
            // sum_k w0_k sum_j v1_j Dcd(mask entry (j, k)) = Dcd of sum_(k, j) w0_k v1_j (entry
            // (j, k)) with field coefficients, the decoding being linear.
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
            let aggregate = |hats: &[Vec<Eval>], count: usize| -> Result<Vec<Vec<i64>>> {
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
