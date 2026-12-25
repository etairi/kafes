//! The commitment ([`JindoPcs::commit`]) and the relaxed opening of honest commitments
//! ([`JindoPcs::open`]), the paper's Fig. 3 (`crate::pcs`, "Commitment").

use crate::arith::{SumSq, roots_at_most};
use crate::error::{Error, Result};
use crate::mask::LaneWords;
use crate::pcs::{
    Commitment, DOMAIN_COMMIT_BLINDERS, DOMAIN_COMMIT_RANDOMNESS, Hats, JindoPcs, Opening,
};
use crate::rns::{Eval, Poly};
use crate::zp::Fp;
use kafes_math::par::loops::*;
use kafes_sampling::ShakePrgLanes;

/// The sub-polynomials whose streams of randomness are squeezed together: eight, the states of
/// the widest Keccak kernel of kafes-simd (AVX-512F), so that the sub-polynomials of a
/// commitment form several groups for the threads.
const RANDOMNESS_LANES: usize = 8;
use num_bigint::BigUint;
use num_traits::Zero;
use rand::CryptoRng;

/// What one sub-polynomial's commitment gives, with the transforms of its entries and of its
/// $\hat{\mathbf t}$ in the bases of the aggregates if the set-up keeps them.
struct Sub {
    blinders: Vec<Fp>,
    r: Vec<Vec<i64>>,
    t_hat: Vec<Vec<i128>>,
    u_hat: Vec<Vec<i128>>,
    hats: Option<(Vec<Eval>, Vec<Eval>, Vec<Eval>)>,
}

impl JindoPcs {
    /// The entry $(j, k)$ of $\hat{\mathbf F}^*_i$, $j \le m_1$, for the $m_1 n_0 \gamma$
    /// coefficients `coeffs` of sub-polynomial $i$ and its $n_0 \gamma$ blinders: the encoding of
    /// the $\gamma$ slots of row $j$ and column $k$, or of the blinders of column $k$ for
    /// $j = m_1$, as integers.
    pub(crate) fn entry(&self, coeffs: &[Fp], blinders: &[Fp], j: usize, k: usize) -> Vec<i64> {
        let (_, m1, n0) = self.shape3();
        let g = self.params.slots();
        let slots = if j < m1 {
            &coeffs[(j * n0 + k) * g..(j * n0 + k + 1) * g]
        } else {
            &blinders[k * g..(k + 1) * g]
        };
        self.encoding
            .ecd(slots)
            .expect("gamma slots")
            .into_iter()
            .map(|x| x as i64)
            .collect()
    }

    /// The columns of $\hat{\mathbf F}^*_i$, $m_1 + 1$ entries each.
    pub(crate) fn columns(&self, coeffs: &[Fp], blinders: &[Fp]) -> Vec<Vec<Vec<i64>>> {
        let (_, m1, n0) = self.shape3();
        (0..n0)
            .map(|k| {
                (0..=m1)
                    .map(|j| self.entry(coeffs, blinders, j, k))
                    .collect()
            })
            .collect()
    }

    /// $\hat{\mathbf t} = \lfloor (\mathbf A \mathbf f + \mathbf B \mathbf r) / B_t \rceil$ for a
    /// column, as integers: the rounding of the centered representatives modulo $q$, which $q_o >
    /// 2 T_\infty$ makes their own centered representatives modulo $q_o$ (`crate::params`).
    pub(crate) fn inner_rounded(&self, f: &[Vec<i64>], r: &[Vec<i64>]) -> Result<Vec<Vec<i128>>> {
        let ring = &self.setup.ring_q;
        let f: Vec<Poly> = f.iter().map(|x| ring.from_i64(x)).collect::<Result<_>>()?;
        let r: Vec<Poly> = r.iter().map(|x| ring.from_i64(x)).collect::<Result<_>>()?;
        self.setup
            .inner(&f, &r)?
            .iter()
            .map(|t| ring.round_pow2_ints(t, self.params.choices().log_bt))
            .collect()
    }

    /// $\hat{\mathbf u} = \lfloor \mathbf D \hat{\mathbf t} / B_u \rceil$ for the integers
    /// $\hat{\mathbf t}$, with $\mathbf D \hat{\mathbf t}$ modulo $q_o$, as integers.
    pub(crate) fn outer_rounded(&self, t_hat: &[Vec<i128>]) -> Result<Vec<Vec<i128>>> {
        Ok(self.outer_rounded_evals(t_hat)?.0)
    }

    /// [`JindoPcs::outer_rounded`] and the transforms of $\hat{\mathbf t}$ in $\mathcal R_{q_o}$.
    fn outer_rounded_evals(&self, t_hat: &[Vec<i128>]) -> Result<(Vec<Vec<i128>>, Vec<Eval>)> {
        let ring = &self.setup.ring_qo;
        let t: Vec<Eval> = t_hat
            .iter()
            .map(|x| Ok(ring.ntt_owned(ring.from_i128(x)?)))
            .collect::<Result<_>>()?;
        let u = ring
            .mat_vec_sum_evals(&[(&self.setup.d, &t)])?
            .iter()
            .map(|u| ring.round_pow2_ints(u, self.params.choices().log_bu))
            .collect::<Result<_>>()?;
        Ok((u, t))
    }

    /// The transforms in $\mathcal R_q$ of the $m_1 + 1$ entries of column $k$ of
    /// $\hat{\mathbf F}^*_i$, for the coefficients and blinders of sub-polynomial $i$: each
    /// encoding written into `digits` and transformed from there.
    fn column_evals(
        &self,
        coeffs: &[Fp],
        blinders: &[Fp],
        k: usize,
        digits: &mut [u64],
    ) -> Result<Vec<Eval>> {
        let (_, m1, n0) = self.shape3();
        let g = self.params.slots();
        let ring = &self.setup.ring_q;
        (0..=m1)
            .map(|j| {
                let slots = if j < m1 {
                    &coeffs[(j * n0 + k) * g..(j * n0 + k + 1) * g]
                } else {
                    &blinders[k * g..(k + 1) * g]
                };
                self.encoding.ecd_into(slots, digits)?;
                ring.ntt_u64(digits)
            })
            .collect()
    }

    /// `src` into `dst`, each an element of the field, as [`JindoPcs::check_coefficients`]
    /// checks them.
    ///
    /// # Errors
    /// [`Error::Range`] for an element of another field.
    fn copy_checked(&self, src: &[Fp], dst: &mut [Fp]) -> Result<()> {
        let field = self.field();
        // One pass, which reads each coefficient once, without a branch per coefficient.
        let mut valid = true;
        for (d, a) in dst.iter_mut().zip(src) {
            valid &= field.is_valid(a);
            *d = *a;
        }
        if valid {
            Ok(())
        } else {
            Err(Error::Range(
                "a coefficient is not an element of the field".into(),
            ))
        }
    }

    /// The blinders and the randomness of the sub-polynomials, from the streams of the
    /// commitment's `key` (`crate::pcs`, "Randomness"): those of [`RANDOMNESS_LANES`] consecutive
    /// sub-polynomials squeezed together, each read in its order, the same draws as the
    /// streams' own.
    fn randomness(&self, key: &[u8; 32]) -> Result<Vec<(Vec<Fp>, Vec<i64>)>> {
        let c = self.params.choices();
        let (m0, _, n0) = self.shape3();
        let blinders = n0 * self.params.slots();
        let count = n0 * (c.nu + c.mu) * c.d;
        let groups = (0..m0.div_ceil(RANDOMNESS_LANES))
            .into_par_iter()
            .map(|group| {
                let first = group * RANDOMNESS_LANES;
                let indices: Vec<u64> = (first..m0.min(first + RANDOMNESS_LANES))
                    .map(|i| i as u64)
                    .collect();
                let g = LaneWords::new(ShakePrgLanes::new(key, DOMAIN_COMMIT_BLINDERS, &indices))
                    .field_elements(self.field(), blinders)?;
                let r = LaneWords::new(ShakePrgLanes::new(key, DOMAIN_COMMIT_RANDOMNESS, &indices))
                    .boxed(c.chi, count)?;
                Ok(g.into_iter().zip(r).collect::<Vec<_>>())
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(groups.into_iter().flatten().collect())
    }

    /// The commitment of a sub-polynomial with its blinders and randomness: column
    /// by column, the transforms of the encodings and of $\mathbf r_1$ in $\mathcal R_q$, their
    /// products with $\mathbf A$ and $\mathbf B'$, and the rounding, then the outer commitment.
    /// Where the set-up keeps the transforms of the aggregates, those of the first primes of $q$
    /// are kept, with those of $\mathbf r_2$ there and of $\hat{\mathbf t}$ in the first primes of
    /// $q_o$.
    fn commit_sub(&self, coeffs: &[Fp], blinders: Vec<Fp>, randomness: Vec<i64>) -> Result<Sub> {
        let c = self.params.choices();
        let d = c.d;
        let width = c.nu + c.mu;
        let r: Vec<Vec<i64>> = randomness.chunks_exact(d).map(<[i64]>::to_vec).collect();
        let (ring_q, ring_agg) = (&self.setup.ring_q, &self.setup.ring_agg);
        let keep = self.setup.cached;
        let (mut f_hats, mut r_hats) = (Vec::new(), Vec::new());
        let mut digits = vec![0u64; d];
        let mut t_hat = Vec::with_capacity(c.mu * c.n0);
        for k in 0..c.n0 {
            let f = self.column_evals(coeffs, &blinders, k, &mut digits)?;
            let rk = &r[k * width..(k + 1) * width];
            let r1 = rk[..c.nu]
                .iter()
                .map(|x| Ok(ring_q.ntt_owned(ring_q.from_i64(x)?)))
                .collect::<Result<Vec<Eval>>>()?;
            let r2 = rk[c.nu..]
                .iter()
                .map(|x| ring_q.from_i64(x))
                .collect::<Result<Vec<Poly>>>()?;
            for t in self.setup.inner_evals(&f, &r1, &r2)? {
                t_hat.push(ring_q.round_pow2_ints(&t, c.log_bt)?);
            }
            if keep {
                // The kept transforms, moved where the kept primes are all those of q.
                let count = ring_agg.len();
                f_hats.extend(f.into_iter().map(|x| ring_q.leading_owned(x, count)));
                r_hats.extend(r1.into_iter().map(|x| ring_q.leading_owned(x, count)));
                for x in &rk[c.nu..] {
                    r_hats.push(ring_agg.ntt_owned(ring_agg.from_i64(x)?));
                }
            }
        }
        let (u_hat, t_evals) = self.outer_rounded_evals(&t_hat)?;
        let hats = keep.then(|| {
            let (ring_qo, count) = (&self.setup.ring_qo, self.setup.ring_agg_t.len());
            let t_hats = t_evals.iter().map(|x| ring_qo.leading(x, count)).collect();
            (f_hats, r_hats, t_hats)
        });
        Ok(Sub {
            blinders,
            r,
            t_hat,
            u_hat,
            hats,
        })
    }

    /// Commits to a polynomial of $N$ coefficients (`crate::pcs`, "Commitment") with randomness
    /// from the cryptographic random source `rng` (`crate::pcs`, "Randomness"): the commitment
    /// and the opening that [`JindoPcs::prove`] takes. The commitment hides the polynomial only
    /// while that randomness is secret, so the source must be unpredictable to others and the
    /// opening kept private.
    ///
    /// # Errors
    /// [`Error::Shape`] for $N'$ coefficients other than $N$, [`Error::Range`] for an element of
    /// another field (found while the coefficients are copied, after the key is drawn), and
    /// sampling errors (none for a working PRG).
    pub fn commit<R: CryptoRng + ?Sized>(
        &self,
        coeffs: &[Fp],
        rng: &mut R,
    ) -> Result<(Commitment, Opening)> {
        self.check_len(coeffs)?;
        let mut key = [0u8; 32];
        rng.fill_bytes(&mut key);
        let (_, m1, n0) = self.shape3();
        let size = m1 * n0 * self.params.slots();
        let randomness = self.randomness(&key)?;
        // The opening's copy of the coefficients, written and checked sub-polynomial by
        // sub-polynomial, whose encoding then reads them from the caches.
        let mut copy = vec![Fp::ZERO; coeffs.len()];
        let subs = copy
            .par_chunks_mut(size)
            .zip(coeffs.par_chunks(size))
            .zip(randomness)
            .map(|((dst, src), (g, r))| {
                self.copy_checked(src, dst)?;
                self.commit_sub(dst, g, r)
            })
            .collect::<Result<Vec<Sub>>>()?;
        let mut opening = Opening {
            commitment: Commitment { u: Vec::new() },
            coeffs: copy,
            blinders: Vec::new(),
            r: Vec::new(),
            t_hat: Vec::new(),
            hats: self.setup.cached.then(|| Hats {
                digest: self.params.digest(),
                f: Vec::new(),
                r: Vec::new(),
                t: Vec::new(),
            }),
        };
        for sub in subs {
            opening.commitment.u.extend(sub.u_hat);
            opening.blinders.extend(sub.blinders);
            opening.r.extend(sub.r);
            opening.t_hat.extend(sub.t_hat);
            if let (Some(hats), Some((f, r, t))) = (opening.hats.as_mut(), sub.hats) {
                hats.f.extend(f);
                hats.r.extend(r);
                hats.t.extend(t);
            }
        }
        Ok((opening.commitment.clone(), opening))
    }

    /// The relaxed opening of the paper's Fig. 3 with $\mathbf c = 1$ and $\alpha = 1$, for
    /// tests: whether `commitment` opens to the polynomial of `coeffs` with the blinders, the
    /// randomness and $\hat{\mathbf t}$ of `opening`, within Theorem 3's bounds $B$ and $B_o$.
    /// For each sub-polynomial $i$, with $\hat{\mathbf F}^*_i$ the encodings of the coefficients
    /// and blinders:
    /// - $\mathrm{Dcd}$ of every entry of $\hat{\mathbf F}^*_i$ gives back its slots (step 7),
    /// - $\mathbf s_i = \mathbf D \hat{\mathbf t}_i - B_u \hat{\mathbf u}_i \bmod q_o$ and
    ///   $\lVert \mathbf s_i \rVert_2 + \lVert \hat{\mathbf t}_i \rVert_2 \le B_o$ (steps 3 and 4),
    /// - for each column, $\mathbf h_k = \mathbf A \hat{\mathbf f}^*_k + \mathbf B \mathbf r_k -
    ///   B_t \hat{\mathbf t}_k \bmod q$ and $\lVert \hat{\mathbf f}^*_k \rVert_2 + \lVert \mathbf
    ///   r_k \rVert_2 + \lVert \mathbf h_k \rVert_2 \le B$ (steps 5 and 6).
    ///
    /// The sums of norms are decided exactly, as the verifier's (`crate::pcs`, "Verifier").
    ///
    /// # Errors
    /// [`Error::Shape`] or [`Error::Range`] for inputs of the wrong shape or another field.
    pub fn open(&self, commitment: &Commitment, coeffs: &[Fp], opening: &Opening) -> Result<bool> {
        self.check_coefficients(coeffs)?;
        self.check_commitment(commitment)
            .map_err(|e| Error::Shape(format!("{e}")))?;
        let c = self.params.choices();
        let (m0, m1, n0) = self.shape3();
        let (d, g) = (c.d, self.params.slots());
        let width = c.nu + c.mu;
        if opening.blinders.len() != m0 * n0 * g
            || opening.r.len() != m0 * n0 * width
            || opening.r.iter().any(|x| x.len() != d)
            || opening.t_hat.len() != m0 * c.mu * n0
            || opening.t_hat.iter().any(|x| x.len() != d)
        {
            return Err(Error::Shape("an opening of other parameters".into()));
        }
        let field = self.field();
        if opening.blinders.iter().any(|x| !field.is_valid(x)) {
            return Err(Error::Range(
                "a blinder is not an element of the field".into(),
            ));
        }
        let (ring_q, ring_qo) = (&self.setup.ring_q, &self.setup.ring_qo);
        let bounds = self.params.bounds();
        let size = m1 * n0 * g;
        let bt = 1i128 << c.log_bt;
        let bu = 1i128 << c.log_bu;
        for i in 0..m0 {
            let f = &coeffs[i * size..(i + 1) * size];
            let blinders = &opening.blinders[i * n0 * g..(i + 1) * n0 * g];
            let t_hat = &opening.t_hat[i * c.mu * n0..(i + 1) * c.mu * n0];
            let u_hat = &commitment.u[i * c.kappa..(i + 1) * c.kappa];
            // Steps 3 and 4.
            let t_polys: Vec<Poly> = t_hat
                .iter()
                .map(|x| ring_qo.from_i128(x))
                .collect::<Result<_>>()?;
            let dt = ring_qo.mat_vec(&self.setup.d, &t_polys)?;
            let s = dt
                .iter()
                .zip(u_hat)
                .map(|(x, u)| Ok(ring_qo.sub(x, &ring_qo.scale(&ring_qo.from_i128(u)?, bu))))
                .collect::<Result<Vec<Poly>>>()?;
            let mut norm_t = SumSq::default();
            for t in t_hat {
                norm_t.add_i128(t);
            }
            if !roots_at_most(
                &ring_qo.norm2_sq_all(&s),
                &norm_t.value(),
                &BigUint::zero(),
                &bounds.commit_o,
            ) {
                return Ok(false);
            }
            // Steps 5 to 7.
            for (k, column) in self.columns(f, blinders).iter().enumerate() {
                for (j, entry) in column.iter().enumerate() {
                    let slots = if j < m1 {
                        &f[(j * n0 + k) * g..(j * n0 + k + 1) * g]
                    } else {
                        &blinders[k * g..(k + 1) * g]
                    };
                    if self.encoding.dcd(entry)? != slots {
                        return Ok(false);
                    }
                }
                let r = &opening.r[(i * n0 + k) * width..(i * n0 + k + 1) * width];
                let fq: Vec<Poly> = column
                    .iter()
                    .map(|x| ring_q.from_i64(x))
                    .collect::<Result<_>>()?;
                let rq: Vec<Poly> = r
                    .iter()
                    .map(|x| ring_q.from_i64(x))
                    .collect::<Result<_>>()?;
                let t = self.setup.inner(&fq, &rq)?;
                let h = t
                    .iter()
                    .enumerate()
                    .map(|(j, tj)| {
                        let rounded = ring_q.scale(&ring_q.from_i128(&t_hat[k * c.mu + j])?, bt);
                        Ok(ring_q.sub(tj, &rounded))
                    })
                    .collect::<Result<Vec<Poly>>>()?;
                let mut norm_f = SumSq::default();
                for x in column {
                    norm_f.add_i64(x);
                }
                let mut norm_r = SumSq::default();
                for x in r {
                    norm_r.add_i64(x);
                }
                if !roots_at_most(
                    &norm_f.value(),
                    &norm_r.value(),
                    &ring_q.norm2_sq_all(&h),
                    &bounds.commit,
                ) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}
