//! The commitment ([`JindoPcs::commit`]) and the relaxed opening of honest commitments
//! ([`JindoPcs::open`]), the paper's Fig. 3 (`crate::pcs`, "Commitment").

use crate::arith::{SumSq, roots_at_most};
use crate::error::{Error, Result};
use crate::pcs::{Commitment, DOMAIN_COMMIT_BLINDERS, DOMAIN_COMMIT_RANDOMNESS, JindoPcs, Opening};
use crate::rns::Poly;
use crate::zp::Fp;
use kafes_math::par::prelude::*;
use kafes_sampling::ShakePrg;
use kafes_sampling::uniform::boxed;
use num_bigint::BigUint;
use num_traits::Zero;
use rand::CryptoRng;

/// What one sub-polynomial's commitment gives.
struct Sub {
    blinders: Vec<Fp>,
    r: Vec<Vec<i64>>,
    t_hat: Vec<Vec<i128>>,
    u_hat: Vec<Vec<i128>>,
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
        let ring = &self.setup.ring_qo;
        let t: Vec<Poly> = t_hat
            .iter()
            .map(|x| ring.from_i128(x))
            .collect::<Result<_>>()?;
        ring.mat_vec(&self.setup.d, &t)?
            .iter()
            .map(|u| ring.round_pow2_ints(u, self.params.choices().log_bu))
            .collect()
    }

    /// The commitment of sub-polynomial `i`, with the streams of the commitment's `key`.
    fn commit_sub(&self, coeffs: &[Fp], key: &[u8; 32], i: usize) -> Result<Sub> {
        let c = self.params.choices();
        let (d, g) = (c.d, self.params.slots());
        let field = self.field();
        let mut prg = ShakePrg::new(key, DOMAIN_COMMIT_BLINDERS, i as u64);
        let blinders = (0..c.n0 * g)
            .map(|_| field.random(&mut prg))
            .collect::<Result<Vec<Fp>>>()?;
        let mut prg = ShakePrg::new(key, DOMAIN_COMMIT_RANDOMNESS, i as u64);
        let width = c.nu + c.mu;
        let r: Vec<Vec<i64>> = boxed(&mut prg, c.chi, c.n0 * width * d)?
            .chunks_exact(d)
            .map(<[i64]>::to_vec)
            .collect();
        let columns = self.columns(coeffs, &blinders);
        let mut t_hat = Vec::with_capacity(c.mu * c.n0);
        for (k, column) in columns.iter().enumerate() {
            t_hat.extend(self.inner_rounded(column, &r[k * width..(k + 1) * width])?);
        }
        let u_hat = self.outer_rounded(&t_hat)?;
        Ok(Sub {
            blinders,
            r,
            t_hat,
            u_hat,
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
    /// another field, and sampling errors (none for a working PRG).
    pub fn commit<R: CryptoRng + ?Sized>(
        &self,
        coeffs: &[Fp],
        rng: &mut R,
    ) -> Result<(Commitment, Opening)> {
        self.check_coefficients(coeffs)?;
        let mut key = [0u8; 32];
        rng.fill_bytes(&mut key);
        let (m0, m1, n0) = self.shape3();
        let size = m1 * n0 * self.params.slots();
        let subs = (0..m0)
            .into_par_iter()
            .map(|i| self.commit_sub(&coeffs[i * size..(i + 1) * size], &key, i))
            .collect::<Result<Vec<Sub>>>()?;
        let mut opening = Opening {
            commitment: Commitment { u: Vec::new() },
            coeffs: coeffs.to_vec(),
            blinders: Vec::new(),
            r: Vec::new(),
            t_hat: Vec::new(),
        };
        for sub in subs {
            opening.commitment.u.extend(sub.u_hat);
            opening.blinders.extend(sub.blinders);
            opening.r.extend(sub.r);
            opening.t_hat.extend(sub.t_hat);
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
