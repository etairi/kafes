//! The polynomial commitment scheme: [`JindoPcs`], its [`Commitment`], [`Opening`] and [`Proof`].
//!
//! **Polynomials and points.** A committed polynomial is multilinear over $\mathbb F =
//! \mathbb Z_p$ in $D$ variables, given by its $N = 2^D$ coefficients: coefficient $i = \sum_k
//! i_k 2^k$ multiplies $\prod_k X_k^{i_k}$, so $X_0$ is the least significant bit of an index (the
//! paper's order, Fig. 3). A point is $\mathbf x \in \mathbb F^D$. With $N = m_0 m_1 n_0 n_1$,
//! coefficient $m_1 n_0 n_1 i + n_0 n_1 j + n_1 k + \ell$ is $f_{i,j,k,\ell}$ for sub-polynomial
//! $i < m_0$, row $j < m_1$, column $k < n_0$ and slot $\ell < n_1 = \gamma$, and the evaluation
//! vectors $\mathbf w_1, \mathbf w_0, \mathbf v_1, \mathbf v_0$ are the tensor products of the
//! pairs $(1, x_k)$ over the variables $X_0, \dots$ in that order of blocks, so that $f(\mathbf x)
//! = \sum f_{i,j,k,\ell}\, v_{0,i} v_{1,j} w_{0,k} w_{1,\ell}$ (paper, Section 2.3). A univariate
//! polynomial of degree below $N$ at $x$ is the point $x_k = x^{2^k}$.
//!
//! **Commitment** ([`JindoPcs::commit`], the paper's Fig. 3). Split: sub-polynomial $i$ gets
//! uniform blinders $g_{i,k,\ell} \in \mathbb F$. EcdToMat: its matrix $\hat{\mathbf F}^*_i \in
//! \mathcal R^{(m_1+1) \times n_0}$ has entry $(j, k)$ the encoding $\mathrm{Ecd}(f_{i,j,k,\cdot})$
//! of the $\gamma$ slots of row $j$ and column $k$, and the blinders' encodings
//! $\mathrm{Ecd}(g_{i,k,\cdot})$ in the last row. Com: with $\mathbf R_i \in \mathcal R^{(\nu +
//! \mu) \times n_0}$ of coefficients uniform on $[-B_\chi, B_\chi]$, column by column $\mathbf
//! t_k = \mathbf A \hat{\mathbf f}^*_k + \mathbf B \mathbf r_k \bmod q$ and $\hat{\mathbf t}_k =
//! \lfloor \mathbf t_k / B_t \rceil$, then $\hat{\mathbf u}_i = \lfloor \mathbf D (\hat{\mathbf
//! t}_0 \Vert \cdots \Vert \hat{\mathbf t}_{n_0-1}) / B_u \rceil$ with $\mathbf D \hat{\mathbf t}$
//! taken modulo $q_o$. Rounding takes the centered representative and rounds ties down
//! (`crate::rns`). The commitment is $(\hat{\mathbf u}_i)_{i<m_0}$, $m_0 \kappa$ ring elements.
//!
//! **Evaluation proof** ([`JindoPcs::prove`], [`JindoPcs::verify`]) of $L' \le L$ committed
//! polynomials at one point (the paper's Figs. 5 to 7, batched as its Appendix C), in the order
//! of [`crate::fs`]:
//! 1. $\Pi_{\mathrm{Split}}$: the prover sends $y_g = \sum_i g_i(\mathbf x) v_{0,i}$ per
//!    polynomial, receives $x^* \in \mathbb F^\times$, and sends $\mathrm{Dcd}(\hat y^*_{\iota,i})
//!    = \sum_k w_{0,k} (\sum_j v_{1,j} f_{\iota,i,j,k,\cdot} + x^* g_{\iota,i,k,\cdot}) \in \mathbb
//!    F^\gamma$, the decoding of $\hat{\mathbf v}_1^{*\top} \hat{\mathbf F}^*_{\iota,i} \hat{\mathbf
//!    w}_0$.
//! 2. $\Pi_{\mathrm{Agg}}$, in attempts $a = 0, 1, \dots$ up to the maximum: masks $\hat{\mathbf
//!    F}^*_{m_0}, \mathbf R_{m_0}$ of coefficients from $D_\sigma$, their commitment
//!    $\hat{\mathbf u}_{m_0}$ and evaluation $\hat y^*_{m_0}$, the challenges $\alpha \in
//!    \mathcal C^{L' m_0}$, the aggregates $\hat{\mathbf F}^* = \sum \alpha_{\iota,i}
//!    \hat{\mathbf F}^*_{\iota,i} + \hat{\mathbf F}^*_{m_0}$, $\mathbf R$ and $\hat{\mathbf t}$
//!    likewise, and the exact rejection $\mathsf{Rej}$ (Fig. 1, `crate::rej`) of
//!    $(\hat{\mathbf F}^*, \mathbf R)$ against $(\sum \alpha \hat{\mathbf F}^*_{\iota,i}, \sum
//!    \alpha \mathbf R_{\iota,i})$. A rejected attempt leaves nothing in the proof but the index of
//!    the accepted one.
//! 3. $\Pi_{\mathrm{Quad}}$: the prover sends $\hat{\mathbf t}$ and $\mathbf z^\top =
//!    \hat{\mathbf v}_1^{*\top} \hat{\mathbf F}^*$, receives $\mathbf c \in \mathcal C^{n_0}$, and
//!    sends $\mathbf f^* = \hat{\mathbf F}^* \mathbf c$ and $\mathbf r = \mathbf R \mathbf c$, all
//!    over the integers.
//!
//! **Verifier** ([`JindoPcs::verify`]), after the checks of shape and range of the statement and
//! the proof and the transcript, in this order ([`Check`]):
//! 1. $y_\iota + x^* y_{g,\iota} = \sum_i \langle \mathrm{Dcd}(\hat y^*_{\iota,i}), \mathbf w_1
//!    \rangle v_{0,i}$ for every polynomial,
//! 2. $\lVert \mathbf f^* \rVert_2 + \lVert \mathbf r \rVert_2 + \lVert \mathbf h \rVert_2 \le
//!    \bar B$ for $\mathbf h = \mathbf A \mathbf f^* + \mathbf B \mathbf r - B_t \sum_k c_k
//!    \hat{\mathbf t}_k \bmod q$ (lines 5 and 7 of Fig. 7),
//! 3. $\lVert \mathbf s \rVert_2 + \lVert \hat{\mathbf t} \rVert_2 \le \bar B_o$ for $\mathbf s =
//!    \mathbf D \hat{\mathbf t} - B_u \hat{\mathbf u} \bmod q_o$, $\hat{\mathbf u} = \sum
//!    \alpha_{\iota,i} \hat{\mathbf u}_{\iota,i} + \hat{\mathbf u}_{m_0}$ (lines 6 and 8),
//! 4. $\sum_j \mathrm{Ecd}(v_{1,j}) f^*_j + \mathrm{Ecd}(x^*) f^*_{m_1} = \sum_k c_k z_k$ exactly
//!    in $\mathcal R$, by an exact product in a basis of NTT primes above twice the bound of both
//!    sides ([`crate::JindoParams::consistency_bound`]),
//! 5. $\sum_k w_{0,k} \mathrm{Dcd}(z_k) = \mathrm{Dcd}(\hat y^*)$ for $\hat y^* = \sum
//!    \alpha_{\iota,i} \hat y^*_{\iota,i} + \hat y^*_{m_0}$ in $\mathbb Z_p\[X\]/(X^\gamma - b)$.
//!
//! Checks 2 and 3 bound sums of Euclidean norms, as the paper's Fig. 7, decided exactly from the
//! squared norms, which are integers, by squaring both sides (no square root is computed). The
//! Module-SIS bounds of binding ([`crate::Bounds::sis_inner`]) need the sums: a bound on the norm
//! of the concatenation $(\mathbf f^*, \mathbf r, \mathbf h)$ would let a prover move half of
//! $\mathbf h$ into the identity block of $\mathbf r$ and gain a factor $\sqrt 2$
//! (`crate::params`).
//!
//! **Randomness.** [`JindoPcs::commit`] and [`JindoPcs::prove`] take a cryptographic random
//! source, a `rand::CryptoRng` such as `rand::rng()`, whose output must be secret and
//! unpredictable: the blinders and the randomness of a commitment hide the polynomial, and the
//! masks of a proof hide it in the proof. A generator seeded with a known value, as the tests use,
//! hides nothing. Each call draws a 32-byte key from the source. A commitment draws the blinders
//! of sub-polynomial $i$ with the field's uniform sampler from the stream `(key,
//! DOMAIN_COMMIT_BLINDERS, i)` and its $\mathbf R_i$ with kafes-sampling's `uniform::boxed` from
//! `(key, DOMAIN_COMMIT_RANDOMNESS, i)`, each stream kafes-sampling's `ShakePrg` on the key, the
//! domain and the index. Attempt $a$ of a proof keys its streams with 32 bytes of the stream
//! `(key, DOMAIN_ATTEMPT ‖ digest, 0)`, where `digest` is the transcript's state after the
//! attempt counter, so that the masks differ from one statement and attempt to the next even if
//! the source repeats a key: mask element $e$ (the entries of $\hat{\mathbf F}^*_{m_0}$ column by
//! column, then those of $\mathbf R_{m_0}$) comes from kafes-sampling's `WideGaussian` on the
//! stream `(attempt key, DOMAIN_MASK, e)`, and the coins of $\mathsf{Rej}$ from `(attempt key,
//! DOMAIN_REJ, 0)`.
//!
//! **Hiding.** The paper proves the commitments hiding under Module-LWE of rank $\nu$ (its Theorem
//! 2) and its interactive evaluation protocol evaluation hiding for one evaluation (Definition 10,
//! Theorem 7), with exact $D_\sigma$ masks. A level ([`crate::security`]) asks Module-LWE of rank
//! $\nu$ at its cost, and these statistical errors of a proof, for $A$ attempts, at most
//! $2^{-\lambda}$ in all ([`crate::JindoParams::hiding_error_bits`]). The paper counts only the
//! rejection sampling's:
//! - the masks come from `WideGaussian`, within $2^{-186.5}$ of $D_\sigma$ per coefficient
//!   (kafes-sampling), so a proof's masks are within $A (m_1 + 1 + \mu + \nu) n_0 d \cdot
//!   2^{-186.5}$ of exact ones,
//! - an attempt whose mask has a column above its norm of Lemma 1 restarts ("Deviations"), which
//!   conditions the masks: at most $A n_0 \lbrack (2/e)^{(m_1+1)d/2} + (2/e)^{(\mu+\nu)d/2}
//!   \rbrack$, which is $2^{-22.3}$ at the tests' smallest set ($d = 64$, $m_1 = 2$, $\mu = \nu =
//!   1$, $n_0 = 2$, 32 attempts) and below $2^{-400}$ from $d = 1024$, and which
//!   [`crate::JindoParams::restart_error_bits`] bounds in whole bits (21 for that set),
//! - $\mathsf{Rej}$ leaves the accepted aggregate within $\epsilon/M$ of the product of its
//!   secret part's distribution and $D_\sigma$, and accepts with a probability between $(1 -
//!   \epsilon)/M$ and $1/M$ whatever the secret, so the index of the accepted attempt, which the
//!   proof carries, adds at most $A \epsilon$. Here $\epsilon = 2 e^{-98} \approx 2^{-140.4}$, the
//!   probability that $\lvert \langle \mathbf v, \mathbf r \rangle \rvert$ exceeds $14 \sigma
//!   \lVert \mathbf v \rVert$, which the proof of Lemma 2.14 of Lyubashevsky, Nguyen and Plançon
//!   (ePrint 2022/284) gives for the tail parameter 14 of the relation of $\sigma$ and $M$, and
//!   which the lemma and the paper's Lemma 2 state as $2^{-128}$ ([`crate::security`]).
//!
//! **Encodings** ([`JindoPcs::commitment_to_bytes`], [`JindoPcs::proof_to_bytes`]). A field
//! element is its canonical bytes (`Zp::to_bytes`). The integers are packed by groups, each value
//! $x$ of range $B$ written as $x + B$ in the bit length of $2B$ bits, least significant first,
//! each group padded with zero bits to a byte ([`crate::Ranges`] gives the ranges):
//! - commitment: the version byte [`VERSION`], then the $m_0 \kappa d$ coefficients of
//!   $\hat{\mathbf u}$ (range [`crate::Ranges::u`]),
//! - proof: [`VERSION`], $L'$ and the attempt in two bytes each, little-endian, the $L'$ values
//!   $y_g$, the $L' m_0 \gamma$ sub-evaluations, the $\gamma$ elements of the mask's evaluation,
//!   then the groups $\hat{\mathbf u}_{m_0}$, $\hat{\mathbf t}$, $\mathbf z$, $\mathbf f^*$ and
//!   $\mathbf r$.
//!
//! The decoders reject any other version or length, a batch of 0 or above $L$, an attempt at or
//! above the maximum, a field element not below $p$, a packed value above its range and non-zero
//! padding, so every commitment and proof has exactly one encoding.
//!
//! **Deviations** from the paper's reference implementation (ringo-snark), all toward the paper:
//! line 9 of Fig. 7 is checked exactly over the integers, not modulo $q$, and $\mathbf z$ is
//! range-checked, $\hat{\mathbf t}$ is absorbed before $\mathbf c$, $x^*$ is never 0, the
//! challenges are uniform of weight exactly $w$, the masks are exact $D_\sigma$ and
//! $\mathsf{Rej}$ is exact, $\Pi_{\mathrm{Agg}}$ has a bounded number of attempts whose counter
//! enters the transcript, and lines 7 and 8 bound the sums of the norms, where the reference
//! bounds the norms of the concatenations. And from the paper: an attempt whose mask has a column
//! above the norm of Lemma 1 ($\sigma \sqrt{2 n}$ for $n$ coefficients), an event independent of
//! the secrets and of probability below $(2/e)^{n/2}$, is restarted, so that honest proofs always
//! meet $\bar B$, at the cost of a statistical error of hiding ("Hiding").
//!
//! **Limits.** The paper's evaluation hiding covers one evaluation of each commitment. An
//! evaluation reveals, for each sub-polynomial $i$ of a commitment, $\mathrm{Dcd}(\hat y^*_i) =
//! \mathrm{Dcd}(\hat y_i) + x^* \sum_k w_{0,k} g_{i,k,\cdot}$, blinded by $x^* \mathbf
//! w_0^\top \mathbf G_i$ for the uniform blinders $\mathbf G_i \in \mathbb F^{n_0 \times \gamma}$.
//! Over several evaluations of one commitment these blindings are uniform and independent exactly
//! when the vectors $\mathbf w_0$ of the evaluations are linearly independent. So at most $n_0$
//! evaluations of one commitment keep it hidden, at points whose $\mathbf w_0$ (a function of the
//! $\log_2 n_0$ coordinates after the first $\log_2 \gamma$) are linearly independent, and only
//! one if $n_0 = 1$, where $\mathbf w_0 = (1)$ at every point. Beyond that, a combination of the
//! revealed values cancels the blinders and reveals the same combination of the
//! $\mathrm{Dcd}(\hat y_i)$, which tell more about the coefficients than the values do. Proving the
//! same statement again under the same context draws the same $x^*$ and reveals the same values,
//! so it is not a new evaluation, but under another context it is.
//!
//! And the last message is malleable, as in the paper: the identity block $\mathbf r_2$ of
//! $\mathbf r = (\mathbf r_1, \mathbf r_2)$, for $\mathbf B = [\mathbf B' \mid \mathbf I_\mu]$,
//! enters $\mathbf h$ as it is, so anyone can move $\mathbf r_2$ by a short $\delta$ without the
//! witness, which moves $\mathbf h$ by $\delta$, and the proof still verifies while the sum of the
//! norms of line 7 stays within $\bar B$. Knowledge soundness is unaffected, as extraction sees
//! only $\mathbf r_2 - \mathbf h$, which the change keeps, but a statement has many proofs, so a
//! proof is unfit as an identifier (the crate's `docs/security.md` describes a variant without
//! $\mathbf r_2$).

use crate::bits;
use crate::celpc::Encoding;
use crate::error::{Check, Error, Result, VerifyError};
use crate::mask::MaskSampler;
use crate::params::JindoParams;
use crate::rns::Eval;
use crate::setup::Setup;
use crate::zp::{Fp, Zp};

/// The version of the encodings, their first byte.
pub const VERSION: u8 = 1;

/// The PRG domain of the blinders of a commitment (index: the sub-polynomial).
pub const DOMAIN_COMMIT_BLINDERS: &[u8] = b"kafes-jindo/v1/commit/blinders";
/// The PRG domain of the randomness $\mathbf R_i$ of a commitment (index: the sub-polynomial).
pub const DOMAIN_COMMIT_RANDOMNESS: &[u8] = b"kafes-jindo/v1/commit/randomness";
/// The PRG domain of the key of an attempt, followed by the transcript's state.
pub const DOMAIN_ATTEMPT: &[u8] = b"kafes-jindo/v1/prove/attempt/";
/// The PRG domain of the masks of an attempt (index: the mask's ring element).
pub const DOMAIN_MASK: &[u8] = b"kafes-jindo/v1/prove/mask";
/// The PRG domain of the coins of $\mathsf{Rej}$ (index 0).
pub const DOMAIN_REJ: &[u8] = b"kafes-jindo/v1/prove/rej";

/// A commitment $(\hat{\mathbf u}_i)_{i<m_0}$: $m_0 \kappa$ ring elements, $\hat{\mathbf u}_i$ at
/// entries $i \kappa$ to $i \kappa + \kappa - 1$, each $d$ centered integer coefficients.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Commitment {
    /// The coefficients of $\hat{\mathbf u}$.
    pub u: Vec<Vec<i128>>,
}

/// What the prover keeps of a commitment: the coefficients, the blinders, the randomness and
/// $\hat{\mathbf t}$ of every sub-polynomial, the commitment, and the transforms that the
/// aggregates of a proof take.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Opening {
    pub(crate) commitment: Commitment,
    pub(crate) coeffs: Vec<Fp>,
    /// $g_{i,k,\ell}$ at $i n_0 \gamma + k \gamma + \ell$.
    pub(crate) blinders: Vec<Fp>,
    /// $\mathbf R_i$ column $k$ row $j$ at $(i n_0 + k)(\nu + \mu) + j$, $\mathbf r_1$ first.
    pub(crate) r: Vec<Vec<i64>>,
    /// $\hat{\mathbf t}_i$ column $k$ row $j$ at $i \mu n_0 + k \mu + j$.
    pub(crate) t_hat: Vec<Vec<i128>>,
    /// The transforms of the aggregates, where the set-up's bases are first primes of the moduli
    /// (`crate::setup::Setup::cached`).
    pub(crate) hats: Option<Hats>,
}

/// The transforms that the aggregates of $\Pi_{\mathrm{Agg}}$ take (`crate::prove`), which a
/// commitment computes for its own products and keeps: the entries of $\hat{\mathbf F}^*_i$ and
/// $\mathbf R_i$ modulo the primes of the set-up's `ring_agg`, the first primes of $q$, and
/// $\hat{\mathbf t}_i$ modulo those of `ring_agg_t`, the first primes of $q_o$, with the digest of
/// the parameters they were made for.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Hats {
    /// [`JindoParams::digest`] of the parameters of the commitment.
    pub(crate) digest: [u8; 32],
    /// $\hat{\mathbf F}^*_i$ column $k$ row $j$ at $(i n_0 + k)(m_1 + 1) + j$.
    pub(crate) f: Vec<Eval>,
    /// $\mathbf R_i$ in the order of [`Opening`]'s.
    pub(crate) r: Vec<Eval>,
    /// $\hat{\mathbf t}_i$ in the order of [`Opening`]'s.
    pub(crate) t: Vec<Eval>,
}

impl Opening {
    /// The commitment.
    pub fn commitment(&self) -> &Commitment {
        &self.commitment
    }

    /// The committed coefficients.
    pub fn coefficients(&self) -> &[Fp] {
        &self.coeffs
    }
}

/// An evaluation proof of a batch of $L'$ polynomials at one point (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Proof {
    /// The accepted attempt of $\Pi_{\mathrm{Agg}}$, below the parameters' maximum.
    pub attempt: u16,
    /// $y_g$ of each polynomial ($\Pi_{\mathrm{Split}}$, line 3 of Fig. 5).
    pub blinded: Vec<Fp>,
    /// $\mathrm{Dcd}(\hat y^*_{\iota,i})$ at entry $\iota m_0 + i$, $\gamma$ elements each
    /// ($\Pi_{\mathrm{Split}}$, line 9).
    pub sub_evaluations: Vec<Vec<Fp>>,
    /// $\hat{\mathbf u}_{m_0}$, $\kappa$ ring elements ($\Pi_{\mathrm{Agg}}$, line 4 of Fig. 6).
    pub mask_commitment: Vec<Vec<i128>>,
    /// $\mathrm{Dcd}(\hat y^*_{m_0})$, $\gamma$ elements ($\Pi_{\mathrm{Agg}}$, line 6).
    pub mask_evaluation: Vec<Fp>,
    /// The aggregated $\hat{\mathbf t}$, column $k$ row $j$ at $k \mu + j$ ($\Pi_{\mathrm{Quad}}$).
    pub t_hat: Vec<Vec<i128>>,
    /// $\mathbf z$, $n_0$ ring elements.
    pub z: Vec<Vec<i128>>,
    /// $\mathbf f^* = \hat{\mathbf F}^* \mathbf c$, $m_1 + 1$ ring elements.
    pub f: Vec<Vec<i128>>,
    /// $\mathbf r = \mathbf R \mathbf c$, $\nu + \mu$ ring elements.
    pub r: Vec<Vec<i128>>,
}

/// Jindo with fixed parameters and public matrices.
#[derive(Clone, Debug)]
pub struct JindoPcs {
    pub(crate) params: JindoParams,
    pub(crate) setup: Setup,
    pub(crate) encoding: Encoding,
    /// The sampler of the masks, kafes-sampling's `WideGaussian` of $\sigma$ ([`crate::mask`]).
    pub(crate) mask: MaskSampler,
}

/// The evaluation vectors $\mathbf v_0, \mathbf v_1, \mathbf w_0, \mathbf w_1$ of a point.
pub(crate) struct Vectors {
    pub(crate) v0: Vec<Fp>,
    pub(crate) v1: Vec<Fp>,
    pub(crate) w0: Vec<Fp>,
    pub(crate) w1: Vec<Fp>,
}

/// The tensor product of the pairs $(1, x)$ for the coordinates `xs`, the first coordinate the
/// least significant bit of an index.
pub(crate) fn tensor(field: &Zp, xs: &[Fp]) -> Vec<Fp> {
    let mut out = vec![field.one()];
    for x in xs {
        let high: Vec<Fp> = out.iter().map(|v| field.mul(v, x)).collect();
        out.extend(high);
    }
    out
}

/// $\langle a, b \rangle$ in the field.
pub(crate) fn inner(field: &Zp, a: &[Fp], b: &[Fp]) -> Fp {
    a.iter().zip(b).fold(field.zero(), |acc, (x, y)| {
        field.add(&acc, &field.mul(x, y))
    })
}

fn shape(message: String) -> VerifyError {
    VerifyError::Malformed(message)
}

impl JindoPcs {
    /// Jindo with the parameters `params` and the public matrices of `seed` (`crate::setup`).
    ///
    /// # Errors
    /// Sampling errors, none for a working PRG.
    pub fn new(params: JindoParams, seed: &[u8; 32]) -> Result<Self> {
        let setup = Setup::new(&params, seed)?;
        let encoding = Encoding::new(params.field(), params.degree())?;
        let mask = MaskSampler::new(params.choices().sigma)?;
        Ok(Self {
            params,
            setup,
            encoding,
            mask,
        })
    }

    /// The parameters.
    pub fn params(&self) -> &JindoParams {
        &self.params
    }

    /// The field $\mathbb F = \mathbb Z_p$.
    pub fn field(&self) -> &Zp {
        self.params.field()
    }

    /// The seed of the public matrices.
    pub fn setup_seed(&self) -> &[u8; 32] {
        &self.setup.seed
    }

    /// $f(\mathbf x)$ for a multilinear polynomial of $N$ coefficients in the order of the module
    /// documentation.
    ///
    /// # Errors
    /// [`Error::Shape`] for $N'$ coefficients other than $N$ or a point of other than $D$
    /// coordinates, [`Error::Range`] for an element of another field.
    pub fn evaluate(&self, coeffs: &[Fp], point: &[Fp]) -> Result<Fp> {
        self.check_coefficients(coeffs)?;
        let v = self.vectors(point)?;
        let field = self.field();
        let (m0, m1, n0) = self.shape3();
        let g = self.params.slots();
        let mut value = field.zero();
        for i in 0..m0 {
            let a = self.row_sums(&coeffs[i * m1 * n0 * g..(i + 1) * m1 * n0 * g], &v);
            value = field.add(&value, &field.mul(&v.v0[i], &inner(field, &a, &v.w1)));
        }
        Ok(value)
    }

    /// $m_0$, $m_1$ and $n_0$.
    pub(crate) fn shape3(&self) -> (usize, usize, usize) {
        let c = self.params.choices();
        (c.m0, c.m1, c.n0)
    }

    /// $\sum_k w_{0,k} \sum_j v_{1,j} f_{j,k,\cdot} \in \mathbb F^\gamma$ for the $m_1 n_0 \gamma$
    /// coefficients of one sub-polynomial.
    pub(crate) fn row_sums(&self, coeffs: &[Fp], v: &Vectors) -> Vec<Fp> {
        let field = self.field();
        let (_, _, n0) = self.shape3();
        let g = self.params.slots();
        // The sums over j of whole rows, which lie one after the other: entry k g + l is column k's.
        let rows: Vec<&[Fp]> = (0..v.v1.len())
            .map(|j| &coeffs[j * n0 * g..(j + 1) * n0 * g])
            .collect();
        let columns = field.combine(&v.v1, &rows);
        let mut out = vec![field.zero(); g];
        for (w, column) in v.w0.iter().zip(columns.chunks_exact(g)) {
            for (o, y) in out.iter_mut().zip(column) {
                *o = field.add(o, &field.mul(w, y));
            }
        }
        out
    }

    /// The evaluation vectors of `point`.
    ///
    /// # Errors
    /// [`Error::Shape`] for a point of other than $D$ coordinates, [`Error::Range`] for an
    /// element of another field.
    pub(crate) fn vectors(&self, point: &[Fp]) -> Result<Vectors> {
        let field = self.field();
        if point.len() != self.params.vars() {
            return Err(Error::Shape(format!(
                "a point of {} coordinates, not {}",
                self.params.vars(),
                point.len()
            )));
        }
        if point.iter().any(|x| !field.is_valid(x)) {
            return Err(Error::Range(
                "a coordinate is not an element of the field".into(),
            ));
        }
        let (m0, m1, n0) = self.shape3();
        let g = self.params.slots();
        let bits = |n: usize| n.trailing_zeros() as usize;
        let (a, b, c) = (bits(g), bits(g) + bits(n0), bits(g) + bits(n0) + bits(m1));
        debug_assert_eq!(c + bits(m0), point.len());
        Ok(Vectors {
            w1: tensor(field, &point[..a]),
            w0: tensor(field, &point[a..b]),
            v1: tensor(field, &point[b..c]),
            v0: tensor(field, &point[c..]),
        })
    }

    /// Check $N$ coefficients of this field.
    pub(crate) fn check_coefficients(&self, coeffs: &[Fp]) -> Result<()> {
        self.check_len(coeffs)?;
        let field = self.field();
        if coeffs.iter().any(|x| !field.is_valid(x)) {
            return Err(Error::Range(
                "a coefficient is not an element of the field".into(),
            ));
        }
        Ok(())
    }

    /// Check that there are $N$ coefficients.
    pub(crate) fn check_len(&self, coeffs: &[Fp]) -> Result<()> {
        if coeffs.len() != self.params.len() {
            return Err(Error::Shape(format!(
                "a polynomial of {} coefficients, not {}",
                self.params.len(),
                coeffs.len()
            )));
        }
        Ok(())
    }

    /// Check `count` ring elements of $d$ coefficients within `range`.
    pub(crate) fn check_ring_elements(
        &self,
        what: &str,
        values: &[Vec<i128>],
        count: usize,
        range: u128,
    ) -> core::result::Result<(), VerifyError> {
        let d = self.params.degree();
        if values.len() != count || values.iter().any(|x| x.len() != d) {
            return Err(shape(format!(
                "{what}: {count} ring elements of {d} coefficients are expected"
            )));
        }
        if values.iter().flatten().any(|x| x.unsigned_abs() > range) {
            return Err(shape(format!("{what}: a coefficient beyond its range")));
        }
        Ok(())
    }

    /// Check `count` field elements.
    pub(crate) fn check_field_elements(
        &self,
        what: &str,
        values: &[Fp],
        count: usize,
    ) -> core::result::Result<(), VerifyError> {
        if values.len() != count {
            return Err(shape(format!(
                "{what}: {count} field elements are expected"
            )));
        }
        let field = self.field();
        if values.iter().any(|x| !field.is_valid(x)) {
            return Err(shape(format!("{what}: not an element of the field")));
        }
        Ok(())
    }

    /// Check the shape and the ranges of a commitment.
    pub(crate) fn check_commitment(
        &self,
        commitment: &Commitment,
    ) -> core::result::Result<(), VerifyError> {
        let c = self.params.choices();
        self.check_ring_elements(
            "commitment",
            &commitment.u,
            c.m0 * c.kappa,
            self.params.ranges().u,
        )
    }

    /// Check the shape and the ranges of a proof of `batch` polynomials.
    pub(crate) fn check_proof(
        &self,
        proof: &Proof,
        batch: usize,
    ) -> core::result::Result<(), VerifyError> {
        let c = self.params.choices();
        let r = self.params.ranges();
        let g = self.params.slots();
        if u32::from(proof.attempt) >= c.attempts {
            return Err(shape(format!(
                "attempt {} of at most {}",
                proof.attempt, c.attempts
            )));
        }
        self.check_field_elements("blinded values", &proof.blinded, batch)?;
        if proof.sub_evaluations.len() != batch * c.m0 {
            return Err(shape(format!(
                "sub-evaluations: {} vectors are expected",
                batch * c.m0
            )));
        }
        for y in &proof.sub_evaluations {
            self.check_field_elements("sub-evaluation", y, g)?;
        }
        self.check_ring_elements("mask commitment", &proof.mask_commitment, c.kappa, r.u)?;
        self.check_field_elements("mask evaluation", &proof.mask_evaluation, g)?;
        self.check_ring_elements("t-hat", &proof.t_hat, c.mu * c.n0, r.t_agg)?;
        self.check_ring_elements("z", &proof.z, c.n0, r.z)?;
        self.check_ring_elements("f", &proof.f, c.m1 + 1, r.f)?;
        self.check_ring_elements("r", &proof.r, c.mu + c.nu, r.r)?;
        Ok(())
    }

    /// The canonical bytes of a commitment (module documentation, "Encodings"),
    /// [`JindoParams::commitment_bytes`] of them.
    ///
    /// # Errors
    /// [`Error::Shape`] or [`Error::Range`] for a commitment of another shape or with a
    /// coefficient beyond its range.
    pub fn commitment_to_bytes(&self, commitment: &Commitment) -> Result<Vec<u8>> {
        self.check_commitment(commitment).map_err(malformed)?;
        Ok(self.commitment_bytes_unchecked(commitment))
    }

    /// The bytes of a checked commitment.
    pub(crate) fn commitment_bytes_unchecked(&self, commitment: &Commitment) -> Vec<u8> {
        let mut out = vec![VERSION];
        out.extend(bits::pack(
            commitment.u.iter().flatten(),
            self.params.ranges().u,
        ));
        out
    }

    /// The commitment of [`JindoPcs::commitment_to_bytes`].
    ///
    /// # Errors
    /// [`Error::Shape`] or [`Error::Range`] for bytes that [`JindoPcs::commitment_to_bytes`] does
    /// not produce.
    pub fn commitment_from_bytes(&self, bytes: &[u8]) -> Result<Commitment> {
        if bytes.len() != self.params.commitment_bytes() {
            return Err(Error::Shape(format!(
                "a commitment takes {} bytes, not {}",
                self.params.commitment_bytes(),
                bytes.len()
            )));
        }
        if bytes[0] != VERSION {
            return Err(Error::Shape("unknown commitment version".into()));
        }
        let c = self.params.choices();
        let mut r = bits::Reader::new(&bytes[1..]);
        let u = (0..c.m0 * c.kappa)
            .map(|_| r.take_many(c.d, self.params.ranges().u))
            .collect::<Result<Vec<_>>>()?;
        r.finish()?;
        Ok(Commitment { u })
    }

    /// The canonical bytes of a proof (module documentation, "Encodings"),
    /// [`JindoParams::proof_bytes`] of them for its batch.
    ///
    /// # Errors
    /// [`Error::Shape`] or [`Error::Range`] for a proof of no shape of these parameters or with
    /// a value beyond its range.
    pub fn proof_to_bytes(&self, proof: &Proof) -> Result<Vec<u8>> {
        let batch = proof.blinded.len();
        if batch == 0 || batch > self.params.choices().batch {
            return Err(Error::Shape(format!(
                "a proof of {batch} polynomials, not 1 to {}",
                self.params.choices().batch
            )));
        }
        self.check_proof(proof, batch).map_err(malformed)?;
        let field = self.field();
        let r = self.params.ranges();
        let mut out = vec![VERSION];
        out.extend_from_slice(&(batch as u16).to_le_bytes());
        out.extend_from_slice(&proof.attempt.to_le_bytes());
        for x in proof
            .blinded
            .iter()
            .chain(proof.sub_evaluations.iter().flatten())
            .chain(&proof.mask_evaluation)
        {
            out.extend(field.to_bytes(x));
        }
        out.extend(bits::pack(proof.mask_commitment.iter().flatten(), r.u));
        out.extend(bits::pack(proof.t_hat.iter().flatten(), r.t_agg));
        out.extend(bits::pack(proof.z.iter().flatten(), r.z));
        out.extend(bits::pack(proof.f.iter().flatten(), r.f));
        out.extend(bits::pack(proof.r.iter().flatten(), r.r));
        debug_assert_eq!(out.len(), self.params.proof_bytes(batch));
        Ok(out)
    }

    /// The proof of [`JindoPcs::proof_to_bytes`].
    ///
    /// # Errors
    /// [`Error::Shape`] or [`Error::Range`] for bytes that [`JindoPcs::proof_to_bytes`] does not
    /// produce.
    pub fn proof_from_bytes(&self, bytes: &[u8]) -> Result<Proof> {
        let c = self.params.choices();
        let [version, b0, b1, a0, a1, rest @ ..] = bytes else {
            return Err(Error::Shape("the proof ends early".into()));
        };
        if *version != VERSION {
            return Err(Error::Shape("unknown proof version".into()));
        }
        let batch = usize::from(u16::from_le_bytes([*b0, *b1]));
        if batch == 0 || batch > c.batch {
            return Err(Error::Shape(format!(
                "a proof of {batch} polynomials, not 1 to {}",
                c.batch
            )));
        }
        let attempt = u16::from_le_bytes([*a0, *a1]);
        if u32::from(attempt) >= c.attempts {
            return Err(Error::Range(format!(
                "attempt {attempt} of at most {}",
                c.attempts
            )));
        }
        if bytes.len() != self.params.proof_bytes(batch) {
            return Err(Error::Shape(format!(
                "a proof of {batch} polynomials takes {} bytes, not {}",
                self.params.proof_bytes(batch),
                bytes.len()
            )));
        }
        let field = self.field();
        let fe = field.byte_len();
        let g = self.params.slots();
        let mut at = 0usize;
        let mut elements = |count: usize| -> Result<Vec<Fp>> {
            let out = rest[at..at + count * fe]
                .chunks_exact(fe)
                .map(|chunk| field.from_bytes(chunk))
                .collect::<Result<Vec<_>>>()?;
            at += count * fe;
            Ok(out)
        };
        let blinded = elements(batch)?;
        let sub_evaluations = (0..batch * c.m0)
            .map(|_| elements(g))
            .collect::<Result<Vec<_>>>()?;
        let mask_evaluation = elements(g)?;
        let r = self.params.ranges();
        let mut rest = &rest[at..];
        let mut group = |count: usize, range: u128| -> Result<Vec<Vec<i128>>> {
            let len = bits::packed_len(count * c.d, range);
            let (head, tail) = rest.split_at(len);
            rest = tail;
            let mut reader = bits::Reader::new(head);
            let out = (0..count)
                .map(|_| reader.take_many(c.d, range))
                .collect::<Result<Vec<_>>>()?;
            reader.finish()?;
            Ok(out)
        };
        let mask_commitment = group(c.kappa, r.u)?;
        let t_hat = group(c.mu * c.n0, r.t_agg)?;
        let z = group(c.n0, r.z)?;
        let f = group(c.m1 + 1, r.f)?;
        let r_vec = group(c.mu + c.nu, r.r)?;
        Ok(Proof {
            attempt,
            blinded,
            sub_evaluations,
            mask_commitment,
            mask_evaluation,
            t_hat,
            z,
            f,
            r: r_vec,
        })
    }
}

/// A verifier's error as the prover's.
fn malformed(e: VerifyError) -> Error {
    match e {
        VerifyError::Malformed(m) => Error::Shape(m),
        VerifyError::Error(e) => e,
        VerifyError::Check(c) => Error::Protocol(format!("{c}")),
    }
}

/// Names a check, for [`VerifyError::Check`].
pub(crate) fn failed(check: Check) -> VerifyError {
    VerifyError::Check(check)
}
