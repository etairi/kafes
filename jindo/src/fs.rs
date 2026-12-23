//! Fiat-Shamir for Jindo on the framed transcript of kafes-transcript: every message is absorbed
//! under its label before the challenge that follows it is squeezed, and every proof starts from a
//! caller-supplied 32-byte context.
//!
//! The order, for a batch of $L'$ polynomials ([`crate::pcs`] describes the messages):
//! 1. the domain [`DOMAIN`] and the context, then the statement: the parameter digest
//!    ([`crate::JindoParams::digest`]), the seed of the public matrices, $L'$, each commitment's
//!    canonical bytes, the point and the values,
//! 2. the blinded values $y_g$, then the challenge $x^* \in \mathbb F^\times$,
//! 3. the sub-evaluations $\mathrm{Dcd}(\hat y^*_{\iota,i})$,
//! 4. the attempt counter of $\Pi_{\mathrm{Agg}}$ (kafes-transcript's `append_attempt`), the
//!    mask's commitment $\hat{\mathbf u}_{m_0}$ and its evaluation $\mathrm{Dcd}(\hat y^*_{m_0})$,
//!    then the challenges $\alpha \in \mathcal C^{L' m_0}$,
//! 5. $\hat{\mathbf t}$ and $\mathbf z$, then the challenges $\mathbf c \in \mathcal C^{n_0}$.
//!
//! The responses $\mathbf f^*$ and $\mathbf r$ come last and no challenge follows them. A
//! challenge is squeezed as a 32-byte seed (`challenge_seed`) that keys kafes-sampling's
//! [`ShakePrg`]: $x^*$ is `random_nonzero` of the field on the stream `(seed, DOMAIN_X_STAR, 0)`, and
//! the challenges of $\mathcal C$, uniform ternary elements of weight exactly $w$, are
//! `l1ball::sample_sparse` on the stream `(seed, DOMAIN_CHALLENGES, 0)`, one after the other.

use crate::error::Result;
use crate::rns::sparse_terms;
use crate::zp::{Fp, Zp};
use kafes_sampling::ShakePrg;
use kafes_sampling::l1ball::sample_sparse;
use kafes_transcript::Transcript;

/// The transcript domain of Jindo's evaluation proofs.
pub const DOMAIN: &[u8] = b"kafes-jindo/v1/eval";
/// The PRG domain of $x^*$.
pub const DOMAIN_X_STAR: &[u8] = b"kafes-jindo/v1/fs/x-star";
/// The PRG domain of the challenges of $\mathcal C$.
pub const DOMAIN_CHALLENGES: &[u8] = b"kafes-jindo/v1/fs/challenges";

/// The label of the context.
pub const LABEL_CONTEXT: &[u8] = b"kafes-jindo/v1/context";
/// The label of the parameter digest.
pub const LABEL_PARAMS: &[u8] = b"kafes-jindo/v1/params";
/// The label of the seed of the public matrices.
pub const LABEL_SETUP: &[u8] = b"kafes-jindo/v1/setup";
/// The label of the number of polynomials $L'$.
pub const LABEL_BATCH: &[u8] = b"kafes-jindo/v1/batch";
/// The label of a commitment.
pub const LABEL_COMMITMENT: &[u8] = b"kafes-jindo/v1/commitment";
/// The label of the point.
pub const LABEL_POINT: &[u8] = b"kafes-jindo/v1/point";
/// The label of the values.
pub const LABEL_VALUES: &[u8] = b"kafes-jindo/v1/values";
/// The label of the blinded values $y_g$.
pub const LABEL_BLINDED: &[u8] = b"kafes-jindo/v1/split/blinded";
/// The label of the challenge $x^*$.
pub const LABEL_X_STAR: &[u8] = b"kafes-jindo/v1/split/x-star";
/// The label of the sub-evaluations $\mathrm{Dcd}(\hat y^*_{\iota,i})$.
pub const LABEL_SUB_EVALUATIONS: &[u8] = b"kafes-jindo/v1/split/sub-evaluations";
/// The label of the mask's commitment $\hat{\mathbf u}_{m_0}$.
pub const LABEL_MASK_COMMITMENT: &[u8] = b"kafes-jindo/v1/agg/mask-commitment";
/// The label of the mask's evaluation $\mathrm{Dcd}(\hat y^*_{m_0})$.
pub const LABEL_MASK_EVALUATION: &[u8] = b"kafes-jindo/v1/agg/mask-evaluation";
/// The label of the challenges $\alpha$.
pub const LABEL_ALPHA: &[u8] = b"kafes-jindo/v1/agg/alpha";
/// The label of $\hat{\mathbf t}$.
pub const LABEL_T_HAT: &[u8] = b"kafes-jindo/v1/quad/t-hat";
/// The label of $\mathbf z$.
pub const LABEL_Z: &[u8] = b"kafes-jindo/v1/quad/z";
/// The label of the challenges $\mathbf c$.
pub const LABEL_C: &[u8] = b"kafes-jindo/v1/quad/c";

/// The Fiat-Shamir state of one evaluation proof.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Fs {
    transcript: Transcript,
}

impl Fs {
    /// A transcript on [`DOMAIN`] that has absorbed `context`.
    pub fn new(context: &[u8; 32]) -> Self {
        let mut transcript = Transcript::new(DOMAIN);
        transcript.append_message(LABEL_CONTEXT, context);
        Self { transcript }
    }

    /// Absorbs `bytes` under `label`.
    pub fn message(&mut self, label: &[u8], bytes: &[u8]) {
        self.transcript.append_message(label, bytes);
    }

    /// Absorbs field elements under `label`: their canonical bytes, one after the other.
    pub fn fields(&mut self, label: &[u8], field: &Zp, xs: &[Fp]) {
        let parts: Vec<Vec<u8>> = xs.iter().map(|x| field.to_bytes(x)).collect();
        let parts: Vec<&[u8]> = parts.iter().map(Vec::as_slice).collect();
        self.transcript.append_message_parts(label, &parts);
    }

    /// Absorbs the attempt counter of $\Pi_{\mathrm{Agg}}$.
    pub fn attempt(&mut self, attempt: u16) {
        self.transcript.append_attempt(u64::from(attempt));
    }

    /// A uniform nonzero field element squeezed under `label` (module documentation).
    ///
    /// # Errors
    /// A sampling error (none for a working PRG).
    pub fn nonzero(&mut self, label: &[u8], field: &Zp) -> Result<Fp> {
        let seed = self.transcript.challenge_seed(label);
        field.random_nonzero(&mut ShakePrg::new(&seed, DOMAIN_X_STAR, 0))
    }

    /// `count` challenges of $\mathcal C$, uniform ternary of weight exactly $w$ in degree $d$,
    /// squeezed under `label` (module documentation), each as its terms $(t, \pm 1)$ in
    /// increasing order of $t$.
    ///
    /// # Errors
    /// A sampling error (none for $w \le d$ and a working PRG).
    pub fn challenges(
        &mut self,
        label: &[u8],
        count: usize,
        d: usize,
        weight: u64,
    ) -> Result<Vec<Vec<(usize, i8)>>> {
        let seed = self.transcript.challenge_seed(label);
        let mut prg = ShakePrg::new(&seed, DOMAIN_CHALLENGES, 0);
        (0..count)
            .map(|_| sparse_terms(&sample_sparse(&mut prg, d, weight)?))
            .collect()
    }

    /// The 32-byte state, for tests that compare the prover's and the verifier's transcripts and
    /// for binding the prover's masks to the transcript ([`crate::pcs`], "Randomness").
    pub fn digest(&self) -> [u8; 32] {
        self.transcript.digest()
    }
}
