//! Errors: [`Error`] for parameters, sampling and the prover, [`VerifyError`] for the verifier,
//! which never panics on proof data.

/// A failure of a parameter check, of sampling or of proving.
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// An arithmetic error (a modulus, a length).
    #[error(transparent)]
    Math(#[from] kafes_math::Error),
    /// A sampling error (a rejection loop that reached its cap, an empty range).
    #[error(transparent)]
    Sampling(#[from] kafes_sampling::Error),
    /// Parameters that the crate cannot use (a ring degree that is not a power of two, a challenge
    /// family with more nonzero coefficients than the ring has, a degree of zero, ...).
    #[error("parameter: {0}")]
    Parameter(String),
    /// An input of the wrong length or shape.
    #[error("shape: {0}")]
    Shape(String),
    /// Every one of the 4096 draws of a fold challenge coordinate failed the operator-norm
    /// filter (the sampler's failure in the paper's Lemma 10.1). For the certified filters this
    /// happens with probability below $2^{-1500}$ at each coordinate.
    #[error("no draw of fold challenge coordinate {0} passed the filter")]
    ChallengeLimit(u64),
    /// An invariant of the honest prover failed (for example a claimed sum that the tables do not
    /// give). It signals a bug or a false statement, never a dishonest verifier.
    #[error("protocol: {0}")]
    Protocol(String),
}

/// Why the verifier rejects.
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
pub enum VerifyError {
    /// The proof does not have the shape the statement prescribes (a count, a length, a
    /// coordinate that is not canonical).
    #[error("malformed: {0}")]
    Malformed(String),
    /// A check of the protocol failed. The message names it.
    #[error("check failed: {0}")]
    Check(String),
    /// The verifier could not evaluate a public quantity (parameters it cannot use).
    #[error(transparent)]
    Error(#[from] Error),
}

impl VerifyError {
    /// The error with `place` (a fold, the terminal) before its message.
    pub(crate) fn at(self, place: &str) -> Self {
        match self {
            Self::Malformed(m) => Self::Malformed(format!("{place}: {m}")),
            Self::Check(m) => Self::Check(format!("{place}: {m}")),
            other => other,
        }
    }
}

impl From<kafes_math::Error> for VerifyError {
    fn from(e: kafes_math::Error) -> Self {
        Self::Error(Error::Math(e))
    }
}

impl From<kafes_sampling::Error> for VerifyError {
    fn from(e: kafes_sampling::Error) -> Self {
        Self::Error(Error::Sampling(e))
    }
}

/// The result type of the crate.
pub type Result<T> = core::result::Result<T, Error>;
