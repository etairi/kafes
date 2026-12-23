//! Errors: [`Error`] for parameters the crate cannot use, inputs of the wrong shape or range and
//! failures of the prover, [`VerifyError`] for the verifier, which never panics on proof data,
//! and [`Check`] for the check of the protocol that rejected a proof.

/// A rejected parameter or input, or a failure of committing or proving.
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// An arithmetic error of kafes-math (a transform it cannot plan).
    #[error(transparent)]
    Math(#[from] kafes_math::Error),
    /// A sampling error of kafes-sampling (a random source that is not uniform).
    #[error(transparent)]
    Sampling(#[from] kafes_sampling::Error),
    /// Parameters the crate cannot use: a field $p = b^k + 1$ that is not prime or not of 128 to
    /// 1024 bits, a ring degree that $k$ does not divide, NTT primes that are not distinct primes
    /// $\equiv 1 \pmod{2d}$ below $2^{62}$, a basis too small for the bound of an exact product, or
    /// a relation between the parameters that fails (the message names it).
    #[error("parameter: {0}")]
    Parameter(String),
    /// An input of the wrong length or shape.
    #[error("shape: {0}")]
    Shape(String),
    /// A value outside the range its encoding allows (canonical bytes of a value $\ge p$).
    #[error("range: {0}")]
    Range(String),
    /// The prover could not finish: no attempt of $\Pi_{\mathrm{Agg}}$ was accepted within the
    /// parameters' maximum, which for honest inputs happens with the probability the parameters
    /// state, or an invariant of the honest prover failed, which signals a bug.
    #[error("protocol: {0}")]
    Protocol(String),
}

/// The result type of the crate.
pub type Result<T> = core::result::Result<T, Error>;

/// A check of the verifier (the crate documentation lists them in order).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Check {
    /// $\Pi_{\mathrm{Split}}$, lines 10 and 11 of the paper's Fig. 5, for the polynomial of the
    /// batch at index `polynomial`: $y + x^* y_g = \sum_i \langle \mathrm{Dcd}(\hat y^*_i),
    /// \mathbf w_1 \rangle v_{0,i}$.
    Split {
        /// The index of the polynomial in the batch.
        polynomial: usize,
    },
    /// $\Pi_{\mathrm{Quad}}$, lines 5 and 7 of Fig. 7: $\lVert \mathbf f^* \rVert_2 + \lVert
    /// \mathbf r \rVert_2 + \lVert \mathbf h \rVert_2 \le \bar B$ with $\mathbf h = \mathbf A
    /// \mathbf f^* + \mathbf B \mathbf r - B_t \hat{\mathbf T} \mathbf c \bmod q$.
    InnerNorm,
    /// $\Pi_{\mathrm{Quad}}$, lines 6 and 8 of Fig. 7: $\lVert \mathbf s \rVert_2 + \lVert
    /// \hat{\mathbf t} \rVert_2 \le \bar B_o$ with $\mathbf s = \mathbf D \hat{\mathbf t} - B_u
    /// \hat{\mathbf u} \bmod q_o$.
    OuterNorm,
    /// $\Pi_{\mathrm{Quad}}$, line 9 of Fig. 7, over the integers: $\hat{\mathbf v}_1^{*\top}
    /// \mathbf f^* = \mathbf z^\top \mathbf c$ in $\mathcal R$.
    Consistency,
    /// $\Pi_{\mathrm{Quad}}$, line 10 of Fig. 7: $\mathbf z^\top \hat{\mathbf w}_0 = \hat y^*
    /// \pmod{X^\gamma - b}$, checked on the decodings.
    QuadraticForm,
}

impl core::fmt::Display for Check {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Split { polynomial } => {
                write!(f, "the split check of polynomial {polynomial} (Fig. 5)")
            }
            Self::InnerNorm => f.write_str("the sum of the norms of f, r and h (Fig. 7, line 7)"),
            Self::OuterNorm => f.write_str("the sum of the norms of s and t-hat (Fig. 7, line 8)"),
            Self::Consistency => f.write_str("the consistency of f and z (Fig. 7, line 9)"),
            Self::QuadraticForm => f.write_str("the quadratic form of z (Fig. 7, line 10)"),
        }
    }
}

/// Why the verifier rejects.
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
pub enum VerifyError {
    /// The statement or the proof does not have the shape the parameters prescribe, or a value
    /// lies outside its range (a coefficient beyond its width, an attempt beyond the maximum, a
    /// field element that is not reduced). The message names it.
    #[error("malformed: {0}")]
    Malformed(String),
    /// A check of the protocol failed.
    #[error("check failed: {0}")]
    Check(Check),
    /// The verifier could not evaluate a public quantity.
    #[error(transparent)]
    Error(#[from] Error),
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
