//! Errors: [`Error`] for parameters the crate cannot use and inputs of the wrong shape or range.

/// A rejected parameter or input.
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
    /// $\equiv 1 \pmod{2d}$ below $2^{62}$, a basis too small for the bound of an exact product.
    #[error("parameter: {0}")]
    Parameter(String),
    /// An input of the wrong length or shape.
    #[error("shape: {0}")]
    Shape(String),
    /// A value outside the range its encoding allows (canonical bytes of a value $\ge p$).
    #[error("range: {0}")]
    Range(String),
}

/// The result type of the crate.
pub type Result<T> = core::result::Result<T, Error>;
