//! The public matrices of a parameter set, from a 32-byte seed: $\mathbf A \in \mathcal R_q^{\mu
//! \times (m_1+1)}$, $\mathbf B' \in \mathcal R_q^{\mu \times \nu}$ (with $\mathbf B = [\mathbf B'
//! \mid \mathbf I_\mu]$) and $\mathbf D \in \mathcal R_{q_o}^{\kappa \times \mu n_0}$, and the
//! rings they live in.
//!
//! For a matrix named $M$ (`A`, `B'` or `D`) and each prime $p_l$ of its modulus, the entries'
//! residues modulo $p_l$ are kafes-sampling's `matrix::expand_entries(seed, domain, 0, rows cols,
//! d, p_l)`, row by row, with the domain [`DOMAIN_MATRIX`] followed by the name, a byte `/` and
//! $p_l$ in eight bytes little-endian. The residues are the entries' evaluations (their
//! transforms, as kafes-math's `NttPlan` orders them), which are uniform exactly when the
//! coefficients are, and save the forward transforms.

use crate::error::{Error, Result};
use crate::params::JindoParams;
use crate::rns::{Eval, Poly, PreparedMatrix, Ring};
use kafes_sampling::matrix::expand_entries;

/// The first part of the domain of every public matrix.
pub const DOMAIN_MATRIX: &[u8] = b"kafes-jindo/v1/pp/";

/// The rings and the public matrices of a parameter set.
#[derive(Clone, Debug)]
pub(crate) struct Setup {
    /// The seed of the matrices.
    pub(crate) seed: [u8; 32],
    /// $\mathcal R_q$.
    pub(crate) ring_q: Ring,
    /// $\mathcal R_{q_o}$.
    pub(crate) ring_qo: Ring,
    /// The basis of the exact products of line 9 of Fig. 7.
    pub(crate) ring_exact: Ring,
    /// $\mathbf A$, $\mu \times (m_1 + 1)$.
    pub(crate) a: PreparedMatrix,
    /// $\mathbf B'$, $\mu \times \nu$.
    pub(crate) b: PreparedMatrix,
    /// $\mathbf D$, $\kappa \times \mu n_0$.
    pub(crate) d: PreparedMatrix,
}

/// The matrix `name` of `rows` by `cols` entries over `ring` (module documentation).
fn matrix(
    ring: &Ring,
    seed: &[u8; 32],
    name: &[u8],
    rows: usize,
    cols: usize,
) -> Result<PreparedMatrix> {
    let d = ring.degree();
    let count = rows * cols;
    let per_prime = ring
        .primes()
        .map(|p| {
            let mut domain = DOMAIN_MATRIX.to_vec();
            domain.extend_from_slice(name);
            domain.push(b'/');
            domain.extend_from_slice(&p.to_le_bytes());
            Ok(expand_entries(seed, &domain, 0, count, d, p)?)
        })
        .collect::<Result<Vec<Vec<Vec<u64>>>>>()?;
    let entries = (0..count)
        .map(|e| {
            let mut data = Vec::with_capacity(ring.len() * d);
            for prime in &per_prime {
                data.extend_from_slice(&prime[e]);
            }
            ring.eval_from_residues(data)
        })
        .collect::<Result<Vec<Eval>>>()?;
    ring.prepare_matrix_eval(rows, cols, &entries)
}

impl Setup {
    /// The rings and matrices of `params` from `seed`.
    ///
    /// # Errors
    /// Sampling errors (none for a working PRG), and the errors of the rings, which the
    /// parameters already passed.
    pub(crate) fn new(params: &JindoParams, seed: &[u8; 32]) -> Result<Self> {
        let c = params.choices();
        let ring_q = Ring::new(c.d, &c.q)?;
        let ring_qo = Ring::new(c.d, &c.q_o)?;
        let ring_exact = Ring::covering(c.d, params.consistency_bound())?;
        let a = matrix(&ring_q, seed, b"A", c.mu, c.m1 + 1)?;
        let b = matrix(&ring_q, seed, b"B'", c.mu, c.nu)?;
        let d = matrix(&ring_qo, seed, b"D", c.kappa, c.mu * c.n0)?;
        Ok(Self {
            seed: *seed,
            ring_q,
            ring_qo,
            ring_exact,
            a,
            b,
            d,
        })
    }

    /// $\mathbf A \mathbf f + \mathbf B \mathbf r \bmod q$ for a column $\mathbf f$ of $m_1 + 1$
    /// entries and $\mathbf r = (\mathbf r_1, \mathbf r_2)$ of $\nu + \mu$ entries: $\mathbf A
    /// \mathbf f + \mathbf B' \mathbf r_1 + \mathbf r_2$.
    ///
    /// # Errors
    /// [`Error::Shape`] for vectors of other lengths.
    pub(crate) fn inner(&self, f: &[Poly], r: &[Poly]) -> Result<Vec<Poly>> {
        let nu = self.b.cols();
        if r.len() != nu + self.a.rows() {
            return Err(Error::Shape(format!(
                "the randomness of a column has {} entries, not {}",
                nu + self.a.rows(),
                r.len()
            )));
        }
        let af = self.ring_q.mat_vec(&self.a, f)?;
        let br = self.ring_q.mat_vec(&self.b, &r[..nu])?;
        Ok(af
            .iter()
            .zip(&br)
            .zip(&r[nu..])
            .map(|((x, y), e)| self.ring_q.add(&self.ring_q.add(x, y), e))
            .collect())
    }
}
