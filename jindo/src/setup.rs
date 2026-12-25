//! The public matrices of a parameter set, from a 32-byte seed: $\mathbf A \in \mathcal R_q^{\mu
//! \times (m_1+1)}$, $\mathbf B' \in \mathcal R_q^{\mu \times \nu}$ (with $\mathbf B = [\mathbf B'
//! \mid \mathbf I_\mu]$) and $\mathbf D \in \mathcal R_{q_o}^{\kappa \times \mu n_0}$, and the
//! rings they live in.
//!
//! For a matrix named $M$ (`A`, `B'` or `D`) and each prime $p_l$ of its modulus, the entries'
//! residues modulo $p_l$ are kafes-sampling's `matrix::expand_entries(seed, domain, 0, rows cols,
//! d, p_l)`, row by row, with the domain [`DOMAIN_MATRIX`] followed by the name, a byte `/` and
//! $p_l$ in eight bytes little-endian. The residues are the entries' evaluations (their
//! transforms, in the natural order of kafes-math's `NttPlan`, which `crate::rns` puts in the
//! order of its own transforms), which are uniform exactly when the coefficients are, and save the
//! forward transforms.

use crate::error::{Error, Result};
use crate::params::JindoParams;
use crate::rns::{Eval, Poly, PreparedMatrix, Ring};
use kafes_sampling::matrix::expand_entries;
use num_bigint::BigUint;

/// The first part of the domain of every public matrix.
pub const DOMAIN_MATRIX: &[u8] = b"kafes-jindo/v1/pp/";

/// The bits of the primes of the prover's aggregates where the moduli do not cover them: 50, below
/// the 54 bits of the primes whose sums of products take the rings' vector kernel (`crate::rns`).
const AGG_BITS: u32 = 50;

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
    /// The basis of the prover's aggregates $\sum \alpha_{\iota,i} \hat{\mathbf F}^*_{\iota,i}$ and
    /// $\sum \alpha_{\iota,i} \mathbf R_{\iota,i}$, whose coefficients are at most $m_0 L w
    /// \max\lbrace b, B_\chi \rbrace$ in absolute value (`crate::prove`): the fewest first primes
    /// of $q$ that cover them, whose transforms the commitment computes, or else primes of 50 bits.
    pub(crate) ring_agg: Ring,
    /// The basis of the prover's aggregate $\sum \alpha_{\iota,i} \hat{\mathbf t}_{\iota,i}$, of
    /// coefficients at most $m_0 L w$ times [`crate::Ranges::t`]: the fewest first primes of $q_o$
    /// that cover them, or else primes of 50 bits.
    pub(crate) ring_agg_t: Ring,
    /// Whether both bases are first primes of $q$ and $q_o$: then a commitment keeps the
    /// transforms that the aggregates take (`crate::pcs::Hats`), which it computes anyway, and a
    /// proof takes them from the opening.
    pub(crate) cached: bool,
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
        Self::with_cache(params, seed, true)
    }

    /// [`Setup::new`], with the bases of the aggregates from the moduli where `keep` allows and
    /// they cover, else of primes of 50 bits (for the tests, which compare both).
    pub(crate) fn with_cache(params: &JindoParams, seed: &[u8; 32], keep: bool) -> Result<Self> {
        let c = params.choices();
        let ring_q = Ring::new(c.d, &c.q)?;
        let ring_qo = Ring::new(c.d, &c.q_o)?;
        let ring_exact = Ring::covering(c.d, params.consistency_bound())?;
        let spread = BigUint::from(c.m0) * BigUint::from(c.batch) * BigUint::from(c.weight);
        let bound_f = &spread * c.b.max(c.chi);
        let bound_t = &spread * BigUint::from(params.ranges().t);
        let (ring_agg, ring_agg_t, cached) = match (
            leading_cover(c.d, &c.q, &bound_f)?,
            leading_cover(c.d, &c.q_o, &bound_t)?,
        ) {
            (Some(f), Some(t)) if keep => (f, t, true),
            _ => (
                Ring::covering_with(c.d, AGG_BITS, &bound_f)?,
                Ring::covering_with(c.d, AGG_BITS, &bound_t)?,
                false,
            ),
        };
        let a = matrix(&ring_q, seed, b"A", c.mu, c.m1 + 1)?;
        let b = matrix(&ring_q, seed, b"B'", c.mu, c.nu)?;
        let d = matrix(&ring_qo, seed, b"D", c.kappa, c.mu * c.n0)?;
        Ok(Self {
            seed: *seed,
            ring_q,
            ring_qo,
            ring_exact,
            ring_agg,
            ring_agg_t,
            cached,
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
        let ring = &self.ring_q;
        let f: Vec<Eval> = f.iter().map(|x| ring.ntt(x)).collect();
        let r1: Vec<Eval> = r[..nu].iter().map(|x| ring.ntt(x)).collect();
        self.inner_evals(&f, &r1, &r[nu..])
    }

    /// [`Setup::inner`] for $\mathbf f$ and $\mathbf r_1$ given by their transforms: $\mathbf A
    /// \mathbf f + \mathbf B' \mathbf r_1$ summed before the inverse transforms, then $\mathbf r_2$.
    ///
    /// # Errors
    /// [`Error::Shape`] for vectors of other lengths.
    pub(crate) fn inner_evals(&self, f: &[Eval], r1: &[Eval], r2: &[Poly]) -> Result<Vec<Poly>> {
        if r2.len() != self.a.rows() {
            return Err(Error::Shape(format!(
                "the identity part of the randomness of a column has {} entries, not {}",
                self.a.rows(),
                r2.len()
            )));
        }
        let mut t = self
            .ring_q
            .mat_vec_sum_evals(&[(&self.a, f), (&self.b, r1)])?;
        for (x, e) in t.iter_mut().zip(r2) {
            *x = self.ring_q.add(x, e);
        }
        Ok(t)
    }
}

/// The ring of degree $d$ over the fewest first primes of `primes` whose product exceeds twice
/// `bound`, if all of them do.
///
/// # Errors
/// As [`Ring::new`].
fn leading_cover(d: usize, primes: &[u64], bound: &BigUint) -> Result<Option<Ring>> {
    let twice = bound << 1u32;
    let mut product = BigUint::from(1u32);
    for (count, p) in primes.iter().enumerate() {
        product *= *p;
        if product > twice {
            return Ring::new(d, &primes[..=count]).map(Some);
        }
    }
    Ok(None)
}
