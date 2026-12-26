//! The arithmetic context of a schedule: the field $E$, the rings of every degree the schedule
//! uses (and of twice those degrees, for the quotients), the subfields $\mathcal R_{q,d}^H$ of the
//! trace packing at the folds of the evaluation trace and at the terminal, and the setup.

use crate::field::{self, DEGREE};
use crate::schedule::Plan;
use crate::setup::{Setup, View};
use crate::{Error, Result};
use kafes_math::rns::Split;
use kafes_math::{Fqk, Prepared, Ring, Subfield, Zq};
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

/// A matrix of the setup in the transform domain: in one prime, cut in two parts (kafes-math's
/// `Plan::prepare_split`), when the vectors it multiplies are small enough, else in the primes of
/// `Plan::prepare_short`.
#[derive(Clone, Debug)]
pub(crate) enum Matrix {
    /// For vectors whose sums one prime holds.
    Split(Arc<Split>),
    /// For larger vectors.
    Primes(Arc<Prepared>),
}

/// The matrices of the setup in the transform domain, by degree, rows, columns and the bound of
/// the vectors they multiply.
type PreparedCache = Mutex<HashMap<(usize, usize, usize, u64), Matrix>>;

/// Everything both sides compute with (module documentation).
#[derive(Clone, Debug)]
pub(crate) struct Ctx {
    /// $E = \mathbb F_{q^4}$.
    pub(crate) field: Fqk<DEGREE>,
    /// The setup stream.
    pub(crate) setup: Setup,
    /// The rings, sorted by degree.
    rings: Vec<Ring>,
    /// The subfields of the degrees of the trace packing, sorted by degree.
    subfields: Vec<Subfield<DEGREE>>,
    /// The matrices that the commitments multiply, in the transform domain, kept after their
    /// first use ([`Ctx::prepared`]), shared by the clones of the context.
    prepared: Arc<PreparedCache>,
}

impl Ctx {
    /// The context of `plan` with the setup of `seed`.
    ///
    /// # Errors
    /// Arithmetic errors (none for a checked plan), a sampling error of the setup.
    pub(crate) fn new(plan: &Plan, seed: &[u8; 32]) -> Result<Self> {
        let field = field::p32()?;
        let q = field.modulus();
        let degrees = plan.degrees();
        let mut all: Vec<usize> = degrees.iter().flat_map(|d| [*d, 2 * d]).collect();
        all.sort_unstable();
        all.dedup();
        let rings = all
            .iter()
            .map(|d| Ring::new(q, *d))
            .collect::<kafes_math::Result<Vec<_>>>()?;
        let mut packing: Vec<usize> = plan
            .folds
            .iter()
            .filter(|f| f.input.subring().is_none())
            .map(|f| f.input.d_a)
            .collect();
        packing.push(plan.terminal.input.d_a);
        packing.sort_unstable();
        packing.dedup();
        let subfields = packing
            .iter()
            .map(|d| Subfield::new(&Ring::new(q, *d)?))
            .collect::<kafes_math::Result<Vec<_>>>()?;
        let setup = Setup::new(seed, q, plan.setup_len)?;
        Ok(Self {
            field,
            setup,
            rings,
            subfields,
            prepared: Arc::default(),
        })
    }

    /// The matrix `m` of the setup in the transform domain of `ring`, for vectors of centered
    /// coefficients of absolute value at most `norm` rounded up to a power of two ([`Matrix`]): in
    /// one prime (kafes-math's `Plan::prepare_split`) where that prime holds the sums, else in the
    /// primes of `Plan::prepare_short`. A view of the setup is a prefix of its stream, so its
    /// degree and shape name it: the first commitment with a matrix transforms it, and the later
    /// ones take it from the context, as a setup that prepared its matrices would. The products
    /// are exact either way.
    ///
    /// # Errors
    /// Arithmetic errors of kafes-math (none for a matrix of the setup).
    pub(crate) fn prepared(&self, ring: &Ring, m: &View<'_>, norm: u64) -> Result<Matrix> {
        let norm = norm.max(1).next_power_of_two();
        let key = (m.d(), m.rows(), m.cols(), norm);
        let lock = || self.prepared.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(p) = lock().get(&key) {
            return Ok(p.clone());
        }
        let rows = m.slices();
        let p = match ring.rns().prepare_split(&rows, norm) {
            Ok(split) => Matrix::Split(Arc::new(split)),
            Err(kafes_math::Error::Parameter(_)) => {
                Matrix::Primes(Arc::new(ring.rns().prepare_short(&rows, norm)?))
            }
            Err(e) => return Err(e.into()),
        };
        lock().insert(key, p.clone());
        Ok(p)
    }

    /// $\mathbb Z_q$.
    pub(crate) fn zq(&self) -> &Zq {
        self.field.zq()
    }

    /// The ring of degree `d`.
    ///
    /// # Errors
    /// [`Error::Parameter`] for a degree that the schedule does not use.
    pub(crate) fn ring(&self, d: usize) -> Result<&Ring> {
        self.rings
            .iter()
            .find(|r| r.degree() == d)
            .ok_or_else(|| Error::Parameter(format!("no ring of degree {d} in the context")))
    }

    /// The subfield of the ring of degree `d`.
    ///
    /// # Errors
    /// [`Error::Parameter`] for a degree at which the schedule does not pack by the trace.
    pub(crate) fn subfield(&self, d: usize) -> Result<&Subfield<DEGREE>> {
        self.subfields
            .iter()
            .find(|s| s.ring().degree() == d)
            .ok_or_else(|| Error::Parameter(format!("no subfield of degree {d} in the context")))
    }
}
