//! The arithmetic context of a schedule: the field $E$, the rings of every degree the schedule
//! uses (and of twice those degrees, for the quotients), the subfields $\mathcal R_{q,d}^H$ of the
//! trace packing at the folds of the evaluation trace and at the terminal, and the setup.

use crate::field::{self, DEGREE};
use crate::schedule::Plan;
use crate::setup::Setup;
use crate::{Error, Result};
use kafes_math::{Fqk, Ring, Subfield, Zq};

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
        })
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
