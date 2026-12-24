//! Fiat-Shamir for Akita on kafes-transcript's framed transcript. This is kafes' own design, with
//! no byte compatibility with the reference implementation (whose transcript is a Blake2b duplex):
//! every prover message is absorbed under a label, in the canonical encoding of `crate::field`,
//! before the challenges that follow it, and every proof starts from a caller-supplied 32-byte
//! context.
//!
//! **Challenges.**
//! - Field challenges are uniform in $E$: a 32-byte seed squeezed under the challenge's label
//!   opens the SHAKE128 stream of kafes-sampling's `ShakePrg` on [`FIELD_DOMAIN`], from which
//!   kafes-sampling's exact sampler `uniform_mod_q` draws the $k$ coordinates of each element in
//!   basis order.
//! - Fold challenges: the transcript absorbs the challenge family, its filter and the number of
//!   coordinates, squeezes one seed, and coordinate $u$ reads its own stream (`crate::challenges`).
//! - The sum-check's hooks (`crate::sumcheck::Hooks`) absorb the shape and the claim under
//!   `sumcheck/statement`, each round's message under `sumcheck/round`, and draw each round's
//!   challenge as a field challenge under `sumcheck/challenge`.

use crate::Result;
use crate::challenges::{self, Family, Filter};
use crate::field;
use crate::sumcheck::{Hooks, Shape};
use kafes_math::{Ext, Fqk};
use kafes_sampling::ShakePrg;
use kafes_sampling::uniform::uniform_mod_q;
use kafes_transcript::Transcript;

/// The transcript domain of Akita's proofs.
pub(crate) const DOMAIN: &[u8] = b"kafes-akita/v1";

/// The domain of the streams that field challenges are drawn from.
pub(crate) const FIELD_DOMAIN: &[u8] = b"kafes-akita/v1/fs/field";

/// The Fiat-Shamir state of one proof.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Fs {
    transcript: Transcript,
}

#[cfg(test)]
thread_local! {
    /// The seeds squeezed on this thread, each a query to the random oracle, for the tests of the
    /// honest prover's queries (`crate::security`).
    pub(crate) static QUERIES: core::cell::Cell<u64> = const { core::cell::Cell::new(0) };
}

impl Fs {
    /// A transcript on [`DOMAIN`] that has absorbed `context`, which binds a proof to its place in
    /// the caller's protocol.
    pub(crate) fn new(context: &[u8; 32]) -> Self {
        let mut transcript = Transcript::new(DOMAIN);
        transcript.append_message(b"context", context);
        Self { transcript }
    }

    /// A seed squeezed under `label`: one query to the random oracle.
    fn seed(&mut self, label: &[u8]) -> [u8; 32] {
        #[cfg(test)]
        QUERIES.with(|q| q.set(q.get() + 1));
        self.transcript.challenge_seed(label)
    }

    /// Absorbs `bytes` under `label`.
    pub(crate) fn absorb_bytes(&mut self, label: &[u8], bytes: &[u8]) {
        self.transcript.append_message(label, bytes);
    }

    /// Absorbs elements of $E$ under `label`, in their canonical encoding (their count is framed
    /// with the message).
    pub(crate) fn absorb<const K: usize>(&mut self, label: &[u8], field: &Fqk<K>, xs: &[Ext<K>]) {
        self.transcript
            .append_message(label, &field::encode(field, xs));
    }

    /// Absorbs residues modulo `q` under `label`, each in [`field::coordinate_bytes`] bytes
    /// little-endian (the canonical encoding of the base field).
    pub(crate) fn absorb_residues(&mut self, label: &[u8], q: u64, xs: &[u64]) {
        let width = field::coordinate_bytes(q);
        let mut bytes = Vec::with_capacity(xs.len() * width);
        for x in xs {
            bytes.extend_from_slice(&(x % q).to_le_bytes()[..width]);
        }
        self.transcript.append_message(label, &bytes);
    }

    /// `count` elements uniform in $E$, drawn under `label` (module documentation).
    ///
    /// # Errors
    /// A sampling error (none for a uniform stream, except with probability below $2^{-256}$).
    pub(crate) fn field_challenges<const K: usize>(
        &mut self,
        label: &[u8],
        field: &Fqk<K>,
        count: usize,
    ) -> Result<Vec<Ext<K>>> {
        let seed = self.seed(label);
        let mut prg = ShakePrg::new(&seed, FIELD_DOMAIN, 0);
        let residues = uniform_mod_q(&mut prg, field.modulus(), count * K)?;
        Ok(residues
            .as_chunks::<K>()
            .0
            .iter()
            .map(|c| Ext(*c))
            .collect())
    }

    /// One element uniform in $E$, drawn under `label` ([`Fs::field_challenges`]).
    ///
    /// # Errors
    /// As [`Fs::field_challenges`].
    pub(crate) fn field_challenge<const K: usize>(
        &mut self,
        label: &[u8],
        field: &Fqk<K>,
    ) -> Result<Ext<K>> {
        let seed = self.seed(label);
        let mut prg = ShakePrg::new(&seed, FIELD_DOMAIN, 0);
        let residues = uniform_mod_q(&mut prg, field.modulus(), K)?;
        Ok(Ext(core::array::from_fn(|i| residues[i])))
    }

    /// `count` fold challenges of `family`, accepted by `filter` if there is one: the transcript
    /// absorbs the description of the family and the filter ([`challenges::descriptor`]) and the
    /// count under `label`, squeezes a seed under the same label, and coordinate $u$ is drawn from
    /// its own stream of that seed ([`challenges::draw_coordinates`]).
    ///
    /// # Errors
    /// [`crate::Error::Parameter`] for a filter of another ring degree than the family's, a
    /// sampling error, or a coordinate whose draws all fail the filter.
    pub(crate) fn fold_challenges(
        &mut self,
        label: &[u8],
        family: &Family,
        filter: Option<&Filter>,
        count: usize,
    ) -> Result<Vec<Vec<i64>>> {
        let mut description = challenges::descriptor(family, filter);
        description.extend_from_slice(&(count as u64).to_le_bytes());
        self.transcript.append_message(label, &description);
        let seed = self.seed(label);
        challenges::draw_coordinates(&seed, family, filter, count)
    }

    /// The digest of the state, for tests that compare the prover's and the verifier's
    /// transcripts.
    #[cfg(test)]
    pub(crate) fn digest(&self) -> [u8; 32] {
        self.transcript.digest()
    }
}

impl<const K: usize> Hooks<K> for Fs {
    fn begin(&mut self, field: &Fqk<K>, shape: &Shape<K>, claim: &Ext<K>) {
        let mut statement = Vec::with_capacity(17 + 8 * K);
        statement.extend_from_slice(&(shape.rounds as u64).to_le_bytes());
        statement.extend_from_slice(&(shape.degree as u64).to_le_bytes());
        statement.push(shape.format_tag());
        field::encode_into(field, claim, &mut statement);
        self.transcript
            .append_message(b"sumcheck/statement", &statement);
    }

    fn absorb_round(&mut self, field: &Fqk<K>, _round: usize, message: &[Ext<K>]) {
        self.absorb(b"sumcheck/round", field, message);
    }

    fn challenge(&mut self, field: &Fqk<K>, _round: usize) -> Result<Ext<K>> {
        self.field_challenge(b"sumcheck/challenge", field)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::p32;

    #[test]
    fn field_challenges_are_the_documented_stream() {
        let field = p32().unwrap();
        let mut fs = Fs::new(&[9; 32]);
        fs.absorb(b"x", &field, &[Ext([1, 2, 3, 4])]);
        let mut copy = fs.clone();
        let got = fs.field_challenges(b"c", &field, 3).unwrap();
        // The same draw by hand: the seed, the stream, 12 residues in order.
        let mut transcript = Transcript::new(DOMAIN);
        transcript.append_message(b"context", &[9; 32]);
        transcript.append_message(b"x", &field::encode(&field, &[Ext([1, 2, 3, 4])]));
        let seed = transcript.challenge_seed(b"c");
        let mut prg = ShakePrg::new(&seed, FIELD_DOMAIN, 0);
        let residues = uniform_mod_q(&mut prg, field.modulus(), 12).unwrap();
        for (i, x) in got.iter().enumerate() {
            assert_eq!(x.0, [0, 1, 2, 3].map(|c| residues[4 * i + c]));
        }
        // One challenge is the first of a draw of several from the same state.
        assert_eq!(copy.field_challenge(b"c", &field).unwrap(), got[0]);
        assert_eq!(copy.digest(), fs.digest());
        assert_eq!(copy.digest(), transcript.digest());
    }

    #[test]
    fn every_absorbed_byte_changes_the_challenges() {
        let field = p32().unwrap();
        let base = |context: [u8; 32], label: &[u8], x: Ext<4>| {
            let mut fs = Fs::new(&context);
            fs.absorb(label, &field, &[x]);
            fs.field_challenge(b"c", &field).unwrap()
        };
        let reference = base([1; 32], b"m", Ext([5, 6, 7, 8]));
        assert_ne!(reference, base([2; 32], b"m", Ext([5, 6, 7, 8])));
        assert_ne!(reference, base([1; 32], b"n", Ext([5, 6, 7, 8])));
        assert_ne!(reference, base([1; 32], b"m", Ext([5, 6, 7, 9])));
        // Unreduced coordinates are absorbed as their residues.
        assert_eq!(
            reference,
            base([1; 32], b"m", Ext([5 + field.modulus(), 6, 7, 8]))
        );
    }
}
