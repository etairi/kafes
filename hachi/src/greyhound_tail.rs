//! Greyhound as the tail of the openings (feature `greyhound`, on by default): the tail of
//! kafes-greyhound, Greyhound (Nguyen and Seiler, CRYPTO 2024) with the LaBRADOR proof of jali,
//! behind the [`Tail`] trait ([`HachiPcs::with_tail`](crate::HachiPcs::with_tail), `pcs`,
//! "Tail"). Like the tail itself, this is not in the paper.
//!
//! **Parameters.** Greyhound's [`TailParams`] are made for a fixed list of claim sizes, so a
//! [`GreyhoundTail`] proves claims on tables of the sizes it was made for, in their order: one
//! size in single mode, and in batched mode the sizes of the claims that the caller proves
//! together, in the order of the proof. A list of other sizes has no proof ([`Tail::proof_words`]
//! is 0 for it, and the prover and the verifier refuse it). The sizes are those of the openings'
//! last tables, which depend on the tail only through its `max_vars`: a scheme with a
//! [`SizingTail`] of the same `max_vars` gives them before the tail is made, as the
//! [`IterParams::table_vars`](crate::params::IterParams::table_vars) of the last iteration of
//! each schedule. The entries of the tables are digits of the scheme's base $b$, so the digit
//! bound is [`max_digit`](crate::params::max_digit)$(b) = \lfloor b/2 \rfloor$.
//!
//! **Contexts.** Single mode proves under the opening's context, and batched mode under
//! [`batch_context`](crate::tail::batch_context) of the claims' contexts in order (`tail`,
//! "Contexts").
//!
//! **Digest.** [`Tail::params_digest`] is a digest, under the transcript domain
//! [`DIGEST_DOMAIN`], of $q$, $K$, the sizes, the digit bound, $\lambda$, `max_vars` and the seed
//! of Greyhound's matrices.

use crate::tail::{TailClaim, TailOpening, TailProverClaim};
use crate::{Error, Result, Tail};
use kafes_greyhound::{Claim, ProverClaim, TailParams};
use kafes_math::Fqk;
use kafes_transcript::Transcript;

/// The transcript domain of the digest of a [`GreyhoundTail`] ([`Tail::params_digest`]).
pub const DIGEST_DOMAIN: &[u8] = b"kafes-hachi/v1/tail/greyhound";

/// A tail that only names its largest table, of $2^{\mathtt{max\_vars}}$ digits. A scheme with it
/// derives its schedules under the tail's rule, and with them the sizes of the last tables,
/// before the real tail is made (module documentation, "Parameters"). It commits, proves and
/// verifies nothing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SizingTail {
    /// The largest table: $2^{\mathtt{max\_vars}}$ digits.
    pub max_vars: usize,
}

impl<const K: usize> Tail<K> for SizingTail {
    fn max_vars(&self) -> usize {
        self.max_vars
    }

    fn commitment_words(&self, _vars: usize) -> usize {
        0
    }

    fn proof_words(&self, _vars: &[usize]) -> usize {
        0
    }

    fn params_digest(&self) -> [u8; 32] {
        [0u8; 32]
    }

    fn commit(&self, _vars: usize, _digits: &[i8]) -> Result<(Vec<u64>, TailOpening)> {
        Err(Error::Protocol("the sizing tail does not commit".into()))
    }

    fn prove(&self, _claims: &[TailProverClaim<'_, K>], _context: &[u8; 32]) -> Result<Vec<u64>> {
        Err(Error::Protocol("the sizing tail does not prove".into()))
    }

    fn verify(
        &self,
        _claims: &[TailClaim<'_, K>],
        _proof: &[u64],
        _context: &[u8; 32],
    ) -> core::result::Result<(), String> {
        Err("the sizing tail does not verify".into())
    }
}

/// Greyhound as Hachi's tail (module documentation).
pub struct GreyhoundTail<const K: usize> {
    params: TailParams,
    field: Fqk<K>,
    /// The sizes of the claims, in the order of the proofs.
    sizes: Vec<usize>,
    max_vars: usize,
    digest: [u8; 32],
}

impl<const K: usize> core::fmt::Debug for GreyhoundTail<K> {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("GreyhoundTail")
            .field("sizes", &self.sizes)
            .field("max_vars", &self.max_vars)
            .finish_non_exhaustive()
    }
}

/// A refusal of Greyhound as an error of Hachi.
fn greyhound_error(e: impl core::fmt::Display) -> Error {
    Error::Protocol(format!("Greyhound: {e}"))
}

impl<const K: usize> GreyhoundTail<K> {
    /// Greyhound over $\mathbb F_{q^K}$ for claims on tables of $2^{v_i}$ digits, the sizes $v_i$
    /// of `sizes` in this order, each at most `max_vars`, with digits of absolute value at most
    /// `bound`, at $\lambda$ = `lambda` bits, and with Greyhound's matrices from `seed` (module
    /// documentation, "Parameters").
    ///
    /// # Errors
    /// [`Error::Parameter`] if a size exceeds `max_vars`, [`Error::Math`] if $q$ does not give
    /// the field, and [`Error::Protocol`] if Greyhound refuses the parameters (among them an
    /// empty list, tables of fewer than $2^6$ digits, or $\lambda$ outside $[64, 256]$).
    pub fn new(
        q: u64,
        sizes: &[usize],
        bound: u64,
        lambda: u32,
        max_vars: usize,
        seed: [u8; 32],
    ) -> Result<Self> {
        if let Some(v) = sizes.iter().find(|v| **v > max_vars) {
            return Err(Error::Parameter(format!(
                "a table of 2^{v} digits is larger than the tail's 2^{max_vars}"
            )));
        }
        let params = TailParams::new(q, sizes, bound, lambda, seed).map_err(greyhound_error)?;
        let field = Fqk::new(q)?;
        let mut t = Transcript::new(DIGEST_DOMAIN);
        t.append_u64(b"q", q);
        t.append_u64(b"k", K as u64);
        t.append_u64(b"claims", sizes.len() as u64);
        for vars in sizes {
            t.append_u64(b"vars", *vars as u64);
        }
        t.append_u64(b"bound", bound);
        t.append_u64(b"lambda", u64::from(lambda));
        t.append_u64(b"max_vars", max_vars as u64);
        t.append_message(b"seed", &seed);
        let digest = t.challenge_seed(b"digest");
        Ok(Self {
            params,
            field,
            sizes: sizes.to_vec(),
            max_vars,
            digest,
        })
    }

    /// The sizes of the claims that the tail proves, in their order.
    pub fn sizes(&self) -> &[usize] {
        &self.sizes
    }

    /// Whether the claims have the sizes of the parameters, in order.
    fn fits(&self, vars: impl Iterator<Item = usize>) -> bool {
        vars.eq(self.sizes.iter().copied())
    }
}

/// Greyhound's claim of Hachi's.
fn claim<'a, const K: usize>(c: &TailClaim<'a, K>) -> Claim<'a, K> {
    Claim {
        vars: c.vars,
        commitment: c.commitment,
        point: c.point,
        value: c.value,
    }
}

impl<const K: usize> Tail<K> for GreyhoundTail<K> {
    fn max_vars(&self) -> usize {
        self.max_vars
    }

    fn commitment_words(&self, vars: usize) -> usize {
        self.params.commitment_words(vars)
    }

    /// The words of the parameters' proof for the claims of their sizes, and 0 for any other
    /// list (module documentation, "Parameters").
    fn proof_words(&self, vars: &[usize]) -> usize {
        if self.fits(vars.iter().copied()) {
            self.params.proof_words()
        } else {
            0
        }
    }

    fn params_digest(&self) -> [u8; 32] {
        self.digest
    }

    fn commit(&self, vars: usize, digits: &[i8]) -> Result<(Vec<u64>, TailOpening)> {
        let (words, opening) = self.params.commit(vars, digits).map_err(greyhound_error)?;
        Ok((words, Box::new(opening)))
    }

    fn prove(&self, claims: &[TailProverClaim<'_, K>], context: &[u8; 32]) -> Result<Vec<u64>> {
        if !self.fits(claims.iter().map(|c| c.claim.vars)) {
            return Err(greyhound_error(
                "the claims do not have the sizes of the parameters",
            ));
        }
        let openings = claims
            .iter()
            .map(|c| {
                c.opening
                    .downcast_ref::<kafes_greyhound::TailOpening>()
                    .ok_or_else(|| greyhound_error("an opening of another tail"))
            })
            .collect::<Result<Vec<_>>>()?;
        let claims: Vec<ProverClaim<'_, K>> = claims
            .iter()
            .zip(openings)
            .map(|(c, opening)| ProverClaim {
                claim: claim(&c.claim),
                digits: c.digits,
                opening,
            })
            .collect();
        self.params
            .prove(&self.field, &claims, context)
            .map_err(greyhound_error)
    }

    fn verify(
        &self,
        claims: &[TailClaim<'_, K>],
        proof: &[u64],
        context: &[u8; 32],
    ) -> core::result::Result<(), String> {
        if !self.fits(claims.iter().map(|c| c.vars)) {
            return Err("Greyhound: the claims do not have the sizes of the parameters".into());
        }
        let claims: Vec<Claim<'_, K>> = claims.iter().map(claim).collect();
        self.params
            .verify(&self.field, &claims, proof, context)
            .map_err(|e| format!("Greyhound: {e}"))
    }
}

#[cfg(test)]
mod tests {
    //! Greyhound as the tail of real openings: a polynomial over the field in single mode, and a
    //! polynomial and a vector in batched mode, whose two claims one Greyhound proof checks. A
    //! changed word of the tail's commitment or proof, a moved value, another context and claims
    //! of other sizes are refused.

    use super::{GreyhoundTail, SizingTail};
    use crate::params::{HachiChoices, max_digit};
    use crate::tail::{DeferredClaim, Tail, TailMode, batch_context};
    use crate::{HachiPcs, Proof};
    use kafes_math::Ext;
    use kafes_sampling::ShakePrg;
    use kafes_sampling::uniform::uniform_mod_q;
    use std::sync::Arc;

    const K: usize = 4;
    /// A 54-bit modulus, 5 mod 8, which Greyhound's tail takes.
    const Q: u64 = 10_916_536_653_611_741;
    /// The base of the gadgets, so that the digits are bounded by 8, as in Greyhound's own tests.
    const B: u64 = 16;
    const VARS: usize = 8;
    const LEN: usize = 33;
    /// At this modulus the last tables of one iteration have $2^{14}$ digits.
    const MAX_VARS: usize = 14;
    const LAMBDA: u32 = 100;
    const CONTEXT: [u8; 32] = [6u8; 32];

    fn exts(tag: &str, len: usize) -> Vec<Ext<K>> {
        uniform_mod_q(
            &mut ShakePrg::new(&[5u8; 32], tag.as_bytes(), 0),
            Q,
            len * K,
        )
        .unwrap()
        .as_chunks::<K>()
        .0
        .iter()
        .map(|c| Ext(*c))
        .collect()
    }

    /// The scheme without a tail: the toy choices with base 16.
    fn scheme() -> HachiPcs<K> {
        let choices = HachiChoices {
            b: B,
            ..HachiChoices::toy(16)
        };
        HachiPcs::<K>::new(Q, choices).unwrap()
    }

    /// The sizes of the last tables of the polynomial's and the vector's openings under a tail of
    /// `MAX_VARS`, from the sizing tail.
    fn last_tables() -> [usize; 2] {
        let sizing = scheme()
            .with_tail(
                Arc::new(SizingTail { max_vars: MAX_VARS }),
                TailMode::Single,
            )
            .unwrap();
        [
            sizing.multilinear_ext_schedule(VARS).unwrap(),
            sizing.vector_schedule(LEN).unwrap(),
        ]
        .map(|s| s.iterations.last().unwrap().table_vars)
    }

    fn greyhound(sizes: &[usize]) -> GreyhoundTail<K> {
        GreyhoundTail::new(Q, sizes, max_digit(B), LAMBDA, MAX_VARS, [1u8; 32]).unwrap()
    }

    #[test]
    fn single_mode_openings_verify_and_changed_words_are_rejected() {
        let [vars_f, _] = last_tables();
        let pcs = scheme()
            .with_tail(Arc::new(greyhound(&[vars_f])), TailMode::Single)
            .unwrap();
        let (coeffs, point) = (exts("coeffs", 1 << VARS), exts("point", VARS));
        let (com, state) = pcs.commit_multilinear_ext(&coeffs, &[1u8; 32]).unwrap();
        let (value, proof) = pcs
            .prove_multilinear_ext(&state, &point, &CONTEXT, &[3u8; 32])
            .unwrap();
        let verify =
            |p: &Proof<K>| pcs.verify_multilinear_ext(&com, VARS, &point, &value, p, &CONTEXT);
        assert_eq!(verify(&proof), Ok(()));
        let words = pcs.proof_to_words(&proof);
        assert_eq!(words.len(), pcs.multilinear_ext_proof_words(VARS).unwrap());
        assert_eq!(pcs.proof_from_words(&words).as_ref(), Ok(&proof));
        let len = proof.tail.as_ref().unwrap().proof.len();
        assert!(len > 0);
        for at in [0, len / 2, len - 1] {
            let mut p = proof.clone();
            p.tail.as_mut().unwrap().proof[at] ^= 1;
            assert!(verify(&p).is_err(), "proof word {at} of {len}");
        }
        let mut p = proof.clone();
        let last = p.iterations.last_mut().unwrap();
        last.tail_commitment.as_mut().unwrap()[0] ^= 1;
        assert!(verify(&p).is_err(), "a word of the commitment");
    }

    #[test]
    fn one_greyhound_proof_checks_the_claims_of_a_batch() {
        let sizes = last_tables();
        let tail = Arc::new(greyhound(&sizes));
        let pcs = scheme().with_tail(tail.clone(), TailMode::Batched).unwrap();
        let (coeffs, vector) = (exts("coeffs", 1 << VARS), exts("vector", LEN));
        let (point, weights) = (exts("point", VARS), exts("weights", LEN));
        let (com_f, st_f) = pcs.commit_multilinear_ext(&coeffs, &[1u8; 32]).unwrap();
        let (com_v, st_v) = pcs.commit_vector(&vector, &[2u8; 32]).unwrap();
        let (y_f, proof_f) = pcs
            .prove_multilinear_ext(&st_f, &point, &CONTEXT, &[3u8; 32])
            .unwrap();
        let (y_v, proof_v) = pcs
            .prove_inner_product(&st_v, &weights, &CONTEXT, &[4u8; 32])
            .unwrap();
        let claims = [
            pcs.verify_multilinear_ext_deferred(&com_f, VARS, &point, &y_f, &proof_f, &CONTEXT)
                .unwrap(),
            pcs.verify_inner_product_deferred(&com_v, LEN, &weights, &y_v, &proof_v, &CONTEXT)
                .unwrap(),
        ];
        let context = batch_context(&[claims[0].context, claims[1].context]);
        let prover_claims: Vec<_> = [&proof_f, &proof_v]
            .into_iter()
            .map(|p| p.tail.as_ref().unwrap().deferred.as_ref().unwrap())
            .map(|d| d.prover_claim())
            .collect();
        let proof = tail.prove(&prover_claims, &context).unwrap();
        assert_eq!(proof.len(), tail.proof_words(&sizes));
        let checked: Vec<_> = claims.iter().map(DeferredClaim::claim).collect();
        assert_eq!(tail.verify(&checked, &proof, &context), Ok(()));
        let mut moved = checked.clone();
        moved[1].value.0[0] ^= 1;
        assert!(tail.verify(&moved, &proof, &context).is_err());
        assert!(tail.verify(&checked, &proof, &[0u8; 32]).is_err());
        assert!(tail.verify(&checked[..1], &proof, &context).is_err());
        assert_eq!(tail.proof_words(&sizes[..1]), 0);
    }

    #[test]
    fn tables_larger_than_the_tail_are_refused() {
        assert!(
            GreyhoundTail::<K>::new(
                Q,
                &[MAX_VARS + 1],
                max_digit(B),
                LAMBDA,
                MAX_VARS,
                [1u8; 32]
            )
            .is_err()
        );
    }
}
