//! The scheme: public parameters, the prover's key, proofs, proving and verifying.
//!
//! A proof is the front end's messages ([`FrontProof`]: $u_2$, $\beta^2$ and the attempt
//! number) followed by a LaBRADOR proof of the reduced relation ([`crate::relation`]) by jali,
//! under the level's policy ([`Security::labrador`]), with public matrices from a seed derived
//! from the scheme's seed and the transcript's digest as jali's context (the reference passes its
//! statement hash on to its LaBRADOR the same way). The verifier checks the reference's
//! conditions on $\beta^2$ ([`Params::check_norm`]), rebuilds the relation and verifies the
//! LaBRADOR proof.
use crate::commit::{Commitment, Opening};
use crate::error::{Error, Result};
use crate::eval::{FrontEnd, FrontProof, absorb_norm, prove_front, transcript};
use crate::key::Key;
use crate::params::{Params, Security};
use crate::relation::{JaliKey, Layout, statement};
use kafes_math::{Prepared, Ring};
use kafes_sampling::ShakePrg;
use kafes_transcript::Transcript;
use rand::Rng;
use std::sync::{Arc, OnceLock};

/// The domain of jali's seed and context.
pub const LABRADOR_DOMAIN: &[u8] = b"kafes-greyhound/v1/labrador";

/// The public parameters: the parameters, the security rule, the seed, the matrices and the
/// layout of jali's statement, and what jali keeps for them ([`PublicParams::prepare`]).
#[derive(Clone, Debug)]
pub struct PublicParams {
    params: Params,
    security: Security,
    seed: [u8; 32],
    ring: Ring,
    key: Key,
    layout: Layout,
    /// Made by the first proof or verification, shared by the clones made after it.
    jali: OnceLock<Arc<JaliKey>>,
}

impl PublicParams {
    /// The parameters of [`Params::derive`] for `len` ring elements over $\mathcal R_q$ and the
    /// matrices from `seed`.
    ///
    /// # Errors
    /// [`Error::Parameter`], [`Error::Math`] or [`Error::Labrador`] for $q$ not a prime $\equiv 5
    /// \pmod 8$ in $(2^{16}, 2^{62})$ or a length without parameters at the level.
    pub fn new(len: usize, q: u64, security: Security, seed: [u8; 32]) -> Result<Self> {
        Self::with_params(Params::derive(len, q, security)?, security, seed)
    }

    /// Given parameters (validated, and with $r/|C| \le 2^{-\lambda}$ for their $n$ columns) and
    /// the matrices from `seed`.
    ///
    /// # Errors
    /// As [`PublicParams::new`].
    pub fn with_params(params: Params, security: Security, seed: [u8; 32]) -> Result<Self> {
        params.validate()?;
        if !security.challenges_suffice(params.n) {
            return Err(Error::Parameter(
                "too many columns for the challenges at this level",
            ));
        }
        let ring = Ring::new(params.q, crate::params::N)?;
        let key = Key::expand(&params, &seed)?;
        Ok(Self {
            params,
            security,
            seed,
            ring,
            key,
            layout: Layout::choose(&params.witness_lengths()),
            jali: OnceLock::new(),
        })
    }

    /// The same parameters with another layout of jali's statement (the default is
    /// [`Layout::choose`]); prover and verifier must use the same.
    ///
    /// # Errors
    /// [`Error::Parameter`] for a layout that does not hold the witness or exceeds jali's limits
    /// (1024 vectors, $2^{24}$ coefficients).
    pub fn with_layout(mut self, layout: Layout) -> Result<Self> {
        let total: usize = self.params.witness_lengths().iter().sum();
        // jali's largest multiplicity (`statement::MAX_MULTIPLICITY`, not exported).
        if layout.n == 0
            || layout.r == 0
            || layout.r > 1024
            || layout.r.checked_mul(layout.n).is_none_or(|x| x < total)
            || layout.r * layout.n * crate::params::N > jali_labrador::MAX_WITNESS_COEFFICIENTS
        {
            return Err(Error::Parameter("layout"));
        }
        self.layout = layout;
        Ok(self)
    }

    /// The parameters.
    pub fn params(&self) -> &Params {
        &self.params
    }

    /// The security rule.
    pub fn security(&self) -> Security {
        self.security
    }

    /// The seed of the matrices.
    pub fn seed(&self) -> &[u8; 32] {
        &self.seed
    }

    /// $\mathcal R_q$ with its exact products.
    pub fn ring(&self) -> &Ring {
        &self.ring
    }

    /// The matrices.
    pub fn key(&self) -> &Key {
        &self.key
    }

    /// The prover's key: $A$ in the transform domain, with the primes that products by digits
    /// of the polynomial need, in kafes-math's word form (32-bit residues, products summed in
    /// 64-bit integers) where the digits allow it, and $B$ in the transform domain, with the
    /// primes that products by digits of the inner commitments need, so that a commitment
    /// transforms neither.
    ///
    /// # Errors
    /// Arithmetic errors.
    pub fn prover_key(&self) -> Result<ProverKey> {
        let p = &self.params;
        let digit_bound = crate::commit::digit_bound;
        Ok(ProverKey {
            a: self
                .ring
                .prepare_short_words(&self.key.a, digit_bound(p.q, p.b, p.f))?,
            b: self
                .ring
                .prepare_short(&self.key.b, digit_bound(p.q, p.bu, p.fu))?,
        })
    }

    /// Makes what the first proof or verification under these parameters makes otherwise, and
    /// every later one shares: the matrices $A$, $B$ and $D$ as jali's public matrices, a second
    /// copy of their coefficients with their transforms. Proofs and decisions are the same with
    /// or without this call, which only moves the time out of the first of them. LaBRADOR's own
    /// matrices are kept transformed too, from the first proof or verification that reads them.
    /// A clone shares what its original had made.
    ///
    /// # Errors
    /// As [`PublicParams::labrador_ring`].
    pub fn prepare(&self) -> Result<()> {
        self.jali_key().map(|_| ())
    }

    /// What jali keeps for these parameters, made at the first call.
    fn jali_key(&self) -> Result<&JaliKey> {
        if let Some(jali) = self.jali.get() {
            return Ok(jali);
        }
        let jali = JaliKey::new(self.labrador_ring()?, &self.key, &self.labrador_seed())?;
        Ok(self.jali.get_or_init(|| Arc::new(jali)))
    }

    /// The layout of the witness in jali's statement.
    pub fn layout(&self) -> Layout {
        self.layout
    }

    /// jali's ring $\mathcal R_q$.
    ///
    /// # Errors
    /// [`Error::Labrador`] for $q \ge 2^{62}$, which jali-labrador does not take.
    pub fn labrador_ring(&self) -> Result<Arc<jali_labrador::Rq>> {
        Ok(jali_labrador::Rq::new(self.params.q, crate::params::N)?)
    }

    /// jali's seed for its own public matrices.
    pub fn labrador_seed(&self) -> [u8; 32] {
        let mut out = [0u8; 32];
        ShakePrg::new(&self.seed, LABRADOR_DOMAIN, 0).fill_bytes(&mut out);
        out
    }
}

/// The prover's key.
#[derive(Clone, Debug)]
pub struct ProverKey {
    /// $A$ in the transform domain.
    pub(crate) a: Prepared,
    /// $B$ in the transform domain.
    pub(crate) b: Prepared,
}

/// jali's context for a transcript: [`LABRADOR_DOMAIN`] and the digest.
pub fn labrador_context(t: &Transcript) -> Vec<u8> {
    let mut out = LABRADOR_DOMAIN.to_vec();
    out.extend_from_slice(&t.digest());
    out
}

/// An evaluation proof.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Proof {
    /// $u_2$ and $\beta^2$.
    pub front: FrontProof,
    /// jali's LaBRADOR proof of the reduced relation.
    pub labrador: jali_labrador::Proof,
}

impl Proof {
    /// The front end's encoding, then jali's.
    pub fn to_bytes(&self, params: &Params) -> Vec<u8> {
        let mut out = self.front.to_bytes(params);
        out.extend_from_slice(self.labrador.as_bytes());
        out
    }

    /// The proof of [`Proof::to_bytes`].
    ///
    /// # Errors
    /// [`Error::Encoding`].
    pub fn from_bytes(params: &Params, bytes: &[u8]) -> Result<Self> {
        let at = FrontProof::encoded_len(params);
        if bytes.len() <= at {
            return Err(Error::Encoding);
        }
        Ok(Self {
            front: FrontProof::from_bytes(params, &bytes[..at])?,
            labrador: jali_labrador::Proof::from_bytes(bytes[at..].to_vec())?,
        })
    }
}

/// The LaBRADOR part of the prover, from the front end's output: the statement of the reduced
/// relation in jali's form, with the key's rows as jali keeps them ([`PublicParams::prepare`]),
/// the witness's, and jali's proof.
///
/// # Errors
/// [`Error::Labrador`] (among them $q \ge 2^{62}$).
pub fn prove_labrador(
    pp: &PublicParams,
    com: &Commitment,
    x: u64,
    front: &FrontEnd,
) -> Result<jali_labrador::Proof> {
    let jali = pp.jali_key()?;
    let statement = statement(pp, jali, com, x, front.y, &front.proof, &front.challenges)?;
    let witness = pp
        .layout()
        .jali_witness(&jali.ring, pp.params(), &front.witness)?;
    Ok(jali.prepared.prove(
        &statement,
        &witness,
        &labrador_context(&front.transcript),
        &pp.security().labrador,
    )?)
}

/// Prove the evaluation of the committed polynomial at `x`: returns $y = f(x)$ and the proof.
///
/// # Errors
/// [`Error::Shape`] for inputs of the wrong size; [`Error::Labrador`] (among them $q \ge
/// 2^{62}$).
pub fn prove(
    pp: &PublicParams,
    com: &Commitment,
    opening: &Opening,
    poly: &[u64],
    x: u64,
) -> Result<(u64, Proof)> {
    let front = prove_front(pp, com, opening, poly, x)?;
    let labrador = prove_labrador(pp, com, x, &front)?;
    Ok((
        front.y,
        Proof {
            front: front.proof,
            labrador,
        },
    ))
}

/// Verify that `proof` shows $f(x) = y$ for the polynomial committed in `com`.
///
/// # Errors
/// [`Error::InvalidProof`] or [`Error::Labrador`] when the proof is rejected; [`Error::Shape`]
/// for inputs of the wrong size or with residues of $q$ or more, which no decoder returns.
pub fn verify(pp: &PublicParams, com: &Commitment, x: u64, y: u64, proof: &Proof) -> Result<()> {
    let p = pp.params();
    com.check(p)?;
    proof.front.check(p)?;
    if x >= p.q || y >= p.q {
        return Err(Error::Shape("point and value must be residues below q"));
    }
    p.check_norm(proof.front.norm_sq, pp.security())?;
    let (mut t, cs) = transcript(pp, com, x, y, &proof.front.u2, proof.front.attempt);
    absorb_norm(&mut t, proof.front.norm_sq);
    let jali = pp.jali_key()?;
    let statement = statement(pp, jali, com, x, y, &proof.front, &cs)?;
    jali.prepared.verify(
        &statement,
        &proof.labrador,
        &labrador_context(&t),
        &pp.security().labrador,
    )?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{commit, params::N, relation::Relation};

    const Q32: u64 = 4_294_967_197;
    const Q48: u64 = 281_474_976_710_597;
    const Q62: u64 = 4_611_686_018_427_387_733;

    fn polynomial(q: u64, len: usize) -> Vec<u64> {
        let mut prg = ShakePrg::new(&[5; 32], b"kafes-greyhound/test/polynomial", 0);
        (0..len * N).map(|_| prg.next_u64() % q).collect()
    }

    /// The statement with the key's rows by reference ([`statement`]) against the relation
    /// written out ([`Relation::into_jali`]), at 32, 48 and 62 bits, 128 and 100 bits of
    /// security, and layouts from one vector of jali's to 24, which cut the rows: jali proves both
    /// to the same bytes, twice with the matrices it keeps, and each form verifies the proof and
    /// refuses it for another value.
    #[test]
    fn the_keys_rows_by_reference_give_the_same_proofs() {
        for (q, len, security, multiplicities) in [
            (Q32, 64usize, Security::bits128(), &[1usize, 8, 24][..]),
            (Q32, 32, Security::bits100(), &[3]),
            (Q48, 16, Security::bits128(), &[8]),
            (Q62, 16, Security::bits100(), &[5]),
        ] {
            let base = PublicParams::new(len, q, security, [7; 32]).unwrap();
            let pk = base.prover_key().unwrap();
            let f = polynomial(q, len);
            let (com, opening) = commit(&base, &pk, &f).unwrap();
            let front = prove_front(&base, &com, &opening, &f, 43).unwrap();
            let (context, policy) = (labrador_context(&front.transcript), security.labrador);
            for &r in multiplicities {
                let layout = Layout::with_multiplicity(&base.params().witness_lengths(), r);
                let pp = base.clone().with_layout(layout).unwrap();
                let jali = pp.jali_key().unwrap();
                let forms = |y: u64| {
                    let (proof, cs) = (&front.proof, &front.challenges);
                    let written_out = Relation::with_challenges(&pp, &com, 43, y, proof, cs)
                        .unwrap()
                        .into_jali(&jali.ring, &layout)
                        .unwrap();
                    let by_reference = statement(&pp, jali, &com, 43, y, proof, cs).unwrap();
                    (written_out, by_reference)
                };
                let (written_out, by_reference) = forms(front.y);
                let witness = layout
                    .jali_witness(&jali.ring, pp.params(), &front.witness)
                    .unwrap();
                let seed = pp.labrador_seed();
                let want =
                    jali_labrador::prove(&written_out, &witness, &seed, &context, &policy).unwrap();
                for _ in 0..2 {
                    let got = jali
                        .prepared
                        .prove(&by_reference, &witness, &context, &policy)
                        .unwrap();
                    assert_eq!(got.as_bytes(), want.as_bytes(), "q {q} len {len} r {r}");
                }
                let (other_out, other_reference) = forms((front.y + 1) % q);
                for (st, ok) in [(&written_out, true), (&other_out, false)] {
                    let got = jali_labrador::verify(st, &want, &seed, &context, &policy);
                    assert_eq!(got.is_ok(), ok, "written out, q {q} len {len} r {r}");
                }
                for (st, ok) in [(&by_reference, true), (&other_reference, false)] {
                    let got = jali.prepared.verify(st, &want, &context, &policy);
                    assert_eq!(got.is_ok(), ok, "by reference, q {q} len {len} r {r}");
                }
            }
        }
    }

    /// [`PublicParams::prepare`] changes no proof, and what it makes is kept, shared with the
    /// clones made after it, and may be made by several threads that verify first.
    #[test]
    fn what_jali_keeps_is_shared() {
        let len = 16;
        let f = polynomial(Q32, len);
        let pp = PublicParams::new(len, Q32, Security::bits128(), [9; 32]).unwrap();
        let prepared = pp.clone();
        prepared.prepare().unwrap();
        let first: *const JaliKey = prepared.jali_key().unwrap();
        prepared.prepare().unwrap();
        assert!(core::ptr::eq(first, prepared.jali_key().unwrap()));
        assert!(core::ptr::eq(first, prepared.clone().jali_key().unwrap()));
        assert!(pp.jali.get().is_none(), "a clone made before keeps its own");
        let (com, opening) = commit(&pp, &pp.prover_key().unwrap(), &f).unwrap();
        let (y, proof) = prove(&prepared, &com, &opening, &f, 43).unwrap();
        std::thread::scope(|threads| {
            for _ in 0..4 {
                threads.spawn(|| verify(&pp, &com, 43, y, &proof).unwrap());
            }
        });
        assert_eq!(prove(&pp, &com, &opening, &f, 43).unwrap(), (y, proof));
    }
}
