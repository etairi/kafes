//! Encodings of commitments and proofs (paper, App. L.1 and L.2): canonical byte strings in which
//! the schedule fixes every count and every width, so that they carry no header, and whose
//! decoders accept exactly what the encoders write.
//!
//! **Fields.** An encoding is a sequence of fields packed least significant bit first into bytes,
//! without gaps, the last byte padded with zero bits:
//!
//! | field | bits |
//! |---|---|
//! | a residue of $\mathbb F_q$, in $\[0, q)$ | $L_q = 32$, the bit length of $q - 1$ |
//! | an element of $E$, its 4 coordinates in the ring-subfield basis | $4 L_q = 128$ |
//! | a nonce, in $\[0, N_{try})$ | the bit length of $N_{try} - 1$ (none for $N_{try} = 1$) |
//! | a coefficient $z$ of the terminal's response, as $z + \beta$ in $\[0, 2\beta\]$ | the bit length of $2\beta$ |
//!
//! A commitment is its payload ([`crate::Commitment`]): $S_B n_B d_B$ residues by slice, row and
//! coefficient, or at a compressed root the 32 residues of its chain, so 128 bytes. With $L_q =
//! 32$ these are the bytes that the transcript absorbs, 4 per residue, little-endian.
//!
//! **Proof**, in transcript order. For every fold: at a fold of the evaluation trace the tensor
//! reduction (its 4 column partials, then $\ell - 2$ rounds of 2 elements), and nothing in its
//! place at a fold that packs by coefficients, which opens its claim directly. Then the opening
//! payload ($n_D d_D$ residues, or 32 at a compressed level), the nonce, the successor's payload
//! (or at the last fold the terminal's inner state of $B n_A d_A$ residues), the range check (each
//! product stage's $\mu'$ rounds of $a_i$ elements and its children, then the last stage's $\mu'$
//! rounds of $a_{S-1}$ elements and $s_{claim}$), the fused sum-check ($\mu'$ rounds of 3
//! elements) and $v_W$. Then the terminal: its tensor reduction, its $B d_A$ partials, its nonce
//! and the $M d_A$ coefficients of its response. Every count, and whether a fold has a tensor
//! reduction, comes from the schedule ([`Akita::proof_bytes`] gives the length).
//!
//! **Canonical.** A decoder refuses an input of another length, a residue not below $q$, a nonce
//! not below $N_{try}$, a response coefficient outside $\[-\beta, \beta\]$ and nonzero padding, so
//! that every commitment and every proof has exactly one encoding. Values that a decoder refuses
//! cannot reach the verifier through an encoding, and the verifier refuses them anyway.

use crate::fold::FoldProof;
use crate::range::{self, RangeProof, StageProof};
use crate::schedule::{OpeningMethod, Plan};
use crate::sumcheck;
use crate::tensor::TensorProof;
use crate::terminal::TerminalProof;
use crate::{Akita, Error, Result};
use kafes_math::Ext;

use crate::field::{DEGREE, E, P32};

/// $L_q$, the bits of a residue: the bit length of $q - 1$.
pub(crate) const RESIDUE_BITS: u32 = u64::BITS - (P32 - 1).leading_zeros();

/// The bit length of `x`, 0 for 0.
fn bit_length(x: u64) -> u32 {
    u64::BITS - x.leading_zeros()
}

/// Fields packed least significant bit first into bytes (module documentation).
#[derive(Default)]
struct Writer {
    bytes: Vec<u8>,
    pending: u128,
    bits: u32,
}

impl Writer {
    /// Appends the low `width` bits of `value`, for `width` at most 64.
    fn push(&mut self, value: u64, width: u32) {
        debug_assert!(width <= 64, "a field of at most 64 bits");
        let value = if width == 64 {
            value
        } else {
            value & ((1u64 << width) - 1)
        };
        self.pending |= u128::from(value) << self.bits;
        self.bits += width;
        while self.bits >= 8 {
            self.bytes.push(self.pending as u8);
            self.pending >>= 8;
            self.bits -= 8;
        }
    }

    fn residue(&mut self, x: u64) {
        self.push(x, RESIDUE_BITS);
    }

    fn residues(&mut self, xs: &[u64]) {
        for x in xs {
            self.residue(*x);
        }
    }

    fn element(&mut self, x: &E) {
        self.residues(&x.0);
    }

    fn elements(&mut self, xs: &[E]) {
        for x in xs {
            self.element(x);
        }
    }

    fn sumcheck(&mut self, proof: &sumcheck::Proof<DEGREE>) {
        for round in &proof.rounds {
            self.elements(round);
        }
    }

    /// The bytes, the last one padded with zero bits.
    fn finish(mut self) -> Vec<u8> {
        if self.bits > 0 {
            self.bytes.push(self.pending as u8);
        }
        self.bytes
    }
}

/// The inverse of [`Writer`], which refuses what a writer cannot produce.
struct Reader<'a> {
    bytes: &'a [u8],
    at: usize,
    pending: u128,
    bits: u32,
}

impl<'a> Reader<'a> {
    fn new(bytes: &'a [u8]) -> Self {
        Self {
            bytes,
            at: 0,
            pending: 0,
            bits: 0,
        }
    }

    /// The next field of `width` bits, at most 64.
    ///
    /// # Errors
    /// [`Error::Shape`] if the input ends.
    fn take(&mut self, width: u32) -> Result<u64> {
        while self.bits < width {
            let byte = *self
                .bytes
                .get(self.at)
                .ok_or_else(|| Error::Shape("the encoding ends early".into()))?;
            self.pending |= u128::from(byte) << self.bits;
            self.bits += 8;
            self.at += 1;
        }
        let value = (self.pending & ((1u128 << width) - 1)) as u64;
        self.pending >>= width;
        self.bits -= width;
        Ok(value)
    }

    fn residue(&mut self) -> Result<u64> {
        let x = self.take(RESIDUE_BITS)?;
        if x >= P32 {
            return Err(Error::Shape("a residue is not below q".into()));
        }
        Ok(x)
    }

    fn residues(&mut self, count: usize) -> Result<Vec<u64>> {
        (0..count).map(|_| self.residue()).collect()
    }

    fn element(&mut self) -> Result<E> {
        let mut x = Ext([0u64; DEGREE]);
        for c in &mut x.0 {
            *c = self.residue()?;
        }
        Ok(x)
    }

    fn elements(&mut self, count: usize) -> Result<Vec<E>> {
        (0..count).map(|_| self.element()).collect()
    }

    fn sumcheck(&mut self, rounds: Rounds) -> Result<sumcheck::Proof<DEGREE>> {
        Ok(sumcheck::Proof {
            rounds: (0..rounds.rounds)
                .map(|_| self.elements(rounds.message))
                .collect::<Result<_>>()?,
        })
    }

    /// A nonce below `nonces`.
    fn nonce(&mut self, nonces: u32) -> Result<u32> {
        let n = self.take(nonce_bits(nonces))?;
        u32::try_from(n)
            .ok()
            .filter(|n| *n < nonces)
            .ok_or_else(|| Error::Shape("a nonce outside the schedule's set".into()))
    }

    /// Checks that the input ends here, with zero padding.
    ///
    /// # Errors
    /// [`Error::Shape`] for bytes after the fields or nonzero padding bits.
    fn finish(self) -> Result<()> {
        if self.at != self.bytes.len() {
            return Err(Error::Shape(
                "the encoding is longer than its fields".into(),
            ));
        }
        if self.pending != 0 {
            return Err(Error::Shape("nonzero padding bits".into()));
        }
        Ok(())
    }
}

/// The bits of a nonce below $N_{try}$.
fn nonce_bits(nonces: u32) -> u32 {
    bit_length(u64::from(nonces.saturating_sub(1)))
}

/// The bits of a response coefficient of the terminal with bound $\beta$, as $z + \beta \le 2
/// \beta$.
fn response_bits(bound: u64) -> u32 {
    bit_length(2 * bound)
}

/// The rounds of a sum-check and the elements of each, which the schedule fixes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Rounds {
    rounds: usize,
    message: usize,
}

impl Rounds {
    fn elements(self) -> usize {
        self.rounds * self.message
    }
}

/// The counts of the messages of one fold.
#[derive(Clone, Debug, PartialEq, Eq)]
struct FoldCounts {
    /// The rounds of the tensor reduction at a fold of the evaluation trace, `None` at a fold
    /// that packs by coefficients.
    tensor: Option<Rounds>,
    opening: usize,
    nonces: u32,
    next: usize,
    /// The product stages of the range check, with their children.
    stages: Vec<(Rounds, usize)>,
    leaf: Rounds,
    relation: Rounds,
}

/// The counts of the messages of the terminal.
#[derive(Clone, Debug, PartialEq, Eq)]
struct TerminalCounts {
    tensor: Rounds,
    partials: usize,
    nonces: u32,
    response: usize,
    bound: u64,
}

/// The counts of fold `h` of a plan.
fn fold_counts(plan: &Plan, h: usize) -> Result<FoldCounts> {
    let fold = &plan.folds[h];
    let mu = fold.layout.variables;
    let arities = range::arities(fold.b_range)?;
    let (leaf_arity, product) = arities
        .split_last()
        .expect("a range check has a last stage");
    let mut nodes = 1;
    let mut stages = Vec::with_capacity(product.len());
    for arity in product {
        nodes *= arity;
        stages.push((
            Rounds {
                rounds: mu,
                message: *arity,
            },
            nodes,
        ));
    }
    let next = match plan.folds.get(h + 1) {
        Some(next) => next.outer().payload_len(),
        None => {
            let g = &plan.terminal.input;
            g.blocks * g.n_a * g.d_a
        }
    };
    Ok(FoldCounts {
        tensor: match fold.input.method {
            OpeningMethod::Packing { .. } => None,
            OpeningMethod::Trace => Some(Rounds {
                rounds: fold.input.variables - crate::tensor::HEAD,
                message: 2,
            }),
        },
        opening: fold.opening_payload_len(),
        nonces: fold.nonces,
        next,
        stages,
        leaf: Rounds {
            rounds: mu,
            message: *leaf_arity,
        },
        relation: Rounds {
            rounds: mu,
            message: 3,
        },
    })
}

/// The counts of the terminal of a plan.
fn terminal_counts(plan: &Plan) -> TerminalCounts {
    let t = &plan.terminal;
    let g = &t.input;
    TerminalCounts {
        tensor: Rounds {
            rounds: g.variables - crate::tensor::HEAD,
            message: 2,
        },
        partials: g.blocks * g.d_a,
        nonces: t.nonces,
        response: g.width * g.d_a,
        bound: t.bound,
    }
}

/// The bits of one fold's messages.
fn fold_bits(c: &FoldCounts) -> usize {
    let element = DEGREE * RESIDUE_BITS as usize;
    let mut elements = c.tensor.map_or(0, |t| DEGREE + t.elements());
    for (rounds, children) in &c.stages {
        elements += rounds.elements() + children;
    }
    elements += c.leaf.elements() + 1 + c.relation.elements() + 1;
    elements * element
        + (c.opening + c.next) * RESIDUE_BITS as usize
        + nonce_bits(c.nonces) as usize
}

/// The bits of the terminal's messages.
fn terminal_bits(c: &TerminalCounts) -> usize {
    (DEGREE + c.tensor.elements()) * DEGREE * RESIDUE_BITS as usize
        + c.partials * RESIDUE_BITS as usize
        + nonce_bits(c.nonces) as usize
        + c.response * response_bits(c.bound) as usize
}

/// The bytes of every proof on a checked plan ([`Akita::proof_bytes`]).
pub(crate) fn proof_bytes(plan: &Plan) -> usize {
    let folds: usize = (0..plan.folds.len())
        .map(|h| fold_bits(&fold_counts(plan, h).expect("a checked schedule")))
        .sum();
    (folds + terminal_bits(&terminal_counts(plan))).div_ceil(8)
}

fn put_tensor(w: &mut Writer, t: &TensorProof) {
    w.elements(&t.partials);
    w.sumcheck(&t.sumcheck);
}

fn take_tensor(r: &mut Reader<'_>, rounds: Rounds) -> Result<TensorProof> {
    Ok(TensorProof {
        partials: r.elements(DEGREE)?,
        sumcheck: r.sumcheck(rounds)?,
    })
}

fn put_fold(w: &mut Writer, f: &FoldProof, nonces: u32) {
    if let Some(t) = &f.tensor {
        put_tensor(w, t);
    }
    w.residues(&f.opening);
    w.push(u64::from(f.nonce), nonce_bits(nonces));
    w.residues(&f.next);
    for stage in &f.range.stages {
        w.sumcheck(&stage.sumcheck);
        w.elements(&stage.children);
    }
    w.sumcheck(&f.range.leaf);
    w.element(&f.range.image);
    w.sumcheck(&f.relation);
    w.element(&f.value);
}

fn take_fold(r: &mut Reader<'_>, c: &FoldCounts) -> Result<FoldProof> {
    let tensor = c.tensor.map(|t| take_tensor(r, t)).transpose()?;
    let opening = r.residues(c.opening)?;
    let nonce = r.nonce(c.nonces)?;
    let next = r.residues(c.next)?;
    let stages = c
        .stages
        .iter()
        .map(|(rounds, children)| {
            Ok(StageProof {
                sumcheck: r.sumcheck(*rounds)?,
                children: r.elements(*children)?,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let leaf = r.sumcheck(c.leaf)?;
    let image = r.element()?;
    let relation = r.sumcheck(c.relation)?;
    let value = r.element()?;
    Ok(FoldProof {
        tensor,
        opening,
        nonce,
        next,
        range: RangeProof {
            stages,
            leaf,
            image,
        },
        relation,
        value,
    })
}

fn put_terminal(w: &mut Writer, t: &TerminalProof, c: &TerminalCounts) {
    put_tensor(w, &t.tensor);
    w.residues(&t.partials);
    w.push(u64::from(t.nonce), nonce_bits(c.nonces));
    let width = response_bits(c.bound);
    for z in &t.response {
        w.push(z.wrapping_add_unsigned(c.bound) as u64, width);
    }
}

fn take_terminal(r: &mut Reader<'_>, c: &TerminalCounts) -> Result<TerminalProof> {
    let tensor = take_tensor(r, c.tensor)?;
    let partials = r.residues(c.partials)?;
    let nonce = r.nonce(c.nonces)?;
    let width = response_bits(c.bound);
    let response = (0..c.response)
        .map(|_| {
            let x = r.take(width)?;
            if x > 2 * c.bound {
                return Err(Error::Shape(
                    "a response coefficient outside the terminal's bound".into(),
                ));
            }
            // x <= 2 bound < q, so both fit i64.
            Ok(x as i64 - c.bound as i64)
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(TerminalProof {
        tensor,
        partials,
        nonce,
        response,
    })
}

impl Akita {
    /// The bytes of the encoding of a commitment: 4 per residue of the payload, so 128 at a
    /// compressed root (module documentation of `crate::encode`, also in `docs/encodings.md`).
    pub fn commitment_bytes(&self) -> usize {
        (self.plan.folds[0].outer().payload_len() * RESIDUE_BITS as usize).div_ceil(8)
    }

    /// The canonical encoding of a commitment: its residues, 4 bytes each, little-endian. For a
    /// commitment of another scheme it returns some bytes without panicking, which
    /// [`Akita::commitment_from_bytes`] need not accept.
    pub fn commitment_to_bytes(&self, commitment: &crate::Commitment) -> Vec<u8> {
        let mut w = Writer::default();
        w.residues(commitment.payload());
        w.finish()
    }

    /// The inverse of [`Akita::commitment_to_bytes`].
    ///
    /// # Errors
    /// [`Error::Shape`] for any input that [`Akita::commitment_to_bytes`] does not write for a
    /// commitment of this scheme: another length or a residue not below $q$.
    pub fn commitment_from_bytes(&self, bytes: &[u8]) -> Result<crate::Commitment> {
        if bytes.len() != self.commitment_bytes() {
            return Err(Error::Shape(format!(
                "a commitment of {} bytes, not {}",
                bytes.len(),
                self.commitment_bytes()
            )));
        }
        let mut r = Reader::new(bytes);
        let payload = r.residues(self.plan.folds[0].outer().payload_len())?;
        r.finish()?;
        Ok(crate::Commitment::from_payload(payload))
    }

    /// The bytes of the encoding of every proof of this scheme, which depends on the schedule
    /// only (module documentation of `crate::encode`, also in `docs/encodings.md`).
    pub fn proof_bytes(&self) -> usize {
        proof_bytes(&self.plan)
    }

    /// The canonical encoding of a proof (module documentation of `crate::encode`). For a value
    /// that this scheme's prover does not make it returns some bytes without panicking, but the
    /// decoder need not give the value back: values are cut to their fields' widths, and counts
    /// other than the schedule's give another length.
    pub fn proof_to_bytes(&self, proof: &crate::Proof) -> Vec<u8> {
        let mut w = Writer::default();
        for (h, fold) in proof.folds.iter().enumerate() {
            let nonces = self.plan.folds.get(h).map_or(1, |f| f.nonces);
            put_fold(&mut w, fold, nonces);
        }
        put_terminal(&mut w, &proof.terminal, &terminal_counts(&self.plan));
        w.finish()
    }

    /// The inverse of [`Akita::proof_to_bytes`].
    ///
    /// # Errors
    /// [`Error::Shape`] for any input that [`Akita::proof_to_bytes`] does not write for a proof of
    /// this schedule's shape: another length, a residue not below $q$, a nonce not below
    /// $N_{try}$, a response coefficient beyond the terminal's bound, or nonzero padding.
    pub fn proof_from_bytes(&self, bytes: &[u8]) -> Result<crate::Proof> {
        if bytes.len() != self.proof_bytes() {
            return Err(Error::Shape(format!(
                "a proof of {} bytes, not {}",
                bytes.len(),
                self.proof_bytes()
            )));
        }
        let mut r = Reader::new(bytes);
        let folds = (0..self.plan.folds.len())
            .map(|h| take_fold(&mut r, &fold_counts(&self.plan, h)?))
            .collect::<Result<Vec<_>>>()?;
        let terminal = take_terminal(&mut r, &terminal_counts(&self.plan))?;
        r.finish()?;
        Ok(crate::Proof { folds, terminal })
    }
}

#[cfg(test)]
mod tests;
