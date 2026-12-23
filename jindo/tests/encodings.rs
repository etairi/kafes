//! Property tests of the encodings (`pcs`, "Encodings") with proptest: commitments and proofs of
//! any values within their ranges round-trip at the lengths the parameters give, the decoders
//! never panic on any bytes and accept only what the encoders write (so no commitment or proof
//! has two encodings), values beyond their ranges are refused by the encoders, and an honest
//! proof with any byte changed either fails to decode or is rejected by the verifier.

mod common;

use common::{CONTEXT, FIELD_128, FIELD_256, Honest, Toy};
use kafes_jindo::{Commitment, Fp, JindoPcs, Proof, Zp};
use proptest::prelude::*;
use std::sync::LazyLock;

/// The schemes of the properties: fields of 128 and 256 bits, one and several rows.
static SCHEMES: LazyLock<Vec<JindoPcs>> =
    LazyLock::new(|| vec![Toy::small(FIELD_128).pcs(), Toy::ranks(FIELD_256).pcs()]);

/// An honest batch of two polynomials at the scheme with several rows.
static HONEST: LazyLock<Honest> = LazyLock::new(|| Honest::new(Toy::ranks(FIELD_256), 2, 140));

/// SplitMix64.
struct Mix(u64);

impl Mix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// A value of absolute value at most `range`: an end of the range or 0 one time in four,
    /// uniform otherwise.
    fn value(&mut self, range: u128) -> i128 {
        let r = range as i128;
        match self.next() % 8 {
            0 => r,
            1 => -r,
            2 => 0,
            _ => {
                let wide = (u128::from(self.next()) << 64) | u128::from(self.next());
                (wide % (2 * range + 1)) as i128 - r
            }
        }
    }

    fn ring(&mut self, count: usize, d: usize, range: u128) -> Vec<Vec<i128>> {
        (0..count)
            .map(|_| (0..d).map(|_| self.value(range)).collect())
            .collect()
    }

    /// A field element: 0, 1 or p - 1 one time in four, otherwise from the bytes of two words
    /// reduced.
    fn element(&mut self, field: &Zp) -> Fp {
        match self.next() % 8 {
            0 => field.zero(),
            1 => field.one(),
            2 => field.neg(&field.one()),
            _ => {
                let bytes: Vec<u8> = (0..field.byte_len().div_ceil(8))
                    .flat_map(|_| self.next().to_le_bytes())
                    .collect();
                field.reduce_biguint(&num_bigint::BigUint::from_bytes_le(&bytes))
            }
        }
    }

    fn elements(&mut self, field: &Zp, count: usize) -> Vec<Fp> {
        (0..count).map(|_| self.element(field)).collect()
    }
}

fn random_commitment(pcs: &JindoPcs, mix: &mut Mix) -> Commitment {
    let c = pcs.params().choices();
    Commitment {
        u: mix.ring(c.m0 * c.kappa, c.d, pcs.params().ranges().u),
    }
}

fn random_proof(pcs: &JindoPcs, mix: &mut Mix, batch: usize) -> Proof {
    let c = pcs.params().choices();
    let r = *pcs.params().ranges();
    let field = pcs.field();
    let g = pcs.params().slots();
    Proof {
        attempt: (mix.next() % u64::from(c.attempts)) as u16,
        blinded: mix.elements(field, batch),
        sub_evaluations: (0..batch * c.m0).map(|_| mix.elements(field, g)).collect(),
        mask_commitment: mix.ring(c.kappa, c.d, r.u),
        mask_evaluation: mix.elements(field, g),
        t_hat: mix.ring(c.mu * c.n0, c.d, r.t_agg),
        z: mix.ring(c.n0, c.d, r.z),
        f: mix.ring(c.m1 + 1, c.d, r.f),
        r: mix.ring(c.mu + c.nu, c.d, r.r),
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(256))]

    #[test]
    fn commitments_round_trip(which in 0usize..2, seed in any::<u64>()) {
        let pcs = &SCHEMES[which];
        let mut mix = Mix(seed);
        let c = random_commitment(pcs, &mut mix);
        let bytes = pcs.commitment_to_bytes(&c).unwrap();
        prop_assert_eq!(bytes.len(), pcs.params().commitment_bytes());
        prop_assert_eq!(pcs.commitment_from_bytes(&bytes).unwrap(), c);
    }

    #[test]
    fn proofs_round_trip(which in 0usize..2, seed in any::<u64>(), batch in 1usize..=3) {
        let pcs = &SCHEMES[which];
        let batch = batch.min(pcs.params().choices().batch);
        let mut mix = Mix(seed);
        let p = random_proof(pcs, &mut mix, batch);
        let bytes = pcs.proof_to_bytes(&p).unwrap();
        prop_assert_eq!(bytes.len(), pcs.params().proof_bytes(batch));
        prop_assert_eq!(pcs.proof_from_bytes(&bytes).unwrap(), p);
    }

    #[test]
    fn whatever_decodes_encodes_back(which in 0usize..2, seed in any::<u64>(), cut in 0usize..4,
                                     noise in proptest::collection::vec(any::<u8>(), 0..64)) {
        let pcs = &SCHEMES[which];
        let mut mix = Mix(seed);
        // Bytes near the right lengths: an honest encoding, cut, extended or with noise.
        let mut bytes = pcs.proof_to_bytes(&random_proof(pcs, &mut mix, 1)).unwrap();
        let mut cbytes = pcs.commitment_to_bytes(&random_commitment(pcs, &mut mix)).unwrap();
        match cut {
            0 => {
                bytes.truncate(bytes.len().saturating_sub(noise.len()));
                cbytes.truncate(cbytes.len().saturating_sub(noise.len()));
            }
            1 => {
                bytes.extend(&noise);
                cbytes.extend(&noise);
            }
            _ => {
                for (i, x) in noise.iter().enumerate() {
                    let at = (mix.next() as usize) % bytes.len();
                    bytes[at] ^= x;
                    let at = (mix.next() as usize + i) % cbytes.len();
                    cbytes[at] ^= x;
                }
            }
        }
        if let Ok(p) = pcs.proof_from_bytes(&bytes) {
            prop_assert_eq!(pcs.proof_to_bytes(&p).unwrap(), bytes);
        }
        if let Ok(c) = pcs.commitment_from_bytes(&cbytes) {
            prop_assert_eq!(pcs.commitment_to_bytes(&c).unwrap(), cbytes);
        }
    }

    #[test]
    fn garbage_never_panics(which in 0usize..2,
                            bytes in proptest::collection::vec(any::<u8>(), 0..4096)) {
        let pcs = &SCHEMES[which];
        let _ = pcs.proof_from_bytes(&bytes);
        let _ = pcs.commitment_from_bytes(&bytes);
    }

    #[test]
    fn honest_proofs_with_a_byte_changed_are_rejected(at in any::<usize>(), bit in 0u8..8) {
        let h = &*HONEST;
        let mut bytes = h.pcs.proof_to_bytes(&h.proof).unwrap();
        let at = at % bytes.len();
        bytes[at] ^= 1 << bit;
        if let Ok(p) = h.pcs.proof_from_bytes(&bytes) {
            // Only a change of the identity block of r may verify (`tests/tamper.rs`,
            // `the_identity_block_of_r_trades_with_h`).
            let nu = h.pcs.params().choices().nu;
            let mut same_but_r2 = p.clone();
            same_but_r2.r[nu..].clone_from_slice(&h.proof.r[nu..]);
            if same_but_r2 != h.proof {
                prop_assert!(h.verify(&p).is_err());
            }
        }
        let mut cbytes = h.pcs.commitment_to_bytes(&h.commitments[0]).unwrap();
        let at = at % cbytes.len();
        cbytes[at] ^= 1 << bit;
        if let Ok(c) = h.pcs.commitment_from_bytes(&cbytes) {
            let commitments = [c, h.commitments[1].clone()];
            prop_assert!(h.pcs.verify(&commitments, &h.point, &h.values, &h.proof, &CONTEXT).is_err());
        }
    }
}

#[test]
fn honest_encodings_round_trip_and_verify() {
    let h = &*HONEST;
    let bytes = h.pcs.proof_to_bytes(&h.proof).unwrap();
    assert_eq!(bytes.len(), h.pcs.params().proof_bytes(2));
    let p = h.pcs.proof_from_bytes(&bytes).unwrap();
    assert_eq!(p, h.proof);
    assert_eq!(h.verify(&p), Ok(()));
    for c in &h.commitments {
        let bytes = h.pcs.commitment_to_bytes(c).unwrap();
        assert_eq!(&h.pcs.commitment_from_bytes(&bytes).unwrap(), c);
    }
}

#[test]
fn encoders_refuse_what_has_no_encoding() {
    let pcs = &SCHEMES[1];
    let mut mix = Mix(1);
    let r = *pcs.params().ranges();
    let good = random_proof(pcs, &mut mix, 2);
    let mut p = good.clone();
    p.z[0][0] = r.z as i128 + 1;
    assert!(pcs.proof_to_bytes(&p).is_err());
    let mut p = good.clone();
    p.f[1].pop();
    assert!(pcs.proof_to_bytes(&p).is_err());
    let mut p = good.clone();
    p.attempt = pcs.params().choices().attempts as u16;
    assert!(pcs.proof_to_bytes(&p).is_err());
    let mut p = good.clone();
    p.blinded.clear();
    p.sub_evaluations.clear();
    assert!(pcs.proof_to_bytes(&p).is_err());
    let mut c = random_commitment(pcs, &mut mix);
    c.u[0][0] = -(r.u as i128) - 1;
    assert!(pcs.commitment_to_bytes(&c).is_err());
    // Bytes of a version other than 1, of a batch of 0 or above the maximum, of an attempt at the
    // maximum.
    let bytes = pcs.proof_to_bytes(&good).unwrap();
    for (at, value) in [(0usize, 2u8), (1, 0), (1, 3), (3, 255)] {
        let mut b = bytes.clone();
        b[at] = value;
        if at == 1 {
            b[2] = 0;
        }
        if at == 3 {
            b[4] = 255;
        }
        assert!(pcs.proof_from_bytes(&b).is_err(), "byte {at} = {value}");
    }
    let mut b = pcs.commitment_to_bytes(&c_ok(pcs)).unwrap();
    b[0] = 0;
    assert!(pcs.commitment_from_bytes(&b).is_err());
}

fn c_ok(pcs: &JindoPcs) -> Commitment {
    random_commitment(pcs, &mut Mix(2))
}
