//! Property tests of the encodings, as jali's `codec_properties`: every encoding round-trips,
//! every decoder refuses what no encoder writes (and so never accepts two encodings of one
//! value), no decoder panics on any input, and the verifier rejects every changed proof.
//!
//! The decoders are those of `docs/encodings.md`: [`Params::from_bytes`],
//! [`Commitment::from_bytes`], [`FrontProof::from_bytes`] and [`Proof::from_bytes`], and the
//! residues of [`encode::unpack`] under them. The tail's decoders run inside
//! [`TailParams::verify`], which `src/tail/tests.rs` and the fuzz target `tail_verify` cover.

use kafes_greyhound::{
    Commitment, FrontProof, Params, Proof, PublicParams, Security, commit, encode, prove, verify,
};
use kafes_math::Poly;
use proptest::prelude::*;
use std::sync::LazyLock;

/// $2^{32} - 99$, $2^{48} - 59$ and $2^{62} - 171$: primes $\equiv 5 \pmod 8$, the last the
/// largest below $2^{62}$.
const MODULI: [u64; 3] = [
    4_294_967_197,
    281_474_976_710_597,
    4_611_686_018_427_387_733,
];

/// Public parameters for 16 ring elements with $f = 3$, an honest commitment and proof of
/// $f(43)$, at each modulus.
struct Fixture {
    pp: PublicParams,
    com: Commitment,
    x: u64,
    y: u64,
    proof: Proof,
}

static FIXTURES: LazyLock<Vec<Fixture>> = LazyLock::new(|| {
    MODULI
        .iter()
        .map(|&q| {
            // f = 3 at every modulus: the fixtures do not depend on the factor that the rule
            // takes, and none of them is slow to prove (docs/performance.md).
            let params = Params::with_expansion(16, q, Security::bits128(), 3).unwrap();
            let pp = PublicParams::with_params(params, Security::bits128(), [9; 32]).unwrap();
            let pk = pp.prover_key().unwrap();
            let f: Vec<u64> = (0..16 * 64u64).map(|i| (i * i + 11) % q).collect();
            let (com, opening) = commit(&pp, &pk, &f).unwrap();
            let x = 43;
            let (y, proof) = prove(&pp, &com, &opening, &f, x).unwrap();
            verify(&pp, &com, x, y, &proof).unwrap();
            Fixture {
                pp,
                com,
                x,
                y,
                proof,
            }
        })
        .collect()
});

/// `count` residues below `q` from a seed (SplitMix64, reduced).
fn residues(q: u64, count: usize, seed: u64) -> Vec<u64> {
    let mut state = seed;
    (0..count)
        .map(|_| {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            (z ^ (z >> 31)) % q
        })
        .collect()
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(512))]

    /// Residues of `bits` bits below any $q \le 2^{\mathrm{bits}}$ round-trip, and the packing has
    /// the length `packed_len` gives.
    #[test]
    fn residues_round_trip(bits in 17u32..=62, top in any::<u64>(), count in 0usize..300, seed in any::<u64>()) {
        let q = (1u64 << (bits - 1)) + 1 + top % ((1u64 << (bits - 1)) - 1);
        let values = residues(q, count, seed);
        let mut out = Vec::new();
        encode::pack(values.iter().copied(), bits, &mut out);
        prop_assert_eq!(out.len(), encode::packed_len(count, bits));
        prop_assert_eq!(encode::unpack(&out, bits, count, q).unwrap(), values);
    }

    /// Any bytes: `unpack` never panics, and what it accepts packs back to the same bytes (one
    /// encoding per value).
    #[test]
    fn residues_from_garbage_are_canonical(bits in 17u32..=62, top in any::<u64>(), count in 0usize..40, bytes in proptest::collection::vec(any::<u8>(), 0..320)) {
        let q = (1u64 << (bits - 1)) + 1 + top % ((1u64 << (bits - 1)) - 1);
        if let Ok(values) = encode::unpack(&bytes, bits, count, q) {
            prop_assert!(values.iter().all(|v| *v < q));
            let mut again = Vec::new();
            encode::pack(values, bits, &mut again);
            prop_assert_eq!(again, bytes);
        }
    }

    /// Any 80 bytes: `Params::from_bytes` never panics, and what it accepts is valid and encodes
    /// back to the same bytes.
    #[test]
    fn params_from_garbage_are_canonical(fields in proptest::array::uniform10(any::<u64>()), small in proptest::array::uniform10(0u64..80)) {
        // Half the fields small, so that some inputs pass the field checks.
        let bytes: Vec<u8> = fields
            .iter()
            .zip(small)
            .enumerate()
            .flat_map(|(i, (f, s))| (if i % 2 == 0 { *f } else { s }).to_le_bytes())
            .collect();
        if let Ok(p) = Params::from_bytes(&bytes) {
            prop_assert!(p.validate().is_ok());
            prop_assert_eq!(p.to_bytes(), bytes);
        }
    }

    /// Parameters of the rule round-trip, and every length but 80 bytes is refused. A fixed
    /// factor ([`Params::with_expansion`]): the choice among them runs jali's planner, which
    /// these cases do not need.
    #[test]
    fn params_round_trip(which in 0usize..3, len in 1usize..100_000, f in 3usize..=8, cut in 0usize..80) {
        let p = Params::with_expansion(len, MODULI[which], Security::bits128(), f);
        prop_assume!(p.is_ok());
        let p = p.unwrap();
        let bytes = p.to_bytes();
        prop_assert_eq!(Params::from_bytes(&bytes).unwrap(), p);
        prop_assert!(Params::from_bytes(&bytes[..cut]).is_err());
        let mut long = bytes.clone();
        long.push(0);
        prop_assert!(Params::from_bytes(&long).is_err());
    }

    /// Commitments and front-end proofs of any residues round-trip, at each modulus.
    #[test]
    fn commitments_and_front_proofs_round_trip(which in 0usize..3, seed in any::<u64>(), norm_sq in any::<u128>(), attempt in 0u8..64) {
        let p = FIXTURES[which].pp.params();
        let polys = |seed| -> Vec<Poly> {
            residues(p.q, p.kappa1 * 64, seed).chunks(64).map(|c| Poly(c.to_vec())).collect()
        };
        let com = Commitment { u1: polys(seed) };
        let bytes = com.to_bytes(p);
        prop_assert_eq!(bytes.len(), Commitment::encoded_len(p));
        prop_assert_eq!(Commitment::from_bytes(p, &bytes).unwrap(), com);
        let front = FrontProof { u2: polys(seed ^ 1), norm_sq, attempt };
        let mut bytes = front.to_bytes(p);
        prop_assert_eq!(bytes.len(), FrontProof::encoded_len(p));
        prop_assert_eq!(FrontProof::from_bytes(p, &bytes).unwrap(), front);
        // The attempt number is the last byte, and 64 or more is refused.
        let last = bytes.len() - 1;
        bytes[last] = 64 + (seed % 192) as u8;
        prop_assert!(FrontProof::from_bytes(p, &bytes).is_err());
    }

    /// Changed encodings of commitments and front-end proofs: the decoders never panic, and what
    /// they accept encodes back to the same bytes.
    #[test]
    fn commitments_and_front_proofs_from_changed_bytes_are_canonical(which in 0usize..3, flips in proptest::collection::vec((any::<usize>(), 0u8..8), 1..8), cut in any::<bool>()) {
        let fx = &FIXTURES[which];
        let p = fx.pp.params();
        let change = |mut bytes: Vec<u8>| {
            for (at, bit) in &flips {
                let n = bytes.len();
                bytes[at % n] ^= 1 << bit;
            }
            if cut {
                bytes.pop();
            }
            bytes
        };
        let bytes = change(fx.com.to_bytes(p));
        if let Ok(com) = Commitment::from_bytes(p, &bytes) {
            prop_assert_eq!(com.to_bytes(p), bytes);
        }
        let bytes = change(fx.proof.front.to_bytes(p));
        if let Ok(front) = FrontProof::from_bytes(p, &bytes) {
            prop_assert_eq!(front.to_bytes(p), bytes);
        }
    }
}

proptest! {
    // Each case runs the verifier.
    #![proptest_config(ProptestConfig::with_cases(48))]

    /// Honest proofs with changed bits, truncated or extended: decoding never panics, and the
    /// verifier rejects every proof that differs from the honest one.
    #[test]
    fn changed_proofs_are_rejected(which in 0usize..3, flips in proptest::collection::vec((any::<usize>(), 0u8..8), 1..4), resize in -2i32..=2) {
        let fx = &FIXTURES[which];
        let p = fx.pp.params();
        let honest = fx.proof.to_bytes(p);
        let mut bytes = honest.clone();
        for (at, bit) in &flips {
            let n = bytes.len();
            bytes[at % n] ^= 1 << bit;
        }
        match resize {
            r if r < 0 => bytes.truncate(bytes.len() - r.unsigned_abs() as usize),
            r => bytes.extend(std::iter::repeat_n(0, r as usize)),
        }
        if bytes == honest {
            return Ok(());
        }
        if let Ok(proof) = Proof::from_bytes(p, &bytes) {
            prop_assert!(verify(&fx.pp, &fx.com, fx.x, fx.y, &proof).is_err());
        }
    }

    /// Random bytes after an honest front-end proof, as jali's part: never accepted.
    #[test]
    fn random_labrador_proofs_are_rejected(which in 0usize..3, tail in proptest::collection::vec(any::<u8>(), 1..4096)) {
        let fx = &FIXTURES[which];
        let p = fx.pp.params();
        let mut bytes = fx.proof.front.to_bytes(p);
        bytes.extend_from_slice(&tail);
        if let Ok(proof) = Proof::from_bytes(p, &bytes) {
            prop_assert!(verify(&fx.pp, &fx.com, fx.x, fx.y, &proof).is_err());
        }
    }
}
