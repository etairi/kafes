//! `Proof::from_bytes` and `verify` on any input, the first byte choosing: the rest as it is, or
//! the honest proof's front end followed by the rest as jali's LaBRADOR proof, which jali's
//! verifier parses. Never panic, what decodes encodes back to the same bytes, and the verifier
//! accepts no encoding but the honest proof's.
#![no_main]

mod common;

use common::GREYHOUND;
use kafes_greyhound::{FrontProof, Proof, verify};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let g = &*GREYHOUND;
    let p = g.pp.params();
    let Some((flag, rest)) = data.split_first() else {
        return;
    };
    let bytes = if flag & 1 == 0 {
        rest.to_vec()
    } else {
        let mut b = g.proof[..FrontProof::encoded_len(p)].to_vec();
        b.extend_from_slice(rest);
        b
    };
    if let Ok(proof) = Proof::from_bytes(p, &bytes) {
        assert_eq!(proof.to_bytes(p), bytes);
        if verify(&g.pp, &g.com, g.x, g.y, &proof).is_ok() {
            assert_eq!(bytes, g.proof);
        }
    }
});
