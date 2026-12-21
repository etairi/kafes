//! `Commitment::from_bytes` on any input, the first byte choosing: the rest as it is, or as edits
//! of the honest commitment's encoding (`common::edit_bytes`), which reach the decoder's checks
//! past the length. Never panics, what it accepts encodes back to the same bytes, and a decoded
//! commitment other than the honest one never takes the honest proof.
#![no_main]

mod common;

use common::{GREYHOUND, edit_bytes};
use kafes_greyhound::{Commitment, Proof, verify};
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
        edit_bytes(g.com.to_bytes(p), rest)
    };
    if let Ok(com) = Commitment::from_bytes(p, &bytes) {
        assert_eq!(com.to_bytes(p), bytes);
        if com != g.com {
            let proof = Proof::from_bytes(p, &g.proof).unwrap();
            assert!(verify(&g.pp, &com, g.x, g.y, &proof).is_err());
        }
    }
});
