//! The honest proof with edits (`common::edit_bytes`: XORed bytes, a cut or an extension):
//! decoding and verifying never panic, and the verifier rejects every changed proof.
#![no_main]

mod common;

use common::{GREYHOUND, edit_bytes};
use kafes_greyhound::{Proof, verify};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let g = &*GREYHOUND;
    let p = g.pp.params();
    let bytes = edit_bytes(g.proof.clone(), data);
    if let Ok(proof) = Proof::from_bytes(p, &bytes)
        && verify(&g.pp, &g.com, g.x, g.y, &proof).is_ok()
    {
        assert_eq!(bytes, g.proof);
    }
});
