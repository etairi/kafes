//! The honest tail proof with edits (`common::edit_words`: XORed words, a cut or an extension):
//! verifying never panics, and the verifier rejects every changed proof.
#![no_main]

mod common;

use common::{TAIL, edit_words};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let t = &*TAIL;
    let words = edit_words(t.proof.clone(), data);
    if t.params
        .verify(&t.field, &[t.claim(None)], &words, &t.context)
        .is_ok()
    {
        assert_eq!(words, t.proof);
    }
});
