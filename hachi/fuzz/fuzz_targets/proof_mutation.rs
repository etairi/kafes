//! The honest proof of an opening of `common::OPENINGS`, the first byte choosing it, with the rest
//! XORed into it word by word from a position it gives (`common::xor_words`) or as edits
//! (`common::edit_words`: XORed words, a cut or an extension): decoding and verifying never
//! panic, what decodes encodes back to the same words, and the verifier rejects every changed
//! proof.
#![no_main]

mod common;

use common::{OPENINGS, edit_words, xor_words};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Some((&flag, rest)) = data.split_first() else {
        return;
    };
    let o = &OPENINGS[usize::from(flag >> 1) % OPENINGS.len()];
    let words = if flag & 1 == 0 {
        xor_words(o.words.clone(), 0, rest)
    } else {
        edit_words(o.words.clone(), rest)
    };
    if let Ok(proof) = o.pcs.proof_from_words(&words) {
        assert_eq!(o.pcs.proof_to_words(&proof), words);
        if o.verify(&o.com, &proof).is_ok() {
            assert_eq!(words, o.words);
        }
    }
});
