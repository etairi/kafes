//! `HachiPcs::proof_from_words` on any input, for the schemes of `common::SCHEMES` (those of the
//! openings, and two with a tail, one in each mode), the first byte choosing the scheme and the
//! words: the rest as words, a proof's encoding with the rest XORed into it word by word from a
//! position after its header (`common::xor_words`), which reaches the checks of the fields, or
//! with edits (`common::edit_words`), which reach those of the header too. Never panics, and what
//! decodes encodes back to the same words.
#![no_main]

mod common;

use common::{SCHEMES, edit_words, words_of, xor_words};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Some((&flag, rest)) = data.split_first() else {
        return;
    };
    let s = &SCHEMES[usize::from(flag >> 2) % SCHEMES.len()];
    let words = match flag & 3 {
        0 => words_of(rest),
        1 => xor_words(s.words.clone(), s.header, rest),
        _ => edit_words(s.words.clone(), rest),
    };
    if let Ok(proof) = s.pcs.proof_from_words(&words) {
        assert_eq!(s.pcs.proof_to_words(&proof), words);
    }
});
