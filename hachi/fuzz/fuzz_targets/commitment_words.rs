//! `HachiPcs::commitment_from_words` on any input, for the scheme of each opening of
//! `common::OPENINGS`, the first byte choosing the opening and the words: the rest as words, the
//! honest commitment's encoding with the rest XORed into it word by word from a position it gives
//! (`common::xor_words`), or with edits (`common::edit_words`). Never panics, what decodes encodes
//! back to the same words, and a decoded commitment other than the honest one never takes the
//! honest proof.
#![no_main]

mod common;

use common::{OPENINGS, edit_words, words_of, xor_words};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Some((&flag, rest)) = data.split_first() else {
        return;
    };
    let o = &OPENINGS[usize::from(flag >> 2) % OPENINGS.len()];
    let words = match flag & 3 {
        0 => words_of(rest),
        1 => xor_words(o.com_words.clone(), 0, rest),
        _ => edit_words(o.com_words.clone(), rest),
    };
    if let Ok(com) = o.pcs.commitment_from_words(&words) {
        assert_eq!(o.pcs.commitment_to_words(&com), words);
        if com != o.com {
            assert!(o.verify(&com, &o.proof).is_err());
        }
    }
});
