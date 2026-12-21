//! `TailParams::verify` on any words as the proof, or as the commitment: never panics, and
//! accepts only the honest proof of the honest claim.
#![no_main]

mod common;

use common::{TAIL, words_of};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let t = &*TAIL;
    let (flag, rest) = match data.split_first() {
        Some((f, r)) => (*f, r),
        None => return,
    };
    let words = words_of(rest);
    let accepted = if flag & 1 == 0 {
        t.params
            .verify(&t.field, &[t.claim(None)], &words, &t.context)
            .is_ok()
            .then_some(words == t.proof)
    } else {
        t.params
            .verify(&t.field, &[t.claim(Some(&words))], &t.proof, &t.context)
            .is_ok()
            .then_some(words == t.commitment)
    };
    assert_ne!(accepted, Some(false));
});
