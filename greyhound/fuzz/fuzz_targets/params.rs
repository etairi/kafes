//! `Params::from_bytes` on any input: never panics, and what it accepts is valid and encodes
//! back to the same bytes (one encoding per value).
#![no_main]

use kafes_greyhound::Params;
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let Ok(p) = Params::from_bytes(data) {
        assert!(p.validate().is_ok());
        assert_eq!(p.to_bytes(), data);
    }
});
