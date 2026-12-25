//! Packed signed integers: the canonical bytes of the integer parts of commitments and proofs.
//!
//! A signed value $x$ with $\lvert x \rvert \le B$ is written as $x + B \in [0, 2B]$ in
//! $W = \lceil \log_2(2B + 1) \rceil$ bits (the bit length of $2B$, and no bits for $B = 0$),
//! least significant bit first, the values one after the other, and the last byte padded with
//! zero bits. Reading rejects a value above $2B$, a non-zero padding bit, and any length other than
//! $\lceil n W / 8 \rceil$ bytes for $n$ values, so every sequence of values in range has exactly
//! one encoding.

use crate::error::{Error, Result};

/// The width $W$ of a value of absolute value at most `bound`: the bit length of $2B$.
pub(crate) fn width(bound: u128) -> u32 {
    128 - (bound << 1).leading_zeros()
}

/// The number of bytes of `count` values of absolute value at most `bound`.
pub(crate) fn packed_len(count: usize, bound: u128) -> usize {
    (count * width(bound) as usize).div_ceil(8)
}

/// The values, each of absolute value at most `bound` (with $2B < 2^{127}$), packed.
///
/// # Panics
/// If a value lies outside $[-B, B]$: callers pack only values they checked or computed within
/// their bounds.
pub(crate) fn pack<'a>(values: impl IntoIterator<Item = &'a i128>, bound: u128) -> Vec<u8> {
    let w = width(bound);
    let values = values.into_iter();
    let mut out = Vec::with_capacity((values.size_hint().0 * w as usize).div_ceil(8));
    // The bits not yet written, least significant first: fewer than 64 between values, so that
    // a value of at most 127 bits fits after them, or straddles the 128 bits by at most 63.
    let mut acc: u128 = 0;
    let mut filled: u32 = 0;
    for &x in values {
        assert!(
            x.unsigned_abs() <= bound,
            "a packed value lies within its bound"
        );
        if w == 0 {
            continue;
        }
        let v = (x + bound as i128) as u128;
        acc |= v << filled;
        if filled + w > 128 {
            // The low 128 - filled bits of v are in acc: write 64 bits, and the rest of v follows
            // the 64 bits left.
            out.extend_from_slice(&(acc as u64).to_le_bytes());
            acc = (acc >> 64) | ((v >> (128 - filled)) << 64);
            filled = filled + w - 64;
        } else {
            filled += w;
        }
        while filled >= 64 {
            out.extend_from_slice(&(acc as u64).to_le_bytes());
            acc >>= 64;
            filled -= 64;
        }
    }
    out.extend_from_slice(&acc.to_le_bytes()[..filled.div_ceil(8) as usize]);
    out
}

/// A reader of packed values that never panics.
pub(crate) struct Reader<'a> {
    bytes: &'a [u8],
    bit: usize,
}

impl<'a> Reader<'a> {
    /// A reader at the start of `bytes`.
    pub(crate) fn new(bytes: &'a [u8]) -> Self {
        Self { bytes, bit: 0 }
    }

    /// The next value of absolute value at most `bound`.
    ///
    /// # Errors
    /// [`Error::Shape`] if the bytes end, [`Error::Range`] for a value above $2B$ before the
    /// offset.
    pub(crate) fn take(&mut self, bound: u128) -> Result<i128> {
        let w = width(bound) as usize;
        let end = self
            .bit
            .checked_add(w)
            .filter(|end| *end <= self.bytes.len() * 8)
            .ok_or_else(|| Error::Shape("the encoding ends early".into()))?;
        let mut v: u128 = 0;
        let mut got = 0;
        while got < w {
            let at = self.bit + got;
            let offset = at % 8;
            let take = (8 - offset).min(w - got);
            let byte = u128::from(self.bytes[at / 8] >> offset) & ((1u128 << take) - 1);
            v |= byte << got;
            got += take;
        }
        self.bit = end;
        if v > bound << 1 {
            return Err(Error::Range(format!(
                "a packed value beyond its bound of {bound}"
            )));
        }
        Ok(v as i128 - bound as i128)
    }

    /// The next `count` values of absolute value at most `bound`.
    ///
    /// # Errors
    /// As [`Reader::take`].
    pub(crate) fn take_many(&mut self, count: usize, bound: u128) -> Result<Vec<i128>> {
        (0..count).map(|_| self.take(bound)).collect()
    }

    /// Check that the values filled the bytes, up to zero padding in the last one.
    ///
    /// # Errors
    /// [`Error::Shape`] for bytes left over or a non-zero padding bit.
    pub(crate) fn finish(&self) -> Result<()> {
        if self.bit.div_ceil(8) != self.bytes.len() {
            return Err(Error::Shape("bytes left after the encoding".into()));
        }
        let at = self.bit % 8;
        if at != 0 && self.bytes.last().is_some_and(|b| b >> at != 0) {
            return Err(Error::Shape("a non-zero padding bit".into()));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    //! Round trips at every width from 0 to 127 bits, the lengths, the rejection of values beyond
    //! the bound, of padding and of short or long inputs, by proptest on any values and bytes.
    use super::*;
    use proptest::prelude::*;

    /// The packing bit by bit, the definition that `pack` computes 64 bits at a time.
    fn pack_bitwise(values: &[i128], bound: u128) -> Vec<u8> {
        let w = width(bound);
        let mut bits = Vec::new();
        for &x in values {
            let v = (x + bound as i128) as u128;
            bits.extend((0..w).map(|i| (v >> i) & 1 == 1));
        }
        bits.chunks(8)
            .map(|c| {
                c.iter()
                    .enumerate()
                    .fold(0u8, |b, (i, s)| b | (u8::from(*s) << i))
            })
            .collect()
    }

    #[test]
    fn pack_is_the_bitwise_packing_at_every_width() {
        let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for w in 0..=127u32 {
            let bound = if w <= 1 { 0 } else { (1u128 << (w - 1)) - 1 };
            assert_eq!(width(bound), if bound == 0 { 0 } else { w });
            for count in [0usize, 1, 2, 3, 7, 8, 9, 63, 64, 65, 130] {
                let values: Vec<i128> = (0..count)
                    .map(|i| {
                        let r = (u128::from(next()) << 64) | u128::from(next());
                        let v = if bound == 0 {
                            0
                        } else {
                            (r % (2 * bound + 1)) as i128
                        };
                        match i % 4 {
                            0 => -(bound as i128),
                            1 => bound as i128,
                            _ => v - bound as i128,
                        }
                    })
                    .collect();
                assert_eq!(
                    pack(&values, bound),
                    pack_bitwise(&values, bound),
                    "w {w}, {count}"
                );
            }
        }
    }

    #[test]
    fn widths() {
        assert_eq!(width(0), 0);
        assert_eq!(width(1), 2);
        assert_eq!(width(2), 3);
        assert_eq!(width(3), 3);
        assert_eq!(width(4), 4);
        assert_eq!(width((1 << 126) - 1), 127);
        assert_eq!(packed_len(3, 1), 1);
        assert_eq!(packed_len(5, 1), 2);
    }

    #[test]
    fn bounds_and_padding_are_checked() {
        // Bound 2: width 3, values 0..=4 after the offset. 5, 6 and 7 are refused.
        let bytes = pack(&[-2, 2], 2);
        assert_eq!(bytes, vec![0b100_000]);
        let mut r = Reader::new(&bytes);
        assert_eq!(r.take_many(2, 2).unwrap(), vec![-2, 2]);
        r.finish().unwrap();
        let mut r = Reader::new(&[0b101]);
        assert!(matches!(r.take(2), Err(Error::Range(_))));
        // A padding bit.
        let mut r = Reader::new(&[0b1000_0000]);
        assert_eq!(r.take(2).unwrap(), -2);
        assert!(r.finish().is_err());
        // Short and long inputs.
        let mut r = Reader::new(&[]);
        assert!(matches!(r.take(2), Err(Error::Shape(_))));
        let mut r = Reader::new(&[0, 0]);
        r.take(2).unwrap();
        assert!(r.finish().is_err());
        // Bound 0 takes no bits.
        assert!(pack(&[0, 0, 0], 0).is_empty());
        let mut r = Reader::new(&[]);
        assert_eq!(r.take_many(3, 0).unwrap(), vec![0, 0, 0]);
        r.finish().unwrap();
    }

    proptest! {
        #[test]
        fn values_round_trip(bits in 0u32..126, seed in any::<u64>(), count in 0usize..40) {
            let bound: u128 = if bits == 0 { 0 } else { (1u128 << bits) - 1 + (u128::from(seed) % 3) };
            let mut s = seed;
            let values: Vec<i128> = (0..count)
                .map(|_| {
                    s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    let wide = (u128::from(s) << 64) | u128::from(s.rotate_left(17));
                    if bound == 0 {
                        0
                    } else {
                        (wide % (2 * bound + 1)) as i128 - bound as i128
                    }
                })
                .collect();
            let bytes = pack(&values, bound);
            prop_assert_eq!(bytes.len(), packed_len(count, bound));
            let mut r = Reader::new(&bytes);
            prop_assert_eq!(r.take_many(count, bound).unwrap(), values);
            prop_assert!(r.finish().is_ok());
        }

        #[test]
        fn whatever_reads_packs_back(bytes in proptest::collection::vec(any::<u8>(), 0..64),
                                     bits in 0u32..100, count in 0usize..20) {
            let bound: u128 = if bits == 0 { 0 } else { (1u128 << bits) + 5 };
            let mut r = Reader::new(&bytes);
            if let Ok(values) = r.take_many(count, bound)
                && r.finish().is_ok()
            {
                prop_assert_eq!(pack(&values, bound), bytes);
            }
        }
    }
}
