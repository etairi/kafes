//! The widening dot products of [`crate::dot_u32x8`] with NEON: the low halves of two scalars
//! narrowed into one register (XTN), and the eight words of each of their two rows multiplied by
//! them and added into 64-bit accumulators (UMLAL and UMLAL2 by element), two sets of four, one
//! per scalar of the pair, so that consecutive multiply-accumulates do not wait on each other. A
//! last scalar takes the portable loop. The sums wrap modulo 2^64 as the portable code's do, and
//! are the same in any order.

use core::arch::aarch64::*;

/// [`crate::dot_u32x8`] with NEON (module documentation).
///
/// # Safety
/// The processor must have NEON, as every AArch64 processor has.
#[target_feature(enable = "neon")]
pub(crate) unsafe fn dot_u32x8_neon(scalars: &[u64], rows: &[[u32; 8]]) -> [u64; 8] {
    let n = scalars.len().min(rows.len());
    let zero = vdupq_n_u64(0);
    let (mut a, mut b) = ([zero; 4], [zero; 4]);
    let mut k = 0;
    while k + 2 <= n {
        // SAFETY: scalars k and k + 1 and rows k and k + 1 (sixteen words in a row) are below n.
        let (s, r0, r1, r2, r3) = unsafe {
            let s = vmovn_u64(vld1q_u64(scalars.as_ptr().add(k)));
            let r = rows.as_ptr().add(k).cast::<u32>();
            (
                s,
                vld1q_u32(r),
                vld1q_u32(r.add(4)),
                vld1q_u32(r.add(8)),
                vld1q_u32(r.add(12)),
            )
        };
        a[0] = vmlal_lane_u32::<0>(a[0], vget_low_u32(r0), s);
        a[1] = vmlal_high_lane_u32::<0>(a[1], r0, s);
        a[2] = vmlal_lane_u32::<0>(a[2], vget_low_u32(r1), s);
        a[3] = vmlal_high_lane_u32::<0>(a[3], r1, s);
        b[0] = vmlal_lane_u32::<1>(b[0], vget_low_u32(r2), s);
        b[1] = vmlal_high_lane_u32::<1>(b[1], r2, s);
        b[2] = vmlal_lane_u32::<1>(b[2], vget_low_u32(r3), s);
        b[3] = vmlal_high_lane_u32::<1>(b[3], r3, s);
        k += 2;
    }
    let mut out = [0u64; 8];
    for i in 0..4 {
        let v = vaddq_u64(a[i], b[i]);
        out[2 * i] = vgetq_lane_u64::<0>(v);
        out[2 * i + 1] = vgetq_lane_u64::<1>(v);
    }
    if k < n {
        let s = u64::from(scalars[k] as u32);
        for (o, r) in out.iter_mut().zip(&rows[k]) {
            *o = o.wrapping_add(s * u64::from(*r));
        }
    }
    out
}
