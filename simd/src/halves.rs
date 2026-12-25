//! Sums of the products of the 27-bit halves of words ([`crate::half_products_acc`]): NEON's
//! widening multiplications on AArch64, where the compiler leaves the loop scalar.

/// The bits of a half.
pub(crate) const HALF_BITS: u32 = 27;

/// The halves of `x`, each below $2^{27}$.
#[inline(always)]
pub(crate) fn halves(x: u64) -> (u64, u64) {
    const MASK: u64 = (1 << HALF_BITS) - 1;
    (x & MASK, (x >> HALF_BITS) & MASK)
}

/// The portable loop of [`crate::half_products_acc`] on the first `n` words.
#[inline(always)]
pub(crate) fn acc_portable(
    x: &[u64],
    y: &[u64],
    low: &mut [u64],
    middle: &mut [u64],
    high: &mut [u64],
) {
    for ((((x, y), l), m), h) in x.iter().zip(y).zip(low).zip(middle).zip(high) {
        let ((x0, x1), (y0, y1)) = (halves(*x), halves(*y));
        *l = l.wrapping_add(x0 * y0);
        *m = m.wrapping_add((x1 * y0).wrapping_add(x0 * y1));
        *h = h.wrapping_add(x1 * y1);
    }
}

/// [`crate::half_products_acc`] with NEON, two words at a time: the halves narrowed to 32-bit
/// lanes (XTN and SHRN, then AND), and their products added by UMLAL, then the portable loop on
/// the last word.
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
pub(crate) fn acc_neon(
    x: &[u64],
    y: &[u64],
    low: &mut [u64],
    middle: &mut [u64],
    high: &mut [u64],
) {
    use core::arch::aarch64::*;
    let n = x
        .len()
        .min(y.len())
        .min(low.len())
        .min(middle.len())
        .min(high.len());
    let pairs = n / 2;
    let mask = vdup_n_u32((1 << HALF_BITS) - 1);
    for i in 0..pairs {
        let t = 2 * i;
        // SAFETY: t + 2 <= n, so each access reads or writes two words inside its slice.
        unsafe {
            let xv = vld1q_u64(x.as_ptr().add(t));
            let yv = vld1q_u64(y.as_ptr().add(t));
            let (x0, x1) = (
                vand_u32(vmovn_u64(xv), mask),
                vand_u32(vshrn_n_u64::<27>(xv), mask),
            );
            let (y0, y1) = (
                vand_u32(vmovn_u64(yv), mask),
                vand_u32(vshrn_n_u64::<27>(yv), mask),
            );
            let l = vld1q_u64(low.as_ptr().add(t));
            vst1q_u64(low.as_mut_ptr().add(t), vmlal_u32(l, x0, y0));
            let m = vld1q_u64(middle.as_ptr().add(t));
            vst1q_u64(
                middle.as_mut_ptr().add(t),
                vmlal_u32(vmlal_u32(m, x1, y0), x0, y1),
            );
            let h = vld1q_u64(high.as_ptr().add(t));
            vst1q_u64(high.as_mut_ptr().add(t), vmlal_u32(h, x1, y1));
        }
    }
    let t = 2 * pairs;
    acc_portable(
        &x[t..n],
        &y[t..n],
        &mut low[t..n],
        &mut middle[t..n],
        &mut high[t..n],
    );
}

/// [`crate::half_products_acc_pairs`] with NEON: the pairs four at a time, whose products are
/// added to the sums of two words held in registers, so that each sum is read and written once
/// for the four, then the other pairs one at a time ([`acc_neon`]).
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
pub(crate) fn acc_pairs_neon(
    pairs: &[(&[u64], &[u64])],
    low: &mut [u64],
    middle: &mut [u64],
    high: &mut [u64],
) {
    use core::arch::aarch64::*;
    let (groups, rest) = pairs.as_chunks::<4>();
    let mask = vdup_n_u32((1 << HALF_BITS) - 1);
    for group in groups {
        let n = group
            .iter()
            .fold(low.len().min(middle.len()).min(high.len()), |n, (x, y)| {
                n.min(x.len()).min(y.len())
            });
        for i in 0..n / 2 {
            let t = 2 * i;
            // SAFETY: t + 2 <= n, so each access reads or writes two words inside its slice.
            unsafe {
                let mut l = vld1q_u64(low.as_ptr().add(t));
                let mut m = vld1q_u64(middle.as_ptr().add(t));
                let mut h = vld1q_u64(high.as_ptr().add(t));
                for (x, y) in group {
                    let xv = vld1q_u64(x.as_ptr().add(t));
                    let yv = vld1q_u64(y.as_ptr().add(t));
                    let (x0, x1) = (
                        vand_u32(vmovn_u64(xv), mask),
                        vand_u32(vshrn_n_u64::<27>(xv), mask),
                    );
                    let (y0, y1) = (
                        vand_u32(vmovn_u64(yv), mask),
                        vand_u32(vshrn_n_u64::<27>(yv), mask),
                    );
                    l = vmlal_u32(l, x0, y0);
                    m = vmlal_u32(vmlal_u32(m, x1, y0), x0, y1);
                    h = vmlal_u32(h, x1, y1);
                }
                vst1q_u64(low.as_mut_ptr().add(t), l);
                vst1q_u64(middle.as_mut_ptr().add(t), m);
                vst1q_u64(high.as_mut_ptr().add(t), h);
            }
        }
        // The words past the group's shortest pair, each pair to its own length.
        let t = n / 2 * 2;
        for (x, y) in group {
            acc_portable(
                x.get(t..).unwrap_or(&[]),
                y.get(t..).unwrap_or(&[]),
                low.get_mut(t..).unwrap_or(&mut []),
                middle.get_mut(t..).unwrap_or(&mut []),
                high.get_mut(t..).unwrap_or(&mut []),
            );
        }
    }
    for (x, y) in rest {
        acc_neon(x, y, low, middle, high);
    }
}
