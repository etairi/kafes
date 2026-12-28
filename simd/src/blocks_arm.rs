//! The kernel of [`crate::block_products`] with NEON: the rows and vectors in register tiles of two
//! rows by two vectors, each sum of eight lanes in four registers of two 64-bit lanes, the products
//! of the blocks' words added into them by signed widening multiply-accumulates (SMLAL and
//! SMLAL2), modulo $2^{64}$ as in the portable loop. Four sums take sixteen registers, and their
//! operands eight more, of the thirty-two.

// The tiles index their registers by row and vector, in loops that the compiler unrolls.
#![allow(clippy::needless_range_loop)]

use crate::blocks::BlockProducts;
use core::arch::aarch64::*;

/// [`crate::block_products`] with NEON.
#[target_feature(enable = "neon")]
pub(crate) fn products_neon(p: &BlockProducts, sums: &mut [[i64; 8]]) {
    p.check(sums.len());
    if p.is_empty() {
        return;
    }
    let mut r = 0;
    while r < p.rows {
        let rows = (p.rows - r).min(2);
        let mut v = 0;
        while v < p.vectors {
            let vectors = (p.vectors - v).min(2);
            match (rows, vectors) {
                (2, 2) => tile_neon::<2, 2>(p, sums, r, v),
                (2, _) => tile_neon::<2, 1>(p, sums, r, v),
                (_, 2) => tile_neon::<1, 2>(p, sums, r, v),
                _ => tile_neon::<1, 1>(p, sums, r, v),
            }
            v += vectors;
        }
        r += rows;
    }
}

/// The tile of rows `r0..r0 + R` by vectors `v0..v0 + V`.
#[target_feature(enable = "neon")]
#[inline]
fn tile_neon<const R: usize, const V: usize>(
    p: &BlockProducts,
    sums: &mut [[i64; 8]],
    r0: usize,
    v0: usize,
) {
    let (s, a, y) = (sums.as_mut_ptr(), p.a.as_ptr(), p.y.as_ptr());
    for j in 0..p.coefficients {
        let mut sp = [[core::ptr::null_mut::<i64>(); V]; R];
        let mut ap = [core::ptr::null::<i32>(); R];
        let mut yp = [core::ptr::null::<i32>(); V];
        let mut acc = [[[vdupq_n_s64(0); 4]; V]; R];
        for i in 0..R {
            for t in 0..V {
                // SAFETY: the sum of row r0 + i, vector v0 + t and coefficient j is in `sums`
                // (`products_neon` checked: rows x vectors x coefficients sums), eight words.
                unsafe {
                    sp[i][t] = s
                        .add(((r0 + i) * p.vectors + v0 + t) * p.coefficients + j)
                        .cast::<i64>();
                    for q in 0..4 {
                        acc[i][t][q] = vld1q_s64(sp[i][t].add(2 * q));
                    }
                }
            }
            // SAFETY: the blocks that the products read from this row lie in `a` (checked).
            ap[i] = unsafe {
                a.add((r0 + i) * p.a_row + j * p.a_coefficient)
                    .cast::<i32>()
            };
        }
        for t in 0..V {
            // SAFETY: as for the rows, in `y`.
            yp[t] = unsafe {
                y.add((v0 + t) * p.y_vector + j * p.y_coefficient)
                    .cast::<i32>()
            };
        }
        for b in 0..p.blocks {
            let mut x = [[vdupq_n_s32(0); 2]; R];
            for i in 0..R {
                // SAFETY: block b of this row and coefficient, eight words, lies in `a`.
                unsafe {
                    x[i] = [vld1q_s32(ap[i].add(8 * b)), vld1q_s32(ap[i].add(8 * b + 4))];
                }
            }
            let mut z = [[vdupq_n_s32(0); 2]; V];
            for t in 0..V {
                // SAFETY: as for the rows, in `y`.
                unsafe {
                    z[t] = [vld1q_s32(yp[t].add(8 * b)), vld1q_s32(yp[t].add(8 * b + 4))];
                }
            }
            for i in 0..R {
                for t in 0..V {
                    let (xi, zt) = (x[i], z[t]);
                    let sum = &mut acc[i][t];
                    sum[0] = vmlal_s32(sum[0], vget_low_s32(xi[0]), vget_low_s32(zt[0]));
                    sum[1] = vmlal_high_s32(sum[1], xi[0], zt[0]);
                    sum[2] = vmlal_s32(sum[2], vget_low_s32(xi[1]), vget_low_s32(zt[1]));
                    sum[3] = vmlal_high_s32(sum[3], xi[1], zt[1]);
                }
            }
        }
        for i in 0..R {
            for t in 0..V {
                for q in 0..4 {
                    // SAFETY: as the loads of the sums.
                    unsafe { vst1q_s64(sp[i][t].add(2 * q), acc[i][t][q]) };
                }
            }
        }
    }
}
