//! The kernels of [`crate::block_products`] for x86-64: the rows and vectors in register tiles of
//! two rows by four vectors (eight sums), the last rows and vectors in smaller tiles. Each block of
//! eight words is sign-extended to 64-bit lanes (VPMOVSXDQ), multiplied lane by lane as signed
//! 32-bit halves (VPMULDQ) and added (VPADDQ), modulo $2^{64}$ as in the portable loop. With
//! AVX-512F a sum of eight lanes is one register; with AVX2 the eight lanes are taken as two halves
//! of four, one after the other, so that a tile's sums and operands fit the sixteen registers.

// The tiles index their registers by row and vector, in loops that the compiler unrolls.
#![allow(clippy::needless_range_loop)]

use crate::blocks::BlockProducts;
use core::arch::x86_64::*;

/// The tiles of `p`: two rows by four vectors, then what is left of the rows and vectors, each tile
/// run by `tile` with its shape.
macro_rules! tiles {
    ($p:expr, $sums:expr, $tile:ident) => {{
        let p = $p;
        let mut r = 0;
        while r < p.rows {
            let rows = (p.rows - r).min(2);
            let mut v = 0;
            while v < p.vectors {
                let vectors = (p.vectors - v).min(4);
                match (rows, vectors) {
                    (2, 4) => $tile::<2, 4>(p, $sums, r, v),
                    (2, 3) => $tile::<2, 3>(p, $sums, r, v),
                    (2, 2) => $tile::<2, 2>(p, $sums, r, v),
                    (2, _) => $tile::<2, 1>(p, $sums, r, v),
                    (_, 4) => $tile::<1, 4>(p, $sums, r, v),
                    (_, 3) => $tile::<1, 3>(p, $sums, r, v),
                    (_, 2) => $tile::<1, 2>(p, $sums, r, v),
                    _ => $tile::<1, 1>(p, $sums, r, v),
                }
                v += vectors;
            }
            r += rows;
        }
    }};
}

/// [`crate::block_products`] with AVX-512F.
#[target_feature(enable = "avx512f")]
pub(crate) fn products_avx512(p: &BlockProducts, sums: &mut [[i64; 8]]) {
    p.check(sums.len());
    if p.is_empty() {
        return;
    }
    tiles!(p, sums, tile_avx512);
}

/// The pointers of a tile for coefficient `j`: the sums of rows `r0..r0 + R` by vectors
/// `v0..v0 + V`, and the first blocks of the rows and of the vectors.
///
/// # Safety
/// `p` has passed `BlockProducts::check` for `sums`, `p` is not empty, `r0 + R <= p.rows`,
/// `v0 + V <= p.vectors` and `j < p.coefficients`.
#[inline(always)]
#[allow(clippy::type_complexity)]
unsafe fn pointers<const R: usize, const V: usize>(
    p: &BlockProducts,
    sums: &mut [[i64; 8]],
    r0: usize,
    v0: usize,
    j: usize,
) -> (
    [[*mut [i64; 8]; V]; R],
    [*const [i32; 8]; R],
    [*const [i32; 8]; V],
) {
    let (s, a, y) = (sums.as_mut_ptr(), p.a.as_ptr(), p.y.as_ptr());
    let mut sp = [[core::ptr::null_mut(); V]; R];
    let mut ap = [core::ptr::null(); R];
    let mut yp = [core::ptr::null(); V];
    for i in 0..R {
        for t in 0..V {
            // SAFETY: the index is below rows x vectors x coefficients, at most `sums.len()`.
            sp[i][t] = unsafe { s.add(((r0 + i) * p.vectors + v0 + t) * p.coefficients + j) };
        }
        // SAFETY: the block lies in `a`, whose last block that the products read `check` bounds.
        ap[i] = unsafe { a.add((r0 + i) * p.a_row + j * p.a_coefficient) };
    }
    for t in 0..V {
        // SAFETY: as for the rows, in `y`.
        yp[t] = unsafe { y.add((v0 + t) * p.y_vector + j * p.y_coefficient) };
    }
    (sp, ap, yp)
}

/// The tile of rows `r0..r0 + R` by vectors `v0..v0 + V`, eight lanes per register.
#[target_feature(enable = "avx512f")]
#[inline]
fn tile_avx512<const R: usize, const V: usize>(
    p: &BlockProducts,
    sums: &mut [[i64; 8]],
    r0: usize,
    v0: usize,
) {
    for j in 0..p.coefficients {
        // SAFETY: `products_avx512` checked `p` and `sums`, and the tile lies in the rows,
        // vectors and coefficients.
        let (sp, ap, yp) = unsafe { pointers::<R, V>(p, sums, r0, v0, j) };
        let mut acc = [[_mm512_setzero_si512(); V]; R];
        for i in 0..R {
            for t in 0..V {
                // SAFETY: a sum of `sums`, 64 bytes; an unaligned load.
                acc[i][t] = unsafe { _mm512_loadu_si512(sp[i][t].cast()) };
            }
        }
        for b in 0..p.blocks {
            let mut x = [_mm512_setzero_si512(); R];
            for i in 0..R {
                // SAFETY: blocks 0 to `blocks - 1` from `ap[i]` lie in `a`; 32 bytes, unaligned.
                x[i] = _mm512_cvtepi32_epi64(unsafe { _mm256_loadu_si256(ap[i].add(b).cast()) });
            }
            let mut z = [_mm512_setzero_si512(); V];
            for t in 0..V {
                // SAFETY: as for the rows, in `y`.
                z[t] = _mm512_cvtepi32_epi64(unsafe { _mm256_loadu_si256(yp[t].add(b).cast()) });
            }
            for i in 0..R {
                for t in 0..V {
                    acc[i][t] = _mm512_add_epi64(acc[i][t], _mm512_mul_epi32(x[i], z[t]));
                }
            }
        }
        for i in 0..R {
            for t in 0..V {
                // SAFETY: as the load of the sum.
                unsafe { _mm512_storeu_si512(sp[i][t].cast(), acc[i][t]) };
            }
        }
    }
}

/// [`crate::block_products`] with AVX2.
#[target_feature(enable = "avx2")]
pub(crate) fn products_avx2(p: &BlockProducts, sums: &mut [[i64; 8]]) {
    p.check(sums.len());
    if p.is_empty() {
        return;
    }
    tiles!(p, sums, tile_avx2);
}

/// The tile of rows `r0..r0 + R` by vectors `v0..v0 + V`, lanes 0 to 3 and then 4 to 7, four lanes
/// per register.
#[target_feature(enable = "avx2")]
#[inline]
fn tile_avx2<const R: usize, const V: usize>(
    p: &BlockProducts,
    sums: &mut [[i64; 8]],
    r0: usize,
    v0: usize,
) {
    for j in 0..p.coefficients {
        // SAFETY: `products_avx2` checked `p` and `sums`, and the tile lies in the rows, vectors
        // and coefficients.
        let (sp, ap, yp) = unsafe { pointers::<R, V>(p, sums, r0, v0, j) };
        for half in 0..2 {
            let mut acc = [[_mm256_setzero_si256(); V]; R];
            for i in 0..R {
                for t in 0..V {
                    // SAFETY: lanes 4 half to 4 half + 3 of a sum of `sums`, 32 bytes, unaligned.
                    acc[i][t] =
                        unsafe { _mm256_loadu_si256(sp[i][t].cast::<i64>().add(4 * half).cast()) };
                }
            }
            for b in 0..p.blocks {
                let mut x = [_mm256_setzero_si256(); R];
                for i in 0..R {
                    // SAFETY: words 4 half to 4 half + 3 of a block that lies in `a`, 16 bytes,
                    // unaligned.
                    x[i] = _mm256_cvtepi32_epi64(unsafe {
                        _mm_loadu_si128(ap[i].add(b).cast::<i32>().add(4 * half).cast())
                    });
                }
                let mut z = [_mm256_setzero_si256(); V];
                for t in 0..V {
                    // SAFETY: as for the rows, in `y`.
                    z[t] = _mm256_cvtepi32_epi64(unsafe {
                        _mm_loadu_si128(yp[t].add(b).cast::<i32>().add(4 * half).cast())
                    });
                }
                for i in 0..R {
                    for t in 0..V {
                        acc[i][t] = _mm256_add_epi64(acc[i][t], _mm256_mul_epi32(x[i], z[t]));
                    }
                }
            }
            for i in 0..R {
                for t in 0..V {
                    // SAFETY: as the load of the sum.
                    unsafe {
                        _mm256_storeu_si256(sp[i][t].cast::<i64>().add(4 * half).cast(), acc[i][t])
                    };
                }
            }
        }
    }
}
