//! The AVX-512 IFMA instructions (VPMADD52LUQ, VPMADD52HUQ) for computations of another crate:
//! a token, [`Ifma`], that exists only in a process whose processor has AVX-512 F and IFMA, whose
//! methods run the instructions on eight 64-bit lanes, and [`vectorize_ifma`], which runs a
//! computation ([`VectorizeIfma`]) compiled for AVX-512 with the token. The other operations of
//! such a computation are plain loops over the lanes, which LLVM vectorizes there.

use crate::{Kernels, kernels, kernels_present};

/// Eight 64-bit lanes.
pub type U64x8 = [u64; 8];

/// The bits below $2^{52}$, which the instructions read of their factors.
const LOW_52: u64 = (1 << 52) - 1;

/// The instructions of AVX-512 IFMA on [`U64x8`], given to a computation of [`vectorize_ifma`]:
/// a value of this type exists only where the processor has them (it has no public constructor),
/// so its methods are safe. Each method returns what its portable definition returns
/// ([`madd52lo_portable`], [`madd52hi_portable`]), which the tests compare.
#[derive(Clone, Copy, Debug)]
pub struct Ifma(pub(crate) ());

impl Ifma {
    /// $acc + (ab \bmod 2^{52})$ lane by lane, wrapping modulo $2^{64}$, for the low 52 bits of
    /// $a$ and $b$ (VPMADD52LUQ).
    #[inline(always)]
    pub fn madd52lo(self, acc: U64x8, a: U64x8, b: U64x8) -> U64x8 {
        #[cfg(target_arch = "x86_64")]
        {
            use core::arch::x86_64::*;
            // SAFETY: an `Ifma` exists only where the processor has AVX-512F and AVX-512 IFMA
            // (`vectorize_ifma_with`), and the loads and the store read and write the 64 bytes of
            // the arrays.
            unsafe {
                let r = _mm512_madd52lo_epu64(
                    _mm512_loadu_si512(acc.as_ptr().cast()),
                    _mm512_loadu_si512(a.as_ptr().cast()),
                    _mm512_loadu_si512(b.as_ptr().cast()),
                );
                let mut out = [0u64; 8];
                _mm512_storeu_si512(out.as_mut_ptr().cast(), r);
                out
            }
        }
        #[cfg(not(target_arch = "x86_64"))]
        madd52lo_portable(acc, a, b)
    }

    /// $acc + \lfloor ab / 2^{52} \rfloor$ lane by lane, wrapping modulo $2^{64}$, for the low 52
    /// bits of $a$ and $b$ (VPMADD52HUQ).
    #[inline(always)]
    pub fn madd52hi(self, acc: U64x8, a: U64x8, b: U64x8) -> U64x8 {
        #[cfg(target_arch = "x86_64")]
        {
            use core::arch::x86_64::*;
            // SAFETY: as in `madd52lo`.
            unsafe {
                let r = _mm512_madd52hi_epu64(
                    _mm512_loadu_si512(acc.as_ptr().cast()),
                    _mm512_loadu_si512(a.as_ptr().cast()),
                    _mm512_loadu_si512(b.as_ptr().cast()),
                );
                let mut out = [0u64; 8];
                _mm512_storeu_si512(out.as_mut_ptr().cast(), r);
                out
            }
        }
        #[cfg(not(target_arch = "x86_64"))]
        madd52hi_portable(acc, a, b)
    }
}

/// The definition of [`Ifma::madd52lo`].
pub fn madd52lo_portable(acc: U64x8, a: U64x8, b: U64x8) -> U64x8 {
    core::array::from_fn(|l| {
        let product = u128::from(a[l] & LOW_52) * u128::from(b[l] & LOW_52);
        acc[l].wrapping_add(product as u64 & LOW_52)
    })
}

/// The definition of [`Ifma::madd52hi`].
pub fn madd52hi_portable(acc: U64x8, a: U64x8, b: U64x8) -> U64x8 {
    core::array::from_fn(|l| {
        let product = u128::from(a[l] & LOW_52) * u128::from(b[l] & LOW_52);
        acc[l].wrapping_add((product >> 52) as u64)
    })
}

/// A computation that [`vectorize_ifma`] runs with an [`Ifma`], compiled for AVX-512 with IFMA.
/// As for [`crate::Vectorize`], [`VectorizeIfma::run`] and what its loops call must be
/// `#[inline(always)]`.
pub trait VectorizeIfma {
    /// What the computation returns.
    type Output;

    /// The computation (`#[inline(always)]`).
    fn run(self, ifma: Ifma) -> Self::Output;
}

/// `op.run(ifma)` compiled for AVX-512 with IFMA, where the processor has them (and
/// `KAFES_SCALAR` is not set), else `None`.
#[inline]
pub fn vectorize_ifma<V: VectorizeIfma>(op: V) -> Option<V::Output> {
    vectorize_ifma_with(kernels(), op)
}

/// [`vectorize_ifma`] with the given kernels, those the processor has among them (for the
/// tests): `None` unless `use_kernels` has `ifma` and the processor has it.
#[inline]
pub fn vectorize_ifma_with<V: VectorizeIfma>(use_kernels: Kernels, op: V) -> Option<V::Output> {
    let have = kernels_present(use_kernels);
    #[cfg(target_arch = "x86_64")]
    if have.ifma {
        // SAFETY: the processor has the instructions that the function is compiled for
        // (`kernels_present`, `crate::vectorize_x86::has_ifma`), and it only runs `op`.
        return Some(unsafe { crate::vectorize_x86::ifma(op) });
    }
    let _ = (have, op);
    None
}
