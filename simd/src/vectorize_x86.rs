//! The functions in which [`crate::vectorize`] runs a computation: each is compiled for an
//! instruction set beyond the x86-64 baseline, and the computation, inlined into it (its
//! [`Vectorize::run`] is `#[inline(always)]`), is compiled for that set too. LLVM then vectorizes
//! its loops with the set's registers, 256 bits for AVX2 and 512 bits for AVX-512, and lowers
//! [`f64::mul_add`] and [`f64::round_ties_even`] to single instructions in place of the library
//! calls of a baseline build. The operations are the same, so the results are too.

use crate::Vectorize;
use crate::ifma::{Ifma, VectorizeIfma};

/// `op.run()` compiled for AVX2, FMA and the scalar instructions of x86-64-v3 (BMI1, BMI2, LZCNT,
/// POPCNT).
#[target_feature(enable = "avx,avx2,fma,bmi1,bmi2,lzcnt,popcnt")]
pub(crate) fn avx2<V: Vectorize>(op: V) -> V::Output {
    op.run()
}

/// `op.run()` compiled for AVX-512 (F, VL, DQ, BW and CD, the set of x86-64-v4) and the
/// instructions of [`avx2`].
#[target_feature(
    enable = "avx,avx2,fma,bmi1,bmi2,lzcnt,popcnt,avx512f,avx512vl,avx512dq,avx512bw,avx512cd"
)]
pub(crate) fn avx512<V: Vectorize>(op: V) -> V::Output {
    op.run()
}

/// `op.run(ifma)` compiled for AVX-512 with IFMA and the instructions of [`avx512`].
#[target_feature(
    enable = "avx,avx2,fma,bmi1,bmi2,lzcnt,popcnt,avx512f,avx512vl,avx512dq,avx512bw,avx512cd,avx512ifma"
)]
pub(crate) fn ifma<V: VectorizeIfma>(op: V) -> V::Output {
    op.run(Ifma(()))
}

/// Whether the processor has the instructions of [`ifma`].
pub(crate) fn has_ifma() -> bool {
    has_avx512() && std::is_x86_feature_detected!("avx512ifma")
}

/// Whether the processor has the instructions of [`avx2`].
pub(crate) fn has_avx2() -> bool {
    std::is_x86_feature_detected!("avx")
        && std::is_x86_feature_detected!("avx2")
        && std::is_x86_feature_detected!("fma")
        && std::is_x86_feature_detected!("bmi1")
        && std::is_x86_feature_detected!("bmi2")
        && std::is_x86_feature_detected!("lzcnt")
        && std::is_x86_feature_detected!("popcnt")
}

/// Whether the processor has the instructions of [`avx512`].
pub(crate) fn has_avx512() -> bool {
    has_avx2()
        && std::is_x86_feature_detected!("avx512f")
        && std::is_x86_feature_detected!("avx512vl")
        && std::is_x86_feature_detected!("avx512dq")
        && std::is_x86_feature_detected!("avx512bw")
        && std::is_x86_feature_detected!("avx512cd")
}
