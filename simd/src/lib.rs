//! The only `unsafe` code of kafes: vector kernels for instruction sets beyond the x86-64
//! baseline, which the other crates call through the safe functions here. A kernel runs on
//! processors that have its instructions, chosen once per process at run time, and returns exactly
//! what the portable code returns (the tests compare them), so proofs do not depend on the
//! processor. Setting the environment variable `KAFES_SCALAR`, to any value, keeps the portable
//! code everywhere. The approach is jali's (`src/simd`), and the kernels are ntru-trapdoor's.
//!
//! - [`keccak_f1600_one`]: Keccak-f\[1600\] on one state, as one of four in the AVX-512VL
//!   four-state kernel (the other three idle), which is faster than the scalar code there.
//! - [`keccak_f1600_many`]: Keccak-f\[1600\] on several states, eight at a time with AVX-512F,
//!   four with AVX-512VL or AVX2, two with NEON on the AArch64 cores where that gains (with the
//!   SHA3 instructions on Apple's), one at a time otherwise.
//! - [`Shake128`] and [`Shake128Reader`]: SHAKE128 of one message on [`keccak_f1600_one`], for the
//!   transcript and the streams of the PRG.
//! - [`Shake128Lanes`]: SHAKE128 of several messages of the same length in lockstep, for the
//!   public matrices, whose entries each read their own stream.
//! - [`keep_below`]: the words of a SHAKE128 block that a rejection sampler keeps, in order, with
//!   AVX-512F eight at a time and compressed, or one by one, which was faster in the benchmarks
//!   and is what a process uses by default.
//! - [`vectorize`]: a computation of another crate ([`Vectorize`]) compiled for AVX-512 or for
//!   AVX2 with FMA, the widest that the processor has, so that the loops of the crates without
//!   `unsafe` code are vectorized with instructions beyond their build's: the arithmetic of
//!   kafes-math and the sumcheck of kafes-hachi run this way.
//! - [`vectorize_ifma`]: the same with AVX-512 IFMA, whose 52-bit multiply-adds a computation
//!   takes from an [`Ifma`] token, for the integer arithmetic of kafes-math's lanes.
//! - [`dot_u32x8`]: sums of products of 32-bit words into eight 64-bit columns, with NEON's
//!   widening multiply-accumulates on AArch64 (UMLAL by element), where the compiler keeps the
//!   portable loop scalar, for the polynomials of kafes-akita's matrices at a point.
//! - [`block_products`]: rows of 32-bit words times vectors of them, lane by lane over blocks of
//!   eight, into 64-bit sums, in register tiles of rows by vectors with AVX-512F, AVX2 or NEON,
//!   for kafes-math's products in the NTT form of its word primes.

#![deny(unsafe_op_in_unsafe_fn)]
#![warn(missing_docs)]

mod blocks;
#[cfg(target_arch = "aarch64")]
mod blocks_arm;
#[cfg(target_arch = "x86_64")]
mod blocks_x86;
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
#[macro_use]
mod keccak_lanes;
#[cfg(target_arch = "aarch64")]
mod dot_arm;
mod halves;
mod ifma;
#[cfg(target_arch = "aarch64")]
mod keccak_arm;
#[cfg(target_arch = "x86_64")]
mod keccak_x86;
#[cfg(target_arch = "x86_64")]
mod select_x86;
mod shake;
#[cfg(target_arch = "x86_64")]
mod vectorize_x86;

pub use blocks::BlockProducts;
pub use ifma::{
    Ifma, U64x8, VectorizeIfma, madd52hi_portable, madd52lo_portable, vectorize_ifma,
    vectorize_ifma_with,
};
pub use shake::{Shake128, Shake128Lanes, Shake128Reader};

use std::sync::OnceLock;

/// The round constants of Keccak-f\[1600\] (FIPS 202), round 0 first.
#[cfg_attr(
    not(any(target_arch = "x86_64", target_arch = "aarch64")),
    allow(dead_code)
)]
pub(crate) const RC: [u64; 24] = [
    0x0000_0000_0000_0001,
    0x0000_0000_0000_8082,
    0x8000_0000_0000_808a,
    0x8000_0000_8000_8000,
    0x0000_0000_0000_808b,
    0x0000_0000_8000_0001,
    0x8000_0000_8000_8081,
    0x8000_0000_0000_8009,
    0x0000_0000_0000_008a,
    0x0000_0000_0000_0088,
    0x0000_0000_8000_8009,
    0x0000_0000_8000_000a,
    0x0000_0000_8000_808b,
    0x8000_0000_0000_008b,
    0x8000_0000_0000_8089,
    0x8000_0000_0000_8003,
    0x8000_0000_0000_8002,
    0x8000_0000_0000_0080,
    0x0000_0000_0000_800a,
    0x8000_0000_8000_000a,
    0x8000_0000_8000_8081,
    0x8000_0000_0000_8080,
    0x0000_0000_8000_0001,
    0x8000_0000_8000_8008,
];

/// The kernels a process uses, decided once ([`kernels`]). Later releases may add kernels, so a
/// choice is formed from [`Kernels::PORTABLE`] or [`kernels`] and its fields set.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Kernels {
    /// Eight states at once with AVX-512F.
    pub x8_avx512: bool,
    /// Four states at once with AVX-512VL on 256-bit registers.
    pub x4_avx512: bool,
    /// Four states at once with AVX2.
    pub x4_avx2: bool,
    /// The kept words of a block ([`keep_below`]) with AVX-512F.
    pub keep_avx512: bool,
    /// [`vectorize`] with AVX2, FMA and the other instructions of x86-64-v3.
    pub vectorize_avx2: bool,
    /// [`vectorize`] with AVX-512 (F, VL, DQ, BW, CD, the set of x86-64-v4), in place of AVX2.
    pub vectorize_avx512: bool,
    /// Two states at once with NEON (AArch64).
    pub x2_neon: bool,
    /// Two states at once with NEON and the SHA3 instructions (AArch64), in place of NEON alone.
    pub x2_sha3: bool,
    /// Three states at once (AArch64): two with NEON and one in general-purpose registers, in
    /// place of two-state kernels for the groups of three.
    pub x3_hybrid: bool,
    /// [`vectorize_ifma`]: AVX-512 with IFMA.
    pub ifma: bool,
    /// [`dot_u32x8`] with NEON (AArch64).
    pub dot_neon: bool,
    /// [`block_products`] with AVX-512F.
    pub blocks_avx512: bool,
    /// [`block_products`] with AVX2, where AVX-512F is not chosen.
    pub blocks_avx2: bool,
    /// [`block_products`] with NEON (AArch64).
    pub blocks_neon: bool,
}

impl Kernels {
    /// No kernel: the portable code everywhere.
    pub const PORTABLE: Self = Self {
        x8_avx512: false,
        x4_avx512: false,
        x4_avx2: false,
        keep_avx512: false,
        vectorize_avx2: false,
        vectorize_avx512: false,
        x2_neon: false,
        x2_sha3: false,
        x3_hybrid: false,
        ifma: false,
        dot_neon: false,
        blocks_avx512: false,
        blocks_avx2: false,
        blocks_neon: false,
    };

    /// The instructions that [`vectorize`] compiles for with these kernels on this processor:
    /// `"avx512"`, `"avx2+fma"`, or `"build"` for the code of the build (whose instructions
    /// depend on its target and `target-cpu`), to record with measurements.
    pub fn vector_instructions(self) -> &'static str {
        let have = kernels_present(self);
        if have.vectorize_avx512 {
            "avx512"
        } else if have.vectorize_avx2 {
            "avx2+fma"
        } else {
            "build"
        }
    }
}

/// Whether `KAFES_SCALAR` is set, read once per process.
fn scalar_forced() -> bool {
    static SET: OnceLock<bool> = OnceLock::new();
    *SET.get_or_init(|| std::env::var_os("KAFES_SCALAR").is_some())
}

/// The kernels of this process: among those whose instructions the processor has, the ones that
/// gain there (on x86-64 all but the AVX-512F `keep_below`, on AArch64 the two-state kernels on
/// the cores with four vector pipelines), none if `KAFES_SCALAR` is set. Decided once per
/// process. The `*_with` functions run any kernel that the processor has, for the tests.
pub fn kernels() -> Kernels {
    static ON: OnceLock<Kernels> = OnceLock::new();
    *ON.get_or_init(|| preferred(capable()))
}

/// The kernels whose instructions the processor has, none if `KAFES_SCALAR` is set: those that
/// the `*_with` functions may run, which the tests compare.
fn capable() -> Kernels {
    static ON: OnceLock<Kernels> = OnceLock::new();
    *ON.get_or_init(|| {
        if scalar_forced() {
            return Kernels::PORTABLE;
        }
        detected()
    })
}

/// The kernels of `capable` that a process uses by default. On x86-64 all but the AVX-512F
/// `keep_below` (the dispatch prefers the widest). On AArch64 the multi-state kernels only on the
/// cores with four vector pipelines, which have the SHA3 instructions: there three states at a
/// time, two with NEON and one in general-purpose registers, then two with NEON, except on
/// Apple's cores, which take two at a time with SHA3. The timings of the tests, per state over
/// many: an Apple M4 took 124 ns portable, 106 ns with NEON and 63 ns with SHA3, a Neoverse V2
/// 515, 224 and 259 ns, and 149 ns with three states, and a Neoverse N1, without SHA3, 399 ns
/// portable and 423 ns with NEON. One state takes the portable code on AArch64 (130 ns on the M4
/// with SHA3 or without).
/// The NEON dot products of [`dot_u32x8`] run on every AArch64 core: kafes-akita's evaluations
/// at a point of chunks of 2048 residues took 0.757 and 1.457 ns per residue with them on a
/// Neoverse V2 and N1, against 2.680 and 2.748 ns with the portable loop.
fn preferred(capable: Kernels) -> Kernels {
    let mut k = capable;
    // The selection of `keep_below` with AVX-512F took longer than the portable one in the
    // benchmarks, on a Sapphire Rapids (4.9 against 4.1 ns a block) and on a Genoa (4.5 against
    // 3.6 ns): the tests run it, a process does not.
    k.keep_avx512 = false;
    if cfg!(target_arch = "aarch64") {
        let (sha3, apple) = (capable.x2_sha3, cfg!(target_vendor = "apple"));
        k.x2_neon = capable.x2_neon && sha3 && !apple;
        k.x2_sha3 = sha3 && apple;
        k.x3_hybrid = capable.x3_hybrid && sha3 && !apple;
    }
    k
}

#[cfg(target_arch = "x86_64")]
fn detected() -> Kernels {
    let avx512f = std::is_x86_feature_detected!("avx512f");
    Kernels {
        x8_avx512: avx512f,
        x4_avx512: avx512f && std::is_x86_feature_detected!("avx512vl"),
        x4_avx2: std::is_x86_feature_detected!("avx2"),
        keep_avx512: avx512f,
        vectorize_avx2: vectorize_x86::has_avx2(),
        vectorize_avx512: vectorize_x86::has_avx512(),
        ifma: vectorize_x86::has_ifma(),
        blocks_avx512: avx512f,
        blocks_avx2: std::is_x86_feature_detected!("avx2"),
        ..Kernels::PORTABLE
    }
}

/// NEON on every AArch64 processor, and the SHA3 instructions where present.
#[cfg(target_arch = "aarch64")]
fn detected() -> Kernels {
    Kernels {
        x2_neon: true,
        x2_sha3: std::arch::is_aarch64_feature_detected!("sha3"),
        x3_hybrid: true,
        dot_neon: true,
        blocks_neon: true,
        ..Kernels::PORTABLE
    }
}

#[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
fn detected() -> Kernels {
    Kernels::PORTABLE
}

/// Keccak-f\[1600\] on one state, the portable permutation of the `keccak` crate.
#[inline]
fn f1600_portable(state: &mut [u64; 25]) {
    keccak::Keccak::new().with_f1600(|f| f(state));
}

/// Keccak-f\[1600\] (FIPS 202) on one state: with the AVX-512VL four-state kernel of [`kernels`],
/// the state as the first of four (the others zero, their results dropped), else the portable
/// permutation. The same state either way. On an EPYC Genoa one state takes 281 ns this way against
/// 540 ns for the portable code; on an EPYC Milan, which has only the AVX2 kernel, 872 ns against
/// 327 ns, so AVX2 keeps the portable code for one state (measured with `timings`).
#[inline]
pub fn keccak_f1600_one(state: &mut [u64; 25]) {
    keccak_f1600_one_with(kernels(), state);
}

/// [`keccak_f1600_one`] with the given kernels, those the processor has among them (for the
/// tests).
#[inline]
pub fn keccak_f1600_one_with(use_kernels: Kernels, state: &mut [u64; 25]) {
    let have = kernels_present(use_kernels);
    #[cfg(target_arch = "x86_64")]
    if have.x4_avx512 {
        let mut four = [*state, [0; 25], [0; 25], [0; 25]];
        // SAFETY: the processor has AVX-512F and AVX-512VL (`kernels_present`), and the kernel
        // reads and writes only the four states of `four`.
        unsafe { keccak_x86::keccak_f1600_x4_avx512(&mut four) };
        *state = four[0];
        return;
    }
    let _ = have;
    f1600_portable(state);
}

/// Keccak-f\[1600\] (FIPS 202) on each of `states`, with the kernels of [`kernels`]: the same
/// states as the portable permutation applied to each.
pub fn keccak_f1600_many(states: &mut [[u64; 25]]) {
    keccak_f1600_with(kernels(), states);
}

/// [`keccak_f1600_many`] with the given kernels, those the processor has among them (for the
/// tests, which compare every choice).
pub fn keccak_f1600_with(use_kernels: Kernels, states: &mut [[u64; 25]]) {
    let have = kernels_present(use_kernels);
    #[cfg_attr(
        not(any(target_arch = "x86_64", target_arch = "aarch64")),
        allow(unused_mut)
    )]
    let mut rest = states;
    #[cfg(target_arch = "x86_64")]
    {
        if have.x8_avx512 {
            let (groups, tail) = core::mem::take(&mut rest).as_chunks_mut::<8>();
            for group in groups {
                // SAFETY: the processor has AVX-512F (`kernels_present`), and the kernel reads and
                // writes only the eight states of `group`.
                unsafe { keccak_x86::keccak_f1600_x8_avx512(group) };
            }
            rest = tail;
        }
        if have.x4_avx512 || have.x4_avx2 {
            let (groups, tail) = core::mem::take(&mut rest).as_chunks_mut::<4>();
            for group in groups {
                if have.x4_avx512 {
                    // SAFETY: the processor has AVX-512F and AVX-512VL (`kernels_present`), and
                    // the kernel reads and writes only the four states of `group`.
                    unsafe { keccak_x86::keccak_f1600_x4_avx512(group) };
                } else {
                    // SAFETY: the processor has AVX2 (`kernels_present`), and the kernel reads and
                    // writes only the four states of `group`.
                    unsafe { keccak_x86::keccak_f1600_x4_avx2(group) };
                }
            }
            rest = tail;
        }
    }
    #[cfg(target_arch = "aarch64")]
    if have.x3_hybrid {
        let (groups, tail) = core::mem::take(&mut rest).as_chunks_mut::<3>();
        for group in groups {
            // SAFETY: NEON is part of the AArch64 baseline, and the kernel reads and writes only
            // the three states of `group`.
            unsafe { keccak_arm::keccak_f1600_x3_hybrid(group) };
        }
        rest = tail;
    }
    #[cfg(target_arch = "aarch64")]
    if have.x2_sha3 || have.x2_neon {
        let (groups, tail) = core::mem::take(&mut rest).as_chunks_mut::<2>();
        for group in groups {
            if have.x2_sha3 {
                // SAFETY: the processor has the SHA3 instructions (`kernels_present`), and the
                // kernel reads and writes only the two states of `group`.
                unsafe { keccak_arm::keccak_f1600_x2_sha3(group) };
            } else {
                // SAFETY: NEON is part of the AArch64 baseline, and the kernel reads and writes
                // only the two states of `group`.
                unsafe { keccak_arm::keccak_f1600_x2_neon(group) };
            }
        }
        rest = tail;
    }
    let _ = have;
    for state in rest {
        f1600_portable(state);
    }
}

/// The kernels of `wanted` that the processor has (and `KAFES_SCALAR` allows).
fn kernels_present(wanted: Kernels) -> Kernels {
    let have = capable();
    Kernels {
        x8_avx512: wanted.x8_avx512 && have.x8_avx512,
        x4_avx512: wanted.x4_avx512 && have.x4_avx512,
        x4_avx2: wanted.x4_avx2 && have.x4_avx2,
        keep_avx512: wanted.keep_avx512 && have.keep_avx512,
        vectorize_avx2: wanted.vectorize_avx2 && have.vectorize_avx2,
        vectorize_avx512: wanted.vectorize_avx512 && have.vectorize_avx512,
        x2_neon: wanted.x2_neon && have.x2_neon,
        x2_sha3: wanted.x2_sha3 && have.x2_sha3,
        x3_hybrid: wanted.x3_hybrid && have.x3_hybrid,
        ifma: wanted.ifma && have.ifma,
        dot_neon: wanted.dot_neon && have.dot_neon,
        blocks_avx512: wanted.blocks_avx512 && have.blocks_avx512,
        blocks_avx2: wanted.blocks_avx2 && have.blocks_avx2,
        blocks_neon: wanted.blocks_neon && have.blocks_neon,
    }
}

/// $\sum_k (s_k \bmod 2^{32}) \, r_{k,t}$ for each column $t < 8$, in `u64` wrapping modulo
/// $2^{64}$, over the scalars $s_k$ and rows $\mathbf r_k$ that both slices have: each product of
/// two 32-bit words is exact, so the sums are exact while they stay below $2^{64}$ (as for rows
/// below $2^{16}$ and at most $2^{16}$ terms). With NEON ([`kernels`]), the products of two scalars
/// run as eight widening multiply-accumulates by element (UMLAL, UMLAL2) into two sets of
/// accumulators, which the compiler does not make of the portable loop, and the portable loop
/// runs elsewhere or with `KAFES_SCALAR`. The same sums either way, which the tests compare.
#[inline]
pub fn dot_u32x8(scalars: &[u64], rows: &[[u32; 8]]) -> [u64; 8] {
    dot_u32x8_with(kernels(), scalars, rows)
}

/// [`dot_u32x8`] with the given kernels, those the processor has among them (for the tests).
#[inline]
pub fn dot_u32x8_with(use_kernels: Kernels, scalars: &[u64], rows: &[[u32; 8]]) -> [u64; 8] {
    #[cfg(target_arch = "aarch64")]
    if kernels_present(use_kernels).dot_neon {
        // SAFETY: NEON is part of the AArch64 baseline, and the kernel reads only the scalars and
        // rows below the shorter length.
        return unsafe { dot_arm::dot_u32x8_neon(scalars, rows) };
    }
    let _ = use_kernels;
    dot_u32x8_portable(scalars, rows)
}

/// The portable loop of [`dot_u32x8`].
#[inline]
fn dot_u32x8_portable(scalars: &[u64], rows: &[[u32; 8]]) -> [u64; 8] {
    let mut out = [0u64; 8];
    for (s, row) in scalars.iter().zip(rows) {
        let s = u64::from(*s as u32);
        for (o, r) in out.iter_mut().zip(row) {
            *o = o.wrapping_add(s * u64::from(*r));
        }
    }
    out
}

/// Sums of products of 32-bit words, lane by lane and block by block: for every row $r$, vector
/// $v$ and coefficient $j$ of `products` ([`BlockProducts`]), and each lane $l < 8$, lane $l$ of
/// `sums[(r * vectors + v) * coefficients + j]` gets $\sum_{b < \mathrm{blocks}} a_{r,j,b,l}
/// \, y_{v,j,b,l}$ added, wrapping modulo $2^{64}$, with $a_{r,j,b,l}$ word $l$ of block $b$ of
/// coefficient $j$ of row $r$ and $y_{v,j,b,l}$ that of vector $v$. Each product of two words is
/// exact in 64 bits, so the sums are exact while they do not wrap (as for words below $2^{28}$ in
/// absolute value and at most 128 blocks). The kernels of [`kernels`] keep two rows by four
/// vectors of sums in registers with AVX-512F or AVX2, two by two with NEON, and multiply-add each
/// block's words as signed 32-bit halves; the portable loop runs otherwise or with
/// `KAFES_SCALAR`. The same sums either way, which the tests compare.
///
/// # Panics
/// If a block that the products read lies outside `products.a` or `products.y`, or `sums` has
/// fewer than rows $\times$ vectors $\times$ coefficients sums.
#[inline]
pub fn block_products(products: &BlockProducts, sums: &mut [[i64; 8]]) {
    block_products_with(kernels(), products, sums);
}

/// [`block_products`] with the given kernels, those the processor has among them (for the
/// tests): AVX-512F, then AVX2, then NEON, else the portable loop.
///
/// # Panics
/// As [`block_products`].
#[inline]
pub fn block_products_with(use_kernels: Kernels, products: &BlockProducts, sums: &mut [[i64; 8]]) {
    products.check(sums.len());
    let have = kernels_present(use_kernels);
    #[cfg(target_arch = "x86_64")]
    {
        if have.blocks_avx512 {
            // SAFETY: the processor has AVX-512F (`kernels_present`), the instructions of the
            // kernel, which reads and writes only within the checked bounds.
            unsafe { blocks_x86::products_avx512(products, sums) };
            return;
        }
        if have.blocks_avx2 {
            // SAFETY: as above, with AVX2.
            unsafe { blocks_x86::products_avx2(products, sums) };
            return;
        }
    }
    #[cfg(target_arch = "aarch64")]
    if have.blocks_neon {
        // SAFETY: NEON is part of the AArch64 baseline, and the kernel reads and writes only within
        // the checked bounds.
        unsafe { blocks_arm::products_neon(products, sums) };
        return;
    }
    let _ = have;
    blocks::portable(products, sums);
}

/// A computation that [`vectorize`] compiles for each instruction set it may choose: the build's
/// own, AVX2 with FMA, and AVX-512.
///
/// [`Vectorize::run`] must be `#[inline(always)]`, and so must every function that its loops call:
/// [`vectorize`] calls `run` inside functions compiled for the chosen instructions, and only what
/// is inlined there is compiled with them. A call that is not inlined runs the build's code, which
/// is slower but returns the same. The instructions decide only the speed: integer operations are
/// exact, and Rust's floating-point operations are the IEEE operations, rounded the same way by
/// every instruction set, without reassociation, with [`f64::mul_add`] fused and
/// [`f64::round_ties_even`] exact on every target. Every choice thus returns the same bits, which
/// the tests of the crates that use it check.
///
/// A computation that splits work over threads (Rayon) should call [`vectorize`] inside each
/// thread's work: a closure that another thread runs is not inlined into the caller's function.
pub trait Vectorize {
    /// What the computation returns.
    type Output;

    /// The computation, `#[inline(always)]` (see the trait's documentation).
    fn run(self) -> Self::Output;
}

/// `op.run()` compiled for the widest vector instructions of [`kernels`] that the processor has:
/// AVX-512, then AVX2 with FMA, else the build's own code ([`Vectorize`]). On AArch64 the build's
/// code already has NEON, which LLVM vectorizes with. The same result in every case.
#[inline]
pub fn vectorize<V: Vectorize>(op: V) -> V::Output {
    vectorize_with(kernels(), op)
}

/// [`vectorize`] with the given kernels, those the processor has among them (for the tests, which
/// compare every choice).
#[inline]
pub fn vectorize_with<V: Vectorize>(use_kernels: Kernels, op: V) -> V::Output {
    let have = kernels_present(use_kernels);
    #[cfg(target_arch = "x86_64")]
    {
        if have.vectorize_avx512 {
            // SAFETY: the processor has the instructions that the function is compiled for
            // (`kernels_present`, `vectorize_x86::has_avx512`), and the function only runs `op`.
            return unsafe { vectorize_x86::avx512(op) };
        }
        if have.vectorize_avx2 {
            // SAFETY: the processor has the instructions that the function is compiled for
            // (`kernels_present`, `vectorize_x86::has_avx2`), and the function only runs `op`.
            return unsafe { vectorize_x86::avx2(op) };
        }
    }
    let _ = have;
    op.run()
}

/// The choices of [`vectorize_with`] to compare in tests: the build's code, AVX2 alone, and
/// AVX-512 (each falls back to a narrower one where the processor lacks its instructions).
pub fn vectorize_choices() -> [Kernels; 3] {
    let mut avx2 = Kernels::PORTABLE;
    avx2.vectorize_avx2 = true;
    let mut avx512 = avx2;
    avx512.vectorize_avx512 = true;
    [Kernels::PORTABLE, avx2, avx512]
}

/// The words of a SHAKE128 block (168 bytes, 21 little-endian 64-bit words) that a rejection
/// sampler keeps, in order: each word ANDed with `mask` and kept if below `q`. The kept words are
/// written to the start of `out` (the words after them are unspecified), and their number and
/// their bits (bit $j$ for word $j$) are returned. The words are compared one by one: the
/// AVX-512F kernel, which compares them eight at a time and compresses them, was slower where
/// measured, so [`kernels`] leaves it out. [`keep_below_with`] runs it: the same output.
#[inline]
pub fn keep_below(block: &[u8; 168], mask: u64, q: u64, out: &mut [u64; 24]) -> (usize, u32) {
    keep_below_with(kernels(), block, mask, q, out)
}

/// [`keep_below`] with the given kernels, those the processor has among them (for the tests).
#[inline]
pub fn keep_below_with(
    use_kernels: Kernels,
    block: &[u8; 168],
    mask: u64,
    q: u64,
    out: &mut [u64; 24],
) -> (usize, u32) {
    #[cfg(target_arch = "x86_64")]
    if kernels_present(use_kernels).keep_avx512 {
        // SAFETY: the processor has AVX-512F (`kernels_present`), and the kernel reads only the
        // block and writes only `out`.
        return unsafe { select_x86::keep_below_avx512(block, mask, q, out) };
    }
    let _ = use_kernels;
    let mut count = 0;
    let mut bits = 0u32;
    for (j, word) in block.as_chunks::<8>().0.iter().enumerate() {
        let w = u64::from_le_bytes(*word) & mask;
        if w < q {
            out[count] = w;
            count += 1;
            bits |= 1 << j;
        }
    }
    (count, bits)
}

/// Adds the products of the halves of `x` and `y`, word by word, to three sums: for each index
/// $t$ below the shortest length, with $x_t = x_1 2^{27} + x_0$ and $y_t = y_1 2^{27} + y_0$ (the
/// halves of the low 54 bits, below $2^{27}$), `low[t]` gets $x_0 y_0$, `middle[t]` gets $x_1
/// y_0 + x_0 y_1$ and `high[t]` gets $x_1 y_1$, wrapping, so that the sums give $\sum x_t y_t =
/// 2^{54} \mathit{high} + 2^{27} \mathit{middle} + \mathit{low}$ for words below $2^{54}$ while
/// they do not wrap. NEON's widening multiplications on AArch64, where the compiler leaves the
/// loop scalar, and the portable loop elsewhere, which [`vectorize`] compiles for AVX2 or AVX-512
/// in a caller's computation: the same sums.
#[inline]
pub fn half_products_acc(
    x: &[u64],
    y: &[u64],
    low: &mut [u64],
    middle: &mut [u64],
    high: &mut [u64],
) {
    #[cfg(target_arch = "aarch64")]
    {
        // SAFETY: NEON is part of the AArch64 baseline.
        unsafe { halves::acc_neon(x, y, low, middle, high) };
    }
    #[cfg(not(target_arch = "aarch64"))]
    halves::acc_portable(x, y, low, middle, high);
}

/// [`half_products_acc`] for each pair $(x_j, y_j)$ of `pairs` in turn: the same sums, those of
/// the products of every pair, the length of each pair's the shortest of that pair and the sums.
/// On AArch64 the pairs are taken four at a time, so that each sum is read and written once for
/// the four.
#[inline]
pub fn half_products_acc_pairs(
    pairs: &[(&[u64], &[u64])],
    low: &mut [u64],
    middle: &mut [u64],
    high: &mut [u64],
) {
    #[cfg(target_arch = "aarch64")]
    {
        // SAFETY: NEON is part of the AArch64 baseline.
        unsafe { halves::acc_pairs_neon(pairs, low, middle, high) };
    }
    #[cfg(not(target_arch = "aarch64"))]
    for (x, y) in pairs {
        halves::acc_portable(x, y, low, middle, high);
    }
}

/// The portable loop of [`half_products_acc`] (for the tests of other crates, which compare).
pub fn half_products_acc_portable(
    x: &[u64],
    y: &[u64],
    low: &mut [u64],
    middle: &mut [u64],
    high: &mut [u64],
) {
    halves::acc_portable(x, y, low, middle, high);
}

#[cfg(test)]
mod tests;

// The README's examples, compiled and run as doctests, so that CI checks them.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
pub struct ReadmeDoctests;
