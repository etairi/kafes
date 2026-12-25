//! Keccak-f\[1600\] kernels for AArch64: two states at once, one per 64-bit element of each
//! 128-bit register (`keccak_lanes`), with NEON alone or with the SHA3 instructions of Armv8.2
//! (EOR3, RAX1, XAR, BCAX), which fuse three of θ's XORs, θ's rotation and XOR, ρ's XOR and
//! rotation, and χ's AND-NOT and XOR. Each returns, for each of its states, what the portable
//! permutation (the `keccak` crate's) returns, which the tests compare.
//!
//! - `keccak_f1600_x2_neon`: NEON, which every AArch64 processor has: a rotation is a shift left
//!   and a shift right inserted (SHL and SRI).
//! - `keccak_f1600_x2_sha3`: with the SHA3 instructions, where the processor has them (Neoverse
//!   V1, V2, N2, Apple M1 and later, among others).
//! - `keccak_f1600_x3_hybrid`: three states, two with NEON and one in general-purpose registers,
//!   round by round, so that the vector and the integer pipelines work at once.
//!
//! The states are transposed in and out with 128-bit loads, stores and zips.

use core::arch::aarch64::*;

/// Lanes `j` and `j + 1` of a state.
#[inline]
#[target_feature(enable = "neon")]
fn load2(s: &[u64; 25], j: usize) -> uint64x2_t {
    let c = &s[j..j + 2];
    // SAFETY: `c` is two lanes, 16 bytes, and NEON is part of the AArch64 baseline.
    unsafe { vld1q_u64(c.as_ptr()) }
}

/// Writes lanes `j` and `j + 1` of a state.
#[inline]
#[target_feature(enable = "neon")]
fn store2(s: &mut [u64; 25], j: usize, x: uint64x2_t) {
    let c = &mut s[j..j + 2];
    // SAFETY: as in `load2`.
    unsafe { vst1q_u64(c.as_mut_ptr(), x) }
}

/// Two states transposed: element k of `a[i]` is lane i of state k.
#[inline]
#[target_feature(enable = "neon")]
fn load_x2(s: &[[u64; 25]; 2]) -> [uint64x2_t; 25] {
    let mut a = [vdupq_n_u64(0); 25];
    for i in 0..12 {
        let j = 2 * i;
        let (x, y) = (load2(&s[0], j), load2(&s[1], j));
        a[j] = vzip1q_u64(x, y);
        a[j + 1] = vzip2q_u64(x, y);
    }
    a[24] = vcombine_u64(vcreate_u64(s[0][24]), vcreate_u64(s[1][24]));
    a
}

/// The inverse of [`load_x2`].
#[inline]
#[target_feature(enable = "neon")]
fn store_x2(s: &mut [[u64; 25]; 2], a: &[uint64x2_t; 25]) {
    for i in 0..12 {
        let j = 2 * i;
        store2(&mut s[0], j, vzip1q_u64(a[j], a[j + 1]));
        store2(&mut s[1], j, vzip2q_u64(a[j], a[j + 1]));
    }
    s[0][24] = vgetq_lane_u64::<0>(a[24]);
    s[1][24] = vgetq_lane_u64::<1>(a[24]);
}

/// Two states with NEON.
mod neon {
    use core::arch::aarch64::*;

    #[inline]
    #[target_feature(enable = "neon")]
    pub(super) fn xor5(
        a: uint64x2_t,
        b: uint64x2_t,
        c: uint64x2_t,
        d: uint64x2_t,
        e: uint64x2_t,
    ) -> uint64x2_t {
        veorq_u64(veorq_u64(veorq_u64(a, b), veorq_u64(c, d)), e)
    }

    /// $\mathrm{rol}(x, R)$, $L = 64 - R$: $x \ll R$ with $x \gg L$ inserted below it (SLI).
    #[inline]
    #[target_feature(enable = "neon")]
    fn rol<const R: i32, const L: i32>(x: uint64x2_t) -> uint64x2_t {
        vsliq_n_u64::<R>(vshrq_n_u64::<L>(x), x)
    }

    #[inline]
    #[target_feature(enable = "neon")]
    pub(super) fn theta_d(c: uint64x2_t, e: uint64x2_t) -> uint64x2_t {
        veorq_u64(c, rol::<1, 63>(e))
    }

    #[inline]
    #[target_feature(enable = "neon")]
    pub(super) fn theta_xor(a: uint64x2_t, d: uint64x2_t) -> uint64x2_t {
        veorq_u64(a, d)
    }

    #[inline]
    #[target_feature(enable = "neon")]
    pub(super) fn rho<const R: i32, const L: i32>(a: uint64x2_t, d: uint64x2_t) -> uint64x2_t {
        rol::<R, L>(veorq_u64(a, d))
    }

    /// $a \oplus (\lnot b \wedge c)$: BIC is $c$ AND NOT $b$.
    #[inline]
    #[target_feature(enable = "neon")]
    pub(super) fn chi(a: uint64x2_t, b: uint64x2_t, c: uint64x2_t) -> uint64x2_t {
        veorq_u64(a, vbicq_u64(c, b))
    }

    #[inline]
    #[target_feature(enable = "neon")]
    pub(super) fn iota(a: uint64x2_t, rc: u64) -> uint64x2_t {
        veorq_u64(a, vdupq_n_u64(rc))
    }
}

/// Two states with the SHA3 instructions.
mod sha3 {
    use core::arch::aarch64::*;

    #[inline]
    #[target_feature(enable = "neon,sha3")]
    pub(super) fn xor5(
        a: uint64x2_t,
        b: uint64x2_t,
        c: uint64x2_t,
        d: uint64x2_t,
        e: uint64x2_t,
    ) -> uint64x2_t {
        // EOR3: three-way XOR.
        veor3q_u64(veor3q_u64(a, b, c), d, e)
    }

    #[inline]
    #[target_feature(enable = "neon,sha3")]
    pub(super) fn theta_d(c: uint64x2_t, e: uint64x2_t) -> uint64x2_t {
        // RAX1: c XOR rol(e, 1).
        vrax1q_u64(c, e)
    }

    #[inline]
    #[target_feature(enable = "neon,sha3")]
    pub(super) fn theta_xor(a: uint64x2_t, d: uint64x2_t) -> uint64x2_t {
        veorq_u64(a, d)
    }

    /// $\mathrm{rol}(a \oplus d, R) = \mathrm{ror}(a \oplus d, L)$ for $L = 64 - R$: XAR.
    #[inline]
    #[target_feature(enable = "neon,sha3")]
    pub(super) fn rho<const R: i32, const L: i32>(a: uint64x2_t, d: uint64x2_t) -> uint64x2_t {
        vxarq_u64::<L>(a, d)
    }

    #[inline]
    #[target_feature(enable = "neon,sha3")]
    pub(super) fn chi(a: uint64x2_t, b: uint64x2_t, c: uint64x2_t) -> uint64x2_t {
        // BCAX: a XOR (c AND NOT b).
        vbcaxq_u64(a, c, b)
    }

    #[inline]
    #[target_feature(enable = "neon,sha3")]
    pub(super) fn iota(a: uint64x2_t, rc: u64) -> uint64x2_t {
        veorq_u64(a, vdupq_n_u64(rc))
    }
}

/// Keccak-f\[1600\] on two states with NEON.
#[target_feature(enable = "neon")]
pub(crate) fn keccak_f1600_x2_neon(states: &mut [[u64; 25]; 2]) {
    use neon::*;
    let mut a = load_x2(states);
    keccak_f1600_lanes!(a);
    store_x2(states, &a);
}

/// Keccak-f\[1600\] on two states with the SHA3 instructions.
#[target_feature(enable = "neon,sha3")]
pub(crate) fn keccak_f1600_x2_sha3(states: &mut [[u64; 25]; 2]) {
    use sha3::*;
    let mut a = load_x2(states);
    keccak_f1600_lanes!(a);
    store_x2(states, &a);
}

/// One state in general-purpose registers.
mod scalar {
    #[inline(always)]
    pub(super) fn xor5(a: u64, b: u64, c: u64, d: u64, e: u64) -> u64 {
        a ^ b ^ c ^ d ^ e
    }

    #[inline(always)]
    pub(super) fn theta_d(c: u64, e: u64) -> u64 {
        c ^ e.rotate_left(1)
    }

    #[inline(always)]
    pub(super) fn theta_xor(a: u64, d: u64) -> u64 {
        a ^ d
    }

    #[inline(always)]
    pub(super) fn rho<const R: i32, const L: i32>(a: u64, d: u64) -> u64 {
        (a ^ d).rotate_left(R as u32)
    }

    #[inline(always)]
    pub(super) fn chi(a: u64, b: u64, c: u64) -> u64 {
        a ^ (!b & c)
    }

    #[inline(always)]
    pub(super) fn iota(a: u64, rc: u64) -> u64 {
        a ^ rc
    }
}

/// Keccak-f\[1600\] on three states: the first two with NEON, the third in general-purpose
/// registers, a round of each in turn.
#[target_feature(enable = "neon")]
pub(crate) fn keccak_f1600_x3_hybrid(states: &mut [[u64; 25]; 3]) {
    let (two, one) = states.split_at_mut(2);
    let two: &mut [[u64; 25]; 2] = two.try_into().expect("two states");
    let mut v = load_x2(two);
    let mut s = one[0];
    for &rc in crate::RC.iter() {
        {
            use neon::*;
            keccak_round_lanes!(v, rc);
        }
        {
            use scalar::*;
            keccak_round_lanes!(s, rc);
        }
    }
    store_x2(two, &v);
    one[0] = s;
}
