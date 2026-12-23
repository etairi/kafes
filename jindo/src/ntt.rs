//! The negacyclic transforms of the rings of [`crate::rns`], one prime at a time.
//!
//! For a prime $p < 2^{62}$ with $2d \mid p - 1$ and a primitive $2d$-th root of unity $\psi$, the
//! forward transform maps the coefficients of $a \in \mathbb Z_p\[X\]/(X^d + 1)$ to its $d$
//! evaluations $a(\psi^{2 \mathrm{rev}(j) + 1})$, entry $j$ holding the evaluation at the
//! bit-reversed index $\mathrm{rev}(j)$ of $j$ on $\log_2 d$ bits, and the inverse transform maps
//! them back. A negacyclic product is a pointwise product between them, which does not depend on
//! the order of the evaluations, so neither transform permutes. kafes-math's `NttPlan`, which
//! orders the evaluations naturally ($a(\psi^{2j + 1})$ at entry $j$), is the reference of the
//! tests.
//!
//! **Butterflies.** The forward transform is Cooley and Tukey's, with the powers
//! $\psi^{\mathrm{rev}(k)}$ merged into the butterflies (no twist), and the inverse is
//! Gentleman and Sande's with the powers $\psi^{-\mathrm{rev}(k)}$, which undoes the forward stages
//! in reverse order, the last of them with the product by $d^{-1}$. Products by constants are
//! Shoup's, with the constant $\lfloor w 2^{64}/p \rfloor$, and the values are reduced lazily,
//! as Harvey (*Faster arithmetic for number-theoretic transforms*, J. Symbolic Computation 60,
//! 2014) does: a Shoup product $x w - \lfloor x \tilde w / 2^{64} \rfloor p$ of any word $x$ lies
//! in $[0, 2p)$, the forward butterflies keep their values in $[0, 4p)$ and the inverse ones in
//! $[0, 2p)$, which $4p < 2^{64}$ allows, and the last stage brings every value into $[0, p)$. The last two stages
//! of the forward transform and the first two of the inverse run together on blocks of four
//! entries. The transforms run in [`kafes_simd::vectorize`], compiled for AVX2 or AVX-512 where
//! the processor has them: the high halves of the Shoup products stay scalar, and the rest
//! vectorizes. The results are the residues themselves, so they do not depend on how they were
//! computed.

/// A Shoup product $x w \bmod p$ in $[0, 2p)$ for any word $x$, given $w < p < 2^{63}$ and `shoup`
/// $= \lfloor w 2^{64}/p \rfloor$: with $k = \lfloor x\,\mathit{shoup} / 2^{64} \rfloor$, $0 \le
/// x w / p - k < 2$, so $x w - k p \in [0, 2p)$, which the wrapping operations compute exactly.
#[inline(always)]
pub(crate) fn mul_lazy(x: u64, w: u64, shoup: u64, p: u64) -> u64 {
    let k = ((u128::from(x) * u128::from(shoup)) >> 64) as u64;
    x.wrapping_mul(w).wrapping_sub(k.wrapping_mul(p))
}

/// $\lfloor w 2^{64} / p \rfloor$ for $w < p$.
pub(crate) fn shoup(w: u64, p: u64) -> u64 {
    ((u128::from(w) << 64) / u128::from(p)) as u64
}

/// The bit-reversal of $j < d$ on $\log_2 d$ bits, for a power of two $d \ge 2$.
pub(crate) fn bit_reverse(j: usize, d: usize) -> usize {
    j.reverse_bits() >> (usize::BITS - d.trailing_zeros())
}

/// The transforms of one prime $p < 2^{62}$ and one power-of-two degree $d \ge 2$.
#[derive(Clone, Debug)]
pub(crate) struct Ntt {
    p: u64,
    d: usize,
    /// $\psi^{\mathrm{rev}(k)}$ at index $k$, with its Shoup constant: stage $m$ of the forward
    /// transform ($m$ blocks) takes the entries $m$ to $2m - 1$.
    forward: Vec<(u64, u64)>,
    /// $\psi^{-\mathrm{rev}(k)}$ at index $k$, with its Shoup constant.
    inverse: Vec<(u64, u64)>,
    /// $d^{-1} \bmod p$ with its Shoup constant.
    scale: (u64, u64),
    /// $\psi^{-\mathrm{rev}(1)} d^{-1} \bmod p$ with its Shoup constant: the last inverse stage
    /// with the product by $d^{-1}$.
    last: (u64, u64),
}

impl Ntt {
    /// The transforms of $p < 2^{62}$, a power of two $d \ge 2$ with $2d \mid p - 1$, and a
    /// primitive $2d$-th root of unity $\psi$ modulo $p$, all checked by the caller.
    pub(crate) fn new(p: u64, d: usize, psi: u64) -> Self {
        debug_assert!(p < 1 << 62 && d.is_power_of_two() && d >= 2);
        debug_assert_eq!((p - 1) % (2 * d as u64), 0);
        let inv_psi = crate::word::pow_mod(psi, p - 2, p);
        let powers = |base: u64| -> Vec<u64> {
            let mut out = Vec::with_capacity(d);
            let mut x = 1u64;
            for _ in 0..d {
                out.push(x);
                x = crate::word::mul_mod(x, base, p);
            }
            out
        };
        let table = |base: u64| -> Vec<(u64, u64)> {
            let powers = powers(base);
            let mut out = Vec::with_capacity(d);
            for k in 0..d {
                let w = powers[bit_reverse(k, d)];
                out.push((w, shoup(w, p)));
            }
            out
        };
        let inv_d = crate::word::pow_mod(d as u64 % p, p - 2, p);
        let inverse = table(inv_psi);
        let last = crate::word::mul_mod(inverse[1].0, inv_d, p);
        Self {
            p,
            d,
            forward: table(psi),
            inverse,
            scale: (inv_d, shoup(inv_d, p)),
            last: (last, shoup(last, p)),
        }
    }

    /// The evaluations of the $d$ coefficients of `a`, each below $4p$, in place, in
    /// bit-reversed order (module documentation), each in $[0, p)$, with the vector instructions
    /// of [`kafes_simd::vectorize`].
    pub(crate) fn forward(&self, a: &mut [u64]) {
        kafes_simd::vectorize(Forward(self, a));
    }

    /// [`Ntt::forward`] with the given kernels, for the tests.
    #[cfg(test)]
    pub(crate) fn forward_with(&self, kernels: kafes_simd::Kernels, a: &mut [u64]) {
        kafes_simd::vectorize_with(kernels, Forward(self, a));
    }

    /// The coefficients of the $d$ evaluations `a` (in the order of [`Ntt::forward`]), each below
    /// $2p$, in place, each in $[0, p)$, with the vector instructions of
    /// [`kafes_simd::vectorize`].
    pub(crate) fn inverse(&self, a: &mut [u64]) {
        kafes_simd::vectorize(Inverse(self, a));
    }

    /// [`Ntt::inverse`] with the given kernels, for the tests.
    #[cfg(test)]
    pub(crate) fn inverse_with(&self, kernels: kafes_simd::Kernels, a: &mut [u64]) {
        kafes_simd::vectorize_with(kernels, Inverse(self, a));
    }

    /// The body of [`Ntt::forward`]: the stages of half-length $d/2$ down to 4, then the last two
    /// stages and the final reduction together on blocks of four entries.
    #[inline(always)]
    fn forward_body(&self, a: &mut [u64]) {
        assert_eq!(a.len(), self.d, "a transform takes d residues");
        let (p, d) = (self.p, self.d);
        let two_p = 2 * p;
        let fused = if d >= 4 { d / 4 } else { d };
        let (mut half, mut blocks) = (d, 1);
        while blocks < fused {
            half /= 2;
            let twiddles = &self.forward[blocks..2 * blocks];
            for (block, &(w, s)) in a.chunks_exact_mut(2 * half).zip(twiddles) {
                let (low, high) = block.split_at_mut(half);
                for (x, y) in low.iter_mut().zip(high.iter_mut()) {
                    // u in [0, 2p) and v in [0, 2p), so both outputs lie in [0, 4p).
                    let u = if *x >= two_p { *x - two_p } else { *x };
                    let v = mul_lazy(*y, w, s, p);
                    *x = u + v;
                    *y = u + two_p - v;
                }
            }
            blocks *= 2;
        }
        if d < 4 {
            for x in a.iter_mut() {
                let y = if *x >= two_p { *x - two_p } else { *x };
                *x = if y >= p { y - p } else { y };
            }
            return;
        }
        // The stage of half-length 2 (twiddle d/4 + i for block i of four) and that of 1
        // (twiddles d/2 + 2i and d/2 + 2i + 1), then each entry from [0, 4p) into [0, p).
        let quarter = &self.forward[d / 4..d / 2];
        let pairs = &self.forward[d / 2..d];
        for ((block, &(w, s)), twiddles) in a
            .chunks_exact_mut(4)
            .zip(quarter)
            .zip(pairs.chunks_exact(2))
        {
            let (w1, s1) = twiddles[0];
            let (w2, s2) = twiddles[1];
            let u0 = if block[0] >= two_p {
                block[0] - two_p
            } else {
                block[0]
            };
            let u1 = if block[1] >= two_p {
                block[1] - two_p
            } else {
                block[1]
            };
            let v2 = mul_lazy(block[2], w, s, p);
            let v3 = mul_lazy(block[3], w, s, p);
            let (a0, a1, a2, a3) = (u0 + v2, u1 + v3, u0 + two_p - v2, u1 + two_p - v3);
            let b0 = if a0 >= two_p { a0 - two_p } else { a0 };
            let b2 = if a2 >= two_p { a2 - two_p } else { a2 };
            let c1 = mul_lazy(a1, w1, s1, p);
            let c3 = mul_lazy(a3, w2, s2, p);
            let out = [b0 + c1, b0 + two_p - c1, b2 + c3, b2 + two_p - c3];
            for (x, y) in block.iter_mut().zip(out) {
                let z = if y >= two_p { y - two_p } else { y };
                *x = if z >= p { z - p } else { z };
            }
        }
    }

    /// The body of [`Ntt::inverse`]: the stages of half-length 1 and 2 together on blocks of four
    /// entries, the stages up to half-length $d/4$, then the last stage with the product by
    /// $d^{-1}$ and the final reduction.
    #[inline(always)]
    fn inverse_body(&self, a: &mut [u64]) {
        assert_eq!(a.len(), self.d, "a transform takes d residues");
        let (p, d) = (self.p, self.d);
        let two_p = 2 * p;
        let (mut half, mut blocks) = (1, d / 2);
        if d >= 4 {
            let pairs = &self.inverse[d / 2..d];
            let quarter = &self.inverse[d / 4..d / 2];
            for ((block, twiddles), &(w, s)) in a
                .chunks_exact_mut(4)
                .zip(pairs.chunks_exact(2))
                .zip(quarter)
            {
                // Inputs in [0, 2p): each butterfly keeps its outputs in [0, 2p).
                let (w1, s1) = twiddles[0];
                let (w2, s2) = twiddles[1];
                let (x0, x1, x2, x3) = (block[0], block[1], block[2], block[3]);
                let s01 = x0 + x1;
                let s23 = x2 + x3;
                let a0 = if s01 >= two_p { s01 - two_p } else { s01 };
                let a1 = mul_lazy(x0 + two_p - x1, w1, s1, p);
                let a2 = if s23 >= two_p { s23 - two_p } else { s23 };
                let a3 = mul_lazy(x2 + two_p - x3, w2, s2, p);
                let s02 = a0 + a2;
                let s13 = a1 + a3;
                block[0] = if s02 >= two_p { s02 - two_p } else { s02 };
                block[1] = if s13 >= two_p { s13 - two_p } else { s13 };
                block[2] = mul_lazy(a0 + two_p - a2, w, s, p);
                block[3] = mul_lazy(a1 + two_p - a3, w, s, p);
            }
            half = 4;
            blocks = d / 8;
        }
        while blocks > 1 {
            let twiddles = &self.inverse[blocks..2 * blocks];
            for (block, &(w, s)) in a.chunks_exact_mut(2 * half).zip(twiddles) {
                let (low, high) = block.split_at_mut(half);
                for (x, y) in low.iter_mut().zip(high.iter_mut()) {
                    // Both inputs lie in [0, 2p), and so do both outputs.
                    let (u, v) = (*x, *y);
                    let sum = u + v;
                    *x = if sum >= two_p { sum - two_p } else { sum };
                    *y = mul_lazy(u + two_p - v, w, s, p);
                }
            }
            half *= 2;
            blocks /= 2;
        }
        let (ws, ss) = self.scale;
        if blocks == 1 {
            // The last stage, its outputs times d^-1: x + y by d^-1 and (x - y) psi^-rev(1) by
            // psi^-rev(1) d^-1, each from [0, 2p) into [0, p).
            let (wl, sl) = self.last;
            let (low, high) = a.split_at_mut(half);
            for (x, y) in low.iter_mut().zip(high.iter_mut()) {
                let (u, v) = (*x, *y);
                let r = mul_lazy(u + v, ws, ss, p);
                let t = mul_lazy(u + two_p - v, wl, sl, p);
                *x = if r >= p { r - p } else { r };
                *y = if t >= p { t - p } else { t };
            }
        } else {
            for x in a.iter_mut() {
                let y = mul_lazy(*x, ws, ss, p);
                *x = if y >= p { y - p } else { y };
            }
        }
    }
}

/// [`Ntt::forward_body`] as a computation of [`kafes_simd::vectorize`].
struct Forward<'a, 'b>(&'a Ntt, &'b mut [u64]);

impl kafes_simd::Vectorize for Forward<'_, '_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        self.0.forward_body(self.1);
    }
}

/// [`Ntt::inverse_body`] as a computation of [`kafes_simd::vectorize`].
struct Inverse<'a, 'b>(&'a Ntt, &'b mut [u64]);

impl kafes_simd::Vectorize for Inverse<'_, '_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        self.0.inverse_body(self.1);
    }
}

#[cfg(test)]
mod tests {
    //! The transforms against kafes-math's `NttPlan` (natural order) at every degree from 2 to 4096
    //! for primes of 40 to 62 bits, on random residues and at the largest inputs, the round trips,
    //! and the lazy Shoup product against the exact product at the edges.
    use super::*;
    use crate::rns::{ntt_primes, root_of_unity};
    use kafes_math::ntt::{NTT_PRIMES, NttPlan};
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha20Rng;

    #[test]
    fn lazy_products_lie_below_twice_the_prime() {
        let mut rng = ChaCha20Rng::seed_from_u64(40);
        for p in [3u64, 65537, (1 << 61) - 1, NTT_PRIMES[0].0] {
            for _ in 0..2000 {
                let w = rng.next_u64() % p;
                let x = match rng.next_u64() % 4 {
                    0 => u64::MAX,
                    1 => 4 * p - 1,
                    _ => rng.next_u64(),
                };
                let r = mul_lazy(x, w, shoup(w, p), p);
                assert!(r < 2 * p);
                assert_eq!(
                    u128::from(r) % u128::from(p),
                    u128::from(x) * u128::from(w) % u128::from(p)
                );
            }
        }
    }

    #[test]
    fn transforms_match_the_natural_order_of_nttplan() {
        let mut rng = ChaCha20Rng::seed_from_u64(41);
        let mut cases: Vec<(u64, usize)> = Vec::new();
        for log_d in 1..=12 {
            let d = 1usize << log_d;
            cases.push((NTT_PRIMES[0].0, d));
            cases.push((NTT_PRIMES[8].0, d));
        }
        for d in [64usize, 512, 1024] {
            for bits in [40u32, 51, 54, 62] {
                for p in ntt_primes(d, bits, 2, &[]).unwrap() {
                    cases.push((p, d));
                }
            }
        }
        for (p, d) in cases {
            let psi = root_of_unity(p, d);
            let ntt = Ntt::new(p, d, psi);
            let plan = NttPlan::new(p, d, psi).unwrap();
            for round in 0..4 {
                let a: Vec<u64> = (0..d)
                    .map(|j| match round {
                        0 => p - 1,
                        1 if j % 2 == 0 => 0,
                        _ => rng.next_u64() % p,
                    })
                    .collect();
                let mut natural = a.clone();
                plan.forward(&mut natural).unwrap();
                for kernels in kafes_simd::vectorize_choices() {
                    let mut fast = a.clone();
                    ntt.forward_with(kernels, &mut fast);
                    for (j, x) in fast.iter().enumerate() {
                        assert_eq!(*x, natural[bit_reverse(j, d)], "p {p}, d {d}, entry {j}");
                    }
                    ntt.inverse_with(kernels, &mut fast);
                    assert_eq!(fast, a, "p {p}, d {d}");
                    // Unreduced inputs, below 4p forward and below 2p backward, transform as their
                    // residues.
                    let mut fast: Vec<u64> = a.iter().map(|x| x + 3 * p).collect();
                    ntt.forward_with(kernels, &mut fast);
                    for (j, x) in fast.iter().enumerate() {
                        assert_eq!(*x, natural[bit_reverse(j, d)]);
                    }
                    let mut wide: Vec<u64> = fast.iter().map(|x| x + p).collect();
                    ntt.inverse_with(kernels, &mut wide);
                    assert_eq!(wide, a, "p {p}, d {d}");
                }
            }
        }
    }
}
