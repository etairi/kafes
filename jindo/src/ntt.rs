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
//! in reverse order, then multiplies by $d^{-1}$. Products by constants are Shoup's, with the
//! constant $\lfloor w 2^{64}/p \rfloor$, and the values are reduced lazily, as Harvey (*Faster
//! arithmetic for number-theoretic transforms*, J. Symbolic Computation 60, 2014) does: a Shoup
//! product $x w - \lfloor x \tilde w / 2^{64} \rfloor p$ of any word $x$ lies in $[0, 2p)$, the
//! forward butterflies keep their values in $[0, 4p)$ and the inverse ones in $[0, 2p)$, which
//! $4p < 2^{64}$ allows, and one pass at the end brings every value into $[0, p)$. The results
//! are the residues themselves, so they do not depend on how they were computed.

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
        Self {
            p,
            d,
            forward: table(psi),
            inverse: table(inv_psi),
            scale: (inv_d, shoup(inv_d, p)),
        }
    }

    /// The evaluations of the $d$ coefficients of `a`, each below $4p$, in place, in
    /// bit-reversed order (module documentation), each in $[0, p)$.
    #[inline]
    pub(crate) fn forward(&self, a: &mut [u64]) {
        assert_eq!(a.len(), self.d, "a transform takes d residues");
        let p = self.p;
        let two_p = 2 * p;
        let (mut half, mut blocks) = (self.d, 1);
        while blocks < self.d {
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
        for x in a.iter_mut() {
            let y = if *x >= two_p { *x - two_p } else { *x };
            *x = if y >= p { y - p } else { y };
        }
    }

    /// The coefficients of the $d$ evaluations `a` (in the order of [`Ntt::forward`]), each below
    /// $2p$, in place, each in $[0, p)$.
    #[inline]
    pub(crate) fn inverse(&self, a: &mut [u64]) {
        assert_eq!(a.len(), self.d, "a transform takes d residues");
        let p = self.p;
        let two_p = 2 * p;
        let (mut half, mut blocks) = (1, self.d / 2);
        while blocks >= 1 {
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
        let (w, s) = self.scale;
        for x in a.iter_mut() {
            let y = mul_lazy(*x, w, s, p);
            *x = if y >= p { y - p } else { y };
        }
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
                let mut fast = a.clone();
                ntt.forward(&mut fast);
                for (j, x) in fast.iter().enumerate() {
                    assert_eq!(*x, natural[bit_reverse(j, d)], "p {p}, d {d}, entry {j}");
                }
                ntt.inverse(&mut fast);
                assert_eq!(fast, a, "p {p}, d {d}");
                // Unreduced inputs below 4p transform as their residues.
                let wide: Vec<u64> = a.iter().map(|x| x + 3 * p).collect();
                let mut fast = wide;
                ntt.forward(&mut fast);
                for (j, x) in fast.iter().enumerate() {
                    assert_eq!(*x, natural[bit_reverse(j, d)]);
                }
            }
        }
    }
}
