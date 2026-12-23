//! Arithmetic on words for the set-up of the field and of the ring: products and powers modulo a
//! word, a deterministic primality test, and the prime factors of a word.
//!
//! These run when a field or a basis of primes is made, never in the arithmetic of elements, so
//! they use `u128` remainders.

/// $a b \bmod n$ for words, by a `u128` product and remainder.
pub(crate) fn mul_mod(a: u64, b: u64, n: u64) -> u64 {
    (u128::from(a) * u128::from(b) % u128::from(n)) as u64
}

/// $a^e \bmod n$ for words, with $a^0 = 1 \bmod n$.
pub(crate) fn pow_mod(mut a: u64, mut e: u64, n: u64) -> u64 {
    let mut r = 1 % n;
    a %= n;
    while e != 0 {
        if e & 1 == 1 {
            r = mul_mod(r, a, n);
        }
        a = mul_mod(a, a, n);
        e >>= 1;
    }
    r
}

/// Deterministic Miller-Rabin test of a word, exact for every 64-bit integer: trial division by
/// the primes up to 37, then the strong-probable-prime test to the seven bases $2, 325, 9375,
/// 28178, 450775, 9780504, 1795265022$ (Jim Sinclair's set), which no odd composite below
/// $2^{64}$ passes. It is the test of kafes-math's `arith::is_prime` (ported from jali), which is
/// crate-private there.
pub(crate) fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n.is_multiple_of(p) {
            return n == p;
        }
    }
    let s = (n - 1).trailing_zeros();
    let d = (n - 1) >> s;
    'witness: for a in [2, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
            continue;
        }
        let mut x = pow_mod(a % n, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

/// The distinct prime factors of a word $n$, in increasing order (none for $n \le 1$): trial
/// division by the integers up to 1000, then Pollard's rho on what remains.
pub(crate) fn prime_factors(mut n: u64) -> Vec<u64> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    let mut f = 2u64;
    while f <= 1000 && f * f <= n {
        if n.is_multiple_of(f) {
            out.push(f);
            while n.is_multiple_of(f) {
                n /= f;
            }
        }
        f += if f == 2 { 1 } else { 2 };
    }
    split(n, &mut out);
    out.sort_unstable();
    out.dedup();
    out
}

/// Push the prime factors of $n \ge 1$ (with repetitions) onto `out`.
fn split(n: u64, out: &mut Vec<u64>) {
    if n == 1 {
        return;
    }
    if is_prime(n) {
        out.push(n);
        return;
    }
    let f = rho(n);
    split(f, out);
    split(n / f, out);
}

/// A factor $1 < f < n$ of a composite word $n$: Pollard's rho with Floyd's cycle finding on
/// $x \mapsto x^2 + c \bmod n$, for $c = 1, 2, \dots$ until one gives a proper factor.
fn rho(n: u64) -> u64 {
    if n.is_multiple_of(2) {
        return 2;
    }
    let mut c = 1u64;
    loop {
        let step = |x: u64| ((u128::from(mul_mod(x, x, n)) + u128::from(c)) % u128::from(n)) as u64;
        let (mut x, mut y, mut g) = (2u64, 2u64, 1u64);
        while g == 1 {
            x = step(x);
            y = step(step(y));
            g = gcd(x.abs_diff(y), n);
        }
        if g != n {
            return g;
        }
        c += 1;
    }
}

/// $\gcd(a, b)$ of words.
pub(crate) fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

#[cfg(test)]
mod tests {
    //! The primality test against trial division below $2^{20}$ and at known primes and
    //! composites (Carmichael numbers, strong pseudoprimes to small bases, squares of primes),
    //! and the factorization against trial division and against products of known primes.
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha20Rng;

    fn trial_is_prime(n: u64) -> bool {
        n >= 2
            && (2..)
                .take_while(|f| f * f <= n)
                .all(|f| !n.is_multiple_of(f))
    }

    #[test]
    fn primality_matches_trial_division_below_2_20() {
        for n in 0..1u64 << 20 {
            assert_eq!(is_prime(n), trial_is_prime(n), "n = {n}");
        }
    }

    #[test]
    fn primality_at_known_values() {
        // Primes: the largest below 2^64 and 2^62, a Mersenne prime, the NTT primes of
        // kafes-math's table.
        for p in [
            18446744073709551557u64,
            4611686018427387847,
            (1 << 61) - 1,
            4611686018427322369,
            4611686018426257409,
        ] {
            assert!(is_prime(p), "{p}");
        }
        // Composites: Carmichael numbers, the strong pseudoprime 3215031751 to the bases 2, 3, 5
        // and 7, the strong pseudoprime 3825123056546413051 to the bases 2 to 23, a square of a
        // prime near 2^32, 2^64 - 1.
        for n in [
            561u64,
            1105,
            41041,
            825265,
            3215031751,
            3825123056546413051,
            4294967291 * 4294967291,
            u64::MAX,
        ] {
            assert!(!is_prime(n), "{n}");
        }
    }

    #[test]
    fn factors_match_trial_division() {
        let mut rng = ChaCha20Rng::seed_from_u64(20261223);
        let mut cases: Vec<u64> = (0..2000u64).collect();
        cases.extend((0..2000).map(|_| rng.next_u64() >> (rng.next_u64() % 40)));
        for n in cases {
            let factors = prime_factors(n);
            assert!(factors.windows(2).all(|w| w[0] < w[1]), "n = {n}");
            assert!(factors.iter().all(|f| is_prime(*f)), "n = {n}");
            if n >= 2 {
                // n is a product of powers of exactly these primes.
                let mut m = n;
                for f in &factors {
                    assert!(m.is_multiple_of(*f), "n = {n}");
                    while m.is_multiple_of(*f) {
                        m /= f;
                    }
                }
                assert_eq!(m, 1, "n = {n}");
            } else {
                assert!(factors.is_empty());
            }
        }
    }

    #[test]
    fn factors_of_products_of_large_primes() {
        // Products whose prime factors all exceed the trial bound, which only rho splits: two
        // primes near 2^31, a prime near 2^31 squared, three primes near 2^21, and 2 times two
        // primes near 2^31.
        let (r, s) = (2147483647u64, 2147483629u64);
        let (a, b, c) = (2097143u64, 2097133u64, 2097131u64);
        assert_eq!(prime_factors(r * s), vec![s, r]);
        assert_eq!(prime_factors(r * r), vec![r]);
        assert_eq!(prime_factors(a * b * c), vec![c, b, a]);
        assert_eq!(prime_factors(2 * r * s), vec![2, s, r]);
        assert_eq!(prime_factors(1024 * 1031 * 1031), vec![2, 1031]);
    }
}
