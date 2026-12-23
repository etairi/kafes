//! The checks of [`JindoParams::new`], each relation at its boundary, the bounds against their
//! formulas in floating point, the least $\sigma$, the canonical bytes and the digest.

use super::*;

/// A toy set for the field of `(b, k)`: $d = 64$, $m_0 = m_1 = n_0 = 2$, ranks 1, $q$ and $q_o$
/// of two primes of 50 and 49 bits, $B_t = B_u = 2^{40}$, $w = 8$, $\ln M = 1/4$, the least
/// $\sigma$.
pub(crate) fn toy(b: u64, k: u32, batch: usize) -> Choices {
    let mut c = Choices {
        b,
        k,
        d: 64,
        m0: 2,
        m1: 2,
        n0: 2,
        mu: 1,
        kappa: 1,
        nu: 1,
        q: ntt_primes(64, 50, 2, &[]).unwrap(),
        q_o: ntt_primes(64, 49, 2, &[]).unwrap(),
        log_bt: 40,
        log_bu: 40,
        chi: b,
        weight: 8,
        sigma: 16,
        log_m: (1, 4),
        attempts: 32,
        batch,
    };
    c.sigma = c.least_sigma().unwrap();
    c
}

fn refused(c: Choices) -> bool {
    matches!(JindoParams::new(c), Err(Error::Parameter(_)))
}

#[test]
fn toy_sets_are_accepted() {
    for (b, k) in [
        (4294967276u64, 8u32),
        (4294967244, 4),
        (60256, 8),
        (4294967122, 32),
    ] {
        for batch in [1, 3] {
            let p = JindoParams::new(toy(b, k, batch)).unwrap();
            assert_eq!(p.slots(), 64 / k as usize);
            assert_eq!(p.len(), 8 * p.slots());
            assert_eq!(1 << p.vars(), p.len());
            assert_eq!(p.challenge_set_size(), &count_sparse(64, 8));
            // Every range of an encoding is below 2^125 and the masked entries below 2^63.
            let r = p.ranges();
            for x in [r.u, r.t, r.t_agg, r.z, r.f, r.r] {
                assert!(x < 1 << 125);
            }
            assert!(r.f_entry < 1 << 63 && r.r_entry < 1 << 63);
        }
    }
}

#[test]
fn bounds_follow_their_formulas() {
    let c = toy(4294967276, 8, 3);
    let p = JindoParams::new(c.clone()).unwrap();
    let f = |x: &BigUint| x.to_string().parse::<f64>().unwrap();
    let (d, m1, n0) = (c.d as f64, c.m1 as f64, c.n0 as f64);
    let (mu, kappa, nu) = (c.mu as f64, c.kappa as f64, c.nu as f64);
    let (b, chi, w, sigma) = (c.b as f64, c.chi as f64, c.weight as f64, c.sigma as f64);
    let (bt, bu) = (2f64.powi(c.log_bt as i32), 2f64.powi(c.log_bu as i32));
    let q = f(p.q());
    let spread = (c.m0 * c.batch) as f64 * w;
    let commit = b * ((m1 + 1.0) * d).sqrt() + chi * ((mu + nu) * d).sqrt() + bt * (mu * d).sqrt();
    let qt = q / bt * (mu * n0 * d).sqrt();
    let commit_o = qt + bu * (kappa * d).sqrt();
    let agg = spread * commit
        + sigma * ((2.0 * (m1 + 1.0) * d).sqrt() + (2.0 * (mu + nu) * d).sqrt())
        + bt * (mu * d).sqrt();
    let agg_o = spread * commit_o + bu * (kappa * d).sqrt() + qt;
    let quad = n0 * w * agg;
    let bounds = p.bounds();
    for (exact, real) in [
        (&bounds.commit, commit),
        (&bounds.commit_o, commit_o),
        (&bounds.agg, agg),
        (&bounds.agg_o, agg_o),
        (&bounds.quad, quad),
        (&bounds.quad_o, agg_o),
        (&bounds.extracted, 8.0 * w * quad),
        (&bounds.extracted_o, 2.0 * agg_o),
        (
            &bounds.sis_inner,
            2.0 * 2.0 * w * 4.0 * w * w * 8.0 * w * quad,
        ),
        (&bounds.sis_outer, 2.0 * 2.0 * w * 2.0 * agg_o),
    ] {
        // Each exact bound is at least its real value and within a few units per term above it.
        let e = f(exact);
        assert!(e >= real * (1.0 - 1e-12), "{e} against {real}");
        assert!(e <= real * (1.0 + 1e-9) + 1e6, "{e} against {real}");
    }
    assert_eq!(bounds.extracted_c, BigUint::from(4 * c.weight * c.weight));
    assert_eq!(bounds.extracted_alpha, BigUint::from(2 * c.weight));
    let t_sq = n0 * spread * spread * ((m1 + 1.0) * d * b * b + (mu + nu) * d * chi * chi);
    assert!((f(&bounds.rejection_sq) / t_sq - 1.0).abs() < 1e-12);
    // The line 9 bound: (m1 + 1) k (b - 1) times the range of f.
    assert_eq!(
        p.consistency_bound(),
        &(BigUint::from(c.m1 as u64 + 1)
            * BigUint::from(c.k)
            * BigUint::from(c.b - 1)
            * p.ranges().f)
    );
}

/// The bound of the restart's error against $A n_0 \lbrack (2/e)^{(m_1+1)d/2} +
/// (2/e)^{(\mu+\nu)d/2} \rbrack$ in floating point: at most its $-\log_2$, and within 3 bits of it
/// (one each for the floor, the maximum in place of the sum, and $\lceil \log_2(A n_0) \rceil$).
#[test]
fn the_restart_error_is_bounded() {
    let log2_e_half = core::f64::consts::LOG2_E - 1.0;
    let real = |c: &Choices| {
        let a = ((c.m1 + 1) * c.d) as f64 / 2.0;
        let b = ((c.mu + c.nu) * c.d) as f64 / 2.0;
        let (lo, hi) = (a.min(b), a.max(b));
        lo * log2_e_half
            - (1.0 + (-(hi - lo) * log2_e_half).exp2()).log2()
            - (f64::from(c.attempts) * c.n0 as f64).log2()
    };
    let base = toy(4294967276, 8, 1);
    assert_eq!(
        JindoParams::new(base.clone()).unwrap().restart_error_bits(),
        21
    );
    assert!((real(&base) - 22.33).abs() < 0.01);
    for (m1, mu, nu, n0, d, attempts) in [
        (2, 1, 1, 2, 64, 32),
        (1, 1, 1, 1, 64, 1),
        (1, 1, 1, 4096, 64, 65535),
        (2, 2, 2, 4, 256, 100),
        (8, 4, 4, 8, 1024, 32),
        (64, 5, 4, 16, 1024, 1),
        (1, 4096, 4096, 4096, 4096, 65535),
    ] {
        let mut c = base.clone();
        (c.m1, c.mu, c.nu, c.n0, c.d, c.attempts) = (m1, mu, nu, n0, d, attempts);
        let bits = c.restart_bits();
        let r = real(&c);
        if r <= 0.0 {
            assert_eq!(bits, 0, "{c:?}");
        } else {
            assert!(
                f64::from(bits) <= r && r < f64::from(bits) + 3.0,
                "{bits} {r}"
            );
        }
    }
}

#[test]
fn the_least_sigma_is_the_least() {
    for batch in [1, 2, 5] {
        let c = toy(4294967276, 8, batch);
        assert_eq!(c.sigma % 16, 0);
        assert!(JindoParams::new(c.clone()).is_ok());
        let mut lower = c.clone();
        lower.sigma -= 16;
        assert!(refused(lower));
        // Against the real root of 2 a sigma^2 = c (28 T sigma + T^2) for ln M = 1/4: above it by
        // less than 16 for the multiple of 16 and 57 for T rounded up in the linear term.
        let t = c.rejection_sq().to_string().parse::<f64>().unwrap().sqrt();
        let root = t * (7.0 * 4.0 + (49.0 * 16.0 + 2.0f64).sqrt());
        let above = c.sigma as f64 - root;
        assert!(
            above > -1e-9 * root && above < 73.0 + 1e-9 * root,
            "{} {root}",
            c.sigma
        );
    }
}

/// Whether `c` is refused with a message that contains `what`.
fn refused_for(c: Choices, what: &str) -> bool {
    match JindoParams::new(c) {
        Err(Error::Parameter(m)) => m.contains(what) || panic!("{m} does not say {what}"),
        _ => false,
    }
}

#[test]
fn every_relation_is_checked() {
    let base = toy(4294967276, 8, 3);
    assert!(JindoParams::new(base.clone()).is_ok());
    let with = |f: &dyn Fn(&mut Choices)| {
        let mut c = base.clone();
        f(&mut c);
        c
    };
    // The field: b odd, k with an odd factor, p composite, p too small.
    assert!(refused(with(&|c| c.b += 1)));
    assert!(refused(with(&|c| c.k = 3)));
    assert!(refused(with(&|c| c.b = 4294967294)));
    assert!(refused(with(&|c| c.k = 2)));
    // d: not a power of two, too small, too large.
    assert!(refused(with(&|c| c.d = 96)));
    assert!(refused(with(&|c| c.d = 32)));
    assert!(refused(with(&|c| c.d = 8192)));
    // The shape, the ranks and the counts.
    for f in [
        &(|c: &mut Choices| c.m0 = 3) as &dyn Fn(&mut Choices),
        &|c| c.m1 = 0,
        &|c| c.n0 = 6,
        &|c| c.mu = 0,
        &|c| c.kappa = 0,
        &|c| c.nu = 0,
        &|c| c.weight = 0,
        &|c| c.weight = 65,
        &|c| c.chi = 0,
        &|c| c.log_bt = 64,
        &|c| c.log_bu = 64,
        &|c| c.log_m = (0, 1),
        &|c| c.log_m = (1, 0),
        &|c| c.attempts = 0,
        &|c| c.attempts = 1 << 16,
        &|c| c.batch = 0,
        &|c| c.batch = 1 << 16,
    ] {
        assert!(refused(with(f)));
    }
    // The primes: not 1 mod 2d, repeated, more than eight.
    assert!(refused(with(&|c| c.q[0] += 2)));
    assert!(refused(with(&|c| c.q[1] = c.q[0])));
    assert!(refused(with(
        &|c| c.q_o = ntt_primes(64, 49, 9, &[]).unwrap()
    )));
    // sigma: not a multiple of 16, above 2^58, too small for M.
    assert!(refused(with(&|c| c.sigma += 8)));
    assert!(refused(with(&|c| c.sigma = (1 << 58) + 16)));
    assert!(refused_for(with(&|c| c.sigma -= 16), "too small"));
    assert!(refused_for(with(&|c| c.log_m = (1, 5)), "too small"));
    // The honest h would wrap: q of one prime of 50 bits and B_t = 2^41.
    assert!(refused_for(
        with(&|c| {
            c.q.truncate(1);
            c.log_bt = 41;
        }),
        "h would wrap"
    ));
    // The honest s would wrap: q_o of one prime of 49 bits and B_u = 2^44.
    assert!(refused_for(
        with(&|c| {
            c.q_o.truncate(1);
            c.log_bu = 44;
        }),
        "s would wrap"
    ));
    // q_o not above twice the range of t-hat: B_t = 2.
    assert!(refused_for(with(&|c| c.log_bt = 1), "twice the rounded"));
    // The Module-SIS bounds not below their moduli: q of one prime, q_o of one prime of 62 bits.
    assert!(refused_for(with(&|c| c.q.truncate(1)), "inner Module-SIS"));
    assert!(refused_for(
        with(&|c| c.q_o = ntt_primes(64, 62, 1, &[]).unwrap()),
        "outer Module-SIS"
    ));
    // A range beyond 125 bits: q of eight primes of 50 bits and q_o of eight of 62.
    assert!(refused_for(
        with(&|c| {
            c.q = ntt_primes(64, 50, 8, &[]).unwrap();
            c.q_o = ntt_primes(64, 62, 8, &[]).unwrap();
        }),
        "more than 125"
    ));
    // b near 2^64: no sigma up to 2^58 suffices (which also keeps the masked entries below
    // 2^63 whenever sigma is allowed).
    let mut c = with(&|c| {
        c.b = 18446744073709551544;
        c.k = 2;
    });
    assert!(c.least_sigma().is_err());
    c.sigma = 1 << 58;
    assert!(refused_for(c, "too small"));
}

#[test]
fn bytes_round_trip_and_the_digest_names_every_value() {
    let c = toy(4294967276, 8, 3);
    let p = JindoParams::new(c.clone()).unwrap();
    let bytes = p.to_bytes();
    assert_eq!(Choices::from_bytes(&bytes).unwrap(), c);
    assert_eq!(
        JindoParams::from_bytes(&bytes).unwrap().digest(),
        p.digest()
    );
    // Any change of a value changes the bytes, and any other length is refused.
    for i in 0..bytes.len() {
        let mut other = bytes.clone();
        other[i] ^= 1;
        assert_ne!(Choices::from_bytes(&other).ok(), Some(c.clone()));
    }
    assert!(Choices::from_bytes(&bytes[..bytes.len() - 1]).is_err());
    let mut longer = bytes.clone();
    longer.push(0);
    assert!(Choices::from_bytes(&longer).is_err());
    let mut other = c.clone();
    other.attempts += 1;
    assert_ne!(JindoParams::new(other).unwrap().digest(), p.digest());
    let mut other = c.clone();
    other.batch -= 1;
    other.sigma = other.least_sigma().unwrap();
    assert_ne!(JindoParams::new(other).unwrap().digest(), p.digest());
}

#[test]
fn the_rule_is_a_stub() {
    assert!(matches!(
        JindoParams::derive(4294967276, 8, 20, Security::bits128(), 1),
        Err(Error::Parameter(_))
    ));
    assert_eq!(Security::bits100().lambda(), 100);
}
