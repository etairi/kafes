use super::*;

/// $|c(\zeta)|^2$ maximised over the primitive 128th roots of unity, with the platform's `cos`
/// and `sin`: an independent computation of [`opnorm_sq`].
fn opnorm_sq_libm(c: &[i8; N]) -> f64 {
    let mut best = 0f64;
    for k in 0..N {
        let theta = std::f64::consts::PI * (2 * k + 1) as f64 / 64.0;
        let (mut re, mut im) = (0f64, 0f64);
        for (j, v) in c.iter().enumerate() {
            re += f64::from(*v) * (theta * j as f64).cos();
            im += f64::from(*v) * (theta * j as f64).sin();
        }
        best = best.max(re * re + im * im);
    }
    best
}

/// What the reference's `poly_opnorm` computes, squared: its `poly_fft` reads $c_j + c_j i$ for
/// $j < 32$, so it evaluates $(1 + i) c_{\mathrm{lo}}$ at the 32 roots
/// $e^{i\pi(4l+1)/64}$ of $X^{32} = i$.
fn reference_check_sq(c: &[i8; N]) -> f64 {
    let mut best = 0f64;
    for l in 0..N / 2 {
        let (mut re, mut im) = (0f64, 0f64);
        for (j, v) in c[..N / 2].iter().enumerate() {
            let t = ((4 * l + 1) * j) % 128;
            re += f64::from(*v) * cos128(t);
            im += f64::from(*v) * sin128(t);
        }
        best = best.max(2.0 * (re * re + im * im));
    }
    best
}

#[test]
fn table_is_the_cosine() {
    // The platform's functions of the rounded argument differ from the correctly rounded table
    // by a few ulps for large t; an index or sign error would differ by far more.
    for t in 0..256 {
        let x = std::f64::consts::PI * t as f64 / 64.0;
        assert!((cos128(t) - x.cos()).abs() < 1e-14, "cos {t}");
        assert!((sin128(t) - x.sin()).abs() < 1e-14, "sin {t}");
    }
    for (t, c) in COS.iter().enumerate() {
        let x = std::f64::consts::PI * t as f64 / 64.0;
        assert!((c - x.cos()).abs() <= 2.0 * f64::EPSILON, "table {t}");
    }
}

#[test]
fn challenges_have_their_set_weights_and_norm() {
    for set in [ChallengeSet::REFERENCE, ChallengeSet::HEAVY] {
        let seed = [7u8; 32];
        for i in 0..1000 {
            let c = Challenge::sample(&set, &seed, i);
            let count = |m: u8| c.coeffs.iter().filter(|x| x.unsigned_abs() == m).count();
            assert_eq!(
                (count(1), count(2), count(3)),
                (
                    usize::from(set.ones),
                    usize::from(set.twos),
                    usize::from(set.threes)
                )
            );
            assert_eq!(c.l1_norm(), set.l1_norm());
            let norm_sq: i64 = c.coeffs.iter().map(|x| i64::from(*x).pow(2)).sum();
            assert_eq!(norm_sq as u64, set.norm_sq());
            let norm = opnorm_sq(&c.coeffs);
            assert!(norm <= set.t * set.t);
            assert!((norm - opnorm_sq_libm(&c.coeffs)).abs() < 1e-9);
            assert_eq!(Challenge::sample(&set, &seed, i), c);
        }
        assert_ne!(
            Challenge::sample(&set, &seed, 0),
            Challenge::sample(&set, &seed, 1)
        );
        assert_ne!(
            Challenge::sample(&set, &seed, 0),
            Challenge::sample(&set, &[8u8; 32], 0)
        );
    }
    assert_ne!(
        Challenge::sample(&ChallengeSet::REFERENCE, &[7u8; 32], 0),
        Challenge::sample(&ChallengeSet::HEAVY, &[7u8; 32], 0)
    );
}

/// The probability that a draw passes, from the draws per challenge, against the estimate of
/// `tools/challenges.py` behind [`ChallengeSet::log2_size`] (16,000,000 draws each): 0.13937 for
/// the reference's set and 0.13065 for the heavy one. With 20000 challenges the mean number of
/// draws has a standard deviation of about 0.05, and the test allows 0.3.
#[test]
fn acceptance_matches_the_documented_sizes() {
    for (set, p) in [
        (ChallengeSet::REFERENCE, 0.13937),
        (ChallengeSet::HEAVY, 0.13065),
    ] {
        let count = 20000u64;
        let draws: u64 = (0..count)
            .map(|i| u64::from(Challenge::sample_counted(&set, &[11u8; 32], i).1))
            .sum();
        let mean = draws as f64 / count as f64;
        eprintln!(
            "{set:?}: {mean:.3} draws per challenge, against {:.3}",
            1.0 / p
        );
        assert!((mean - 1.0 / p).abs() < 0.3, "{set:?}: {mean}");
        // The size is the exact number of draws times the probability of passing.
        let w = set.nonzero() as u64;
        let mut log2_count = 0f64;
        let mut rest = 64u64;
        for m in [set.ones, set.twos, set.threes] {
            let m = u64::from(m);
            log2_count += (0..m)
                .map(|i| ((rest - i) as f64 / (i + 1) as f64).log2())
                .sum::<f64>();
            rest -= m;
        }
        let log2_size = log2_count + w as f64 + p.log2();
        assert!(
            (log2_size - set.log2_size).abs() < 0.01,
            "{set:?}: {log2_size}"
        );
    }
}

/// The reference's set gives the challenges of kafes-greyhound 0.1: its shuffle, copied here as
/// 0.1 wrote it for 32 coefficients $\pm 1$ and 8 coefficients $\pm 2$, gives the same draws.
#[test]
fn reference_set_reproduces_version_0_1() {
    fn draw_0_1(bytes: &mut Bytes) -> [i8; N] {
        let mut signs = 0u64;
        for i in 0..5 {
            signs |= u64::from(bytes.next()) << (8 * i);
        }
        let mut c = [0i8; N];
        let mut k = N - 40;
        while k < N {
            let b = usize::from(bytes.next()) & (N - 1);
            if b <= k {
                c[k] = c[b];
                let v = if k < N - 8 { 1 } else { 2 };
                c[b] = if signs & 1 == 1 { -v } else { v };
                signs >>= 1;
                k += 1;
            }
        }
        c
    }
    for index in 0..500u64 {
        let seed = [index as u8; 32];
        let mut old = Bytes {
            prg: ShakePrg::new(&seed, CHALLENGE_DOMAIN, index),
            buf: [0; 168],
            pos: 168,
        };
        let expected = loop {
            let c = draw_0_1(&mut old);
            if opnorm_sq(&c) <= 14.0 * 14.0 {
                break c;
            }
        };
        assert_eq!(
            Challenge::sample(&ChallengeSet::REFERENCE, &seed, index).coeffs,
            expected
        );
    }
}

/// The reference's check against the operator norm on raw draws (before any check): it accepts
/// draws whose operator norm exceeds $T$ and rejects draws within it.
#[test]
fn reference_check_is_not_the_operator_norm() {
    let seed = [9u8; 32];
    let mut bytes = Bytes {
        prg: ShakePrg::new(&seed, b"test", 0),
        buf: [0; 168],
        pos: 168,
    };
    let (mut true_ok, mut ref_ok, mut ref_ok_true_bad, mut largest) = (0, 0, 0, 0f64);
    let count = 20000;
    for _ in 0..count {
        let c = Challenge::draw(&ChallengeSet::REFERENCE, &mut bytes);
        let truth = opnorm_sq(&c.coeffs);
        let reference = reference_check_sq(&c.coeffs);
        let t = ChallengeSet::REFERENCE.t;
        true_ok += usize::from(truth <= t * t);
        ref_ok += usize::from(reference <= t * t);
        if reference <= t * t && truth > t * t {
            ref_ok_true_bad += 1;
            largest = largest.max(truth.sqrt());
        }
    }
    eprintln!(
        "of {count} draws: operator norm <= 14: {true_ok}; reference check passes: {ref_ok}; \
         passes with operator norm > 14: {ref_ok_true_bad} (largest {largest:.2})"
    );
    assert!(ref_ok_true_bad > 0);
}
