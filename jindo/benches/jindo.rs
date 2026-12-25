//! Criterion benchmarks of Jindo at its parameter sets ([`JindoParams::preset`]):
//!
//! ```text
//! cargo bench -p kafes-jindo --bench jindo
//! cargo bench -p kafes-jindo --bench jindo -- 'prove/100'    # a filter (a regex)
//! ```
//!
//! | id | what it measures |
//! |---|---|
//! | `commit/{level}/{field}/{vars}` | the commitment to a multilinear polynomial over $\mathbb Z_p$ in `vars` variables ([`JindoPcs::commit`]) |
//! | `prove/{level}/{field}/{vars}` | the proof of its value at a point ([`JindoPcs::prove`]), as many attempts of $\Pi_{\mathrm{Agg}}$ as the random source gives, $M \approx 2.40$ on average |
//! | `prove-1/{level}/{field}/{vars}` | the same proof from a source whose proofs take one attempt |
//! | `prove-2/{level}/{field}/{vars}` | the same proof from a source whose proofs take two attempts |
//! | `verify/{level}/{field}/{vars}` | the verification of that proof ([`JindoPcs::verify`]) |
//!
//! `level` is 100 or 128 bits and `field` names the field of the set: `p128k4` is $b^4 + 1$ with
//! $b = 2^{32} - 80$ (128 bits) at 100 bits, and `p255k8` is $b^8 + 1$ with $b = 3611623616$ (255
//! bits) at 128 bits. `level` `ref` is the parameter set of the reference implementation
//! (ringo-snark 3067427, `NewParameters(2^vars, 1)`) as explicit values ([`reference`]), with the
//! field `p255k8`, whose times `docs/performance.md` compares with the reference's own. The
//! polynomials and points are uniform from a fixed seed, and the matrices
//! come from 32 zero bytes. The random source of commitments and of `prove` is ChaCha20 from a
//! fixed seed, which runs on from one iteration to the next, so that the number of attempts of a
//! proof varies as in use, and a sample's time with it. `prove-1` and `prove-2` start ChaCha20
//! from one seed at every iteration, the first seeds whose proofs take one and two attempts, so
//! they repeat the same work: the second minus the first is the time of an attempt, and the first
//! plus $M - 1$ such times the expected time of a proof. The parameters, the sizes of the
//! commitment and the proof, and the attempts of 8 proofs are printed first. Rayon's threads: its
//! default, or `RAYON_NUM_THREADS`.

use criterion::{Criterion, criterion_group, criterion_main};
use kafes_jindo::{Choices, Fp, JindoParams, JindoPcs, PresetField, Security, Zp};
use kafes_sampling::ShakePrg;
use rand::SeedableRng;
use rand_chacha::ChaCha20Rng;
use std::{hint::black_box, time::Duration};

/// The numbers of variables measured.
const VARS: [usize; 3] = [16, 18, 20];

/// `count` uniform elements of $\mathbb Z_p$ from a fixed stream.
fn uniform(field: &Zp, count: usize, index: u64) -> Vec<Fp> {
    let mut prg = ShakePrg::new(&[3; 32], b"kafes-bench/v1/jindo", index);
    (0..count)
        .map(|_| field.random(&mut prg).unwrap())
        .collect()
}

/// The parameter set of the reference implementation (ringo-snark 3067427) for $2^{\mathrm{vars}}$
/// coefficients and one polynomial, as explicit values: $d = 1024$, its split, rows and columns as
/// $m_0, m_1, n_0$, its ranks $\mu = 4$, $\kappa = 3$, $\nu = 4$, its rounding divisors and mask
/// width, its weight 35 and $\ln M = 0.183$ ($M = 1.2008$, the reference's 1.2), and primes of $q$
/// and $q_o$ of the reference's sizes or, where this crate's relations need more, the fewest bits
/// more (`docs/performance.md`).
fn reference(vars: usize) -> Choices {
    let b = 3611623616;
    let (m0, m1, n0, log_bt, q, q_o, sigma): (usize, usize, usize, u32, [u64; 2], [u64; 2], u64) =
        match vars {
            16 => (
                8,
                16,
                4,
                41,
                [1125899906826241, 1125899906820097],
                [4398046504961, 4398046486529],
                24848518976998016,
            ),
            18 => (
                16,
                32,
                4,
                41,
                [1125899906826241, 1125899906820097],
                [4398046504961, 4398046486529],
                63643261650370416,
            ),
            20 => (
                16,
                64,
                8,
                40,
                [2251799813640193, 2251799813632001],
                [17592186028033, 17592185997313],
                120098318869921632,
            ),
            _ => panic!("no reference parameters for {vars} variables"),
        };
    Choices {
        b,
        k: 8,
        d: 1024,
        m0,
        m1,
        n0,
        mu: 4,
        kappa: 3,
        nu: 4,
        q: q.to_vec(),
        q_o: q_o.to_vec(),
        log_bt,
        log_bu: 49,
        chi: b,
        weight: 35,
        sigma,
        log_m: (183, 1000),
        attempts: 128,
        batch: 1,
    }
}

fn case(c: &mut Criterion, level: Option<Security>, field: PresetField, name: &str) {
    let mut group = c.benchmark_group("jindo");
    group.sample_size(10);
    group.measurement_time(Duration::from_secs(20));
    let lambda = level.map_or("ref".to_string(), |l| l.lambda().to_string());
    let label = level.map_or("the reference's parameters".to_string(), |l| {
        format!("{} bits", l.lambda())
    });
    for vars in VARS {
        let params = match level {
            Some(level) => JindoParams::preset(field, vars, level).unwrap(),
            None => JindoParams::new(reference(vars)).unwrap(),
        };
        let pcs = JindoPcs::new(params, &[0; 32]).unwrap();
        let f = pcs.field().clone();
        let coeffs = uniform(&f, 1 << vars, vars as u64);
        let point = uniform(&f, vars, 1000 + vars as u64);
        let context = [0u8; 32];
        let mut rng = ChaCha20Rng::from_seed([5; 32]);
        let (com, opening) = pcs.commit(&coeffs, &mut rng).unwrap();
        let commitments = [com.clone()];
        let prove_from = |rng: &mut ChaCha20Rng| {
            let (values, proof) = pcs.prove(&[&opening], &point, &context, rng).unwrap();
            pcs.verify(&commitments, &point, &values, &proof, &context)
                .unwrap();
            (values, proof)
        };
        let attempts: Vec<u16> = (0..8).map(|_| prove_from(&mut rng).1.attempt + 1).collect();
        // The first seeds whose proofs take one and two attempts.
        let mut seeds = [None, None];
        for seed in 0..=u8::MAX {
            let attempt = usize::from(
                prove_from(&mut ChaCha20Rng::from_seed([seed; 32]))
                    .1
                    .attempt,
            );
            if attempt < 2 && seeds[attempt].is_none() {
                seeds[attempt] = Some(seed);
            }
            if seeds.iter().all(Option::is_some) {
                break;
            }
        }
        let seeds = seeds.map(|s| s.expect("a seed of one and of two attempts among 256"));
        let (values, proof) = prove_from(&mut rng);
        let p = pcs.params();
        let ch = p.choices();
        eprintln!(
            "{label}, {name}, {vars} variables: d {} m0 {} m1 {} n0 {} mu {} kappa {} nu {} \
             q of {} bits, q_o of {} bits, w {}, sigma 2^{:.1}, knowledge error 2^-{} at most, \
             commitment {} B, proof {} B, attempts of 8 proofs {:?} (mean {:.2}), seeds of one \
             and two attempts {:?}",
            ch.d,
            ch.m0,
            ch.m1,
            ch.n0,
            ch.mu,
            ch.kappa,
            ch.nu,
            p.q().bits(),
            p.q_o().bits(),
            ch.weight,
            (ch.sigma as f64).log2(),
            p.knowledge_error_bits(),
            pcs.commitment_to_bytes(&com).unwrap().len(),
            pcs.proof_to_bytes(&proof).unwrap().len(),
            attempts,
            attempts.iter().map(|&a| f64::from(a)).sum::<f64>() / attempts.len() as f64,
            seeds,
        );
        let id = format!("{lambda}/{name}/{vars}");
        group.bench_function(format!("commit/{id}"), |b| {
            b.iter(|| pcs.commit(black_box(&coeffs), &mut rng).unwrap());
        });
        group.bench_function(format!("prove/{id}"), |b| {
            b.iter(|| {
                pcs.prove(&[&opening], black_box(&point), &context, &mut rng)
                    .unwrap()
            });
        });
        for (count, seed) in [(1, seeds[0]), (2, seeds[1])] {
            group.bench_function(format!("prove-{count}/{id}"), |b| {
                b.iter(|| {
                    let mut fixed = ChaCha20Rng::from_seed([seed; 32]);
                    pcs.prove(&[&opening], black_box(&point), &context, &mut fixed)
                        .unwrap()
                });
            });
        }
        group.bench_function(format!("verify/{id}"), |b| {
            b.iter(|| {
                pcs.verify(&commitments, &point, &values, black_box(&proof), &context)
                    .unwrap()
            });
        });
    }
    group.finish();
}

fn jindo(c: &mut Criterion) {
    eprintln!(
        "vector instructions of kafes-math's transforms in this process: {}",
        kafes_math::fma::vector_instructions()
    );
    case(c, Some(Security::bits100()), PresetField::P128K4, "p128k4");
    case(c, Some(Security::bits128()), PresetField::P255K8, "p255k8");
    case(c, None, PresetField::P255K8, "p255k8");
}

criterion_group!(benches, jindo);
criterion_main!(benches);
