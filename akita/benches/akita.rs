//! Criterion benchmarks of Akita at its presets ([`Schedule::preset`], 100 bits):
//!
//! ```text
//! cargo bench -p kafes-akita --bench akita
//! cargo bench -p kafes-akita --bench akita -- 'prove/'    # a filter (a regex)
//! ```
//!
//! | id | what it measures |
//! |---|---|
//! | `commit/{vars}` | the commitment to a polynomial of `vars` variables ([`Akita::commit`]) |
//! | `prove/{vars}` | the proof of its value at a point ([`Akita::prove`]) |
//! | `verify/{vars}` | the verification of that proof ([`Akita::verify`]) |
//!
//! The evaluations and the point are uniform from a fixed seed, and the matrices come from 32 zero
//! bytes. The setup ([`Akita::new`]) is not timed. Before the measurements of each size the bench
//! prints the schedule's sizes and the times of one commitment, one proof and its verification,
//! and gives each measurement about twelve times its operation's time. Rayon's threads: its
//! default, or `RAYON_NUM_THREADS`.

use criterion::{Criterion, criterion_group, criterion_main};
use kafes_akita::{Akita, Ext, MODULUS, PRESET_VARS, Schedule, Security};
use kafes_sampling::ShakePrg;
use kafes_sampling::uniform::uniform_mod_q;
use std::{hint::black_box, time::Duration, time::Instant};

/// `count` uniform residues of a fixed stream.
fn uniform(count: usize, index: u64) -> Vec<u64> {
    let mut prg = ShakePrg::new(&[3; 32], b"kafes-bench/v1/akita", index);
    uniform_mod_q(&mut prg, MODULUS, count).unwrap()
}

fn akita(c: &mut Criterion) {
    eprintln!(
        "vector instructions of kafes-math's transforms in this process: {}",
        kafes_math::fma::vector_instructions()
    );
    let mut group = c.benchmark_group("akita");
    group.sample_size(10);
    for vars in PRESET_VARS {
        let schedule = Schedule::preset(vars, Security::bits100()).unwrap();
        let akita = Akita::new(&schedule, &[0; 32]).unwrap();
        let f = uniform(1 << vars, vars as u64);
        let point: Vec<Ext<4>> = uniform(4 * vars, 1000 + vars as u64)
            .chunks(4)
            .map(|c| Ext([c[0], c[1], c[2], c[3]]))
            .collect();
        let value = akita.evaluate(&f, &point).unwrap();
        let context = [0u8; 32];
        let start = Instant::now();
        let (commitment, opening) = akita.commit(&f).unwrap();
        let commit_once = start.elapsed();
        let start = Instant::now();
        let proof = akita
            .prove(&context, &commitment, &opening, &point, &value)
            .unwrap();
        let prove_once = start.elapsed();
        let start = Instant::now();
        akita
            .verify(&context, &commitment, &point, &value, &proof)
            .unwrap();
        let verify_once = start.elapsed();
        eprintln!(
            "{vars} variables: {} folds, commitment {} B, proof {} B, knowledge error 2^-{} at \
             most, one commitment in {commit_once:.2?}, proof in {prove_once:.2?}, verification \
             in {verify_once:.2?}",
            schedule.levels.len(),
            akita.commitment_bytes(),
            akita.proof_to_bytes(&proof).len(),
            schedule.knowledge_error_bits().unwrap(),
        );
        // About ten samples' worth of each operation, at least the default's 5 s.
        let time = |once: Duration| Duration::from_secs(5).max(once * 12);
        group.measurement_time(time(commit_once));
        group.bench_function(format!("commit/{vars}"), |b| {
            b.iter(|| akita.commit(black_box(&f)).unwrap());
        });
        group.measurement_time(time(prove_once));
        group.bench_function(format!("prove/{vars}"), |b| {
            b.iter(|| {
                akita
                    .prove(&context, &commitment, &opening, black_box(&point), &value)
                    .unwrap()
            });
        });
        group.measurement_time(time(verify_once));
        group.bench_function(format!("verify/{vars}"), |b| {
            b.iter(|| {
                akita
                    .verify(&context, &commitment, &point, &value, black_box(&proof))
                    .unwrap()
            });
        });
    }
    group.finish();
}

criterion_group!(benches, akita);
criterion_main!(benches);
