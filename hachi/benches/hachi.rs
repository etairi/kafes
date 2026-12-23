//! Criterion benchmarks of Hachi at its security levels:
//!
//! ```text
//! cargo bench -p kafes-hachi --bench hachi
//! cargo bench -p kafes-hachi --bench hachi -- 'prove/20'    # a filter (a regex)
//! ```
//!
//! | id | what it measures |
//! |---|---|
//! | `rule/{level}/{field}/{vars}` | the rule that picks the choices ([`HachiChoices::derive`]) |
//! | `commit/{level}/{field}/{vars}` | the commitment to a multilinear polynomial over $\mathbb F_{q^K}$ in `vars` variables ([`HachiPcs::commit_multilinear_ext`]) |
//! | `prove/{level}/{field}/{vars}` | its opening at a point of $\mathbb F_{q^K}^{\mathrm{vars}}$ ([`HachiPcs::prove_multilinear_ext`]) |
//! | `verify/{level}/{field}/{vars}` | the verification of that opening ([`HachiPcs::verify_multilinear_ext`]) |
//! | `tail-rule/{level}/{field}/{vars}` | the rule with the tail ([`GreyhoundTail::derive`]): the choices and the Greyhound tail of the smallest proof with the tail, the tail's matrices included |
//! | `tail-commit/{level}/{field}/{vars}` | the commitment with those choices |
//! | `tail-prove/{level}/{field}/{vars}` | the opening with that tail in single mode |
//! | `tail-verify/{level}/{field}/{vars}` | its verification |
//!
//! `level` is 128 or 100 bits and `field` names $q$ and $K$: `q32k4` is $2^{32} - 99$ with $K = 4$,
//! `q32k8` the same $q$ with $K = 8$ and `q48k4` is $2^{48} - 59$ with $K = 4$. The choices are those
//! of [`HachiChoices::derive`] for the polynomial's size without a tail and those of
//! [`GreyhoundTail::derive`] with it, and the polynomials and points are uniform from a fixed seed,
//! so every run measures the same work. The choices and the sizes of the commitments and the proofs
//! are printed first. Rayon's threads: its default, or `RAYON_NUM_THREADS`.

use criterion::{Criterion, criterion_group, criterion_main};
use kafes_hachi::greyhound_tail::GreyhoundTail;
use kafes_hachi::security::knowledge_error_bits;
use kafes_hachi::{HachiChoices, HachiPcs, Security, Shape, TailMode};
use kafes_math::Ext;
use kafes_sampling::ShakePrg;
use rand::Rng;
use std::{hint::black_box, sync::Arc, time::Duration};

/// $2^{32} - 99$ and $2^{48} - 59$, primes $\equiv 5 \pmod 8$.
const Q32: u64 = 4_294_967_197;
const Q48: u64 = 281_474_976_710_597;

/// The numbers of variables measured.
const VARS: [usize; 2] = [16, 20];

/// `count` uniform elements of $\mathbb F_{q^K}$ from a fixed stream.
fn uniform<const K: usize>(q: u64, count: usize, index: u64) -> Vec<Ext<K>> {
    let mut prg = ShakePrg::new(&[3; 32], b"kafes-bench/v1/hachi", index);
    (0..count)
        .map(|_| Ext(core::array::from_fn(|_| prg.next_u64() % q)))
        .collect()
}

fn case<const K: usize>(c: &mut Criterion, level: Security, field: &str, q: u64) {
    let mut group = c.benchmark_group("hachi");
    group.sample_size(10);
    group.measurement_time(Duration::from_secs(20));
    let lambda = level.lambda();
    for vars in VARS {
        let shape = Shape::MultilinearExt(vars);
        let choices = HachiChoices::derive::<K>(q, shape, level).unwrap();
        let pcs = HachiPcs::<K>::new(q, choices.clone()).unwrap();
        let coeffs = uniform::<K>(q, 1 << vars, 0);
        let point = uniform::<K>(q, vars, 1);
        let (context, seed) = ([0u8; 32], [1u8; 32]);
        let (com, state) = pcs.commit_multilinear_ext(&coeffs, &seed).unwrap();
        let (y, proof) = pcs
            .prove_multilinear_ext(&state, &point, &context, &seed)
            .unwrap();
        pcs.verify_multilinear_ext(&com, vars, &point, &y, &proof, &context)
            .unwrap();
        let schedule = pcs.multilinear_ext_schedule(vars).unwrap();
        eprintln!(
            "{lambda} bits, {field}, {vars} variables: d {} b {} omega {} n_A {} n_B {} n_D {}, \
             {} iterations, knowledge error 2^{:.1}, commitment {} B, proof {} B",
            choices.d,
            choices.b,
            choices.omega,
            choices.n_a,
            choices.n_b,
            choices.n_d,
            schedule.iterations.len(),
            knowledge_error_bits(&choices, q, K, &schedule, 0),
            pcs.commitment_to_words(&com).len() * 8,
            pcs.proof_to_words(&proof).len() * 8,
        );
        let id = format!("{lambda}/{field}/{vars}");
        group.bench_function(format!("rule/{id}"), |b| {
            b.iter(|| HachiChoices::derive::<K>(q, black_box(shape), level).unwrap());
        });
        group.bench_function(format!("commit/{id}"), |b| {
            b.iter(|| {
                pcs.commit_multilinear_ext(black_box(&coeffs), &seed)
                    .unwrap()
            });
        });
        group.bench_function(format!("prove/{id}"), |b| {
            b.iter(|| {
                pcs.prove_multilinear_ext(&state, black_box(&point), &context, &seed)
                    .unwrap()
            });
        });
        group.bench_function(format!("verify/{id}"), |b| {
            b.iter(|| {
                pcs.verify_multilinear_ext(&com, vars, &point, &y, black_box(&proof), &context)
                    .unwrap()
            });
        });
        // The rule with the tail: its own choices, so its own commitment.
        let (tail_choices, tail) = GreyhoundTail::<K>::derive(q, shape, level, [0u8; 32]).unwrap();
        let table = tail.sizes()[0];
        let with_tail = HachiPcs::<K>::new(q, tail_choices.clone())
            .unwrap()
            .with_tail(Arc::new(tail), TailMode::Single)
            .unwrap();
        let (com_tail, state_tail) = with_tail.commit_multilinear_ext(&coeffs, &seed).unwrap();
        let (y_tail, proof_tail) = with_tail
            .prove_multilinear_ext(&state_tail, &point, &context, &seed)
            .unwrap();
        with_tail
            .verify_multilinear_ext(&com_tail, vars, &point, &y_tail, &proof_tail, &context)
            .unwrap();
        let tail_schedule = with_tail.multilinear_ext_schedule(vars).unwrap();
        eprintln!(
            "{lambda} bits, {field}, {vars} variables, the rule with the Greyhound tail: d {} b {} \
             omega {} n_A {} n_B {} n_D {}, {} iterations, knowledge error 2^{:.1}, a table of \
             2^{table} digits, commitment {} B, proof {} B",
            tail_choices.d,
            tail_choices.b,
            tail_choices.omega,
            tail_choices.n_a,
            tail_choices.n_b,
            tail_choices.n_d,
            tail_schedule.iterations.len(),
            knowledge_error_bits(&tail_choices, q, K, &tail_schedule, 0),
            with_tail.commitment_to_words(&com_tail).len() * 8,
            with_tail.proof_to_words(&proof_tail).len() * 8,
        );
        group.bench_function(format!("tail-rule/{id}"), |b| {
            b.iter(|| GreyhoundTail::<K>::derive(q, black_box(shape), level, [0u8; 32]).unwrap());
        });
        group.bench_function(format!("tail-commit/{id}"), |b| {
            b.iter(|| {
                with_tail
                    .commit_multilinear_ext(black_box(&coeffs), &seed)
                    .unwrap()
            });
        });
        group.bench_function(format!("tail-prove/{id}"), |b| {
            b.iter(|| {
                with_tail
                    .prove_multilinear_ext(&state_tail, black_box(&point), &context, &seed)
                    .unwrap()
            });
        });
        group.bench_function(format!("tail-verify/{id}"), |b| {
            b.iter(|| {
                with_tail
                    .verify_multilinear_ext(
                        &com_tail,
                        vars,
                        &point,
                        &y_tail,
                        black_box(&proof_tail),
                        &context,
                    )
                    .unwrap()
            });
        });
    }
    group.finish();
}

fn hachi(c: &mut Criterion) {
    eprintln!(
        "kernels {:?}, vector instructions {}",
        kafes_simd::kernels(),
        kafes_math::fma::vector_instructions()
    );
    case::<8>(c, Security::bits128(), "q32k8", Q32);
    case::<4>(c, Security::bits128(), "q48k4", Q48);
    case::<4>(c, Security::bits100(), "q32k4", Q32);
}

criterion_group!(benches, hachi);
criterion_main!(benches);
