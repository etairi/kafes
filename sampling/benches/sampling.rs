//! Criterion benchmarks of the samplers:
//!
//! ```text
//! cargo bench -p kafes-sampling --bench sampling
//! cargo bench -p kafes-sampling --bench sampling -- gaussian    # a filter (a regex)
//! ```
//!
//! | id | what it measures |
//! |---|---|
//! | `prg/new` | opening a stream ([`ShakePrg::new`]) |
//! | `prg/fill/{168,65536}` | that many bytes of a stream |
//! | `uniform/mod-q/{32,62}-bits` | 4096 residues modulo a prime of that size ([`uniform::uniform_mod_q`]) |
//! | `uniform/short/3` | 4096 integers of $\{-1, 0, 1\}$, $\beta = 3$ ([`uniform::short`]) |
//! | `uniform/boxed/131071` | 4096 integers of $[-2^{17} + 1, 2^{17} - 1]$ ([`uniform::boxed`]) |
//! | `gaussian/sigma-{1,4,16}` | 4096 samples of $D_{\mathbb Z, \sigma}$ ([`gauss::gaussian`]) |
//! | `gaussian/wide/65536` | 4096 samples of $\sigma = 2^{16}$ ([`gauss::WideGaussian`]) |
//! | `l1ball/64-ell1-128` | one challenge of the $\ell_1$ ball, $d = 64$, $\omega = 128$ ([`l1ball::L1Ball`]) |
//! | `rej/mask-and-reject` | a mask and one rejection step, $N = 4096$ ([`rej::mask`], [`rej::rej`]) |
//! | `matrix/{4x4,16x16}` | seeded matrices over $\mathbb Z_q\[X\]/(X^{64} + 1)$, 62-bit $q$ ([`matrix::expand`]) |
//!
//! Every input comes from a fixed seed, so every run measures the same work.

use criterion::{BatchSize, Criterion, Throughput, criterion_group, criterion_main};
use kafes_sampling::{ShakePrg, gauss, l1ball, matrix, rej, uniform};
use rand::Rng;
use std::hint::black_box;

const SEED: [u8; 32] = [7; 32];
/// $2^{32} - 99$ and $2^{62} - 57$, primes.
const Q32: u64 = 4_294_967_197;
const Q62: u64 = (1 << 62) - 57;
const LEN: usize = 4096;

fn prg(c: &mut Criterion) {
    let mut group = c.benchmark_group("prg");
    group.bench_function("new", |b| {
        b.iter(|| ShakePrg::new(black_box(&SEED), b"kafes-bench/v1/prg", black_box(3)))
    });
    for len in [168usize, 65536] {
        group.throughput(Throughput::Bytes(len as u64));
        group.bench_function(format!("fill/{len}"), |b| {
            let mut out = vec![0u8; len];
            b.iter_batched_ref(
                || ShakePrg::new(&SEED, b"kafes-bench/v1/prg", 0),
                |p| p.fill_bytes(black_box(&mut out)),
                BatchSize::SmallInput,
            );
        });
    }
    group.finish();
}

fn uniform(c: &mut Criterion) {
    let mut group = c.benchmark_group("uniform");
    group.throughput(Throughput::Elements(LEN as u64));
    for (bits, q) in [(32, Q32), (62, Q62)] {
        group.bench_function(format!("mod-q/{bits}-bits"), |b| {
            let mut p = ShakePrg::new(&SEED, b"kafes-bench/v1/uniform", bits);
            b.iter(|| uniform::uniform_mod_q(&mut p, black_box(q), LEN).unwrap());
        });
    }
    group.bench_function("short/3", |b| {
        let mut p = ShakePrg::new(&SEED, b"kafes-bench/v1/short", 0);
        b.iter(|| uniform::short(&mut p, black_box(3), LEN).unwrap());
    });
    group.bench_function("boxed/131071", |b| {
        let mut p = ShakePrg::new(&SEED, b"kafes-bench/v1/boxed", 0);
        b.iter(|| uniform::boxed(&mut p, black_box((1 << 17) - 1), LEN).unwrap());
    });
    group.finish();
}

fn gaussian(c: &mut Criterion) {
    let mut group = c.benchmark_group("gaussian");
    group.throughput(Throughput::Elements(LEN as u64));
    for (sigma, log_sigma) in [(1, 0), (4, 2), (16, 4)] {
        group.bench_function(format!("sigma-{sigma}"), |b| {
            let mut p = ShakePrg::new(&SEED, b"kafes-bench/v1/gauss", log_sigma.into());
            b.iter(|| gauss::gaussian(&mut p, black_box(log_sigma), LEN).unwrap());
        });
    }
    group.bench_function("wide/65536", |b| {
        let wide = gauss::WideGaussian::new(1 << 16).unwrap();
        let mut p = ShakePrg::new(&SEED, b"kafes-bench/v1/wide", 0);
        let mut out = vec![0i64; LEN];
        b.iter(|| wide.fill(&mut p, black_box(&mut out)).unwrap());
    });
    group.finish();
}

fn challenges(c: &mut Criterion) {
    let mut group = c.benchmark_group("l1ball");
    let ball = l1ball::L1Ball::new(64, 128).unwrap();
    group.bench_function("64-ell1-128", |b| {
        let mut p = ShakePrg::new(&SEED, b"kafes-bench/v1/l1ball", 0);
        b.iter(|| ball.sample(&mut p).unwrap());
    });
    group.finish();
}

fn rejection(c: &mut Criterion) {
    let mut group = c.benchmark_group("rej");
    let (gamma, beta1) = ((1u64 << 17) - 1, 128u64);
    let mut p = ShakePrg::new(&SEED, b"kafes-bench/v1/rej-v", 0);
    let v = uniform::boxed(&mut p, beta1, LEN).unwrap();
    group.bench_function("mask-and-reject", |b| {
        let mut p = ShakePrg::new(&SEED, b"kafes-bench/v1/rej", 0);
        b.iter(|| {
            let r = rej::mask(&mut p, gamma, LEN).unwrap();
            rej::rej(black_box(&v), gamma, beta1, &r).unwrap()
        });
    });
    group.finish();
}

fn matrices(c: &mut Criterion) {
    let mut group = c.benchmark_group("matrix");
    group.sample_size(20);
    for size in [4usize, 16] {
        group.throughput(Throughput::Elements((size * size * 64) as u64));
        group.bench_function(format!("{size}x{size}"), |b| {
            b.iter(|| {
                matrix::expand(&SEED, b"kafes-bench/v1/A", size, size, 64, black_box(Q62)).unwrap()
            });
        });
    }
    group.finish();
}

criterion_group!(
    benches, prg, uniform, gaussian, challenges, rejection, matrices
);
criterion_main!(benches);
