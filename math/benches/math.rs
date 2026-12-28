//! Criterion benchmarks of the arithmetic:
//!
//! ```text
//! cargo bench -p kafes-math --bench math
//! cargo bench -p kafes-math --bench math -- ring    # a filter (a regex)
//! ```
//!
//! | id | what it measures |
//! |---|---|
//! | `ring/mul/{d}/{bits}` | one exact product in $\mathbb Z_q\[X\]/(X^d + 1)$ ([`Ring::mul`]) |
//! | `ring/mat-vec/{bits}` | an $8 \times 256$ matrix times a vector over $d = 64$ ([`Ring::mat_vec`]) |
//! | `ring/mat-vec-prepared/{bits}` | the same with the matrix in the transform domain ([`Ring::mat_vec_prepared`]) |
//! | `ring/mat-vec-short/{bits}` | the same with digits of absolute value at most $2^7$ ([`Ring::mat_vec_short`]) |
//! | `ring/pieces-many/{form}/{bits}` | the $8 \times 256$ matrix times 16 vectors of such digits in pieces of [`NADDS`] entries ([`Ring::mat_vec_prepared_pieces_many_with`]), the matrix in doubles ([`Ring::prepare_short`]) or in words ([`Ring::prepare_short_words`]) |
//! | `ntt/{forward,inverse}/{d}` | the negacyclic NTT over the first prime of [`NTT_PRIMES`] ([`NttPlan`]) |
//! | `fqk/{mul,inv,frobenius}/{k}` | arithmetic in $\mathbb F_{q^k}$, 62-bit $q$ ([`Fqk`]) |
//! | `subfield/{psi,trace,e-map}` | Hachi's maps for $K = 4$, $d = 64$ ([`Subfield`]) |
//! | `decompose/g-inv` | 256 elements over $d = 64$, 32-bit $q$, in 4 digits of base $2^8$ ([`decompose::g_inv`]) |
//!
//! `bits` is that of the modulus: $q = 2^{32} - 99$ or $2^{62} - 171$, primes $\equiv 5 \pmod 8$.
//! The products run on the transforms of [`kafes_math::fma`], whose instructions are those the
//! process uses ([`kafes_math::fma::vector_instructions`], printed first). Every input comes
//! from a fixed generator, so every run measures the same work.

use criterion::{BatchSize, Criterion, Throughput, criterion_group, criterion_main};
use kafes_math::{
    Ext, Fqk, Poly, Ring, Subfield, decompose,
    ntt::{NTT_PRIMES, NttPlan},
    rns::{NADDS, Scratch},
};
use std::hint::black_box;

/// $2^{32} - 99$ and $2^{62} - 171$, primes $\equiv 5 \pmod 8$.
const MODULI: [(u32, u64); 2] = [(32, 4_294_967_197), (62, 4_611_686_018_427_387_733)];

/// A fixed stream of words (SplitMix64).
struct Words(u64);

impl Words {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn poly(&mut self, q: u64, d: usize) -> Poly {
        Poly((0..d).map(|_| self.next() % q).collect())
    }

    fn digits(&mut self, q: u64, d: usize, bound: u64) -> Poly {
        let width = 2 * bound + 1;
        Poly(
            (0..d)
                .map(|_| {
                    let v = (self.next() % width) as i64 - bound as i64;
                    if v < 0 {
                        q - v.unsigned_abs()
                    } else {
                        v as u64
                    }
                })
                .collect(),
        )
    }
}

fn ring(c: &mut Criterion) {
    eprintln!(
        "vector instructions of the transforms in this process: {}",
        kafes_math::fma::vector_instructions()
    );
    let mut group = c.benchmark_group("ring");
    let mut w = Words(1);
    for (bits, q) in MODULI {
        for d in [64usize, 256, 1024] {
            let ring = Ring::new(q, d).unwrap();
            let (a, b) = (w.poly(q, d), w.poly(q, d));
            group.throughput(Throughput::Elements(1));
            group.bench_function(format!("mul/{d}/{bits}"), |bencher| {
                bencher.iter(|| ring.mul(black_box(&a), black_box(&b)).unwrap());
            });
        }
        let ring = Ring::new(q, 64).unwrap();
        let (rows, cols) = (8usize, 256usize);
        let m: Vec<Vec<Poly>> = (0..rows)
            .map(|_| (0..cols).map(|_| w.poly(q, 64)).collect())
            .collect();
        let v: Vec<Poly> = (0..cols).map(|_| w.poly(q, 64)).collect();
        let short: Vec<Poly> = (0..cols).map(|_| w.digits(q, 64, 1 << 7)).collect();
        let prepared = ring.prepare(&m).unwrap();
        group.throughput(Throughput::Elements((rows * cols) as u64));
        group.bench_function(format!("mat-vec/{bits}"), |bencher| {
            bencher.iter(|| ring.mat_vec(black_box(&m), black_box(&v)).unwrap());
        });
        group.bench_function(format!("mat-vec-prepared/{bits}"), |bencher| {
            bencher.iter(|| {
                ring.mat_vec_prepared(black_box(&prepared), black_box(&v))
                    .unwrap()
            });
        });
        group.bench_function(format!("mat-vec-short/{bits}"), |bencher| {
            bencher.iter(|| {
                ring.mat_vec_short(black_box(&m), black_box(&short), 1 << 7)
                    .unwrap()
            });
        });
        // Sixteen vectors of such digits in pieces, as a commitment gives them, against the matrix
        // in doubles and in words.
        let vectors = 16usize;
        let signed: Vec<Vec<i64>> = (0..vectors)
            .map(|_| {
                (0..cols * 64)
                    .map(|_| (w.next() % 257) as i64 - 128)
                    .collect()
            })
            .collect();
        group.throughput(Throughput::Elements((rows * cols * vectors) as u64));
        for (form, matrix) in [
            ("doubles", ring.prepare_short(&m, 1 << 7).unwrap()),
            ("words", ring.prepare_short_words(&m, 1 << 7).unwrap()),
        ] {
            let mut scratch = Scratch::default();
            group.bench_function(format!("pieces-many/{form}/{bits}"), |bencher| {
                bencher.iter(|| {
                    ring.mat_vec_prepared_pieces_many_with(
                        &mut scratch,
                        black_box(&matrix),
                        vectors,
                        (0..cols).step_by(NADDS).map(|s| s..(s + NADDS).min(cols)),
                        |v, piece, out| {
                            out.copy_from_slice(&signed[v][piece.start * 64..piece.end * 64]);
                            Ok(())
                        },
                    )
                    .unwrap()
                });
            });
        }
    }
    group.finish();
}

fn ntt(c: &mut Criterion) {
    let mut group = c.benchmark_group("ntt");
    for d in [64usize, 1024] {
        let plan = NttPlan::from_table(0, d).unwrap();
        let p = NTT_PRIMES[0].0;
        let values: Vec<u64> = (0..d as u64).map(|j| j * j % p).collect();
        group.bench_function(format!("forward/{d}"), |b| {
            b.iter_batched_ref(
                || values.clone(),
                |x| plan.forward(black_box(x)).unwrap(),
                BatchSize::SmallInput,
            );
        });
        group.bench_function(format!("inverse/{d}"), |b| {
            b.iter_batched_ref(
                || values.clone(),
                |x| plan.inverse(black_box(x)).unwrap(),
                BatchSize::SmallInput,
            );
        });
    }
    group.finish();
}

fn fqk_k<const K: usize>(c: &mut Criterion) {
    let q = MODULI[1].1;
    let field = Fqk::<K>::new(q).unwrap();
    let mut w = Words(K as u64);
    let x = Ext::<K>(core::array::from_fn(|_| w.next() % q));
    let y = Ext::<K>(core::array::from_fn(|_| w.next() % q));
    let mut group = c.benchmark_group("fqk");
    group.bench_function(format!("mul/{K}"), |b| {
        b.iter(|| field.mul(black_box(&x), black_box(&y)));
    });
    group.bench_function(format!("inv/{K}"), |b| {
        b.iter(|| field.inv(black_box(&x)).unwrap());
    });
    group.bench_function(format!("frobenius/{K}"), |b| {
        b.iter(|| field.frobenius(black_box(&x)));
    });
    group.finish();
}

fn fqk(c: &mut Criterion) {
    fqk_k::<2>(c);
    fqk_k::<4>(c);
}

fn subfield(c: &mut Criterion) {
    const K: usize = 4;
    let q = MODULI[1].1;
    let ring = Ring::new(q, 64).unwrap();
    let sub = Subfield::<K>::new(&ring).unwrap();
    let mut w = Words(9);
    let coords: Vec<Ext<K>> = (0..64 / K)
        .map(|_| Ext::<K>(core::array::from_fn(|_| w.next() % q)))
        .collect();
    let (u, v) = (w.poly(q, 64), w.poly(q, 64));
    let mut group = c.benchmark_group("subfield");
    group.bench_function("psi", |b| b.iter(|| sub.psi(black_box(&coords)).unwrap()));
    group.bench_function("trace", |b| b.iter(|| sub.trace(black_box(&u)).unwrap()));
    group.bench_function("e-map", |b| {
        b.iter(|| sub.e_map(black_box(&u), black_box(&v)).unwrap());
    });
    group.finish();
}

fn decomposition(c: &mut Criterion) {
    let q = MODULI[0].1;
    let ring = Ring::new(q, 64).unwrap();
    let mut w = Words(11);
    let t: Vec<Poly> = (0..256).map(|_| w.poly(q, 64)).collect();
    let mut group = c.benchmark_group("decompose");
    group.throughput(Throughput::Elements(256));
    group.bench_function("g-inv", |b| {
        b.iter(|| decompose::g_inv(&ring, 1 << 8, 4, black_box(&t)).unwrap());
    });
    group.finish();
}

criterion_group!(benches, ring, ntt, fqk, subfield, decomposition);
criterion_main!(benches);
