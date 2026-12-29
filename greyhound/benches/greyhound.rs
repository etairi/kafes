//! Criterion benchmarks of Greyhound and of the tail:
//!
//! ```text
//! cargo bench -p kafes-greyhound --bench greyhound
//! cargo bench -p kafes-greyhound --bench greyhound -- 'prove/16'    # a filter (a regex)
//! ```
//!
//! | id | what it measures |
//! |---|---|
//! | `params/{log}/{bits}` | the parameter rule, which runs jali's planner for each expansion factor ([`Params::derive`]) |
//! | `setup/{log}/{bits}` | the public matrices and the prover's key for those parameters ([`PublicParams::with_params`], [`PublicParams::prover_key`]) |
//! | `prepare/{log}/{bits}` | the matrices as jali keeps them, once for all proofs and verifications ([`PublicParams::prepare`]) |
//! | `commit/{log}/{bits}` | the commitment to a polynomial of degree below $2^{\mathrm{log}}$ ([`commit()`]) |
//! | `prove/{log}/{bits}` | its evaluation proof at $x = 43$ ([`prove`]) |
//! | `verify/{log}/{bits}` | the verification of that proof ([`verify`]) |
//! | `tail/{setup,commit,prove,verify}/{vars}` | the tail of one table of $2^{\mathrm{vars}}$ digits in $[-8, 7]$ at 100 bits, a 54-bit $q$ ([`TailParams`]) |
//!
//! `bits` is that of the modulus: $2^{32} - 99$, $2^{48} - 59$ or $2^{62} - 171$, primes $\equiv 5
//! \pmod 8$, at 128 bits ([`Security::bits128`]). The polynomials have uniform coefficients from
//! a fixed seed, so every run measures the same work. The parameters, the sizes of every
//! commitment and proof and the attempt of the challenges are printed first. Rayon's threads:
//! its default, or `RAYON_NUM_THREADS`.

use criterion::{BatchSize, Criterion, criterion_group, criterion_main};
use kafes_greyhound::{
    Commitment, Params, PublicParams, Security, commit, prove,
    tail::{Claim, ProverClaim, TailParams},
    verify,
};
use kafes_math::{Ext, Fqk};
use kafes_sampling::ShakePrg;
use rand::Rng;
use std::{hint::black_box, time::Duration};

/// The degrees ($\log_2$) and moduli measured.
const CASES: [(u32, u32, u64); 5] = [
    (12, 32, 4_294_967_197),
    (16, 32, 4_294_967_197),
    (20, 32, 4_294_967_197),
    (16, 48, 281_474_976_710_597),
    (16, 62, 4_611_686_018_427_387_733),
];
/// The point of the evaluation proofs.
const X: u64 = 43;

fn polynomial(log_degree: u32, q: u64) -> Vec<u64> {
    let mut prg = ShakePrg::new(&[3; 32], b"kafes-bench/v1/polynomial", log_degree.into());
    (0..1usize << log_degree)
        .map(|_| prg.next_u64() % q)
        .collect()
}

fn greyhound(c: &mut Criterion) {
    eprintln!(
        "vector instructions of kafes-math in this process: {}",
        kafes_math::fma::vector_instructions()
    );
    let mut group = c.benchmark_group("greyhound");
    group.sample_size(10);
    group.measurement_time(Duration::from_secs(20));
    for (log, bits, q) in CASES {
        let len = 1usize << (log - 6);
        let f = polynomial(log, q);
        let params = Params::derive(len, q, Security::bits128()).unwrap();
        let pp = PublicParams::with_params(params, Security::bits128(), [0; 32]).unwrap();
        let pk = pp.prover_key().unwrap();
        let (com, opening) = commit(&pp, &pk, &f).unwrap();
        let (y, proof) = prove(&pp, &com, &opening, &f, X).unwrap();
        verify(&pp, &com, X, y, &proof).unwrap();
        let p = pp.params();
        eprintln!(
            "degree 2^{log}, {bits}-bit q: m {} n {} f {} b {} fu {} bu {} kappa {} kappa1 {}, \
             commitment {} B, proof {} B, attempt {}",
            p.m,
            p.n,
            p.f,
            p.b,
            p.fu,
            p.bu,
            p.kappa,
            p.kappa1,
            Commitment::encoded_len(p),
            proof.to_bytes(p).len(),
            proof.front.attempt
        );
        group.bench_function(format!("params/{log}/{bits}"), |b| {
            b.iter(|| Params::derive(black_box(len), q, Security::bits128()).unwrap());
        });
        group.bench_function(format!("setup/{log}/{bits}"), |b| {
            b.iter(|| {
                let pp = PublicParams::with_params(params, Security::bits128(), black_box([0; 32]))
                    .unwrap();
                pp.prover_key().unwrap()
            });
        });
        group.bench_function(format!("prepare/{log}/{bits}"), |b| {
            b.iter_batched(
                || PublicParams::with_params(params, Security::bits128(), [0; 32]).unwrap(),
                |pp| {
                    pp.prepare().unwrap();
                    pp
                },
                BatchSize::LargeInput,
            );
        });
        group.bench_function(format!("commit/{log}/{bits}"), |b| {
            b.iter(|| commit(&pp, &pk, black_box(&f)).unwrap());
        });
        group.bench_function(format!("prove/{log}/{bits}"), |b| {
            b.iter(|| prove(&pp, &com, &opening, black_box(&f), X).unwrap());
        });
        group.bench_function(format!("verify/{log}/{bits}"), |b| {
            b.iter(|| verify(&pp, &com, X, y, black_box(&proof)).unwrap());
        });
    }
    group.finish();
}

/// $\sum_x d_x \widetilde{eq}(x, \mathbf a)$, $a_0$ the most significant bit (as
/// `examples/tail.rs` computes it).
fn table_value(field: &Fqk<4>, digits: &[i8], a: &[Ext<4>]) -> Ext<4> {
    let eq = |a: &[Ext<4>]| {
        let mut out = vec![field.one()];
        for aj in a {
            let mut next = Vec::with_capacity(2 * out.len());
            for v in &out {
                let one = field.mul(v, aj);
                next.push(field.sub(v, &one));
                next.push(one);
            }
            out = next;
        }
        out
    };
    let (hi, lo) = a.split_at(a.len() / 2);
    let (rows, cols) = (eq(hi), eq(lo));
    let zq = field.zq();
    let mut acc = field.zero();
    for (u, eu) in rows.iter().enumerate() {
        let mut row = field.zero();
        for (l, el) in cols.iter().enumerate() {
            let d = digits[u * cols.len() + l];
            row = field.add(&row, &field.scale(el, zq.from_i64(i64::from(d))));
        }
        acc = field.add(&acc, &field.mul(eu, &row));
    }
    acc
}

fn tail(c: &mut Criterion) {
    // The default modulus of `examples/tail.rs`, 54 bits, at 100 bits of security.
    let (q, lambda, vars) = (10_916_536_653_611_741u64, 100u32, 16usize);
    let field = Fqk::<4>::new(q).unwrap();
    let mut prg = ShakePrg::new(&[0; 32], b"kafes-bench/v1/tail", 0);
    let digits: Vec<i8> = (0..1usize << vars)
        .map(|_| (prg.next_u32() % 16) as i8 - 8)
        .collect();
    let point: Vec<Ext<4>> = (0..vars)
        .map(|_| Ext(core::array::from_fn(|_| prg.next_u64() % q)))
        .collect();
    let value = table_value(&field, &digits, &point);
    let params = TailParams::new(q, &[vars], 8, lambda, [0; 32]).unwrap();
    let (commitment, opening) = params.commit(vars, &digits).unwrap();
    let claim = Claim {
        vars,
        commitment: &commitment,
        point: &point,
        value,
    };
    let prover = [ProverClaim {
        claim,
        digits: &digits,
        opening: &opening,
    }];
    let context = [7u8; 32];
    let proof = params.prove(&field, &prover, &context).unwrap();
    params.verify(&field, &[claim], &proof, &context).unwrap();
    eprintln!(
        "tail of 2^{vars} digits, {}-bit q, lambda {lambda}: commitment {} B, proof {} B",
        64 - q.leading_zeros(),
        8 * commitment.len(),
        8 * proof.len()
    );
    let mut group = c.benchmark_group("tail");
    group.sample_size(10);
    group.measurement_time(Duration::from_secs(20));
    group.bench_function(format!("setup/{vars}"), |b| {
        b.iter(|| TailParams::new(q, &[vars], 8, lambda, black_box([0; 32])).unwrap());
    });
    group.bench_function(format!("commit/{vars}"), |b| {
        b.iter(|| params.commit(vars, black_box(&digits)).unwrap());
    });
    group.bench_function(format!("prove/{vars}"), |b| {
        b.iter(|| params.prove(&field, black_box(&prover), &context).unwrap());
    });
    group.bench_function(format!("verify/{vars}"), |b| {
        b.iter(|| {
            params
                .verify(&field, black_box(&[claim]), &proof, &context)
                .unwrap()
        });
    });
    group.finish();
}

criterion_group!(benches, greyhound, tail);
criterion_main!(benches);
