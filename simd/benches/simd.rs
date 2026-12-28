//! Criterion benchmarks of the kernels, each next to the portable code:
//!
//! ```text
//! cargo bench -p kafes-simd --bench simd
//! cargo bench -p kafes-simd --bench simd -- keccak    # a filter (a regex)
//! ```
//!
//! | id | what it measures |
//! |---|---|
//! | `keccak/one/{portable,kernels}` | Keccak-f\[1600\] on one state ([`keccak_f1600_one_with`]) |
//! | `keccak/{4,8}-states/{portable,kernels}` | on four and eight states ([`keccak_f1600_with`]) |
//! | `shake128-lanes/{1,4,8}/{portable,kernels}` | SHAKE128 of that many 48-byte messages, 16 blocks of 168 bytes from each |
//! | `keep-below/{portable,kernels}` | the words of one block below a 33-bit bound ([`keep_below_with`]), `kernels` with the AVX-512F selection where present |
//! | `blocks/{portable,kernels}` | the sums of 8 rows by 16 vectors of 64 coefficients, 16 blocks of eight words each ([`block_products_with`]), the shape of a commitment's products in kafes-math's word form |
//!
//! `kernels` is what [`kernels`] finds on the processor (printed first), and `portable` is
//! [`Kernels::PORTABLE`]. On a processor without a kernel the two rows run the same code.
//! `KAFES_SCALAR` makes both portable.

use criterion::{Criterion, Throughput, criterion_group, criterion_main};
use kafes_simd::{
    BlockProducts, Kernels, Shake128Lanes, block_products_with, keccak_f1600_one_with,
    keccak_f1600_with, keep_below_with, kernels,
};
use std::hint::black_box;

/// A state with every lane set: the permutation's cost does not depend on its contents.
fn state(seed: u64) -> [u64; 25] {
    core::array::from_fn(|i| seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ (i as u64))
}

fn choices() -> [(&'static str, Kernels); 2] {
    [("portable", Kernels::PORTABLE), ("kernels", kernels())]
}

fn keccak(c: &mut Criterion) {
    eprintln!("kernels on this processor: {:?}", kernels());
    let mut group = c.benchmark_group("keccak");
    for (name, choice) in choices() {
        group.throughput(Throughput::Elements(1));
        group.bench_function(format!("one/{name}"), |b| {
            let mut s = state(1);
            b.iter(|| keccak_f1600_one_with(choice, black_box(&mut s)));
        });
        for count in [4usize, 8] {
            group.throughput(Throughput::Elements(count as u64));
            group.bench_function(format!("{count}-states/{name}"), |b| {
                let mut states: Vec<[u64; 25]> = (0..count as u64).map(state).collect();
                b.iter(|| keccak_f1600_with(choice, black_box(&mut states)));
            });
        }
    }
    group.finish();
}

fn shake128_lanes(c: &mut Criterion) {
    let mut group = c.benchmark_group("shake128-lanes");
    const BLOCKS: usize = 16;
    for (name, choice) in choices() {
        for lanes in [1usize, 4, 8] {
            let messages: Vec<Vec<u8>> = (0..lanes as u8).map(|i| vec![i; 48]).collect();
            let refs: Vec<&[u8]> = messages.iter().map(Vec::as_slice).collect();
            group.throughput(Throughput::Bytes(
                (lanes * BLOCKS * Shake128Lanes::RATE) as u64,
            ));
            group.bench_function(format!("{lanes}/{name}"), |b| {
                let mut out = vec![[0u8; Shake128Lanes::RATE]; lanes];
                b.iter(|| {
                    let mut sponge = Shake128Lanes::with_kernels(choice, black_box(&refs));
                    for _ in 0..BLOCKS {
                        sponge.squeeze(&mut out);
                    }
                    black_box(&out);
                });
            });
        }
    }
    group.finish();
}

fn keep_below(c: &mut Criterion) {
    let mut group = c.benchmark_group("keep-below");
    // A block whose words pass the 33-bit mask about half the time below q.
    let block: [u8; 168] = core::array::from_fn(|i| (i as u8).wrapping_mul(151).wrapping_add(7));
    let (mask, q) = ((1u64 << 33) - 1, (1u64 << 32) + 15);
    for (name, mut choice) in choices() {
        // `kernels()` leaves out the AVX-512F selection, slower where measured: ask for it, which
        // `keep_below_with` runs where the processor has AVX-512F.
        choice.keep_avx512 = name == "kernels";
        group.bench_function(name, |b| {
            let mut out = [0u64; 24];
            b.iter(|| keep_below_with(choice, black_box(&block), mask, q, &mut out));
        });
    }
    group.finish();
}

fn blocks(c: &mut Criterion) {
    let mut group = c.benchmark_group("blocks");
    let (rows, vectors, coefficients, blocks) = (8usize, 16usize, 64usize, 16usize);
    // Words below 2^27 in absolute value, as the residues of kafes-math's word primes.
    let word = |i: usize| (i as i32).wrapping_mul(0x2f6b_1d35) >> 4;
    let block = |i: usize| -> [i32; 8] { core::array::from_fn(|l| word(8 * i + l)) };
    let a: Vec<[i32; 8]> = (0..rows * coefficients * blocks).map(block).collect();
    let y: Vec<[i32; 8]> = (0..vectors * coefficients * blocks)
        .map(|i| block(i + 1))
        .collect();
    let products = BlockProducts {
        a: &a,
        a_row: coefficients * blocks,
        a_coefficient: blocks,
        y: &y,
        y_vector: coefficients * blocks,
        y_coefficient: blocks,
        rows,
        vectors,
        coefficients,
        blocks,
    };
    group.throughput(Throughput::Elements(
        (rows * vectors * coefficients * blocks * 8) as u64,
    ));
    for (name, choice) in choices() {
        group.bench_function(name, |b| {
            // The sums wrap modulo 2^64 from one call to the next, as `block_products` defines.
            let mut sums = vec![[0i64; 8]; rows * vectors * coefficients];
            b.iter(|| block_products_with(choice, black_box(&products), &mut sums));
        });
    }
    group.finish();
}

criterion_group!(benches, keccak, shake128_lanes, keep_below, blocks);
criterion_main!(benches);
