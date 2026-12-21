//! Criterion benchmarks of the transcript:
//!
//! ```text
//! cargo bench -p kafes-transcript --bench transcript
//! ```
//!
//! | id | what it measures |
//! |---|---|
//! | `new` | a transcript of a 16-byte domain ([`Transcript::new`]) |
//! | `append-message/{32,1024,65536}` | absorbing a message of that many bytes ([`Transcript::append_message`]) |
//! | `append-u64` | absorbing a labelled `u64` ([`Transcript::append_u64`]) |
//! | `challenge-seed` | squeezing a 32-byte seed ([`Transcript::challenge_seed`]) |
//! | `challenge-bytes/1024` | squeezing 1 KiB ([`Transcript::challenge_bytes`]) |
//! | `challenge-u64-below` | a uniform integer below $2^{61} - 1$ ([`Transcript::challenge_u64_below`]) |
//!
//! Each operation hashes the 32-byte state with its framed fields, so the cost is that of
//! SHAKE128 on the processor's fastest Keccak-f\[1600\] (`kafes-simd`).

use criterion::{BatchSize, Criterion, Throughput, criterion_group, criterion_main};
use kafes_transcript::Transcript;
use std::hint::black_box;

const DOMAIN: &[u8] = b"kafes-bench/v1/t";

fn transcript(c: &mut Criterion) {
    let mut group = c.benchmark_group("transcript");
    group.bench_function("new", |b| b.iter(|| Transcript::new(black_box(DOMAIN))));
    let base = Transcript::new(DOMAIN);
    for len in [32usize, 1024, 65536] {
        let message = vec![0x5au8; len];
        group.throughput(Throughput::Bytes(len as u64));
        group.bench_function(format!("append-message/{len}"), |b| {
            b.iter_batched_ref(
                || base.clone(),
                |t| t.append_message(b"message", black_box(&message)),
                BatchSize::SmallInput,
            );
        });
    }
    group.throughput(Throughput::Elements(1));
    group.bench_function("append-u64", |b| {
        b.iter_batched_ref(
            || base.clone(),
            |t| t.append_u64(b"x", black_box(43)),
            BatchSize::SmallInput,
        );
    });
    group.bench_function("challenge-seed", |b| {
        b.iter_batched_ref(
            || base.clone(),
            |t| t.challenge_seed(b"challenges"),
            BatchSize::SmallInput,
        );
    });
    group.throughput(Throughput::Bytes(1024));
    group.bench_function("challenge-bytes/1024", |b| {
        let mut out = [0u8; 1024];
        b.iter_batched_ref(
            || base.clone(),
            |t| t.challenge_bytes(b"challenge", black_box(&mut out)),
            BatchSize::SmallInput,
        );
    });
    group.throughput(Throughput::Elements(1));
    group.bench_function("challenge-u64-below", |b| {
        b.iter_batched_ref(
            || base.clone(),
            |t| t.challenge_u64_below(b"index", black_box((1 << 61) - 1)),
            BatchSize::SmallInput,
        );
    });
    group.finish();
}

criterion_group!(benches, transcript);
criterion_main!(benches);
