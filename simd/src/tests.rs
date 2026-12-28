//! Every kernel against the portable code (the `keccak` crate's permutation): one state, and 0 to 21
//! random states, under each choice of kernels (so the groups of eight, of four and the rest all
//! occur); SHAKE128 in lockstep and in pieces against the `shake` crate's readers, for messages of
//! every length class around the rate and up to 40 blocks of output.

use super::*;
use ::shake::{ExtendableOutput, Update, XofReader};

/// SplitMix64, for reproducible random words.
struct SplitMix(u64);

impl SplitMix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
}

/// Every subset of the Keccak and selection kernels.
fn choices() -> Vec<Kernels> {
    (0..128u8)
        .map(|m| Kernels {
            x8_avx512: m & 1 != 0,
            x4_avx512: m & 2 != 0,
            x4_avx2: m & 4 != 0,
            keep_avx512: m & 8 != 0,
            x2_neon: m & 16 != 0,
            x2_sha3: m & 32 != 0,
            x3_hybrid: m & 64 != 0,
            ..Kernels::PORTABLE
        })
        .collect()
}

#[test]
fn every_kernel_permutes_as_the_portable_code() {
    let mut rng = SplitMix(1);
    for count in 0..=21usize {
        let states: Vec<[u64; 25]> = (0..count)
            .map(|_| core::array::from_fn(|_| rng.next()))
            .collect();
        let mut want = states.clone();
        for s in &mut want {
            f1600_portable(s);
        }
        for (k, state) in states.iter().enumerate() {
            for choice in choices() {
                let mut one = *state;
                keccak_f1600_one_with(choice, &mut one);
                assert_eq!(one, want[k], "one state, state {k}, {choice:?}");
            }
            let mut one = *state;
            keccak_f1600_one(&mut one);
            assert_eq!(one, want[k], "one state, state {k}, {:?}", kernels());
        }
        for choice in choices() {
            let mut got = states.clone();
            keccak_f1600_with(choice, &mut got);
            assert_eq!(got, want, "{count} states, {choice:?}");
        }
        let mut got = states.clone();
        keccak_f1600_many(&mut got);
        assert_eq!(got, want, "{count} states, {:?}", kernels());
    }
}

#[test]
fn the_portable_permutation_is_keccak() {
    // The zero state after one permutation (the first lanes of the known-answer value of
    // Keccak-f[1600] on the zero state, as XKCP lists it).
    let mut state = [0u64; 25];
    f1600_portable(&mut state);
    assert_eq!(state[0], 0xf125_8f79_40e1_dde7);
    assert_eq!(state[1], 0x84d5_ccf9_33c0_478a);
}

#[test]
fn shake_in_lockstep_reads_the_streams_of_the_messages() {
    let mut rng = SplitMix(2);
    for len in [
        0usize, 1, 7, 8, 100, 135, 166, 167, 168, 169, 200, 335, 336, 337, 600,
    ] {
        for lanes in [0usize, 1, 2, 3, 4, 5, 8, 9, 13] {
            let messages: Vec<Vec<u8>> = (0..lanes)
                .map(|_| (0..len).map(|_| rng.next() as u8).collect())
                .collect();
            let refs: Vec<&[u8]> = messages.iter().map(Vec::as_slice).collect();
            let blocks = if len == 100 { 40 } else { 3 };
            let mut readers: Vec<_> = messages
                .iter()
                .map(|m| {
                    let mut h = ::shake::Shake128::default();
                    h.update(m);
                    h.finalize_xof()
                })
                .collect();
            let mut want = vec![vec![[0u8; RATE_BYTES]; blocks]; lanes];
            for (reader, out) in readers.iter_mut().zip(&mut want) {
                for block in out.iter_mut() {
                    reader.read(block);
                }
            }
            for choice in choices().into_iter().chain([kernels()]) {
                let mut lockstep = Shake128Lanes::with_kernels(choice, &refs);
                assert_eq!(lockstep.lanes(), lanes);
                let mut out = vec![[0u8; RATE_BYTES]; lanes];
                let mut got = vec![Vec::with_capacity(blocks); lanes];
                for _ in 0..blocks {
                    lockstep.squeeze(&mut out);
                    for (lane, block) in got.iter_mut().zip(&out) {
                        lane.push(*block);
                    }
                }
                assert_eq!(got, want, "length {len}, {lanes} lanes, {choice:?}");
            }
        }
    }
}

const RATE_BYTES: usize = Shake128Lanes::RATE;

#[test]
fn shake_in_pieces_is_shake() {
    // Messages of up to three blocks absorbed in pieces of pseudo-random sizes (empty pieces
    // included), and the output read in pieces of up to two blocks, against the `shake` crate.
    let mut rng = SplitMix(4);
    for len in [0usize, 1, 100, 167, 168, 169, 335, 336, 504, 600] {
        for _ in 0..6 {
            let message: Vec<u8> = (0..len).map(|_| rng.next() as u8).collect();
            let mut want = vec![0u8; 700];
            let mut h = Shake128::default();
            let mut reference = ::shake::Shake128::default();
            reference.update(&message);
            reference.finalize_xof().read(&mut want);
            let mut at = 0;
            while at < len {
                let piece = (rng.next() as usize % 200).min(len - at);
                h.update(&message[at..at + piece]);
                at += piece;
            }
            h.update(&[]);
            let mut reader = h.finalize_xof();
            let mut got = vec![0u8; 700];
            let mut at = 0;
            while at < got.len() {
                let piece = (rng.next() as usize % 340).min(got.len() - at);
                reader.read(&mut got[at..at + piece]);
                at += piece;
            }
            assert_eq!(got, want, "length {len}");
        }
    }
}

#[test]
fn the_kept_words_are_the_portable_ones() {
    // Random blocks, and blocks of all ones and all zeros, at moduli that keep from about half
    // to all of the words (q = 2 to 2^64 - 1, with q's mask): every kernel choice against the
    // portable selection, the kept words in order, their number and their bits.
    let mut rng = SplitMix(6);
    let moduli = [
        2u64,
        3,
        (1 << 40) + 1,
        10_916_536_653_611_741,
        93_266_870_910_952_069,
        18_211_211_930_825_437,
        (1 << 63) + 25,
        u64::MAX,
    ];
    for q in moduli {
        let mask = u64::MAX >> (q - 1).leading_zeros();
        for trial in 0..200 {
            let block: [u8; 168] = match trial {
                0 => [0xFF; 168],
                1 => [0; 168],
                _ => core::array::from_fn(|_| rng.next() as u8),
            };
            let mut want = [0u64; 24];
            let (count, bits) = keep_below_with(Kernels::PORTABLE, &block, mask, q, &mut want);
            for choice in choices().into_iter().chain([kernels()]) {
                let mut got = [0u64; 24];
                let (c, b) = keep_below_with(choice, &block, mask, q, &mut got);
                assert_eq!((c, b), (count, bits), "q = {q}, trial {trial}, {choice:?}");
                assert_eq!(
                    got[..c],
                    want[..count],
                    "q = {q}, trial {trial}, {choice:?}"
                );
            }
        }
    }
}

/// The widening dot products of every kernel are the portable sums, wrapping modulo 2^64: random
/// scalars (their high halves set, which the sums ignore) and rows, the largest words, every
/// length from 0 to 40 (pairs and a last scalar), and slices of different lengths.
#[test]
fn the_dot_products_are_the_portable_sums() {
    let mut rng = SplitMix(9);
    let mut with_neon = Kernels::PORTABLE;
    with_neon.dot_neon = true;
    let column = |scalars: &[u64], rows: &[[u32; 8]], t: usize| -> u64 {
        scalars.iter().zip(rows).fold(0u64, |acc, (s, r)| {
            acc.wrapping_add((*s & 0xffff_ffff) * u64::from(r[t]))
        })
    };
    for len in 0..=40usize {
        for trial in 0..4 {
            let scalars: Vec<u64> = (0..len)
                .map(|_| if trial == 0 { u64::MAX } else { rng.next() })
                .collect();
            let rows: Vec<[u32; 8]> = (0..len + trial % 2)
                .map(|_| {
                    core::array::from_fn(|_| {
                        if trial == 0 {
                            u32::MAX
                        } else {
                            rng.next() as u32
                        }
                    })
                })
                .collect();
            let want: [u64; 8] = core::array::from_fn(|t| column(&scalars, &rows, t));
            for choice in [Kernels::PORTABLE, with_neon, kernels()] {
                assert_eq!(
                    dot_u32x8_with(choice, &scalars, &rows),
                    want,
                    "length {len}, trial {trial}, {choice:?}"
                );
                assert_eq!(
                    dot_u32x8_with(choice, &scalars[..len / 2], &rows),
                    core::array::from_fn(|t| column(&scalars[..len / 2], &rows, t)),
                    "a shorter scalar slice, length {len}"
                );
            }
        }
    }
}

#[test]
#[should_panic(expected = "differ in length")]
fn messages_of_different_lengths_are_refused() {
    let _ = Shake128Lanes::new(&[b"ab".as_slice(), b"abc".as_slice()]);
}

/// The time per state of each kernel choice that the processor has, one thread, best of 7 over
/// 2^14 states. Run with
/// `cargo test --release -p kafes-simd --lib timings -- --ignored --nocapture`.
#[test]
#[ignore = "timing"]
fn timings() {
    let mut rng = SplitMix(3);
    let mut states: Vec<[u64; 25]> = (0..1 << 14)
        .map(|_| core::array::from_fn(|_| rng.next()))
        .collect();
    let only = |x8_avx512, x4_avx512, x4_avx2| Kernels {
        x8_avx512,
        x4_avx512,
        x4_avx2,
        ..Kernels::PORTABLE
    };
    let best_of = |f: &mut dyn FnMut(&mut [u64; 25])| {
        let mut state = states[0];
        let mut best = f64::MAX;
        for _ in 0..7 {
            let start = std::time::Instant::now();
            for _ in 0..1 << 14 {
                // Each permutation reads the last one's state, which the compiler cannot see
                // through, so none is left out.
                f(std::hint::black_box(&mut state));
            }
            best = best.min(start.elapsed().as_secs_f64());
        }
        best * 1e9 / f64::from(1 << 14)
    };
    println!(
        "one state, portable: {:.1} ns",
        best_of(&mut f1600_portable)
    );
    println!(
        "one state, {:?}: {:.1} ns",
        kernels(),
        best_of(&mut |s: &mut [u64; 25]| keccak_f1600_one(s))
    );
    let one_sha3 = Kernels {
        x2_sha3: true,
        ..Kernels::PORTABLE
    };
    if kernels_present(one_sha3) == one_sha3 {
        println!(
            "one state, as one of two with SHA3: {:.1} ns",
            best_of(&mut |s: &mut [u64; 25]| keccak_f1600_one_with(one_sha3, s))
        );
    }
    let neon = Kernels {
        x2_neon: true,
        ..Kernels::PORTABLE
    };
    let sha3 = Kernels {
        x2_sha3: true,
        ..Kernels::PORTABLE
    };
    let hybrid = Kernels {
        x3_hybrid: true,
        ..Kernels::PORTABLE
    };
    for (name, choice) in [
        ("portable", Kernels::PORTABLE),
        ("x4 AVX2", only(false, false, true)),
        ("x4 AVX-512VL", only(false, true, false)),
        ("x8 AVX-512F", only(true, false, false)),
        ("x2 NEON", neon),
        ("x2 NEON+SHA3", sha3),
        ("x3 NEON and general registers", hybrid),
        ("the process's", kernels()),
    ] {
        if kernels_present(choice) != choice {
            println!("{name}: not on this processor");
            continue;
        }
        let mut best = f64::MAX;
        for _ in 0..7 {
            let start = std::time::Instant::now();
            keccak_f1600_with(choice, &mut states);
            best = best.min(start.elapsed().as_secs_f64());
        }
        println!(
            "{name}: {:.1} ns per state",
            best * 1e9 / states.len() as f64
        );
    }
}

/// Products of doubles with fused operations and rounding to integers, as kafes-math's transforms
/// form them, and products of words: loops that LLVM vectorizes.
struct Mixed<'a> {
    x: &'a [f64],
    y: &'a [f64],
    words: &'a [u64],
}

impl Vectorize for Mixed<'_> {
    type Output = (Vec<f64>, Vec<u64>);

    #[inline(always)]
    fn run(self) -> Self::Output {
        let p = 1125899906826241.0f64;
        let p_inverse = 1.0 / p;
        let doubles = self
            .x
            .iter()
            .zip(self.y)
            .map(|(a, b)| {
                let high = a * b;
                let low = a.mul_add(*b, -high);
                (-(high * p_inverse).round_ties_even()).mul_add(p, high) + low
            })
            .collect();
        let words = self
            .words
            .iter()
            .map(|w| w.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ (w >> 29) ^ u64::from(w.count_ones()))
            .collect();
        (doubles, words)
    }
}

#[test]
fn every_choice_of_vectorize_computes_the_same_bits() {
    let mut rng = SplitMix(4);
    let p = 1125899906826241i64;
    // Integers of absolute value at most p/2, as doubles, and random words.
    let mut residue = || (rng.next() % p as u64) as i64 - p / 2;
    let x: Vec<f64> = (0..1031).map(|_| residue() as f64).collect();
    let y: Vec<f64> = (0..1031).map(|_| residue() as f64).collect();
    let words: Vec<u64> = (0..1031).map(|_| rng.next()).collect();
    let op = || Mixed {
        x: &x,
        y: &y,
        words: &words,
    };
    let want = op().run();
    // The products are exact residues: below p/2 + p/2 in absolute value, integers.
    assert!(
        want.0
            .iter()
            .all(|v| v.abs() < p as f64 && v.fract() == 0.0)
    );
    for choice in vectorize_choices() {
        let got = vectorize_with(choice, op());
        let bits = |v: &[f64]| v.iter().map(|d| d.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&got.0), bits(&want.0), "{choice:?}");
        assert_eq!(got.1, want.1, "{choice:?}");
    }
    assert_eq!(vectorize(op()).1, want.1);
    println!("vectorize: {}", kernels().vector_instructions());
}

/// The products of [`Ifma`] against their definitions, on random lanes and at the ends of the
/// 52-bit range (with bits above it, which the instructions ignore), where the processor has
/// AVX-512 IFMA.
struct Madd52(Vec<(U64x8, U64x8, U64x8)>);

impl VectorizeIfma for Madd52 {
    type Output = Vec<(U64x8, U64x8)>;

    #[inline(always)]
    fn run(self, ifma: Ifma) -> Self::Output {
        self.0
            .iter()
            .map(|(acc, a, b)| (ifma.madd52lo(*acc, *a, *b), ifma.madd52hi(*acc, *a, *b)))
            .collect()
    }
}

#[test]
fn ifma_products_are_their_definitions() {
    let mut rng = SplitMix(5);
    let top = (1u64 << 52) - 1;
    let mut cases: Vec<(U64x8, U64x8, U64x8)> = vec![
        ([0; 8], [top; 8], [top; 8]),
        ([u64::MAX; 8], [top; 8], [top; 8]),
        ([1; 8], [u64::MAX; 8], [u64::MAX; 8]),
        ([0; 8], [1 << 51; 8], [3; 8]),
    ];
    for _ in 0..200 {
        cases.push((
            core::array::from_fn(|_| rng.next()),
            core::array::from_fn(|_| rng.next()),
            core::array::from_fn(|_| rng.next() >> (rng.next() % 64)),
        ));
    }
    let want: Vec<(U64x8, U64x8)> = cases
        .iter()
        .map(|(acc, a, b)| {
            (
                madd52lo_portable(*acc, *a, *b),
                madd52hi_portable(*acc, *a, *b),
            )
        })
        .collect();
    // The definitions against u128 arithmetic.
    for ((acc, a, b), (lo, hi)) in cases.iter().zip(&want) {
        for l in 0..8 {
            let p = u128::from(a[l] & top) * u128::from(b[l] & top);
            assert_eq!(lo[l], acc[l].wrapping_add(p as u64 & top));
            assert_eq!(hi[l], acc[l].wrapping_add((p >> 52) as u64));
        }
    }
    let ifma = Kernels {
        ifma: true,
        ..Kernels::PORTABLE
    };
    match vectorize_ifma_with(ifma, Madd52(cases.clone())) {
        Some(got) => assert_eq!(got, want),
        None => assert!(!capable().ifma, "a processor with IFMA runs the kernel"),
    }
    assert!(vectorize_ifma_with(Kernels::PORTABLE, Madd52(cases)).is_none());
}

/// [`half_products_acc`] against the sums of the halves in 128 bits, at every length to 40 and on
/// words with bits above the 54 that the halves take, and against the portable loop.
#[test]
fn half_products_are_the_sums_of_the_halves() {
    let mut rng = SplitMix(9);
    for n in 0..40usize {
        let x: Vec<u64> = (0..n).map(|_| rng.next()).collect();
        let y: Vec<u64> = (0..n).map(|_| rng.next()).collect();
        let start: Vec<u64> = (0..3 * n).map(|_| rng.next() >> 2).collect();
        let (mut low, mut middle, mut high) = (
            start[..n].to_vec(),
            start[n..2 * n].to_vec(),
            start[2 * n..].to_vec(),
        );
        half_products_acc(&x, &y, &mut low, &mut middle, &mut high);
        let (mut pl, mut pm, mut ph) = (
            start[..n].to_vec(),
            start[n..2 * n].to_vec(),
            start[2 * n..].to_vec(),
        );
        half_products_acc_portable(&x, &y, &mut pl, &mut pm, &mut ph);
        assert_eq!((&low, &middle, &high), (&pl, &pm, &ph), "length {n}");
        for t in 0..n {
            let m = (1u64 << 27) - 1;
            let (x0, x1, y0, y1) = (x[t] & m, (x[t] >> 27) & m, y[t] & m, (y[t] >> 27) & m);
            assert_eq!(low[t], start[t].wrapping_add(x0 * y0));
            assert_eq!(middle[t], start[n + t].wrapping_add(x1 * y0 + x0 * y1));
            assert_eq!(high[t], start[2 * n + t].wrapping_add(x1 * y1));
        }
    }
    // Pairs of several lengths, in groups of four and alone, against one pair at a time.
    for count in 0..10usize {
        let lens: Vec<usize> = (0..count).map(|j| 30 + (j * 7) % 5).collect();
        let xs: Vec<Vec<u64>> = lens
            .iter()
            .map(|&n| (0..n).map(|_| rng.next()).collect())
            .collect();
        let ys: Vec<Vec<u64>> = lens
            .iter()
            .map(|&n| (0..n).map(|_| rng.next()).collect())
            .collect();
        let pairs: Vec<(&[u64], &[u64])> = xs
            .iter()
            .zip(&ys)
            .map(|(x, y)| (x.as_slice(), y.as_slice()))
            .collect();
        let start: Vec<u64> = (0..99).map(|_| rng.next() >> 2).collect();
        let (mut low, mut middle, mut high) = (
            start[..33].to_vec(),
            start[33..66].to_vec(),
            start[66..].to_vec(),
        );
        half_products_acc_pairs(&pairs, &mut low, &mut middle, &mut high);
        let (mut pl, mut pm, mut ph) = (
            start[..33].to_vec(),
            start[33..66].to_vec(),
            start[66..].to_vec(),
        );
        for (x, y) in &pairs {
            half_products_acc_portable(x, y, &mut pl, &mut pm, &mut ph);
        }
        assert_eq!((&low, &middle, &high), (&pl, &pm, &ph), "{count} pairs");
    }
    // The shortest length bounds the sums.
    let (x, y) = ([1u64 << 27; 5], [3u64; 3]);
    let (mut low, mut middle, mut high) = ([0u64; 4], [0u64; 4], [0u64; 4]);
    half_products_acc(&x, &y, &mut low, &mut middle, &mut high);
    assert_eq!(middle, [3, 3, 3, 0]);
}

/// [`block_products`] under every choice of its kernels against the portable loop, and the portable
/// loop against its definition in 128-bit integers: 0 to 5 rows by 0 to 9 vectors (every tile shape
/// and remainder), 1 to 3 coefficients, 0 to 17 blocks, strides with gaps, words over the whole
/// range of `i32` (so that the sums wrap, and must wrap alike) and below 2^28, and sums that start
/// from random values. And the refusals of blocks or sums out of bounds.
#[test]
#[allow(clippy::needless_range_loop)] // the definition, index by index
fn block_products_are_the_portable_sums() {
    let mut rng = SplitMix(13);
    let mut avx2 = Kernels::PORTABLE;
    avx2.blocks_avx2 = true;
    let mut avx512 = avx2;
    avx512.blocks_avx512 = true;
    let mut neon = Kernels::PORTABLE;
    neon.blocks_neon = true;
    let choices = [Kernels::PORTABLE, avx2, avx512, neon, kernels()];
    for rows in 0..=5usize {
        for vectors in 0..=9usize {
            for (coefficients, blocks) in [(1usize, 17usize), (2, 1), (3, 7), (2, 0), (1, 16)] {
                for wide in [true, false] {
                    let word = |rng: &mut SplitMix| -> i32 {
                        if wide {
                            rng.next() as u32 as i32
                        } else {
                            (rng.next() % (1 << 29)) as i32 - (1 << 28)
                        }
                    };
                    let (a_coefficient, y_coefficient) = (blocks + 3, blocks + 1);
                    let (a_row, y_vector) = (
                        coefficients * a_coefficient + 2,
                        coefficients * y_coefficient,
                    );
                    let a: Vec<[i32; 8]> = (0..rows.max(1) * a_row)
                        .map(|_| core::array::from_fn(|_| word(&mut rng)))
                        .collect();
                    let y: Vec<[i32; 8]> = (0..vectors.max(1) * y_vector)
                        .map(|_| core::array::from_fn(|_| word(&mut rng)))
                        .collect();
                    let products = BlockProducts {
                        a: &a,
                        a_row,
                        a_coefficient,
                        y: &y,
                        y_vector,
                        y_coefficient,
                        rows,
                        vectors,
                        coefficients,
                        blocks,
                    };
                    let start: Vec<[i64; 8]> = (0..rows * vectors * coefficients + 1)
                        .map(|_| core::array::from_fn(|_| rng.next() as i64))
                        .collect();
                    let mut want = start.clone();
                    blocks::portable(&products, &mut want);
                    // The definition, in 128 bits, then modulo 2^64.
                    for r in 0..rows {
                        for v in 0..vectors {
                            for j in 0..coefficients {
                                let at = (r * vectors + v) * coefficients + j;
                                for l in 0..8 {
                                    let mut s = i128::from(start[at][l]);
                                    for b in 0..blocks {
                                        let x = a[r * a_row + j * a_coefficient + b][l];
                                        let z = y[v * y_vector + j * y_coefficient + b][l];
                                        s += i128::from(x) * i128::from(z);
                                    }
                                    assert_eq!(
                                        want[at][l], s as i64,
                                        "definition, {rows} x {vectors}"
                                    );
                                }
                            }
                        }
                    }
                    assert_eq!(want.last(), start.last(), "no sum past the last is written");
                    for k in choices {
                        let mut got = start.clone();
                        block_products_with(k, &products, &mut got);
                        assert_eq!(
                            got, want,
                            "{k:?}: {rows} rows, {vectors} vectors, {coefficients} coefficients, {blocks} blocks"
                        );
                    }
                }
            }
        }
    }
    // Out of bounds: a row's last block past `a`, a vector's past `y`, too few sums.
    let a = vec![[1i32; 8]; 10];
    let y = vec![[1i32; 8]; 10];
    let fits = BlockProducts {
        a: &a,
        a_row: 5,
        a_coefficient: 2,
        y: &y,
        y_vector: 5,
        y_coefficient: 2,
        rows: 2,
        vectors: 2,
        coefficients: 2,
        blocks: 3,
    };
    let mut sums = vec![[0i64; 8]; 8];
    block_products(&fits, &mut sums);
    assert_eq!(sums[0], [3; 8]);
    let refuses = |p: BlockProducts, sums: usize| {
        std::panic::catch_unwind(|| block_products(&p, &mut vec![[0i64; 8]; sums])).is_err()
    };
    assert!(
        refuses(BlockProducts { blocks: 4, ..fits }, 8),
        "a row past a"
    );
    assert!(
        refuses(BlockProducts { a_row: 6, ..fits }, 8),
        "the last row past a"
    );
    assert!(
        refuses(
            BlockProducts {
                y_vector: 6,
                ..fits
            },
            8
        ),
        "the last vector past y"
    );
    assert!(refuses(fits, 7), "too few sums");
    assert!(
        !refuses(BlockProducts { blocks: 0, ..fits }, 8),
        "no blocks reads nothing"
    );
}
