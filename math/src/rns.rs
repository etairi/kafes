//! Exact products in $\mathbb Z_q\[X\]/(X^n + 1)$ for any modulus $2 \le q < 2^{63}$, through a
//! residue number system of NTT primes and a CRT straight to $\bmod q$.
//!
//! Ported from jali (`src/math/rns.rs` and `src/math/ring.rs`, MIT, by the same author): the
//! prime-count rule, the centered lift and the accumulation of products in the NTT domain before
//! one CRT. The transforms are those of [`crate::fma`].
//!
//! **Exactness.** Each coefficient is lifted to its centered representative, of absolute value at
//! most $(q-1)/2$, so one negacyclic product over $\mathbb Z$ has coefficients of absolute value at
//! most $n (q-1)^2/4$, and a sum of at most [`NADDS`] products at most $\mathrm{NADDS} \cdot n
//! (q-1)^2/4$. The plan takes the least number $K$ of primes from [`FMA_PRIMES`] (in table
//! order) with $P = \prod_{j<K} p_j > (q-1)^2 \cdot n \cdot \mathrm{NADDS}$ (jali's rule; twice
//! what is needed), so every such sum lies in $(-P/2, P/2)$, its residues modulo the $p_j$ are
//! computed exactly by the transforms, and [`SmallCrt`] recovers it modulo $q$ without error.
//! Longer sums are cut into pieces of at most [`NADDS`] products, and the pieces are added modulo
//! $q$.
//!
//! **Short vectors.** A coefficient of $x$ of absolute value at most $q/2$ times one of $y$ of
//! absolute value at most $\beta$ gives $\mathrm{NADDS} \cdot n (q/2) \beta$ in place of the
//! bound above, which is below $P/2$ as soon as $P > 2\beta (q-1) n \cdot \mathrm{NADDS}$. With
//! such a bound on the vector, [`Plan::prepare_short`] and [`Plan::mat_vec_short`] take the first
//! primes that satisfy this, often fewer, and check the bound on the vector.
//!
//! **Long sums.** The prepared products of vectors given in pieces
//! ([`Plan::mat_vec_prepared_pieces`], [`Plan::mat_vec_prepared_pieces_many`]) go on summing in
//! the NTT form from one piece to the next, up to the most products whose sums the primes still
//! recover: a sum of $c$ products of centered entries, of absolute value at most $\lfloor q/2
//! \rfloor$, by vector coefficients of absolute value at most $\beta$ ($\lfloor q/2 \rfloor$ for
//! a full-range vector) has coefficients of absolute value at most $c n \lfloor q/2 \rfloor
//! \beta$, below $P/2$ while $2 c n \lfloor q/2 \rfloor \beta < P$. The largest such $c$ is the
//! span of a [`Prepared`] matrix, at least $2 \cdot \mathrm{NADDS}$ by the rules above, and one
//! CRT then serves that many products in place of [`NADDS`].
//!
//! **Split products.** For vectors of small coefficients, [`Plan::prepare_split`] cuts each entry
//! of a matrix, centered, into $a_1 2^s + a_0$ with both parts of absolute value about $\sqrt{q/2}$
//! ([`Split`]): a sum of $c$ products of a part by a vector of norm $\beta$ is at most $c n
//! 2^{s-1} \beta$ or so, below half the first prime of [`FMA_PRIMES`] for the sums it allows, so
//! the residue of each sum modulo that prime, centered, is the sum itself, and the product of a row
//! is $2^s S_1 + S_0$ modulo $q$. [`Plan::mat_vec_split_with`] then transforms each entry of a
//! vector once, in one prime, where the matrices of [`Plan::prepare_short`] take one transform per
//! prime, and needs no CRT.
//!
//! **Threads and lanes.** The pieces of a sum and the rows of a matrix product run on the Rayon
//! pool, and forward transforms take up to [`LANES`] polynomials at a time. The results are exact,
//! so they depend on neither.

use crate::par::loops::*;
use crate::{
    arith::{Reducer, add_mod, reduce},
    crt::SmallCrt,
    error::{Error, Result},
    fma::{FMA_PRIMES, FmaPlan, LANES},
    ntt::MAX_DEGREE,
};
use core::hint::select_unpredictable;
use core::ops::Range;
use crypto_bigint::{U64, U576};
use kafes_simd::Vectorize;
use std::sync::OnceLock;

mod words;
use words::{WordPlans, Words};

/// The number of products accumulated in the NTT domain before one CRT reconstruction (jali,
/// `src/params/moduli.rs`).
pub const NADDS: usize = 128;

/// An exact multiplication plan for $\mathbb Z_q\[X\]/(X^n + 1)$ (the ring $\mathcal R_q$ for
/// $n = d$, and the ring of degree $2d$ used for quotients): one transform plan per selected NTT
/// prime and the CRT to $\bmod q$ (jali, `src/math/ring.rs`, `Ring`).
#[derive(Clone, Debug)]
pub struct Plan {
    q: u64,
    n: usize,
    /// $\lfloor q/2 \rfloor$: canonical values above it are negative when centered.
    half_q: u64,
    plans: Vec<FmaPlan>,
    /// The CRT of the first prime, of the first two primes, and so on.
    crts: Vec<SmallCrt>,
    /// The plans of the word primes, made when a matrix first takes them
    /// ([`Plan::prepare_short_words`]).
    words: OnceLock<WordPlans>,
}

/// The residues of a polynomial modulo each selected prime, in the NTT form.
type Residues = Vec<Vec<f64>>;

/// The products an accumulator takes between two reductions: from at most $0.51 p$, eight
/// products of at most $0.61 p$ stay below $8p$ ([`crate::fma`]).
const LAZY_SUMS: usize = 8;

/// Writes the `lanes` entries `entry(l)`, at most $n$ values each (the others zero), into `out`
/// side by side, mapped by `f`: value $j$ of entry $l$ at $j \cdot \mathrm{lanes} + l$, the
/// layout of the forward transforms ([`FmaPlan::forward_body`]). With [`LANES`] full entries and $n$ a
/// multiple of it, by blocks of [`LANES`] values of every entry, each read as one run and written
/// into [`LANES`] consecutive positions of each of [`LANES`] consecutive rows, in place of a pass
/// over `out` per entry with a stride: the same values in the same places.
#[inline(always)]
fn to_lanes<'a, T: Copy + 'a, U: Copy>(
    out: &mut [U],
    n: usize,
    lanes: usize,
    entry: impl Fn(usize) -> &'a [T],
    zero: U,
    f: impl Fn(T) -> U,
) {
    debug_assert_eq!(out.len(), n * lanes);
    let full = (0..lanes).all(|l| entry(l).len() == n);
    if lanes == LANES && n.is_multiple_of(LANES) && full {
        let (rows, _) = out.as_chunks_mut::<LANES>();
        for (b, block) in rows.as_chunks_mut::<LANES>().0.iter_mut().enumerate() {
            for l in 0..LANES {
                let run = &entry(l)[b * LANES..][..LANES];
                for (row, x) in block.iter_mut().zip(run) {
                    row[l] = f(*x);
                }
            }
        }
    } else {
        out.fill(zero);
        for l in 0..lanes {
            for (j, x) in entry(l).iter().take(n).enumerate() {
                out[j * lanes + l] = f(*x);
            }
        }
    }
}

/// The entries of a batch of the split products ([`Split`]): a quarter of a lane buffer of
/// [`LANES`], so that a batch of degree 2048, 64 KiB, stays nearer the core while it is
/// transformed and multiplied.
const SPLIT_LANES: usize = 4;

/// [`to_lanes`] with `SPLIT_LANES` lanes, the entries after the last one that `entry` gives
/// (shorter than $n$) zero: by blocks of `SPLIT_LANES` values of every entry when all are full.
#[inline(always)]
fn split_lanes<'a, T: Copy + 'a>(
    out: &mut [f64],
    n: usize,
    entry: impl Fn(usize) -> &'a [T],
    f: impl Fn(T) -> f64,
) {
    debug_assert_eq!(out.len(), n * SPLIT_LANES);
    let full = (0..SPLIT_LANES).all(|l| entry(l).len() == n);
    if full && n.is_multiple_of(SPLIT_LANES) {
        let (rows, _) = out.as_chunks_mut::<SPLIT_LANES>();
        for (b, block) in rows.as_chunks_mut::<SPLIT_LANES>().0.iter_mut().enumerate() {
            for l in 0..SPLIT_LANES {
                let run = &entry(l)[b * SPLIT_LANES..][..SPLIT_LANES];
                for (row, x) in block.iter_mut().zip(run) {
                    row[l] = f(*x);
                }
            }
        }
    } else {
        out.fill(0.0);
        for l in 0..SPLIT_LANES {
            for (j, x) in entry(l).iter().take(n).enumerate() {
                out[j * SPLIT_LANES + l] = f(*x);
            }
        }
    }
}

/// Reads lane $l$ of `buffer` (the layout of [`to_lanes`], $n$ values per lane, one lane per
/// output) into the first $n$ values of `outs[l]`, by blocks as [`to_lanes`] writes them,
/// straight into each lane's place.
#[inline(always)]
fn from_lanes<O: AsMut<[f64]>>(buffer: &[f64], n: usize, outs: &mut [O]) {
    let lanes = outs.len();
    debug_assert_eq!(buffer.len(), n * lanes);
    if lanes == LANES && n.is_multiple_of(LANES) {
        let (rows, _) = buffer.as_chunks::<LANES>();
        for (b, block) in rows.as_chunks::<LANES>().0.iter().enumerate() {
            for (l, out) in outs.iter_mut().enumerate() {
                let run = &mut out.as_mut()[b * LANES..][..LANES];
                for (slot, row) in run.iter_mut().zip(block) {
                    *slot = row[l];
                }
            }
        }
    } else {
        for (l, out) in outs.iter_mut().enumerate() {
            for (j, slot) in out.as_mut()[..n].iter_mut().enumerate() {
                *slot = buffer[j * lanes + l];
            }
        }
    }
}

/// A sum of products in the NTT form.
#[derive(Clone, Debug)]
struct Accumulator {
    values: Residues,
    /// The products since the last reduction.
    pending: usize,
}

/// The buffers of [`Plan::mat_vec_prepared_pieces_many_with`], kept from one call to the next:
/// many calls then allocate them once, where each call of [`Plan::mat_vec_prepared_pieces_many`]
/// allocates its own (for four vectors of 128 entries of degree 2048 in two primes, 16 MiB of
/// transforms). A call takes them at the sizes it needs, and no value depends on what an earlier
/// call left in them.
#[derive(Clone, Debug, Default)]
pub struct Scratch {
    centered: Vec<i64>,
    transformed: Vec<f64>,
    lanes: Vec<f64>,
    doubles: Vec<f64>,
    accs: Vec<Accumulator>,
    /// The buffers of the word form ([`Plan::prepare_short_words`]).
    words_staged: Vec<i64>,
    words_pending: Vec<[i32; 8]>,
    words_sums: Vec<[i64; 8]>,
}

/// The doubles left between a buffer of lanes and the buffer of their transforms, which the
/// transforms copy the lanes into once for each prime, when both are cut from one allocation: 2
/// KiB, so that the copy's stores land half a page from its loads modulo 4 KiB for every degree
/// from 64 on (a multiple of 4 KiB of lanes). In two allocations of 4 KiB, which glibc's allocator
/// places 4112 bytes apart, the stores of the copy ran 16 bytes ahead of its loads modulo 4 KiB:
/// the pattern of 4K aliasing, where a load waits for an earlier store whose address agrees with
/// its own in the low 12 bits. On an EPYC Milan with glibc 2.36, kafes-greyhound's commitments in
/// the word form spent a sixth to a fifth of their time in those copies and took 1.29 to 1.38
/// times as long as with one allocation, and where earlier allocations had placed the two buffers
/// apart, they did not.
pub(super) const GAP: usize = 256;

/// `buffer` with at least `len` entries.
fn at_least<T: Clone + Default>(buffer: &mut Vec<T>, len: usize) -> &mut [T] {
    if buffer.len() < len {
        buffer.resize(len, T::default());
    }
    &mut buffer[..len]
}

/// A matrix in the NTT form of its [`Plan`], which holds one residue per selected prime for each
/// coefficient: [`Plan::mat_vec_prepared`] then transforms only the vector, for a matrix that
/// multiplies many vectors.
#[derive(Clone, Debug)]
pub struct Prepared {
    rows: Vec<Vec<Residues>>,
    /// The primes of the residues, and the bound on the vectors they suffice for.
    primes: usize,
    norm: u64,
    /// The most products by such vectors whose sum one CRT recovers ([`Plan::span`]).
    span: usize,
    /// The matrix in the word form ([`Plan::prepare_short_words`]), in place of `rows`.
    words: Option<Words>,
}

/// A matrix for vectors of small coefficients in the NTT form of one prime, the first of
/// [`FMA_PRIMES`] ([`Plan::prepare_split`]): each entry, centered, is cut into $a_1 2^s + a_0$ with
/// $|a_0| \le 2^{s-1}$ and $|a_1| \le \lfloor (\lfloor q/2 \rfloor + 2^{s-1})/2^s \rfloor$, $s$ half
/// the bits of $\lfloor q/2 \rfloor$ rounded up, and each part is transformed. A sum of products by
/// a part is then small enough that its residue modulo that prime is the integer itself, so
/// [`Plan::mat_vec_split_with`] transforms each entry of a vector once, for one prime, where
/// [`Prepared`] takes one transform per prime, two or three, and recombines the two sums of each
/// row as $2^s S_1 + S_0$ modulo $q$, in place of a CRT. The parts are kept four entries side by
/// side, in the layout of the forward transforms, so that the products of a batch of four of the
/// vector's entries are summed lane by lane right after its transform, without a transform held
/// per entry.
#[derive(Clone, Debug)]
pub struct Split {
    /// Part $h$ of row $r$ for batch $b$ of $L$ = `SPLIT_LANES` entries at $((2r + h) B + b) L n$,
    /// $B$ the batches: the transforms of the part of each entry of the batch side by side, zero
    /// after the last entry.
    lanes: Vec<f64>,
    rows: usize,
    cols: usize,
    /// The bound on the vectors' coefficients, and the most entries of one exact sum, a multiple
    /// of `SPLIT_LANES`.
    norm: u64,
    span: usize,
    /// $s$.
    shift: u32,
    /// Reduction modulo $q$ of the recombined sums, after adding `offset`, a multiple of $q$
    /// above their absolute values.
    reducer: Reducer,
    offset: u128,
}

impl Plan {
    /// The plan (jali, `Ring::with_modulus`) for a modulus $2 \le q < 2^{63}$ (prime or not) and a
    /// power of two $2 \le n \le 4096$, with the least number of NTT primes whose product exceeds
    /// $(q-1)^2 \cdot n \cdot \mathrm{NADDS}$ (at most three for every such $q$ and $n$).
    ///
    /// # Errors
    /// [`Error::Parameter`] for an unsupported $q$ or $n$.
    pub fn new(q: u64, n: usize) -> Result<Self> {
        if !(2..1 << 63).contains(&q) {
            return Err(Error::Parameter("RNS modulus must be in [2, 2^63)"));
        }
        if !(2..=MAX_DEGREE).contains(&n) || !n.is_power_of_two() {
            return Err(Error::Parameter(
                "RNS degree must be a power of two in [2, 4096]",
            ));
        }
        // (q-1)^2 n NADDS < 2^126 * 2^12 * 2^7 fits 576 bits, as does any product of the table.
        let qm1 = U576::from_u64(q - 1);
        let bound = qm1
            .wrapping_mul(&qm1)
            .wrapping_mul(&U576::from_u64((n * NADDS) as u64));
        let mut product = U576::ONE;
        let mut plans = Vec::new();
        for (index, (p, _)) in FMA_PRIMES.iter().enumerate() {
            plans.push(FmaPlan::new(index, n)?);
            product = product.wrapping_mul(&U64::from_u64(*p));
            if product > bound {
                break;
            }
        }
        if product <= bound {
            return Err(Error::Overflow);
        }
        let primes: Vec<u64> = plans.iter().map(FmaPlan::modulus).collect();
        let crts = (1..=primes.len())
            .map(|k| SmallCrt::new(q, &primes[..k]))
            .collect::<Result<_>>()?;
        Ok(Self {
            q,
            n,
            half_q: q / 2,
            plans,
            crts,
            words: OnceLock::new(),
        })
    }

    /// The least number of primes for sums of at most [`NADDS`] products by a vector of
    /// coefficients of absolute value at most `norm` (module documentation).
    fn primes_for(&self, norm: u64) -> usize {
        let moduli: Vec<u64> = self.plans.iter().map(FmaPlan::modulus).collect();
        // A larger norm takes all primes.
        self.primes_needed(&moduli, norm).min(moduli.len())
    }

    /// The least $k$ such that the product of the first $k$ of `moduli` exceeds $2 \cdot
    /// \mathrm{norm} (q-1) n \cdot \mathrm{NADDS}$, or one more than their number if none does.
    fn primes_needed(&self, moduli: &[u64], norm: u64) -> usize {
        // 2 norm (q-1) n NADDS < 2^64 * 2^63 * 2^19 fits 576 bits, as does a product of the
        // moduli of the tables.
        let bound = U576::from_u64(self.q - 1)
            .wrapping_mul(&U576::from_u64(2 * norm.min(self.half_q)))
            .wrapping_mul(&U576::from_u64((self.n * NADDS) as u64));
        let mut product = U576::ONE;
        for (k, p) in moduli.iter().enumerate() {
            product = product.wrapping_mul(&U64::from_u64(*p));
            if product > bound {
                return k + 1;
            }
        }
        moduli.len() + 1
    }

    /// The span of the first `primes` primes for vector coefficients of absolute value at most
    /// `norm` (module documentation, long sums): the largest $c$ with $2 c n \lfloor q/2 \rfloor
    /// \cdot \mathrm{norm} < P$, at most $2^{62} - 1$ (also for `norm` zero, whose products are
    /// zero) and at most `usize::MAX`.
    fn span(&self, primes: usize, norm: u64) -> usize {
        let moduli: Vec<u64> = self.plans[..primes].iter().map(FmaPlan::modulus).collect();
        self.span_of(&moduli, norm)
    }

    /// [`Plan::span`] for the product $P$ of `moduli`.
    fn span_of(&self, moduli: &[u64], norm: u64) -> usize {
        let cap = (1u64 << 62) - 1;
        let to_usize = |c: u64| usize::try_from(c).unwrap_or(usize::MAX);
        let norm = norm.min(self.half_q);
        if norm == 0 {
            return to_usize(cap);
        }
        let mut product = U576::ONE;
        for p in moduli {
            product = product.wrapping_mul(&U64::from_u64(*p));
        }
        // 2 n floor(q/2) norm < 2^13 2^62 2^62 and c < 2^62: every product fits 576 bits.
        let unit = U576::from_u64(2 * self.n as u64)
            .wrapping_mul(&U576::from_u64(self.half_q))
            .wrapping_mul(&U576::from_u64(norm));
        let fits = |c: u64| U576::from_u64(c).wrapping_mul(&unit) < product;
        // fits(low) holds and fits(high) fails, or high is the cap.
        let (mut low, mut high) = (0u64, cap);
        if fits(high) {
            return to_usize(high);
        }
        while high - low > 1 {
            let middle = low + (high - low) / 2;
            if fits(middle) {
                low = middle;
            } else {
                high = middle;
            }
        }
        to_usize(low)
    }

    /// [`Error::Overflow`] if a centered coefficient of a polynomial of `v` has an absolute value
    /// above `norm`.
    fn check_short<B: AsRef<[u64]>>(&self, v: &[B], norm: u64) -> Result<()> {
        let q = self.q;
        let largest = |a: &[u64]| {
            a.iter()
                .map(|x| {
                    let v = reduce(*x, q);
                    v.min(q - v)
                })
                .fold(0, u64::max)
        };
        if v.iter().any(|x| largest(x.as_ref()) > norm) {
            return Err(Error::Overflow);
        }
        Ok(())
    }

    /// The modulus $q$.
    pub fn modulus(&self) -> u64 {
        self.q
    }

    /// The degree $n$ of $X^n + 1$.
    pub fn degree(&self) -> usize {
        self.n
    }

    /// The selected NTT primes, a prefix of [`FMA_PRIMES`] (jali, `Ring::rns_primes`).
    pub fn primes(&self) -> &[u64] {
        self.crts[self.crts.len() - 1].primes()
    }

    fn check(&self, a: &[u64]) -> Result<()> {
        if a.len() != self.n {
            return Err(Error::Length {
                expected: self.n,
                actual: a.len(),
            });
        }
        Ok(())
    }

    /// The residues modulo each prime of the centered representatives of the polynomials of
    /// `batch` (read modulo $q$, at most $n$ coefficients, the others zero), at most [`LANES`],
    /// transformed into the NTT form, for the first `primes` primes.
    fn forward_batch<A: AsRef<[u64]>>(&self, batch: &[A], primes: usize) -> Vec<Residues> {
        kafes_simd::vectorize(ForwardBatch(self, batch, primes))
    }

    /// The body of [`Plan::forward_batch`], compiled by [`kafes_simd::vectorize`] with the
    /// transforms' bodies inlined.
    #[inline(always)]
    fn forward_batch_body<A: AsRef<[u64]>>(&self, batch: &[A], primes: usize) -> Vec<Residues> {
        let lanes = batch.len();
        debug_assert!((1..=LANES).contains(&lanes));
        let n = self.n;
        let mut out = vec![Vec::with_capacity(primes); lanes];
        let mut centered = vec![0i64; n * lanes];
        to_lanes(
            &mut centered,
            n,
            lanes,
            |l| batch[l].as_ref(),
            0,
            |x| {
                let v = reduce(x, self.q);
                // The coefficients are random, so the selection stays free of branches.
                let negative = v as i64 - self.q as i64;
                select_unpredictable(v > self.half_q, negative, v as i64)
            },
        );
        // A centered value below a prime is its own residue, so one pass serves those primes. The
        // doubles and the transforms' buffer in one allocation, `GAP` apart.
        let mut both = vec![0f64; 2 * n * lanes + GAP];
        let (doubles, rest) = both.split_at_mut(n * lanes);
        let buffer = &mut rest[GAP..];
        for (d, c) in doubles.iter_mut().zip(&centered) {
            *d = *c as f64;
        }
        for plan in &self.plans[..primes] {
            if self.half_q < plan.modulus() {
                buffer.copy_from_slice(doubles);
            } else {
                for (slot, c) in buffer.iter_mut().zip(&centered) {
                    *slot = plan.lift(*c);
                }
            }
            plan.forward_body(buffer, lanes);
            let mut lane_values: Vec<Vec<f64>> = (0..lanes).map(|_| vec![0f64; n]).collect();
            from_lanes(buffer, n, &mut lane_values);
            for (residues, values) in out.iter_mut().zip(lane_values) {
                residues.push(values);
            }
        }
        out
    }

    /// [`Plan::forward_batch`] of any number of polynomials.
    fn forward_all<A: AsRef<[u64]> + Sync>(&self, a: &[A], primes: usize) -> Vec<Residues> {
        a.par_chunks(LANES)
            .flat_map_iter(|batch| self.forward_batch(batch, primes))
            .collect()
    }

    fn zero_accumulator(&self, primes: usize) -> Accumulator {
        Accumulator {
            values: vec![vec![0.0; self.n]; primes],
            pending: 0,
        }
    }

    /// `acc += x * y` in the NTT domain.
    fn mac(&self, acc: &mut Accumulator, x: &Residues, y: &Residues) {
        kafes_simd::vectorize(Mac(self, acc, x, y));
    }

    /// The body of [`Plan::mac`].
    #[inline(always)]
    fn mac_body(&self, acc: &mut Accumulator, x: &Residues, y: &Residues) {
        for (((values, x), y), plan) in acc.values.iter_mut().zip(x).zip(y).zip(&self.plans) {
            plan.mac_body(values, x, y);
        }
        acc.pending += 1;
        if acc.pending == LAZY_SUMS {
            for (values, plan) in acc.values.iter_mut().zip(&self.plans) {
                plan.reduce_body(values);
            }
            acc.pending = 0;
        }
    }

    /// The products of one piece of a sum of `len` products on the Rayon pool: a piece costs one
    /// inverse transform and one CRT, so a few pieces per thread, at most [`NADDS`] products.
    fn piece(len: usize) -> usize {
        (len / (4 * crate::par::current_num_threads())).clamp(16, NADDS)
    }

    /// The accumulator back from the NTT domain, modulo $q$.
    fn flushed(&self, acc: Accumulator) -> Vec<u64> {
        kafes_simd::vectorize(Flushed(self, acc))
    }

    /// The body of [`Plan::flushed`].
    #[inline(always)]
    fn flushed_body(&self, mut acc: Accumulator) -> Vec<u64> {
        // Loops, not closures given to `collect`: a closure inside a function that is not inlined
        // would be compiled outside the instructions of `vectorize`.
        let mut residues: Vec<Vec<u64>> = Vec::with_capacity(acc.values.len());
        for (values, plan) in acc.values.iter_mut().zip(&self.plans) {
            plan.inverse_body(values);
            residues.push(plan.residues(values));
        }
        let crt = &self.crts[residues.len() - 1];
        let mut out = vec![0u64; self.n];
        for (j, o) in out.iter_mut().enumerate() {
            *o = crt.reconstruct_column(&residues, j);
        }
        out
    }

    /// $x + y$ coefficientwise, modulo $q$.
    fn sum(&self, mut x: Vec<u64>, y: &[u64]) -> Vec<u64> {
        for (x, y) in x.iter_mut().zip(y) {
            *x = add_mod(*x, *y, self.q);
        }
        x
    }

    /// The exact product $ab$ in $\mathbb Z_q\[X\]/(X^n + 1)$ (coefficients read modulo $q$).
    ///
    /// # Errors
    /// [`Error::Length`] unless both operands have $n$ coefficients.
    pub fn mul(&self, a: &[u64], b: &[u64]) -> Result<Vec<u64>> {
        self.inner(&[a], &[b])
    }

    /// The exact inner product $\sum_t a_t b_t$ in $\mathbb Z_q\[X\]/(X^n + 1)$; up to [`NADDS`]
    /// products are accumulated in the NTT domain before each CRT (jali, `RnsProduct::mac`). The
    /// empty sum is zero.
    ///
    /// # Errors
    /// [`Error::Length`] if the two sides have different lengths or a polynomial does not have
    /// $n$ coefficients.
    pub fn inner<A, B>(&self, a: &[A], b: &[B]) -> Result<Vec<u64>>
    where
        A: AsRef<[u64]> + Sync,
        B: AsRef<[u64]> + Sync,
    {
        for x in a
            .iter()
            .map(AsRef::as_ref)
            .chain(b.iter().map(AsRef::as_ref))
        {
            self.check(x)?;
        }
        self.inner_padded(a, b)
    }

    /// [`Plan::inner`] of polynomials with at most $n$ coefficients, the others zero: with $n$ a
    /// degree of twice theirs, a product over $\mathbb Z_q\[X\]$ that does not wrap.
    ///
    /// # Errors
    /// [`Error::Length`] if the two sides have different lengths or a polynomial has more than
    /// $n$ coefficients.
    pub fn inner_padded<A, B>(&self, a: &[A], b: &[B]) -> Result<Vec<u64>>
    where
        A: AsRef<[u64]> + Sync,
        B: AsRef<[u64]> + Sync,
    {
        if a.len() != b.len() {
            return Err(Error::Length {
                expected: a.len(),
                actual: b.len(),
            });
        }
        if let Some(x) = a
            .iter()
            .map(AsRef::as_ref)
            .chain(b.iter().map(AsRef::as_ref))
            .find(|x| x.len() > self.n)
        {
            return Err(Error::Length {
                expected: self.n,
                actual: x.len(),
            });
        }
        let piece = Self::piece(a.len());
        let primes = self.plans.len();
        Ok(a.par_chunks(piece)
            .zip(b.par_chunks(piece))
            .map(|(chunk_a, chunk_b)| {
                let mut acc = self.zero_accumulator(primes);
                for (xs, ys) in chunk_a.chunks(LANES / 2).zip(chunk_b.chunks(LANES / 2)) {
                    let both: Vec<&[u64]> = xs
                        .iter()
                        .map(AsRef::as_ref)
                        .chain(ys.iter().map(AsRef::as_ref))
                        .collect();
                    let forms = self.forward_batch(&both, primes);
                    let (xs, ys) = forms.split_at(xs.len());
                    for (x, y) in xs.iter().zip(ys) {
                        self.mac(&mut acc, x, y);
                    }
                }
                self.flushed(acc)
            })
            .reduce(|| vec![0; self.n], |x, y| self.sum(x, &y)))
    }

    /// The matrix `m` in the NTT form, for [`Plan::mat_vec_prepared`].
    ///
    /// # Errors
    /// [`Error::Length`] if a polynomial does not have $n$ coefficients.
    pub fn prepare<R, A>(&self, m: &[R]) -> Result<Prepared>
    where
        R: AsRef<[A]> + Sync,
        A: AsRef<[u64]> + Sync,
    {
        self.prepare_short(m, self.half_q)
    }

    /// [`Plan::prepare`] for vectors of centered coefficients of absolute value at most `norm`,
    /// with the primes these take (module documentation).
    ///
    /// # Errors
    /// [`Error::Length`] if a polynomial does not have $n$ coefficients.
    pub fn prepare_short<R, A>(&self, m: &[R], norm: u64) -> Result<Prepared>
    where
        R: AsRef<[A]> + Sync,
        A: AsRef<[u64]> + Sync,
    {
        for x in m.iter().flat_map(AsRef::as_ref) {
            self.check(x.as_ref())?;
        }
        let primes = self.primes_for(norm);
        let rows = m
            .par_iter()
            .map(|row| self.forward_all(row.as_ref(), primes))
            .collect();
        // A matrix of all the primes takes full-range vectors (its bound is not checked).
        let bound = if primes < self.plans.len() {
            norm
        } else {
            self.half_q
        };
        let span = self.span(primes, bound);
        debug_assert!(span >= NADDS, "every piece fits one sum");
        Ok(Prepared {
            rows,
            primes,
            norm,
            span,
            words: None,
        })
    }

    /// [`Plan::mat_vec`] of a matrix from [`Plan::prepare`].
    ///
    /// # Errors
    /// [`Error::Length`] if a row does not have one entry per entry of $v$, or a polynomial
    /// does not have $n$ coefficients; [`Error::Overflow`] for a vector above the bound of
    /// [`Plan::prepare_short`].
    pub fn mat_vec_prepared<B>(&self, m: &Prepared, v: &[B]) -> Result<Vec<Vec<u64>>>
    where
        B: AsRef<[u64]> + Sync,
    {
        if let Some(w) = &m.words {
            if w.cols() != v.len() {
                return Err(Error::Length {
                    expected: v.len(),
                    actual: w.cols(),
                });
            }
            for x in v {
                self.check(x.as_ref())?;
            }
            self.check_short(v, m.norm)?;
            let n = self.n;
            let pieces = (0..v.len())
                .step_by(NADDS)
                .map(|s| s..(s + NADDS).min(v.len()));
            let mut products = self.words_pieces_many(
                &mut Scratch::default(),
                m,
                w,
                1,
                pieces,
                |_, piece, out| {
                    for (entry, values) in v[piece].iter().zip(out.chunks_exact_mut(n)) {
                        for (o, x) in values.iter_mut().zip(entry.as_ref()) {
                            *o = self.centered(*x);
                        }
                    }
                    Ok(())
                },
            )?;
            return Ok(products.pop().unwrap_or_default());
        }
        for row in &m.rows {
            if row.len() != v.len() {
                return Err(Error::Length {
                    expected: v.len(),
                    actual: row.len(),
                });
            }
        }
        for x in v {
            self.check(x.as_ref())?;
        }
        if m.primes < self.plans.len() {
            self.check_short(v, m.norm)?;
        }
        let v_ntt = self.forward_all(v, m.primes);
        let piece = Self::piece(v.len());
        Ok(m.rows
            .par_iter()
            .map(|row| {
                row.par_chunks(piece)
                    .zip(v_ntt.par_chunks(piece))
                    .map(|(chunk_m, chunk_v)| {
                        let mut acc = self.zero_accumulator(m.primes);
                        for (x, y) in chunk_m.iter().zip(chunk_v) {
                            self.mac(&mut acc, x, y);
                        }
                        self.flushed(acc)
                    })
                    .reduce(|| vec![0; self.n], |x, y| self.sum(x, &y))
            })
            .collect())
    }

    /// [`Plan::mat_vec_prepared`] of a vector given in pieces by its centered coefficients, without
    /// a transform held per entry: `fill(piece, out)` writes the centered coefficients of the
    /// entries `piece` of the vector into `out`, $n$ per entry and entry by entry, each of absolute
    /// value at most $\lfloor q/2 \rfloor$ (and the norm of `m` when it has fewer primes). The
    /// pieces cover the vector in order, at most [`NADDS`] entries each. Each piece is transformed
    /// into a scratch buffer (as the transforms of [`Plan::mat_vec_prepared`], [`LANES`] entries at
    /// a time; a coefficient is its own residue modulo every prime above that bound, which then
    /// takes it without a reduction), and its products by the columns of `m` are added in the NTT
    /// form to one sum per row, which the CRT brings back before the products since the last time
    /// would exceed the span of `m` (module documentation, long sums), and at the end; those sums
    /// are added modulo $q$. Every sum is exact, so the result is that of
    /// [`Plan::mat_vec_prepared`] on the same vector. Sequential, for callers that run many vectors
    /// in parallel.
    ///
    /// # Errors
    /// [`Error::Length`] unless the pieces cover the rows' length in order with 1 to [`NADDS`]
    /// entries each, or for rows of different lengths; [`Error::Overflow`] for a coefficient
    /// above the bound of [`Plan::prepare_short`]; those of `fill`.
    pub fn mat_vec_prepared_pieces(
        &self,
        m: &Prepared,
        pieces: impl IntoIterator<Item = Range<usize>>,
        mut fill: impl FnMut(Range<usize>, &mut [i64]) -> Result<()>,
    ) -> Result<Vec<Vec<u64>>> {
        if let Some(w) = &m.words {
            let mut products = self.words_pieces_many(
                &mut Scratch::default(),
                m,
                w,
                1,
                pieces,
                |_, piece, out| fill(piece, out),
            )?;
            return Ok(products.pop().unwrap_or_default());
        }
        let len = m.rows.first().map_or(0, Vec::len);
        for row in &m.rows {
            if row.len() != len {
                return Err(Error::Length {
                    expected: len,
                    actual: row.len(),
                });
            }
        }
        let (n, primes) = (self.n, m.primes);
        let short = primes < self.plans.len();
        let bound = if short { m.norm } else { self.half_q };
        let mut out = vec![vec![0u64; n]; m.rows.len()];
        let mut centered = vec![0i64; NADDS * n];
        // Entry k of a piece, prime p, at (k primes + p) n.
        let mut transformed = vec![0f64; NADDS * primes * n];
        // The lanes and their doubles in one allocation, `GAP` apart.
        let mut both = vec![0f64; 2 * LANES * n + GAP];
        let (lanes_buffer, rest) = both.split_at_mut(LANES * n);
        let doubles_buffer = &mut rest[GAP..];
        // One sum per row, with the number of products since it was last brought back.
        let mut accs: Vec<Accumulator> = (0..m.rows.len())
            .map(|_| self.zero_accumulator(primes))
            .collect();
        let mut summed = 0;
        let mut next = 0;
        for piece in pieces {
            let count = piece.len();
            if piece.start != next || piece.end > len || count == 0 || count > NADDS {
                return Err(Error::Length {
                    expected: next,
                    actual: piece.start,
                });
            }
            let values = &mut centered[..count * n];
            fill(piece.clone(), values)?;
            if values.iter().any(|c| c.unsigned_abs() > bound) {
                return Err(Error::Overflow);
            }
            for (batch_index, batch) in values.chunks(LANES * n).enumerate() {
                self.transform_lanes(
                    batch,
                    bound,
                    primes,
                    lanes_buffer,
                    doubles_buffer,
                    &mut transformed,
                    batch_index * LANES,
                );
            }
            if summed + count > m.span {
                for (acc, sum) in accs.iter_mut().zip(out.iter_mut()) {
                    self.flush_into(acc, sum);
                }
                summed = 0;
            }
            for (row, acc) in m.rows.iter().zip(accs.iter_mut()) {
                for (k, x) in row[piece.clone()].iter().enumerate() {
                    self.mac_flat(acc, x, &transformed[k * primes * n..][..primes * n]);
                }
            }
            summed += count;
            next = piece.end;
        }
        if next != len {
            return Err(Error::Length {
                expected: len,
                actual: next,
            });
        }
        for (acc, sum) in accs.iter_mut().zip(out.iter_mut()) {
            self.flush_into(acc, sum);
        }
        Ok(out)
    }

    /// [`Plan::mat_vec_prepared_pieces`] for `vectors` vectors at once, given in the same pieces:
    /// `fill(v, piece, out)` writes the entries `piece` of vector `v`. Each prepared entry of
    /// `m` is read once per piece for all the vectors, with one sum per row and vector, so each
    /// vector gets the products of [`Plan::mat_vec_prepared_pieces`]. Returns the products of
    /// vector `v` at index `v`.
    ///
    /// # Errors
    /// As [`Plan::mat_vec_prepared_pieces`].
    pub fn mat_vec_prepared_pieces_many(
        &self,
        m: &Prepared,
        vectors: usize,
        pieces: impl IntoIterator<Item = Range<usize>>,
        fill: impl FnMut(usize, Range<usize>, &mut [i64]) -> Result<()>,
    ) -> Result<Vec<Vec<Vec<u64>>>> {
        self.mat_vec_prepared_pieces_many_with(&mut Scratch::default(), m, vectors, pieces, fill)
    }

    /// [`Plan::mat_vec_prepared_pieces_many`] with the buffers of `scratch`, which a caller keeps
    /// for many calls: the same products. The buffers are not cleared between calls, so `fill`
    /// writes every value of `out`, as there: the $n$ coefficients of each entry of the piece.
    ///
    /// # Errors
    /// As [`Plan::mat_vec_prepared_pieces`].
    pub fn mat_vec_prepared_pieces_many_with(
        &self,
        scratch: &mut Scratch,
        m: &Prepared,
        vectors: usize,
        pieces: impl IntoIterator<Item = Range<usize>>,
        mut fill: impl FnMut(usize, Range<usize>, &mut [i64]) -> Result<()>,
    ) -> Result<Vec<Vec<Vec<u64>>>> {
        if let Some(w) = &m.words {
            return self.words_pieces_many(scratch, m, w, vectors, pieces, fill);
        }
        let len = m.rows.first().map_or(0, Vec::len);
        for row in &m.rows {
            if row.len() != len {
                return Err(Error::Length {
                    expected: len,
                    actual: row.len(),
                });
            }
        }
        let (n, primes) = (self.n, m.primes);
        let short = primes < self.plans.len();
        let bound = if short { m.norm } else { self.half_q };
        let mut out = vec![vec![vec![0u64; n]; m.rows.len()]; vectors];
        let Scratch {
            centered,
            transformed,
            lanes,
            accs,
            ..
        } = scratch;
        // Every entry that a piece reads, it writes first: the centered values by `fill`, the
        // transforms of its entries, the lanes and their doubles by `transform_lanes`.
        let centered = at_least(centered, NADDS * n);
        // Vector v, entry k of a piece, prime p, at ((v NADDS + k) primes + p) n.
        let transformed = at_least(transformed, vectors * NADDS * primes * n);
        // The lanes and their doubles in one buffer, `GAP` apart.
        let both = at_least(lanes, 2 * LANES * n + GAP);
        let (lanes_buffer, rest) = both.split_at_mut(LANES * n);
        let doubles_buffer = &mut rest[GAP..GAP + LANES * n];
        // The sum of row r and vector v at r vectors + v. The sums start at zero, and every flush
        // leaves them there.
        let sums = m.rows.len() * vectors;
        accs.truncate(sums);
        for acc in accs.iter_mut() {
            if acc.values.len() == primes && acc.values.iter().all(|v| v.len() == n) {
                acc.values.iter_mut().for_each(|v| v.fill(0.0));
                acc.pending = 0;
            } else {
                *acc = self.zero_accumulator(primes);
            }
        }
        while accs.len() < sums {
            accs.push(self.zero_accumulator(primes));
        }
        // The products in the sums since they were last brought back.
        let mut summed = 0;
        let mut next = 0;
        for piece in pieces {
            let count = piece.len();
            if piece.start != next || piece.end > len || count == 0 || count > NADDS {
                return Err(Error::Length {
                    expected: next,
                    actual: piece.start,
                });
            }
            for v in 0..vectors {
                let values = &mut centered[..count * n];
                fill(v, piece.clone(), values)?;
                if values.iter().any(|c| c.unsigned_abs() > bound) {
                    return Err(Error::Overflow);
                }
                for (batch_index, batch) in values.chunks(LANES * n).enumerate() {
                    self.transform_lanes(
                        batch,
                        bound,
                        primes,
                        lanes_buffer,
                        doubles_buffer,
                        transformed,
                        v * NADDS + batch_index * LANES,
                    );
                }
            }
            if summed + count > m.span {
                self.flush_all(accs, vectors, &mut out);
                summed = 0;
            }
            for (row, row_accs) in m.rows.iter().zip(accs.chunks_mut(vectors.max(1))) {
                for (k, x) in row[piece.clone()].iter().enumerate() {
                    for (v, acc) in row_accs.iter_mut().enumerate() {
                        let at = (v * NADDS + k) * primes * n;
                        self.mac_flat(acc, x, &transformed[at..][..primes * n]);
                    }
                }
            }
            summed += count;
            next = piece.end;
        }
        if next != len {
            return Err(Error::Length {
                expected: len,
                actual: next,
            });
        }
        self.flush_all(accs, vectors, &mut out);
        Ok(out)
    }

    /// Brings back the sums of [`Plan::mat_vec_prepared_pieces_many_with`] (row r and vector v at
    /// r `vectors` + v) into the products, `out[v][r]`.
    fn flush_all(&self, accs: &mut [Accumulator], vectors: usize, out: &mut [Vec<Vec<u64>>]) {
        for (i, acc) in accs.iter_mut().enumerate() {
            self.flush_into(acc, &mut out[i % vectors][i / vectors]);
        }
    }

    /// $s$ and the bound on the parts of a centered entry, $\max(2^{s-1}, \lfloor (\lfloor q/2
    /// \rfloor + 2^{s-1})/2^s \rfloor)$, for [`Split`].
    fn split_shift(&self) -> (u32, u64) {
        let bits = u64::BITS - self.half_q.leading_zeros();
        let shift = bits.div_ceil(2).max(1);
        let low = 1u64 << (shift - 1);
        (shift, low.max((self.half_q + low) >> shift))
    }

    /// The matrix `m` (rows of entries of $n$ coefficients, read modulo $q$) for vectors of
    /// centered coefficients of absolute value at most `norm`, in the NTT form of one prime
    /// ([`Split`]). A sum of $c$ products by a part has coefficients of absolute value at most $c n
    /// B \cdot$ `norm`, $B$ the bound on the parts, and the sums of [`Plan::mat_vec_split_with`]
    /// take $c$ up to the largest multiple of the batch (four entries) that keeps this at most
    /// $(p - 1)/2$ for the prime $p$, so that the residue of each, centered, is the sum.
    ///
    /// # Errors
    /// [`Error::Length`] if a polynomial does not have $n$ coefficients or the rows have different
    /// lengths, and [`Error::Parameter`] if `norm` is too large for sums of four products in one
    /// prime, for which [`Plan::prepare_short`] serves.
    pub fn prepare_split<R, A>(&self, m: &[R], norm: u64) -> Result<Split>
    where
        R: AsRef<[A]> + Sync,
        A: AsRef<[u64]> + Sync,
    {
        for x in m.iter().flat_map(AsRef::as_ref) {
            self.check(x.as_ref())?;
        }
        let cols = m.first().map_or(0, |row| row.as_ref().len());
        if let Some(row) = m.iter().find(|row| row.as_ref().len() != cols) {
            return Err(Error::Length {
                expected: cols,
                actual: row.as_ref().len(),
            });
        }
        let (shift, bound) = self.split_shift();
        let p = self.plans[0].modulus();
        let per_entry = u128::from(bound) * self.n as u128 * u128::from(norm.max(1));
        let span =
            (u128::from((p - 1) / 2) / per_entry).min(1 << 40) as usize / SPLIT_LANES * SPLIT_LANES;
        if span == 0 {
            return Err(Error::Parameter(
                "the vectors are too large for products in one prime",
            ));
        }
        let batches = cols.div_ceil(SPLIT_LANES);
        let width = SPLIT_LANES * self.n;
        let mut lanes = vec![0f64; m.len() * 2 * batches * width];
        lanes
            .par_chunks_mut(width)
            .enumerate()
            .for_each(|(index, buffer)| {
                let (r, rest) = (index / (2 * batches), index % (2 * batches));
                kafes_simd::vectorize(SplitPart {
                    plan: self,
                    row: m[r].as_ref(),
                    high: rest >= batches,
                    batch: rest % batches,
                    shift,
                    buffer,
                });
            });
        // The recombined sums are below 2^49 (2^31 + 1) < 2^81 in absolute value (s <= 31).
        let q = u128::from(self.q);
        Ok(Split {
            lanes,
            rows: m.len(),
            cols,
            norm,
            span,
            shift,
            reducer: Reducer::new(self.q),
            offset: ((1u128 << 81) / q + 1) * q,
        })
    }

    /// The body of a part of [`Plan::prepare_split`]: the part (`high` or low) of the entries of
    /// batch `batch` of `row`, side by side, transformed.
    #[inline(always)]
    fn split_part_body<A: AsRef<[u64]>>(
        &self,
        row: &[A],
        high: bool,
        batch: usize,
        shift: u32,
        buffer: &mut [f64],
    ) {
        let (n, q, half) = (self.n, self.q, self.half_q);
        let first = batch * SPLIT_LANES;
        let low_bound = 1i64 << (shift - 1);
        let mask = (1i64 << shift) - 1;
        split_lanes(
            buffer,
            n,
            |l| row.get(first + l).map_or(&[][..], AsRef::as_ref),
            |x: u64| {
                let v = reduce(x, q);
                let centered = if v > half {
                    v as i64 - q as i64
                } else {
                    v as i64
                };
                let low = ((centered + low_bound) & mask) - low_bound;
                if high {
                    ((centered - low) >> shift) as f64
                } else {
                    low as f64
                }
            },
        );
        self.plans[0].forward_body(buffer, SPLIT_LANES);
    }

    /// $\mathbf M \mathbf v$ for a matrix of [`Plan::prepare_split`] and a vector given by its
    /// centered coefficients, entry by entry ($n$ each, as many entries as the matrix has
    /// columns), each of absolute value at most the bound of the matrix, in any signed integer
    /// type: the exact products of [`Plan::mat_vec_short`] on the same vector. The entries are
    /// transformed four at a time for the one prime, each batch's products by both parts of
    /// every row are summed lane by lane at once, and each sum of at most the matrix's span of
    /// entries is brought back, its lanes added, and recombined modulo $q$ with the buffers of
    /// `scratch`. Sequential, for callers that run many vectors in parallel.
    ///
    /// # Errors
    /// [`Error::Length`] unless the vector has $n$ coefficients per column of the matrix, and
    /// [`Error::Overflow`] for a coefficient above the bound of the matrix.
    pub fn mat_vec_split_with<T>(
        &self,
        scratch: &mut Scratch,
        m: &Split,
        v: &[T],
    ) -> Result<Vec<Vec<u64>>>
    where
        T: Copy + Into<i64>,
    {
        self.mat_vec_split_kernels(kafes_simd::kernels(), scratch, m, v)
    }

    /// [`Plan::mat_vec_split_with`] compiled for the vector instructions of `kernels` (for the
    /// tests, which compare every choice): the same products.
    fn mat_vec_split_kernels<T>(
        &self,
        kernels: kafes_simd::Kernels,
        scratch: &mut Scratch,
        m: &Split,
        v: &[T],
    ) -> Result<Vec<Vec<u64>>>
    where
        T: Copy + Into<i64>,
    {
        let n = self.n;
        if v.len() != m.cols * n {
            return Err(Error::Length {
                expected: m.cols * n,
                actual: v.len(),
            });
        }
        if v.iter()
            .any(|x| Into::<i64>::into(*x).unsigned_abs() > m.norm)
        {
            return Err(Error::Overflow);
        }
        let mut out = vec![vec![0u64; n]; m.rows];
        if m.cols == 0 {
            return Ok(out);
        }
        let width = SPLIT_LANES * n;
        let buffer = at_least(&mut scratch.lanes, width);
        let accs = at_least(&mut scratch.doubles, 2 * m.rows * width);
        let sums = at_least(&mut scratch.transformed, 2 * n);
        kafes_simd::vectorize_with(
            kernels,
            SplitProducts {
                plan: self,
                m,
                v,
                buffer,
                accs,
                sums,
                out: &mut out,
            },
        );
        Ok(out)
    }

    /// The body of [`Plan::mat_vec_split_with`], with the transforms' bodies inlined.
    #[allow(clippy::too_many_arguments)] // the matrix, the vector, three buffers, the output
    #[inline(always)]
    fn split_products_body<T: Copy + Into<i64>>(
        &self,
        m: &Split,
        v: &[T],
        buffer: &mut [f64],
        accs: &mut [f64],
        sums: &mut [f64],
        out: &mut [Vec<u64>],
    ) {
        let n = self.n;
        let plan = &self.plans[0];
        let width = SPLIT_LANES * n;
        let batches = m.cols.div_ceil(SPLIT_LANES);
        accs.fill(0.0);
        let (mut pending, mut summed) = (0, 0);
        for b in 0..batches {
            let first = b * SPLIT_LANES;
            let count = (m.cols - first).min(SPLIT_LANES);
            let entries = &v[first * n..(first + count) * n];
            split_lanes(
                buffer,
                n,
                |l| entries.get(l * n..(l + 1) * n).unwrap_or(&[]),
                |c: T| {
                    let c: i64 = c.into();
                    c as f64
                },
            );
            plan.forward_body(buffer, SPLIT_LANES);
            for (part, acc) in accs.chunks_exact_mut(width).enumerate() {
                plan.mac_body(
                    acc,
                    buffer,
                    &m.lanes[(part * batches + b) * width..][..width],
                );
            }
            pending += 1;
            summed += SPLIT_LANES;
            if b + 1 == batches || summed == m.span {
                self.split_flush(m, accs, sums, out);
                (pending, summed) = (0, 0);
            } else if pending == LAZY_SUMS {
                for acc in accs.chunks_exact_mut(width) {
                    plan.reduce_body(acc);
                }
                pending = 0;
            }
        }
    }

    /// Adds the sums of `accs` (both parts of every row, lane by lane, each at most $8p$) to `out`
    /// modulo $q$, and clears them: per part, each lane reduced to at most $0.51 p$, the lanes
    /// added (at most $4.08 p$), the inverse transform, the residue centered (the sum itself), and
    /// per row $2^s S_1 + S_0$ modulo $q$.
    #[inline(always)]
    fn split_flush(&self, m: &Split, accs: &mut [f64], sums: &mut [f64], out: &mut [Vec<u64>]) {
        let n = self.n;
        let plan = &self.plans[0];
        let width = SPLIT_LANES * n;
        let p = plan.modulus() as i64;
        let half = (p - 1) / 2;
        let centered = |x: f64| -> i64 {
            let r = x as i64;
            if r > half {
                r - p
            } else if r < -half {
                r + p
            } else {
                r
            }
        };
        for (r, row) in out.iter_mut().enumerate() {
            for h in 0..2 {
                let acc = &mut accs[(2 * r + h) * width..][..width];
                plan.reduce_body(acc);
                let sum = &mut sums[h * n..][..n];
                for (s, lanes) in sum.iter_mut().zip(acc.as_chunks::<SPLIT_LANES>().0) {
                    let mut t = 0.0;
                    for x in lanes {
                        t += *x;
                    }
                    *s = t;
                }
                acc.fill(0.0);
                plan.inverse_body(sum);
            }
            let (low, high) = sums.split_at(n);
            for ((o, x0), x1) in row.iter_mut().zip(low).zip(high) {
                let value = (i128::from(centered(*x1)) << m.shift) + i128::from(centered(*x0));
                let t = m.reducer.reduce((value + m.offset as i128) as u128);
                *o = add_mod(*o, t, self.q);
            }
        }
    }

    /// The forward transforms of the entries of `batch` (at most [`LANES`] of $n$ centered values
    /// each, of absolute value at most `bound`) for the first `primes` primes, [`LANES`] at a
    /// time, into `transformed`: entry $l$, prime $p$ at $((k + l) \cdot \mathrm{primes} + p) n$.
    /// Below a prime a value is its own residue, so the doubles of the values are laid out once
    /// for every such prime (`doubles`, as `buffer` [`LANES`] $n$ long).
    #[allow(clippy::too_many_arguments)] // the batch, its bound, the primes, two buffers, the output
    fn transform_lanes(
        &self,
        batch: &[i64],
        bound: u64,
        primes: usize,
        buffer: &mut [f64],
        doubles: &mut [f64],
        transformed: &mut [f64],
        k: usize,
    ) {
        kafes_simd::vectorize(TransformLanes {
            plan: self,
            batch,
            bound,
            primes,
            buffer,
            doubles,
            transformed,
            k,
        });
    }

    /// The body of [`Plan::transform_lanes`].
    #[allow(clippy::too_many_arguments)] // as `transform_lanes`
    #[inline(always)]
    fn transform_lanes_body(
        &self,
        batch: &[i64],
        bound: u64,
        primes: usize,
        buffer: &mut [f64],
        doubles: &mut [f64],
        transformed: &mut [f64],
        k: usize,
    ) {
        let n = self.n;
        let lanes = batch.len() / n;
        let entry = |l: usize| &batch[l * n..][..n];
        let buffer = &mut buffer[..lanes * n];
        let doubles = &mut doubles[..lanes * n];
        let plans = &self.plans[..primes];
        if plans.iter().any(|plan| bound < plan.modulus()) {
            to_lanes(doubles, n, lanes, entry, 0.0, |c| c as f64);
        }
        for (p, plan) in plans.iter().enumerate() {
            if bound < plan.modulus() {
                buffer.copy_from_slice(doubles);
            } else {
                to_lanes(buffer, n, lanes, entry, 0.0, |c| plan.lift(c));
            }
            plan.forward_body(buffer, lanes);
            let first = (k * primes + p) * n;
            let mut outs: Vec<&mut [f64]> = transformed[first..]
                .chunks_mut(primes * n)
                .take(lanes)
                .collect();
            from_lanes(buffer, n, &mut outs);
        }
    }

    /// [`Plan::mac`] with `y` given as the residues of its primes side by side, $n$ each.
    fn mac_flat(&self, acc: &mut Accumulator, x: &Residues, y: &[f64]) {
        kafes_simd::vectorize(MacFlat(self, acc, x, y));
    }

    /// The body of [`Plan::mac_flat`].
    #[inline(always)]
    fn mac_flat_body(&self, acc: &mut Accumulator, x: &Residues, y: &[f64]) {
        let n = self.n;
        for (p, ((values, x), plan)) in acc.values.iter_mut().zip(x).zip(&self.plans).enumerate() {
            plan.mac_body(values, x, &y[p * n..][..n]);
        }
        acc.pending += 1;
        if acc.pending == LAZY_SUMS {
            for (values, plan) in acc.values.iter_mut().zip(&self.plans) {
                plan.reduce_body(values);
            }
            acc.pending = 0;
        }
    }

    /// Adds the value of `acc` modulo $q$ to `out`, as [`Plan::flushed`] forms it (the inverse
    /// transforms, then the CRT of each coefficient), and clears `acc`.
    fn flush_into(&self, acc: &mut Accumulator, out: &mut [u64]) {
        kafes_simd::vectorize(FlushInto(self, acc, out));
    }

    /// The body of [`Plan::flush_into`].
    #[inline(always)]
    fn flush_into_body(&self, acc: &mut Accumulator, out: &mut [u64]) {
        for (values, plan) in acc.values.iter_mut().zip(&self.plans) {
            plan.inverse_body(values);
        }
        let crt = &self.crts[acc.values.len() - 1];
        for (j, o) in out.iter_mut().enumerate() {
            let v = crt.reconstruct_with(|i| self.plans[i].residue(acc.values[i][j]));
            *o = add_mod(*o, v, self.q);
        }
        for values in &mut acc.values {
            values.fill(0.0);
        }
        acc.pending = 0;
    }

    /// The exact matrix-vector product $(\sum_j m_{ij} v_j)\_i$ over $\mathbb Z_q\[X\]/(X^n + 1)$,
    /// as for $\mathbf t = \mathbf A \mathbf s$. Each entry of $v$ is transformed once; each row is
    /// an inner product as in [`Plan::inner`].
    ///
    /// # Errors
    /// [`Error::Length`] if a row does not have one entry per entry of $v$, or a polynomial
    /// does not have $n$ coefficients.
    pub fn mat_vec<R, A, B>(&self, m: &[R], v: &[B]) -> Result<Vec<Vec<u64>>>
    where
        R: AsRef<[A]> + Sync,
        A: AsRef<[u64]> + Sync,
        B: AsRef<[u64]> + Sync,
    {
        self.mat_vec_short(m, v, self.half_q)
    }

    /// [`Plan::mat_vec`] of a vector of centered coefficients of absolute value at most `norm`,
    /// with the primes these take (module documentation).
    ///
    /// # Errors
    /// As [`Plan::mat_vec`], and [`Error::Overflow`] for a vector above the bound.
    pub fn mat_vec_short<R, A, B>(&self, m: &[R], v: &[B], norm: u64) -> Result<Vec<Vec<u64>>>
    where
        R: AsRef<[A]> + Sync,
        A: AsRef<[u64]> + Sync,
        B: AsRef<[u64]> + Sync,
    {
        for row in m {
            if row.as_ref().len() != v.len() {
                return Err(Error::Length {
                    expected: v.len(),
                    actual: row.as_ref().len(),
                });
            }
            for x in row.as_ref() {
                self.check(x.as_ref())?;
            }
        }
        for x in v {
            self.check(x.as_ref())?;
        }
        let primes = self.primes_for(norm);
        if primes < self.plans.len() {
            self.check_short(v, norm)?;
        }
        let v_ntt = self.forward_all(v, primes);
        let piece = Self::piece(v.len());
        Ok(m.par_iter()
            .map(|row| {
                row.as_ref()
                    .par_chunks(piece)
                    .zip(v_ntt.par_chunks(piece))
                    .map(|(chunk_m, chunk_v)| {
                        let mut acc = self.zero_accumulator(primes);
                        for (xs, ys) in chunk_m.chunks(LANES).zip(chunk_v.chunks(LANES)) {
                            for (x, y) in self.forward_batch(xs, primes).iter().zip(ys) {
                                self.mac(&mut acc, x, y);
                            }
                        }
                        self.flushed(acc)
                    })
                    .reduce(|| vec![0; self.n], |x, y| self.sum(x, &y))
            })
            .collect())
    }
}

/// The helpers of [`Plan`] as computations of [`kafes_simd::vectorize`]: each runs its body, with
/// the bodies of the transforms (`crate::fma`) inlined, so that the lifts, layouts, products,
/// reductions and the CRT around the transforms are compiled for the processor's widest vector
/// instructions too. The same results for every choice.
struct ForwardBatch<'a, A>(&'a Plan, &'a [A], usize);

impl<A: AsRef<[u64]>> Vectorize for ForwardBatch<'_, A> {
    type Output = Vec<Residues>;

    #[inline(always)]
    fn run(self) -> Vec<Residues> {
        self.0.forward_batch_body(self.1, self.2)
    }
}

/// [`Plan::mac`] as a computation of [`kafes_simd::vectorize`].
struct Mac<'a>(&'a Plan, &'a mut Accumulator, &'a Residues, &'a Residues);

impl Vectorize for Mac<'_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        self.0.mac_body(self.1, self.2, self.3);
    }
}

/// [`Plan::mac_flat`] as a computation of [`kafes_simd::vectorize`].
struct MacFlat<'a>(&'a Plan, &'a mut Accumulator, &'a Residues, &'a [f64]);

impl Vectorize for MacFlat<'_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        self.0.mac_flat_body(self.1, self.2, self.3);
    }
}

/// [`Plan::flushed`] as a computation of [`kafes_simd::vectorize`].
struct Flushed<'a>(&'a Plan, Accumulator);

impl Vectorize for Flushed<'_> {
    type Output = Vec<u64>;

    #[inline(always)]
    fn run(self) -> Vec<u64> {
        self.0.flushed_body(self.1)
    }
}

/// [`Plan::flush_into`] as a computation of [`kafes_simd::vectorize`].
struct FlushInto<'a>(&'a Plan, &'a mut Accumulator, &'a mut [u64]);

impl Vectorize for FlushInto<'_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        self.0.flush_into_body(self.1, self.2);
    }
}

/// [`Plan::transform_lanes`] as a computation of [`kafes_simd::vectorize`].
struct TransformLanes<'a> {
    plan: &'a Plan,
    batch: &'a [i64],
    bound: u64,
    primes: usize,
    buffer: &'a mut [f64],
    doubles: &'a mut [f64],
    transformed: &'a mut [f64],
    k: usize,
}

impl Vectorize for TransformLanes<'_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        self.plan.transform_lanes_body(
            self.batch,
            self.bound,
            self.primes,
            self.buffer,
            self.doubles,
            self.transformed,
            self.k,
        );
    }
}

/// A part of [`Plan::prepare_split`] as a computation of [`kafes_simd::vectorize`].
struct SplitPart<'a, A> {
    plan: &'a Plan,
    row: &'a [A],
    high: bool,
    batch: usize,
    shift: u32,
    buffer: &'a mut [f64],
}

impl<A: AsRef<[u64]>> Vectorize for SplitPart<'_, A> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        self.plan
            .split_part_body(self.row, self.high, self.batch, self.shift, self.buffer);
    }
}

/// [`Plan::mat_vec_split_with`] as a computation of [`kafes_simd::vectorize`].
struct SplitProducts<'a, T> {
    plan: &'a Plan,
    m: &'a Split,
    v: &'a [T],
    buffer: &'a mut [f64],
    accs: &'a mut [f64],
    sums: &'a mut [f64],
    out: &'a mut [Vec<u64>],
}

impl<T: Copy + Into<i64>> Vectorize for SplitProducts<'_, T> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        self.plan
            .split_products_body(self.m, self.v, self.buffer, self.accs, self.sums, self.out);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::arith::tests::SplitMix;

    /// `to_lanes` and `from_lanes`, by blocks or not, against the layout of the transforms written
    /// value by value (value $j$ of entry $l$ at $j \cdot \mathrm{lanes} + l$), for every number of
    /// lanes, degrees with and without whole blocks, and entries shorter than $n$.
    #[test]
    fn the_lanes_are_laid_out_side_by_side() {
        let mut rng = SplitMix(209);
        for n in [1usize, 4, 8, 16, 24, 64] {
            for lanes in 1..=LANES {
                for short in [false, true] {
                    let entries: Vec<Vec<i64>> = (0..lanes)
                        .map(|l| {
                            let len = if short && l % 3 == 1 { n / 2 } else { n };
                            (0..len).map(|_| rng.next() as i64 >> 11).collect()
                        })
                        .collect();
                    let mut want = vec![-1.0f64; n * lanes];
                    for (j, slot) in want.iter_mut().enumerate() {
                        let x = entries[j % lanes].get(j / lanes).copied().unwrap_or(0);
                        *slot = x as f64 * 0.5;
                    }
                    let mut out = vec![7.0f64; n * lanes];
                    to_lanes(&mut out, n, lanes, |l| &entries[l], 0.0, |x| x as f64 * 0.5);
                    assert_eq!(out, want, "to_lanes, n {n}, {lanes} lanes, short {short}");
                    // Back to the lanes, apart by a stride, from an offset.
                    let (first, stride) = (3, n + 5);
                    let mut back = vec![-2.0f64; first + lanes * stride];
                    let mut outs: Vec<&mut [f64]> =
                        back[first..].chunks_mut(stride).take(lanes).collect();
                    from_lanes(&out, n, &mut outs);
                    for (i, x) in back.iter().enumerate() {
                        let lane = i.checked_sub(first).map(|k| (k / stride, k % stride));
                        let expected = match lane {
                            Some((l, j)) if j < n => want[j * lanes + l],
                            _ => -2.0,
                        };
                        assert_eq!(*x, expected, "from_lanes, n {n}, {lanes} lanes, at {i}");
                    }
                }
            }
        }
    }

    /// The number of primes is the least one that satisfies the bound, checked against the bound
    /// recomputed with num-bigint, for moduli and degrees at both ends of the range.
    #[test]
    fn the_prime_count_is_the_least_that_satisfies_the_bound() {
        use num_bigint::BigUint;
        for q in [
            2u64,
            3,
            13,
            4294967197,
            4503599627370101,
            2305843009213693693,
            9223372036854775549,
            (1 << 63) - 1,
        ] {
            for log_n in 1..=12 {
                let n = 1usize << log_n;
                let plan = Plan::new(q, n).unwrap();
                let bound = BigUint::from(q - 1).pow(2) * BigUint::from(n) * BigUint::from(NADDS);
                let product = |k: usize| -> BigUint {
                    FMA_PRIMES[..k]
                        .iter()
                        .map(|(p, _)| BigUint::from(*p))
                        .product()
                };
                let k = plan.primes().len();
                assert!(product(k) > bound, "q {q} n {n}");
                assert!(
                    k == 1 || product(k - 1) <= bound,
                    "q {q} n {n}: not the least"
                );
                assert!(k <= 3);
            }
        }
        // Three primes are needed at the top of the range.
        assert_eq!(
            Plan::new(9223372036854775549, 4096).unwrap().primes().len(),
            3
        );
    }

    /// The centered lift: the residue modulo $p_j$ of the centered representative.
    #[test]
    fn the_lift_is_the_residue_of_the_centered_representative() {
        let mut rng = SplitMix(4);
        for q in [
            3u64,
            13,
            4294967197,
            2305843009213693693,
            9223372036854775549,
            (1 << 63) - 1,
        ] {
            let plan = Plan::new(q, 4).unwrap();
            let mut values = vec![0, 1, q / 2, q / 2 + 1, q - 1, q, u64::MAX];
            values.extend((0..57).map(|_| rng.next()));
            for chunk in values.chunks(4) {
                if chunk.len() < 4 {
                    continue;
                }
                let lifted = &plan.forward_batch(&[chunk], plan.plans.len())[0];
                for (j, plan_j) in plan.plans.iter().enumerate() {
                    let mut back = lifted[j].clone();
                    plan_j.inverse(&mut back);
                    let p = plan_j.modulus();
                    for (x, r) in chunk.iter().zip(plan_j.residues(&back)) {
                        let v = i128::from(x % q);
                        let centered = if v > i128::from(q / 2) {
                            v - i128::from(q)
                        } else {
                            v
                        };
                        assert_eq!(i128::from(r), centered.rem_euclid(i128::from(p)));
                    }
                }
            }
        }
    }

    /// The batches of a sum do not show in its result: inner products and matrix products of
    /// every length around the sizes of a batch and of a lazy sum, against single products.
    #[test]
    fn sums_equal_their_products_at_every_batch_boundary() {
        let mut rng = SplitMix(6);
        for q in [13u64, 4294967197, 2305843009213693693, 9223372036854775549] {
            for n in [4usize, 64] {
                let plan = Plan::new(q, n).unwrap();
                let polys: Vec<Vec<u64>> = (0..50)
                    .map(|_| (0..n).map(|_| rng.next() % q).collect())
                    .collect();
                for len in (1..=2 * LANES + 1).chain([LAZY_SUMS, LAZY_SUMS + 1, 25]) {
                    let (a, b) = (&polys[..len], &polys[25..25 + len]);
                    let mut want = vec![0; n];
                    for (x, y) in a.iter().zip(b) {
                        want = plan.sum(want, &plan.mul(x, y).unwrap());
                    }
                    assert_eq!(plan.inner(a, b).unwrap(), want, "q {q} n {n} len {len}");
                    let m = [a.to_vec(), b.to_vec()];
                    let rows = plan.mat_vec(&m, b).unwrap();
                    assert_eq!(rows[0], want, "q {q} n {n} len {len}");
                    let prepared = plan.prepare(&m).unwrap();
                    assert_eq!(plan.mat_vec_prepared(&prepared, b).unwrap(), rows);
                }
            }
        }
    }

    /// [`Plan::mat_vec_prepared_pieces`] against [`Plan::mat_vec_prepared`]: full-range and
    /// short vectors (at the largest norm of each smaller prime count, with worst-case entries,
    /// where the span is about twice [`NADDS`], so that the rows of degree 4, of five times
    /// [`NADDS`] and 5 entries, bring their sums back twice before the end), pieces of 1, 7,
    /// [`LANES`] + 1 and [`NADDS`] entries and an irregular cover; and the refusals (a gap, an
    /// empty or a too long piece, an incomplete cover, a coefficient above the norm).
    #[test]
    fn pieces_give_the_prepared_products() {
        let mut rng = SplitMix(9);
        let centered = |q: u64, x: u64| -> i64 {
            let v = x % q;
            if v > q / 2 {
                v as i64 - q as i64
            } else {
                v as i64
            }
        };
        let run = |plan: &Plan, prepared: &Prepared, v: &[Vec<u64>], cover: &[Range<usize>]| {
            let q = plan.q;
            plan.mat_vec_prepared_pieces(prepared, cover.iter().cloned(), |piece, out| {
                for (k, entry) in v[piece].iter().enumerate() {
                    for (o, x) in out[k * plan.n..(k + 1) * plan.n].iter_mut().zip(entry) {
                        *o = centered(q, *x);
                    }
                }
                Ok(())
            })
        };
        let covers = |len: usize| -> Vec<Vec<Range<usize>>> {
            let even = |size: usize| -> Vec<Range<usize>> {
                (0..len)
                    .step_by(size)
                    .map(|s| s..(s + size).min(len))
                    .collect()
            };
            let mut irregular: Vec<Range<usize>> = core::iter::once(0..3.min(len)).collect();
            let mut at = 3.min(len);
            for size in [NADDS, 1, 50, NADDS - 1] {
                if at < len {
                    irregular.push(at..(at + size).min(len));
                    at = (at + size).min(len);
                }
            }
            while at < len {
                irregular.push(at..(at + NADDS).min(len));
                at = (at + NADDS).min(len);
            }
            vec![even(1), even(7), even(LANES + 1), even(NADDS), irregular]
        };
        for q in [
            13u64,
            4294967197,
            34801213478789,
            384156492036173,
            9223372036854775549,
        ] {
            for (n, len) in [(4usize, 5 * NADDS + 5), (64, NADDS + 3), (256, 40)] {
                let plan = Plan::new(q, n).unwrap();
                let random = |rng: &mut SplitMix, rows: usize| -> Vec<Vec<Vec<u64>>> {
                    (0..rows)
                        .map(|_| {
                            (0..len)
                                .map(|_| (0..n).map(|_| rng.next() % q).collect())
                                .collect()
                        })
                        .collect()
                };
                let m = random(&mut rng, 3);
                let v = random(&mut rng, 1).pop().unwrap();
                let prepared = plan.prepare(&m).unwrap();
                let want = plan.mat_vec_prepared(&prepared, &v).unwrap();
                for cover in covers(len) {
                    assert_eq!(
                        run(&plan, &prepared, &v, &cover).unwrap(),
                        want,
                        "q {q} n {n}"
                    );
                }
                // Short vectors at the largest norm of each smaller prime count.
                for primes in 1..plan.plans.len() {
                    if plan.primes_for(1) > primes {
                        continue;
                    }
                    let (mut low, mut high) = (0, plan.half_q);
                    while high - low > 1 {
                        let middle = low + (high - low) / 2;
                        if plan.primes_for(middle) <= primes {
                            low = middle;
                        } else {
                            high = middle;
                        }
                    }
                    let norm = low.max(1);
                    let short = plan.prepare_short(&m, norm).unwrap();
                    let v: Vec<Vec<u64>> = (0..len).map(|_| extreme(q, n, norm)).collect();
                    let want = plan.mat_vec_prepared(&short, &v).unwrap();
                    for cover in covers(len) {
                        assert_eq!(
                            run(&plan, &short, &v, &cover).unwrap(),
                            want,
                            "q {q} norm {norm}"
                        );
                    }
                    let mut above = v.clone();
                    above[len - 1][1] = norm + 1;
                    assert!(matches!(
                        run(&plan, &short, &above, &covers(len)[3]),
                        Err(Error::Overflow)
                    ));
                }
                // Covers that are not covers.
                let bad = |cover: Vec<Range<usize>>| run(&plan, &prepared, &v, &cover).is_err();
                assert!(bad(vec![0..1, 2..len]), "a gap");
                assert!(bad(vec![0..0, 0..len.min(NADDS)]), "an empty piece");
                assert!(
                    bad(core::iter::once(0..len - 1).collect()),
                    "an incomplete cover"
                );
                if len > NADDS {
                    assert!(
                        bad(vec![0..NADDS + 1, NADDS + 1..len]),
                        "a piece above NADDS"
                    );
                }
            }
        }
    }

    /// [`Plan::mat_vec_prepared_pieces_many`] against [`Plan::mat_vec_prepared`] for each vector:
    /// three vectors in one call, full-range and short (at the largest norm of each smaller prime
    /// count, worst-case entries in the first vector, rows of three times [`NADDS`] and 7 entries
    /// at degree 4 so that the sums come back before the end), for a modulus below the primes and
    /// two above them, where the coefficients of a short vector convert without a reduction while
    /// [`Plan::mat_vec_prepared`] reduces them; pieces of 1, [`LANES`] + 1 and [`NADDS`] entries.
    /// And [`Plan::mat_vec_prepared_pieces_many_with`] with one scratch for every case, of other
    /// degrees, primes and numbers of vectors than the call before it.
    #[test]
    fn many_vectors_give_the_prepared_products() {
        let mut rng = SplitMix(11);
        let mut scratch = Scratch::default();
        let centered = |q: u64, x: u64| -> i64 {
            let v = x % q;
            if v > q / 2 {
                v as i64 - q as i64
            } else {
                v as i64
            }
        };
        let largest_norm = |plan: &Plan, primes: usize| -> u64 {
            let (mut low, mut high) = (0, plan.half_q);
            while high - low > 1 {
                let middle = low + (high - low) / 2;
                if plan.primes_for(middle) <= primes {
                    low = middle;
                } else {
                    high = middle;
                }
            }
            low.max(1)
        };
        for q in [384156492036173u64, 18211211930825437, 9223372036854775549] {
            for (n, len) in [(4usize, 3 * NADDS + 7), (64, NADDS + 3), (256, 40)] {
                let plan = Plan::new(q, n).unwrap();
                let m: Vec<Vec<Vec<u64>>> = (0..3)
                    .map(|_| {
                        (0..len)
                            .map(|_| (0..n).map(|_| rng.next() % q).collect())
                            .collect()
                    })
                    .collect();
                let mut cases = vec![(plan.prepare(&m).unwrap(), None)];
                for primes in 1..plan.plans.len() {
                    if plan.primes_for(1) <= primes {
                        let norm = largest_norm(&plan, primes);
                        cases.push((plan.prepare_short(&m, norm).unwrap(), Some(norm)));
                    }
                }
                for (prepared, norm) in &cases {
                    let vectors: Vec<Vec<Vec<u64>>> = (0..3)
                        .map(|v| {
                            (0..len)
                                .map(|_| match norm {
                                    None => (0..n).map(|_| rng.next() % q).collect(),
                                    Some(norm) if v == 0 => extreme(q, n, *norm),
                                    Some(norm) => (0..n)
                                        .map(|_| (rng.next() % (2 * norm + 1) + q - norm) % q)
                                        .collect(),
                                })
                                .collect()
                        })
                        .collect();
                    let want: Vec<_> = vectors
                        .iter()
                        .map(|v| plan.mat_vec_prepared(prepared, v).unwrap())
                        .collect();
                    for size in [1, LANES + 1, NADDS] {
                        let cover = (0..len).step_by(size).map(|s| s..(s + size).min(len));
                        let got = plan
                            .mat_vec_prepared_pieces_many(
                                prepared,
                                vectors.len(),
                                cover,
                                |v, piece, out| {
                                    for (k, entry) in vectors[v][piece].iter().enumerate() {
                                        for (o, x) in out[k * n..(k + 1) * n].iter_mut().zip(entry)
                                        {
                                            *o = centered(q, *x);
                                        }
                                    }
                                    Ok(())
                                },
                            )
                            .unwrap();
                        assert_eq!(got, want, "q {q} n {n} norm {norm:?} pieces of {size}");
                        for count in [vectors.len(), 2, 1] {
                            let cover = (0..len).step_by(size).map(|s| s..(s + size).min(len));
                            let got = plan
                                .mat_vec_prepared_pieces_many_with(
                                    &mut scratch,
                                    prepared,
                                    count,
                                    cover,
                                    |v, piece, out| {
                                        for (k, entry) in vectors[v][piece].iter().enumerate() {
                                            for (o, x) in
                                                out[k * n..(k + 1) * n].iter_mut().zip(entry)
                                            {
                                                *o = centered(q, *x);
                                            }
                                        }
                                        Ok(())
                                    },
                                )
                                .unwrap();
                            assert_eq!(got, want[..count], "with the scratch, {count} vectors");
                        }
                    }
                }
            }
        }
    }

    /// The products of a split matrix are the exact products of the short products, for vectors
    /// in `i8`, `i16`, `i32` and `i64`, for every choice of vector instructions: on random entries,
    /// and at the largest sums of one prime, entries whose parts meet their bounds times vectors
    /// of $\pm$`norm` at the norms whose sums span one and two batches, so that several sums are
    /// brought back per row.
    #[test]
    fn split_products_equal_the_short_products() {
        let mut rng = SplitMix(23);
        let mut scratch = Scratch::default();
        for q in [4294967197u64, 65537, 384156492036173, 9223372036854775549] {
            for n in [16usize, 64, 512] {
                let plan = Plan::new(q, n).unwrap();
                let (shift, bound) = plan.split_shift();
                let p = plan.plans[0].modulus();
                // The centered entry whose parts are -2^(s-1) and the high bound.
                let high = (plan.half_q + (1 << (shift - 1))) >> shift;
                let top = (high << shift) - (1 << (shift - 1));
                assert!(top <= plan.half_q);
                let largest = |span: usize| ((p - 1) / 2) / (span as u64 * n as u64 * bound);
                let mut norms = vec![1, largest(SPLIT_LANES), largest(2 * SPLIT_LANES)];
                norms.retain(|norm| *norm >= 1);
                for (rows, cols) in [
                    (1usize, 1usize),
                    (2, LANES - 1),
                    (3, LANES + 3),
                    (2, 3 * LANES),
                ] {
                    let mut m: Vec<Vec<Vec<u64>>> = (0..rows)
                        .map(|_| {
                            (0..cols)
                                .map(|_| (0..n).map(|_| rng.next() % q).collect())
                                .collect()
                        })
                        .collect();
                    m[0] = vec![vec![top; n]; cols];
                    for norm in norms.iter().copied() {
                        let split = plan.prepare_split(&m, norm).unwrap();
                        assert!(
                            split.span >= SPLIT_LANES && split.span.is_multiple_of(SPLIT_LANES)
                        );
                        let extreme: Vec<i64> = (0..cols * n)
                            .map(|i| {
                                if i % n == 0 {
                                    norm as i64
                                } else {
                                    -(norm as i64)
                                }
                            })
                            .collect();
                        let random: Vec<i64> = (0..cols * n)
                            .map(|_| (rng.next() % (2 * norm + 1)) as i64 - norm as i64)
                            .collect();
                        for v in [extreme, random] {
                            let polys: Vec<Vec<u64>> = v
                                .chunks(n)
                                .map(|c| c.iter().map(|x| x.rem_euclid(q as i64) as u64).collect())
                                .collect();
                            let want = plan.mat_vec_short(&m, &polys, norm).unwrap();
                            for kernels in kafes_simd::vectorize_choices() {
                                let got = plan
                                    .mat_vec_split_kernels(kernels, &mut scratch, &split, &v)
                                    .unwrap();
                                assert_eq!(got, want, "q {q} n {n} {rows}x{cols} norm {norm}");
                            }
                            if norm <= i8::MAX as u64 {
                                let narrow: Vec<i8> = v.iter().map(|x| *x as i8).collect();
                                let got = plan.mat_vec_split_with(&mut scratch, &split, &narrow);
                                assert_eq!(got.unwrap(), want, "in i8");
                            }
                            if norm <= i16::MAX as u64 {
                                let narrow: Vec<i16> = v.iter().map(|x| *x as i16).collect();
                                let got = plan.mat_vec_split_with(&mut scratch, &split, &narrow);
                                assert_eq!(got.unwrap(), want, "in i16");
                            }
                            if norm <= i32::MAX as u64 {
                                let narrow: Vec<i32> = v.iter().map(|x| *x as i32).collect();
                                let got = plan.mat_vec_split_with(&mut scratch, &split, &narrow);
                                assert_eq!(got.unwrap(), want, "in i32");
                            }
                        }
                    }
                }
            }
        }
    }

    /// A split matrix refuses norms too large for one prime, rows of different lengths, vectors
    /// of another length and coefficients above its norm.
    #[test]
    fn split_products_refuse_what_one_prime_cannot_hold() {
        let plan = Plan::new(4294967197, 64).unwrap();
        let m = vec![vec![vec![1u64; 64]; 3]; 2];
        assert!(matches!(
            plan.prepare_split(&m, 1 << 30),
            Err(Error::Parameter(_))
        ));
        let ragged = vec![vec![vec![1u64; 64]; 3], vec![vec![1u64; 64]; 2]];
        assert!(matches!(
            plan.prepare_split(&ragged, 4),
            Err(Error::Length { .. })
        ));
        let split = plan.prepare_split(&m, 4).unwrap();
        let mut scratch = Scratch::default();
        assert!(matches!(
            plan.mat_vec_split_with(&mut scratch, &split, &[0i64; 2 * 64]),
            Err(Error::Length { .. })
        ));
        let mut v = vec![4i64; 3 * 64];
        assert!(plan.mat_vec_split_with(&mut scratch, &split, &v).is_ok());
        v[100] = -5;
        assert!(matches!(
            plan.mat_vec_split_with(&mut scratch, &split, &v),
            Err(Error::Overflow)
        ));
    }

    /// The coefficients $\pm$`norm` whose product with a constant polynomial of coefficients
    /// $t$ reaches $n t$`norm` at coefficient 0: a sum of [`NADDS`] of them meets the bound of the
    /// module documentation.
    fn extreme(q: u64, n: usize, norm: u64) -> Vec<u64> {
        let mut out = vec![q - norm; n];
        out[0] = norm;
        out
    }

    /// The short products at the largest norm that takes each number of primes, on worst-case
    /// and random operands, against the products with every prime; and the bound is checked.
    #[test]
    fn short_products_equal_the_full_products_at_the_prime_count_boundary() {
        let mut rng = SplitMix(7);
        for q in [65537u64, 4294967197, 34801213478789, 384156492036173] {
            for n in [16usize, 1024] {
                let plan = Plan::new(q, n).unwrap();
                for primes in 1..plan.plans.len() {
                    // The bisection of the rule: the largest norm below half_q that takes
                    // `primes` primes, if any.
                    let (mut low, mut high) = (0, plan.half_q);
                    if plan.primes_for(1) > primes {
                        continue;
                    }
                    while high - low > 1 {
                        let middle = low + (high - low) / 2;
                        if plan.primes_for(middle) <= primes {
                            low = middle;
                        } else {
                            high = middle;
                        }
                    }
                    let norm = low.max(1);
                    assert_eq!(plan.primes_for(norm), primes, "q {q} n {n}");
                    let top = (q - 1) / 2;
                    let row: Vec<Vec<u64>> = (0..NADDS).map(|_| vec![top; n]).collect();
                    let random: Vec<Vec<u64>> = (0..NADDS)
                        .map(|_| (0..n).map(|_| rng.next() % q).collect())
                        .collect();
                    let v: Vec<Vec<u64>> = (0..NADDS).map(|_| extreme(q, n, norm)).collect();
                    let m = [row, random];
                    let want = plan.mat_vec(&m, &v).unwrap();
                    assert_eq!(plan.mat_vec_short(&m, &v, norm).unwrap(), want);
                    let prepared = plan.prepare_short(&m, norm).unwrap();
                    assert_eq!(prepared.primes, primes);
                    assert_eq!(plan.mat_vec_prepared(&prepared, &v).unwrap(), want);
                    // One coefficient above the bound, reduced or not; an unreduced coefficient
                    // stands for its residue, so one within the bound is accepted.
                    let mut above = v.clone();
                    above[3][2] = norm + 1;
                    assert!(matches!(
                        plan.mat_vec_short(&m, &above, norm),
                        Err(Error::Overflow)
                    ));
                    assert!(matches!(
                        plan.mat_vec_prepared(&prepared, &above),
                        Err(Error::Overflow)
                    ));
                    above[3][2] = q + norm + 1;
                    assert!(matches!(
                        plan.mat_vec_short(&m, &above, norm),
                        Err(Error::Overflow)
                    ));
                    let mut unreduced = v.clone();
                    unreduced[3][2] += q;
                    assert_eq!(plan.mat_vec_short(&m, &unreduced, norm).unwrap(), want);
                }
            }
        }
    }

    #[test]
    fn invalid_plans_and_shapes_are_rejected() {
        assert!(Plan::new(1, 16).is_err());
        assert!(Plan::new(1 << 63, 16).is_err());
        assert!(Plan::new(13, 1).is_err());
        assert!(Plan::new(13, 24).is_err());
        assert!(Plan::new(13, 8192).is_err());
        let plan = Plan::new(13, 4).unwrap();
        assert!(plan.mul(&[0; 4], &[0; 3]).is_err());
        assert!(plan.inner(&[[0u64; 4]], &[[0u64; 4], [0; 4]]).is_err());
        assert!(
            plan.mat_vec(&[vec![vec![0u64; 4]]], &[vec![0u64; 4], vec![0; 4]])
                .is_err()
        );
        assert!(
            plan.mat_vec(&[vec![vec![0u64; 3]]], &[vec![0u64; 4]])
                .is_err()
        );
        assert_eq!(plan.inner::<&[u64], &[u64]>(&[], &[]).unwrap(), vec![0; 4]);
    }
}
