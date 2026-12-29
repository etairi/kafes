//! The products of [`Plan::prepare_short_words`]: a matrix in the NTT form of the word primes
//! ([`WORD_PRIMES`]), its residues centered in 32-bit words, multiplied by vectors of small
//! coefficients in 64-bit integers.
//!
//! **Layout.** The entries of a row are taken in blocks of eight consecutive entries, the last
//! block padded with zero entries. The forward transforms of a block's eight entries side by side
//! ([`FmaPlan::forward_body`] with eight lanes) give, for each coefficient $j$ of the NTT form, the
//! residues of the eight entries at $j$: a block of eight words, lane $l$ for entry $8b + l$. A
//! row's blocks are kept in chunks of [`CHUNK`] blocks, the last one padded: for word prime $p$,
//! chunk $c$ and coefficient $j$, the chunk's blocks of row $r$ follow one another from $(((rW +
//! p)C + c)n + j) \cdot \mathrm{CHUNK}$, with $W$ primes, $C$ chunks in a row and degree $n$, so
//! that the products of one chunk read the row's words in order. A vector is transformed the same
//! way, block by block as its pieces arrive, into a buffer of the blocks not yet multiplied.
//!
//! **Sums.** For each prime, row, vector and coefficient, kafes-simd's
//! [`kafes_simd::block_products`] adds the products of the blocks' words lane by lane into eight
//! 64-bit sums, in register tiles of rows by vectors, [`CHUNK`] blocks at a time. The matrix's
//! residues are centered, at most $(p-1)/2$, and the vector's at most $0.51 p$ (the transforms'
//! bound), so a product is below $0.255 p^2 \lt 2^{56.03}$, and a sum takes at most [`FOLD`] of
//! them between two folds, at most $2^{62.84}$ with what a fold leaves, below $2^{63}$. A fold
//! ([`fold`]) replaces each sum by a congruent residue below $2^{28.17}$ in absolute value. When
//! the products since the sums were last brought back would exceed the span of the word primes
//! (the most products whose sum their CRT recovers, as for the primes of doubles, module
//! documentation of [`crate::rns`]), each sum's eight lanes are folded and added, transformed back
//! ([`FmaPlan::inverse_body`]), and brought back modulo $q$ by the CRT of the word primes, as in
//! [`Plan::mat_vec_prepared_pieces`]. Every step is exact, so the products are those of
//! [`Plan::mat_vec_prepared`].

use super::{GAP, Plan, Prepared, Scratch, at_least, to_lanes};
use crate::par::loops::*;
use crate::{
    arith::{add_mod, reduce},
    crt::SmallCrt,
    error::{Error, Result},
    fma::{FmaPlan, LANES, WORD_PRIMES},
};
use core::hint::select_unpredictable;
use core::ops::Range;
use kafes_simd::{BlockProducts, Vectorize};

/// The entries of a block, one per lane of the transforms.
pub(super) const BLOCK: usize = 8;

/// The blocks of a vector multiplied at a time.
pub(super) const CHUNK: usize = 16;

/// The most blocks whose products a sum takes between two folds (module documentation).
pub(super) const FOLD: usize = 112;

/// The blocks that the buffer of a vector's transforms holds: a chunk not yet multiplied, less a
/// block, and the blocks that one piece of at most [`super::NADDS`] entries completes.
const PENDING: usize = CHUNK + super::NADDS / BLOCK + 1;

/// The plans and CRTs of the word primes for one modulus and degree, made when a matrix first
/// takes them.
#[derive(Clone, Debug)]
pub(super) struct WordPlans {
    plans: Vec<FmaPlan>,
    /// The CRT of the first prime, of the first two primes, and so on.
    crts: Vec<SmallCrt>,
}

impl WordPlans {
    /// The plans of every word prime for degree `n`, and their CRTs to $\bmod q$.
    pub(super) fn new(q: u64, n: usize) -> Result<Self> {
        let plans = (0..WORD_PRIMES.len())
            .map(|index| FmaPlan::word(index, n))
            .collect::<Result<Vec<_>>>()?;
        let primes: Vec<u64> = WORD_PRIMES.iter().map(|(p, _)| *p).collect();
        let crts = (1..=primes.len())
            .map(|k| SmallCrt::new(q, &primes[..k]))
            .collect::<Result<_>>()?;
        Ok(Self { plans, crts })
    }
}

/// A matrix in the word form (module documentation).
#[derive(Clone, Debug)]
pub(super) struct Words {
    /// Block $b$ of coefficient $j$ of row $r$ for prime $p$ at $(((rW + p)C + c)n + j)
    /// \cdot \mathrm{CHUNK} + b'$, $b = c \cdot \mathrm{CHUNK} + b'$.
    blocks: Vec<[i32; BLOCK]>,
    rows: usize,
    /// The entries of a row, and its chunks.
    cols: usize,
    chunks: usize,
    /// The word primes, the first ones of [`WORD_PRIMES`].
    primes: usize,
}

impl Words {
    /// The entries of a row.
    pub(super) fn cols(&self) -> usize {
        self.cols
    }
}

/// Whether the word form multiplies faster than the doubles of [`Plan::prepare_short`] on a
/// processor with `kernels`, for `word` word primes and `doubles` primes of doubles: always with
/// the kernels of [`kafes_simd::block_products`] (AVX-512F, AVX2 or NEON), and with the portable
/// loop only where it takes no more primes than the doubles. On an EPYC Milan (AVX2), with two
/// word primes for one prime of doubles, kafes-greyhound's commitments at 128 bits took 0.78 to
/// 0.86 times the time of the doubles from degree $2^{16}$ on, and 1.20 times at $2^{12}$. Before
/// the lanes and the transforms' buffer came from one allocation ([`super::GAP`]), the word form's
/// commitments there took 0.84 to 1.11 times the time of kafes-greyhound 0.3.2 from one process to
/// another, where the doubles took 0.88 to 0.95.
fn words_pay(kernels: kafes_simd::Kernels, word: usize, doubles: usize) -> bool {
    kernels.blocks_avx512 || kernels.blocks_avx2 || kernels.blocks_neon || word <= doubles
}

/// The constants of [`fold`] for a word prime $p$: $p$, $2^{32} \bmod p$, $p^{-1} \bmod 2^{32}$
/// and $2^{64} \bmod p$ centered, each a 32-bit word, so that every product of [`fold`] is one of
/// two 32-bit words into 64 bits (a VPMULDQ in vector code).
#[derive(Clone, Copy, Debug)]
pub(super) struct Folding {
    p: i32,
    c: i32,
    p_inverse: i32,
    r2: i32,
}

impl Folding {
    fn new(p: u64) -> Self {
        let c = (1u64 << 32) % p;
        let r2 = ((1u128 << 64) % u128::from(p)) as u64;
        let r2 = if r2 > p / 2 {
            r2 as i64 - p as i64
        } else {
            r2 as i64
        };
        // p^-1 modulo 2^32 by Newton's iteration, each step doubling the correct low bits.
        let mut inverse: u32 = 1;
        for _ in 0..5 {
            inverse = inverse.wrapping_mul(2u32.wrapping_sub((p as u32).wrapping_mul(inverse)));
        }
        debug_assert_eq!((p as u32).wrapping_mul(inverse), 1);
        Self {
            p: p as i32,
            c: c as i32,
            p_inverse: inverse as i32,
            r2: r2 as i32,
        }
    }
}

/// $x \cdot 2^{-32} \bmod p$ for $|x| \lt 2^{61} + 2^{32}$, below $2^{29} + 1$ in absolute value,
/// by a signed Montgomery step: $m = x p^{-1} \bmod 2^{32}$ (signed), then $(x - mp)/2^{32}$, an
/// exact division.
#[inline(always)]
fn montgomery(x: i64, f: &Folding) -> i64 {
    let m = (x as i32).wrapping_mul(f.p_inverse);
    (x - i64::from(m) * i64::from(f.p)) >> 32
}

/// A residue congruent to $x$ modulo $p$, below $2^{28.17}$ in absolute value, for any $x$ of
/// absolute value below $2^{63}$ (module documentation): with $x = h 2^{32} + l$, $|h| \le
/// 2^{31}$ and $0 \le l \lt 2^{32}$, $x' = h (2^{32} \bmod p) + l$ is congruent and below
/// $2^{60} + 2^{32}$, a Montgomery step takes it to $x 2^{-32}$, below $2^{29} + 1$, and one by
/// $2^{64} \bmod p$, of absolute value at most $p/2 \lt 2^{28}$, to $x$, below $(2^{57.01} +
/// 2^{60})/2^{32} \lt 2^{28.17}$.
#[inline(always)]
pub(super) fn fold(x: i64, f: &Folding) -> i64 {
    // h fits 32 bits, and so does the first step's result, below 2^29 + 1.
    let (h, l) = ((x >> 32) as i32, x & 0xFFFF_FFFF);
    let reduced = montgomery(i64::from(h) * i64::from(f.c) + l, f);
    montgomery(i64::from(reduced as i32) * i64::from(f.r2), f)
}

/// [`fold`] of every lane of `sums`, as a computation of [`kafes_simd::vectorize`].
struct Fold<'a>(&'a mut [[i64; BLOCK]], Folding);

impl Vectorize for Fold<'_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        let f = self.1;
        for sum in self.0.iter_mut() {
            for x in sum.iter_mut() {
                *x = fold(*x, &f);
            }
        }
    }
}

/// The integer that a double holds, of absolute value below $2^{31}$: $x + 1.5 \cdot 2^{52}$ is
/// exact and holds $x$ in the low bits of its significand, so that its low 32 bits are $x$
/// modulo $2^{32}$. Without the checks of a saturating cast, so that it vectorizes.
#[inline(always)]
fn exact_i32(x: f64) -> i32 {
    const SHIFT: f64 = 6_755_399_441_055_744.0;
    (x + SHIFT).to_bits() as i32
}

/// The transforms of one block of a vector for the first `primes` word primes: the block's eight
/// entries of $n$ coefficients each in `entries`, entry by entry, integers of absolute value below
/// every prime (so below $2^{29}$), written as words into `out` from `at`, prime $p$ and
/// coefficient $j$ at `at + p * prime_step + j * coefficient_step`, as the transforms leave them,
/// at most $0.51 p$.
struct BlockForms<'a> {
    plans: &'a [FmaPlan],
    entries: &'a [i64],
    lanes: &'a mut [f64],
    buffer: &'a mut [f64],
    /// The words of one prime's transforms, as `buffer`.
    words: &'a mut [i32],
    out: &'a mut [[i32; BLOCK]],
    at: usize,
    prime_step: usize,
    coefficient_step: usize,
}

impl Vectorize for BlockForms<'_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        let n = self.entries.len() / BLOCK;
        // Coefficient j of entry l at j BLOCK + l, the layout of the transforms, by blocks of
        // eight values of every entry when n is a multiple of eight.
        // The values fit 32 bits, whose conversion to doubles every vector instruction set has:
        // converted in one pass, then laid out by blocks of eight values of every entry.
        for (x, c) in self.buffer.iter_mut().zip(self.entries) {
            *x = f64::from(*c as i32);
        }
        let values: &[f64] = self.buffer;
        to_lanes(
            self.lanes,
            n,
            BLOCK,
            |l| &values[l * n..(l + 1) * n],
            0.0,
            |x: f64| x,
        );
        for (p, plan) in self.plans.iter().enumerate() {
            self.buffer.copy_from_slice(self.lanes);
            plan.forward_body(self.buffer, BLOCK);
            for (word, x) in self.words.iter_mut().zip(self.buffer.iter()) {
                *word = exact_i32(*x);
            }
            for (j, values) in self.words.as_chunks::<BLOCK>().0.iter().enumerate() {
                self.out[self.at + p * self.prime_step + j * self.coefficient_step] = *values;
            }
        }
    }
}

/// The transforms of one block of a row of the matrix for the word primes of `plans`, centered:
/// the block's entries in `block`, at most eight of $n$ coefficients modulo $q$ (the others zero),
/// centered and laid out side by side once into `side`, then for each prime folded ([`fold`]) to
/// residues below $2^{28.17}$ in absolute value, so below the prime as the transforms take them,
/// transformed, centered to $[-(p-1)/2, (p-1)/2]$, and written as words into `out` from `at`,
/// prime $p$ and coefficient $j$ at `at + p * prime_step + j * CHUNK`.
struct MatrixForms<'a, A> {
    plan: &'a Plan,
    plans: &'a [FmaPlan],
    /// The constants of [`fold`] for each prime of `plans`.
    foldings: &'a [Folding],
    block: &'a [A],
    side: &'a mut [i64],
    buffer: &'a mut [f64],
    /// The words of one prime's transforms, as `buffer`.
    words: &'a mut [i32],
    out: &'a mut [[i32; BLOCK]],
    at: usize,
    prime_step: usize,
}

impl<A: AsRef<[u64]>> Vectorize for MatrixForms<'_, A> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        let n = self.plan.n;
        let (q, half_q) = (self.plan.q, self.plan.half_q);
        let block = self.block;
        // Coefficient j of entry l at j BLOCK + l, the layout of the transforms, centered, once
        // for all the primes. The coefficients are random, so the selection stays free of
        // branches.
        to_lanes(
            self.side,
            n,
            BLOCK,
            |l| block.get(l).map_or(&[][..], |x| x.as_ref()),
            0,
            |x| {
                let v = reduce(x, q);
                select_unpredictable(v > half_q, v as i64 - q as i64, v as i64)
            },
        );
        for (p, (plan, f)) in self.plans.iter().zip(self.foldings).enumerate() {
            // A fold's residue fits 32 bits, whose conversion to doubles every vector
            // instruction set has.
            for (x, e) in self.buffer.iter_mut().zip(self.side.iter()) {
                *x = f64::from(fold(*e, f) as i32);
            }
            plan.forward_body(self.buffer, BLOCK);
            let half = (plan.modulus() / 2) as f64;
            let prime = plan.modulus() as f64;
            for (word, x) in self.words.iter_mut().zip(self.buffer.iter()) {
                let y = if *x > half { *x - prime } else { *x };
                *word = exact_i32(if y < -half { y + prime } else { y });
            }
            for (j, values) in self.words.as_chunks::<BLOCK>().0.iter().enumerate() {
                self.out[self.at + p * self.prime_step + j * CHUNK] = *values;
            }
        }
    }
}

/// The sums of one row and one vector brought back into its product, as a computation of
/// [`kafes_simd::vectorize`]: for each prime the lanes of each sum folded and added, and the
/// inverse transform, then the CRT of the primes to $\bmod q$, added to `out`.
struct BringBack<'a> {
    plans: &'a [FmaPlan],
    crt: &'a SmallCrt,
    folding: &'a [Folding],
    /// The sums, those of prime $p$ from $p$ `prime_step` on.
    sums: &'a [[i64; BLOCK]],
    prime_step: usize,
    /// A buffer of $n$ entries, and one of $n$ for each prime.
    poly: &'a mut [f64],
    residues: &'a mut [u64],
    q: u64,
    out: &'a mut [u64],
}

impl Vectorize for BringBack<'_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        let n = self.poly.len();
        for (p, (plan, f)) in self.plans.iter().zip(self.folding).enumerate() {
            for (x, sum) in self.poly.iter_mut().zip(&self.sums[p * self.prime_step..]) {
                // Eight residues below 2^28.17: at most 4.5 p, within the 8 p that the inverse
                // transform takes.
                let mut total = 0;
                for lane in sum {
                    total += fold(*lane, f);
                }
                *x = total as f64;
            }
            plan.inverse_body(self.poly);
            for (o, x) in self.residues[p * n..].iter_mut().zip(&*self.poly) {
                *o = plan.residue(*x);
            }
        }
        for (j, o) in self.out.iter_mut().enumerate() {
            let x = self.crt.reconstruct_with(|p| self.residues[p * n + j]);
            *o = add_mod(*o, x, self.q);
        }
    }
}

impl Plan {
    /// The plans of the word primes for this modulus and degree.
    pub(super) fn word_plans(&self) -> Result<&WordPlans> {
        if let Some(plans) = self.words.get() {
            return Ok(plans);
        }
        let plans = WordPlans::new(self.q, self.n)?;
        Ok(self.words.get_or_init(|| plans))
    }

    /// The least number of word primes for sums of at most [`super::NADDS`] products by vectors of
    /// coefficients of absolute value at most `norm` (the rule of [`Plan::prepare_short`]), or
    /// `None` if the six do not suffice or the norm reaches the smallest word prime (the
    /// transforms of a vector take its coefficients as residues).
    fn word_primes_for(&self, norm: u64) -> Option<usize> {
        let moduli: Vec<u64> = WORD_PRIMES.iter().map(|(p, _)| *p).collect();
        let k = self.primes_needed(&moduli, norm);
        (k <= moduli.len() && norm < moduli[moduli.len() - 1]).then_some(k)
    }

    /// [`Plan::prepare_short`] in the word form (module documentation) where the word primes hold
    /// the sums of the vectors' norm and the form multiplies faster on this processor: always with
    /// the kernels of [`kafes_simd::block_products`] (AVX-512F, AVX2 or NEON), and with its
    /// portable loop for norms that take no more word primes than primes of doubles. Otherwise
    /// [`Plan::prepare_short`] itself. The products of the matrix are the same either way: the
    /// form decides only the speed. The word form suits a matrix that
    /// multiplies many vectors in pieces ([`Plan::mat_vec_prepared_pieces_many_with`]), whose
    /// products it multiplies and adds in 64-bit integers. It keeps each residue in 32 bits where
    /// the doubles keep 64, and takes at most twice their primes, so no more memory than the
    /// doubles but for the padding of each row to a multiple of 128 entries.
    /// [`Plan::mat_vec_prepared`] of a matrix in the word form is sequential.
    ///
    /// # Errors
    /// [`Error::Length`] if a polynomial does not have $n$ coefficients, and in the word form if
    /// the rows have different lengths.
    pub fn prepare_short_words<R, A>(&self, m: &[R], norm: u64) -> Result<Prepared>
    where
        R: AsRef<[A]> + Sync,
        A: AsRef<[u64]> + Sync,
    {
        let norm = norm.min(self.half_q);
        match self.word_primes_for(norm) {
            Some(primes) if words_pay(kafes_simd::kernels(), primes, self.primes_for(norm)) => {
                self.prepare_words(m, norm, primes)
            }
            _ => self.prepare_short(m, norm),
        }
    }

    /// The matrix in the word form of the first `primes` word primes, for vectors of norm at most
    /// `norm`, which they must hold ([`Plan::word_primes_for`]).
    fn prepare_words<R, A>(&self, m: &[R], norm: u64, primes: usize) -> Result<Prepared>
    where
        R: AsRef<[A]> + Sync,
        A: AsRef<[u64]> + Sync,
    {
        debug_assert!(self.word_primes_for(norm).is_some_and(|k| k <= primes));
        let cols = m.first().map_or(0, |row| row.as_ref().len());
        for row in m {
            if row.as_ref().len() != cols {
                return Err(Error::Length {
                    expected: cols,
                    actual: row.as_ref().len(),
                });
            }
            for x in row.as_ref() {
                self.check(x.as_ref())?;
            }
        }
        let plans = &self.word_plans()?.plans[..primes];
        let foldings: Vec<Folding> = plans.iter().map(|p| Folding::new(p.modulus())).collect();
        let n = self.n;
        let per_row = cols.div_ceil(BLOCK);
        let chunks = per_row.div_ceil(CHUNK);
        let row_len = primes * chunks * n * CHUNK;
        let mut blocks = vec![[0i32; BLOCK]; m.len() * row_len];
        blocks
            .par_chunks_mut(row_len.max(1))
            .zip(m.par_iter())
            .for_each(|(out, row)| {
                let row = row.as_ref();
                let mut side = vec![0i64; BLOCK * n];
                let mut buffer = vec![0f64; BLOCK * n];
                let mut words = vec![0i32; BLOCK * n];
                for b in 0..per_row {
                    kafes_simd::vectorize(MatrixForms {
                        plan: self,
                        plans,
                        foldings: &foldings,
                        block: &row[b * BLOCK..cols.min((b + 1) * BLOCK)],
                        side: &mut side,
                        buffer: &mut buffer,
                        words: &mut words,
                        out: &mut out[..],
                        at: (b / CHUNK) * n * CHUNK + b % CHUNK,
                        prime_step: chunks * n * CHUNK,
                    });
                }
            });
        let moduli: Vec<u64> = WORD_PRIMES[..primes].iter().map(|(p, _)| *p).collect();
        let span = self.span_of(&moduli, norm);
        Ok(Prepared {
            rows: Vec::new(),
            primes: 0,
            norm,
            span,
            words: Some(Words {
                blocks,
                rows: m.len(),
                cols,
                chunks,
                primes,
            }),
        })
    }

    /// The centered representative of a residue modulo $q$.
    #[inline(always)]
    pub(super) fn centered(&self, x: u64) -> i64 {
        let v = crate::arith::reduce(x, self.q);
        if v > self.half_q {
            v as i64 - self.q as i64
        } else {
            v as i64
        }
    }

    /// [`Plan::mat_vec_prepared_pieces_many_with`] of a matrix in the word form (module
    /// documentation).
    pub(super) fn words_pieces_many(
        &self,
        scratch: &mut Scratch,
        m: &Prepared,
        w: &Words,
        vectors: usize,
        pieces: impl IntoIterator<Item = Range<usize>>,
        mut fill: impl FnMut(usize, Range<usize>, &mut [i64]) -> Result<()>,
    ) -> Result<Vec<Vec<Vec<u64>>>> {
        let (n, primes, rows, len) = (self.n, w.primes, w.rows, w.cols);
        let word_plans = self.word_plans()?;
        let plans = &word_plans.plans[..primes];
        let crt = &word_plans.crts[primes - 1];
        let folding: Vec<Folding> = plans.iter().map(|p| Folding::new(p.modulus())).collect();
        let mut out = vec![vec![vec![0u64; n]; rows]; vectors];
        let Scratch {
            centered,
            lanes,
            words_staged,
            words_pending,
            words_sums,
            ..
        } = scratch;
        // Every value that a call reads, it writes first: the centered values by `fill`, the
        // staged entries (zeroed below), the transforms of the blocks before they are multiplied,
        // and the sums (zeroed below).
        let centered = at_least(centered, super::NADDS * n);
        // The lanes and the transforms' buffer in one allocation, [`GAP`] apart.
        let both = at_least(lanes, 2 * LANES * n + GAP);
        let (lanes, rest) = both.split_at_mut(LANES * n);
        let buffer = &mut rest[GAP..GAP + LANES * n];
        let mut words = vec![0i32; BLOCK * n];
        // The block that vector v has begun, its entries one after another, at v BLOCK n.
        let staged = at_least(words_staged, vectors * BLOCK * n);
        staged.fill(0);
        // Block c of the transforms not yet multiplied, vector v, prime p, coefficient j at
        // ((v W + p) n + j) PENDING + c.
        let pending = at_least(words_pending, vectors * primes * n * PENDING);
        // The sum of prime p, row r, vector v and coefficient j at ((p rows + r) vectors + v) n + j.
        let per_prime = rows * vectors * n;
        let sums = at_least(words_sums, primes * per_prime);
        sums.fill([0; BLOCK]);
        // The first block not yet multiplied, the blocks multiplied since the last fold, and the
        // entries multiplied since the sums were last brought back.
        let (mut first, mut since_fold, mut since_flush) = (0usize, 0usize, 0usize);
        let mut next = 0;
        for piece in pieces {
            let count = piece.len();
            if piece.start != next || piece.end > len || count == 0 || count > super::NADDS {
                return Err(Error::Length {
                    expected: next,
                    actual: piece.start,
                });
            }
            for v in 0..vectors {
                let values = &mut centered[..count * n];
                fill(v, piece.clone(), values)?;
                if values.iter().any(|c| c.unsigned_abs() > m.norm) {
                    return Err(Error::Overflow);
                }
                let own = &mut staged[v * BLOCK * n..(v + 1) * BLOCK * n];
                for (e, entry) in values.chunks_exact(n).enumerate() {
                    let index = piece.start + e;
                    let lane = index % BLOCK;
                    own[lane * n..(lane + 1) * n].copy_from_slice(entry);
                    if lane == BLOCK - 1 || index + 1 == len {
                        // The block is complete, or the vector's last: its lanes after the
                        // vector's end stay zero.
                        own[(lane + 1) * n..].fill(0);
                        kafes_simd::vectorize(BlockForms {
                            plans,
                            entries: own,
                            lanes: &mut lanes[..BLOCK * n],
                            buffer: &mut buffer[..BLOCK * n],
                            words: &mut words[..],
                            out: &mut pending[..],
                            at: v * primes * n * PENDING + index / BLOCK - first,
                            prime_step: n * PENDING,
                            coefficient_step: PENDING,
                        });
                        own.fill(0);
                    }
                }
            }
            next = piece.end;
            // The blocks complete in every vector: all of them at the end of the vectors.
            let done = if next == len {
                len.div_ceil(BLOCK)
            } else {
                next / BLOCK
            };
            while done - first >= CHUNK || (next == len && done > first) {
                let blocks = CHUNK.min(done - first);
                if since_flush + blocks * BLOCK > m.span {
                    // The sums come back as zeros, which need no fold.
                    self.words_flush(plans, crt, &folding, sums, rows, vectors, &mut out);
                    since_flush = 0;
                    since_fold = 0;
                }
                if since_fold + blocks > FOLD {
                    for (p, f) in folding.iter().enumerate() {
                        kafes_simd::vectorize(Fold(
                            &mut sums[p * per_prime..(p + 1) * per_prime],
                            *f,
                        ));
                    }
                    since_fold = 0;
                }
                // The products start at a chunk: `first` moves by whole chunks but at the end.
                debug_assert_eq!(first % CHUNK, 0);
                for p in 0..primes {
                    let products = BlockProducts {
                        a: &w.blocks[(p * w.chunks + first / CHUNK) * n * CHUNK..],
                        a_row: primes * w.chunks * n * CHUNK,
                        a_coefficient: CHUNK,
                        y: &pending[p * n * PENDING..],
                        y_vector: primes * n * PENDING,
                        y_coefficient: PENDING,
                        rows,
                        vectors,
                        coefficients: n,
                        blocks,
                    };
                    kafes_simd::block_products(
                        &products,
                        &mut sums[p * per_prime..(p + 1) * per_prime],
                    );
                }
                since_fold += blocks;
                since_flush += blocks * BLOCK;
                // The blocks after these to the front of the buffer.
                let rest = done - first - blocks;
                if rest > 0 {
                    for line in pending
                        .as_chunks_mut::<PENDING>()
                        .0
                        .iter_mut()
                        .take(vectors * primes * n)
                    {
                        line.copy_within(blocks..blocks + rest, 0);
                    }
                }
                first += blocks;
            }
        }
        if next != len {
            return Err(Error::Length {
                expected: len,
                actual: next,
            });
        }
        self.words_flush(plans, crt, &folding, sums, rows, vectors, &mut out);
        Ok(out)
    }

    /// Brings back the sums of [`Plan::words_pieces_many`] into the products ([`BringBack`]), and
    /// clears them.
    #[allow(clippy::too_many_arguments)] // the plans, CRT and constants, the sums and their shape
    fn words_flush(
        &self,
        plans: &[FmaPlan],
        crt: &SmallCrt,
        folding: &[Folding],
        sums: &mut [[i64; BLOCK]],
        rows: usize,
        vectors: usize,
        out: &mut [Vec<Vec<u64>>],
    ) {
        let n = self.n;
        let mut residues = vec![0u64; plans.len() * n];
        let mut poly = vec![0f64; n];
        for (v, out_v) in out.iter_mut().enumerate() {
            for (r, row) in out_v.iter_mut().enumerate().take(rows) {
                kafes_simd::vectorize(BringBack {
                    plans,
                    crt,
                    folding,
                    sums: &sums[(r * vectors + v) * n..],
                    prime_step: rows * vectors * n,
                    poly: &mut poly,
                    residues: &mut residues,
                    q: self.q,
                    out: row,
                });
            }
        }
        sums.fill([0; BLOCK]);
    }
}

#[cfg(test)]
mod tests {
    use super::super::NADDS;
    use super::*;
    use crate::arith::tests::SplitMix;
    use kafes_simd::Kernels;

    /// [`fold`] for every word prime, at 0, around the multiples of $p$, at the ends of `i64`,
    /// at the most that a sum reaches between folds, and on random values of every size: a
    /// congruent residue below $0.57 p$.
    #[test]
    fn a_fold_is_a_small_congruent_residue() {
        let mut rng = SplitMix(41);
        for (p, _) in WORD_PRIMES {
            let f = Folding::new(p);
            let pi = p as i64;
            let reach = 112 * (((p - 1) / 2) as i64) * ((0.51 * p as f64) as i64) + (1 << 29);
            let mut values = vec![0, 1, pi - 1, pi, pi + 1, i64::MAX, i64::MIN, i64::MIN + 1];
            values.extend([reach, 1 << 62, (1 << 62) + pi, i64::MAX / pi * pi]);
            for bits in 1..64 {
                values.push((rng.next() >> (64 - bits)) as i64);
            }
            let negated: Vec<i64> = values.iter().map(|x| x.wrapping_neg()).collect();
            values.extend(negated);
            for x in values {
                let r = fold(x, &f);
                assert_eq!(
                    (i128::from(x) - i128::from(r)).rem_euclid(i128::from(p)),
                    0,
                    "p {p} x {x}"
                );
                assert!(
                    (r.unsigned_abs() as f64) < 0.57 * p as f64,
                    "p {p} x {x}: {r}"
                );
            }
        }
    }

    /// [`exact_i32`] is the integer of the double at the ends of `i32` and on random values.
    #[test]
    fn the_shifted_double_holds_its_integer() {
        let mut rng = SplitMix(47);
        let mut values = vec![0i32, 1, -1, i32::MAX, i32::MIN, i32::MAX - 1, i32::MIN + 1];
        values.extend((0..10_000).map(|_| rng.next() as u32 as i32));
        for x in values {
            assert_eq!(exact_i32(f64::from(x)), x);
        }
    }

    /// The largest norm whose sums take at most `primes` word primes, below the smallest one.
    fn largest_norm(plan: &Plan, primes: usize) -> Option<u64> {
        let smallest = WORD_PRIMES[WORD_PRIMES.len() - 1].0 - 1;
        let fits = |norm: u64| plan.word_primes_for(norm).is_some_and(|k| k <= primes);
        if !fits(1) {
            return None;
        }
        let (mut low, mut high) = (1, plan.half_q.min(smallest));
        if fits(high) {
            return Some(high);
        }
        while high - low > 1 {
            let middle = low + (high - low) / 2;
            if fits(middle) {
                low = middle;
            } else {
                high = middle;
            }
        }
        Some(low)
    }

    /// The products of the word form against those of [`Plan::prepare_short`] with doubles, for
    /// moduli of 4 to 63 bits, degrees 4, 16 and 64, rows and vectors in every remainder of the
    /// kernels' tiles, norms at the limit of each number of word primes (where the span is about
    /// twice [`NADDS`]) with entries at the norm, rows long enough for several folds and flushes,
    /// and covers in pieces of 1, 7, 9 and [`NADDS`] entries and an irregular one, through
    /// [`Plan::mat_vec_prepared_pieces_many_with`] (one scratch for every case),
    /// [`Plan::mat_vec_prepared_pieces`] and [`Plan::mat_vec_prepared`]; and the refusal of a
    /// coefficient above the norm.
    #[test]
    fn word_products_equal_the_prepared_products() {
        let mut rng = SplitMix(43);
        let mut scratch = Scratch::default();
        for q in [13u64, 4294967197, 384156492036173, 9223372036854775549] {
            for (n, len) in [(4usize, 1000usize), (16, 9), (64, NADDS + 3)] {
                let plan = Plan::new(q, n).unwrap();
                let mut norms: Vec<u64> = (1..=3).filter_map(|k| largest_norm(&plan, k)).collect();
                norms.extend([1, 7]);
                norms.retain(|x| *x <= plan.half_q);
                norms.dedup();
                for (rows, vectors) in [(1usize, 1usize), (3, 5), (5, 9), (2, 4)] {
                    let m: Vec<Vec<Vec<u64>>> = (0..rows)
                        .map(|_| {
                            (0..len)
                                .map(|_| (0..n).map(|_| rng.next() % q).collect())
                                .collect()
                        })
                        .collect();
                    for &norm in &norms {
                        let primes = plan.word_primes_for(norm).unwrap();
                        let words = plan.prepare_words(&m, norm, primes).unwrap();
                        assert!(words.words.is_some(), "q {q} n {n} norm {norm}");
                        let doubles = plan.prepare_short(&m, norm).unwrap();
                        // Signed coefficients, the first vector at the norm in every place.
                        let signed: Vec<Vec<Vec<i64>>> = (0..vectors)
                            .map(|v| {
                                (0..len)
                                    .map(|_| {
                                        (0..n)
                                            .map(|_| {
                                                if v == 0 {
                                                    if rng.next() % 2 == 0 {
                                                        norm as i64
                                                    } else {
                                                        -(norm as i64)
                                                    }
                                                } else {
                                                    (rng.next() % (2 * norm + 1)) as i64
                                                        - norm as i64
                                                }
                                            })
                                            .collect()
                                    })
                                    .collect()
                            })
                            .collect();
                        let residues: Vec<Vec<Vec<u64>>> = signed
                            .iter()
                            .map(|v| {
                                v.iter()
                                    .map(|e| {
                                        e.iter().map(|x| x.rem_euclid(q as i64) as u64).collect()
                                    })
                                    .collect()
                            })
                            .collect();
                        let want: Vec<Vec<Vec<u64>>> = residues
                            .iter()
                            .map(|v| plan.mat_vec_prepared(&doubles, v).unwrap())
                            .collect();
                        let mut irregular: Vec<Range<usize>> =
                            core::iter::once(0..3.min(len)).collect();
                        let mut at = 3.min(len);
                        for size in [NADDS, 1, 50, NADDS - 1, 13] {
                            if at < len {
                                irregular.push(at..(at + size).min(len));
                                at = (at + size).min(len);
                            }
                        }
                        while at < len {
                            irregular.push(at..(at + NADDS).min(len));
                            at = (at + NADDS).min(len);
                        }
                        let even = |size: usize| -> Vec<Range<usize>> {
                            (0..len)
                                .step_by(size)
                                .map(|s| s..(s + size).min(len))
                                .collect()
                        };
                        for cover in [even(1), even(7), even(9), even(NADDS), irregular] {
                            let fill = |v: usize, piece: Range<usize>, out: &mut [i64]| {
                                for (entry, slot) in
                                    signed[v][piece].iter().zip(out.chunks_exact_mut(n))
                                {
                                    slot.copy_from_slice(entry);
                                }
                                Ok(())
                            };
                            let got = plan
                                .mat_vec_prepared_pieces_many_with(
                                    &mut scratch,
                                    &words,
                                    vectors,
                                    cover.iter().cloned(),
                                    fill,
                                )
                                .unwrap();
                            assert_eq!(
                                got, want,
                                "q {q} n {n} norm {norm} {rows} x {vectors} {cover:?}"
                            );
                            let one = plan
                                .mat_vec_prepared_pieces(
                                    &words,
                                    cover.iter().cloned(),
                                    |piece, out| fill(0, piece, out),
                                )
                                .unwrap();
                            assert_eq!(one, want[0], "one vector");
                        }
                        assert_eq!(
                            plan.mat_vec_prepared(&words, &residues[0]).unwrap(),
                            want[0]
                        );
                        // A coefficient above the norm.
                        let mut above = signed[0].clone();
                        above[len - 1][n - 1] = norm as i64 + 1;
                        let refused =
                            plan.mat_vec_prepared_pieces(&words, even(NADDS), |piece, out| {
                                for (entry, slot) in
                                    above[piece].iter().zip(out.chunks_exact_mut(n))
                                {
                                    slot.copy_from_slice(entry);
                                }
                                Ok(())
                            });
                        assert!(matches!(refused, Err(Error::Overflow)));
                    }
                }
            }
        }
        // Norms from the smallest word prime on take the doubles.
        let plan = Plan::new(9223372036854775549, 16).unwrap();
        let m = vec![vec![vec![1u64; 16]; 3]; 2];
        let smallest = WORD_PRIMES[WORD_PRIMES.len() - 1].0;
        assert_eq!(plan.word_primes_for(smallest), None);
        assert!(
            plan.prepare_short_words(&m, smallest)
                .unwrap()
                .words
                .is_none()
        );
        assert!(plan.word_primes_for(smallest - 1).is_some());
        // Rows of different lengths are refused.
        let ragged = vec![vec![vec![1u64; 16]; 3], vec![vec![1u64; 16]; 2]];
        let primes = plan.word_primes_for(1).unwrap();
        assert!(plan.prepare_words(&ragged, 1, primes).is_err());
    }

    /// The form that [`Plan::prepare_short_words`] chooses: the words where [`words_pay`] says so
    /// for this processor's kernels, else the doubles, for moduli of 32 to 63 bits and norms that
    /// take as many word primes as doubles and more; and the rule itself for every kernel.
    #[test]
    fn the_word_form_is_chosen_where_it_pays() {
        let mut avx2 = Kernels::PORTABLE;
        avx2.blocks_avx2 = true;
        let mut avx512 = avx2;
        avx512.blocks_avx512 = true;
        let mut neon = Kernels::PORTABLE;
        neon.blocks_neon = true;
        for (word, doubles) in [(1usize, 1usize), (2, 1), (2, 2), (3, 2), (6, 3)] {
            assert!(words_pay(avx512, word, doubles));
            assert!(words_pay(neon, word, doubles));
            assert!(words_pay(avx2, word, doubles));
            assert_eq!(words_pay(Kernels::PORTABLE, word, doubles), word <= doubles);
        }
        let m = vec![vec![vec![5u64; 64]; 9]; 2];
        let mut both = [false, false];
        for q in [
            4294967197u64,
            281474976710597,
            4611686018427387733,
            9223372036854775549,
        ] {
            let plan = Plan::new(q, 64).unwrap();
            for norm in [1u64, 1 << 7, 1 << 10, 1 << 20] {
                let Some(word) = plan.word_primes_for(norm) else {
                    continue;
                };
                let doubles = plan.primes_for(norm);
                both[usize::from(word > doubles)] = true;
                let chosen = plan.prepare_short_words(&m, norm).unwrap();
                assert_eq!(
                    chosen.words.is_some(),
                    words_pay(kafes_simd::kernels(), word, doubles),
                    "q {q} norm {norm}: {word} word primes, {doubles} of doubles"
                );
            }
        }
        assert_eq!(both, [true, true], "both cases occur");
    }
}
