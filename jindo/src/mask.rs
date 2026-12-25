//! The masks of the attempts of $\Pi_{\mathrm{Agg}}$ (`crate::prove`): kafes-sampling's
//! `WideGaussian` on the streams of `ShakePrgLanes`, computed here with the same draws and the
//! same results, faster.
//!
//! **The streams.** Lane $\ell$ of a `ShakePrgLanes` is the stream of a `ShakePrg` of the same
//! seed, domain and index, and a squeeze gives each lane its next block of 168 bytes, 21 words of
//! eight bytes little-endian. `WideGaussian` reads its source by words only (`next_u64`), so the
//! words of a lane, block after block, are the words that a `ShakePrg` gives, in order
//! ([`LaneWords`]). The lanes are sampled one after the other, each from the words of its own
//! stream, and the squeezes give all lanes [`CHUNK`] blocks at a time, as many as the lane that
//! reads most needs: a lane's samples depend only on its own words, so the order of the work does
//! not change them.
//!
//! **The sampler** ([`MaskSampler`]) is `WideGaussian::sample` step by step, with its tries, its
//! draws and its errors: the magnitude $K = \#\lbrace j : V < T_j \rbrace$ of the three words $V =
//! (w_2, w_1, w_0)$, then $y$ and the sign from a word, then $\exp(-y(y + 2kK)/(512 k^2))$ by
//! `bernoulli_exp`. A sample that would read past the words squeezed so far stops, and runs again
//! from its first word once more are squeezed, so it reads the same words. Only $K$ is found
//! otherwise: the entries $T_j$ do not increase, so neither do their top words $t_j$, and with
//! $K_0 = \#\lbrace j : w_2 < t_j \rbrace$, every $j < K_0$ has $V < T_j$ and every $j \ge K_0$
//! with $t_j < w_2$ has $V > T_j$. So $K = K_0$ unless $t_{K_0} = w_2$, and then the comparison of
//! whole entries decides, as `WideGaussian` does. $K_0$ is a count of words over the first 32
//! entries, which compiles to vector comparisons, and a search of the others if all 32 count.

use crate::error::Result;
use crate::zp::{Fp, MAX_LIMBS, Zp};
use kafes_sampling::ShakePrgLanes;
use kafes_sampling::gauss::table;
use kafes_sampling::gauss_tables::Entry;
use kafes_sampling::uniform::MAX_TRIES;

/// The blocks that a squeeze gives every lane at a time.
const CHUNK: usize = 16;

/// The entries whose top words the magnitude counts before it searches.
const HEAD: usize = 32;

/// Why a sample stopped: its words ran out, or a draw needed [`MAX_TRIES`] tries.
enum Stop {
    Short,
    Failed(kafes_sampling::Error),
}

/// A sample or why it stopped.
type Drawn<T> = core::result::Result<T, Stop>;

/// The words of one lane from a position.
struct Cursor<'a> {
    words: &'a [u64],
    pos: usize,
}

impl Cursor<'_> {
    #[inline(always)]
    fn next(&mut self) -> Drawn<u64> {
        let word = *self.words.get(self.pos).ok_or(Stop::Short)?;
        self.pos += 1;
        Ok(word)
    }
}

/// The streams of a `ShakePrgLanes` as words, each lane's in order (module documentation).
pub(crate) struct LaneWords {
    prg: ShakePrgLanes,
    words: Vec<Vec<u64>>,
    blocks: Vec<[u8; ShakePrgLanes::BLOCK]>,
}

impl LaneWords {
    /// The words of the lanes of `prg`, none squeezed yet.
    pub(crate) fn new(prg: ShakePrgLanes) -> Self {
        let lanes = prg.lanes();
        Self {
            prg,
            words: vec![Vec::new(); lanes],
            blocks: vec![[0; ShakePrgLanes::BLOCK]; lanes],
        }
    }

    /// [`CHUNK`] more blocks of every lane.
    fn squeeze(&mut self) {
        for _ in 0..CHUNK {
            self.prg.squeeze(&mut self.blocks);
            for (words, block) in self.words.iter_mut().zip(&self.blocks) {
                let (chunks, _) = block.as_chunks::<8>();
                words.extend(chunks.iter().map(|c| u64::from_le_bytes(*c)));
            }
        }
    }
}

impl LaneWords {
    /// `count` draws of `draw` on the words of lane `lane`, one after the other, squeezing as the
    /// lane needs: a draw that runs out of words runs again from its first word once more are
    /// squeezed (module documentation).
    ///
    /// # Errors
    /// The first error of a draw.
    fn fill_lane<T>(
        &mut self,
        lane: usize,
        count: usize,
        mut draw: impl FnMut(&mut Cursor) -> Drawn<T>,
    ) -> Result<Vec<T>> {
        let mut out = Vec::with_capacity(count);
        let mut pos = 0;
        while out.len() < count {
            let mut cursor = Cursor {
                words: &self.words[lane],
                pos,
            };
            match draw(&mut cursor) {
                Ok(v) => {
                    out.push(v);
                    pos = cursor.pos;
                }
                Err(Stop::Short) => self.squeeze(),
                Err(Stop::Failed(e)) => return Err(e.into()),
            }
        }
        Ok(out)
    }

    /// `count` elements of `field` from each lane: `Zp::random` on the lane's words.
    ///
    /// # Errors
    /// As `Zp::random`.
    pub(crate) fn field_elements(&mut self, field: &Zp, count: usize) -> Result<Vec<Vec<Fp>>> {
        let n = field.limbs();
        (0..self.words.len())
            .map(|lane| {
                self.fill_lane(lane, count, |c| {
                    for _ in 0..MAX_TRIES {
                        let mut x = [0u64; MAX_LIMBS];
                        for limb in x[..n].iter_mut() {
                            *limb = c.next()?;
                        }
                        if let Some(v) = field.random_try(&mut x) {
                            return Ok(v);
                        }
                    }
                    Err(limit())
                })
            })
            .collect()
    }

    /// `count` integers from each lane, kafes-sampling's `uniform::boxed(lane, gamma, count)`:
    /// each [`uniform_below`] of $2\gamma + 1$ less $\gamma$.
    ///
    /// # Errors
    /// As `boxed`.
    pub(crate) fn boxed(&mut self, gamma: u64, count: usize) -> Result<Vec<Vec<i64>>> {
        if gamma > i64::MAX as u64 {
            return Err(
                kafes_sampling::Error::InvalidParameter("gamma must be at most 2^63 - 1").into(),
            );
        }
        let width = 2 * gamma + 1;
        (0..self.words.len())
            .map(|lane| {
                self.fill_lane(lane, count, |c| {
                    Ok((i128::from(uniform_below(c, width)?) - i128::from(gamma)) as i64)
                })
            })
            .collect()
    }
}

/// kafes-sampling's `uniform_below(n)` on a lane's words, for $n \ge 1$: 0 for $n = 1$, with no
/// word read, else masked words until below $n$.
#[inline(always)]
fn uniform_below(c: &mut Cursor, n: u64) -> Drawn<u64> {
    if n == 1 {
        return Ok(0);
    }
    let mask = u64::MAX >> (n - 1).leading_zeros();
    for _ in 0..MAX_TRIES {
        let w = c.next()? & mask;
        if w < n {
            return Ok(w);
        }
    }
    Err(limit())
}

/// `WideGaussian` of $\sigma = 16k$ on the words of a lane (module documentation): the same
/// samples and errors from the same words.
#[derive(Clone, Debug)]
pub(crate) struct MaskSampler {
    /// $k = \sigma/16$.
    k: u64,
    /// The bits of $y$: $\lceil \log_2 k \rceil$, as `WideGaussian` draws it.
    y_mask: u64,
    /// $512 k^2$.
    den: u128,
    /// The bits of the draws below $512 k^2$, as kafes-sampling's `below` masks them.
    den_mask: u128,
    /// Whether those draws take two words.
    den_wide: bool,
    /// The table of $\sigma_0 = 16$, its entries most significant word first.
    table: &'static [Entry],
    /// The top word of each entry.
    top: Vec<u64>,
}

impl MaskSampler {
    /// The sampler of $\sigma$, a positive multiple of 16 of at most $2^{58}$ (checked by the
    /// parameters, as `WideGaussian::new` checks it).
    pub(crate) fn new(sigma: u64) -> Result<Self> {
        let gauss = kafes_sampling::gauss::WideGaussian::new(sigma)?;
        let k = gauss.sigma() / kafes_sampling::gauss::WIDE_BASE;
        let table = table(4)?;
        // k <= 2^54, so the bits of y are at most 54.
        let bits = 64 - (k - 1).leading_zeros();
        let den = 512 * u128::from(k) * u128::from(k);
        let den_bits = u128::BITS - (den - 1).leading_zeros();
        Ok(Self {
            k,
            y_mask: (1u64 << bits) - 1,
            den,
            den_mask: u128::MAX >> (u128::BITS - den_bits),
            den_wide: den_bits > 64,
            table,
            top: table.iter().map(|t| t[0]).collect(),
        })
    }

    /// The samples of the lanes of `words`, `count` each, lane after lane, squeezing as the
    /// lanes need (module documentation).
    ///
    /// # Errors
    /// As `WideGaussian::sample`.
    pub(crate) fn fill(&self, words: &mut LaneWords, count: usize) -> Result<Vec<Vec<i64>>> {
        let lanes = words.words.len();
        let mut out = vec![vec![0i64; count]; lanes];
        for (lane, x) in out.iter_mut().enumerate() {
            let mut pos = 0;
            for v in x.iter_mut() {
                loop {
                    let mut cursor = Cursor {
                        words: &words.words[lane],
                        pos,
                    };
                    match self.sample(&mut cursor) {
                        Ok(s) => {
                            *v = s;
                            pos = cursor.pos;
                            break;
                        }
                        Err(Stop::Short) => words.squeeze(),
                        Err(Stop::Failed(e)) => return Err(e.into()),
                    }
                }
            }
        }
        Ok(out)
    }

    /// One sample from the cursor's words, as `WideGaussian::sample` takes it.
    #[inline(always)]
    fn sample(&self, c: &mut Cursor) -> Drawn<i64> {
        let k = u128::from(self.k);
        for _ in 0..MAX_TRIES {
            let (w0, w1, w2) = (c.next()?, c.next()?, c.next()?);
            let big = self.magnitude_of([w2, w1, w0]);
            let (y, sign) = 'draw: {
                for _ in 0..MAX_TRIES {
                    let word = c.next()?;
                    let y = (word >> 1) & self.y_mask;
                    if y < self.k {
                        break 'draw (y, word & 1);
                    }
                }
                return Err(limit());
            };
            let y128 = u128::from(y);
            let exponent = y128 * (y128 + 2 * k * u128::from(big));
            if !self.bernoulli_exp(c, exponent)? {
                continue;
            }
            let z = (big * self.k + y) as i64;
            if sign == 0 {
                return Ok(-z);
            }
            if z != 0 {
                return Ok(z);
            }
        }
        Err(limit())
    }

    /// $K = \#\lbrace j : V < T_j \rbrace$ for $V$ most significant word first: by the top words,
    /// or by whole entries if a top word ties (module documentation).
    #[inline(always)]
    fn magnitude_of(&self, v: Entry) -> u64 {
        let head = &self.top[..HEAD.min(self.top.len())];
        let mut k0: usize = head.iter().map(|t| usize::from(v[0] < *t)).sum();
        if k0 == head.len() {
            k0 += self.top[head.len()..].partition_point(|t| v[0] < *t);
        }
        if self.top.get(k0) == Some(&v[0]) {
            return self.table.partition_point(|t| v < *t) as u64;
        }
        k0 as u64
    }

    /// kafes-sampling's `bernoulli_exp(src, num, 512 k^2)`.
    #[inline(always)]
    fn bernoulli_exp(&self, c: &mut Cursor, num: u128) -> Drawn<bool> {
        let mut rest = num;
        while rest >= self.den {
            if !self.bernoulli_exp_unit(c, self.den)? {
                return Ok(false);
            }
            rest -= self.den;
        }
        self.bernoulli_exp_unit(c, rest)
    }

    /// kafes-sampling's `bernoulli_exp_unit(src, num, 512 k^2)`: its first draw, below $512 k^2$,
    /// with the mask computed once, then the others as kafes-sampling takes them.
    #[inline(always)]
    fn bernoulli_exp_unit(&self, c: &mut Cursor, num: u128) -> Drawn<bool> {
        if self.below_den(c)? >= num {
            return Ok(true);
        }
        let mut i: u128 = 2;
        loop {
            let bound = self.den.checked_mul(i).ok_or(Stop::Failed(
                kafes_sampling::Error::InvalidParameter("the denominator is too large"),
            ))?;
            if below(c, bound)? >= num {
                return Ok(i % 2 == 1);
            }
            i += 1;
        }
    }

    /// kafes-sampling's `below(src, 512 k^2)`.
    #[inline(always)]
    fn below_den(&self, c: &mut Cursor) -> Drawn<u128> {
        for _ in 0..MAX_TRIES {
            let low = u128::from(c.next()?);
            let v = if self.den_wide {
                low | (u128::from(c.next()?) << 64)
            } else {
                low
            };
            if v & self.den_mask < self.den {
                return Ok(v & self.den_mask);
            }
        }
        Err(limit())
    }
}

/// The stop of a draw that needs [`MAX_TRIES`] tries.
fn limit() -> Stop {
    Stop::Failed(kafes_sampling::Error::RejectionLimit(MAX_TRIES))
}

/// kafes-sampling's uniform value in $[0, n)$ for $n \ge 1$: masked words until below $n$.
#[inline(always)]
fn below(c: &mut Cursor, n: u128) -> Drawn<u128> {
    if n == 1 {
        return Ok(0);
    }
    let bits = u128::BITS - (n - 1).leading_zeros();
    let mask = u128::MAX >> (u128::BITS - bits);
    for _ in 0..MAX_TRIES {
        let low = u128::from(c.next()?);
        let v = if bits > 64 {
            low | (u128::from(c.next()?) << 64)
        } else {
            low
        };
        if v & mask < n {
            return Ok(v & mask);
        }
    }
    Err(limit())
}

#[cfg(test)]
mod tests {
    //! The sampler against kafes-sampling's `WideGaussian` on `ShakePrg` streams of the same seed,
    //! domain and indices, for widths whose draws of `bernoulli_exp` take one word and two, and
    //! the magnitude against the search over whole entries when a top word ties.
    use super::*;
    use kafes_sampling::ShakePrg;
    use kafes_sampling::gauss::WideGaussian;

    #[test]
    fn samples_are_those_of_wide_gaussian() {
        let seed = [7u8; 32];
        let domain = b"kafes-jindo/test/mask";
        for sigma in [
            16u64,
            48,
            1 << 20,
            (1 << 31) + 16,
            1 << 40,
            1 << 57,
            1 << 58,
        ] {
            let gauss = WideGaussian::new(sigma).unwrap();
            let sampler = MaskSampler::new(sigma).unwrap();
            for lanes in [1u64, 3, 8] {
                let indices: Vec<u64> = (5..5 + lanes).collect();
                let mut words = LaneWords::new(ShakePrgLanes::new(&seed, domain, &indices));
                let samples = sampler.fill(&mut words, 3000).unwrap();
                for (lane, (index, got)) in indices.iter().zip(&samples).enumerate() {
                    let mut prg = ShakePrg::new(&seed, domain, *index);
                    for (t, x) in got.iter().enumerate() {
                        assert_eq!(
                            *x,
                            gauss.sample(&mut prg).unwrap(),
                            "sigma {sigma}, lane {lane}, sample {t}"
                        );
                    }
                }
            }
        }
    }

    /// The draws of the commitments' randomness on the lanes against `Zp::random` and
    /// `uniform::boxed` on `ShakePrg` streams, for fields of two to sixteen limbs and widths of a
    /// few bits to 63.
    #[test]
    fn randomness_is_that_of_shake_prg() {
        let seed = [9u8; 32];
        let domain = b"kafes-jindo/test/randomness";
        // The fields of the presets (two, four and eight limbs) and of 1024 bits (sixteen).
        for (b, k) in [
            (4294967216u64, 4u32),
            (60256, 8),
            (3611623616, 8),
            (4294967246, 16),
            (4294967122, 32),
        ] {
            let field = Zp::new(b, k).unwrap();
            for lanes in [1u64, 5, 8] {
                let indices: Vec<u64> = (3..3 + lanes).collect();
                let mut words = LaneWords::new(ShakePrgLanes::new(&seed, domain, &indices));
                let got = words.field_elements(&field, 700).unwrap();
                for (index, got) in indices.iter().zip(&got) {
                    let mut prg = ShakePrg::new(&seed, domain, *index);
                    for x in got {
                        assert_eq!(*x, field.random(&mut prg).unwrap(), "b {b}, k {k}");
                    }
                }
            }
        }
        for gamma in [
            0u64,
            1,
            3,
            4294967276,
            (1 << 40) + 7,
            (1 << 62) + 5,
            i64::MAX as u64,
        ] {
            let indices: Vec<u64> = (0..8).collect();
            let mut words = LaneWords::new(ShakePrgLanes::new(&seed, domain, &indices));
            let got = words.boxed(gamma, 3000).unwrap();
            for (index, got) in indices.iter().zip(&got) {
                let mut prg = ShakePrg::new(&seed, domain, *index);
                let expected = kafes_sampling::uniform::boxed(&mut prg, gamma, 3000).unwrap();
                assert_eq!(*got, expected, "gamma {gamma}");
            }
        }
        let mut words = LaneWords::new(ShakePrgLanes::new(&seed, domain, &[0]));
        assert!(words.boxed(1 << 63, 1).is_err());
    }

    #[test]
    fn a_tie_of_top_words_compares_whole_entries() {
        let sampler = MaskSampler::new(1 << 40).unwrap();
        // Tables end in entries whose top words are 0, and with V's top word 0 the search over
        // words ties and the entries decide.
        assert!(sampler.top.contains(&0));
        for (j, entry) in sampler.table.iter().enumerate() {
            let below = [entry[0], entry[1], entry[2].wrapping_sub(1)];
            let above = [entry[0], entry[1], entry[2].wrapping_add(1)];
            for v in [
                *entry,
                below,
                above,
                [entry[0], 0, 0],
                [entry[0], u64::MAX, u64::MAX],
                [entry[0].wrapping_add(1), 0, 0],
                [entry[0].wrapping_sub(1), u64::MAX, 0],
            ] {
                let expected = sampler.table.partition_point(|t| v < *t) as u64;
                assert_eq!(sampler.magnitude_of(v), expected, "entry {j}, {v:?}");
            }
        }
        for v in [[0, 0, 0], [u64::MAX; 3], [1, 0, 0]] {
            let expected = sampler.table.partition_point(|t| v < *t) as u64;
            assert_eq!(sampler.magnitude_of(v), expected, "{v:?}");
        }
    }
}
