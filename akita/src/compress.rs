//! Compression to short commitments (paper, Sections 2.7 and 4.5, App. G and L.1, Table 10):
//! the image of a commitment path, the sliced outer image $\mathbf u$ of a commitment or the
//! opening image $\mathbf v$ of a fold, is re-committed twice through binary digits, and only the
//! second image is sent.
//!
//! **Chains** ([`Chain`]). With $\delta = \lceil \log_2 q \rceil = 32$, stage $j \in \lbrace 1, 2
//! \rbrace$ decomposes the previous image $\tilde{\mathbf y}_{j-1}$ (with $\tilde{\mathbf y}_0$ the
//! source image of $s_0$ coefficients) into negative-binary digits $\hat{\boldsymbol\xi}_j$, packs
//! them into $m_j = \lceil \delta s_{j-1} / d_j \rceil$ ring elements of degree $d_j$, zeros
//! filling the last one, and commits to them by a rank-$n_j$ map $\mathbf K_j \in \mathcal
//! R_{q,d_j}^{n_j \times m_j}$, $\tilde{\mathbf y}_j = \mathbf K_j \hat{\boldsymbol\xi}_j$ of $s_j =
//! n_j d_j$ coefficients (Eq. (12)). The payload is $\tilde{\mathbf y}_2$. The shapes are those of
//! the paper's Table 10 for $q = 2^{32} - 99$: $d_1 = 64$, $d_2 = 32$, $n_1 = n_2 = 1$, and a
//! source image of at most 8 KiB ($s_0 \le 2048$, so $m_1 \le 1024$ and $m_2 = 64$). Every payload
//! is then 32 residues, 128 bytes. The maps are prefix views of the setup stream, as every other
//! matrix (Section 4.3): the outer chain $\mathbf F_1, \mathbf F_2$ and the opening chain
//! $\mathbf H_1, \mathbf H_2$ read the same views when their widths agree.
//!
//! **Digits** ([`Stage::digit`]). A residue $x$ has the digits $\xi_u \in \lbrace -1, 0 \rbrace$,
//! $u < \delta$, of the binary expansion of the canonical representative of $-x \bmod q$, negated,
//! so that $x \equiv \sum_u 2^u \xi_u \pmod q$ (Section 4.5). These are kafes-math's balanced
//! digits of base 2, whose digit set is $\lbrace -1, 0 \rbrace$ and whose representative of a
//! residue $x \ne 0$ is $x - q$, which the tests check. Digit $u$ of coefficient $v$ of an image of
//! $s$ coefficients is placed at $v + s u$ (App. L.1): first the least significant digits of all
//! coefficients, then the next ones.
//!
//! **Relation** (Eq. (47), Lemma 4.3). Both digit vectors join the successor witness of the fold
//! that checks the chain, and its relation proves $\mathbf M \hat{\mathbf x} = \mathbf G
//! \hat{\boldsymbol\xi}_1$ (the outer or opening rows, now with the recomposition of the first
//! digits as their target), $\mathbf K_1 \hat{\boldsymbol\xi}_1 = \mathbf G \hat{\boldsymbol\xi}_2$
//! and $\mathbf K_2 \hat{\boldsymbol\xi}_2 = \mathbf p$ for the public payload $\mathbf p$, with
//! quotients as every other ring row, and the fused sum-check restricts every digit of both
//! vectors, padding included, to $\lbrace -1, 0 \rbrace$ (Remark 6.2, `crate::fold`). Two openings
//! of one payload then give a collision of $\mathbf M$ at its certified bound or a collision of
//! some $\mathbf K_j$ of norm one.

use crate::Result;
use crate::commit;
use crate::ctx::Ctx;
use kafes_math::decompose::g_inv_rows;

/// $\delta = \lceil \log_2 q \rceil$: the negative-binary digits of a residue of $p_{32}$.
pub(crate) const BITS: usize = 32;

/// The ring degrees $d_1$ and $d_2$ of the two maps for $p_{32}$ (Table 10).
pub(crate) const DEGREES: [usize; 2] = [64, 32];

/// The ranks $n_1$ and $n_2$ of the two maps (Table 10: rank one).
pub(crate) const RANKS: [usize; 2] = [1, 1];

/// The most coefficients of a source image: 8 KiB of residues of 4 bytes (Table 10), so that
/// $m_1 \le 1024$, the width at which the paper estimates the first map.
pub(crate) const MAX_SOURCE: usize = 2048;

/// One map of a chain (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Stage {
    /// $s_{j-1}$, the coefficients of the image that the stage decomposes.
    pub(crate) input: usize,
    /// $d_j$.
    pub(crate) degree: usize,
    /// $n_j$.
    pub(crate) rank: usize,
    /// $m_j = \lceil \delta s_{j-1} / d_j \rceil$.
    pub(crate) width: usize,
}

impl Stage {
    /// The stage on an image of `input` coefficients at degree `degree` and rank `rank`.
    fn new(input: usize, degree: usize, rank: usize) -> Self {
        Self {
            input,
            degree,
            rank,
            width: (BITS * input).div_ceil(degree),
        }
    }

    /// The position of digit $u < \delta$ of coefficient $v < s_{j-1}$ among the digits:
    /// $v + s_{j-1} u$ (App. L.1).
    pub(crate) fn digit(&self, v: usize, u: usize) -> usize {
        v + self.input * u
    }

    /// The digits with the padding of the last ring element, $m_j d_j$.
    pub(crate) fn digits(&self) -> usize {
        self.width * self.degree
    }

    /// The coefficients of the stage's image, $n_j d_j$.
    pub(crate) fn output(&self) -> usize {
        self.rank * self.degree
    }
}

/// The two maps of one compressed path (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Chain {
    /// $\mathbf K_1$ and $\mathbf K_2$.
    pub(crate) stages: [Stage; 2],
}

impl Chain {
    /// The chain of Table 10 on a source image of `source` coefficients.
    ///
    /// # Errors
    /// A message unless $1 \le s_0 \le 2048$.
    pub(crate) fn new(source: usize) -> core::result::Result<Self, String> {
        if !(1..=MAX_SOURCE).contains(&source) {
            return Err(format!(
                "a compressed image of {source} residues is not in [1, 2048] (8 KiB)"
            ));
        }
        let first = Stage::new(source, DEGREES[0], RANKS[0]);
        let second = Stage::new(first.output(), DEGREES[1], RANKS[1]);
        Ok(Self {
            stages: [first, second],
        })
    }

    /// $s_0$, the coefficients of the source image.
    pub(crate) fn source(&self) -> usize {
        self.stages[0].input
    }

    /// The residues of the payload $\tilde{\mathbf y}_2$, $n_2 d_2$.
    pub(crate) fn payload(&self) -> usize {
        self.stages[1].output()
    }

    /// The length of the setup view that the maps read, the larger of $n_j m_j d_j$.
    pub(crate) fn view(&self) -> usize {
        self.stages
            .iter()
            .map(|s| s.rank * s.width * s.degree)
            .max()
            .unwrap_or(0)
    }
}

/// The prover's side of one chain: the digits and the image of each stage.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct ChainWitness {
    /// $\hat{\boldsymbol\xi}_1$ and $\hat{\boldsymbol\xi}_2$, [`Stage::digits`] each, in the order
    /// of [`Stage::digit`] and then the zeros of the padding.
    pub(crate) digits: [Vec<i64>; 2],
    /// $\tilde{\mathbf y}_1$ and $\tilde{\mathbf y}_2$, the payload.
    pub(crate) images: [Vec<u64>; 2],
}

impl ChainWitness {
    /// The payload $\tilde{\mathbf y}_2$.
    pub(crate) fn payload(&self) -> &[u64] {
        &self.images[1]
    }
}

/// The negative-binary digits of `image` for `stage`, padded with zeros to [`Stage::digits`]
/// (module documentation).
///
/// # Errors
/// Arithmetic errors (none for an image of the stage's length).
pub(crate) fn digits(ctx: &Ctx, stage: &Stage, image: &[u64]) -> Result<Vec<i64>> {
    let mut out = vec![0i64; stage.digits()];
    let mut scratch = vec![0i64; image.len()];
    // g_inv_rows writes digit u of entry v at u * len + v, the order of Stage::digit.
    g_inv_rows(
        ctx.zq(),
        2,
        BITS,
        image,
        &mut out[..BITS * image.len()],
        &mut scratch,
    )?;
    Ok(out)
}

/// The image $\mathbf K \hat{\boldsymbol\xi}$ of the digits `digits` by the stage's map, read from
/// the setup.
///
/// # Errors
/// Arithmetic errors (none for digits of the stage's length).
pub(crate) fn image(ctx: &Ctx, stage: &Stage, digits: &[i64]) -> Result<Vec<u64>> {
    let ring = ctx.ring(stage.degree)?;
    let k = ctx.setup.view(ring, stage.rank, stage.width)?;
    let norm = commit::inf_norm(digits);
    Ok(commit::products(ctx, ring, &k, &[digits], norm)?
        .into_iter()
        .flatten()
        .flat_map(|p| p.0)
        .collect())
}

/// The chain of `source` (module documentation): both stages' digits and images.
///
/// # Errors
/// [`crate::Error::Shape`] unless the source has $s_0$ residues, arithmetic errors.
#[cfg(test)]
pub(crate) fn compress(ctx: &Ctx, chain: &Chain, source: &[u64]) -> Result<ChainWitness> {
    compress_with(ctx, chain, source, false)
}

/// The chain of `source` (module documentation): both stages' digits and images, and with
/// `cheat` a first digit vector that is not binary but recomposes the source and whose second
/// stage follows it (for the tests): for a coefficient whose digit 0 is
/// zero, digits 0 and 1 change from $(0, \xi_1)$ to $(-2, \xi_1 + 1)$, which keeps $\sum_u 2^u
/// \xi_u$ and lies in every $A_{b^\star}$.
///
/// # Errors
/// [`crate::Error::Shape`] unless the source has $s_0$ residues, arithmetic errors.
pub(crate) fn compress_with(
    ctx: &Ctx,
    chain: &Chain,
    source: &[u64],
    cheat: bool,
) -> Result<ChainWitness> {
    if source.len() != chain.source() {
        return Err(crate::Error::Shape(format!(
            "a compressed image of {} residues, not {}",
            source.len(),
            chain.source()
        )));
    }
    let [first, second] = &chain.stages;
    let mut xi1 = digits(ctx, first, source)?;
    if cheat {
        let v = (0..first.input)
            .find(|v| xi1[first.digit(*v, 0)] == 0)
            .ok_or_else(|| crate::Error::Protocol("no digit 0 to move".into()))?;
        xi1[first.digit(v, 0)] = -2;
        xi1[first.digit(v, 1)] += 1;
    }
    let y1 = image(ctx, first, &xi1)?;
    let xi2 = digits(ctx, second, &y1)?;
    let y2 = image(ctx, second, &xi2)?;
    Ok(ChainWitness {
        digits: [xi1, xi2],
        images: [y1, y2],
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::P32;
    use crate::testing::residues;
    use kafes_math::Zq;

    /// The digits are the negated binary expansion of $-x \bmod q$ (Section 4.5, and the
    /// reference's `PackedNegativeBinary::from_coefficients`, crates/akita-types/src/compression.rs
    /// at lines 431 to 453 of commit c0cb822f, where a set bit of $(q - x) \bmod q$ means $-1$),
    /// in the order $v + s u$, they recompose every residue, and the padding is zero.
    #[test]
    fn the_digits_are_negative_binary_in_digit_planes() {
        let zq = Zq::new(P32).unwrap();
        let mut image = vec![0, 1, 2, P32 - 1, P32 - 2, P32 / 2, P32 / 2 + 1, 1 << 31];
        image.extend(residues(1, 57));
        let stage = Stage::new(image.len(), 64, 1);
        assert_eq!(stage.width, (32 * 65usize).div_ceil(64));
        let mut out = vec![0i64; stage.digits()];
        let mut scratch = vec![0i64; image.len()];
        g_inv_rows(
            &zq,
            2,
            BITS,
            &image,
            &mut out[..BITS * image.len()],
            &mut scratch,
        )
        .unwrap();
        for (v, x) in image.iter().enumerate() {
            let magnitude = (P32 - x) % P32;
            let mut sum = 0i128;
            for u in 0..BITS {
                let digit = out[stage.digit(v, u)];
                assert_eq!(
                    digit,
                    -(((magnitude >> u) & 1) as i64),
                    "x = {x}, digit {u}"
                );
                sum += i128::from(digit) << u;
            }
            assert_eq!(sum.rem_euclid(i128::from(P32)), i128::from(*x));
        }
        assert!(out[BITS * image.len()..].iter().all(|d| *d == 0));
    }

    /// The shapes of Table 10 for $q = 2^{32} - 99$: at the largest source of 8 KiB, $m_1 = 1024$
    /// at $d_1 = 64$, $m_2 = 64$ at $d_2 = 32$, an intermediate image of 256 bytes and a payload
    /// of 128 bytes, and smaller sources keep the payload.
    #[test]
    fn the_chains_have_the_shapes_of_table_10() {
        let chain = Chain::new(MAX_SOURCE).unwrap();
        let [first, second] = &chain.stages;
        assert_eq!((first.degree, first.width, first.rank), (64, 1024, 1));
        assert_eq!((second.degree, second.width, second.rank), (32, 64, 1));
        assert_eq!(first.output() * 4, 256);
        assert_eq!(chain.payload() * 4, 128);
        assert_eq!(chain.view(), 1024 * 64);
        for source in [1, 2, 64, 128, 1000, 2047] {
            let chain = Chain::new(source).unwrap();
            assert_eq!(chain.payload(), 32, "s_0 = {source}");
            assert_eq!(chain.stages[0].width, (32 * source).div_ceil(64));
            assert_eq!(chain.stages[1].width, 64);
        }
        assert!(Chain::new(0).is_err() && Chain::new(MAX_SOURCE + 1).is_err());
    }
}
