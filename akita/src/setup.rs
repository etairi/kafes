//! The public setup (paper, Section 4.3): one flat vector $S \in \mathbb Z_q^{N_{setup}}$ of
//! uniform residues expanded from a public 32-byte seed, of which every public matrix is a
//! prefix view.
//!
//! **Expansion** (the paper's Eq. (36) with kafes' streams). $S$ is cut into pages of [`PAGE`]
//! residues, and page $p$ is drawn from kafes-sampling's stream `ShakePrg` on (seed, [`DOMAIN`],
//! $p$) by its exact sampler `uniform_mod_q`, one 64-bit word per try masked to the bit length of
//! $q - 1$ and kept if below $q$. The pages are squeezed eight at a time by kafes-sampling's
//! `expand_entries`, which gives the same residues. Exact rejection makes every residue uniform
//! (no bias term $q 2^{-w}$ of Eq. (36)), any page can be derived alone, and a longer expansion
//! extends a shorter one, as the overlapping views need. This replaces the reference
//! implementation's pages of SHAKE256 (its `Shake256PagedV1`, of 4096 field elements per page,
//! crates/akita-types/src/proof/setup.rs at lines 21 to 30 of commit c0cb822f), whose page size
//! it keeps, and with which it is not compatible.
//!
//! **Views** (Eq. (35)). A matrix $\mathbf M \in \mathcal R_{q,d}^{n \times m}$ reads the first
//! $n m d$ entries of $S$, row-major, the $d$ coefficients of each ring element consecutive:
//! $\mathbf M\[i, j\] = \sum_{l < d} S_{(i m + j) d + l} X^l$. Every matrix of every level reads
//! from index 0, so the views overlap.

use crate::{Error, Result};
#[cfg(test)]
use kafes_math::Poly;
use kafes_math::Ring;
use kafes_sampling::matrix::expand_entries;

/// The domain of the setup streams.
pub(crate) const DOMAIN: &[u8] = b"kafes-akita/v1/setup";

/// The residues of one page of the setup stream.
pub(crate) const PAGE: usize = 4096;

/// The flat setup vector $S$ of a seed (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Setup {
    seed: [u8; 32],
    stream: Vec<u64>,
}

impl Setup {
    /// The first `len` residues of the setup stream of `seed` modulo `q`.
    ///
    /// # Errors
    /// A sampling error (none for a uniform stream, except with probability below $2^{-256}$ per
    /// residue).
    pub(crate) fn new(seed: &[u8; 32], q: u64, len: usize) -> Result<Self> {
        let pages = expand_entries(seed, DOMAIN, 0, len.div_ceil(PAGE), PAGE, q)?;
        let mut stream: Vec<u64> = pages.into_iter().flatten().collect();
        stream.truncate(len);
        Ok(Self {
            seed: *seed,
            stream,
        })
    }

    /// The seed.
    pub(crate) fn seed(&self) -> &[u8; 32] {
        &self.seed
    }

    /// $S$.
    #[cfg(test)]
    pub(crate) fn stream(&self) -> &[u64] {
        &self.stream
    }

    /// The view $\mathbf M \in \mathcal R_{q,d}^{n \times m}$ of Eq. (35), $d$ the degree of `ring`,
    /// as ring elements.
    ///
    /// # Errors
    /// [`Error::Shape`] if the view is longer than the stream.
    #[cfg(test)]
    pub(crate) fn matrix(&self, ring: &Ring, rows: usize, cols: usize) -> Result<Vec<Vec<Poly>>> {
        let view = self.view(ring, rows, cols)?;
        Ok((0..rows)
            .map(|i| (0..cols).map(|j| Poly(view.entry(i, j).to_vec())).collect())
            .collect())
    }

    /// The view $\mathbf M \in \mathcal R_{q,d}^{n \times m}$ of Eq. (35), $d$ the degree of `ring`,
    /// without a copy of its entries ([`View`]).
    ///
    /// # Errors
    /// [`Error::Shape`] if the view is longer than the stream.
    pub(crate) fn view(&self, ring: &Ring, rows: usize, cols: usize) -> Result<View<'_>> {
        let d = ring.degree();
        let len = rows
            .checked_mul(cols)
            .and_then(|x| x.checked_mul(d))
            .filter(|len| *len <= self.stream.len())
            .ok_or_else(|| {
                Error::Shape(format!(
                    "a view of {rows} x {cols} ring elements of degree {d} is longer than the setup"
                ))
            })?;
        Ok(View {
            data: &self.stream[..len],
            rows,
            cols,
            d,
        })
    }
}

/// A matrix of the setup (Eq. (35)) read in place: entry $(i, j)$ is the $d$ residues from $(i m +
/// j) d$ of the stream.
#[derive(Clone, Copy, Debug)]
pub(crate) struct View<'a> {
    data: &'a [u64],
    rows: usize,
    cols: usize,
    d: usize,
}

impl<'a> View<'a> {
    /// $n$, the rows.
    pub(crate) fn rows(&self) -> usize {
        self.rows
    }

    /// $m$, the columns.
    pub(crate) fn cols(&self) -> usize {
        self.cols
    }

    /// $d$, the degree of the entries.
    pub(crate) fn d(&self) -> usize {
        self.d
    }

    /// The coefficients of every entry, row by row: the prefix of the stream that the view reads.
    pub(crate) fn coefficients(&self) -> &'a [u64] {
        self.data
    }

    /// The coefficients of entry $(i, j)$.
    pub(crate) fn entry(&self, i: usize, j: usize) -> &'a [u64] {
        let at = (i * self.cols + j) * self.d;
        &self.data[at..at + self.d]
    }

    /// The entries by row, as slices, for kafes-math's products (`kafes_math::rns::Plan`).
    pub(crate) fn slices(&self) -> Vec<Vec<&'a [u64]>> {
        (0..self.rows)
            .map(|i| (0..self.cols).map(|j| self.entry(i, j)).collect())
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::P32;
    use kafes_sampling::ShakePrg;
    use kafes_sampling::uniform::uniform_mod_q;

    #[test]
    fn the_stream_is_paged_and_prefix_consistent() {
        let seed = [3u8; 32];
        let long = Setup::new(&seed, P32, 2 * PAGE + 17).unwrap();
        let short = Setup::new(&seed, P32, PAGE + 5).unwrap();
        assert_eq!(long.stream().len(), 2 * PAGE + 17);
        assert_eq!(&long.stream()[..PAGE + 5], short.stream());
        // Page p is uniform_mod_q on its own stream.
        for p in 0..3u64 {
            let page = uniform_mod_q(&mut ShakePrg::new(&seed, DOMAIN, p), P32, PAGE).unwrap();
            let start = p as usize * PAGE;
            let end = (start + PAGE).min(long.stream().len());
            assert_eq!(&long.stream()[start..end], &page[..end - start]);
        }
        assert!(long.stream().iter().all(|x| *x < P32));
        assert_ne!(
            Setup::new(&[4u8; 32], P32, 10).unwrap().stream(),
            &long.stream()[..10]
        );
    }

    #[test]
    fn views_read_the_prefix_row_major() {
        let setup = Setup::new(&[1u8; 32], P32, 1024).unwrap();
        let ring = Ring::new(P32, 16).unwrap();
        let m = setup.matrix(&ring, 3, 5).unwrap();
        for (i, row) in m.iter().enumerate() {
            for (j, entry) in row.iter().enumerate() {
                for (l, c) in entry.0.iter().enumerate() {
                    assert_eq!(*c, setup.stream()[(i * 5 + j) * 16 + l]);
                }
            }
        }
        // Views of other shapes and degrees read the same entries.
        let other = setup.matrix(&Ring::new(P32, 8).unwrap(), 1, 2).unwrap();
        assert_eq!(other[0][0].0, setup.stream()[..8]);
        assert!(setup.matrix(&ring, 9, 8).is_err());
    }
}
