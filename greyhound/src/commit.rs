//! Commitments (`polcom_commit`).
//!
//! The polynomial's $\ell$ ring elements $s_0, \dots, s_{\ell-1}$ fill $n$ columns of $m$ (the
//! last zero-padded): column $i$ is $\mathbf s_i = (s_{im}, \dots, s_{im+m-1})$. Each column is
//! decomposed into $f$ digits of base $2^b$, $\hat{\mathbf s}_i = G^{-1}(\mathbf s_i) \in
//! \mathcal R_q^{mf}$ with entry $km + j$ digit $k$ of $s_{im+j}$ (the reference's layout), its
//! inner commitment is $t_i = A \hat{\mathbf s}_i \in \mathcal R_q^\kappa$, decomposed into $f_u$
//! digits of base $2^{b_u}$, and the commitment is $u_1 = B \hat t$ for $\hat t$ the digits of all
//! inner commitments, entry $(kn + i) f_u + j$ digit $j$ of row $k$ of $t_i$. **Deviation:** the
//! reference orders $\hat t$ by column, then digit, then row ($(i f_u + j) \kappa + k$); the
//! order here keeps the entries of each row $k$ together, so that its inner-commitment equation
//! reads one contiguous range of the witness. The two differ by a permutation of the columns of
//! $B$, which is uniform either way.
use crate::digits::Digits;
use crate::encode::{pack, packed_len, unpack};
use crate::error::{Error, Result};
use crate::params::{N, Params};
use crate::pcs::{ProverKey, PublicParams};
use kafes_math::par::loops::*;
use kafes_math::{Poly, Ring, rns::NADDS};
use kafes_simd::Vectorize;

/// The most columns committed together by one sequential product: they share the reads of $A$,
/// so more columns read it fewer times.
const GROUP: usize = 16;

/// The fewest columns of one sequential product, which the threads share when there are few
/// columns ([`group`]): the tiles of kafes-simd's `block_products` take four vectors.
const MIN_GROUP: usize = 4;

/// The columns of one sequential product for $n$ columns: [`GROUP`], or fewer, down to
/// [`MIN_GROUP`], so that every thread of the pool has two products when it can.
fn group(n: usize) -> usize {
    let products = 2 * kafes_math::par::current_num_threads();
    n.div_ceil(products.max(1)).clamp(MIN_GROUP, GROUP)
}

/// A commitment: $u_1 \in \mathcal R_q^{\kappa_1}$.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Commitment {
    /// The $\kappa_1$ ring elements of $u_1$.
    pub u1: Vec<Poly>,
}

impl Commitment {
    /// The residues of $u_1$, [`crate::encode::pack`]ed.
    pub fn to_bytes(&self, params: &Params) -> Vec<u8> {
        let mut out = Vec::new();
        pack(
            self.u1.iter().flat_map(|p| p.0.iter().copied()),
            params.residue_bits(),
            &mut out,
        );
        out
    }

    /// The commitment of [`Commitment::to_bytes`].
    ///
    /// # Errors
    /// [`Error::Encoding`] for a wrong length or a residue of $q$ or more.
    pub fn from_bytes(params: &Params, bytes: &[u8]) -> Result<Self> {
        let values = unpack(bytes, params.residue_bits(), params.kappa1 * N, params.q)?;
        Ok(Self {
            u1: values
                .as_chunks::<N>()
                .0
                .iter()
                .map(|c| Poly(c.to_vec()))
                .collect(),
        })
    }

    /// The length of [`Commitment::to_bytes`].
    pub fn encoded_len(params: &Params) -> usize {
        packed_len(params.kappa1 * N, params.residue_bits())
    }

    /// The commitment's shape: $\kappa_1$ ring elements of 64 residues below $q$, as
    /// [`Commitment::from_bytes`] returns them. The functions that take a commitment check it,
    /// since its fields are public.
    pub(crate) fn check(&self, params: &Params) -> Result<()> {
        check_elements(
            params,
            &self.u1,
            params.kappa1,
            "a commitment must have kappa1 ring elements of 64 residues below q",
        )
    }
}

/// Exactly `count` ring elements of 64 residues below $q$.
pub(crate) fn check_elements(
    params: &Params,
    elements: &[Poly],
    count: usize,
    what: &'static str,
) -> Result<()> {
    if elements.len() != count
        || elements
            .iter()
            .any(|p| p.0.len() != N || p.0.iter().any(|c| *c >= params.q))
    {
        return Err(Error::Shape(what));
    }
    Ok(())
}

/// What the prover keeps of a commitment: the digits $\hat t$ of the inner commitments.
#[derive(Clone, Debug)]
pub struct Opening {
    /// $\hat t$, $\kappa f_u n$ polynomials of centred digits, coefficient by coefficient.
    pub(crate) t_hat: Vec<i64>,
}

/// The centred coefficients of a polynomial of $\ell$ ring elements, checked.
pub(crate) fn check_poly(params: &Params, poly: &[u64]) -> Result<()> {
    if poly.len() != params.len * N {
        return Err(Error::Shape("the polynomial must have 64 len coefficients"));
    }
    if poly.iter().any(|x| *x >= params.q) {
        return Err(Error::Shape("coefficients must be residues below q"));
    }
    Ok(())
}

/// The largest digit of the decomposition of a centred residue.
pub(crate) fn digit_bound(q: u64, d: u32, parts: usize) -> u64 {
    Digits::new(d, parts).bound((q - 1) / 2)
}

/// The entries `piece` of column `col`'s digit vector $\hat{\mathbf s}_{col}$, $N$ values each
/// into `out`: entry $km + j$ is digit $k$ of the centred coefficients of ring element
/// $col \cdot m + j$ of `poly`, residues below $q$ ([`check_poly`]), or zero past its end. A
/// computation of [`kafes_simd::vectorize`], whose loops the processor's widest vectors run.
struct ColumnDigits<'a> {
    poly: &'a [u64],
    q: u64,
    digits: Digits,
    m: usize,
    col: usize,
    piece: core::ops::Range<usize>,
    out: &'a mut [i64],
}

impl Vectorize for ColumnDigits<'_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        let (q, half) = (self.q, self.q / 2);
        for (e, slot) in self.piece.clone().zip(self.out.as_chunks_mut::<N>().0) {
            let (k, idx) = (e / self.m, self.col * self.m + e % self.m);
            if (idx + 1) * N <= self.poly.len() {
                for (o, x) in slot.iter_mut().zip(&self.poly[idx * N..(idx + 1) * N]) {
                    let centred = if *x > half {
                        *x as i64 - q as i64
                    } else {
                        *x as i64
                    };
                    *o = self.digits.digit(centred, k);
                }
            } else {
                slot.fill(0);
            }
        }
    }
}

/// Commit to `poly`, the $64\ell$ coefficients of a polynomial over $\mathbb Z_q$ (coefficient
/// $64i + j$ is coefficient $j$ of ring element $s_i$), residues in $[0, q)$.
///
/// # Errors
/// [`Error::Shape`] for a wrong length or a coefficient of $q$ or more; arithmetic errors.
pub fn commit(pp: &PublicParams, pk: &ProverKey, poly: &[u64]) -> Result<(Commitment, Opening)> {
    let p = pp.params();
    check_poly(p, poly)?;
    let ring = pp.ring();
    let zq = ring.zq();
    let (m, n, mf) = (p.m, p.n, p.z_len());
    let digits = Digits::new(p.b, p.f);
    let pieces: Vec<core::ops::Range<usize>> = (0..mf)
        .step_by(NADDS)
        .map(|s| s..(s + NADDS).min(mf))
        .collect();
    let size = group(n);
    let groups: Vec<core::ops::Range<usize>> =
        (0..n).step_by(size).map(|s| s..(s + size).min(n)).collect();
    // Inner commitments t_i = A s_i, `group(n)` columns per sequential product.
    let t: Vec<Vec<Poly>> = groups
        .par_iter()
        .map(|cols| {
            ring.mat_vec_prepared_pieces_many(
                &pk.a,
                cols.len(),
                pieces.iter().cloned(),
                |v, piece, out| {
                    kafes_simd::vectorize(ColumnDigits {
                        poly,
                        q: p.q,
                        digits,
                        m,
                        col: cols.start + v,
                        piece,
                        out,
                    });
                    Ok(())
                },
            )
        })
        .collect::<core::result::Result<Vec<_>, _>>()?
        .into_iter()
        .flatten()
        .collect();
    // Their digits, row k of column i at (k n + i) f_u.
    let (fu, kappa) = (p.fu, p.kappa);
    let tdigits = Digits::new(p.bu, fu);
    let mut t_hat = vec![0i64; p.t_len() * N];
    t_hat
        .par_chunks_mut(n * fu * N)
        .enumerate()
        .for_each(|(k, row)| {
            for (i, ti) in t.iter().enumerate() {
                for (c, x) in ti[k].0.iter().enumerate() {
                    let centred = zq.to_centered(*x);
                    for j in 0..fu {
                        row[(i * fu + j) * N + c] = tdigits.digit(centred, j);
                    }
                }
            }
        });
    debug_assert_eq!(t.len(), n);
    debug_assert!(t.iter().all(|ti| ti.len() == kappa));
    // u1 = B t-hat, with B transformed once in the prover's key.
    let u1 = ring.mat_vec_prepared(&pk.b, &to_polys(ring, &t_hat))?;
    Ok((Commitment { u1 }, Opening { t_hat }))
}

/// Centred integer coefficients as ring elements.
pub(crate) fn to_polys(ring: &Ring, coeffs: &[i64]) -> Vec<Poly> {
    let zq = ring.zq();
    coeffs
        .par_chunks(N)
        .map(|c| Poly(c.iter().map(|x| zq.from_i64(*x)).collect()))
        .collect()
}
