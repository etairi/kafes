//! The two-tier commitment (paper, Section 4.5 and Fig. 3), with its outer image sent as it is
//! ($L_F = 0$) or compressed by the chain of `crate::compress` ($L_F = 2$, Eq. (46)).
//!
//! **Packing** (Section 4.5), by the opening method of the level:
//! - Direct coefficient packing (Section 5.3, Eq. (56), [`coefficients`]): each run of $d_A$
//!   consecutive residues fills the monomials of one ring element, $F_n = \sum_{c < d_A} f\[n d_A +
//!   c\] X^c$.
//! - Evaluation trace (Sections 2.5 and 3.7, [`pack`]): the vector is read as $\bar f \in
//!   E^{2^{\ell - 2}}$, $\bar f\[u\] = \sum_{y < 4} f\[4u + y\] \beta_y$ in the ring-subfield basis
//!   $\beta$ (the head variables of the tensor reduction are the two lowest), and each run of
//!   $d_A/k$ consecutive elements of $\bar f$ becomes one ring element $F_j = \psi(\bar f\[j
//!   d_A/k\], \dots)$ by kafes-math's $\psi$, Hachi's packing map, whose trace identity (Hachi,
//!   Theorem 2) is the paper's Eq. (10).
//!
//! Block $i$ is $\mathbf f_i = (F_{iM + x})_{x < M}$.
//!
//! **Sources.** A full-field source is decomposed, $\mathbf s_i = \mathbf G_{b,M}^{-1}(\mathbf
//! f_i)$, digit $u$ of $F_{iM + x}$ in the column of [`Geometry::column`]. A digit source is used
//! as it is, $\mathbf s_i = \mathbf f_i$: its packed coefficients are its digits under
//! coefficient packing, and sums of two digits under the trace (Eq. (22)).
//!
//! **Images.** $\mathbf t_i = \mathbf A \mathbf s_i$, $\hat{\mathbf t}_i = \mathbf
//! G_{b_1,n_A}^{-1}(\mathbf t_i)$ in the order of the outer input ([`Outer::element`]), slice $s$ of the
//! blocks gives $\mathbf u_s = \mathbf B \mathbf x_{B,s}$, and the outer image is $\mathbf u =
//! (\mathbf u_0 \Vert \dots \Vert \mathbf u_{S_B - 1})$ by slice, row and coefficient (Eq. (45),
//! [`Outer::image_element`]). The payload is $\mathbf u$, or for a compressed commitment the
//! payload of the chain $\mathbf F_1, \mathbf F_2$ on $\mathbf u$, 32 residues.

use crate::compress::{self, ChainWitness};
use crate::ctx::{Ctx, Matrix};
use crate::field::{DEGREE, E};
use crate::schedule::{Geometry, OpeningMethod, Outer};
use crate::setup::View;
use crate::{Error, Result};
use kafes_math::decompose::{digit_range, g_inv_rows};
use kafes_math::par::loops::*;
use kafes_math::{Ext, Poly, Ring, Subfield};

/// The prover's side of one commitment (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Committed {
    /// The committed vector, $2^\ell$ residues.
    pub(crate) vector: Vec<u64>,
    /// The packed ring elements $F_j$, $N = BM$ of them, under the evaluation trace, and empty
    /// under coefficient packing, whose elements are the runs of $d_A$ entries of `vector`
    /// ([`Committed::elements`]), so that the vector is not held twice.
    pub(crate) packed: Vec<Poly>,
    /// The source blocks $\mathbf s_i$ as signed coefficients: coefficient $k$ of column $j$
    /// ([`Geometry::column`]) at $j d_A + k$ of entry $i$, in the narrowest words that hold them.
    pub(crate) sources: Sources,
    /// The inner images $\mathbf t_i = \mathbf A \mathbf s_i$.
    pub(crate) images: Vec<Vec<Poly>>,
    /// $\hat{\mathbf t}$, element by element in the order of [`Outer::element`], empty at the
    /// terminal.
    pub(crate) digits: Vec<i64>,
    /// The payload: $\mathbf u$, or the payload of its chain, empty at the terminal.
    pub(crate) payload: Vec<u64>,
    /// The chain $\mathbf F_1, \mathbf F_2$ on $\mathbf u$ of a compressed commitment.
    pub(crate) chain: Option<ChainWitness>,
}

impl Committed {
    /// The coefficients of the packed ring elements $F_j$ of degree `d`, $d_A$ of the level: the
    /// runs of $d$ entries of the vector under coefficient packing (Eq. (56)), else the elements of
    /// [`Committed::packed`].
    pub(crate) fn elements(&self, d: usize) -> Vec<&[u64]> {
        if self.packed.is_empty() {
            self.vector.chunks_exact(d).collect()
        } else {
            self.packed.iter().map(|f| f.0.as_slice()).collect()
        }
    }
}

/// A signed word that holds the coefficients of source blocks: `i8`, `i16` or `i32`.
pub(crate) trait Narrow:
    Copy + Default + Into<i64> + Send + Sync + core::fmt::Debug + Eq + 'static
{
    /// The least and largest values of the word.
    const RANGE: (i64, i64);

    /// The word of `x`, which the caller has checked is within [`Narrow::RANGE`].
    fn narrow(x: i64) -> Self;
}

macro_rules! narrow {
    ($($t:ty),*) => {$(
        impl Narrow for $t {
            const RANGE: (i64, i64) = (<$t>::MIN as i64, <$t>::MAX as i64);

            #[inline(always)]
            fn narrow(x: i64) -> Self {
                x as $t
            }
        }
    )*};
}
narrow!(i8, i16, i32);

/// The source blocks of a commitment ([`Committed::sources`]) in the narrowest of `i8`, `i16` and
/// `i32` that holds their coefficients: the digits of base at most $2^8$ in `i8`, an eighth of the
/// memory of `i64` (at $2^{24}$ entries in four digits, 64 MiB where `i64` took 512 MiB). The
/// coefficients of a source are below $q/2 < 2^{31}$ in absolute value, so `i32` holds any.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum Sources {
    /// In `i8`.
    I8(Vec<Vec<i8>>),
    /// In `i16`.
    I16(Vec<Vec<i16>>),
    /// In `i32`.
    I32(Vec<Vec<i32>>),
}

/// `$body` with `$s` the blocks (`&Vec<Vec<T>>`) of the [`Sources`] `$sources`, whatever their
/// word `T`.
macro_rules! with_sources {
    ($sources:expr, $s:ident => $body:expr) => {
        match $sources {
            $crate::commit::Sources::I8($s) => $body,
            $crate::commit::Sources::I16($s) => $body,
            $crate::commit::Sources::I32($s) => $body,
        }
    };
}
pub(crate) use with_sources;

/// The elements of $\bar f$: entry $u$ has the coordinates $f\[4u\], \dots, f\[4u + 3\]$.
pub(crate) fn packed_field(vector: &[u64]) -> Vec<E> {
    vector
        .as_chunks::<DEGREE>()
        .0
        .iter()
        .map(|c| Ext(*c))
        .collect()
}

/// The ring elements $F_j = \psi(\bar f\[j d/k\], \dots, \bar f\[(j + 1) d/k - 1\])$ of a vector
/// (module documentation), $d$ the degree of `sub`.
///
/// # Errors
/// [`Error::Shape`] unless the vector fills whole ring elements.
pub(crate) fn pack(sub: &Subfield<DEGREE>, vector: &[u64]) -> Result<Vec<Poly>> {
    let d = sub.ring().degree();
    if !vector.len().is_multiple_of(d) {
        return Err(Error::Shape(format!(
            "{} entries do not fill ring elements of degree {d}",
            vector.len()
        )));
    }
    let bar = packed_field(vector);
    Ok(bar
        .par_chunks(d / DEGREE)
        .map(|run| sub.psi(run))
        .collect::<kafes_math::Result<Vec<_>>>()?)
}

/// The coefficients of the ring elements $F_n = \sum_{c < d} f\[n d + c\] X^c$ of a vector under
/// direct coefficient packing (Eq. (56)): its runs of $d$ entries.
///
/// # Errors
/// [`Error::Shape`] unless the vector fills whole ring elements.
pub(crate) fn coefficients(vector: &[u64], d: usize) -> Result<Vec<&[u64]>> {
    if !vector.len().is_multiple_of(d) {
        return Err(Error::Shape(format!(
            "{} entries do not fill ring elements of degree {d}",
            vector.len()
        )));
    }
    Ok(vector.chunks_exact(d).collect())
}

/// The source block $\mathbf s_i$ of the ring elements `block` (module documentation), as signed
/// coefficients in the word `T`, which holds them ([`sources`]).
fn source<T: Narrow, P: AsRef<[u64]>>(ring: &Ring, g: &Geometry, block: &[P]) -> Result<Vec<T>> {
    let d = ring.degree();
    let mut out = vec![T::default(); g.width * d];
    match g.base {
        Some(b) => {
            let mut digits = vec![0i64; g.delta_com * d];
            let mut scratch = vec![0i64; d];
            for (x, f) in block.iter().enumerate() {
                let at = g.column(x, 0) * d;
                g_inv_rows(
                    ring.zq(),
                    b,
                    g.delta_com,
                    f.as_ref(),
                    &mut digits,
                    &mut scratch,
                )?;
                for (o, v) in out[at..at + g.delta_com * d].iter_mut().zip(&digits) {
                    *o = T::narrow(*v);
                }
            }
        }
        None => {
            let zq = ring.zq();
            for (x, f) in block.iter().enumerate() {
                let (at, f) = (g.column(x, 0) * d, f.as_ref());
                if f.len() != d {
                    return Err(Error::Shape(format!("an element of degree {}", f.len())));
                }
                for (o, v) in out[at..at + d].iter_mut().zip(f) {
                    *o = T::narrow(zq.to_centered(*v));
                }
            }
        }
    }
    Ok(out)
}

/// The source blocks of the ring elements `packed`, `g.block` per block, in the narrowest word that
/// holds their coefficients: the digits of base $b$ lie in $[-\lfloor b/2 \rfloor, \lfloor (b-1)/2
/// \rfloor]$ (kafes-math's `digit_range`), and the centered coefficients of a digit source within
/// their largest absolute value.
///
/// # Errors
/// Arithmetic errors of the decomposition.
fn sources<P: AsRef<[u64]> + Sync>(ring: &Ring, g: &Geometry, packed: &[P]) -> Result<Sources> {
    let (low, high) = match g.base {
        Some(b) => {
            let (low, high) = digit_range(b);
            (low as i64, high as i64)
        }
        None => {
            let zq = ring.zq();
            let largest = packed
                .par_iter()
                .map(|f| {
                    let f = f.as_ref();
                    f.iter()
                        .map(|x| zq.to_centered(*x).unsigned_abs())
                        .max()
                        .unwrap_or(0)
                })
                .max()
                .unwrap_or(0) as i64;
            (-largest, largest)
        }
    };
    let fits = |range: (i64, i64)| range.0 <= low && high <= range.1;
    let blocks = packed.par_chunks(g.block);
    Ok(if fits(i8::RANGE) {
        Sources::I8(blocks.map(|b| source(ring, g, b)).collect::<Result<_>>()?)
    } else if fits(i16::RANGE) {
        Sources::I16(blocks.map(|b| source(ring, g, b)).collect::<Result<_>>()?)
    } else if fits(i32::RANGE) {
        Sources::I32(blocks.map(|b| source(ring, g, b)).collect::<Result<_>>()?)
    } else {
        return Err(Error::Parameter(format!(
            "source coefficients in [{low}, {high}] do not fit i32"
        )));
    })
}

/// Ring elements of degree $d$ from signed coefficients, $d$ consecutive per element.
pub(crate) fn polys(ring: &Ring, coefficients: &[i64]) -> Result<Vec<Poly>> {
    coefficients
        .chunks_exact(ring.degree())
        .map(|c| Ok(ring.from_i64(c)?))
        .collect()
}

/// $\max_j |x_j|$.
pub(crate) fn inf_norm<T: Copy + Into<i64>>(x: &[T]) -> u64 {
    x.iter()
        .map(|c| Into::<i64>::into(*c).unsigned_abs())
        .max()
        .unwrap_or(0)
}

/// The vectors that [`products`] multiplies at once: each prepared entry of the matrix is read
/// once per piece for all of them (kafes-math's `Ring::mat_vec_prepared_pieces_many`).
const GROUP: usize = 4;

/// $\mathbf M \mathbf s$ for each vector $\mathbf s$ of `vectors`, given by its signed coefficients
/// ($d$ per ring element, as many elements as $\mathbf M$ has columns, in any signed word) of
/// absolute value at most `norm`, on Rayon's threads. $\mathbf M$ is transformed once by the
/// context ([`Ctx::prepared`]): in one prime, cut in two parts, when that prime holds the sums,
/// and then each vector is multiplied from its coefficients, each entry transformed once
/// (kafes-math's `Plan::mat_vec_split_with`), or else in the primes of `Plan::prepare_short`, and
/// the vectors in groups of [`GROUP`], without a ring element held per entry
/// (`Ring::mat_vec_prepared_pieces_many`). The exact products of `Ring::mat_vec_short` on each
/// vector, which takes vectors of any norm, as this does above $(q - 1)/2$.
///
/// # Errors
/// [`Error::Shape`] for a vector of another length, arithmetic errors.
pub(crate) fn products<T: Copy + Into<i64> + Sync>(
    ctx: &Ctx,
    ring: &Ring,
    m: &View<'_>,
    vectors: &[&[T]],
    norm: u64,
) -> Result<Vec<Vec<Poly>>> {
    let d = ring.degree();
    let width = m.cols();
    if vectors.iter().any(|v| v.len() != width * d) {
        return Err(Error::Shape(format!(
            "vectors of {} ring elements are expected",
            width
        )));
    }
    if norm > ring.zq().half() {
        let rows = m.slices();
        return vectors
            .par_iter()
            .map(|v| {
                let wide: Vec<i64> = v.iter().map(|x| (*x).into()).collect();
                let products = ring
                    .rns()
                    .mat_vec_short(&rows, &polys(ring, &wide)?, norm)?;
                Ok(products.into_iter().map(Poly).collect())
            })
            .collect();
    }
    // One scratch per worker: the buffers of the products take megabytes, which every vector or
    // group would otherwise allocate and fault in anew.
    match ctx.prepared(ring, m, norm)? {
        Matrix::Split(split) => vectors
            .par_iter()
            .map_init(kafes_math::rns::Scratch::default, |scratch, v| {
                let rows = ring.rns().mat_vec_split_with(scratch, &split, v)?;
                Ok(rows.into_iter().map(Poly).collect())
            })
            .collect(),
        Matrix::Primes(prepared) => {
            let step = kafes_math::rns::NADDS;
            let groups = vectors
                .par_chunks(GROUP)
                .map_init(kafes_math::rns::Scratch::default, |scratch, group| {
                    let pieces = (0..width).step_by(step).map(|e| e..(e + step).min(width));
                    Ok(ring.mat_vec_prepared_pieces_many_with(
                        scratch,
                        &prepared,
                        group.len(),
                        pieces,
                        |v, piece, out| {
                            let entries = &group[v][piece.start * d..piece.end * d];
                            for (o, x) in out.iter_mut().zip(entries) {
                                *o = (*x).into();
                            }
                            Ok(())
                        },
                    )?)
                })
                .collect::<Result<Vec<_>>>()?;
            Ok(groups.into_iter().flatten().collect())
        }
    }
}

/// Commits to `vector` under `g` (module documentation): the packed elements, the source blocks,
/// the inner images and, when `g` has an outer commitment, the digits, the payload and, for a
/// compressed one, the chain.
///
/// # Errors
/// [`Error::Shape`] unless the vector has $2^\ell$ entries, and arithmetic errors.
pub(crate) fn commit(ctx: &Ctx, g: &Geometry, vector: Vec<u64>) -> Result<Committed> {
    commit_with(ctx, g, vector, false)
}

/// [`commit`], and with `cheat` a chain whose first digits are not binary
/// ([`compress::compress_with`], for the tests).
///
/// # Errors
/// As [`commit`].
pub(crate) fn commit_with(
    ctx: &Ctx,
    g: &Geometry,
    vector: Vec<u64>,
    cheat: bool,
) -> Result<Committed> {
    if vector.len() != 1 << g.variables {
        return Err(Error::Shape(format!(
            "a commitment to 2^{} entries, not {}",
            g.variables,
            vector.len()
        )));
    }
    let ring = ctx.ring(g.d_a)?;
    let (packed, sources) = match g.method {
        OpeningMethod::Packing { .. } => {
            let sources = sources(ring, g, &coefficients(&vector, g.d_a)?)?;
            (Vec::new(), sources)
        }
        OpeningMethod::Trace => {
            let packed = pack(ctx.subfield(g.d_a)?, &vector)?;
            let sources = sources(ring, g, &packed)?;
            (packed, sources)
        }
    };
    let a = ctx.setup.view(ring, g.n_a, g.width)?;
    let images = with_sources!(&sources, s => {
        let norm = s.iter().map(|b| inf_norm(b)).max().unwrap_or(0);
        let views: Vec<&[_]> = s.iter().map(Vec::as_slice).collect();
        products(ctx, ring, &a, &views, norm)?
    });
    let (digits, payload, chain) = match &g.outer {
        None => (Vec::new(), Vec::new(), None),
        Some(o) => {
            let digits = outer_digits(ring, o, &images)?;
            let ring_b = ctx.ring(o.d_b)?;
            let b = ctx.setup.view(ring_b, o.n_b, o.width)?;
            let mut image = vec![0u64; o.image_len()];
            let slices: Vec<&[i64]> = (0..o.slices)
                .map(|s| {
                    let start = o.slice_start(s) * o.d_b;
                    &digits[start..start + o.width * o.d_b]
                })
                .collect();
            let norm = slices.iter().map(|x| inf_norm(x)).max().unwrap_or(0);
            for (s, rows) in products(ctx, ring_b, &b, &slices, norm)?
                .into_iter()
                .enumerate()
            {
                for (r, row) in rows.into_iter().enumerate() {
                    let at = o.image_element(s, r) * o.d_b;
                    image[at..at + o.d_b].copy_from_slice(&row.0);
                }
            }
            match &o.chain {
                None => (digits, image, None),
                Some(c) => {
                    let chain = compress::compress_with(ctx, c, &image, cheat)?;
                    (digits, chain.payload().to_vec(), Some(chain))
                }
            }
        }
    };
    Ok(Committed {
        vector,
        packed,
        sources,
        images,
        digits,
        payload,
        chain,
    })
}

/// $\hat{\mathbf t}$: every coefficient of the image of row $a$ of block $i$, cut into native
/// blocks of $d_B$ coefficients, each decomposed in base $b_1$, digit $u$ of native block $y$ as
/// the element [`Outer::element`].
fn outer_digits(ring: &Ring, o: &Outer, images: &[Vec<Poly>]) -> Result<Vec<i64>> {
    let (d_b, delta) = (o.d_b, o.delta_open);
    // The elements of one image row: its native blocks and their digits, consecutive.
    let per_row = o.natives * delta;
    let mut out = vec![0i64; images.len() * o.n_a * per_row * d_b];
    out.par_chunks_mut(per_row * d_b)
        .enumerate()
        .try_for_each(|(r, out)| -> Result<()> {
            let (i, a) = (r / o.n_a, r % o.n_a);
            let first = o.element(i, a, 0, 0);
            debug_assert_eq!(first, r * per_row, "the rows of the images are consecutive");
            let mut scratch = vec![0i64; d_b];
            for (y, chunk) in images[i][a].0.chunks_exact(d_b).enumerate() {
                let at = (o.element(i, a, y, 0) - first) * d_b;
                g_inv_rows(
                    ring.zq(),
                    o.b_open,
                    delta,
                    chunk,
                    &mut out[at..at + delta * d_b],
                    &mut scratch,
                )?;
            }
            Ok(())
        })?;
    Ok(out)
}
