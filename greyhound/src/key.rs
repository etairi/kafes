//! The public matrices $A \in \mathcal R_q^{\kappa \times mf}$, $B \in \mathcal R_q^{\kappa_1
//! \times \kappa f_u n}$ and $D \in \mathcal R_q^{\kappa_1 \times f_u n}$, uniform, expanded
//! from a 32-byte seed.
//!
//! Entries $j$ of row $i$ come in blocks of [`BLOCK`] from their own SHAKE128 stream,
//! [`kafes_sampling::ShakePrg`]`(seed, domain, i * blocks + j / BLOCK)` with `blocks` the blocks
//! of a row and the domain naming the matrix, so blocks are expanded independently and in
//! parallel, eight streams at a time in lockstep. A coefficient is the first candidate below $q$,
//! a candidate being the next $\lceil L/8 \rceil$ bytes, little-endian, masked to the $L$ bits of
//! $q - 1$.
//!
//! **Deviation.** The reference derives one sequence of uniform ring elements from a fixed seed
//! (`init_comkey`) and reads all three matrices from it, each as a structured matrix over an
//! extension ring (`polxvec_mul_extension`: blocks of $2^{\lceil \log_2 k \rceil}$ entries, for
//! rank $k$, form one element of $\mathbb Z_q\[Y\]/(Y^{64 \cdot 2^{\lceil \log_2 k \rceil}} + 1)$,
//! and the product keeps the first $k$ of its components), with $D$ and the first block of
//! $B$ reading the same elements as $A$. Here the three matrices are independent and uniform,
//! the Module-SIS setting that the hardness rule of [`crate::params`] estimates. The reduced
//! relation lists the matrices' rows in full either way.
use crate::error::Result;
use crate::params::{N, Params};
use kafes_math::Poly;
use kafes_math::par::prelude::*;
#[cfg(test)]
use kafes_sampling::ShakePrg;
use kafes_sampling::ShakePrgLanes;
#[cfg(test)]
use rand::Rng;

/// Entries per stream.
pub const BLOCK: usize = 256;

/// The domains of the three matrices.
pub const DOMAIN_A: &[u8] = b"kafes-greyhound/v1/A";
/// The domain of $B$.
pub const DOMAIN_B: &[u8] = b"kafes-greyhound/v1/B";
/// The domain of $D$.
pub const DOMAIN_D: &[u8] = b"kafes-greyhound/v1/D";

/// Uniform residues modulo $q$ from a stream (module documentation), read one stream at a time:
/// the reference of [`fill_uniform_lanes`] in the tests.
#[cfg(test)]
fn fill_uniform(prg: &mut ShakePrg, q: u64, out: &mut [u64]) {
    let bits = 64 - (q - 1).leading_zeros();
    let width = bits.div_ceil(8) as usize;
    let mask = if bits == 64 {
        u64::MAX
    } else {
        (1u64 << bits) - 1
    };
    let mut buf = [0u8; 168 * 8];
    let mut pos = buf.len();
    for o in out.iter_mut() {
        loop {
            if pos + width > buf.len() {
                prg.fill_bytes(&mut buf);
                pos = 0;
            }
            let mut v = 0u64;
            for (i, byte) in buf[pos..pos + width].iter().enumerate() {
                v |= u64::from(*byte) << (8 * i);
            }
            pos += width;
            v &= mask;
            if v < q {
                *o = v;
                break;
            }
        }
    }
}

/// The streams that [`expand`] squeezes in lockstep ([`ShakePrgLanes`]), as many as the widest
/// Keccak kernel of `kafes-simd` takes at once.
const LANES: usize = 8;

/// The bytes that a stream gives at a time, eight blocks, as the expansion has read them since
/// version 0.1.0 (one stream at a time then, as the tests' `fill_uniform` reads it).
const BUFFER: usize = 168 * 8;

/// The `rows` $\times$ `cols` matrix of `domain` (module documentation). The streams of the blocks
/// are read eight at a time in lockstep, the groups in parallel, each block's entries those of
/// its own stream.
pub fn expand(seed: &[u8; 32], domain: &[u8], rows: usize, cols: usize, q: u64) -> Vec<Vec<Poly>> {
    let blocks = cols.div_ceil(BLOCK);
    let total = rows * blocks;
    let parts: Vec<Vec<Poly>> = (0..total.div_ceil(LANES))
        .into_par_iter()
        .flat_map_iter(|group| {
            // Stream index = row * blocks + block, the block's position in the matrix.
            let indices: Vec<u64> = (group * LANES..total.min((group + 1) * LANES))
                .map(|index| index as u64)
                .collect();
            let counts: Vec<usize> = indices
                .iter()
                .map(|index| BLOCK.min(cols - (*index as usize % blocks) * BLOCK) * N)
                .collect();
            fill_uniform_lanes(seed, domain, &indices, q, &counts)
                .into_iter()
                .map(|coeffs| {
                    coeffs
                        .as_chunks::<N>()
                        .0
                        .iter()
                        .map(|c| Poly(c.to_vec()))
                        .collect::<Vec<Poly>>()
                })
        })
        .collect();
    let mut out: Vec<Vec<Poly>> = (0..rows).map(|_| Vec::with_capacity(cols)).collect();
    for (index, part) in parts.into_iter().enumerate() {
        out[index / blocks].extend(part);
    }
    out
}

/// `fill_uniform` on the streams of `indices` at once: `counts[l]` residues from the stream of
/// `indices[l]`. The streams are squeezed in lockstep [`BUFFER`] bytes at a time, the bytes that
/// `fill_uniform` reads each time it refills its buffer, and each lane takes its candidates from
/// them as `fill_uniform` does, so the residues are those of `fill_uniform`. A lane that has
/// its residues ignores the later blocks.
fn fill_uniform_lanes(
    seed: &[u8; 32],
    domain: &[u8],
    indices: &[u64],
    q: u64,
    counts: &[usize],
) -> Vec<Vec<u64>> {
    let bits = 64 - (q - 1).leading_zeros();
    let width = bits.div_ceil(8) as usize;
    let mask = if bits == 64 {
        u64::MAX
    } else {
        (1u64 << bits) - 1
    };
    let lanes = indices.len();
    let mut streams = ShakePrgLanes::new(seed, domain, indices);
    let mut outs: Vec<Vec<u64>> = counts.iter().map(|c| Vec::with_capacity(*c)).collect();
    let mut blocks = vec![[0u8; ShakePrgLanes::BLOCK]; lanes];
    let mut buffers = vec![[0u8; BUFFER]; lanes];
    while outs.iter().zip(counts).any(|(o, c)| o.len() < *c) {
        for k in 0..BUFFER / ShakePrgLanes::BLOCK {
            streams.squeeze(&mut blocks);
            for (buffer, block) in buffers.iter_mut().zip(&blocks) {
                buffer[k * ShakePrgLanes::BLOCK..][..ShakePrgLanes::BLOCK].copy_from_slice(block);
            }
        }
        for ((out, count), buffer) in outs.iter_mut().zip(counts).zip(&buffers) {
            let mut pos = 0;
            while out.len() < *count && pos + width <= BUFFER {
                let mut v = 0u64;
                for (i, byte) in buffer[pos..pos + width].iter().enumerate() {
                    v |= u64::from(*byte) << (8 * i);
                }
                pos += width;
                v &= mask;
                if v < q {
                    out.push(v);
                }
            }
        }
    }
    outs
}

/// The three public matrices of a commitment.
#[derive(Clone, Debug)]
pub struct Key {
    /// $A$, $\kappa$ rows of $mf$ entries: the inner commitments $t_i = A \hat s_i$.
    pub a: Vec<Vec<Poly>>,
    /// $B$, $\kappa_1$ rows of $\kappa f_u n$ entries: the commitment $u_1 = B \hat t$.
    pub b: Vec<Vec<Poly>>,
    /// $D$, $\kappa_1$ rows of $f_u n$ entries: the evaluation commitment $u_2 = D \hat w$.
    pub d: Vec<Vec<Poly>>,
}

impl Key {
    /// The matrices of `params` from `seed`.
    ///
    /// # Errors
    /// None in practice: the signature leaves room for samplers that can fail.
    pub fn expand(params: &Params, seed: &[u8; 32]) -> Result<Self> {
        let q = params.q;
        Ok(Self {
            a: expand(seed, DOMAIN_A, params.kappa, params.z_len(), q),
            b: expand(seed, DOMAIN_B, params.kappa1, params.t_len(), q),
            d: expand(seed, DOMAIN_D, params.kappa1, params.w_len(), q),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The matrix from the streams read one by one ([`fill_uniform`]), as `expand` read them
    /// before the lanes: the reference of `expand`.
    fn expand_one_by_one(
        seed: &[u8; 32],
        domain: &[u8],
        rows: usize,
        cols: usize,
        q: u64,
    ) -> Vec<Vec<Poly>> {
        let blocks = cols.div_ceil(BLOCK);
        let mut out: Vec<Vec<Poly>> = (0..rows).map(|_| Vec::with_capacity(cols)).collect();
        for index in 0..rows * blocks {
            let (row, block) = (index / blocks, index % blocks);
            let count = BLOCK.min(cols - block * BLOCK);
            let mut prg = ShakePrg::new(seed, domain, index as u64);
            let mut coeffs = vec![0u64; count * N];
            fill_uniform(&mut prg, q, &mut coeffs);
            out[row].extend(coeffs.as_chunks::<N>().0.iter().map(|c| Poly(c.to_vec())));
        }
        out
    }

    /// The lanes give the matrices of the streams read one by one: for moduli of every candidate
    /// width (1 to 8 bytes, 5 among them, whose candidates do not fill the buffer), shapes with
    /// one block or several per row, groups of lanes full and not, and blocks of 1 to 256
    /// entries.
    #[test]
    fn lanes_expand_the_matrices_of_the_streams() {
        let moduli = [
            251u64,
            65_521,
            16_777_213,
            4_294_967_197,
            1_099_511_627_689,
            281_474_976_710_597,
            72_057_594_037_927_931,
            4_611_686_018_427_387_847,
        ];
        for q in moduli {
            for (rows, cols) in [(1, 1), (1, 300), (3, 256), (2, 513), (5, 77), (9, 40)] {
                assert_eq!(
                    expand(&[7u8; 32], DOMAIN_A, rows, cols, q),
                    expand_one_by_one(&[7u8; 32], DOMAIN_A, rows, cols, q),
                    "q {q}, {rows} x {cols}"
                );
            }
        }
    }

    #[test]
    fn blocks_are_independent_and_uniform_in_range() {
        let q = 4294967197u64;
        let whole = expand(&[1u8; 32], DOMAIN_A, 3, 600, q);
        assert_eq!(whole.len(), 3);
        assert!(whole.iter().all(|row| row.len() == 600));
        assert!(whole.iter().flatten().flat_map(|p| &p.0).all(|x| *x < q));
        // Each row's blocks come from their own streams, so a narrower matrix is a prefix of
        // each row's first block only when the block count agrees; rows differ.
        assert_ne!(whole[0][0], whole[1][0]);
        assert_ne!(whole[0][0], expand(&[1u8; 32], DOMAIN_B, 3, 600, q)[0][0]);
        // A 57-bit modulus rejects about a third of the candidates and stays in range.
        let q57 = 93266870910952069u64;
        let m = expand(&[2u8; 32], DOMAIN_D, 2, 300, q57);
        assert!(m.iter().flatten().flat_map(|p| &p.0).all(|x| *x < q57));
        let mean = m
            .iter()
            .flatten()
            .flat_map(|p| &p.0)
            .map(|x| *x as f64)
            .sum::<f64>()
            / (2.0 * 300.0 * 64.0);
        assert!((mean / q57 as f64 - 0.5).abs() < 0.01);
    }
}
