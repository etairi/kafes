//! The sums of [`crate::block_products`]: rows of 32-bit words times vectors of them, lane by lane
//! and block by block, added into 64-bit sums. The portable loop here is the reference, and the
//! kernels of `blocks_x86` (AVX-512F, AVX2) and `blocks_arm` (NEON) return the same sums, which
//! the tests compare: each product of two words is exact in 64 bits, and the sums wrap modulo
//! $2^{64}$ in every order alike.

/// The operands of [`crate::block_products`]: the blocks of eight words of `rows` rows of `a` and
/// of `vectors` vectors of `y`, for `coefficients` coefficients, `blocks` blocks each. Block $b$ of
/// coefficient $j$ of row $r$ is `a[r * a_row + j * a_coefficient + b]`, and that of vector $v$
/// is `y[v * y_vector + j * y_coefficient + b]`, so the blocks of one coefficient of one row or
/// vector are consecutive, and the strides place the rest.
#[derive(Clone, Copy, Debug)]
pub struct BlockProducts<'a> {
    /// The rows' blocks.
    pub a: &'a [[i32; 8]],
    /// The distance from one row to the next in `a`, in blocks.
    pub a_row: usize,
    /// The distance from one coefficient to the next in `a`, in blocks.
    pub a_coefficient: usize,
    /// The vectors' blocks.
    pub y: &'a [[i32; 8]],
    /// The distance from one vector to the next in `y`, in blocks.
    pub y_vector: usize,
    /// The distance from one coefficient to the next in `y`, in blocks.
    pub y_coefficient: usize,
    /// The number of rows.
    pub rows: usize,
    /// The number of vectors.
    pub vectors: usize,
    /// The number of coefficients.
    pub coefficients: usize,
    /// The blocks summed per coefficient.
    pub blocks: usize,
}

/// The last index of block `blocks - 1` of the last coefficient of the last of `count` rows or
/// vectors, plus one, or `None` on overflow.
fn reach(
    count: usize,
    step: usize,
    coefficients: usize,
    stride: usize,
    blocks: usize,
) -> Option<usize> {
    (count - 1)
        .checked_mul(step)?
        .checked_add((coefficients - 1).checked_mul(stride)?)?
        .checked_add(blocks)
}

impl BlockProducts<'_> {
    /// Whether there is nothing to sum.
    pub(crate) fn is_empty(&self) -> bool {
        self.rows == 0 || self.vectors == 0 || self.coefficients == 0 || self.blocks == 0
    }

    /// Panics unless every block that the products read lies in `a` or `y` and `sums` has one sum
    /// per row, vector and coefficient: the kernels read and write within these bounds only.
    pub(crate) fn check(&self, sums: usize) {
        let need = self
            .rows
            .checked_mul(self.vectors)
            .and_then(|x| x.checked_mul(self.coefficients));
        assert!(
            need.is_some_and(|need| need <= sums),
            "block_products: one sum per row, vector and coefficient"
        );
        if self.is_empty() {
            return;
        }
        let a = reach(
            self.rows,
            self.a_row,
            self.coefficients,
            self.a_coefficient,
            self.blocks,
        );
        let y = reach(
            self.vectors,
            self.y_vector,
            self.coefficients,
            self.y_coefficient,
            self.blocks,
        );
        assert!(
            a.is_some_and(|a| a <= self.a.len()),
            "block_products: the rows' blocks lie in `a`"
        );
        assert!(
            y.is_some_and(|y| y <= self.y.len()),
            "block_products: the vectors' blocks lie in `y`"
        );
    }
}

/// The portable loop of [`crate::block_products`].
pub(crate) fn portable(p: &BlockProducts, sums: &mut [[i64; 8]]) {
    if p.is_empty() {
        return;
    }
    for r in 0..p.rows {
        for v in 0..p.vectors {
            for j in 0..p.coefficients {
                let s = &mut sums[(r * p.vectors + v) * p.coefficients + j];
                let a = &p.a[r * p.a_row + j * p.a_coefficient..][..p.blocks];
                let y = &p.y[v * p.y_vector + j * p.y_coefficient..][..p.blocks];
                for (x, z) in a.iter().zip(y) {
                    for ((s, x), z) in s.iter_mut().zip(x).zip(z) {
                        *s = s.wrapping_add(i64::from(*x) * i64::from(*z));
                    }
                }
            }
        }
    }
}
