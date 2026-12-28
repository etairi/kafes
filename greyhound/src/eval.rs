//! The prover's evaluation proof before LaBRADOR (`polcom_eval`).
//!
//! For the point $x \in \mathbb Z_q$, with $\bar x = x^{64}$:
//!
//! - $w_i = \sum_{j < m} \bar x^j s_{im+j} \in \mathcal R_q$ for each column $i$ (the
//!   reference's $w^\top = a^\top [\mathbf s_0 | \cdots | \mathbf s_{n-1}]$), in digits
//!   $\hat w$, entry $i f_u + j$ digit $j$ of $w_i$, and $u_2 = D \hat w$;
//! - $y = f(x) = \sum_i \bar x^{mi} \mathrm{ct}(\sigma_{-1}(a) w_i)$ for $a = \sum_{l < 64} x^l
//!   X^l$, since $\mathrm{ct}(\sigma_{-1}(a) w) = \sum_l x^l w_l$;
//! - challenges $c_0, \dots, c_{n-1}$ of the level's set from the transcript of the parameters,
//!   the level, the seed of the public matrices, $u_1$, $x$, $y$, $u_2$ and the attempt number
//!   ([`transcript`]);
//! - the amortized opening $z = \sum_i c_i \hat{\mathbf s}_i \in \mathbb Z\[X\]/(X^{64} + 1)^{mf}$,
//!   exactly, in two digits $z = z_0 + 2^{b_u} z_1$;
//! - the witness $(z_0, z_1, \hat t, \hat w)$ and its squared norm $\beta^2$, which the proof
//!   states and the reduced relation takes as its bound (as the reference does).
//!
//! **Retries.** If $\beta$ fails the ranks ([`Params::check_norm`]), the prover takes the next
//! attempt number, which gives new challenges, up to [`ATTEMPTS`] attempts. The rule chose the
//! ranks for a bound on the expected norm of any polynomial ([`crate::params`]), and the probes of
//! structured polynomials in `docs/parameters.md` needed no retry. The soundness of the
//! amortization step loses at most 6 bits.
//!
//! **Deviations.** The reference computes $w_i$ and $z$ in its transform domain from the
//! transforms of $\hat{\mathbf s}_i$ that it keeps from the commitment (1.6 GB for degree
//! $2^{25}$); here $w_i$ is computed from the coefficients and $z$ by sparse products of the
//! challenges, without transforms. The reference decomposes $w_i$ from a representative in
//! $[0, q)$, so its top digit is not centred; here every decomposition starts from the centred
//! representative, as the reference does for $t_i$ and $z$. The reference orders $\hat w$ by
//! digit, then column ($jn + i$); here by column, then digit ($i f_u + j$), the order of $\hat t$
//! within a row, so that the amortization's coefficients $\gamma$ serve both. The reference
//! hashes the low 32 bits of $x$ and $y$ (and, at `LOGQ` other than 32, a buffer whose length
//! differs from what it writes); here $x$ and $y$ are absorbed whole into a framed transcript.
use crate::challenge::{Challenge, challenges};
use crate::commit::{Commitment, Opening, check_poly, digit_bound, to_polys};
use crate::digits::Digits;
use crate::encode::{pack, packed_len, unpack};
use crate::error::{Error, Result};
use crate::params::{ATTEMPTS, N, Params};
use crate::pcs::PublicParams;
use core::ops::Range;
use kafes_math::Poly;
use kafes_math::par::loops::*;
use kafes_simd::Vectorize;
use kafes_transcript::Transcript;

/// The domain of the transcript.
pub const TRANSCRIPT_DOMAIN: &[u8] = b"kafes-greyhound/v1";

/// The evaluation proof's own messages: $u_2 \in \mathcal R_q^{\kappa_1}$, the bound
/// $\beta^2$ of the reduced relation, and the attempt number of the challenges.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FrontProof {
    /// The $\kappa_1$ ring elements of $u_2 = D \hat w$.
    pub u2: Vec<Poly>,
    /// The squared norm of the witness, the bound of the reduced relation.
    pub norm_sq: u128,
    /// The attempt that gave the challenges, below [`ATTEMPTS`].
    pub attempt: u8,
}

impl FrontProof {
    /// $u_2$ [`crate::encode::pack`]ed, then $\beta^2$ as `LE128`, then the attempt number as one
    /// byte.
    pub fn to_bytes(&self, params: &Params) -> Vec<u8> {
        let mut out = Vec::new();
        pack(
            self.u2.iter().flat_map(|p| p.0.iter().copied()),
            params.residue_bits(),
            &mut out,
        );
        out.extend_from_slice(&self.norm_sq.to_le_bytes());
        out.push(self.attempt);
        out
    }

    /// The length of [`FrontProof::to_bytes`].
    pub fn encoded_len(params: &Params) -> usize {
        packed_len(params.kappa1 * N, params.residue_bits()) + 17
    }

    /// $u_2$'s shape: $\kappa_1$ ring elements of 64 residues below $q$, and an attempt number
    /// below [`ATTEMPTS`], as [`FrontProof::from_bytes`] returns them (checked where a proof is
    /// taken, since its fields are public).
    pub(crate) fn check(&self, params: &Params) -> Result<()> {
        if self.attempt >= ATTEMPTS {
            return Err(Error::Shape("an attempt number of 64 or more"));
        }
        crate::commit::check_elements(
            params,
            &self.u2,
            params.kappa1,
            "u2 must have kappa1 ring elements of 64 residues below q",
        )
    }

    /// The proof of [`FrontProof::to_bytes`].
    ///
    /// # Errors
    /// [`Error::Encoding`] for a wrong length, a residue of $q$ or more, or an attempt number of
    /// [`ATTEMPTS`] or more.
    pub fn from_bytes(params: &Params, bytes: &[u8]) -> Result<Self> {
        if bytes.len() != Self::encoded_len(params) {
            return Err(Error::Encoding);
        }
        let (rest, attempt) = bytes.split_at(bytes.len() - 1);
        let attempt = attempt[0];
        if attempt >= ATTEMPTS {
            return Err(Error::Encoding);
        }
        let (residues, norm) = rest.split_at(rest.len() - 16);
        let values = unpack(residues, params.residue_bits(), params.kappa1 * N, params.q)?;
        Ok(Self {
            u2: values
                .as_chunks::<N>()
                .0
                .iter()
                .map(|c| Poly(c.to_vec()))
                .collect(),
            norm_sq: u128::from_le_bytes(norm.try_into().expect("16 bytes")),
            attempt,
        })
    }
}

/// The witness of the reduced relation: $z_0, z_1$ ($mf$ polynomials each), $\hat t$ ($\kappa
/// f_u n$) and $\hat w$ ($f_u n$), each as its centred coefficients, polynomial by polynomial.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FrontWitness {
    /// $z_0$, $z_1$, $\hat t$ and $\hat w$.
    pub vectors: [Vec<i64>; 4],
}

impl FrontWitness {
    /// $\sum_i \Vert v_i \Vert^2$.
    pub fn norm_sq(&self) -> u128 {
        self.vectors
            .iter()
            .flatten()
            .map(|x| {
                let a = u128::from(x.unsigned_abs());
                a * a
            })
            .sum()
    }
}

/// Everything the prover's front end produces.
#[derive(Clone, Debug)]
pub struct FrontEnd {
    /// $y = f(x)$.
    pub y: u64,
    /// $u_2$ and $\beta^2$.
    pub proof: FrontProof,
    /// The witness of the reduced relation.
    pub witness: FrontWitness,
    /// The challenges $c_0, \dots, c_{n-1}$.
    pub challenges: Vec<Challenge>,
    /// The transcript after $\beta^2$, whose digest binds the LaBRADOR proof to it.
    pub transcript: Transcript,
}

/// The transcript of the statement: the parameters, the level, the seed, $u_1$, $x$, $y$ and
/// $u_2$.
///
/// # Panics
/// With debug assertions, if a coefficient of $u_1$ or $u_2$ has more bits than $q - 1$: the
/// callers check commitments and proofs first ([`crate::verify`], [`prove_front`],
/// [`crate::Relation::new`]).
pub fn statement_transcript(
    pp: &PublicParams,
    com: &Commitment,
    x: u64,
    y: u64,
    u2: &[Poly],
) -> Transcript {
    let p = pp.params();
    let mut t = Transcript::new(TRANSCRIPT_DOMAIN);
    t.append_message(b"params", &p.to_bytes());
    t.append_message(b"security", &pp.security().to_bytes());
    t.append_message(b"seed", pp.seed());
    t.append_message(b"u1", &com.to_bytes(p));
    t.append_u64(b"x", x);
    t.append_u64(b"y", y);
    let mut bytes = Vec::new();
    pack(
        u2.iter().flat_map(|p| p.0.iter().copied()),
        p.residue_bits(),
        &mut bytes,
    );
    t.append_message(b"u2", &bytes);
    t
}

/// The challenges of attempt `attempt` from the transcript of the statement: the attempt
/// number ([`Transcript::append_attempt`]), the challenge seed, and $c_0, \dots, c_{n-1}$ of the
/// level's set.
pub fn attempt_challenges(
    pp: &PublicParams,
    statement: &Transcript,
    attempt: u8,
) -> (Transcript, Vec<Challenge>) {
    let mut t = statement.clone();
    t.append_attempt(u64::from(attempt));
    let seed = t.challenge_seed(b"challenges");
    let cs = challenges(&pp.security().challenges, &seed, pp.params().n);
    (t, cs)
}

/// The transcript up to the challenges of attempt `attempt`, and the challenges:
/// [`statement_transcript`], then [`attempt_challenges`].
///
/// # Panics
/// As [`statement_transcript`].
pub fn transcript(
    pp: &PublicParams,
    com: &Commitment,
    x: u64,
    y: u64,
    u2: &[Poly],
    attempt: u8,
) -> (Transcript, Vec<Challenge>) {
    attempt_challenges(pp, &statement_transcript(pp, com, x, y, u2), attempt)
}

/// The transcript's last message, $\beta^2$, before the LaBRADOR proof.
pub fn absorb_norm(t: &mut Transcript, norm_sq: u128) {
    t.append_message(b"norm", &norm_sq.to_le_bytes());
}

/// How many products of residues below $q$ a `u128` sum takes before it could overflow.
fn lazy_terms(q: u64) -> usize {
    let square = u128::from(q - 1) * u128::from(q - 1);
    ((u128::MAX / square.max(1)).min(1 << 30) as usize).max(1)
}

/// $w_i$ for each column: coefficient-wise $\sum_j \bar x^j s_{im+j} \bmod q$, summed in `u128`
/// and reduced whenever the sum could overflow.
fn evaluations(pp: &PublicParams, poly: &[u64], xpow: &[u64]) -> Vec<Vec<u64>> {
    let p = pp.params();
    let every = lazy_terms(p.q);
    let zq = pp.ring().zq();
    (0..p.n)
        .into_par_iter()
        .map(|i| {
            let mut acc = [0u128; N];
            let mut out = [0u64; N];
            let mut pending = 0;
            for (j, xj) in xpow.iter().enumerate() {
                let idx = i * p.m + j;
                if idx >= p.len {
                    break;
                }
                let s = &poly[idx * N..(idx + 1) * N];
                for (a, c) in acc.iter_mut().zip(s) {
                    *a += u128::from(*xj) * u128::from(*c);
                }
                pending += 1;
                if pending == every {
                    for (a, o) in acc.iter_mut().zip(out.iter_mut()) {
                        *o = zq.add(*o, zq.reduce_u128(*a));
                        *a = 0;
                    }
                    pending = 0;
                }
            }
            for (a, o) in acc.iter().zip(out.iter_mut()) {
                *o = zq.add(*o, zq.reduce_u128(*a));
            }
            out.to_vec()
        })
        .collect()
}

/// Rows of the polynomial's columns that one task of [`amortize`] takes.
const AMORTIZE_ROWS: usize = 16;

/// The positions of a challenge's coefficients by value: those of $+1$, $-1$, $+2$, $-2$, $+3$ and
/// $-3$, in this order, or `None` for a coefficient of another value (which no challenge set
/// has).
fn grouped_terms(c: &Challenge) -> Option<[Vec<usize>; 6]> {
    let mut groups: [Vec<usize>; 6] = Default::default();
    for (pos, v) in c.coeffs.iter().enumerate() {
        let group = match *v {
            0 => continue,
            1 => 0,
            -1 => 1,
            2 => 2,
            -2 => 3,
            3 => 4,
            -3 => 5,
            _ => return None,
        };
        groups[group].push(pos);
    }
    Some(groups)
}

/// The rows `rows` of every digit of the amortized opening ([`amortize`]), as a computation of
/// [`kafes_simd::vectorize`]: digit $k$ of row $j$ at $((j - j_0) f + k) \cdot 64$ of `out`.
struct AmortizedRows<'a> {
    poly: &'a [u64],
    terms: &'a [[Vec<usize>; 6]],
    digits: Digits,
    q: u64,
    m: usize,
    f: usize,
    rows: Range<usize>,
    out: &'a mut [i32],
}

impl Vectorize for AmortizedRows<'_> {
    type Output = ();

    #[inline(always)]
    fn run(self) {
        let (q, half) = (self.q, self.q / 2);
        let len = self.poly.len() / N;
        // The digits of one row of one column, negated in the first half: the term X^pos of a
        // challenge adds the window from 64 - pos on (module documentation of `amortize`).
        let mut window = [0i32; 2 * N];
        for (t, j) in self.rows.clone().enumerate() {
            for k in 0..self.f {
                // The sums of the terms of absolute value 1, 2 and 3.
                let mut sums = [[0i32; N]; 3];
                for (i, groups) in self.terms.iter().enumerate() {
                    let index = i * self.m + j;
                    if index >= len {
                        // The later columns end before this row.
                        break;
                    }
                    for (c, x) in self.poly[index * N..(index + 1) * N].iter().enumerate() {
                        let centred = if *x > half {
                            *x as i64 - q as i64
                        } else {
                            *x as i64
                        };
                        let digit = self.digits.digit(centred, k) as i32;
                        window[N + c] = digit;
                        window[c] = -digit;
                    }
                    for (g, sum) in sums.iter_mut().enumerate() {
                        for &pos in &groups[2 * g] {
                            for (a, w) in sum.iter_mut().zip(&window[N - pos..2 * N - pos]) {
                                *a += *w;
                            }
                        }
                        for &pos in &groups[2 * g + 1] {
                            for (a, w) in sum.iter_mut().zip(&window[N - pos..2 * N - pos]) {
                                *a -= *w;
                            }
                        }
                    }
                }
                let out = &mut self.out[(t * self.f + k) * N..][..N];
                for (c, o) in out.iter_mut().enumerate() {
                    *o = sums[0][c] + 2 * sums[1][c] + 3 * sums[2][c];
                }
            }
        }
    }
}

/// The amortized opening $z = \sum_i c_i \hat{\mathbf s}_i$ over the integers, entry $km + j$ at
/// `z[(k m + j) * 64..]`, in `i32` when $n \Vert c \Vert_1 \max |\hat s|$ fits it (else
/// [`amortize_reference`]). A task takes [`AMORTIZE_ROWS`] rows $j$, and for each row and digit
/// $k$ keeps three sums of 64 coefficients, of the challenges' terms of absolute value 1, 2 and
/// 3, while it runs through the columns: the digits $d$ of row $j$ of column $i$ are written
/// after their negations, $(-d, d)$, so that the product by $X^{p}$ (negacyclic) is the window of
/// 64 words from $64 - p$ on, and each term $\pm X^p$ of $c_i$ adds or subtracts one window, in
/// loops without multiplications that [`kafes_simd::vectorize`] compiles for the processor's
/// widest vectors. The sums, $s_1 + 2 s_2 + 3 s_3$, are those of [`amortize_reference`].
fn amortize(pp: &PublicParams, poly: &[u64], cs: &[Challenge]) -> Result<Vec<i64>> {
    let p = pp.params();
    let l1 = cs.iter().map(Challenge::l1_norm).max().unwrap_or(0);
    let bound = u128::from(l1) * p.n as u128 * u128::from(digit_bound(p.q, p.b, p.f));
    let Some(terms) = cs.iter().map(grouped_terms).collect::<Option<Vec<_>>>() else {
        return amortize_reference(pp, p, poly, cs);
    };
    if bound >= i32::MAX as u128 {
        return amortize_reference(pp, p, poly, cs);
    }
    let (m, f) = (p.m, p.f);
    let digits = Digits::new(p.b, f);
    const R: usize = AMORTIZE_ROWS;
    let chunks: Vec<Vec<i32>> = (0..m.div_ceil(R))
        .into_par_iter()
        .map(|chunk| {
            let rows = chunk * R..m.min((chunk + 1) * R);
            let mut out = vec![0i32; rows.len() * f * N];
            kafes_simd::vectorize(AmortizedRows {
                poly,
                terms: &terms,
                digits,
                q: p.q,
                m,
                f,
                rows,
                out: &mut out,
            });
            out
        })
        .collect();
    let mut z = vec![0i64; p.z_len() * N];
    for (chunk, out) in chunks.iter().enumerate() {
        for (t, row) in out.chunks_exact(f * N).enumerate() {
            let j = chunk * R + t;
            for (k, digit) in row.as_chunks::<N>().0.iter().enumerate() {
                let to = (k * m + j) * N;
                for (z, x) in z[to..to + N].iter_mut().zip(digit) {
                    *z = i64::from(*x);
                }
            }
        }
    }
    Ok(z)
}

/// [`amortize`] in `i64`, one sparse product per polynomial (the test oracle, and the path for
/// sums beyond `i32`).
fn amortize_reference(
    pp: &PublicParams,
    p: &Params,
    poly: &[u64],
    cs: &[Challenge],
) -> Result<Vec<i64>> {
    let ring = pp.ring();
    let zq = ring.zq();
    let (m, f) = (p.m, p.f);
    let digits = Digits::new(p.b, f);
    let sparse: Vec<_> = cs
        .iter()
        .map(|c| ring.sparse(&c.to_i64()))
        .collect::<core::result::Result<_, _>>()?;
    const ROWS: usize = 8;
    let chunks: Vec<Vec<i64>> = (0..m.div_ceil(ROWS))
        .into_par_iter()
        .map(|chunk| {
            let rows = ROWS.min(m - chunk * ROWS);
            // Digit k of row j of the chunk at (k rows + j) 64.
            let mut acc = vec![0i64; f * rows * N];
            let (mut centred, mut digit) = ([0i64; N], [0i64; N]);
            for (i, c) in sparse.iter().enumerate() {
                for j in 0..rows {
                    let idx = i * m + chunk * ROWS + j;
                    if idx >= p.len {
                        break;
                    }
                    for (o, x) in centred.iter_mut().zip(&poly[idx * N..(idx + 1) * N]) {
                        *o = zq.to_centered(*x);
                    }
                    for k in 0..f {
                        for (o, x) in digit.iter_mut().zip(&centred) {
                            *o = digits.digit(*x, k);
                        }
                        let at = (k * rows + j) * N;
                        ring.add_sparse_product_signed(&mut acc[at..at + N], c, &digit)?;
                    }
                }
            }
            Ok(acc)
        })
        .collect::<Result<_>>()?;
    let mut z = vec![0i64; p.z_len() * N];
    for (chunk, acc) in chunks.iter().enumerate() {
        let rows = ROWS.min(m - chunk * ROWS);
        for k in 0..f {
            for j in 0..rows {
                let from = (k * rows + j) * N;
                let to = (k * m + chunk * ROWS + j) * N;
                z[to..to + N].copy_from_slice(&acc[from..from + N]);
            }
        }
    }
    Ok(z)
}

/// The prover's front end for the point `x` (a residue below $q$): $y$, $u_2$, the challenges,
/// the witness and its norm, retrying while the norm fails the ranks (module documentation).
///
/// # Errors
/// [`Error::Shape`] for a polynomial, point, opening or commitment out of range,
/// [`Error::Parameter`] if the norm fails the ranks in all [`ATTEMPTS`] attempts, and arithmetic
/// errors.
pub fn prove_front(
    pp: &PublicParams,
    com: &Commitment,
    opening: &Opening,
    poly: &[u64],
    x: u64,
) -> Result<FrontEnd> {
    prove_front_attempts(pp, com, opening, poly, x, 0..ATTEMPTS)
}

/// [`prove_front`] over the attempts `attempts` (the tests start later than 0).
pub(crate) fn prove_front_attempts(
    pp: &PublicParams,
    com: &Commitment,
    opening: &Opening,
    poly: &[u64],
    x: u64,
    attempts: core::ops::Range<u8>,
) -> Result<FrontEnd> {
    let p = pp.params();
    check_poly(p, poly)?;
    com.check(p)?;
    if x >= p.q || opening.t_hat.len() != p.t_len() * N {
        return Err(Error::Shape("point or opening of the wrong size"));
    }
    let ring = pp.ring();
    let zq = ring.zq();
    let xbar = zq.pow(x, N as u64);
    let mut xpow = Vec::with_capacity(p.m);
    let mut acc = 1u64;
    for _ in 0..p.m {
        xpow.push(acc);
        acc = zq.mul(acc, xbar);
    }
    let w = evaluations(pp, poly, &xpow);
    // y = sum_i xbar^(m i) sum_l x^l w_i[l].
    let mut xl = [0u64; N];
    let mut acc = 1u64;
    for v in xl.iter_mut() {
        *v = acc;
        acc = zq.mul(acc, x);
    }
    let xbar_m = zq.pow(xbar, p.m as u64);
    let mut y = 0u64;
    let mut scale = 1u64;
    for wi in &w {
        let ct = wi
            .iter()
            .zip(&xl)
            .fold(0u64, |s, (a, b)| zq.add(s, zq.mul(*a, *b)));
        y = zq.add(y, zq.mul(scale, ct));
        scale = zq.mul(scale, xbar_m);
    }
    // w-hat: digit j of w_i at i f_u + j.
    let (fu, bu) = (p.fu, p.bu);
    let wdigits = Digits::new(bu, fu);
    let mut w_hat = vec![0i64; p.w_len() * N];
    for (i, wi) in w.iter().enumerate() {
        for (c, v) in wi.iter().enumerate() {
            let centred = zq.to_centered(*v);
            for j in 0..fu {
                w_hat[(i * fu + j) * N + c] = wdigits.digit(centred, j);
            }
        }
    }
    let u2 = ring.mat_vec_short(
        &pp.key().d,
        &to_polys(ring, &w_hat),
        digit_bound(p.q, bu, fu),
    )?;
    let statement = statement_transcript(pp, com, x, y, &u2);
    let zdigits = Digits::new(bu, 2);
    for attempt in attempts {
        let (mut transcript, cs) = attempt_challenges(pp, &statement, attempt);
        // z = z0 + 2^bu z1.
        let z = amortize(pp, poly, &cs)?;
        let z0: Vec<i64> = z.par_iter().map(|v| zdigits.digit(*v, 0)).collect();
        let z1: Vec<i64> = z.par_iter().map(|v| zdigits.digit(*v, 1)).collect();
        let witness = FrontWitness {
            vectors: [z0, z1, opening.t_hat.clone(), w_hat.clone()],
        };
        let norm_sq = witness.norm_sq();
        if p.check_norm(norm_sq, pp.security()).is_err() {
            continue;
        }
        absorb_norm(&mut transcript, norm_sq);
        return Ok(FrontEnd {
            y,
            proof: FrontProof {
                u2,
                norm_sq,
                attempt,
            },
            witness,
            challenges: cs,
            transcript,
        });
    }
    Err(Error::Parameter(
        "the witness norm fails the ranks in every attempt",
    ))
}

/// $f(x)$ by Horner's rule, for tests and callers: the polynomial of [`crate::commit::commit`].
///
/// # Errors
/// [`Error::Shape`] for a coefficient or point of $q$ or more.
pub fn evaluate(q: u64, poly: &[u64], x: u64) -> Result<u64> {
    let zq = kafes_math::Zq::new(q)?;
    if x >= q || poly.iter().any(|c| *c >= q) {
        return Err(Error::Shape(
            "coefficients and point must be residues below q",
        ));
    }
    Ok(poly
        .iter()
        .rev()
        .fold(0u64, |acc, c| zq.add(zq.mul(acc, x), *c)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::params::Security;
    use kafes_sampling::ShakePrg;
    use rand::Rng;

    /// The windowed `i32` sums are the sparse products, for columns of any length (a partial
    /// last column, $m$ not a multiple of the task's rows), both moduli and both challenge sets
    /// (terms of absolute value up to 2, and up to 3).
    #[test]
    fn windowed_amortization_is_the_sparse_products() {
        for (q, len, security) in [
            (4294967197u64, 300usize, Security::bits100()),
            (4294967197, 1, Security::bits100()),
            (4294967197, 4096 + 17, Security::bits128()),
            (93266870910952069, 700, Security::bits100()),
            (93266870910952069, 700, Security::bits128()),
        ] {
            let pp = PublicParams::new(len, q, security, [5u8; 32]).unwrap();
            let p = *pp.params();
            let mut prg = ShakePrg::new(&[6u8; 32], b"poly", len as u64);
            let poly: Vec<u64> = (0..len * N).map(|_| prg.next_u64() % q).collect();
            let cs: Vec<Challenge> = (0..p.n as u64)
                .map(|i| Challenge::sample(&pp.security().challenges, &[7; 32], i))
                .collect();
            let fast = amortize(&pp, &poly, &cs).unwrap();
            let reference = amortize_reference(&pp, &p, &poly, &cs).unwrap();
            assert_eq!(fast, reference, "q {q} len {len} m {}", p.m);
        }
    }

    /// A proof whose challenges come from a later attempt verifies: the verifier takes the
    /// attempt number from the proof. And when the ranks are too small for every attempt, the
    /// prover fails instead of making a proof that the verifier rejects.
    #[test]
    fn later_attempts_verify_and_exhausted_attempts_fail() {
        let q = 4294967197u64;
        let pp = PublicParams::new(64, q, Security::bits100(), [5u8; 32]).unwrap();
        let pk = pp.prover_key().unwrap();
        let poly: Vec<u64> = (0..64 * 64u64).map(|i| (i * i + 7) % q).collect();
        let (com, opening) = crate::commit(&pp, &pk, &poly).unwrap();
        let front = prove_front_attempts(&pp, &com, &opening, &poly, 43, 5..ATTEMPTS).unwrap();
        assert_eq!(front.proof.attempt, 5);
        let labrador = crate::pcs::prove_labrador(&pp, &com, 43, &front).unwrap();
        let proof = crate::Proof {
            front: front.proof.clone(),
            labrador,
        };
        crate::verify(&pp, &com, 43, front.y, &proof).unwrap();
        let mut other = proof.clone();
        other.front.attempt = 6;
        assert!(crate::verify(&pp, &com, 43, front.y, &other).is_err());
        other.front.attempt = ATTEMPTS;
        assert!(matches!(
            crate::verify(&pp, &com, 43, front.y, &other),
            Err(Error::Shape(_))
        ));
        // Ranks of 1: no attempt passes.
        let mut small = *pp.params();
        small.kappa = 1;
        small.kappa1 = 1;
        let pp = PublicParams::with_params(small, Security::bits100(), [5u8; 32]).unwrap();
        let pk = pp.prover_key().unwrap();
        let (com, opening) = crate::commit(&pp, &pk, &poly).unwrap();
        assert!(matches!(
            prove_front(&pp, &com, &opening, &poly, 43),
            Err(Error::Parameter(_))
        ));
    }
}
