//! The tensor reduction (paper, Sections 3.7 and 5.2, Fig. 4 step 0) for one claim: Diamond and
//! Posen's Construction 3.1 over $E = \mathbb F_{q^4}$, $\kappa = 2$.
//!
//! **Statement.** A vector $f$ of $2^\ell$ residues and a claim $\tilde f(\mathbf r) = v$ with
//! $\mathbf r \in E^\ell$. The head variables are the two lowest, $\mathbf r = (\mathbf r_{head},
//! \mathbf r_{tail})$, and $\bar f(w) = \sum_{y < 4} f\[y + 4w\] \beta_y$ packs them into $E$
//! (`crate::commit::packed_field`).
//!
//! **Protocol.**
//! 1. The prover sends the column partials $S_y = f(y, \mathbf r_{tail}) = \sum_w f\[y + 4w\]
//!    \widetilde{eq}(\mathbf r_{tail}, w)$, $y < 4$, and the verifier checks $v = \sum_y
//!    \widetilde{eq}(y, \mathbf r_{head}) S_y$.
//! 2. With $S_y = \sum_u S_{u,y} \beta_u$, the rows are $\mathit{row}_u = \sum_y S_{u,y} \beta_y$,
//!    and with $\widetilde{eq}(\mathbf r_{tail}, w) = \sum_u A_u(w) \beta_u$ ($A_u(w) \in \mathbb
//!    F_q$) the true partials satisfy $\mathit{row}_u = \sum_w A_u(w) \bar f(w)$. The verifier
//!    draws $\eta \in E^2$, $\eta_u = \widetilde{eq}(u, \eta)$, and the parties run a degree-2
//!    sum-check (standard format) of $c_\eta = \sum_u \eta_u \mathit{row}_u = \sum_w A_\eta(w)
//!    \bar f(w)$, $A_\eta = \sum_u \eta_u A_u$, over the $\ell - 2$ tail variables, ending at
//!    $\rho$ with value $T$.
//! 3. The verifier computes $\theta = A_\eta(\rho)$ in $E \otimes_{\mathbb F_q} E$ ([`theta`]) and
//!    rejects $\theta = 0$. With one claim the paper's $\tilde v = \theta \bar f(\rho)$ is $T$
//!    itself, so it is not sent: the fold's scalar row checks $\theta \bar f(\rho) = T$ on the
//!    committed digits (Eq. (101)), which is where the final check of this sum-check happens.
//!
//! A false claim passes with probability at most $(\kappa + 2(\ell - \kappa))/|E|$, and an honest
//! prover meets $\theta = 0$ with probability at most $\ell/|E|$ (Theorem 5.1 with one claim).

use crate::error::VerifyError;
use crate::field::{self, DEGREE, E};
use crate::fs::Fs;
use crate::mle;
use crate::sumcheck::{self, Shape, Summand, Term};
use crate::{Error, Result};
use kafes_math::par::prelude::*;
use kafes_math::{Ext, Fqk};

/// $\kappa = \log_2 k$, the head variables.
pub(crate) const HEAD: usize = DEGREE.trailing_zeros() as usize;

/// The prover's messages of one tensor reduction.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct TensorProof {
    /// The column partials $S_y$, $y < 4$.
    pub(crate) partials: Vec<E>,
    /// The sum-check of $c_\eta$.
    pub(crate) sumcheck: sumcheck::Proof<DEGREE>,
}

/// What the reduction leaves: the point $\rho$, $\theta = A_\eta(\rho)$ and the value $T = \theta
/// \bar f(\rho)$.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Reduced {
    /// $\rho \in E^{\ell - 2}$.
    pub(crate) point: Vec<E>,
    /// $\theta$.
    pub(crate) theta: E,
    /// $T$.
    pub(crate) value: E,
}

/// $\eta_u = \widetilde{eq}(u, \eta)$ for $\eta$ drawn under the reduction's label.
fn batching(field: &Fqk<DEGREE>, fs: &mut Fs) -> Result<Vec<E>> {
    let eta = fs.field_challenges(b"akita/tensor/eta", field, HEAD)?;
    Ok(mle::eq_table(field, &eta))
}

/// $c_\eta = \sum_u \eta_u \mathit{row}_u$, $\mathit{row}_u$ with coordinate $y$ equal to
/// coordinate $u$ of $S_y$.
fn batched_rows(field: &Fqk<DEGREE>, etas: &[E], partials: &[E]) -> E {
    etas.iter().enumerate().fold(field.zero(), |acc, (u, eta)| {
        let row = Ext(core::array::from_fn(|y| partials[y].0[u]));
        field.add(&acc, &field.mul(eta, &row))
    })
}

/// $\sum_y \widetilde{eq}(y, \mathbf r_{head}) S_y$.
fn head_value(field: &Fqk<DEGREE>, head: &[E], partials: &[E]) -> E {
    mle::inner(field, &mle::eq_table(field, head), partials)
}

/// Runs the prover's side for the claim $\tilde f(\mathbf r) = v$ of the vector `f` (module
/// documentation). With `strict` off, a false claim is not refused: the prover moves $S_0$ so
/// that the column partials give $v$ and runs the sum-check on the true tables, as a cheating
/// prover would (for the tests).
///
/// # Errors
/// [`Error::Shape`] unless `f` has $2^\ell$ entries for $\ell$ = `point.len()` $\ge 2$,
/// [`Error::Protocol`] for a false claim (strict only) or $\theta = 0$, sampling errors.
pub(crate) fn prove(
    field: &Fqk<DEGREE>,
    fs: &mut Fs,
    f: &[u64],
    point: &[E],
    value: &E,
    strict: bool,
) -> Result<(TensorProof, Reduced)> {
    if point.len() < HEAD || f.len() != 1usize.checked_shl(point.len() as u32).unwrap_or(0) {
        return Err(Error::Shape(format!(
            "a tensor reduction of {} entries at a point of {} coordinates",
            f.len(),
            point.len()
        )));
    }
    let (head, tail) = point.split_at(HEAD);
    let eq = mle::eq_table(field, tail);
    let zq = field.zq();
    let mut partials: Vec<E> = (0..DEGREE)
        .map(|y| {
            eq.par_iter()
                .enumerate()
                .with_min_len(mle::PARALLEL_FROM)
                .map(|(w, e)| field::scale(e, zq.reduce(f[y + DEGREE * w])))
                .reduce(|| field.zero(), |a, b| field::add(&a, &b))
        })
        .collect();
    let true_value = head_value(field, head, &partials);
    if true_value != field.reduce(value) {
        if strict {
            return Err(Error::Protocol(
                "the claimed value is not the polynomial's at the point".into(),
            ));
        }
        let first = mle::eq_table(field, head)[0];
        let inverse = field
            .inv(&first)
            .ok_or_else(|| Error::Protocol("a head weight of zero".into()))?;
        let shift = field.mul(&field.sub(value, &true_value), &inverse);
        partials[0] = field.add(&partials[0], &shift);
    }
    fs.absorb(b"akita/tensor/partials", field, &partials);
    let etas = batching(field, fs)?;
    let claim = batched_rows(field, &etas, &partials);
    let weights: Vec<E> = eq
        .par_iter()
        .with_min_len(mle::PARALLEL_FROM)
        .map(|e| {
            etas.iter().zip(e.0).fold(field.zero(), |acc, (eta, a)| {
                field::add(&acc, &field::scale(eta, a))
            })
        })
        .collect();
    let bar = crate::commit::packed_field(f);
    let summand = Summand::new(
        vec![weights, bar],
        vec![Term {
            coefficient: field.one(),
            factors: vec![0, 1],
        }],
    )?;
    let shape = Shape::standard(tail.len(), 2);
    let (sumcheck, opening) = if strict {
        sumcheck::prove(field, fs, &shape, &claim, summand)?
    } else {
        sumcheck::prove_relaxed(field, fs, &shape, &claim, summand)?
    };
    let theta = opening.evaluations[0];
    if field.is_zero(&theta) {
        return Err(Error::Protocol(
            "the tensor factor vanishes at the point (an honest abort)".into(),
        ));
    }
    Ok((
        TensorProof { partials, sumcheck },
        Reduced {
            point: opening.reduction.point,
            theta,
            value: opening.reduction.value,
        },
    ))
}

/// Replays the reduction of the claim $\tilde f(\mathbf r) = v$ (module documentation).
///
/// # Errors
/// [`VerifyError::Malformed`] for a proof of the wrong shape, [`VerifyError::Check`] if the column
/// partials do not give $v$ or $\theta = 0$, and the errors of the sum-check.
pub(crate) fn verify(
    field: &Fqk<DEGREE>,
    fs: &mut Fs,
    point: &[E],
    value: &E,
    proof: &TensorProof,
) -> core::result::Result<Reduced, VerifyError> {
    if point.len() < HEAD {
        return Err(VerifyError::Malformed(
            "a point below two coordinates".into(),
        ));
    }
    if proof.partials.len() != DEGREE
        || !proof.partials.iter().all(|x| field::is_canonical(field, x))
    {
        return Err(VerifyError::Malformed(
            "four canonical column partials are expected".into(),
        ));
    }
    let (head, tail) = point.split_at(HEAD);
    if head_value(field, head, &proof.partials) != field.reduce(value) {
        return Err(VerifyError::Check(
            "the column partials do not give the claimed value".into(),
        ));
    }
    fs.absorb(b"akita/tensor/partials", field, &proof.partials);
    let etas = batching(field, fs)?;
    let claim = batched_rows(field, &etas, &proof.partials);
    let shape = Shape::standard(tail.len(), 2);
    let reduction = sumcheck::verify(field, fs, &shape, &claim, &proof.sumcheck)?;
    let theta = theta(field, &etas, tail, &reduction.point);
    if field.is_zero(&theta) {
        return Err(VerifyError::Check("the tensor factor vanishes".into()));
    }
    Ok(Reduced {
        point: reduction.point,
        theta,
        value: reduction.value,
    })
}

/// The $K \times K$ coordinates of `columns` with the two indices swapped.
fn transpose(columns: &[E; DEGREE]) -> [E; DEGREE] {
    core::array::from_fn(|u| Ext(core::array::from_fn(|i| columns[i].0[u])))
}

/// $\theta = A_\eta(\rho) = \sum_u \eta_u e_u$, where $\prod_j ((1 - r_j) \otimes (1 - \rho_j) + r_j
/// \otimes \rho_j) = \sum_u \beta_u \otimes e_u$ in $E \otimes_{\mathbb F_q} E$ (paper, Section
/// 3.7, after Diamond and Posen's Theorem 3.5): on Boolean $\rho = w$ the product is
/// $\widetilde{eq}(\mathbf r_{tail}, w) \otimes 1 = \sum_u \beta_u \otimes A_u(w)$, and both sides
/// are multilinear in $\rho$. An element $\sum_u \beta_u \otimes a_u$ is held by its rows
/// $(a_u)_u$, so that $x \otimes 1$ multiplies its columns and $1 \otimes y$ its rows. This is kafes-hachi's
/// `row_weights` (crate `kafes-hachi`, `src/partials.rs`), with the variables paired in the order
/// of the points, which is the same for either bit order.
pub(crate) fn theta(field: &Fqk<DEGREE>, etas: &[E], tail: &[E], rho: &[E]) -> E {
    let mut rows = [field.zero(); DEGREE];
    rows[0] = field.one();
    for (rj, pj) in tail.iter().zip(rho) {
        let columns = transpose(&rows);
        let high = columns.map(|c| field.mul(rj, &c));
        let low: [E; DEGREE] = core::array::from_fn(|v| field.sub(&columns[v], &high[v]));
        let (high, low) = (transpose(&high), transpose(&low));
        let one_minus = field.sub(&field.one(), pj);
        rows = core::array::from_fn(|u| {
            field.add(&field.mul(&low[u], &one_minus), &field.mul(&high[u], pj))
        });
    }
    etas.iter().zip(rows).fold(field.zero(), |acc, (eta, row)| {
        field.add(&acc, &field.mul(eta, &row))
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::p32;
    use kafes_sampling::ShakePrg;
    use kafes_sampling::uniform::uniform_mod_q;

    fn random(seed: u8, count: usize) -> Vec<u64> {
        let mut prg = ShakePrg::new(&[seed; 32], b"kafes-akita/test/tensor", 0);
        uniform_mod_q(&mut prg, crate::field::P32, count).unwrap()
    }

    fn points(field: &Fqk<DEGREE>, seed: u8, count: usize) -> Vec<E> {
        random(seed, count * DEGREE)
            .as_chunks::<DEGREE>()
            .0
            .iter()
            .map(|c| field.reduce(&Ext(*c)))
            .collect()
    }

    /// $\tilde f(\mathbf r)$ with the entries of $f$ in $\mathbb F_q$.
    fn evaluate(field: &Fqk<DEGREE>, f: &[u64], r: &[E]) -> E {
        let table: Vec<E> = f.iter().map(|x| field.from_base(*x)).collect();
        mle::evaluate(field, &table, r)
    }

    #[test]
    fn the_reduction_ends_on_theta_times_the_packed_polynomial() {
        let field = p32().unwrap();
        for ell in [2usize, 3, 5, 8] {
            let f = random(ell as u8, 1 << ell);
            let r = points(&field, 50 + ell as u8, ell);
            let v = evaluate(&field, &f, &r);
            let mut prover = Fs::new(&[1; 32]);
            let (proof, reduced) = prove(&field, &mut prover, &f, &r, &v, true).unwrap();
            let mut verifier = Fs::new(&[1; 32]);
            let replayed = verify(&field, &mut verifier, &r, &v, &proof).unwrap();
            assert_eq!(replayed, reduced, "ell = {ell}");
            assert_eq!(prover.digest(), verifier.digest());
            // T = theta * fbar(rho), the claim that the fold's scalar row checks.
            let bar = crate::commit::packed_field(&f);
            let at = mle::evaluate(&field, &bar, &reduced.point);
            assert_eq!(field.mul(&reduced.theta, &at), reduced.value, "ell = {ell}");
            // A wrong claim is refused by the prover and rejected by the verifier. A prover that
            // moves a column partial to pass its check ends on a value that is not theta times the
            // packed polynomial, which the fold's scalar row rejects.
            let wrong = field.add(&v, &field.one());
            assert!(prove(&field, &mut Fs::new(&[1; 32]), &f, &r, &wrong, true).is_err());
            assert!(verify(&field, &mut Fs::new(&[1; 32]), &r, &wrong, &proof).is_err());
            let (cheat, _) = prove(&field, &mut Fs::new(&[1; 32]), &f, &r, &wrong, false).unwrap();
            let replayed = verify(&field, &mut Fs::new(&[1; 32]), &r, &wrong, &cheat).unwrap();
            let at = mle::evaluate(&field, &bar, &replayed.point);
            assert_ne!(
                field.mul(&replayed.theta, &at),
                replayed.value,
                "ell = {ell}"
            );
        }
    }

    #[test]
    fn theta_is_the_extension_of_the_batched_coordinates() {
        let field = p32().unwrap();
        for m in [0usize, 1, 3, 6] {
            let tail = points(&field, 9 + m as u8, m);
            let rho = points(&field, 19 + m as u8, m);
            let etas = mle::eq_table(&field, &points(&field, 29, HEAD));
            let table: Vec<E> = mle::eq_table(&field, &tail)
                .iter()
                .map(|e| {
                    etas.iter().zip(e.0).fold(field.zero(), |acc, (eta, a)| {
                        field.add(&acc, &field.scale(eta, a))
                    })
                })
                .collect();
            assert_eq!(
                theta(&field, &etas, &tail, &rho),
                mle::evaluate(&field, &table, &rho),
                "m = {m}"
            );
        }
    }

    #[test]
    fn every_column_partial_is_bound() {
        let field = p32().unwrap();
        let f = random(7, 64);
        let r = points(&field, 8, 6);
        let v = evaluate(&field, &f, &r);
        let (proof, _) = prove(&field, &mut Fs::new(&[2; 32]), &f, &r, &v, true).unwrap();
        for y in 0..DEGREE {
            for c in 0..DEGREE {
                let mut bad = proof.clone();
                bad.partials[y].0[c] = (bad.partials[y].0[c] + 1) % field.modulus();
                assert!(
                    verify(&field, &mut Fs::new(&[2; 32]), &r, &v, &bad).is_err(),
                    "partial {y}, coordinate {c}"
                );
            }
        }
    }
}
