//! A sum-check engine over $E$ for sums over the Boolean hypercube of products of multilinear
//! tables (paper, Section 3.4 with Fig. 2, Section 3.5 and Table 4), in the paper's little-endian
//! variable order: round $j$ binds variable $j$, bit $j$ of the address (`crate::mle`).
//!
//! **Summands** ([`Summand`]). A summand is $p(\mathbf x) = \sum_t c_t \prod_{i \in S_t}
//! f_i(\mathbf x)$ for multilinear tables $f_i$ of $2^\mu$ values each, coefficients $c_t \in E$
//! and lists $S_t$ of table indices (an index may repeat, and an empty list is the constant
//! $c_t$). Its degree is $\max_t |S_t|$.
//!
//! **Formats** ([`Shape`]). Round $j$ (from $0$) sends one polynomial in variable $j$, with one
//! coefficient left out that the verifier recovers from its running claim $T_j$, $T_0 = T$:
//! - *standard* (Fig. 2): the claim is $T = \sum_{\mathbf x \in \lbrace 0,1 \rbrace^\mu}
//!   p(\mathbf x)$ with $\deg p \le \ell$. Round $j$ sends $s_j(X) = \sum_{\mathbf y}
//!   p(r_0, \dots, r_{j-1}, X, \mathbf y)$ of degree $\ell$ without its linear coefficient, as
//!   $(s_{j,0}, s_{j,2}, \dots, s_{j,\ell})$, so $\ell$ elements. The verifier recovers $s_{j,1} =
//!   T_j - 2 s_{j,0} - \sum_{i \ge 2} s_{j,i}$ from $T_j = s_j(0) + s_j(1)$ and sets $T_{j+1} =
//!   s_j(r_j)$.
//! - *equality-factored* (Section 3.5): the claim is $T = \sum_{\mathbf x}
//!   \widetilde{eq}(\tau, \mathbf x)\, p(\mathbf x)$ for a point $\tau \in E^\mu$ that the verifier
//!   knows, with $\deg p \le \ell - 1$. Round $j$ sends $q_j(X) = \sum_{\mathbf y}
//!   \widetilde{eq}(\tau_{>j}, \mathbf y)\, p(r_0, \dots, r_{j-1}, X, \mathbf y)$ of degree $\ell -
//!   1$ without its constant coefficient, as $(q_{j,1}, \dots, q_{j,\ell-1})$, so $\ell - 1$
//!   elements. The verifier recovers $q_{j,0} = T_j - \tau_j \sum_{i \ge 1} q_{j,i}$ from $T_j =
//!   (1 - \tau_j) q_j(0) + \tau_j q_j(1)$ and sets $T_{j+1} = q_j(r_j)$. The factor
//!   $\widetilde{eq}(\tau_j, r_j)$ of each bound variable leaves the running claim as the variable
//!   is bound, the paper's normalized form.
//!
//! The paper's Table 4 runs the standard format at degrees 2 (the tensor reduction and the setup
//! product), 3 (the fused relation) and 5 (the last range stage with a norm route), and the
//! equality-factored format at degrees 3 and 5 (the range product stages). This engine takes any
//! degree from 1 to [`MAX_DEGREE`].
//!
//! **Reduction** ([`Reduction`]). After $\mu$ rounds, at the point $\mathbf r = (r_0, \dots,
//! r_{\mu-1})$ of the challenges, the claim is reduced to $p(\mathbf r) = T_\mu$ in both formats
//! (in the equality-factored one the whole summand at $\mathbf r$ is $\widetilde{eq}(\tau,
//! \mathbf r)\, p(\mathbf r)$, and the rounds removed that factor). If $T$ is false, a prover
//! passes this final check with probability at most $\mu \ell / |E|$ over the challenges (Theorem
//! 3.3). The prover also returns $f_i(\mathbf r)$ for every table ([`Opening`]), the claims that a
//! caller passes on. The verifier returns the point and $T_\mu$, and the caller checks $p(\mathbf
//! r) = T_\mu$ from table values that it computes or receives ([`combine`]).
//!
//! **Transcript** ([`Hooks`]). Before the first round both sides absorb the shape (rounds, degree,
//! format) and the claim. Each round's message is absorbed before its challenge is drawn.
//!
//! **Prover's cost.** Round $j$ evaluates every table on each pair $(2y, 2y + 1)$ at the nodes $t =
//! 0, 1, \dots$ of its round polynomial by additions, sums the products of each term over the pairs
//! on Rayon's threads (field sums do not depend on their order, so the messages do not depend on
//! the number of threads), interpolates once and binds every table: $O(2^\mu)$ operations per table
//! and per factor of a term, times the degree. A summand with structure computes its rounds
//! itself ([`Rounds`]): the fused relation sum-check (`crate::fold`) and the stages of the range
//! check (`crate::range`) do, and their round polynomials are the same polynomials, so the
//! messages are the same.

use crate::error::VerifyError;
use crate::field::{self, DEGREE, E};
use crate::mle::{self, PARALLEL_FROM};
use crate::{Error, Result};
use kafes_math::fqk::LazySum;
use kafes_math::par::prelude::*;
use kafes_math::{Ext, Fqk, Zq};

/// The largest degree $\ell$ of a [`Shape`]. Akita's sum-checks have degree at most 5, and with
/// $\ell \le 64$ the interpolation nodes $0, \dots, \ell$ are distinct modulo any $q > 64$.
pub(crate) const MAX_DEGREE: usize = 64;

/// One term $c \prod_{i \in S} f_i$ of a [`Summand`]: its coefficient and the indices of its factors
/// among the summand's tables.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Term<const K: usize> {
    /// The coefficient $c \in E$.
    pub(crate) coefficient: Ext<K>,
    /// The indices $S$ of the tables multiplied, with repetitions for powers.
    pub(crate) factors: Vec<usize>,
}

/// $p(\mathbf x) = \sum_t c_t \prod_{i \in S_t} f_i(\mathbf x)$ over multilinear tables of $2^\mu$
/// values each, at little-endian addresses (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Summand<const K: usize> {
    tables: Vec<Vec<Ext<K>>>,
    terms: Vec<Term<K>>,
    variables: usize,
}

impl<const K: usize> Summand<K> {
    /// The summand of `terms` over `tables`.
    ///
    /// # Errors
    /// [`Error::Shape`] without a table, for tables whose lengths differ or are not a power of two,
    /// or for a factor index that names no table.
    pub(crate) fn new(tables: Vec<Vec<Ext<K>>>, terms: Vec<Term<K>>) -> Result<Self> {
        let Some(first) = tables.first() else {
            return Err(Error::Shape("a summand needs at least one table".into()));
        };
        let n = first.len();
        if !n.is_power_of_two() || tables.iter().any(|t| t.len() != n) {
            return Err(Error::Shape(
                "the tables of a summand have one power-of-two length".into(),
            ));
        }
        if terms
            .iter()
            .flat_map(|t| &t.factors)
            .any(|i| *i >= tables.len())
        {
            return Err(Error::Shape("a factor names no table".into()));
        }
        Ok(Self {
            tables,
            terms,
            variables: n.trailing_zeros() as usize,
        })
    }

    /// The number $\mu$ of variables.
    #[cfg(test)]
    pub(crate) fn variables(&self) -> usize {
        self.variables
    }

    /// The degree $\max_t |S_t|$ (zero without terms).
    pub(crate) fn degree(&self) -> usize {
        self.terms
            .iter()
            .map(|t| t.factors.len())
            .max()
            .unwrap_or(0)
    }

    /// The tables $f_i$.
    #[cfg(test)]
    pub(crate) fn tables(&self) -> &[Vec<Ext<K>>] {
        &self.tables
    }

    /// The terms.
    #[cfg(test)]
    pub(crate) fn terms(&self) -> &[Term<K>] {
        &self.terms
    }

    /// $p(\mathbf x)$ at the Boolean point of address `x`.
    #[cfg(test)]
    pub(crate) fn value(&self, field: &Fqk<K>, x: usize) -> Ext<K> {
        let values: Vec<Ext<K>> = self.tables.iter().map(|t| t[x]).collect();
        combine(field, &self.terms, &values).expect("the factors name tables (checked by new)")
    }
}

/// $\sum_t c_t \prod_{i \in S_t} v_i$, the value of a summand with these terms from values $v_i$ of
/// its tables.
///
/// # Errors
/// [`Error::Shape`] if a factor names no value.
pub(crate) fn combine<const K: usize>(
    field: &Fqk<K>,
    terms: &[Term<K>],
    values: &[Ext<K>],
) -> Result<Ext<K>> {
    terms.iter().try_fold(field.zero(), |sum, term| {
        let product = term.factors.iter().try_fold(term.coefficient, |p, i| {
            values
                .get(*i)
                .map(|v| field.mul(&p, v))
                .ok_or_else(|| Error::Shape("a factor names no value".into()))
        })?;
        Ok(field.add(&sum, &product))
    })
}

/// What the verifier knows of a sum-check before the proof: the number of rounds $\mu$, the degree
/// $\ell$ of the whole summand in each variable, and the format with its point $\tau$ if
/// equality-factored (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Shape<const K: usize> {
    /// The number $\mu$ of rounds and variables.
    pub(crate) rounds: usize,
    /// The degree $\ell$: of $p$ in the standard format, of $\widetilde{eq}(\tau, \cdot)\, p$ in the
    /// equality-factored one.
    pub(crate) degree: usize,
    /// `None` for the standard format, $\tau \in E^\mu$ for the equality-factored one.
    pub(crate) eq: Option<Vec<Ext<K>>>,
}

impl<const K: usize> Shape<K> {
    /// The standard format over `rounds` variables at degree `degree`.
    pub(crate) fn standard(rounds: usize, degree: usize) -> Self {
        Self {
            rounds,
            degree,
            eq: None,
        }
    }

    /// The equality-factored format over $\widetilde{eq}(\tau, \cdot)$, with one variable per
    /// coordinate of $\tau$, at degree `degree`.
    pub(crate) fn eq_factored(tau: Vec<Ext<K>>, degree: usize) -> Self {
        Self {
            rounds: tau.len(),
            degree,
            eq: Some(tau),
        }
    }

    /// The elements of one round's message: $\ell$ in the standard format, $\ell - 1$ in the
    /// equality-factored one.
    pub(crate) fn message_len(&self) -> usize {
        match self.eq {
            None => self.degree,
            Some(_) => self.degree - 1,
        }
    }

    /// The largest degree of $p$: $\ell$, or $\ell - 1$ when the equality factor takes one.
    pub(crate) fn summand_degree(&self) -> usize {
        self.message_len()
    }

    /// The nodes $0, 1, \dots$ at which the prover evaluates a round polynomial: one more than its
    /// degree.
    fn nodes(&self) -> usize {
        self.message_len() + 1
    }

    /// The byte that names the format in the transcript: 0 standard, 1 equality-factored.
    pub(crate) fn format_tag(&self) -> u8 {
        u8::from(self.eq.is_some())
    }

    /// # Errors
    /// [`Error::Parameter`] for a degree outside $\[1, \min(64, q - 1)\]$ or a point $\tau$ whose
    /// length is not the number of rounds.
    fn check(&self, field: &Fqk<K>) -> Result<()> {
        if self.degree == 0 || self.degree > MAX_DEGREE || self.degree as u64 >= field.modulus() {
            return Err(Error::Parameter(format!(
                "a sum-check degree of {} is outside [1, min({MAX_DEGREE}, q - 1)]",
                self.degree
            )));
        }
        if let Some(tau) = &self.eq
            && tau.len() != self.rounds
        {
            return Err(Error::Parameter(
                "the equality point has one coordinate per round".into(),
            ));
        }
        Ok(())
    }
}

/// The round messages of a sum-check, each in its format (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Proof<const K: usize> {
    /// The message of each round, [`Shape::message_len`] elements.
    pub(crate) rounds: Vec<Vec<Ext<K>>>,
}

/// The claim that a sum-check reduces to: $p(\mathbf r) = T_\mu$ at the point $\mathbf r$ of its
/// challenges (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Reduction<const K: usize> {
    /// $\mathbf r = (r_0, \dots, r_{\mu-1})$, $r_j$ for variable $j$, bit $j$ of the address.
    pub(crate) point: Vec<Ext<K>>,
    /// $T_\mu$, the value that $p(\mathbf r)$ must take.
    pub(crate) value: Ext<K>,
}

/// What the prover ends with: the reduction, and the value at its point of every table of the
/// summand.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Opening<const K: usize> {
    /// The point and $T_\mu$, as the verifier finds them.
    pub(crate) reduction: Reduction<K>,
    /// $f_i(\mathbf r)$ for every table, in the summand's order. [`combine`] of the terms at these
    /// values is $T_\mu$.
    pub(crate) evaluations: Vec<Ext<K>>,
}

/// The transcript of a sum-check, as both sides drive it.
pub(crate) trait Hooks<const K: usize> {
    /// Absorbs the statement, before any round: the shape (rounds, degree, format) and the claim.
    fn begin(&mut self, field: &Fqk<K>, shape: &Shape<K>, claim: &Ext<K>);
    /// Absorbs the message of round `round`.
    fn absorb_round(&mut self, field: &Fqk<K>, round: usize, message: &[Ext<K>]);
    /// The challenge $r_j$ of round `round`, drawn after its message was absorbed.
    ///
    /// # Errors
    /// A sampling error.
    fn challenge(&mut self, field: &Fqk<K>, round: usize) -> Result<Ext<K>>;
}

/// The tables of a sum-check as the prover's rounds read and bind them: [`Summand`] for any
/// summand, and the summands of `crate::fold` and `crate::range`, which compute the same round
/// polynomials from their structure.
pub(crate) trait Rounds<const K: usize> {
    /// The number of variables still free.
    fn variables(&self) -> usize;
    /// The degree of the summand ([`Summand::degree`]).
    fn degree(&self) -> usize;
    /// The values at the nodes $z = 0, \dots,$ `nodes` $- 1$ of the round polynomial of the
    /// current tables, $\sum_y w_y p(y, z)$ ([`round_values`]), with the weights $w_y$ of the
    /// equality-factored format or $w_y = 1$.
    fn values(&self, field: &Fqk<K>, weights: Option<&[Ext<K>]>, nodes: usize) -> Vec<Ext<K>>;
    /// Binds the current variable, bit 0 of the address, to `r` ([`mle::bind_low`]).
    fn bind(&mut self, field: &Fqk<K>, r: &Ext<K>);
    /// The value of every table after the last round, in the summand's order.
    fn evaluations(&self) -> Vec<Ext<K>>;
    /// The summand at these values of its tables ([`combine`]).
    ///
    /// # Errors
    /// [`Error::Shape`] for values of another number of tables.
    fn combine(&self, field: &Fqk<K>, values: &[Ext<K>]) -> Result<Ext<K>>;
}

impl Rounds<DEGREE> for Summand<DEGREE> {
    fn variables(&self) -> usize {
        self.variables
    }

    fn degree(&self) -> usize {
        Summand::degree(self)
    }

    fn values(&self, field: &Fqk<DEGREE>, weights: Option<&[E]>, nodes: usize) -> Vec<E> {
        round_values(field, &self.tables, &self.terms, weights, nodes)
    }

    fn bind(&mut self, field: &Fqk<DEGREE>, r: &E) {
        self.tables = self
            .tables
            .iter()
            .map(|t| mle::bind_low(field, t, r))
            .collect();
        self.variables = self.variables.saturating_sub(1);
    }

    fn evaluations(&self) -> Vec<E> {
        self.tables.iter().map(|t| t[0]).collect()
    }

    fn combine(&self, field: &Fqk<DEGREE>, values: &[E]) -> Result<E> {
        combine(field, &self.terms, values)
    }
}

/// The matrix that maps the values of a polynomial of degree below `n` at the nodes $0, \dots, n -
/// 1$ to its coefficients: row $k$, column $i$ holds the coefficient of $X^k$ in the Lagrange
/// polynomial $\prod_{m \ne i} (X - m)/(i - m)$ of node $i$.
fn interpolation(zq: &Zq, n: usize) -> Vec<Vec<u64>> {
    let mut matrix = vec![vec![0u64; n]; n];
    for i in 0..n {
        let mut numerator = vec![1u64];
        let mut denominator = 1u64;
        for m in (0..n).filter(|m| *m != i) {
            // numerator * (X - m)
            let mut next = vec![0u64; numerator.len() + 1];
            for (k, c) in numerator.iter().enumerate() {
                next[k + 1] = zq.add(next[k + 1], *c);
                next[k] = zq.sub(next[k], zq.mul(*c, m as u64));
            }
            numerator = next;
            denominator = zq.mul(denominator, zq.sub(i as u64, m as u64));
        }
        let inverse = zq
            .inv(denominator)
            .expect("distinct nodes below q have a nonzero product of differences");
        for (row, c) in matrix.iter_mut().zip(&numerator) {
            row[i] = zq.mul(*c, inverse);
        }
    }
    matrix
}

/// The coefficients of the polynomial with `values` at the nodes $0, 1, \dots$, by the matrix of
/// [`interpolation`].
fn coefficients<const K: usize>(
    field: &Fqk<K>,
    matrix: &[Vec<u64>],
    values: &[Ext<K>],
) -> Vec<Ext<K>> {
    matrix
        .iter()
        .map(|row| {
            let mut sum = LazySum::new(field);
            for (c, v) in row.iter().zip(values) {
                sum.add(*c, v);
            }
            sum.finish()
        })
        .collect()
}

/// $\sum_k c_k r^k$ by Horner's rule.
fn horner<const K: usize>(field: &Fqk<K>, coefficients: &[Ext<K>], r: &Ext<K>) -> Ext<K> {
    coefficients
        .iter()
        .rev()
        .fold(field.zero(), |acc, c| field.add(&field.mul(&acc, r), c))
}

/// The values at the nodes $z = 0, \dots, n - 1$ of the round polynomial of the current tables,
/// $\sum_y w_y \sum_t c_t \prod_{i \in S_t} f_i(y, z)$ with $w_y = \widetilde{eq}(\tau_{>j}, y)$ in
/// the equality-factored format or $w_y = 1$, and with $f_i(y, z) = f_i\[2y\] + z (f_i\[2y + 1\] -
/// f_i\[2y\])$ the table's line through its pair $y$.
fn round_values(
    field: &Fqk<DEGREE>,
    tables: &[Vec<E>],
    terms: &[Term<DEGREE>],
    weights: Option<&[E]>,
    nodes: usize,
) -> Vec<E> {
    let pairs = tables[0].len() / 2;
    let width = terms.len() * nodes;
    let zero = field.zero();
    let sums = (0..pairs)
        .into_par_iter()
        .with_min_len(PARALLEL_FROM)
        .fold(
            || (vec![zero; width], vec![zero; tables.len() * nodes]),
            |(mut sums, mut at), y| {
                // Every table at the nodes z, by additions of the pair's difference.
                for (table, row) in tables.iter().zip(at.chunks_exact_mut(nodes)) {
                    let (a, b) = (table[2 * y], table[2 * y + 1]);
                    let delta = field::sub(&b, &a);
                    let mut v = a;
                    for slot in row.iter_mut() {
                        *slot = v;
                        v = field::add(&v, &delta);
                    }
                }
                let weight = weights.map(|w| w[y]);
                for (term, out) in terms.iter().zip(sums.chunks_exact_mut(nodes)) {
                    for (z, slot) in out.iter_mut().enumerate() {
                        let product = term.factors.iter().fold(weight, |p, i| {
                            let v = at[i * nodes + z];
                            Some(p.map_or(v, |p| field::mul(&p, &v)))
                        });
                        *slot = field::add(slot, &product.unwrap_or_else(|| field.one()));
                    }
                }
                (sums, at)
            },
        )
        .map(|(sums, _)| sums)
        .reduce(
            || vec![zero; width],
            |mut a, b| {
                for (x, y) in a.iter_mut().zip(&b) {
                    *x = field::add(x, y);
                }
                a
            },
        );
    (0..nodes)
        .map(|z| {
            terms
                .iter()
                .zip(sums.chunks_exact(nodes))
                .fold(zero, |acc, (term, s)| {
                    field.add(&acc, &field.mul(&term.coefficient, &s[z]))
                })
        })
        .collect()
}

/// The table of pair sums $w'_y = w_{2y} + w_{2y+1}$: $\widetilde{eq}(\tau_{>j}, \cdot)$ becomes
/// $\widetilde{eq}(\tau_{>j+1}, \cdot)$, as the two values of $\widetilde{eq}(\tau_{j+1}, \cdot)$
/// on a bit sum to one.
fn pair_sums(w: &[E]) -> Vec<E> {
    w.par_chunks(2)
        .with_min_len(PARALLEL_FROM)
        .map(|p| field::add(&p[0], &p[1]))
        .collect()
}

/// Proves $T$ = `claim` for `summand` in the format of `shape` (module documentation).
///
/// # Errors
/// [`Error::Parameter`] for a shape that the engine does not take or a summand of higher degree
/// than the shape allows, [`Error::Shape`] for a summand with another number of variables,
/// [`Error::Protocol`] if the claim is not the sum, a sampling error from the hooks.
pub(crate) fn prove<H: Hooks<DEGREE>>(
    field: &Fqk<DEGREE>,
    hooks: &mut H,
    shape: &Shape<DEGREE>,
    claim: &E,
    summand: Summand<DEGREE>,
) -> Result<(Proof<DEGREE>, Opening<DEGREE>)> {
    prove_with(field, hooks, shape, claim, summand, true)
}

/// [`prove`] without the checks of the claim: the round messages are those of the tables, whatever
/// the claim. This is what a prover of a false claim sends when it plays the rounds honestly,
/// which the tests of the protocol use to show that the verifier rejects it.
///
/// # Errors
/// As [`prove`], except [`Error::Protocol`].
pub(crate) fn prove_relaxed<H: Hooks<DEGREE>>(
    field: &Fqk<DEGREE>,
    hooks: &mut H,
    shape: &Shape<DEGREE>,
    claim: &E,
    summand: Summand<DEGREE>,
) -> Result<(Proof<DEGREE>, Opening<DEGREE>)> {
    prove_with(field, hooks, shape, claim, summand, false)
}

/// [`prove`], with the checks of the claim if `strict`.
fn prove_with<H: Hooks<DEGREE>>(
    field: &Fqk<DEGREE>,
    hooks: &mut H,
    shape: &Shape<DEGREE>,
    claim: &E,
    summand: Summand<DEGREE>,
    strict: bool,
) -> Result<(Proof<DEGREE>, Opening<DEGREE>)> {
    prove_rounds(field, hooks, shape, claim, summand, strict)
}

/// [`prove`] for any tables with rounds of their own ([`Rounds`]), with the checks of the claim if
/// `strict`: the same messages as [`prove`] of a [`Summand`] of the same polynomial.
///
/// # Errors
/// As [`prove`] (without the checks of the claim unless `strict`).
pub(crate) fn prove_rounds<H: Hooks<DEGREE>, R: Rounds<DEGREE>>(
    field: &Fqk<DEGREE>,
    hooks: &mut H,
    shape: &Shape<DEGREE>,
    claim: &E,
    mut tables: R,
    strict: bool,
) -> Result<(Proof<DEGREE>, Opening<DEGREE>)> {
    shape.check(field)?;
    if tables.variables() != shape.rounds {
        return Err(Error::Shape(format!(
            "a summand over {} variables for a sum-check of {} rounds",
            tables.variables(),
            shape.rounds
        )));
    }
    if tables.degree() > shape.summand_degree() {
        return Err(Error::Parameter(format!(
            "a summand of degree {} for a sum-check that allows {}",
            tables.degree(),
            shape.summand_degree()
        )));
    }
    hooks.begin(field, shape, claim);
    let claim = field.reduce(claim);
    let nodes = shape.nodes();
    let matrix = interpolation(field.zq(), nodes);
    // The claim check reads the round polynomial at 0 and 1, also when it is a constant.
    let evaluated = nodes.max(2);
    // The equality weights of the variables after the current one, while the format has them.
    let mut weights = shape
        .eq
        .as_ref()
        .map(|tau| mle::eq_table(field, tau.get(1..).unwrap_or_default()));
    let mut running = claim;
    let mut point = Vec::with_capacity(shape.rounds);
    let mut rounds = Vec::with_capacity(shape.rounds);
    for j in 0..shape.rounds {
        let values = tables.values(field, weights.as_deref(), evaluated);
        let total = match &shape.eq {
            None => field.add(&values[0], &values[1]),
            Some(tau) => {
                let one_minus = field.sub(&field.one(), &tau[j]);
                field.add(
                    &field.mul(&one_minus, &values[0]),
                    &field.mul(&tau[j], &values[1]),
                )
            }
        };
        if strict && total != running {
            return Err(Error::Protocol(format!(
                "round {j}: the round polynomial does not give the running claim (a false claim)"
            )));
        }
        let mut message = coefficients(field, &matrix, &values[..nodes]);
        let full = message.clone();
        match shape.eq {
            // (s_0, s_2, ..., s_l): the linear coefficient is left out.
            None => {
                message.remove(1);
            }
            // (q_1, ..., q_{l-1}): the constant coefficient is left out.
            Some(_) => {
                message.remove(0);
            }
        }
        hooks.absorb_round(field, j, &message);
        let r = hooks.challenge(field, j)?;
        running = horner(field, &full, &r);
        tables.bind(field, &r);
        if let Some(w) = &mut weights
            && w.len() > 1
        {
            *w = pair_sums(w);
        }
        point.push(r);
        rounds.push(message);
    }
    let evaluations = tables.evaluations();
    if strict && tables.combine(field, &evaluations)? != running {
        return Err(Error::Protocol(
            "the summand at the point is not the reduced claim (a false claim)".into(),
        ));
    }
    Ok((
        Proof { rounds },
        Opening {
            reduction: Reduction {
                point,
                value: running,
            },
            evaluations,
        },
    ))
}

/// Replays the rounds of `proof` for the claim $T$ = `claim` in the format of `shape` and returns
/// the reduced claim, which the caller checks (module documentation). It accepts no claim by
/// itself: a false claim passes the rounds and fails the final check, except with probability
/// $\mu \ell / |E|$.
///
/// # Errors
/// [`VerifyError::Malformed`] for a proof with another number of rounds, a message of another
/// length or a coordinate that is not canonical, [`VerifyError::Error`] for a shape that the
/// engine does not take or a sampling error from the hooks.
pub(crate) fn verify<const K: usize, H: Hooks<K>>(
    field: &Fqk<K>,
    hooks: &mut H,
    shape: &Shape<K>,
    claim: &Ext<K>,
    proof: &Proof<K>,
) -> core::result::Result<Reduction<K>, VerifyError> {
    shape.check(field)?;
    if proof.rounds.len() != shape.rounds {
        return Err(VerifyError::Malformed(format!(
            "{} sum-check rounds where the shape has {}",
            proof.rounds.len(),
            shape.rounds
        )));
    }
    let len = shape.message_len();
    for (j, message) in proof.rounds.iter().enumerate() {
        if message.len() != len {
            return Err(VerifyError::Malformed(format!(
                "round {j}: {} elements where the format has {len}",
                message.len()
            )));
        }
        if !message.iter().all(|x| crate::field::is_canonical(field, x)) {
            return Err(VerifyError::Malformed(format!(
                "round {j}: a coordinate that is not canonical"
            )));
        }
    }
    hooks.begin(field, shape, claim);
    let mut running = field.reduce(claim);
    let mut point = Vec::with_capacity(shape.rounds);
    for (j, message) in proof.rounds.iter().enumerate() {
        let sum = message
            .iter()
            .fold(field.zero(), |acc, x| field.add(&acc, x));
        let full: Vec<Ext<K>> = match &shape.eq {
            // s_1 = T_j - 2 s_0 - (s_2 + ... + s_l), where sum = s_0 + s_2 + ... + s_l.
            None => {
                let s1 = field.sub(&field.sub(&running, &message[0]), &sum);
                let mut full = Vec::with_capacity(len + 1);
                full.push(message[0]);
                full.push(s1);
                full.extend_from_slice(&message[1..]);
                full
            }
            // q_0 = T_j - tau_j (q_1 + ... + q_{l-1}).
            Some(tau) => {
                let q0 = field.sub(&running, &field.mul(&tau[j], &sum));
                let mut full = Vec::with_capacity(len + 1);
                full.push(q0);
                full.extend_from_slice(message);
                full
            }
        };
        hooks.absorb_round(field, j, message);
        let r = hooks.challenge(field, j)?;
        running = horner(field, &full, &r);
        point.push(r);
    }
    Ok(Reduction {
        point,
        value: running,
    })
}

#[cfg(test)]
mod tests;
