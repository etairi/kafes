//! Parameters: the user's [`HachiChoices`], the [`Layout`] of a committed witness, and the
//! [`Schedule`] of iterations that the prover and the verifier both derive from them.
//!
//! An iteration (paper, Section 4.2-4.3) works on a witness of $2^r$ chunks of $2^m$ message
//! ring elements $\mathbf f_i$. The committed vectors are $\mathbf s_i = \mathbf G^{-1}(\mathbf f_i)$
//! when the message is not short (the input polynomial or vector), and $\mathbf s_i = \mathbf f_i$
//! when it is (every later witness, which is already made of short digits). The iteration folds
//! the chunks into $\mathbf z = \sum_i c_i \mathbf s_i$ and reduces the claim to one about its
//! next witness $\tilde w$, a table of $2^L$ digits. The next iteration commits $\tilde w$ as a
//! polynomial over $\mathbb F_{q^K}$ whose coefficients are the digits, as Section 3.1 commits
//! any polynomial over the field (instead of the dense packing of Section 4.5): each digit is a constant of $\mathbb F_{q^K}$, and $\psi$ packs
//! $d/K$ of them into one ring element, so the next witness has $2^{L-\alpha+\kappa}$ ring
//! elements whose coefficients are single digits ([`IterParams::next`]). Iterations repeat
//! (Section 4.4), and the last witness is sent in the clear.
//!
//! **How many iterations.** Only the first iteration pays $\delta$ digits per coefficient of the
//! input; later witnesses are already short, are committed as they are, and shrink much faster.
//! So the number of iterations that gives the smallest proof is not found by stopping at the
//! first iteration that does not shrink the witness: for a polynomial of $2^{17}$ coefficients
//! at $d = 16$, $b = 4$ and $q \approx 2^{29}$, one iteration doubles the witness and three make
//! it about four times smaller. [`Schedule::candidates`] lists the schedules of $0, 1, \dots$
//! [`HachiChoices::max_iterations`] iterations, and the scheme picks the one with the smallest
//! proof (`HachiPcs`, which knows the encoding); [`HachiChoices::fixed_iterations`] overrides it.
//!
//! **Hiding** ([`HachiChoices::hiding`], after Jindo, Cryptology ePrint Archive 2026/044, Section
//! 2.4). With
//! [`Hiding`] the first iteration of an opening over the field is masked and the later ones are
//! not, since their messages follow from the next witness of the first one, the public data and
//! the coins. Level 0 commits one more ring element per chunk (the masking row), so that
//! $W^{(0)} = \delta (2^m + 1)$, and its fold is masked by discrete Gaussians of parameter
//! $\mathfrak s \ge \phi \sqrt N \, 2^r \omega \lceil b/2 \rceil$, $N = (W^{(0)} + \nu + n_A) d$. The norm bound
//! $\beta^{(0)}$ and with it $\tau^{(0)}$ rise, and the next witness gains the digits of $\hat w_0$,
//! $\hat{\mathbf t}_0$ and the folded randomness ([`IterParams`]). A masked witness needs at least
//! one iteration, as the last witness is sent in the clear.

use crate::security::{self, Security};
use crate::{Error, Result};
use kafes_math::decompose::{digit_range, num_digits, representable_range, tight_tau};
use kafes_sampling::gauss::{MAX_WIDE_SIGMA, WIDE_BASE};

/// What the user chooses, everything else being derived. The polynomials and points fix $q$ and
/// $k$.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HachiChoices {
    /// The ring degree $d = 2^\alpha$; $k$ must divide $d/2$ (paper, Lemma 5).
    pub d: usize,
    /// The decomposition base $b \ge 2$ of every gadget ($\mathbf G^{-1}$, $\mathbf J^{-1}$).
    pub b: u64,
    /// The $\ell_1$ radius $\omega$ of the challenge set $\mathcal C = \lbrace c : \lVert c
    /// \rVert_1 \le \omega \rbrace$ (paper, Section 4.2).
    pub omega: u64,
    /// The heights $n_A, n_B, n_D$ of the commitment matrices.
    pub n_a: usize,
    /// See [`HachiChoices::n_a`].
    pub n_b: usize,
    /// See [`HachiChoices::n_a`].
    pub n_d: usize,
    /// The most iterations the automatic rule considers (module documentation, "How many
    /// iterations"), and a bound on [`HachiChoices::fixed_iterations`]; at most
    /// [`MAX_ITERATIONS`].
    pub max_iterations: usize,
    /// Run exactly this many iterations, at most [`HachiChoices::max_iterations`], instead of
    /// the automatic rule (for tests and measurements).
    pub fixed_iterations: Option<usize>,
    /// The seed of the public matrices.
    pub seed: [u8; 32],
    /// Masking of the first iteration ([`Hiding`]), or `None` for the published scheme.
    pub hiding: Option<Hiding>,
    /// The security level that every schedule must keep to ([`crate::security`]), or `None` for
    /// choices that claim none, such as the test choices.
    pub security: Option<Security>,
}

impl HachiChoices {
    /// Small, **insecure** choices for tests at a ring degree $d$: $b = 4$, $\omega = 2$,
    /// $n_A = n_B = n_D = 1$, at most 16 iterations. Security needs Module-SIS-sized matrices
    /// and a larger challenge set; that is left to the final parameters.
    pub fn toy(d: usize) -> Self {
        Self {
            d,
            b: 4,
            omega: 2,
            n_a: 1,
            n_b: 1,
            n_d: 1,
            max_iterations: 16,
            fixed_iterations: None,
            seed: [7u8; 32],
            hiding: None,
            security: None,
        }
    }

    /// [`HachiChoices::toy`] with masks: $\nu = 1$, the same height at level 0, $\lambda = 40$ and
    /// $\phi = 13$. Equally **insecure**: $\nu$ is far below an MLWE rank of any security, and
    /// $\lambda$ is low so that the masks fit a modulus of about $2^{23}$, such as the tests'
    /// $8\,388\,637$.
    pub fn toy_hiding(d: usize) -> Self {
        Self {
            hiding: Some(Hiding {
                nu: 1,
                n_a: 1,
                lambda: 40,
                phi: 13,
            }),
            ..Self::toy(d)
        }
    }
}

/// Masking the first iteration (after Jindo, Cryptology ePrint Archive 2026/044, Section 2.4). At
/// level
/// 0, chunk $i$ of the witness carries a uniform masking row and is committed as $\mathbf t_i =
/// \mathbf A \mathbf s_i + \mathbf A' \boldsymbol\varrho_i$, where $\mathbf A' = [\mathbf A_1'
/// \mid \mathbf I_{n_A}]$ with $\mathbf A_1'$ uniform of width $\nu$ and the coefficients of
/// $\boldsymbol\varrho_i \in \mathcal R^{\nu + n_A}$ are uniform digits. Later levels are as
/// published.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Hiding {
    /// The MLWE rank $\nu = n_{A'}$: the width of $\mathbf A_1'$.
    pub nu: usize,
    /// The height $n_A$ of $\mathbf A$ and $\mathbf A'$ at level 0. The masks raise the norm at
    /// level 0 only, so the later levels keep [`HachiChoices::n_a`].
    pub n_a: usize,
    /// $\lambda$: the statistical errors of the rejection sampling and of the norm bound are at
    /// most $2^{-\lambda}$.
    pub lambda: u32,
    /// $\phi$, as a positive integer, so that the rejection constant has an exact logarithm.
    pub phi: u32,
}

impl Hiding {
    /// $\mathfrak t = \max\lbrace 14, \lceil \sqrt{2 \lambda \ln 2} \rceil \rbrace$, the tail
    /// bound of the rejection sampling (the square root rounded up).
    pub fn t(&self) -> u64 {
        let root = (2.0 * f64::from(self.lambda) * core::f64::consts::LN_2).sqrt();
        14u64.max(root.ceil() as u64)
    }

    /// $\ln M = \mathfrak t / \phi + 1 / (2 \phi^2)$ as the fraction `(num, den)`.
    pub fn log_rejection(&self) -> (u128, u128) {
        let phi = u128::from(self.phi);
        (2 * phi * u128::from(self.t()) + 1, 2 * phi * phi)
    }

    /// The attempts of a fold before the prover gives up: $\lceil \lambda M \rceil + 1$, a little
    /// above $\lceil \lambda \bar M \rceil$, and `u32::MAX` where that is not below `u32::MAX`
    /// ($\phi = 1$ with $\lambda \ge 185$, which [`check`] refuses).
    pub fn attempts(&self) -> u32 {
        let (num, den) = self.log_rejection();
        let m = (num as f64 / den as f64).exp();
        // `as` takes an infinite or too large product to `u32::MAX`, which stays there.
        ((f64::from(self.lambda) * m).ceil() as u32).saturating_add(1)
    }

    /// The words that name these choices in statements and digests.
    pub fn words(&self) -> [u64; 4] {
        [
            self.nu as u64,
            self.n_a as u64,
            u64::from(self.lambda),
            u64::from(self.phi),
        ]
    }
}

/// The shape of a committed witness: $2^r$ chunks of $2^m$ message ring elements each, then
/// [`Layout::extra`] further rows, then a masking row if [`Layout::masked`], committed as digits
/// ([`Layout::decomposed`]) or as they are, with coefficients of absolute value at most
/// [`Layout::beta_s`] in the committed vectors.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Layout {
    /// $\log_2$ of the number of chunks.
    pub r: usize,
    /// $\log_2$ of the number of message ring elements per chunk.
    pub m: usize,
    /// Whether the committed vectors are $\mathbf G^{-1}$ of the message ($\delta$ digits per
    /// message element) rather than the message itself.
    pub decomposed: bool,
    /// The bound $\beta_s$ on the absolute value (centred) of every coefficient of a committed
    /// vector $\mathbf s_i$.
    pub beta_s: u64,
    /// Whether every chunk ends with a masking row, whose fold is masked ([`Hiding`]).
    pub masked: bool,
    /// Rows after the message of every chunk, before its masking row: in a merged commitment
    /// (`HachiPcs::commit_merged`) chunk 0 holds the two vectors there, each followed by its own
    /// masking row, and the other chunks hold zeros. 0 for every other witness.
    pub extra: usize,
}

impl Layout {
    /// The number of chunks $2^r$.
    pub fn chunks(&self) -> usize {
        1 << self.r
    }

    /// The number $2^m$ of message ring elements in a chunk, without the masking row.
    pub fn message_len(&self) -> usize {
        1 << self.m
    }

    /// The number of ring elements in a chunk: [`Layout::message_len`], the [`Layout::extra`]
    /// rows, and the masking row of a masked layout.
    pub fn chunk_len(&self) -> usize {
        self.message_len() + self.extra + usize::from(self.masked)
    }

    /// The number of committed ring elements in a chunk: [`Layout::chunk_len`] times $\delta$ if
    /// decomposed.
    pub fn width(&self, delta: usize) -> usize {
        if self.decomposed {
            self.chunk_len() * delta
        } else {
            self.chunk_len()
        }
    }

    /// The number of message residues, $2^{r+m} d$: what the final step sends without iterations.
    /// After them it sends the last table, $2^{r+m} d/K$ digits (`pcs`, "Encodings").
    pub fn words(&self, d: usize) -> usize {
        (1usize << (self.r + self.m)) * d
    }
}

/// One iteration's derived quantities.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct IterParams {
    /// The layout of the witness this iteration proves.
    pub layout: Layout,
    /// The digits $\delta = \lceil \log_b q \rceil$ (window rule of `kafes_math::decompose`)
    /// of $\mathbf G^{-1}$.
    pub delta: usize,
    /// The height $n_A$ of this iteration's matrices.
    pub n_a: usize,
    /// The bound on $\lVert \mathbf z \rVert_\infty$: $2^r \omega \beta_s$ (paper, Section 4.4,
    /// with Lemma 2), and at a masked level $\beta^{(0)}$, a tail bound of the masks that also
    /// covers $\mathbf z_\varrho$.
    pub beta: u64,
    /// The digits $\tau$ of $\mathbf J^{-1}(\mathbf z)$: the least $\tau$ whose balanced digits
    /// cover $[-\beta, \beta]$. An iteration is refused if the values that $\tau$ digits represent
    /// reach beyond the centred residues mod $q$: the range check lets them all through, and the
    /// norm arguments need each to be its own centred residue.
    pub tau: usize,
    /// The Gaussian parameter $\mathfrak s$ of the masks, a multiple of 16, or 0 at a level without
    /// masks.
    pub sigma: u64,
    /// The ring elements of $\mathbf z' = (\hat{\mathbf w}, \hat{\mathbf t}, \hat{\mathbf z})$:
    /// $2^r \delta + 2^r n_A \delta + W \tau$ with $W$ the chunk width. At a masked level
    /// $\mathbf z' = (\hat{\mathbf w}, \hat w_0, \hat{\mathbf t}_0, \hat{\mathbf t}, \hat{\mathbf
    /// z}, \hat{\mathbf z}_\varrho)$: $2^r \delta + \delta + n_A \delta + 2^r n_A \delta + W \tau +
    /// (\nu + n_A) \tau$.
    pub mu: usize,
    /// The rows $n' = n_D + n_B + 2 + n_A$ of the linear relation (paper, Eq. (20)).
    pub rows: usize,
    /// $L$: the next witness $\tilde w$ is a table of $2^L$ residues, $(\mu + n'\delta) d$ padded
    /// to a power of two (the quotient rows are decomposed, Section 4.3).
    pub table_vars: usize,
    /// The layout in which the next iteration (or the final step) commits $\tilde w$: $2^{r'+m'}$
    /// ring elements with $r' + m' = L - \alpha + \kappa$, each $\psi$ of $d/K$ digits as
    /// constants of $\mathbb F_{q^K}$, so with coefficients of absolute value at most
    /// $\lceil b/2 \rceil$ (the largest digit is $\lfloor b/2 \rfloor$ ([`max_digit`]), the same
    /// for even $b$).
    pub next: Layout,
}

impl IterParams {
    /// The width of $\mathbf D$: $2^r \delta$, and $\delta (2^r + 1 + n_A)$ at a masked level, where
    /// it also commits $\hat w_0$ and $\hat{\mathbf t}_0$.
    pub fn d_cols(&self) -> usize {
        let chunks = self.layout.chunks();
        if self.layout.masked {
            self.delta * (chunks + 1 + self.n_a)
        } else {
            self.delta * chunks
        }
    }
}

/// The iterations of one evaluation proof and the layout of the witness the final step sends.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Schedule {
    /// The iterations, in order.
    pub iterations: Vec<IterParams>,
    /// The layout of the witness sent in the clear.
    pub final_layout: Layout,
}

/// The largest [`HachiChoices::max_iterations`] that [`check`] accepts: a bound on the work of
/// deriving and running a schedule, far above what the schedules use (a few iterations at the
/// sizes tried).
pub const MAX_ITERATIONS: usize = 64;

/// The largest MLWE rank $\nu$ that [`check`] accepts ([`Hiding::nu`]): a bound on the size of
/// $\mathbf A_1'$, far above any useful rank.
pub const MAX_NU: usize = 4096;

/// The largest table an iteration makes: $2^{48}$ entries, far above what any schedule needs. A
/// schedule search may try iterations whose witness grows (the first one does, by its $\delta$
/// digits, and with heavy choices later ones may too), and the bound ends such a search with an
/// error ([`Schedule::candidates`]) before any size outgrows 64 bits.
pub const MAX_TABLE_VARS: usize = 48;

/// $2^{48}$ ([`MAX_TABLE_VARS`]) entries, a `u64`: a `usize` of 32 bits cannot hold it, so the
/// checks compare sizes with it in `u64`.
pub(crate) const MAX_TABLE_LEN: u64 = 1 << MAX_TABLE_VARS;

/// The largest base $b$ that [`check`] accepts: the tables keep digits in an `i8`, and the
/// balanced digits of base 256 are $[-128, 127]$.
pub const MAX_BASE: u64 = 256;

/// The largest matrix height that [`check`] accepts ($n_A$, $n_B$, $n_D$, and the height at level
/// 0 of [`Hiding`]): a bound on the sizes of the matrices, far above any useful height.
pub const MAX_HEIGHT: usize = 1024;

/// The largest $\lambda$ of [`Hiding`] that [`check`] accepts.
pub const MAX_LAMBDA: u32 = 256;

/// The error of a witness or table beyond [`MAX_TABLE_VARS`], or, where `usize` has 32 bits,
/// beyond the sizes it counts.
pub(crate) fn too_large() -> Error {
    let mut message = format!("the witness of an iteration exceeds 2^{MAX_TABLE_VARS} entries");
    if usize::BITS < 64 {
        message += &format!(" or the sizes that a {}-bit usize counts", usize::BITS);
    }
    Error::Parameter(message)
}

/// The largest absolute value of a digit of base $b$: $\lfloor b/2 \rfloor$.
pub fn max_digit(b: u64) -> u64 {
    let (lo, hi) = digit_range(b);
    lo.unsigned_abs().max(hi.unsigned_abs()) as u64
}

/// $2^r \omega \beta$ for the fold of $2^r$ chunks of coefficients at most $\beta$.
fn fold_bound(choices: &HachiChoices, layout: &Layout, beta: u64) -> u128 {
    (1u128 << layout.r) * u128::from(choices.omega) * u128::from(beta)
}

/// The height $n_A$ of a level with this layout.
pub fn height(choices: &HachiChoices, layout: &Layout) -> Result<usize> {
    if !layout.masked {
        return Ok(choices.n_a);
    }
    choices
        .hiding
        .map(|h| h.n_a)
        .ok_or_else(|| Error::Parameter("a masked layout without hiding choices".into()))
}

/// $\lceil \sqrt x \rceil$.
fn ceil_sqrt(x: u128) -> u128 {
    let mut root = (x as f64).sqrt() as u128;
    while root * root > x {
        root -= 1;
    }
    while root * root < x {
        root += 1;
    }
    root
}

/// The Gaussian parameter and the norm bound $(\mathfrak s, \beta^{(0)})$ of a masked level with
/// $N$ = `coeffs` coefficients in the masks:
/// - $\mathfrak s$ is $\phi \lceil \sqrt N \rceil 2^r \omega \lceil b/2 \rceil$ rounded up to a
///   multiple of 16, the widths of [`kafes_sampling::gauss::WideGaussian`]. The factor
///   $\lceil b/2 \rceil$ is the bound on the digits of $\mathbf s_i$ and $\boldsymbol\varrho_i$
///   that bounds the fold, so that $\sqrt N \, 2^r \omega \lceil b/2 \rceil$ bounds $\lVert
///   \mathbf v(\mathbf c) \rVert_2$.
/// - $\beta^{(0)} = \lceil \mathfrak s \sqrt{2 \ln 2 (\lceil \log_2 2N \rceil + \lambda)} \rceil$,
///   at least the paper's $\mathfrak s \sqrt{2 \ln(2N) + 2 \lambda \ln 2}$.
///
/// A larger $\mathfrak s$ only helps the rejection sampling of the fold at level 0, and a larger
/// $\beta^{(0)}$ only
/// makes its error $\varepsilon_\beta$ smaller. The computation uses only exact integer operations
/// and the correctly rounded operations of IEEE 754, so prover and verifier agree on any platform.
fn mask_widths(
    choices: &HachiChoices,
    layout: &Layout,
    hiding: &Hiding,
    coeffs: usize,
) -> Result<(u64, u64)> {
    let too_large = || Error::Parameter("the masks do not fit 64 bits".into());
    let root = ceil_sqrt(coeffs as u128);
    let target = u128::from(hiding.phi)
        .checked_mul(root)
        .and_then(|x| x.checked_mul(1u128 << layout.r))
        .and_then(|x| x.checked_mul(u128::from(choices.omega)))
        .and_then(|x| x.checked_mul(u128::from(choices.b.div_ceil(2))))
        .ok_or_else(too_large)?;
    let sigma = target
        .div_ceil(u128::from(WIDE_BASE))
        .checked_mul(u128::from(WIDE_BASE))
        .filter(|s| *s <= u128::from(MAX_WIDE_SIGMA))
        .ok_or_else(too_large)?;
    // ceil(log2(2N)), the bit length of 2N - 1, is that of N - 1 plus one for every N >= 1, with
    // no product that can overflow.
    let log = usize::BITS - coeffs.saturating_sub(1).leading_zeros() + 1;
    let tail = (2.0 * core::f64::consts::LN_2 * f64::from(log + hiding.lambda)).sqrt();
    let beta = (sigma as f64 * tail).ceil();
    if beta >= 2f64.powi(62) {
        return Err(too_large());
    }
    Ok((sigma as u64, beta as u64))
}

/// The bound $\beta$, the digits $\tau$, the mask parameter $\mathfrak s$ and $\mu$ of an iteration
/// on `layout` ([`IterParams`]).
pub(crate) fn witness_size(
    choices: &HachiChoices,
    delta: usize,
    layout: &Layout,
) -> Result<(u64, usize, u64, usize)> {
    if layout.r + layout.m > MAX_TABLE_VARS {
        return Err(too_large());
    }
    // `Layout::chunks` and `Layout::message_len` in checked arithmetic: where `usize` has 32
    // bits, neither 2^r nor 2^m fits from 32 on.
    let power = |bits: usize| {
        u32::try_from(bits)
            .ok()
            .and_then(|bits| 1usize.checked_shl(bits))
            .ok_or_else(too_large)
    };
    let chunks = power(layout.r)?;
    // `Layout::width` in checked arithmetic: a schedule may be asked for on any layout.
    let chunk_len = power(layout.m)?
        .checked_add(layout.extra)
        .and_then(|x| x.checked_add(usize::from(layout.masked)))
        .ok_or_else(too_large)?;
    // The whole witness, its extra and masking rows included, keeps within the bound too.
    if chunks
        .checked_mul(chunk_len)
        .is_none_or(|total| total as u64 > MAX_TABLE_LEN)
    {
        return Err(too_large());
    }
    let width = if layout.decomposed {
        chunk_len.checked_mul(delta).ok_or_else(too_large)?
    } else {
        chunk_len
    };
    // The sizes in checked arithmetic: a search may reach layouts whose sizes outgrow a word.
    let sum = |terms: &[(usize, usize)]| {
        terms.iter().try_fold(0usize, |acc, &(x, y)| {
            x.checked_mul(y).and_then(|p| acc.checked_add(p))
        })
    };
    if layout.masked {
        let hiding = choices
            .hiding
            .ok_or_else(|| Error::Parameter("a masked layout without hiding choices".into()))?;
        let rand = hiding.nu + hiding.n_a;
        let coeffs = (width + rand)
            .checked_mul(choices.d)
            .ok_or_else(too_large)?;
        let (sigma, beta) = mask_widths(choices, layout, &hiding, coeffs)?;
        let tau = tight_tau(u128::from(beta), choices.b)?;
        let mu = sum(&[
            (chunks, delta * (1 + hiding.n_a)),
            (delta, 1 + hiding.n_a),
            (width + rand, tau),
        ])
        .ok_or_else(too_large)?;
        return Ok((beta, tau, sigma, mu));
    }
    let bound = fold_bound(choices, layout, layout.beta_s);
    let beta = u64::try_from(bound)
        .map_err(|_| Error::Parameter("the fold bound beta exceeds 64 bits".into()))?;
    let tau = tight_tau(bound.max(1), choices.b)?;
    let mu = sum(&[(chunks, delta * (1 + choices.n_a)), (width, tau)]).ok_or_else(too_large)?;
    Ok((beta, tau, 0, mu))
}

/// Whether the values that `tau` balanced digits of base `b` represent are centred residues mod
/// $q$. The range checks let through every such value, and the norm arguments read them as
/// integers, so each must be its own centred residue: otherwise a relaxed opening has norm $q/2$
/// or more, and binding is void.
fn digits_fit(b: u64, tau: usize, q: u64) -> bool {
    let half = i128::from((q - 1) / 2);
    let (lo, hi) = representable_range(b, tau);
    -lo <= half && hi <= half
}

/// The quantities an iteration derives from its layout, for the extension degree $K = $ `k`.
fn iteration(choices: &HachiChoices, q: u64, k: usize, layout: Layout) -> Result<IterParams> {
    let d = choices.d;
    let delta = num_digits(q, choices.b)?;
    let (beta, tau, sigma, mu) = witness_size(choices, delta, &layout)?;
    if !digits_fit(choices.b, tau, q) {
        let (lo, hi) = representable_range(choices.b, tau);
        return Err(Error::Parameter(format!(
            "the {tau} digits of z represent [{lo}, {hi}], beyond the centred residues mod q = {q}"
        )));
    }
    let n_a = height(choices, &layout)?;
    let rows = choices.n_d + choices.n_b + 2 + n_a;
    let entries = rows
        .checked_mul(delta)
        .and_then(|x| x.checked_add(mu))
        .and_then(|x| x.checked_mul(d))
        .and_then(usize::checked_next_power_of_two)
        .ok_or_else(too_large)?;
    let table_vars = entries.trailing_zeros() as usize;
    if table_vars > MAX_TABLE_VARS {
        return Err(too_large());
    }
    // Section 3.1: d/K digits per ring element, so L - alpha + kappa variables index the ring
    // elements, and each coefficient of one is a digit or 0.
    let per_element = (d / k).trailing_zeros() as usize;
    let elements = table_vars.checked_sub(per_element).ok_or_else(|| {
        Error::Parameter("the next witness is smaller than a ring element".into())
    })?;
    let next = best_layout(choices, q, elements, false, choices.b.div_ceil(2), false, 0)?;
    let it = IterParams {
        layout,
        n_a,
        delta,
        beta,
        tau,
        sigma,
        mu,
        rows,
        table_vars,
        next,
    };
    security::check_iteration(choices, q, &it)?;
    Ok(it)
}

/// The split $r + m = $ `vars` that minimises the next witness of an iteration on this witness
/// (ties: the smaller $r$), with `extra` rows per chunk after the message ([`Layout::extra`]).
/// With a level ([`HachiChoices::security`]) only the splits whose fold keeps to it count: the
/// fold's knowledge error and Module-SIS of $\mathbf A$, $\mathbf B$ and $\mathbf D$ at the
/// split's widths ([`crate::security`]).
///
/// # Errors
/// [`Error::Parameter`] if no split is admissible.
pub fn best_layout(
    choices: &HachiChoices,
    q: u64,
    vars: usize,
    decomposed: bool,
    beta_s: u64,
    masked: bool,
    extra: usize,
) -> Result<Layout> {
    if vars > MAX_TABLE_VARS {
        return Err(too_large());
    }
    let delta = num_digits(q, choices.b)?;
    let ball = security::ball(choices);
    let mut best: Option<(usize, Layout)> = None;
    for r in 0..=vars {
        let layout = Layout {
            r,
            m: vars - r,
            decomposed,
            beta_s,
            masked,
            extra,
        };
        let Ok((_, tau, _, mu)) = witness_size(choices, delta, &layout) else {
            continue;
        };
        // The masks raise tau, so at a masked level a split can pass the sizes and fail
        // [`digits_fit`]. Without masks the schedule reports that case instead.
        if masked && !digits_fit(choices.b, tau, q) {
            continue;
        }
        if !security::split_keeps_level(choices, q, &layout, tau, delta, ball.as_ref()) {
            continue;
        }
        if best.is_none_or(|(size, _)| mu < size) {
            best = Some((mu, layout));
        }
    }
    best.map(|(_, l)| l).ok_or_else(|| match choices.security {
        Some(level) => Error::Parameter(format!(
            "no split of a witness of 2^{vars} ring elements keeps to {} bits (the fold's \
             knowledge error or Module-SIS of A, B or D)",
            level.lambda()
        )),
        None => Error::Parameter("no admissible split of the witness".into()),
    })
}

impl Schedule {
    /// Exactly `n` iterations on a first witness of layout `first`, for the extension degree
    /// $K = $ `k`.
    ///
    /// # Errors
    /// [`Error::Parameter`] if `n` exceeds [`HachiChoices::max_iterations`], if one of the
    /// iterations cannot be parametrised or fails the choices' level
    /// ([`crate::security::check_iteration`]), or if a masked witness has no iteration, which
    /// would send it in the clear.
    pub fn fixed(
        choices: &HachiChoices,
        q: u64,
        k: usize,
        first: Layout,
        n: usize,
    ) -> Result<Self> {
        if n == 0 && first.masked {
            return Err(Error::Parameter(
                "a masked witness needs at least one iteration".into(),
            ));
        }
        if n > choices.max_iterations {
            return Err(Error::Parameter(format!(
                "{n} iterations exceed max_iterations = {}",
                choices.max_iterations
            )));
        }
        let mut iterations = Vec::new();
        let mut current = first;
        for _ in 0..n {
            let it = iteration(choices, q, k, current)?;
            current = it.next;
            iterations.push(it);
        }
        Ok(Self {
            iterations,
            final_layout: current,
        })
    }

    /// The schedules the automatic rule chooses from: $0, 1, \dots$
    /// [`HachiChoices::max_iterations`] iterations on a first witness of layout `first`, for the
    /// extension degree $K = $ `k`, each a prefix of the next. It contains the schedule without
    /// iterations unless `first` is masked. The list ends early at the first iteration that cannot
    /// be parametrised (for example a fold bound beyond 64 bits) or fails the choices' level
    /// ([`crate::security::check_iteration`]), or whose next witness has the layout of an earlier
    /// final witness:
    /// the next layout depends only on the current one, so from there on every schedule has the
    /// final witness of an earlier one and strictly more words, and none can be the smallest.
    pub fn candidates(choices: &HachiChoices, q: u64, k: usize, first: Layout) -> Vec<Self> {
        let mut out = Vec::new();
        if !first.masked {
            out.push(Self {
                iterations: Vec::new(),
                final_layout: first,
            });
        }
        let mut current = first;
        let mut iterations = Vec::new();
        while iterations.len() < choices.max_iterations {
            let Ok(it) = iteration(choices, q, k, current) else {
                break;
            };
            if out.iter().any(|s| s.final_layout == it.next) {
                break;
            }
            current = it.next;
            iterations.push(it);
            out.push(Self {
                iterations: iterations.clone(),
                final_layout: current,
            });
        }
        out
    }
}

/// Checks the choices against $q$ and $k$.
///
/// # Errors
/// [`Error::Parameter`] unless $d$ is a power of two with $2k \mid d$, $3 \le b \le \min(q,$
/// [`MAX_BASE`]$)$ (so that the digits are distinct residues whose centred representatives are
/// the digits themselves, which the encoding of the final witness relies on, and fit the tables'
/// bytes, and that base 2's digits $\lbrace -1, 0 \rbrace$, which represent no positive value,
/// are left out), $1 \le \omega \le (q - 1)/2$, the heights are from 1 to [`MAX_HEIGHT`],
/// `max_iterations` $\le$ [`MAX_ITERATIONS`], `fixed_iterations` $\le$ `max_iterations`, $q
/// \equiv 5 \pmod 8$, and, with [`Hiding`], $1 \le \nu \le$ [`MAX_NU`], $1 \le n_A \le$
/// [`MAX_HEIGHT`], $1 \le \lambda \le$ [`MAX_LAMBDA`], $\phi \ge 1$, attempts of a fold below
/// `u32::MAX` ([`Hiding::attempts`]), and $b \le \sqrt{q/2}$ and $\omega < \sqrt q / (2 \sqrt
/// 2)$. These bounds keep every size of the layouts, schedules and encodings within a word, and
/// the attempts that the prover makes and that the knowledge error counts exact.
pub fn check(choices: &HachiChoices, q: u64, k: usize) -> Result<()> {
    let d = choices.d;
    if !d.is_power_of_two() || k == 0 || !d.is_multiple_of(2 * k) {
        return Err(Error::Parameter(format!(
            "the ring degree {d} must be a power of two divisible by 2k = {}",
            2 * k
        )));
    }
    if choices.b < 3 || choices.b > q.min(MAX_BASE) {
        // Base 2's balanced digits are {-1, 0}, which represent no positive value.
        return Err(Error::Parameter(format!(
            "3 <= b <= min(q, {MAX_BASE}) is needed"
        )));
    }
    if choices.omega == 0 || choices.omega > q.saturating_sub(1) / 2 {
        // Up to (q - 1)/2 the coefficients of a challenge are its centred residues.
        return Err(Error::Parameter(
            "1 <= omega <= (q - 1) / 2 is needed".into(),
        ));
    }
    if choices.max_iterations > MAX_ITERATIONS
        || choices
            .fixed_iterations
            .is_some_and(|n| n > choices.max_iterations)
    {
        return Err(Error::Parameter(format!(
            "fixed_iterations <= max_iterations <= {MAX_ITERATIONS} are needed"
        )));
    }
    let heights = [choices.n_a, choices.n_b, choices.n_d];
    if heights.iter().any(|n| !(1..=MAX_HEIGHT).contains(n)) {
        return Err(Error::Parameter(format!(
            "the matrix heights must be from 1 to {MAX_HEIGHT}"
        )));
    }
    if q % 8 != 5 {
        return Err(Error::Parameter(format!(
            "q = {q} must be 5 mod 8 (paper, Lemma 5)"
        )));
    }
    if let Some(h) = choices.hiding {
        if !(1..=MAX_NU).contains(&h.nu)
            || !(1..=MAX_HEIGHT).contains(&h.n_a)
            || !(1..=MAX_LAMBDA).contains(&h.lambda)
            || h.phi == 0
        {
            return Err(Error::Parameter(format!(
                "hiding needs 1 <= nu <= {MAX_NU}, 1 <= n_A <= {MAX_HEIGHT}, \
                 1 <= lambda <= {MAX_LAMBDA} and phi >= 1"
            )));
        }
        if h.attempts() == u32::MAX {
            // ceil(lambda M) + 1 would not fit: the attempts would not be counted exactly.
            return Err(Error::Parameter(format!(
                "hiding with lambda = {} and phi = {} needs ceil(lambda M) + 1 attempts of a fold, \
                 at least 2^32 - 1: a larger phi is needed",
                h.lambda, h.phi
            )));
        }
        let (q, b, omega) = (
            u128::from(q),
            u128::from(choices.b),
            u128::from(choices.omega),
        );
        if 2 * b * b > q || 8 * omega * omega >= q {
            return Err(Error::Parameter(
                "hiding needs b <= sqrt(q / 2) and omega < sqrt(q) / (2 sqrt(2))".into(),
            ));
        }
    }
    security::check_choices(choices, q, k)
}
