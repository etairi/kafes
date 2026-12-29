//! The parameter tables of `docs/parameters.md`: for each modulus and degree, the parameters of
//! the rule ([`Params::derive`]) at 128 bits ([`Security::bits128`], the default) or 100 bits
//! ([`Security::bits100`]), or of the reference's rule ([`Params::derive_first`] with
//! [`Security::REFERENCE`]), with the sizes they imply.
//!
//! `cargo run --release -p kafes-greyhound --example params -- [128|100|reference]` prints one
//! markdown row per case: $\log_2$ of the degree, the bits of $q$, $m$, $n$, $f$, $b$, $f_u$,
//! $b_u$, $\kappa$, $\kappa_1$, the rule's bound on the witness norm $\beta$ (the reference's
//! prediction for its rule), the commitment's bytes, the front end's bytes, jali's prediction of
//! its LaBRADOR proof for that bound (its planner, `jali_labrador::predicted_proof_bytes`, before
//! the proof exists), and their sum. `GREYHOUND_F=f` fixes the expansion factor
//! ([`Params::with_expansion`]) instead of taking the best. Nothing is committed or proven, but
//! the rule runs jali's planner for each expansion factor, whose memory grows with the norm: with
//! `reference`, the row of $q = 2^{62} - 171$ and degree $2^{16}$ takes 52 GB.
use kafes_greyhound::{Commitment, FrontProof, Layout, Params, Security};

/// $2^{32} - 99$, $2^{48} - 59$, $2^{56} - 27$ (the reference's modulus for `LOGQ = 56`) and
/// $2^{62} - 171$: primes $\equiv 5 \pmod 8$.
const MODULI: [u64; 4] = [
    4_294_967_197,
    281_474_976_710_597,
    72_057_594_037_927_909,
    4_611_686_018_427_387_733,
];

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let level = std::env::args().nth(1);
    let reference = level.as_deref() == Some("reference");
    let security = match level.as_deref() {
        Some("reference") => Security::REFERENCE,
        Some("100") => Security::bits100(),
        _ => Security::bits128(),
    };
    let fixed: Option<usize> = std::env::var("GREYHOUND_F")
        .ok()
        .map(|f| f.parse())
        .transpose()?;
    println!(
        "| log degree | q bits | m | n | f | b | f_u | b_u | κ | κ₁ | β | commitment | front end | LaBRADOR (predicted) | proof (predicted) |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|");
    for q in MODULI {
        let bits = 64 - q.leading_zeros();
        let ring = jali_labrador::Rq::new(q, 64)?;
        for log in [10u32, 12, 16, 20, 21, 23, 25] {
            let len = 1usize << (log - 6);
            let derived = match (fixed, reference) {
                (Some(f), _) => Params::with_expansion(len, q, security, f),
                (None, true) => Params::derive_first(len, q, security),
                (None, false) => Params::derive(len, q, security),
            };
            let p = match derived {
                Ok(p) => p,
                Err(e) => {
                    println!("| {log} | {bits} | {e} |");
                    continue;
                }
            };
            let norm_sq = if reference && fixed.is_none() {
                u128::from(p.predicted_norm_sq(&security.challenges))
            } else {
                p.norm_bound_sq(&security.challenges).ceil() as u128
            };
            let layout = Layout::choose(&p.witness_lengths());
            let (com, front) = (Commitment::encoded_len(&p), FrontProof::encoded_len(&p));
            // jali's planner may find no levels for a statement (its error in the row).
            let (labrador, total) = match jali_labrador::predicted_proof_bytes(
                &ring,
                layout.r,
                layout.n,
                norm_sq,
                &security.labrador,
            ) {
                Ok(bytes) => (bytes.to_string(), (front + bytes).to_string()),
                Err(e) => (e.to_string(), "–".to_string()),
            };
            println!(
                "| {log} | {bits} | {} | {} | {} | {} | {} | {} | {} | {} | {:.0} | {com} | {front} | {labrador} | {total} |",
                p.m,
                p.n,
                p.f,
                p.b,
                p.fu,
                p.bu,
                p.kappa,
                p.kappa1,
                (norm_sq as f64).sqrt(),
            );
        }
    }
    Ok(())
}
