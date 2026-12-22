//! `HachiPcs::new` on any choices and modulus, and on the schemes it makes the layouts, schedules
//! and word counts of any sizes, with `params::check`, `Schedule::fixed` and
//! `Schedule::candidates` on the layouts that the scheme gives. The first byte chooses the
//! extension degree, 1, 2, 4 or 8, and the input the rest, each value from a small range most of
//! the time and from a wide range otherwise, with no level or one of 100 or 128 bits, whose checks
//! (masks among them) then run on the choices and on every schedule. Nothing panics, `HachiPcs::new` refuses with a
//! parameter error what `params::check` refuses, a layout covers its size, and a schedule keeps
//! within `max_iterations` and has the fixed number of iterations if one is set.
//!
//! The wide ranges go beyond what the scheme takes: up to 130 variables and vectors of $2^{63}$
//! elements (the layouts stop at $2^{48}$ ring elements, `params::MAX_TABLE_VARS`), heights and
//! bases up to `u64::MAX` (`params::check` stops at `MAX_HEIGHT` and `MAX_BASE`), and $\lambda$
//! up to `u32::MAX` (`MAX_LAMBDA`), where the size computations once overflowed: every refusal is
//! an error, never a panic.
#![no_main]

use kafes_hachi::params::{self, Hiding, Schedule};
use kafes_hachi::{Error, HachiChoices, HachiPcs, Security};
use kafes_math::zq::is_prime;
use libfuzzer_sys::fuzz_target;

/// The bytes of the input, read in order, and zeros once they run out.
struct Input<'a>(&'a [u8]);

impl Input<'_> {
    fn byte(&mut self) -> u8 {
        match self.0.split_first() {
            Some((b, rest)) => {
                self.0 = rest;
                *b
            }
            None => 0,
        }
    }

    /// The next `bytes` bytes as a little-endian number.
    fn number(&mut self, bytes: u32) -> u64 {
        (0..bytes).fold(0, |acc, i| acc | u64::from(self.byte()) << (8 * i))
    }

    /// A number of 1, 2, 4 or 8 bytes, the next byte choosing.
    fn any(&mut self) -> u64 {
        let bytes = 1 << (self.byte() % 4);
        self.number(bytes)
    }

    /// `low` plus a number below `small` three times in four, and otherwise a number below
    /// `wide`.
    fn mostly(&mut self, low: u64, small: u8, wide: u64) -> u64 {
        if self.byte() % 4 == 3 {
            self.any() % wide
        } else {
            low + u64::from(self.byte() % small)
        }
    }
}

/// The most variables the target draws.
const MAX_VARS: u8 = 130;
/// The longest vectors the target draws: $2^{63}$ elements.
const MAX_LEN_BITS: u8 = 63;
/// The heights the target draws are below this, $n_A$ of the masks included.
const MAX_HEIGHT: u64 = u64::MAX;
/// The bases and challenge radii the target draws are below this.
const MAX_BASE: u64 = u64::MAX;
/// The values of $\lambda$ the target draws are below this.
const MAX_LAMBDA: u64 = 1 << 32;

/// Primes 5 mod 8 at the edges of what the test choices take (`tests/edges.rs`): the smallest,
/// the smallest with one and with two iterations and with masks, the moduli of the tests, and the
/// largest below $2^{63}$.
const MODULI: [u64; 9] = [
    5,
    29,
    349,
    87_421,
    8_388_637,
    536_871_029,
    8_589_934_621,
    6_618_259_129_420_972_141,
    9_223_372_036_854_775_549,
];

/// One of `MODULI` half the time, otherwise the first prime 5 mod 8 within $2^{12}$ of any
/// number, or that number if there is none.
fn modulus(input: &mut Input) -> u64 {
    if input.byte().is_multiple_of(2) {
        return MODULI[usize::from(input.byte()) % MODULI.len()];
    }
    let start = input.any();
    let first = start.checked_add((13 - start % 8) % 8);
    (0..512u64)
        .filter_map(|i| first?.checked_add(8 * i))
        .find(|q| is_prime(*q))
        .unwrap_or(start)
}

/// Any choices: each from its usual range three times in four.
fn choices(input: &mut Input) -> HachiChoices {
    let d = if input.byte() % 4 == 3 {
        input.number(2) as usize
    } else {
        1 << (input.byte() % 14)
    };
    let b = input.mostly(2, 255, MAX_BASE);
    let omega = input.mostly(1, 8, MAX_BASE);
    let n_a = input.mostly(1, 4, MAX_HEIGHT) as usize;
    let n_b = input.mostly(1, 4, MAX_HEIGHT) as usize;
    let n_d = input.mostly(1, 4, MAX_HEIGHT) as usize;
    let max_iterations = input.mostly(0, 70, u64::MAX) as usize;
    let fixed_iterations = match input.byte() % 3 {
        0 => None,
        _ => Some(input.mostly(0, 70, u64::MAX) as usize),
    };
    // No level, or one of the two, whose checks (masks among them) run on every schedule.
    let security = match input.byte() % 3 {
        0 => None,
        1 => Some(Security::bits100()),
        _ => Some(Security::bits128()),
    };
    let hiding = (input.byte() % 2 == 1).then(|| Hiding {
        nu: input.mostly(1, 4, 1 << 16) as usize,
        n_a: input.mostly(1, 4, MAX_HEIGHT) as usize,
        lambda: input.mostly(1, 255, MAX_LAMBDA) as u32,
        phi: input.mostly(1, 32, 1 << 32) as u32,
    });
    HachiChoices {
        d,
        b,
        omega,
        n_a,
        n_b,
        n_d,
        max_iterations,
        fixed_iterations,
        hiding,
        security,
        ..HachiChoices::toy(16)
    }
}

/// A length of a vector: of up to two bytes, or a power of two up to $2^{63}$.
fn length(input: &mut Input) -> usize {
    if input.byte() % 2 == 1 {
        1 << (input.byte() % (MAX_LEN_BITS + 1))
    } else {
        input.number(2) as usize
    }
}

/// Checks a schedule against the choices, and that a word count comes with a schedule.
fn check_schedule(
    choices: &HachiChoices,
    schedule: &Result<Schedule, Error>,
    words: &Result<usize, Error>,
) {
    if let Ok(s) = schedule {
        assert!(s.iterations.len() <= choices.max_iterations);
        if let Some(n) = choices.fixed_iterations {
            assert_eq!(s.iterations.len(), n);
        }
    }
    if words.is_ok() {
        assert!(schedule.is_ok());
    }
}

fn run<const K: usize>(input: &mut Input) {
    let q = modulus(input);
    let choices = choices(input);
    let pcs = HachiPcs::<K>::new(q, choices.clone());
    if params::check(&choices, q, K).is_err() {
        assert!(matches!(pcs, Err(Error::Parameter(_))));
        return;
    }
    let Ok(pcs) = pcs else {
        return;
    };
    let vars = usize::from(input.byte() % (MAX_VARS + 1));
    let len = length(input);
    let lens = [length(input), length(input)];
    let (alpha, kappa, d) = (pcs.ctx().alpha(), pcs.ctx().kappa(), pcs.ctx().d());
    let _ = pcs.commitment_words();
    let schedules = |layout: kafes_hachi::Layout| {
        for n in 0..3 {
            let _ = Schedule::fixed(&choices, q, K, layout, n);
        }
        for s in Schedule::candidates(&choices, q, K, layout) {
            assert!(s.iterations.len() <= choices.max_iterations);
            match s.iterations.first() {
                Some(it) => assert_eq!(it.layout, layout),
                None => assert_eq!(s.final_layout, layout),
            }
        }
    };
    if let Ok(layout) = pcs.multilinear_layout(vars) {
        assert_eq!(layout.r + layout.m + alpha, vars);
        schedules(layout);
    }
    check_schedule(
        &choices,
        &pcs.multilinear_schedule(vars),
        &pcs.multilinear_proof_words(vars),
    );
    if let Ok(layout) = pcs.multilinear_ext_layout(vars) {
        assert_eq!(layout.r + layout.m + alpha, vars + kappa);
        schedules(layout);
    }
    check_schedule(
        &choices,
        &pcs.multilinear_ext_schedule(vars),
        &pcs.multilinear_ext_proof_words(vars),
    );
    if let Ok(layout) = pcs.vector_layout(len) {
        assert_eq!(layout.r, 0);
        let room = 1usize
            .checked_shl(layout.m as u32)
            .and_then(|n| n.checked_mul(d / K));
        assert!(room.is_none_or(|n| n >= len));
        schedules(layout);
    }
    check_schedule(
        &choices,
        &pcs.vector_schedule(len),
        &pcs.vector_proof_words(len),
    );
    let _ = pcs.merged_layout(vars, lens);
    check_schedule(
        &choices,
        &pcs.merged_schedule(vars, lens),
        &pcs.merged_proof_words(vars, lens),
    );
}

fuzz_target!(|data: &[u8]| {
    let mut input = Input(data);
    match input.byte() % 4 {
        0 => run::<1>(&mut input),
        1 => run::<2>(&mut input),
        2 => run::<4>(&mut input),
        _ => run::<8>(&mut input),
    }
});
