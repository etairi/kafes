//! The toy parameter sets of the tests and their inputs. The sets satisfy every relation that
//! `JindoParams::new` checks and have no security level. The prover's random source is ChaCha20
//! seeded with a known value, so that the tests repeat: that hides nothing, and only tests may do
//! it.

#![allow(dead_code)]

use kafes_jindo::params::ntt_primes;
use kafes_jindo::{Choices, Commitment, Fp, JindoParams, JindoPcs, Opening, Proof, Zp};
use kafes_sampling::ShakePrg;
use rand::SeedableRng;
use rand_chacha::ChaCha20Rng;

/// A field of 128 bits: $p = b^4 + 1$ with $b = 4294967244$, so $\gamma = d/4$.
pub const FIELD_128: (u64, u32) = (4294967244, 4);
/// A field of 256 bits: $p = b^8 + 1$ with $b = 4294967276$, so $\gamma = d/8$.
pub const FIELD_256: (u64, u32) = (4294967276, 8);
/// The reference implementation's field of 128 bits, $b = 60256$, $k = 8$.
pub const FIELD_128_SMALL_B: (u64, u32) = (60256, 8);

/// The shape of a toy set.
#[derive(Clone, Copy, Debug)]
pub struct Toy {
    pub field: (u64, u32),
    pub d: usize,
    pub m0: usize,
    pub m1: usize,
    pub n0: usize,
    pub mu: usize,
    pub kappa: usize,
    pub nu: usize,
    pub batch: usize,
}

impl Toy {
    /// $d = 64$, $m_0 = m_1 = n_0 = 2$, ranks 1, batches of up to 3.
    pub const fn small(field: (u64, u32)) -> Self {
        Self {
            field,
            d: 64,
            m0: 2,
            m1: 2,
            n0: 2,
            mu: 1,
            kappa: 1,
            nu: 1,
            batch: 3,
        }
    }

    /// $d = 64$, $m_0 = 4$, $m_1 = 2$, $n_0 = 4$, $\mu = 2$, $\kappa = 3$, $\nu = 2$: several rows in
    /// every matrix, batches of up to 2.
    pub const fn ranks(field: (u64, u32)) -> Self {
        Self {
            field,
            d: 64,
            m0: 4,
            m1: 2,
            n0: 4,
            mu: 2,
            kappa: 3,
            nu: 2,
            batch: 2,
        }
    }

    /// The choices: $q$ of two primes of 50 bits, $q_o$ of two of 49, $B_t = B_u = 2^{40}$,
    /// $B_\chi = b$, $w = 8$, $\ln M = 1/4$, 32 attempts and the least $\sigma$.
    pub fn choices(&self) -> Choices {
        let (b, k) = self.field;
        let mut c = Choices {
            b,
            k,
            d: self.d,
            m0: self.m0,
            m1: self.m1,
            n0: self.n0,
            mu: self.mu,
            kappa: self.kappa,
            nu: self.nu,
            q: ntt_primes(self.d, 50, 2, &[]).unwrap(),
            q_o: ntt_primes(self.d, 49, 2, &[]).unwrap(),
            log_bt: 40,
            log_bu: 40,
            chi: b,
            weight: 8,
            sigma: 16,
            log_m: (1, 4),
            attempts: 32,
            batch: self.batch,
        };
        c.sigma = c.least_sigma().unwrap();
        c
    }

    /// The scheme, with the public matrices of the seed of 32 zero bytes.
    pub fn pcs(&self) -> JindoPcs {
        JindoPcs::new(JindoParams::new(self.choices()).unwrap(), &[0; 32]).unwrap()
    }
}

/// `len` uniform field elements of the stream of the seed of 32 bytes `tag`, the domain
/// `test/elements` and `index`.
pub fn elements(field: &Zp, tag: u8, index: u64, len: usize) -> Vec<Fp> {
    let mut prg = ShakePrg::new(&[tag; 32], b"test/elements", index);
    (0..len).map(|_| field.random(&mut prg).unwrap()).collect()
}

/// A seed for the prover's random source.
pub fn seed(tag: u8, index: usize) -> [u8; 32] {
    let mut s = [tag; 32];
    s[..8].copy_from_slice(&(index as u64).to_le_bytes());
    s
}

/// The prover's random source for the tests: ChaCha20 from [`seed`].
pub fn rng(tag: u8, index: usize) -> ChaCha20Rng {
    ChaCha20Rng::from_seed(seed(tag, index))
}

/// $f(\mathbf x) = \sum_i f_i \prod_k x_k^{i_k}$ with $X_0$ the least significant bit, by the
/// monomials.
pub fn evaluate(field: &Zp, coeffs: &[Fp], x: &[Fp]) -> Fp {
    let mut mono = vec![field.one()];
    for xk in x {
        let high: Vec<Fp> = mono.iter().map(|m| field.mul(m, xk)).collect();
        mono.extend(high);
    }
    coeffs.iter().zip(&mono).fold(field.zero(), |acc, (c, m)| {
        field.add(&acc, &field.mul(c, m))
    })
}

/// An honest batch: `batch` random polynomials of the stream `tag`, their commitments and
/// openings, a random point, the values and the proof.
pub struct Honest {
    pub pcs: JindoPcs,
    pub coeffs: Vec<Vec<Fp>>,
    pub commitments: Vec<Commitment>,
    pub openings: Vec<Opening>,
    pub point: Vec<Fp>,
    pub values: Vec<Fp>,
    pub proof: Proof,
}

pub const CONTEXT: [u8; 32] = [7; 32];

impl Honest {
    pub fn new(toy: Toy, batch: usize, tag: u8) -> Self {
        let pcs = toy.pcs();
        let field = pcs.field().clone();
        let n = pcs.params().len();
        let coeffs: Vec<Vec<Fp>> = (0..batch)
            .map(|i| elements(&field, tag, i as u64, n))
            .collect();
        let point = elements(&field, tag, 1000, pcs.params().vars());
        Self::with(pcs, coeffs, point, tag)
    }

    pub fn with(pcs: JindoPcs, coeffs: Vec<Vec<Fp>>, point: Vec<Fp>, tag: u8) -> Self {
        let mut commitments = Vec::new();
        let mut openings = Vec::new();
        for (i, f) in coeffs.iter().enumerate() {
            let (c, o) = pcs.commit(f, &mut rng(tag, i)).unwrap();
            commitments.push(c);
            openings.push(o);
        }
        let refs: Vec<&Opening> = openings.iter().collect();
        let (values, proof) = pcs
            .prove(&refs, &point, &CONTEXT, &mut rng(tag, 999))
            .unwrap();
        Self {
            pcs,
            coeffs,
            commitments,
            openings,
            point,
            values,
            proof,
        }
    }

    pub fn verify(&self, proof: &Proof) -> Result<(), kafes_jindo::VerifyError> {
        self.pcs.verify(
            &self.commitments,
            &self.point,
            &self.values,
            proof,
            &CONTEXT,
        )
    }
}
