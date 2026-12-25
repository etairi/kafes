//! Pinned bytes: the SHA-256 of the commitments, the values and the proof of a batch at fixed
//! inputs and seeded random sources, for toy sets of fields of 128 to 1024 bits (2 to 16 limbs,
//! $k$ = 4 to 32), for the presets that the benchmarks measure, and for the parameters of the
//! reference implementation that `docs/performance.md` compares ($d = 1024$, primes below
//! $2^{51}$). They were recorded with kafes-jindo 0.1.0, before the arithmetic was optimized, and
//! an optimized path must not change a byte. Like `outputs_are_pinned` in `tests/pcs.rs`, these are regression values of this
//! implementation, not independent known answers. The digests do not depend on the number of
//! threads or on the feature `parallel`, and the tests run both ways.

mod common;

use common::{CONTEXT, FIELD_128, FIELD_128_SMALL_B, FIELD_256, Honest, Toy, elements};
use kafes_jindo::{Choices, JindoParams, JindoPcs, PresetField, Security};
use sha2::{Digest, Sha256};

/// SHA-256 of the commitments' bytes, the values' bytes and the proof's bytes, in hexadecimal.
fn digest(h: &Honest) -> String {
    let mut hasher = Sha256::new();
    for c in &h.commitments {
        hasher.update(h.pcs.commitment_to_bytes(c).unwrap());
    }
    for v in &h.values {
        hasher.update(h.pcs.field().to_bytes(v));
    }
    hasher.update(h.pcs.proof_to_bytes(&h.proof).unwrap());
    hasher
        .finalize()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

/// Every case whose digest differs from its pinned value, named.
fn mismatches(cases: &[(String, String, &str)]) -> Vec<String> {
    cases
        .iter()
        .filter(|(_, got, pinned)| got != pinned)
        .map(|(name, got, pinned)| format!("{name}: {got}, pinned {pinned}"))
        .collect()
}

/// The fields of the toy sets beyond those of `common`: 131 bits (three limbs, $k = 4$), 440 bits
/// (seven limbs, $k = 16$), 512 bits (eight limbs, $k = 16$) and 1024 bits (sixteen limbs,
/// $k = 32$), from the unit tests of the field.
const FIELD_131: (u64, u32) = (6361391006, 4);
const FIELD_440: (u64, u32) = (181765148, 16);
const FIELD_512: (u64, u32) = (4294967246, 16);
const FIELD_1024: (u64, u32) = (4294967122, 32);

#[test]
fn toy_sets_are_pinned() {
    let cases: [(&str, Toy, usize, u8, &str); 10] = [
        (
            "small 128 k4, one",
            Toy::small(FIELD_128),
            1,
            200,
            "2db8b951f90b0e0fe1fc7a87683c7201fbbc1251586e693cdf0455be3ba63b5f",
        ),
        (
            "small 128 k4, three",
            Toy::small(FIELD_128),
            3,
            201,
            "ee8be3427aa0e1532abecb2fa40c46c234bbf0a0f96ed5fda858c718484099dd",
        ),
        (
            "small 128 b60256, two",
            Toy::small(FIELD_128_SMALL_B),
            2,
            202,
            "061b025cb8dac89fff6afd270d540b585507c892b774adf9fdebb1c87f408946",
        ),
        (
            "small 131, two",
            Toy::small(FIELD_131),
            2,
            203,
            "2d2ac7963ca71c82e3ee52d565e491e8a3eb1b46eb8cb8a9d11751fef957236f",
        ),
        (
            "small 256, three",
            Toy::small(FIELD_256),
            3,
            204,
            "03f91ca3dd2da073fcef78f542ea193d6607e8c361b7af417c75bc382b838b95",
        ),
        (
            "small 440, one",
            Toy::small(FIELD_440),
            1,
            205,
            "d1fa24078031795e86a4da6987bd3cb5f0dc5997d6ab035845cdbcad89ac748d",
        ),
        (
            "small 512, two",
            Toy::small(FIELD_512),
            2,
            206,
            "936a9766ddec8ab7a8c1dee0671dadbb8027a0fa301ebdf943203104e8a4d2f3",
        ),
        (
            "small 1024, one",
            Toy::small(FIELD_1024),
            1,
            207,
            "757c1de9b75056b18901e0decc6a78f05dcf97134de2c103e3303475ab82f5d8",
        ),
        (
            "ranks 128 k4, two",
            Toy::ranks(FIELD_128),
            2,
            208,
            "4e74b2372398b23867374667fb7972ca3cd1232339e43e32f35efc7bec3d361c",
        ),
        (
            "ranks 256, two",
            Toy::ranks(FIELD_256),
            2,
            209,
            "eb3663e8783ab375d34eb0206463b46ac97a0e57cce08ab8e822ad7948d5271c",
        ),
    ];
    let digests: Vec<(String, String, &str)> = cases
        .iter()
        .map(|(name, toy, batch, tag, pinned)| {
            let h = Honest::new(*toy, *batch, *tag);
            assert_eq!(h.verify(&h.proof), Ok(()), "{name}");
            (name.to_string(), digest(&h), *pinned)
        })
        .collect();
    let wrong = mismatches(&digests);
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A proof at a preset, pinned: the polynomial and the point from the stream of `tag`.
fn preset_digest(field: PresetField, vars: usize, level: Security, tag: u8) -> String {
    let pcs = JindoPcs::new(JindoParams::preset(field, vars, level).unwrap(), &[0; 32]).unwrap();
    let f = pcs.field().clone();
    let coeffs = elements(&f, tag, 0, pcs.params().len());
    let point = elements(&f, tag, 1, vars);
    let h = Honest::with(pcs, vec![coeffs], point, tag);
    assert_eq!(
        h.pcs
            .verify(&h.commitments, &h.point, &h.values, &h.proof, &CONTEXT),
        Ok(()),
        "{field:?} {vars}"
    );
    digest(&h)
}

/// The presets of the benchmarks at $2^{16}$ coefficients.
#[test]
fn presets_of_16_variables_are_pinned() {
    let cases = [
        (
            PresetField::P128K4,
            Security::bits100(),
            210,
            "86e2bbd5abcc80d80bd2bcfa410cafda1a92560b8c49ee1ba4bc7158fbc80567",
        ),
        (
            PresetField::P255K8,
            Security::bits128(),
            211,
            "554f33dacc7e50a1a30991f270460a5998d4308b9ef3aeea27602928eb20d4f1",
        ),
    ];
    let digests: Vec<(String, String, &str)> = cases
        .iter()
        .map(|(field, level, tag, pinned)| {
            (
                format!("{field:?} {} bits, 16", level.lambda()),
                preset_digest(*field, 16, *level, *tag),
                *pinned,
            )
        })
        .collect();
    let wrong = mismatches(&digests);
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The other fields and levels at $2^{16}$ coefficients.
#[test]
#[ignore = "four presets of 2^16 coefficients"]
fn other_presets_of_16_variables_are_pinned() {
    let cases = [
        (
            PresetField::P128K8,
            Security::bits100(),
            212,
            "02e05bb112adef925c57ca7317bb5cb008027b6711959c12274b35fa3bc8d62b",
        ),
        (
            PresetField::P255K8,
            Security::bits100(),
            213,
            "c94d773922a1bb2ff8fee52a33216ceb200f68dd7e9174dc00fd07ed0a851cd9",
        ),
        (
            PresetField::P512K16,
            Security::bits100(),
            214,
            "b5dd9e04d7a08c0312eed7360f24792a3ff2d5f32c90d0fac0d3a8f654b6140b",
        ),
        (
            PresetField::P512K16,
            Security::bits128(),
            215,
            "20d60e3aef00b4e8951e8553dcd9c2457f04d17f93ab966d8953605a880b5674",
        ),
    ];
    let digests: Vec<(String, String, &str)> = cases
        .iter()
        .map(|(field, level, tag, pinned)| {
            (
                format!("{field:?} {} bits, 16", level.lambda()),
                preset_digest(*field, 16, *level, *tag),
                *pinned,
            )
        })
        .collect();
    let wrong = mismatches(&digests);
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The presets of the benchmarks at $2^{20}$ coefficients.
#[test]
#[ignore = "two presets of 2^20 coefficients"]
fn presets_of_20_variables_are_pinned() {
    let cases = [
        (
            PresetField::P128K4,
            Security::bits100(),
            216,
            "3d7c324d671974e043f36ae03b2229f4dc76512ed6d100d95c93b8748bf2c22f",
        ),
        (
            PresetField::P255K8,
            Security::bits128(),
            217,
            "417e3817bd5f2c6abcab51df3281e6ffb150260e52f90abc45b223ce0887146a",
        ),
    ];
    let digests: Vec<(String, String, &str)> = cases
        .iter()
        .map(|(field, level, tag, pinned)| {
            (
                format!("{field:?} {} bits, 20", level.lambda()),
                preset_digest(*field, 20, *level, *tag),
                *pinned,
            )
        })
        .collect();
    let wrong = mismatches(&digests);
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The parameters of the reference implementation (ringo-snark 3067427, `NewParameters(2^vars,
/// 1)`) as explicit values, as `docs/performance.md` compares them: $d = 1024$, its split, rows and
/// columns as $m_0, m_1, n_0$, its ranks, rounding divisors and mask width, weight 35 and $\ln M =
/// 0.183$, with primes of $q$ and $q_o$ of the reference's sizes or, where this crate's relations
/// need more, the fewest bits more.
fn reference(vars: usize) -> Choices {
    let b = 3611623616;
    let (m0, m1, n0, log_bt, q, q_o, sigma): (usize, usize, usize, u32, [u64; 2], [u64; 2], u64) =
        match vars {
            16 => (
                8,
                16,
                4,
                41,
                [1125899906826241, 1125899906820097],
                [4398046504961, 4398046486529],
                24848518976998016,
            ),
            20 => (
                16,
                64,
                8,
                40,
                [2251799813640193, 2251799813632001],
                [17592186028033, 17592185997313],
                120098318869921632,
            ),
            _ => panic!("no reference parameters for {vars} variables"),
        };
    Choices {
        b,
        k: 8,
        d: 1024,
        m0,
        m1,
        n0,
        mu: 4,
        kappa: 3,
        nu: 4,
        q: q.to_vec(),
        q_o: q_o.to_vec(),
        log_bt,
        log_bu: 49,
        chi: b,
        weight: 35,
        sigma,
        log_m: (183, 1000),
        attempts: 128,
        batch: 1,
    }
}

/// A proof at the reference's parameters, pinned as the presets are.
fn reference_digest(vars: usize, tag: u8) -> String {
    let pcs = JindoPcs::new(JindoParams::new(reference(vars)).unwrap(), &[0; 32]).unwrap();
    let f = pcs.field().clone();
    let coeffs = elements(&f, tag, 0, pcs.params().len());
    let point = elements(&f, tag, 1, vars);
    let h = Honest::with(pcs, vec![coeffs], point, tag);
    assert_eq!(
        h.pcs
            .verify(&h.commitments, &h.point, &h.values, &h.proof, &CONTEXT),
        Ok(()),
        "reference, {vars}"
    );
    digest(&h)
}

/// The reference's parameters at $2^{16}$ coefficients: $d = 1024$ and primes of 42 to 50 bits.
#[test]
fn reference_parameters_of_16_variables_are_pinned() {
    let digests = [(
        "reference, 16".to_string(),
        reference_digest(16, 220),
        "41a2c16681fe1d8f8872cb4ee9ea7c2425e1ed045502c4a2d3132d8d5e08434e",
    )];
    let wrong = mismatches(&digests);
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The reference's parameters at $2^{20}$ coefficients.
#[test]
#[ignore = "the reference's parameters at 2^20 coefficients"]
fn reference_parameters_of_20_variables_are_pinned() {
    let digests = [(
        "reference, 20".to_string(),
        reference_digest(20, 221),
        "22ae35efc14037de1cae4bf242cb515d766b3b4e730413ebfda6ae28e1109fa4",
    )];
    let wrong = mismatches(&digests);
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
