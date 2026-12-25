//! Pinned bytes and verdicts: the SHA-256 of the commitment, the value and the proof of an opening
//! at fixed inputs, and the SHA-256 of the verifier's verdicts on that proof, on the opening with a
//! changed value, point, context or commitment, and on copies of the proof with one bit flipped at
//! spread positions, for the schedules of the unit tests and for the four presets. Those of the
//! test schedules and of the presets of 2^16 and 2^20 were recorded with kafes-akita 0.1.0, before
//! its arithmetic was optimized, those of the presets of 2^22 and 2^24 with their presets of 0.2.0,
//! and an optimized prover or verifier must not change a byte or a verdict. These are regression values of this
//! implementation, not independent known answers. They do not depend on the number of threads, on
//! the feature `parallel` or on the vector instructions (`KAFES_SCALAR`), and the tests run every
//! way (docs/testing.md). With `KAFES_AKITA_VERDICTS` set, every verdict is printed.

use kafes_akita::{
    Akita, Commitment, D64, Ext, Family, Level, MODULUS, OpeningMethod, Schedule, Security,
    Terminal,
};
use kafes_sampling::ShakePrg;
use kafes_sampling::uniform::uniform_mod_q;
use sha2::{Digest, Sha256};

/// The family of the tests' packing folds: $d = 16$, eight coefficients $\pm 1$ and four $\pm 2$.
fn d16() -> Family {
    Family::new(16, 8, 4).unwrap()
}

/// The root fold of the unit tests' schedules (`src/testing.rs`), with the ranks of $\mathbf A$,
/// $\mathbf B$ and $\mathbf D$.
fn root_level(ranks: (usize, usize, usize)) -> Level {
    Level {
        d_a: 128,
        method: OpeningMethod::Packing { d_car: 16 },
        n_a: ranks.0,
        block: 4,
        b_open: 16,
        d_b: 32,
        n_b: ranks.1,
        slices: 2,
        family: d16(),
        b_fold: 16,
        fold_digits: 3,
        d_d: 32,
        n_d: ranks.2,
        b_quot: 16,
        b_range: 16,
        nonces: 16,
        compressed: true,
    }
}

/// The second fold of the unit tests' schedules.
fn second_level(compressed: bool) -> Level {
    Level {
        d_a: 64,
        method: OpeningMethod::Packing { d_car: 16 },
        n_a: 1,
        block: 64,
        b_open: 8,
        d_b: 64,
        n_b: 2,
        slices: 1,
        family: d16(),
        b_fold: 8,
        fold_digits: 4,
        d_d: 64,
        n_d: 2,
        b_quot: 8,
        b_range: 8,
        nonces: 16,
        compressed,
    }
}

/// The third fold of the unit tests' schedules, by the evaluation trace.
fn third_level(compressed: bool) -> Level {
    Level {
        d_a: 64,
        method: OpeningMethod::Trace,
        n_a: 1,
        block: 32,
        b_open: 16,
        d_b: 64,
        n_b: 1,
        slices: 1,
        family: D64,
        b_fold: 16,
        fold_digits: 4,
        d_d: 64,
        n_d: 1,
        b_quot: 16,
        b_range: 16,
        nonces: 16,
        compressed,
    }
}

/// The terminal of the unit tests' schedules.
fn terminal(n_a: usize, blocks: u64, b_range: u64) -> Terminal {
    Terminal {
        d_a: 64,
        n_a,
        block: 32,
        family: D64,
        bound: blocks * D64.l1() * b_range,
        nonces: 16,
    }
}

/// The schedules of the unit tests, and the root at the largest compressed image of the paper's
/// Table 10 (`a_commitment_takes_128_bytes_at_the_largest_image` in `src/pcs/tests.rs`).
fn test_schedules() -> Vec<(&'static str, Schedule)> {
    let schedule = |levels: Vec<Level>, terminal: Terminal| Schedule {
        variables: 12,
        base: 16,
        levels,
        terminal,
    };
    let largest = Level {
        d_a: 512,
        method: OpeningMethod::Packing { d_car: 64 },
        n_a: 1,
        block: 1,
        b_open: 16,
        d_b: 256,
        n_b: 1,
        slices: 8,
        family: D64,
        b_fold: 16,
        fold_digits: 4,
        d_d: 256,
        n_d: 1,
        b_quot: 16,
        b_range: 16,
        nonces: 16,
        compressed: true,
    };
    vec![
        (
            "one fold",
            schedule(vec![root_level((2, 2, 2))], terminal(2, 32, 16)),
        ),
        (
            "two folds",
            schedule(
                vec![root_level((1, 1, 1)), second_level(false)],
                terminal(1, 32, 8),
            ),
        ),
        (
            "two folds, compressed",
            schedule(
                vec![root_level((1, 1, 1)), second_level(true)],
                terminal(1, 32, 8),
            ),
        ),
        (
            "three folds",
            schedule(
                vec![
                    root_level((1, 1, 1)),
                    second_level(false),
                    third_level(false),
                ],
                terminal(1, 32, 16),
            ),
        ),
        (
            "three folds, two compressed",
            schedule(
                vec![
                    root_level((1, 1, 1)),
                    second_level(true),
                    third_level(false),
                ],
                terminal(1, 32, 16),
            ),
        ),
        (
            "three folds, compressed",
            schedule(
                vec![root_level((1, 1, 1)), second_level(true), third_level(true)],
                terminal(1, 32, 16),
            ),
        ),
        (
            "the largest image",
            schedule(
                vec![largest],
                Terminal {
                    block: 64,
                    ..terminal(1, 64, 16)
                },
            ),
        ),
    ]
}

/// `count` residues of the stream `index` of the tag.
fn residues(tag: u8, index: u64, count: usize) -> Vec<u64> {
    let mut prg = ShakePrg::new(&[tag; 32], b"kafes-akita/test/pinned", index);
    uniform_mod_q(&mut prg, MODULUS, count).unwrap()
}

/// SHA-256 in hexadecimal.
fn hex(hasher: Sha256) -> String {
    hasher
        .finalize()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

/// The 16 bytes of an element of $E$, its coordinates as 4 bytes little-endian each.
fn element_bytes(x: &Ext<4>) -> Vec<u8> {
    x.0.iter()
        .flat_map(|c| u32::try_from(*c).unwrap().to_le_bytes())
        .collect()
}

/// The verifier's verdict on a proof given by its bytes: the decoder's error, or the verifier's.
fn verdict(
    akita: &Akita,
    context: &[u8; 32],
    commitment: &Commitment,
    point: &[Ext<4>],
    value: &Ext<4>,
    proof: &[u8],
) -> String {
    match akita.proof_from_bytes(proof) {
        Err(e) => format!("decode: {e}"),
        Ok(proof) => match akita.verify(context, commitment, point, value, &proof) {
            Ok(()) => "accepted".into(),
            Err(e) => format!("{e}"),
        },
    }
}

/// The digests of an opening at `schedule` with the inputs of `tag`: of the commitment, the value
/// and the proof, and of the verdicts (module documentation), with `flips` flipped bits.
fn digests(schedule: &Schedule, tag: u8, flips: usize) -> (String, String) {
    let akita = Akita::new(schedule, &[0; 32]).unwrap();
    let vars = schedule.variables;
    let f = residues(tag, 0, 1 << vars);
    let point: Vec<Ext<4>> = residues(tag, 1, 4 * vars)
        .chunks(4)
        .map(|c| Ext([c[0], c[1], c[2], c[3]]))
        .collect();
    let context = [tag; 32];
    let value = akita.evaluate(&f, &point).unwrap();
    let (commitment, opening) = akita.commit(&f).unwrap();
    let proof = akita
        .prove(&context, &commitment, &opening, &point, &value)
        .unwrap();
    let bytes = akita.proof_to_bytes(&proof);
    let commitment_bytes = akita.commitment_to_bytes(&commitment);
    let mut hasher = Sha256::new();
    hasher.update(&commitment_bytes);
    hasher.update(element_bytes(&value));
    hasher.update(&bytes);
    let outputs = hex(hasher);

    let mut lines = Vec::new();
    let at = |what: &str, context: &[u8; 32], c: &Commitment, p: &[Ext<4>], v: &Ext<4>| {
        format!("{what}: {}", verdict(&akita, context, c, p, v, &bytes))
    };
    lines.push(at("honest", &context, &commitment, &point, &value));
    assert_eq!(lines[0], "honest: accepted");
    let mut other = value;
    other.0[0] = (other.0[0] + 1) % MODULUS;
    lines.push(at("value", &context, &commitment, &point, &other));
    let mut moved = point.clone();
    moved[0].0[1] = (moved[0].0[1] + 1) % MODULUS;
    lines.push(at("point", &context, &commitment, &moved, &value));
    let mut changed = context;
    changed[0] ^= 1;
    lines.push(at("context", &changed, &commitment, &point, &value));
    let mut flipped = commitment_bytes.clone();
    flipped[0] ^= 1;
    lines.push(match akita.commitment_from_bytes(&flipped) {
        Ok(other) => at("commitment", &context, &other, &point, &value),
        Err(e) => format!("commitment: decode: {e}"),
    });
    for i in 0..flips {
        // The middle of each of `flips` equal parts of the proof, bit i mod 8.
        let offset = (2 * i + 1) * bytes.len() / (2 * flips);
        let mut tampered = bytes.clone();
        tampered[offset] ^= 1 << (i % 8);
        let v = verdict(&akita, &context, &commitment, &point, &value, &tampered);
        assert_ne!(v, "accepted", "bit {} of byte {offset}", i % 8);
        lines.push(format!("byte {offset} bit {}: {v}", i % 8));
    }
    for line in &lines[1..5] {
        assert!(!line.ends_with("accepted"), "{line}");
    }
    if std::env::var_os("KAFES_AKITA_VERDICTS").is_some() {
        for line in &lines {
            eprintln!("{line}");
        }
    }
    let mut hasher = Sha256::new();
    for line in &lines {
        hasher.update(line.as_bytes());
        hasher.update(b"\n");
    }
    (outputs, hex(hasher))
}

/// A case: its name, the digests of its outputs and verdicts, and their pinned values.
type Case<'a> = (String, (String, String), (&'a str, &'a str));

/// Every case whose digests differ from their pinned values, named.
fn mismatches(cases: &[Case<'_>]) -> Vec<String> {
    cases
        .iter()
        .filter(|(_, got, pinned)| got.0 != pinned.0 || got.1 != pinned.1)
        .map(|(name, got, pinned)| {
            format!(
                "{name}: outputs {}, verdicts {}, pinned {} and {}",
                got.0, got.1, pinned.0, pinned.1
            )
        })
        .collect()
}

#[test]
fn the_test_schedules_are_pinned() {
    let pinned: [(&str, &str); 7] = [
        (
            "b6b4d8e03a7a988a0bccabe59c6935529bf1c7b1456b48f7d2540a0241eb0bd4",
            "092137ff16159cf415b4e5f705febd2794ee756aa2a1b9a1e50de3b6f08ddfa5",
        ),
        (
            "8913c21191ff039a2fceed53a9c9b74d5e06ceda6303fc694ac452fce504081c",
            "330bb395212574408b5ddd73e656e2077cb1ab907a1e25df3e456e543483e969",
        ),
        (
            "44ab266651b39daa1267d41225a94026e2d2d5b97b46ed2cf9097365ae9eac6d",
            "7e968ab7655e0a28d58679451b412f8f936b0dc386272849db4a5da87a766d54",
        ),
        (
            "997c54f7fd05ee25daa8ec7baccdb6cc075690c427dc7dad33e645d856ee29e0",
            "b3ba7a2aa406e56bc6d8077577998c203a2d0c60ac148e9dccf2d5ebdd0dfd37",
        ),
        (
            "95c7b572a708d97dbd135e64735056cc52440c0b7fb56583a077f80bd301996e",
            "a1f41ba34f4e466e5a1854de9e22b7b0aff3503a0ff982e209332342d5033e29",
        ),
        (
            "9dffc14d04f11be0191f747e8df7cbc3e6cc156b8926e0cef31fa8b39fed178a",
            "95300e0dbd49b2198181dfc61699ff0000d757dbf5aa27ac8fb46cfc8a1d6b0f",
        ),
        (
            "c101e9d0beb88fb3a6af09ae2ab2068877e2a1ce4a55c535302fa540d3100ebf",
            "3d847f7708b1fd2437dbcb4be06ec909f6a2248fe9273a27d27c34ef6df27275",
        ),
    ];
    let cases: Vec<_> = test_schedules()
        .into_iter()
        .zip(pinned)
        .enumerate()
        .map(|(i, ((name, schedule), pinned))| {
            (
                name.to_string(),
                digests(&schedule, 200 + i as u8, 128),
                pinned,
            )
        })
        .collect();
    let wrong = mismatches(&cases);
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The preset of `vars` variables with the inputs of `tag`, against its pinned digests.
fn preset_is_pinned(vars: usize, tag: u8, pinned: (&str, &str)) {
    let schedule = Schedule::preset(vars, Security::bits100()).unwrap();
    let cases = [(
        format!("the preset of {vars} variables"),
        digests(&schedule, tag, 48),
        pinned,
    )];
    let wrong = mismatches(&cases);
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn the_preset_of_16_variables_is_pinned() {
    preset_is_pinned(
        16,
        216,
        (
            "d767d346f3e95d48febb8ffa1e5e8f25cd5ccd6b43a8b3f1c5225270ee7c48db",
            "1e20265bb25fe0158bb04af4a2b9003d43fc85cd9e01694bf1abf509fa44066b",
        ),
    );
}

#[test]
#[ignore = "an opening at 2^20 evaluations"]
fn the_preset_of_20_variables_is_pinned() {
    preset_is_pinned(
        20,
        220,
        (
            "508a5c404df66cb76ee398ea4a80514b845499b121760abd16e3f1f3e8dde07b",
            "1644d4e583b08ce7d1dc79655a3a0987988de33aca632d2805691d9f072b863e",
        ),
    );
}

#[test]
#[ignore = "an opening at 2^22 evaluations"]
fn the_preset_of_22_variables_is_pinned() {
    preset_is_pinned(
        22,
        222,
        (
            "af7a1401216c252c36a04913cec3fe9d90c49db2cc540d30cebe3809b04411b4",
            "379679ac0d5523d3ae648a27111331eff531c5a8b653890d372d0c6e25f55dac",
        ),
    );
}

#[test]
#[ignore = "an opening at 2^24 evaluations"]
fn the_preset_of_24_variables_is_pinned() {
    preset_is_pinned(
        24,
        224,
        (
            "35f58b01e9c8cb8aed69cd918ca8c1ef349790182cfef381a6f2f5f539bfe042",
            "d7498b51ddb8a5a5a15740d377f87074528f16f69cfa60d7e933c41a6ffcc125",
        ),
    );
}
