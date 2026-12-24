use super::*;
use core::ops::{Add, Mul, Sub};
use kafes_sampling::ShakePrg;
use kafes_sampling::uniform::uniform_mod_q;

/// `count` elements of $E$, uniform from the stream of `seed`.
fn random(field: &Fqk<DEGREE>, seed: u8, count: usize) -> Vec<E> {
    let mut prg = ShakePrg::new(&[seed; 32], b"kafes-akita/test/field", 0);
    let residues = uniform_mod_q(&mut prg, field.modulus(), count * DEGREE).unwrap();
    residues
        .as_chunks::<DEGREE>()
        .0
        .iter()
        .map(|c| Ext(*c))
        .collect()
}

/// Elements with extreme coordinates (0, 1, q - 1) next to random ones.
fn samples(field: &Fqk<DEGREE>) -> Vec<E> {
    let q = field.modulus();
    let mut out = vec![
        Ext([0, 0, 0, 0]),
        Ext([1, 0, 0, 0]),
        Ext([0, 1, 0, 0]),
        Ext([0, 0, 1, 0]),
        Ext([0, 0, 0, 1]),
        Ext([q - 1; 4]),
        Ext([q - 1, 0, q - 1, 1]),
    ];
    out.extend(random(field, 1, 300));
    out
}

/// A residue modulo $p_{32}$ with the operations that jolt-field's schedules are generic over.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Fp(u64);

impl Add for Fp {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Self((self.0 + o.0) % P32)
    }
}

impl Sub for Fp {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Self((self.0 + P32 - o.0) % P32)
    }
}

impl Mul for Fp {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        Self((u128::from(self.0) * u128::from(o.0) % u128::from(P32)) as u64)
    }
}

/// The product of the reference's quartic extension: `ext4_mul_coeffs` of jolt-field at
/// `72dc6451628d8b1dd794147a1f1cc40be0d77963` (`crates/jolt-field/src/schedules.rs`, lines 20 to
/// 35, MIT OR Apache-2.0, used here under MIT), copied unchanged. Akita's `FpExt4` over
/// `Prime32Offset99` multiplies by this schedule (directly, or by its unreduced form
/// `fp_ext4_mul_to_accum_fp32`, the same sums).
fn ext4_mul_coeffs<A>(a: [A; 4], b: [A; 4]) -> [A; 4]
where
    A: Copy + Add<Output = A> + Sub<Output = A> + Mul<Output = A>,
{
    let [a0, a1, a2, a3] = a;
    let [b0, b1, b2, b3] = b;
    let tail = a1 * b1 + a2 * b2 + a3 * b3;
    [
        a0 * b0 + tail + tail,
        a0 * b1 + a1 * b0 + a1 * b2 + a2 * b1 + a2 * b3 + a3 * b2,
        a0 * b2 + a2 * b0 + a1 * b1 + a1 * b3 + a3 * b1 - a3 * b3,
        a0 * b3 + a3 * b0 + a1 * b2 + a2 * b1 - a2 * b3 - a3 * b2,
    ]
}

#[test]
fn the_product_is_the_reference_quartic_product() {
    let field = p32().unwrap();
    let xs = samples(&field);
    for (i, x) in xs.iter().enumerate() {
        for y in xs.iter().skip(i).take(40) {
            let want = ext4_mul_coeffs(x.0.map(Fp), y.0.map(Fp)).map(|c| c.0);
            assert_eq!(field.mul(x, y).0, want, "{x:?} * {y:?}");
        }
    }
}

/// The element $a_0 + \sum_{j \ge 1} a_j (X^{jm} - X^{d-jm})$ of $\mathcal R_q$, $m = d/(2k)$ (the
/// paper's ring-subfield basis, Section 3.1), as its $d$ coefficients.
fn embed(x: &E, d: usize) -> Vec<u64> {
    let m = d / (2 * DEGREE);
    let mut out = vec![0u64; d];
    out[0] = x.0[0];
    for j in 1..DEGREE {
        out[j * m] = x.0[j];
        out[d - j * m] = (P32 - x.0[j]) % P32;
    }
    out
}

/// The product in $\mathbb Z_q\[X\]/(X^d + 1)$ by schoolbook negacyclic convolution (zero
/// coefficients skipped).
fn negacyclic(a: &[u64], b: &[u64]) -> Vec<u64> {
    let d = a.len();
    let mut out = vec![0u64; d];
    for (i, ai) in a.iter().enumerate().filter(|(_, c)| **c != 0) {
        for (j, bj) in b.iter().enumerate().filter(|(_, c)| **c != 0) {
            let p = (u128::from(*ai) * u128::from(*bj) % u128::from(P32)) as u64;
            let k = (i + j) % d;
            out[k] = if i + j < d {
                (out[k] + p) % P32
            } else {
                (out[k] + P32 - p) % P32
            };
        }
    }
    out
}

#[test]
fn the_product_is_the_product_in_the_ring() {
    let field = p32().unwrap();
    let xs = samples(&field);
    for d in [8usize, 64, 2048] {
        let m = d / (2 * DEGREE);
        for (x, y) in xs.iter().zip(xs.iter().rev()).take(60) {
            let product = negacyclic(&embed(x, d), &embed(y, d));
            // The product lies in the subfield: the coefficients of its embedding and none other.
            let coordinates = Ext(core::array::from_fn(|j| product[j * m]));
            assert_eq!(product, embed(&coordinates, d), "d = {d}: {x:?} * {y:?}");
            assert_eq!(field.mul(x, y), coordinates, "d = {d}: {x:?} * {y:?}");
        }
    }
}

#[test]
fn e1_has_the_minimal_polynomial_and_the_field_has_q4_elements() {
    let field = p32().unwrap();
    let q = field.modulus();
    let e1 = Ext([0, 1, 0, 0]);
    let e1_2 = field.square(&e1);
    let e1_3 = field.mul(&e1_2, &e1);
    let e1_4 = field.square(&e1_2);
    // e_2 = e_1^2 - 2 and e_3 = e_1^3 - 3 e_1.
    assert_eq!(e1_2, Ext([2, 0, 1, 0]));
    assert_eq!(e1_3, Ext([0, 3, 0, 1]));
    // e_1^4 - 4 e_1^2 + 2 = 0.
    let f = field.add(
        &field.sub(&e1_4, &field.scale(&e1_2, 4)),
        &field.from_base(2),
    );
    assert!(field.is_zero(&f));
    // Rabin's test: e_1^(q^4) = e_1, and e_1^(q^2) - e_1 is a unit, so x^4 - 4x^2 + 2 is
    // irreducible and E = F_q[x]/(x^4 - 4x^2 + 2) has q^4 elements.
    let q2 = q * q;
    let q4 = u128::from(q2) * u128::from(q2);
    let limbs = [q4 as u64, (q4 >> 64) as u64];
    assert_eq!(limbs, [18430074463916245201, 18446742372902561205]);
    assert_eq!(field.pow(&e1, &limbs), e1);
    let u = field.sub(&field.pow(&e1, &[q2]), &e1);
    let v = field.inv(&u).expect("u is not zero");
    assert_eq!(field.mul(&u, &v), field.one());
    // kafes' Frobenius, a signed permutation of the coordinates, is the q-th power.
    for x in random(&field, 2, 50) {
        assert_eq!(field.frobenius(&x), field.pow(&x, &[q]));
    }
}

/// Hexadecimal of bytes.
fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

#[test]
fn the_encoding_is_the_reference_encoding() {
    let field = p32().unwrap();
    assert_eq!(coordinate_bytes(P32), 4);
    // `FIX_EXT4_P32` of jolt-field's `tests/golden_bytes.rs` (at `72dc6451`), the encodings of
    // `FpExt4<Prime32Offset99>`, and `fp_ext4_prime32` of the reference's
    // `fixtures/jolt-field-cutover/fields.txt` (at `c0cb822f`).
    let rows: [([u64; 4], &str); 9] = [
        ([0x0, 0x0, 0x0, 0x0], "00000000000000000000000000000000"),
        (
            [0xffffff9c, 0xffffff9c, 0xffffff9c, 0xffffff9c],
            "9cffffff9cffffff9cffffff9cffffff",
        ),
        ([0x1, 0x0, 0x0, 0x0], "01000000000000000000000000000000"),
        (
            [0x73d60714, 0xf544c309, 0x6c49d008, 0x9b0ea42d],
            "1407d67309c344f508d0496c2da40e9b",
        ),
        (
            [0xfefbf7, 0x72cde54, 0x5cee8e85, 0x8fba2793],
            "f7fbfe0054de2c07858eee5c9327ba8f",
        ),
        (
            [0xbbe03ed8, 0xe21d84c1, 0xe3b06389, 0x56be17ea],
            "d83ee0bbc1841de28963b0e3ea17be56",
        ),
        (
            [0x644d482d, 0xa75fce19, 0xebf7eb94, 0xc4f0921b],
            "2d484d6419ce5fa794ebf7eb1b92f0c4",
        ),
        (
            [0x84dac822, 0x62f6ac1c, 0xb5549d13, 0x723a51cd],
            "22c8da841cacf662139d54b5cd513a72",
        ),
        ([1, 2, 3, 4], "01000000020000000300000004000000"),
    ];
    for (coordinates, want) in rows {
        let x = Ext(coordinates);
        let bytes = encode(&field, &[x]);
        assert_eq!(hex(&bytes), want);
        assert_eq!(decode(&field, &bytes), Some(x));
    }
    for x in random(&field, 3, 100) {
        assert_eq!(decode(&field, &encode(&field, &[x])), Some(x));
    }
    // Non-canonical coordinates and wrong lengths are rejected.
    for bad in [P32, P32 + 1, u64::from(u32::MAX)] {
        for at in 0..DEGREE {
            let mut bytes = encode(&field, &[Ext([5, 6, 7, 8])]);
            bytes[4 * at..4 * at + 4].copy_from_slice(&(bad as u32).to_le_bytes());
            assert_eq!(decode(&field, &bytes), None, "coordinate {at} = {bad}");
        }
    }
    let bytes = encode(&field, &[Ext([5, 6, 7, 8])]);
    assert_eq!(decode(&field, &bytes[..15]), None);
    assert_eq!(decode(&field, &[bytes.as_slice(), &[0]].concat()), None);
    // Coordinates are reduced before they are written.
    assert_eq!(
        encode(&field, &[Ext([P32 + 3, 0, 0, 0])]),
        encode(&field, &[Ext([3, 0, 0, 0])])
    );
    assert!(is_canonical(&field, &Ext([P32 - 1, 0, 1, 2])));
    assert!(!is_canonical(&field, &Ext([P32, 0, 1, 2])));
    assert_eq!(coordinate_bytes(13), 1);
    assert_eq!(coordinate_bytes(251), 1);
    assert_eq!(coordinate_bytes(257), 2);
    assert_eq!(coordinate_bytes(65537), 3);
}

/// The arithmetic of the hot loops gives the elements of `Fqk`: sums, differences, products and
/// scalings of extreme and random elements, and the reduction of words at the boundaries.
#[test]
fn the_word_arithmetic_is_that_of_the_field() {
    let field = p32().unwrap();
    let q = field.modulus();
    let xs = samples(&field);
    for x in &xs {
        for y in xs.iter().step_by(7) {
            assert_eq!(add(x, y), field.add(x, y), "{x:?} + {y:?}");
            assert_eq!(sub(x, y), field.sub(x, y), "{x:?} - {y:?}");
            assert_eq!(mul(x, y), field.mul(x, y), "{x:?} * {y:?}");
        }
        for c in [0, 1, 2, 99, q / 2, q - 2, q - 1] {
            assert_eq!(scale(x, c), field.scale(x, c), "{c} * {x:?}");
        }
    }
    for x in [
        0,
        1,
        q - 1,
        q,
        q + 1,
        2 * q,
        1 << 32,
        (1 << 32) + 98,
        u64::MAX,
        u64::MAX - q,
    ] {
        assert_eq!(reduce64(x), x % q, "{x}");
    }
    let mut prg = ShakePrg::new(&[9; 32], b"kafes-akita/test/field-words", 0);
    for _ in 0..10_000 {
        let x = kafes_sampling::uniform::uniform_below(&mut prg, u64::MAX).unwrap();
        assert_eq!(reduce64(x), x % q, "{x}");
        assert!(fold(x) < 100 << 32);
    }
}
