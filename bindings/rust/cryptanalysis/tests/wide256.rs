//! Tests for the wide (2^256) layer. Every answer is checked against
//! `num-bigint` and against secp256k1 / P-256 reference points, mirroring
//! `tests/test_wide_ffi.c`, the Python `tests/test_wide.py` and the Go
//! `wide256_test.go`.

use cryptanalysis::wide::{is_prime_256, Wide, WideElem, U256};
use cryptanalysis::{Error, Options};
use num_bigint::BigUint;

fn u(s: &str) -> U256 {
    U256::parse(s).unwrap()
}

fn big(n: &U256) -> BigUint {
    BigUint::parse_bytes(n.to_string().as_bytes(), 10).unwrap()
}

fn from_big(b: &BigUint) -> U256 {
    U256::parse(&b.to_str_radix(10)).unwrap()
}

// secp256k1.
fn k1() -> (U256, U256, U256, U256, U256) {
    (
        u("0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffefffffc2f"), // p
        u("0xfffffffffffffffffffffffffffffffebaaedce6af48a03bbfd25e8cd0364141"), // n
        u("0x79be667ef9dcbbac55a06295ce870b07029bfcdb2dce28d959f2815b16f81798"), // Gx
        u("0x483ada7726a3c4655da4fbfc0e1108a8fd17b448a68554199c47d08ffb10d4b8"), // Gy
        u("7"),                                                                  // b
    )
}

// ---- math/big reference EC over F_p (points as Option<(x, y)>, None = O) ----

fn sub_mod(a: &BigUint, b: &BigUint, p: &BigUint) -> BigUint {
    // a, b in [0, p): a - b mod p without going negative.
    (a + p - b) % p
}

fn inv_mod(a: &BigUint, p: &BigUint) -> BigUint {
    // p prime => a^(p-2) is the inverse (a != 0).
    a.modpow(&(p.clone() - BigUint::from(2u32)), p)
}

type Pt = Option<(BigUint, BigUint)>;

fn ec_add(p1: &Pt, p2: &Pt, a: &BigUint, p: &BigUint) -> Pt {
    let (x1, y1) = match p1 {
        None => return p2.clone(),
        Some(v) => v,
    };
    let (x2, y2) = match p2 {
        None => return p1.clone(),
        Some(v) => v,
    };
    if x1 == x2 && (y1 + y2) % p == BigUint::from(0u32) {
        return None;
    }
    let lam = if x1 == x2 {
        let num = (BigUint::from(3u32) * x1 * x1 + a) % p;
        let den = inv_mod(&((BigUint::from(2u32) * y1) % p), p);
        (num * den) % p
    } else {
        let num = sub_mod(y2, y1, p);
        let den = inv_mod(&sub_mod(x2, x1, p), p);
        (num * den) % p
    };
    let x3 = sub_mod(&sub_mod(&((&lam * &lam) % p), x1, p), x2, p);
    let y3 = sub_mod(&((&lam * sub_mod(x1, &x3, p)) % p), y1, p);
    Some((x3, y3))
}

fn ec_mul(k: &BigUint, point: &Pt, a: &BigUint, p: &BigUint) -> Pt {
    let mut r: Pt = None;
    let mut base = point.clone();
    for i in 0..k.bits() {
        if k.bit(i) {
            r = ec_add(&r, &base, a, p);
        }
        base = ec_add(&base, &base, a, p);
    }
    r
}

fn point_of(e: &WideElem) -> Pt {
    match e {
        WideElem::Infinity => None,
        WideElem::Point { x, y } => Some((big(x), big(y))),
        WideElem::Residue(_) => panic!("residue where a point was expected"),
    }
}

fn seeded(seed: u64) -> Options {
    Options {
        seed,
        ..Options::default()
    }
}

#[test]
fn secp256k1_multiple() {
    let (p, n, gx, gy, b) = k1();
    let e = Wide::ec(&p, &U256::ZERO, &b, Some(&n)).unwrap();
    assert_eq!(e.p(), p);
    assert_eq!(e.order(), n);
    let g = WideElem::point(gx, gy);
    assert!(e.validate(&g));
    // [n]G = O.
    assert_eq!(e.mul(&g, &n).unwrap(), WideElem::Infinity);
    // A known multiple against the reference point and against num-bigint.
    let k = u("0x8000000000000000000000000000000000000000000000000000000000003039");
    let h = e.mul(&g, &k).unwrap();
    let want = WideElem::point(
        u("0xcdd1c738e14ebf6ca7b7aa795f5852110cf730f6553d425bfe53f14132052f1e"),
        u("0xc6803f23a50c13736a3c2ee340813e02590d8614930fa18e6985b70994469c63"),
    );
    assert_eq!(h, want);
    let (gxb, gyb, pb) = (big(&gx), big(&gy), big(&p));
    assert_eq!(
        point_of(&h),
        ec_mul(&big(&k), &Some((gxb, gyb)), &BigUint::from(0u32), &pb)
    );
    // Group law: G5 + (-G5) = O.
    let g5 = e.mul(&g, &U256::from(5u64)).unwrap();
    let ig5 = e.inv(&g5).unwrap();
    assert_eq!(e.op(&g5, &ig5).unwrap(), WideElem::Infinity);
}

#[test]
fn p256_multiple_and_lift() {
    let p = u("0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff");
    let a = u("0xffffffff00000001000000000000000000000000fffffffffffffffffffffffc");
    let b = u("0x5ac635d8aa3a93e7b3ebbd55769886bc651d06b0cc53b0f63bce3c3e27d2604b");
    let n = u("0xffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551");
    let gx = u("0x6b17d1f2e12c4247f8bce6e563a440f277037d812deb33a0f4a13945d898c296");
    let gy = u("0x4fe342e2fe1a7f9b8ee7eb4a7c0f9e162bce33576b315ececbb6406837bf51f5");
    let e = Wide::ec(&p, &a, &b, Some(&n)).unwrap();
    let g = WideElem::point(gx, gy);
    let k = from_big(&((BigUint::from(1u32) << 200u32) | BigUint::from(7u32)));
    let h = e.mul(&g, &k).unwrap();
    assert_eq!(
        point_of(&h),
        ec_mul(&big(&k), &Some((big(&gx), big(&gy))), &big(&a), &big(&p))
    );
    // lift_x(Gx) is G or its reflection.
    match e.lift_x(&gx).unwrap() {
        WideElem::Point { x, y } => {
            assert_eq!(x, gx);
            let neg = from_big(&(big(&p) - big(&gy)));
            assert!(y == gy || y == neg, "unexpected y {y}");
        }
        other => panic!("lift_x gave {other:?}"),
    }
}

#[test]
fn interval_solvers() {
    let (p, n, gx, gy, b) = k1();
    let e = Wide::ec(&p, &U256::ZERO, &b, Some(&n)).unwrap();
    let g = WideElem::point(gx, gy);
    let lo = from_big(&(BigUint::from(1u32) << 255u32)); // 2^255
    let width: u64 = 1 << 20;
    for off in [0u64, width / 3 + 11, width] {
        let secret = from_big(&(big(&lo) + BigUint::from(off)));
        let h = e.mul(&g, &secret).unwrap();
        let (xb, _) = e.bsgs(&g, &h, &lo, width, &seeded(3)).unwrap();
        assert_eq!(xb, secret, "bsgs off={off}");
        let (xk, _) = e.kangaroo(&g, &h, &lo, width, &seeded(3)).unwrap();
        assert_eq!(xk, secret, "kangaroo off={off}");
    }
    // A target below the interval is not found.
    let below = e
        .mul(&g, &from_big(&(big(&lo) - BigUint::from(1u32))))
        .unwrap();
    match e.bsgs(&g, &below, &lo, width, &seeded(3)) {
        Err(Error::NotFound(_)) => {}
        other => panic!("below interval: {other:?}, want NotFound"),
    }
}

#[test]
fn rho_subgroup() {
    // supersingular y^2 = x^3 + x, p = 3 mod 4, so #E = p + 1 = q * cofactor.
    let p = u("0x94aaf57aa186dc269e3764ed6f34f6d5d78d5b841e30eecb3b73be612171f2db");
    let q: u64 = 61_434_260_213;
    let np1 = big(&p) + BigUint::from(1u32);
    assert_eq!(&np1 % BigUint::from(q), BigUint::from(0u32));
    let cof = from_big(&(&np1 / BigUint::from(q)));
    let mut e = Wide::ec(&p, &U256::from(1u64), &U256::ZERO, Some(&U256::from(q))).unwrap();
    e.set_order(&U256::from(q), &cof);
    let g = e.find_generator(9).unwrap();
    let secret = U256::from(123_456_789u64);
    let h = e.mul(&g, &secret).unwrap();
    let (x, st) = e.rho(&g, &h, q, &seeded(5)).unwrap();
    assert_eq!(x, secret);
    assert!(st.group_ops > 0);
}

#[test]
fn prime_order_256_refused() {
    let (p, n, gx, gy, b) = k1();
    let e = Wide::ec(&p, &U256::ZERO, &b, Some(&n)).unwrap();
    let g = WideElem::point(gx, gy);
    let h = e.mul(&g, &U256::from(42u64)).unwrap();
    match e.dlog(&g, &h, &Options::default()) {
        Err(Error::Unsupported(_)) => {}
        other => panic!("256-bit prime order: {other:?}, want Unsupported"),
    }
}

#[test]
fn zp_pohlig_hellman_128bit() {
    // a smooth 128-bit prime field.
    let p = u("0xd302d8d87fd531574118980354fb92bb");
    let z = Wide::zp(&p, None).unwrap();
    assert_eq!(z.order(), from_big(&(big(&p) - BigUint::from(1u32))));
    let g = z.find_generator(5).unwrap();
    let g_res = match g {
        WideElem::Residue(r) => big(&r),
        _ => panic!("generator is not a residue"),
    };
    for secret in [
        from_big(&(big(&p) - BigUint::from(2u32))),
        u("123456789012345678901234567890"),
    ] {
        let h = z.mul(&g, &secret).unwrap();
        let want = g_res.modpow(&big(&secret), &big(&p));
        assert_eq!(point_residue(&h), want);
        let (x, _) = z.dlog(&g, &h, &Options::default()).unwrap();
        assert_eq!(x, secret);
    }
}

fn point_residue(e: &WideElem) -> BigUint {
    match e {
        WideElem::Residue(r) => big(r),
        _ => panic!("expected a residue"),
    }
}

#[test]
fn helpers_and_range() {
    // Non-prime modulus is rejected.
    assert!(matches!(
        Wide::zp(&U256::from(1000u64), None),
        Err(Error::Invalid(_))
    ));
    // is_prime_256.
    let (p, _, _, _, _) = k1();
    assert!(is_prime_256(&p).unwrap());
    assert!(is_prime_256(&from_big(
        &((BigUint::from(1u32) << 255u32) - BigUint::from(19u32))
    ))
    .unwrap());
    assert!(!is_prime_256(&u(
        "0xffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff"
    ))
    .unwrap());
    assert!(!is_prime_256(&u("3317044064679887385961981")).unwrap()); // psi_13
                                                                      // Parsing past 2^256 fails; u128 round-trips.
    assert!(U256::parse(
        "115792089237316195423570985008687907853269984665640564039457584007913129639936"
    )
    .is_err());
    assert_eq!(U256::from_u128(1 << 100).to_u128(), Some(1u128 << 100));
    assert_eq!(u("0x1").to_u128(), Some(1));
    // Display is decimal.
    assert_eq!(u("255").to_string(), "255");
    assert_eq!(
        u("123456789012345678901234567890").to_string(),
        "123456789012345678901234567890"
    );
}
