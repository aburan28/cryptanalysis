//! Deterministic audit of the paper-defined synthetic secp1024k1-B tuple.
//! Public-input, variable-time arithmetic; this does not implement a signer.

use crate::ecc::curve::CurveParams;
use crate::ecc::field::FieldElement;
use crate::ecc::point::Point;
use num_bigint::BigUint;
use num_traits::One;
use serde_json::{json, Value};

// Normalized, concatenated hex from the user-provided working paper, §3–4.
// The protocol pins the complete pasted source by SHA-256.
const P_HEX: &str = "fffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffefff4dd5f";
const N_HEX: &str = "fffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffe7bc905337a37d7ac0f20bf133dd904437437cec08de97fde35ad05768e3f5aac5b4098bf9fd8fe567191c87d3e01f78ea1cadbb31e4a571670c17b349b2ae0f9";
const HX_HEX: &str = "002c346f2abe8b6e28a8f56e0150eb05894b26300bf2b5c6a56031329cc86cf7dd1ee21f889ddec787bc66c94defce1ad3df995410fe3c8eab272ada827b2ebfc761030d5c08a134b1724cd78dfe33f5ca5b3ff99aa678b9cb50c39392db3daa133f281052771de93df63b3b78ce563f89a0ed9414f5aa28ad0d96d6795f9c63";
const HY_HEX: &str = "c2a8cce43ee3a6b3f0fd9361484799f80fc4fe17ce487a5c94b22489ccda2c217391dbd3cb379d4c8240a0eabe10d60d4fdfd9ee7bf6f14d23d68a51d84c1a4049d32deacc5469dad339e1d0de296b4f243048c007dda595ad1184637b4c753a27481944aed92bd9c361b25b55186bb64c7c3544dec985ca155a477668f5f522";
const GX_HEX: &str = "975f2ed02f6a9d17718c63205b6974a70f6255326fc5bedffcce2a9b305e9f2d639cc115f08c935c0102a4fdf0d205e0220fd9a101c0fed6ffc22a005c010bcc74d8483d5d5c3a682ed439d598e5900111a35c22540dc7a97b4f77bc1cb23da00df82fdfe57eaedefcc22ee217e32483e3a434389a490e067279b976f52ffff8";
const GY_HEX: &str = "d52cfb5fb8ac23f012c2c386331e4fab7cf7a18d5aa53c9d8a4bd75a12838aa15fc8852560e2923f9253c7775541adcf89a139929f63cb63945d4a2c1f5ddae98bbab7f980791e25dc4cebce988cead507bcbd120f1a0be3f4a9690b8299d2998278ee5e46230294940840b9d5a2074624f30d5bbc589e01574baba03860c60d";
const H3X_HEX: &str = "3b78ce563f89a0ed9414f5aa28ad0d96d6795f9c63";
const H3Y_HEX: &str = "c968519220552caf281cada04e7c38704b2674626c6e353e8da05ac50a58c556312a4e6b379825ffbf7c374291d3e793eac7537280080c5303ad09fa7c1173c2e6959fccb65356c7dc510803beacc22e0946337ca6b2d10333645af43ee0d7107630e7b8f446d8dca499554ef56011315ab6b66c483177fb63dbda2e4e1389aa";
const G3X_HEX: &str = "863e2b7cb87f921a3bebfa296e56301972dcd8c4b7151a9dba94c09e342b26b61426f75c5940912fba01de0e1fc28dbe3e0feff4883186dfbce236c5fe035e63dad25a6c56955ffa686a105cbdb2657aaad959857a89e4841e0906a43f128ceb083d796ccccaedce2b59976697100cedf274eff3385eb40c9bd539eb88ee8a7d";
const G3Y_HEX: &str = "41e7cc5352ce15c9dfe03f0eaec6a4f1b362efce5c3ab7a25deec2930632f4f18d916405428569e94660ed3bd8b19864efb4b319bbcc51749e9560e1d904393d40bfae5ee766ce8392cc23d83e851dd7f2a50e5db5e73e2205a996afdd3f62c3924fab2d7415e8a9e25ab3a09f6a84619d66f0b19f57eafafe10fc5563bba656";
const D_HEX: &str = "2c346f2abe8b6e28a8f56e0150eb05894b26300bf2b5c6a56031329cc86cf7dd1ee21f889ddec787bc66c94defce1ad3df995410fe3c8eab272ada827b2ebfc761030d5c08a134b1724cd78dfe33f5ca5b3ff99aa678b9cb50c39392db3daa133f281052771de93df63b";

fn parse_hex(value: &str) -> BigUint {
    BigUint::parse_bytes(value.as_bytes(), 16).expect("paper hex field")
}

fn require(condition: bool, name: &str) -> Result<(), String> {
    if condition {
        Ok(())
    } else {
        Err(format!("paper tuple check failed: {name}"))
    }
}

fn point(curve: &CurveParams, x: BigUint, y: BigUint) -> Point {
    Point::Affine {
        x: FieldElement::new(x, curve.p.clone()),
        y: FieldElement::new(y, curve.p.clone()),
    }
}

/// Check only explicit arithmetic relations in the pasted working paper.
pub fn audit_paper_tuple() -> Result<Value, String> {
    let p = parse_hex(P_HEX);
    let n = parse_hex(N_HEX);
    let p_formula =
        (BigUint::one() << 1024usize) - (BigUint::one() << 32usize) - BigUint::from(729_761u32);
    require(p == p_formula, "field modulus formula")?;
    require(p.bits() == 1024 && n.bits() == 1024, "field/order width")?;

    let hx = parse_hex(HX_HEX);
    let hy = parse_hex(HY_HEX);
    let gx = parse_hex(GX_HEX);
    let gy = parse_hex(GY_HEX);
    let h3x = parse_hex(H3X_HEX);
    let h3y = parse_hex(H3Y_HEX);
    let g3x = parse_hex(G3X_HEX);
    let g3y = parse_hex(G3Y_HEX);
    for (name, x, y) in [
        ("H7", &hx, &hy),
        ("G7", &gx, &gy),
        ("H3", &h3x, &h3y),
        ("G3", &g3x, &g3y),
    ] {
        require(x < &p && y < &p, &format!("{name} coordinate bounds"))?;
    }

    let curve7 = CurveParams {
        name: "paper-secp1024k1-B7",
        p: p.clone(),
        a: BigUint::from(0u8),
        b: BigUint::from(7u8),
        gx: gx.clone(),
        gy: gy.clone(),
        n: n.clone(),
        h: 1,
    };
    let curve3 = CurveParams {
        name: "paper-secp1024k1-B3",
        b: BigUint::from(3u8),
        gx: g3x.clone(),
        gy: g3y.clone(),
        ..curve7.clone()
    };
    let h7 = point(&curve7, hx.clone(), hy);
    let g7 = curve7.generator();
    let h3 = point(&curve3, h3x.clone(), h3y);
    let g3 = curve3.generator();
    for (name, curve, h, g) in [("B7", &curve7, &h7, &g7), ("B3", &curve3, &h3, &g3)] {
        require(
            curve.is_on_curve(h) && curve.is_on_curve(g),
            &format!("{name} point membership"),
        )?;
        require(
            h.scalar_mul(&BigUint::from(2u8), &curve.a_fe()) == *g,
            &format!("{name} G=2H"),
        )?;
        require(
            g.scalar_mul(&n, &curve.a_fe()) == Point::Infinity,
            &format!("{name} nG=infinity"),
        )?;
    }

    let a = BigUint::from(0x3b7u32);
    let b = parse_hex("8ce563f89a0ed9414f5aa28ad0d96d6795f9c6");
    let t166 = (a << 156usize) + (b << 4usize) + BigUint::from(3u8);
    let s_star = (parse_hex(D_HEX) << 168usize) + &t166;
    require(t166 == h3x, "T166 equals B3 Hx")?;
    require(s_star == hx, "S-star equals B7 Hx unreduced")?;
    require(
        t166.bits() == 166 && s_star.bits() == 1014,
        "displayed master widths",
    )?;

    let one = BigUint::one();
    require((&p % 6u8) == one, "p mod 6")?;
    let three_inverse = BigUint::from(3u8).modpow(&(&p - BigUint::from(2u8)), &p);
    let ratio = (BigUint::from(7u8) * three_inverse) % &p;
    require(
        ratio.modpow(&((&p - &one) / 6u8), &p) == one,
        "B7/B3 sixth-power coset",
    )?;

    // Hasse: #E <= p+1+2 sqrt(p) < p+1+2^513 because p<2^1024.
    // If n is prime and nG=O for nonidentity G, n divides #E; 2n above
    // this bound leaves #E=n as the only possible multiple.
    require(
        (&n << 1usize) > (&p + &one + (one.clone() << 513usize)),
        "Hasse excludes a second multiple of n",
    )?;
    Ok(json!({
        "schema": "paper-secp1024-tuple-audit-v1",
        "source_sha256": "62ed65a9e5f137c000c5d23f75f1942d590f2003c94a916a4ec76345ccab933d",
        "p_fid": 1100000016600703251u64,
        "n_fid": 1100000016600706019u64,
        "p_bits": p.bits(), "n_bits": n.bits(),
        "b7_membership_double_order": true,
        "b3_membership_double_order": true,
        "t166_and_s_star_coordinates": true,
        "sixth_power_coset": true,
        "hasse_single_multiple": true
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn paper_tuple_identity_controls() {
        let result = audit_paper_tuple().expect("paper tuple audit");
        assert_eq!(result["hasse_single_multiple"], true);
    }
}
