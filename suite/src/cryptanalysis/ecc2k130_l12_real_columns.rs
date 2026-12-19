//! Section 5.1 shifted columns evaluated on the actual `F_{2^131}`
//! ECC2K-130 public curve and target.

use num_bigint::{BigInt, BigUint, Sign};
use num_traits::{One, Zero};

use crate::binary_ecc::curve::{point_add, scalar_mul, BinaryCurve, BinaryPoint};
use crate::binary_ecc::f2m::{F2mElement, IrreduciblePoly};
use crate::cryptanalysis::ecc2k130_l12_columns::{build_shifted_columns, ShiftedColumns};
use crate::cryptanalysis::ecc2k130_l12_digits::ecc2k130_formal_schedule;

const GENERATOR_X: &str = "051C99BFA6F18DE467C80C23B98C7994AA";
const GENERATOR_Y: &str = "042EA2D112ECEC71FCF7E000D7EFC978BD";
const TARGET_X: &str = "06C997F3E7F2C66A4A5D2FDA13756A37B1";
const TARGET_Y: &str = "04A38D11829D32D347BD0C0F584D546E9A";

/// Public ECC2K-130 curve object `y^2 + xy = x^3 + 1` over F_2^131 with
/// the published generator and target.
pub fn public_curve_and_target() -> (BinaryCurve, BinaryPoint, BinaryPoint) {
    let irr = IrreduciblePoly {
        degree: 131,
        low_terms: vec![0, 1, 2, 13],
    };
    let p = BinaryPoint::Affine {
        x: F2mElement::from_hex(GENERATOR_X, 131),
        y: F2mElement::from_hex(GENERATOR_Y, 131),
    };
    let q = BinaryPoint::Affine {
        x: F2mElement::from_hex(TARGET_X, 131),
        y: F2mElement::from_hex(TARGET_Y, 131),
    };
    let curve = BinaryCurve {
        m: 131,
        irreducible: irr,
        a: F2mElement::zero(131),
        b: F2mElement::one(131),
        generator: p.clone(),
        order: BigUint::zero(),
        cofactor: BigUint::one(),
    };
    (curve, p, q)
}

fn signed_scalar_mul(curve: &BinaryCurve, pt: BinaryPoint, signed: &BigInt) -> BinaryPoint {
    if signed.is_zero() { return BinaryPoint::Infinity; }
    let abs: BigUint = signed.magnitude().clone();
    let r = scalar_mul(curve, &pt, &abs);
    if signed.sign() == Sign::Minus {
        crate::binary_ecc::curve::point_neg(&r)
    } else {
        r
    }
}

/// Build the actual Section 5.1 shifted column family `d=4`, `B=2^34+1`
/// using the published generator P and target Q on the real ECC2K-130 curve.
pub fn build_ecc2k130_real_columns() -> Result<ShiftedColumns, String> {
    let (curve, p, q) = public_curve_and_target();
    let sched = ecc2k130_formal_schedule();
    let image = |a: &BigInt, b: &BigInt| -> Option<F2mElement> {
        let ap = signed_scalar_mul(&curve, p.clone(), a);
        let bq = signed_scalar_mul(&curve, q.clone(), b);
        let sum = point_add(&curve, &ap, &bq);
        match sum {
            BinaryPoint::Infinity => None,
            BinaryPoint::Affine { x, .. } => Some(x),
        }
    };
    build_shifted_columns(sched.d, sched.b, image)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn net_matches_chart_grid_rule_on_scaled_curve() {
        use num_bigint::BigUint;
        use num_traits::One;
        use crate::binary_ecc::curve::{point_add, point_neg};
        use crate::cryptanalysis::ecc2k130_l12::{Ecc2k130Net2, F2Ctx};
        use std::collections::HashMap;
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let curve = BinaryCurve {
            m: 8,
            irreducible: irr.clone(),
            a: F2mElement::zero(8),
            b: F2mElement::one(8),
            generator: BinaryPoint::Infinity,
            order: BigUint::zero(),
            cofactor: BigUint::one(),
        };
        // Find a long-order generator P and Q=2P.
        let mut found = None;
        'outer: for xi in 1u64..256 {
            let x = F2mElement::from_biguint(&BigUint::from(xi), 8);
            for yi in 0u64..256 {
                let y = F2mElement::from_biguint(&BigUint::from(yi), 8);
                let lhs = ctx.add(&ctx.square(&y), &ctx.mul(&x, &y));
                let rhs = ctx.add(&ctx.mul(&ctx.square(&x), &x), &ctx.one());
                if lhs != rhs { continue; }
                let p = BinaryPoint::Affine { x: x.clone(), y: y.clone() };
                let q = point_add(&curve, &p, &p);
                if q == BinaryPoint::Infinity { continue; }
                if q == p || q == point_neg(&p) { continue; }
                if let BinaryPoint::Affine { x: qx, .. } = &q {
                    if qx.is_zero() { continue; }
                }
                found = Some((p, q));
                break 'outer;
            }
        }
        let (p, q) = found.expect("long point pair");
        let (px, py) = match &p { BinaryPoint::Affine { x, y } => (x.clone(), y.clone()), _ => unreachable!() };
        let (qx, qy) = match &q { BinaryPoint::Affine { x, y } => (x.clone(), y.clone()), _ => unreachable!() };
        let k_tan = ctx.mul(&ctx.add(&ctx.square(&px), &py), &ctx.inv(&px));
        // Chart normalized coefficients: a3=u=px, a1=1, a2=a2+k+u+k^2.
        let a = px.clone();
        let r = ctx.one();
        let s = ctx.add(&ctx.add(&ctx.mul(&k_tan, &k_tan), &k_tan), &px);
        let x = ctx.add(&qx, &px);
        let y = ctx.add(&ctx.add(&qy, &py), &ctx.mul(&k_tan, &x));
        let pow = |b: &F2mElement, e: u32| -> F2mElement {
            let mut acc = ctx.one(); let mut base = b.clone(); let mut n = e;
            while n > 0 { if n & 1 == 1 { acc = ctx.mul(&acc, &base); } base = ctx.square(&base); n >>= 1; }
            acc
        };
        let row_zero = |kk: i64| -> F2mElement {
            match kk {
                1 => ctx.one(),
                2 => a.clone(),
                3 => ctx.mul(&s, &ctx.square(&a)),
                4 => {
                    let a4 = pow(&a, 4);
                    let rs_plus_a = ctx.add(&ctx.mul(&r, &s), &a);
                    ctx.mul(&a4, &rs_plus_a)
                }
                _ => ctx.zero(),
            }
        };
        let row_one = |kk: i64| -> F2mElement {
            match kk {
                -2 => {
                    let inner = ctx.add(&ctx.add(&y, &ctx.mul(&r, &x)), &a);
                    ctx.mul(&a, &inner)
                }
                -1 => x.clone(),
                2 => ctx.mul(&ctx.mul(&a, &y), &ctx.inv(&ctx.square(&x))),
                _ => ctx.one(),
            }
        };
        let seed = |m: i64, kk: i64| -> F2mElement {
            if m == 0 {
                if kk < 0 { row_zero(-kk) } else { row_zero(kk) }
            } else if m == 1 {
                row_one(kk)
            } else if m == -1 {
                row_one(-kk)
            } else { ctx.zero() }
        };
        let is_small = |m: i64, kk: i64| -> bool {
            (m == 0 && (-4..=4).contains(&kk)) || ((m == 1 || m == -1) && (-2..=2).contains(&kk))
        };
        fn cdiv(a: i64, b: i64) -> i64 { a.div_euclid(b) }
        let left = |m: i64, kk: i64| -> (i64, i64) {
            let i = cdiv(m + 1, 2);
            let j = cdiv(m, 2);
            let kp = if i == j { cdiv(kk, 2) + 1 }
                else if (m < 0 && kk >= 0) || (m >= 0 && kk < 0) { cdiv(kk + 1, 2) }
                else { cdiv(kk, 2) };
            (i, kp)
        };
        let pivot = |m: i64, kk: i64| -> (i64, i64) {
            let (lm, lk) = left(m, kk);
            let (rm, rk) = (m - lm, kk - lk);
            (lm - rm, lk - rk)
        };
        let combine = |get: &dyn Fn(i64, i64) -> F2mElement, m: i64, kk: i64| -> F2mElement {
            let (um, uk) = left(m, kk);
            let (vm, vk) = (m - um, kk - uk);
            let up_u = get(um, uk + 1);
            let down_u = get(um, uk - 1);
            let up_v = get(vm, vk + 1);
            let down_v = get(vm, vk - 1);
            let uval = get(um, uk);
            let vval = get(vm, vk);
            let t1 = ctx.mul(&ctx.mul(&up_u, &down_u), &ctx.square(&vval));
            let t2 = ctx.mul(&ctx.mul(&up_v, &down_v), &ctx.square(&uval));
            let num = ctx.add(&t1, &t2);
            let (pm, pk) = pivot(m, kk);
            let den = seed(pm, pk);
            ctx.mul(&num, &ctx.inv(&den))
        };
        fn clog2(x: u64) -> u32 { if x <= 1 { 0 } else { 64 - (x - 1).leading_zeros() + 1 } }
        // Build exact Grid.Rule.run via recursive tables keyed (depth, center).
        let mut tables: HashMap<(u32, i64, i64), Vec<F2mElement>> = HashMap::new();
        fn build_table(
            ctx: F2Ctx<'_>, tables: &mut HashMap<(u32, i64, i64), Vec<F2mElement>>,
            t: u32, cm: i64, ck: i64,
            seed: &dyn Fn(i64,i64)->F2mElement,
            is_small: &dyn Fn(i64,i64)->bool,
            combine: &dyn Fn(&dyn Fn(i64,i64)->F2mElement, i64, i64)->F2mElement,
        ) -> Vec<F2mElement> {
            if t == 0 {
                // build 0 = tabulate c (R.update (R.update R.seed))
                let mut out = vec![ctx.zero(); 55];
                let get = |m: i64, kk: i64| -> F2mElement {
                    let idx = (m - cm + 2) as usize % 5;
                    let idxj = (kk - ck + 5) as usize % 11;
                    out[idx * 11 + idxj].clone()
                };
                for i in 0..5 {
                    for j in 0..11 {
                        let m = cm + i as i64 - 2;
                        let kk = ck + j as i64 - 5;
                        let val = if is_small(m, kk) { seed(m, kk) } else {
                            // update (update seed) p: first compute child update(seed)
                            let child = |q: (i64,i64)| -> F2mElement {
                                if is_small(q.0, q.1) { seed(q.0, q.1) } else {
                                    combine(&|a,b| seed(a,b), q.0, q.1)
                                }
                            };
                            combine(&|a,b| child((a,b)), m, kk)
                        };
                        out[i * 11 + j] = val;
                    }
                }
                return out;
            }
            let prev = build_table(ctx, tables, t - 1, cdiv(cm,2), cdiv(ck,2), seed, is_small, combine);
            // center c = cm/2,ck/2
            let (com, cok) = (cdiv(cm,2), cdiv(ck,2));
            let fetch_prev = |m: i64, kk: i64| -> F2mElement {
                let idx = ((m - com + 2).rem_euclid(5)) as usize;
                let idxj = ((kk - cok + 5).rem_euclid(11)) as usize;
                prev[idx * 11 + idxj].clone()
            };
            let mut out = vec![ctx.zero(); 55];
            for i in 0..5 {
                for j in 0..11 {
                    let m = cm + i as i64 - 2; let kk = ck + j as i64 - 5;
                    out[i*11+j] = if is_small(m, kk) { seed(m, kk) } else {
                        combine(&|a,b| fetch_prev(a,b), m, kk)
                    };
                }
            }
            out
        }
        let mut run = |m: i64, kk: i64| -> F2mElement {
            let depth = clog2(m.unsigned_abs().max(kk.unsigned_abs()));
            let table = build_table(ctx, &mut tables, depth, m, kk, &seed, &is_small, &combine);
            let idx = (m - m + 2) as usize % 5;
            let idxj = (kk - kk + 5) as usize % 11;
            table[idx * 11 + idxj].clone()
        };
        let mut net = Ecc2k130Net2::new(&curve, p, q);
        for m in -3i64..=3 {
            for kk in -3i64..=3 {
                let grid = run(m, kk);
                let netv = net.w(&BigInt::from(kk), &BigInt::from(m));
                assert_eq!(grid, netv, "net mismatch at (m={m},k={kk})");
            }
        }
    }

    #[test]
    fn builds_real_ecc2k130_shifted_columns() {
        let cols = build_ecc2k130_real_columns().unwrap();
        assert_eq!(cols.s0, 11);
        assert_eq!(cols.columns.len(), 11);
        for i in 0..cols.columns.len() {
            for j in 0..i {
                assert_ne!(cols.columns[i].x, cols.columns[j].x, "column x collision");
            }
        }
    }
}
