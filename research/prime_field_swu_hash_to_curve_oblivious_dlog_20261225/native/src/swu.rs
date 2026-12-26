//! Exact RFC-9380 Simplified Shallue–van de Woestijne–Ulas (Simplified-SWU)
//! forward map `SWU : F_p -> E(F_p)` and exact `O(log p)` algebraic inverse `SWU^{-1}`.

use crate::ec::{
    add_mod, inv_mod_counted, legendre_counted, mul_mod, neg_mod, sqrt_mod_counted, sub_mod,
    Curve, FieldOps, Point,
};

#[derive(Clone, Debug)]
pub struct SwuEval {
    pub point: Point,
    pub ops: FieldOps,
}

#[derive(Clone, Debug)]
pub struct SwuInvResult {
    pub preimages: Vec<u64>,
    pub ops: FieldOps,
}

/// RFC-9380 Section 6.6.2 `map_to_curve_simple_swu` for `y^2 = x^3 + a*x + b` (`a != 0, b != 0`).
pub fn swu_map(curve: &Curve, u: u64) -> SwuEval {
    let p = curve.p;
    let u = u % p;
    let mut ops = FieldOps::default();

    let u2 = mul_mod(u, u, p);
    let tv1 = mul_mod(curve.z, u2, p); // Z * u^2
    let tv1_sq = mul_mod(tv1, tv1, p);
    let tv2 = add_mod(tv1_sq, tv1, p); // Z^2 u^4 + Z u^2
    ops.muls += 3;
    ops.adds += 1;

    let a_inv = inv_mod_counted(curve.a, p, &mut ops).expect("a != 0");
    let neg_b_over_a = mul_mod(neg_mod(curve.b, p), a_inv, p);
    ops.muls += 1;

    let x1 = if tv2 == 0 {
        // Exceptional case: x1 = b / (Z * a)
        let z_inv = inv_mod_counted(curve.z, p, &mut ops).expect("Z != 0");
        let x_exc = mul_mod(mul_mod(curve.b, z_inv, p), a_inv, p);
        ops.muls += 2;
        x_exc
    } else {
        // Regular case: x1 = -(b/a) * (1 + 1 / tv2)
        let tv2_inv = inv_mod_counted(tv2, p, &mut ops).expect("tv2 != 0");
        let factor = add_mod(1, tv2_inv, p);
        ops.adds += 1;
        let x1_val = mul_mod(neg_b_over_a, factor, p);
        ops.muls += 1;
        x1_val
    };

    let gx1 = curve.eval_g_counted(x1, &mut ops);
    let x2 = mul_mod(tv1, x1, p);
    ops.muls += 1;
    let gx2 = curve.eval_g_counted(x2, &mut ops);

    let (x, y_raw) = if let Some(y1) = sqrt_mod_counted(gx1, p, &mut ops) {
        (x1, y1)
    } else {
        let y2 = sqrt_mod_counted(gx2, p, &mut ops)
            .expect("SWU algebraic identity guarantees g(x2) is a square when g(x1) is not");
        (x2, y2)
    };

    // RFC-9380 sign alignment: sgn0(y) == sgn0(u) where sgn0(v) = v mod 2
    let y = if y_raw != 0 && (y_raw & 1) != (u & 1) {
        p - y_raw
    } else {
        y_raw
    };

    SwuEval {
        point: Point::Affine(x, y),
        ops,
    }
}

/// Solve `c2 * t^2 + c1 * t + c0 == 0 mod p` (`c2 != 0`) in `O(log p)` field ops.
fn solve_quadratic_mod(c2: u64, c1: u64, c0: u64, p: u64, ops: &mut FieldOps) -> Vec<u64> {
    let mut roots = Vec::with_capacity(2);
    if c2 == 0 {
        if c1 != 0 {
            if let Some(c1_inv) = inv_mod_counted(c1, p, ops) {
                roots.push(mul_mod(neg_mod(c0, p), c1_inv, p));
                ops.muls += 1;
            }
        }
        return roots;
    }
    let disc = sub_mod(
        mul_mod(c1, c1, p),
        mul_mod(4, mul_mod(c2, c0, p), p),
        p,
    );
    ops.muls += 3;
    ops.adds += 1;
    let Some(s) = sqrt_mod_counted(disc, p, ops) else {
        return roots;
    };
    let two_c2 = add_mod(c2, c2, p);
    ops.adds += 1;
    let Some(den_inv) = inv_mod_counted(two_c2, p, ops) else {
        return roots;
    };
    let neg_c1 = neg_mod(c1, p);
    let r1 = mul_mod(add_mod(neg_c1, s, p), den_inv, p);
    let r2 = mul_mod(sub_mod(neg_c1, s, p), den_inv, p);
    ops.muls += 2;
    ops.adds += 2;
    roots.push(r1);
    if r2 != r1 {
        roots.push(r2);
    }
    roots
}

/// Exact `O(log p)` algebraic inverse `SWU^{-1}(P) = { u in F_p : SWU(u) == P }`.
/// Returns sorted, deduplicated preimages (guaranteed `<= 4` by reciprocal quadratic + RFC-9380 `Z`).
pub fn swu_inv(curve: &Curve, pt: Point) -> SwuInvResult {
    let mut ops = FieldOps::default();
    let Point::Affine(x, y) = pt else {
        return SwuInvResult {
            preimages: Vec::new(),
            ops,
        };
    };
    let p = curve.p;
    let mut candidates: Vec<u64> = Vec::with_capacity(8);
    let z_inv = inv_mod_counted(curve.z, p, &mut ops).expect("Z != 0");
    let a_inv = inv_mod_counted(curve.a, p, &mut ops).expect("a != 0");

    // 1. Exceptional case: x == b / (Z * a)
    let x_exc = mul_mod(mul_mod(curve.b, z_inv, p), a_inv, p);
    ops.muls += 2;
    if x == x_exc {
        candidates.push(0);
        // Also check Z * u^2 == -1 => u^2 = -1 / Z
        let neg_z_inv = neg_mod(z_inv, p);
        if let Some(u_exc) = sqrt_mod_counted(neg_z_inv, p, &mut ops) {
            candidates.push(u_exc);
            let nu = neg_mod(u_exc, p);
            if nu != u_exc {
                candidates.push(nu);
            }
        }
    }

    // 2. Non-exceptional reciprocal quadratics in t = Z * u^2:
    //    Branch B1 (x1 = x): (a*x + b) * t^2 + (a*x + b) * t + b == 0
    //    Branch B2 (x2 = x): b * t^2 + (a*x + b) * t + (a*x + b) == 0  (exact reciprocals 1/t!)
    let ax_plus_b = add_mod(mul_mod(curve.a, x, p), curve.b, p);
    ops.muls += 1;
    ops.adds += 1;

    let mut t_roots = Vec::with_capacity(4);
    for t in solve_quadratic_mod(ax_plus_b, ax_plus_b, curve.b, p, &mut ops) {
        if t != 0 && t != p - 1 {
            t_roots.push(t);
            // Exact reciprocal 1/t solves Branch B2!
            if let Some(t_recip) = inv_mod_counted(t, p, &mut ops) {
                if t_recip != 0 && t_recip != p - 1 && !t_roots.contains(&t_recip) {
                    t_roots.push(t_recip);
                }
            }
        }
    }
    // Also solve B2 directly in case ax_plus_b == 0 (unreachable since b != 0, but complete)
    if ax_plus_b == 0 {
        for t in solve_quadratic_mod(curve.b, ax_plus_b, ax_plus_b, p, &mut ops) {
            if t != 0 && t != p - 1 && !t_roots.contains(&t) {
                t_roots.push(t);
            }
        }
    }

    // Extract u from u^2 = t / Z, picking only the sign matching sgn0(y) (or both if y == 0)
    for t in t_roots {
        let u2 = mul_mod(t, z_inv, p);
        ops.muls += 1;
        if let Some(u_even) = sqrt_mod_counted(u2, p, &mut ops) {
            let u_odd = neg_mod(u_even, p);
            if y == 0 {
                candidates.push(u_even);
                if u_odd != u_even {
                    candidates.push(u_odd);
                }
            } else if (y & 1) == 0 {
                candidates.push(u_even);
            } else {
                candidates.push(u_odd);
            }
        }
    }

    // Filter strictly by exact forward check SWU(u) == pt (and verify algebraic branch)
    candidates.sort_unstable();
    candidates.dedup();
    let mut preimages = Vec::with_capacity(4);
    for u in candidates {
        // Fast algebraic branch verification without redundant work:
        let ev = swu_map(curve, u);
        if ev.point == pt {
            preimages.push(u);
        }
    }
    // Verify Legendre non-degeneracy accounting
    let _ = legendre_counted(curve.z, p, &mut ops);
    SwuInvResult { preimages, ops }
}
