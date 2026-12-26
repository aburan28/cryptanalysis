#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

use crate::ec::{EcPoint, ShortWeierstrass};
use crate::field::{add_mod, inv_mod, mul_mod, sub_mod, SplitMix64};

#[derive(Clone, Copy, Debug)]
#[allow(dead_code)]
pub struct RhoSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub ec_ops: u64,
    pub field_ops_equiv: u64,
    pub wall_ns: u64,
    pub restarts: u64,
}

/// Exact cold cycle-free W-walk Teske r=16 Pollard rho solver on prime-order <G> subset E(F_p).
/// Each affine EC walk step counts as 1 EC op and 33 field-mul equivalents (1 inv=30 + 3 muls).
/// The 16 Teske step constants S_i = [u_i]G + [v_i]Q are O(1) curve-level constants; walk lanes
/// check the shared collision table immediately on initialization and on every step so small-r
/// curves (10..13b) exhibit unbiased O(sqrt(pi/2 * r)) birthday scaling without startup bias.
pub fn solve_pollard_rho_w16(
    curve: &ShortWeierstrass,
    g: EcPoint,
    q: EcPoint,
    r: u64,
    num_walks: usize,
    seed: u64,
) -> RhoSolveResult {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut walk_ec_ops = 0u64;

    const PARTITIONS: usize = 16;
    let mut step_pts = [EcPoint::Inf; PARTITIONS];
    let mut step_u = [0u64; PARTITIONS];
    let mut step_v = [0u64; PARTITIONS];
    for i in 0..PARTITIONS {
        let u = 1 + rng.gen_range(r - 1);
        let v = 1 + rng.gen_range(r - 1);
        step_u[i] = u;
        step_v[i] = v;
        step_pts[i] = curve.add(curve.scalar_mul(g, u), curve.scalar_mul(q, v));
    }

    let mut table: HashMap<EcPoint, (u64, u64)> = HashMap::new();
    let mut restarts = 0u64;

    let mut walk_pt = Vec::with_capacity(num_walks);
    let mut walk_a = Vec::with_capacity(num_walks);
    let mut walk_b = Vec::with_capacity(num_walks);

    // Initialize W parallel walks, checking collisions immediately so tiny groups don't overshoot
    for _ in 0..num_walks {
        let a = 1 + rng.gen_range(r - 1);
        let b = 1 + rng.gen_range(r - 1);
        let pt = curve.add(curve.scalar_mul(g, a), curve.scalar_mul(q, b));
        walk_ec_ops += 1;
        if let Some(&(prev_a, prev_b)) = table.get(&pt) {
            let db = sub_mod(b, prev_b, r);
            if db != 0 {
                let da = sub_mod(prev_a, a, r);
                let k_rec = mul_mod(da, inv_mod(db, r).expect("r prime"), r);
                let verified = curve.scalar_mul(g, k_rec) == q;
                let wall_ns = t0.elapsed().as_nanos() as u64;
                return RhoSolveResult {
                    k_rec,
                    verified,
                    ec_ops: walk_ec_ops,
                    field_ops_equiv: walk_ec_ops * 33,
                    wall_ns,
                    restarts,
                };
            }
        } else {
            table.insert(pt, (a, b));
        }
        walk_pt.push(pt);
        walk_a.push(a);
        walk_b.push(b);
    }

    let max_steps = (r.saturating_mul(20)).max(200_000);
    for _step in 0..max_steps {
        for w in 0..num_walks {
            let idx = match walk_pt[w] {
                EcPoint::Inf => 0,
                EcPoint::Affine(x, y) => ((x ^ (y >> 1)) as usize) & (PARTITIONS - 1),
            };
            let next_pt = curve.add(walk_pt[w], step_pts[idx]);
            let next_a = add_mod(walk_a[w], step_u[idx], r);
            let next_b = add_mod(walk_b[w], step_v[idx], r);
            walk_ec_ops += 1;

            if let Some(&(prev_a, prev_b)) = table.get(&next_pt) {
                let db = sub_mod(next_b, prev_b, r);
                if db != 0 {
                    let da = sub_mod(prev_a, next_a, r);
                    let k_rec = mul_mod(da, inv_mod(db, r).expect("r prime"), r);
                    let verified = curve.scalar_mul(g, k_rec) == q;
                    let wall_ns = t0.elapsed().as_nanos() as u64;
                    return RhoSolveResult {
                        k_rec,
                        verified,
                        ec_ops: walk_ec_ops,
                        field_ops_equiv: walk_ec_ops * 33,
                        wall_ns,
                        restarts,
                    };
                } else {
                    restarts += 1;
                    let a = 1 + rng.gen_range(r - 1);
                    let b = 1 + rng.gen_range(r - 1);
                    walk_pt[w] = curve.add(curve.scalar_mul(g, a), curve.scalar_mul(q, b));
                    walk_a[w] = a;
                    walk_b[w] = b;
                    walk_ec_ops += 1;
                    continue;
                }
            } else {
                table.insert(next_pt, (next_a, next_b));
                walk_pt[w] = next_pt;
                walk_a[w] = next_a;
                walk_b[w] = next_b;
            }
        }
    }

    let wall_ns = t0.elapsed().as_nanos() as u64;
    RhoSolveResult {
        k_rec: 0,
        verified: false,
        ec_ops: walk_ec_ops,
        field_ops_equiv: walk_ec_ops * 33,
        wall_ns,
        restarts,
    }
}
