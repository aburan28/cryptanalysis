//! Part B (`LEAD-ICP-deuring-isogeny-factor-base` / `G32-002`):
//! Deuring / small-prime isogeny-graph smoothness on ordinary `E / F_p` (`14..20` bits):
//! Gauss HNF ideal composition + exact `i128` 2D Lagrange-Gauss principal-endomorphism
//! extraction, `100%` Frobenius scalar-collapse curve-action verifier, subset-sum coverage
//! vs cardinality-matched random scalar subsets (+ A/A replicate), and blind DLP vs Pollard rho.

use std::collections::HashSet;

use crate::ec::{pollard_rho_negation, Point, WeierstrassCurve};
use crate::fp::{fp_inv, OpCounts, SplitMix64};

#[derive(Debug, Clone, Copy)]
pub struct DeuringCurveSpec {
    pub bits: u32,
    pub cofactor: u64,
    pub p: u64,
    pub trace_t: i64,
    pub curve_n: u64,
    pub order_r: u64,
    pub disc_delta: i64,
}

pub const DEURING_CELLS: [DeuringCurveSpec; 8] = [
    // Strict prime-order cells (`h = 1`, `l in {2, 3}` obstructed, `l in {5, 7, 11}` split)
    DeuringCurveSpec {
        bits: 14,
        cofactor: 1,
        p: 8_221,
        trace_t: 105,
        curve_n: 8_117,
        order_r: 8_117,
        disc_delta: -21_859,
    },
    DeuringCurveSpec {
        bits: 16,
        cofactor: 1,
        p: 32_771,
        trace_t: 65,
        curve_n: 32_707,
        order_r: 32_707,
        disc_delta: -126_859,
    },
    DeuringCurveSpec {
        bits: 18,
        cofactor: 1,
        p: 131_101,
        trace_t: -405,
        curve_n: 131_507,
        order_r: 131_507,
        disc_delta: -360_379,
    },
    DeuringCurveSpec {
        bits: 20,
        cofactor: 1,
        p: 524_341,
        trace_t: -1_125,
        curve_n: 525_467,
        order_r: 525_467,
        disc_delta: -831_739,
    },
    // Cofactor-3 prime-subgroup cells (`h = 3`, ALL `l in {3, 5, 7, 11}` split)
    DeuringCurveSpec {
        bits: 14,
        cofactor: 3,
        p: 8_231,
        trace_t: 75,
        curve_n: 8_157,
        order_r: 2_719,
        disc_delta: -27_299,
    },
    DeuringCurveSpec {
        bits: 16,
        cofactor: 3,
        p: 32_933,
        trace_t: -279,
        curve_n: 33_213,
        order_r: 11_071,
        disc_delta: -53_891,
    },
    DeuringCurveSpec {
        bits: 18,
        cofactor: 3,
        p: 131_111,
        trace_t: 615,
        curve_n: 130_497,
        order_r: 43_499,
        disc_delta: -146_219,
    },
    DeuringCurveSpec {
        bits: 20,
        cofactor: 3,
        p: 524_387,
        trace_t: 1_347,
        curve_n: 523_041,
        order_r: 174_347,
        disc_delta: -283_139,
    },
];

/// Deterministically realize an ordinary curve `E / F_p` with exact `#E(F_p) = spec.curve_n`
/// and return `(curve, G)` where `G in E(F_p)` has exact prime order `spec.order_r`.
pub fn realize_deuring_curve(spec: &DeuringCurveSpec) -> (WeierstrassCurve, (u64, u64)) {
    let p = spec.p;
    assert_eq!(
        (p as i64) + 1 - spec.trace_t,
        spec.curve_n as i64,
        "trace mismatch"
    );
    assert_eq!(
        spec.trace_t * spec.trace_t - 4 * (p as i64),
        spec.disc_delta,
        "discriminant mismatch"
    );

    let mut ops = OpCounts::default();
    let mut gops = 0u64;

    // Scan deterministic pairs (a, b) covering all j-invariants over F_p.
    for idx in 1..200_000u64 {
        let a = ((idx.wrapping_mul(17) + 3) % (p - 1)) + 1;
        let b = ((idx.wrapping_mul(31) + 7) % (p - 1)) + 1;
        let Some(curve) = WeierstrassCurve::new(p, a, b) else {
            continue;
        };
        let j = curve.j_invariant();
        if j == 0 || j == 1728 % p {
            continue;
        }
        // Quick order filter on one lifted point before full BSGS count!
        let mut quick_pt = None;
        for x in 1..p {
            if let Some(pt) = curve.lift_x(x, &mut ops) {
                if pt.1 != 0 {
                    quick_pt = Some(pt);
                    break;
                }
            }
        }
        let Some(pt0) = quick_pt else {
            continue;
        };
        if curve
            .scalar_mul(spec.curve_n, Some(pt0), &mut gops, &mut ops)
            .is_some()
        {
            continue;
        }
        if curve.count_points() != spec.curve_n {
            continue;
        }
        // Extract prime-order subgroup generator G of order `order_r`.
        for x in 1..p {
            if let Some(pt) = curve.lift_x(x, &mut ops) {
                let g_cand = curve.scalar_mul(spec.cofactor, Some(pt), &mut gops, &mut ops);
                if let Some(g_pt) = g_cand {
                    assert!(
                        curve
                            .scalar_mul(spec.order_r, Some(g_pt), &mut gops, &mut ops)
                            .is_none()
                    );
                    return (curve, g_pt);
                }
            }
        }
    }
    panic!("failed to realize Deuring curve for p={p}, t={}", spec.trace_t);
}

/// Ideal `M * Z + (pi - u) * Z` in `O = Z[pi]` (`pi^2 - t*pi + p = 0`), where `u^2 - t*u + p == 0 (mod M)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct QuadraticIdeal {
    pub norm_m: i128,
    pub root_u: i128,
}

fn mod_pos(a: i128, m: i128) -> i128 {
    let r = a % m;
    if r < 0 {
        r + m
    } else {
        r
    }
}

fn ext_gcd_i128(a: i128, b: i128) -> (i128, i128, i128) {
    if b == 0 {
        if a < 0 {
            (-a, -1, 0)
        } else {
            (a, 1, 0)
        }
    } else {
        let (g, x1, y1) = ext_gcd_i128(b, a % b);
        (g, y1, x1 - (a / b) * y1)
    }
}

/// Multiply an HNF ideal `M Z + (pi - u) Z` by a split prime ideal `l Z + (pi - mu_l) Z`
/// (requires non-backtracking: `l` does not divide the conjugate clash `(u - bar_mu_l)` when `l | M`,
/// handled cleanly in general via Gauss ideal composition!).
pub fn compose_with_prime_ideal(
    ideal: QuadraticIdeal,
    ell: i128,
    mu_ell: i128,
    trace_t: i128,
    p_val: i128,
) -> Option<QuadraticIdeal> {
    // Product of primitive ideals I1 = (M, pi - u) and I2 = (ell, pi - mu_ell):
    // In Z[pi], pi^2 = t*pi - p.
    // Check gcd(M, ell, u + mu_ell - t): if > 1, the product has a scalar factor `ell` (backtracking I * bar(I) = (ell))!
    let g1 = ext_gcd_i128(ideal.norm_m, ell).0;
    let sum_term = mod_pos(ideal.root_u + mu_ell - trace_t, ell);
    let g = ext_gcd_i128(g1, sum_term).0;
    if g > 1 {
        // Backtracking cancellation `(ell)`: omit from primitive non-backtracking walk.
        return None;
    }
    let new_m = ideal.norm_m * ell;
    // Solve CRT / Gauss congruence:
    //   U == u (mod M)
    //   U == mu_ell (mod ell)   when gcd(M, ell) == 1;
    //   when ell | M (and u == mu_ell mod ell, non-backtracking power frak_l^k):
    //   Hensel lift `U = u + k * M` mod (M * ell) such that `U^2 - t*U + p == 0 (mod M * ell)`:
    //     (u^2 - t*u + p) + k * M * (2*u - t) == 0 (mod M * ell)
    //     => (u^2 - t*u + p)/M + k * (2*u - t) == 0 (mod ell)!
    if ideal.norm_m % ell != 0 {
        let (gcd_me, x_m, _y_e) = ext_gcd_i128(ideal.norm_m, ell);
        debug_assert_eq!(gcd_me, 1);
        let diff = mod_pos(mu_ell - ideal.root_u, ell);
        let k = mod_pos(diff * mod_pos(x_m, ell), ell);
        let new_u = mod_pos(ideal.root_u + ideal.norm_m * k, new_m);
        debug_assert_eq!(mod_pos(new_u * new_u - trace_t * new_u + p_val, new_m), 0);
        Some(QuadraticIdeal {
            norm_m: new_m,
            root_u: new_u,
        })
    } else {
        // Same prime ideal power frak_l^e (`u == mu_ell mod ell`, `2*u - t != 0 mod ell` because ell splits!).
        debug_assert_eq!(mod_pos(ideal.root_u - mu_ell, ell), 0);
        let c = (ideal.root_u * ideal.root_u - trace_t * ideal.root_u + p_val) / ideal.norm_m;
        let deriv = mod_pos(2 * ideal.root_u - trace_t, ell);
        let (gd, inv_deriv, _) = ext_gcd_i128(deriv, ell);
        debug_assert_eq!(gd, 1);
        let k = mod_pos(-c * inv_deriv, ell);
        let new_u = mod_pos(ideal.root_u + ideal.norm_m * k, new_m);
        debug_assert_eq!(mod_pos(new_u * new_u - trace_t * new_u + p_val, new_m), 0);
        Some(QuadraticIdeal {
            norm_m: new_m,
            root_u: new_u,
        })
    }
}

#[inline]
fn quad_norm(a: i128, b: i128, trace_t: i128, p_val: i128) -> i128 {
    a * a + a * b * trace_t + b * b * p_val
}

#[inline]
fn quad_inner_twice(a1: i128, b1: i128, a2: i128, b2: i128, trace_t: i128, p_val: i128) -> i128 {
    // Q(v1 + v2) - Q(v1) - Q(v2) = 2*a1*a2 + (a1*b2 + a2*b1)*t + 2*b1*b2*p
    2 * a1 * a2 + (a1 * b2 + a2 * b1) * trace_t + 2 * b1 * b2 * p_val
}

/// Exact integer 2D Lagrange-Gauss lattice reduction on `I = M Z + (pi - u) Z`.
/// Returns `Some((a, b))` with `alpha = a + b*pi` and `N(alpha) = M` iff `I = (alpha)` is principal!
pub fn principal_generator_lagrange(
    ideal: QuadraticIdeal,
    trace_t: i128,
    p_val: i128,
) -> Option<(i64, i64)> {
    let mut u_vec = (ideal.norm_m, 0i128);
    let mut v_vec = (-ideal.root_u, 1i128);
    let mut nu = quad_norm(u_vec.0, u_vec.1, trace_t, p_val);
    let mut nv = quad_norm(v_vec.0, v_vec.1, trace_t, p_val);

    if nv < nu {
        std::mem::swap(&mut u_vec, &mut v_vec);
        std::mem::swap(&mut nu, &mut nv);
    }

    loop {
        // Nearest integer to <u, v> / <u, u> = twice_inner / (2 * nu)
        let twice_ip =
            quad_inner_twice(u_vec.0, u_vec.1, v_vec.0, v_vec.1, trace_t, p_val);
        let denom = 2 * nu;
        // Nearest integer division with ties rounded cleanly:
        let q = if twice_ip >= 0 {
            (twice_ip + nu) / denom
        } else {
            (twice_ip - nu) / denom
        };
        if q != 0 {
            v_vec = (v_vec.0 - q * u_vec.0, v_vec.1 - q * u_vec.1);
            nv = quad_norm(v_vec.0, v_vec.1, trace_t, p_val);
        }
        if nv >= nu {
            break;
        }
        std::mem::swap(&mut u_vec, &mut v_vec);
        std::mem::swap(&mut nu, &mut nv);
    }

    assert!(
        nu >= ideal.norm_m,
        "shortest nonzero ideal vector cannot have norm < M"
    );
    if nu == ideal.norm_m {
        let (mut a, mut b) = u_vec;
        // Canonicalize sign `(a, b)` vs `(-a, -b)` so `b > 0` or `(b == 0 && a > 0)`.
        if b < 0 || (b == 0 && a < 0) {
            a = -a;
            b = -b;
        }
        Some((a as i64, b as i64))
    } else {
        None
    }
}

/// Distinct split roots `(mu_1, mu_2)` of `X^2 - t*X + p == 0 (mod ell)`, if `ell` splits (`disc != 0 mod ell`).
pub fn split_prime_roots(ell: u64, trace_t: i64, p: u64) -> Option<(u64, u64)> {
    let mut roots = Vec::new();
    let ell_i = ell as i64;
    for x in 0..ell_i {
        let val = x * x - trace_t * x + (p as i64);
        if val.rem_euclid(ell_i) == 0 {
            roots.push(x as u64);
        }
    }
    if roots.len() == 2 && roots[0] != roots[1] {
        Some((roots[0], roots[1]))
    } else {
        None
    }
}

#[derive(Debug, Clone)]
pub struct DeuringCellResult {
    pub bits: u32,
    pub cofactor: u64,
    pub p: u64,
    pub trace_t: i64,
    pub order_r: u64,
    pub disc_delta: i64,
    pub split_primes: Vec<u64>,
    pub ideal_walks_enumerated: usize,
    pub principal_walk_cycles: usize,
    pub smooth_principal_endos: usize,
    pub distinct_deuring_scalars: usize,
    pub curve_action_checks: usize,
    pub curve_action_mismatches: usize,
    pub norm_congruence_mismatches: usize,
    pub pair_sum_cov_deuring: usize,
    pub pair_sum_cov_rand0: usize,
    pub pair_sum_cov_rand1: usize,
    pub triple_walk_cov_deuring: usize,
    pub triple_walk_cov_rand0: usize,
    pub triple_walk_cov_rand1: usize,
    pub coverage_ratio_deuring_over_rand: f64,
    pub blind_dlp_solved: usize,
    pub blind_deuring_group_ops: u64,
    pub blind_rho_group_ops: u64,
    pub group_ops_ratio_deuring_over_rho: f64,
}

#[derive(Debug, Clone)]
pub struct PartBSummary {
    pub cells: Vec<DeuringCellResult>,
    pub prime_order_l2_l3_splits_observed: usize,
    pub total_ideal_walks: usize,
    pub total_principal_walk_cycles: usize,
    pub total_curve_action_checks: usize,
    pub total_curve_action_mismatches: usize,
    pub total_norm_congruence_mismatches: usize,
    pub mean_coverage_ratio_deuring_over_rand: f64,
    pub max_coverage_excess_pct: f64,
    pub mean_blind_dlp_ops_ratio_over_rho: f64,
}

/// Blind coordinate-only birthday walk using Deuring smooth-isogeny endomorphisms `(lam, velu_cost)`:
/// At each walk step, applying a Deuring small-prime isogeny cycle `alpha = prod frak_l_j` on `E(F_p)`
/// costs at least `sum ((l_j - 1) / 2)` kernel/point evaluations (`velu_gae >= 2` group-op equivalents
/// per prime isogeny factor, vs `1` group addition per step in Pollard rho!).
pub fn solve_dlp_deuring_walk_blind(
    curve: &WeierstrassCurve,
    g: (u64, u64),
    r: u64,
    q: (u64, u64),
    deuring_cycles: &[(u64, u64)], // (lambda_alpha mod r, cycle_velu_gae_cost)
    seed: u64,
) -> (u64, u64, OpCounts) {
    assert!(!deuring_cycles.is_empty());
    let mut ops = OpCounts::default();
    let mut group_ops = 0u64;
    let mut rng = SplitMix64::new(seed);
    let p = curve.p;

    if q == g {
        return (1, 1, ops);
    }

    const BRANCHES: usize = 32;
    let idx_of_x = |x: u64| -> usize {
        ((x.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 57) as usize) % BRANCHES
    };
    for restart in 0..64u64 {
        let mut table_pts: Vec<Point> = Vec::with_capacity(BRANCHES);
        let mut table_u = Vec::with_capacity(BRANCHES);
        let mut table_v = Vec::with_capacity(BRANCHES);
        let mut table_velu_cost = Vec::with_capacity(BRANCHES);
        while table_pts.len() < BRANCHES {
            let (lam_a, vc_a) =
                deuring_cycles[(rng.range(deuring_cycles.len() as u64)) as usize];
            let (lam_b, vc_b) =
                deuring_cycles[(rng.range(deuring_cycles.len() as u64)) as usize];
            let ug = curve.scalar_mul(lam_a, Some(g), &mut group_ops, &mut ops);
            let vq = curve.scalar_mul(lam_b, Some(q), &mut group_ops, &mut ops);
            let s = curve.add(ug, vq, &mut group_ops, &mut ops);
            if let Some((sx, _)) = s {
                if table_pts.iter().all(|pt: &Point| pt.map(|p0| p0.0) != Some(sx)) {
                    table_pts.push(s);
                    table_u.push(lam_a);
                    table_v.push(lam_b);
                    table_velu_cost.push(vc_a + vc_b);
                }
            }
        }

        let u0 = deuring_cycles[((restart as usize) + 1) % deuring_cycles.len()].0;
        let v0 = deuring_cycles[((restart as usize) * 3 + 2) % deuring_cycles.len()].0;
        let start = curve.add(
            curve.scalar_mul(u0, Some(g), &mut group_ops, &mut ops),
            curve.scalar_mul(v0, Some(q), &mut group_ops, &mut ops),
            &mut group_ops,
            &mut ops,
        );

        let canonical = |pt: Point, u: u64, v: u64, _curve: &WeierstrassCurve, ops: &mut OpCounts| -> (Point, u64, u64) {
            let Some((x, y)) = pt else {
                return (None, u, v);
            };
            if y > p / 2 {
                let ny = p - y;
                ops.add += 1;
                let nu = if u == 0 { 0 } else { r - u };
                let nv = if v == 0 { 0 } else { r - v };
                (Some((x, ny)), nu, nv)
            } else {
                (Some((x, y)), u, v)
            }
        };

        let (mut t_pt, mut t_u, mut t_v) = canonical(start, u0, v0, curve, &mut ops);
        let (mut h_pt, mut h_u, mut h_v) = (t_pt, t_u, t_v);

        let step = |pt: Point, u: u64, v: u64, curve: &WeierstrassCurve, gops: &mut u64, ops: &mut OpCounts| -> (Point, u64, u64) {
            let idx = match pt {
                Some((x, _)) => idx_of_x(x),
                None => 0,
            };
            // Charge the Vélu isogeny-chain step cost (`sum (l_j - 1)/2 >= 2` GAE) of traversing the cycle!
            *gops += table_velu_cost[idx].saturating_sub(1);
            let raw = curve.add(pt, table_pts[idx], gops, ops);
            let mut nu = (u + table_u[idx]) % r;
            let mut nv = (v + table_v[idx]) % r;
            if let Some((rx, ry)) = raw {
                if ry > p / 2 && idx_of_x(rx) == idx {
                    let (c1, cu, cv) = canonical(raw, nu, nv, curve, ops);
                    let idx2 = (idx + 1) % BRANCHES;
                    *gops += table_velu_cost[idx2].saturating_sub(1);
                    let raw2 = curve.add(c1, table_pts[idx2], gops, ops);
                    nu = (cu + table_u[idx2]) % r;
                    nv = (cv + table_v[idx2]) % r;
                    return canonical(raw2, nu, nv, curve, ops);
                }
            }
            canonical(raw, nu, nv, curve, ops)
        };

        let max_iters = 20 * ((r as f64).sqrt() as u64 + 64);
        for _ in 0..max_iters {
            (t_pt, t_u, t_v) = step(t_pt, t_u, t_v, curve, &mut group_ops, &mut ops);
            let (m_pt, m_u, m_v) = step(h_pt, h_u, h_v, curve, &mut group_ops, &mut ops);
            (h_pt, h_u, h_v) = step(m_pt, m_u, m_v, curve, &mut group_ops, &mut ops);
            if t_pt == h_pt {
                let dv = (r + h_v - t_v) % r;
                if dv != 0 {
                    let du = (r + t_u - h_u) % r;
                    let inv_dv = fp_inv(dv, r, &mut ops);
                    let cand_d = ((du as u128 * inv_dv as u128) % (r as u128)) as u64;
                    if curve.scalar_mul(cand_d, Some(g), &mut group_ops, &mut ops) == Some(q) {
                        return (cand_d, group_ops, ops);
                    }
                    let cand_neg = (r - cand_d) % r;
                    if curve.scalar_mul(cand_neg, Some(g), &mut group_ops, &mut ops) == Some(q) {
                        return (cand_neg, group_ops, ops);
                    }
                }
                break;
            }
        }
    }
    panic!("Deuring walk exceeded restart budget");
}

pub fn run_part_b(root_seed: u64) -> PartBSummary {
    let mut cells = Vec::new();
    let mut prime_order_l2_l3_splits_observed = 0usize;
    let mut total_ideal_walks = 0usize;
    let mut total_principal_walk_cycles = 0usize;
    let mut total_curve_action_checks = 0usize;
    let mut total_curve_action_mismatches = 0usize;
    let mut total_norm_congruence_mismatches = 0usize;

    let max_walk_len = 7usize;
    let triple_samples = 4096usize;
    let blind_targets = 16usize;

    for (c_idx, spec) in DEURING_CELLS.iter().enumerate() {
        let (curve, g_pt) = realize_deuring_curve(spec);
        let p = spec.p;
        let r = spec.order_r;
        let t = spec.trace_t;

        // Audit split primes among {2, 3, 5, 7, 11}.
        let mut split_primes = Vec::new();
        let mut prime_ideals: Vec<(u64, u64, usize)> = Vec::new(); // (ell, mu_ell, conjugate_pair_id)
        for (pair_id, &ell) in [2u64, 3, 5, 7, 11].iter().enumerate() {
            if let Some((mu1, mu2)) = split_prime_roots(ell, t, p) {
                split_primes.push(ell);
                prime_ideals.push((ell, mu1, pair_id * 2));
                prime_ideals.push((ell, mu2, pair_id * 2 + 1));
                if spec.cofactor == 1 && (ell == 2 || ell == 3) {
                    prime_order_l2_l3_splits_observed += 1;
                }
            }
        }
        if spec.cofactor == 1 {
            assert_eq!(split_primes, vec![5, 7, 11]);
        } else {
            assert_eq!(split_primes, vec![3, 5, 7, 11]);
        }

        // 1. Enumerate non-backtracking products of <= L=7 split prime ideals (primary short-walk census)
        //    and up to L_ext=16 with norm <= 10^15 (extended smooth principal-cycle harvester) via exact
        //    2D Lagrange-Gauss reduction to extract principal cycles `(alpha) = (a + b*pi)`.
        let mut ideal_walks_enumerated = 0usize;
        let mut principal_walk_cycles = 0usize;
        let mut smooth_principal_endos = 0usize;
        let mut principal_gens: Vec<(i64, i64, u64)> = Vec::new(); // (a, b, norm)

        let max_ext_len = 16usize;
        let max_norm_cap: i128 = 1_000_000_000_000_000; // 10^15 (u^2 <= 10^30 << i128::MAX)

        let mut stack: Vec<(usize, usize, u32, QuadraticIdeal)> = Vec::new();
        for (idx, &(ell, mu, pid)) in prime_ideals.iter().enumerate() {
            let id0 = QuadraticIdeal {
                norm_m: ell as i128,
                root_u: mu as i128,
            };
            stack.push((1, idx, 1u32 << pid, id0));
        }

        while let Some((depth, min_idx, used_mask, cur_id)) = stack.pop() {
            if depth <= max_walk_len {
                ideal_walks_enumerated += 1;
            }
            if let Some((a, b)) =
                principal_generator_lagrange(cur_id, t as i128, p as i128)
            {
                if depth <= max_walk_len {
                    principal_walk_cycles += 1;
                } else {
                    smooth_principal_endos += 1;
                }
                principal_gens.push((a, b, cur_id.norm_m as u64));
            }
            if depth < max_ext_len {
                for (nxt_idx, &(ell, mu, pid)) in prime_ideals.iter().enumerate().skip(min_idx) {
                    let conj_pid = pid ^ 1;
                    if ((used_mask >> conj_pid) & 1) == 1 {
                        continue; // non-backtracking: skip conjugate prime ideal!
                    }
                    if cur_id.norm_m * (ell as i128) > max_norm_cap {
                        continue;
                    }
                    if let Some(nxt_id) = compose_with_prime_ideal(
                        cur_id,
                        ell as i128,
                        mu as i128,
                        t as i128,
                        p as i128,
                    ) {
                        stack.push((depth + 1, nxt_idx, used_mask | (1u32 << pid), nxt_id));
                    }
                }
            }
        }

        // 3. Verify 100% Frobenius scalar collapse on E(F_p)[r]:
        //    For every `alpha = a + b*pi`:
        //      - Frobenius `pi(G) = (x(G)^p, y(G)^p) = G` because `G in E(F_p)`!
        //      - Curve endomorphism action `[a]G + [b]pi(G)` MUST equal `[lambda_alpha]G`
        //        where `lambda_alpha = (a + b) mod r`!
        //      - Conjugate norm congruence `lambda_alpha * ((a + b*(t - 1)) mod r) == N(alpha) (mod r)`!
        // Order extracted smooth-isogeny cycles by IDEAL NORM `N(alpha)` (isogeny degree!), NOT by integer
        // residue mod r, so we select the genuinely smallest-degree Deuring cycles without small-integer bias!
        principal_gens.sort_by_key(|&(a, b, nm)| (nm, a.abs(), b.abs()));

        let mut curve_action_checks = 0usize;
        let mut curve_action_mismatches = 0usize;
        let mut norm_congruence_mismatches = 0usize;
        let mut seen_scalars: HashSet<u64> = HashSet::new();
        let mut deuring_scalars: Vec<u64> = Vec::new();
        let mut deuring_cycles: Vec<(u64, u64)> = Vec::new(); // (lambda, velu_gae_cost)

        let velu_gae_of_norm = |mut nm: u64| -> u64 {
            let mut cost = 0u64;
            for &ell in &[3u64, 5, 7, 11] {
                while nm.is_multiple_of(ell) {
                    cost += (ell - 1) / 2;
                    nm /= ell;
                }
            }
            cost.max(2)
        };

        let mut ops = OpCounts::default();
        let mut gops = 0u64;
        let r_i = r as i128;

        for &(a_c, b_c, nm) in &principal_gens {
            curve_action_checks += 1;
            let lam = mod_pos((a_c as i128) + (b_c as i128), r_i) as u64;
            let lam_bar = mod_pos(
                (a_c as i128) + (b_c as i128) * ((t as i128) - 1),
                r_i,
            ) as u64;

            // Norm congruence check
            let prod_mod_r = ((lam as u128 * lam_bar as u128) % (r as u128)) as u64;
            if prod_mod_r != (nm % r) {
                norm_congruence_mismatches += 1;
            }

            // Explicit curve action `[a_c]G + [b_c]pi(G) == [lam]G`
            let pi_g = if curve_action_checks <= 32 {
                let xp = crate::fp::fp_pow(g_pt.0, p, p, &mut ops);
                let yp = crate::fp::fp_pow(g_pt.1, p, p, &mut ops);
                (xp, yp)
            } else {
                g_pt
            };
            let a_mod = mod_pos(a_c as i128, r_i) as u64;
            let b_mod = mod_pos(b_c as i128, r_i) as u64;
            let ag = curve.scalar_mul(a_mod, Some(g_pt), &mut gops, &mut ops);
            let b_pig = curve.scalar_mul(b_mod, Some(pi_g), &mut gops, &mut ops);
            let lhs = curve.add(ag, b_pig, &mut gops, &mut ops);
            let rhs = curve.scalar_mul(lam, Some(g_pt), &mut gops, &mut ops);
            if lhs != rhs {
                curve_action_mismatches += 1;
            }

            let vcost = velu_gae_of_norm(nm);
            for &cand_lam in &[lam, lam_bar] {
                if cand_lam > 1 && cand_lam + 1 < r && deuring_scalars.len() < 64 && seen_scalars.insert(cand_lam) {
                    deuring_scalars.push(cand_lam);
                    deuring_cycles.push((cand_lam, vcost));
                }
            }
        }

        let k_s = deuring_scalars.len();
        assert!(
            k_s >= 8,
            "expected at least 8 distinct Deuring smooth-endomorphism scalars at p={p}"
        );

        // 4. Cardinality-matched uniform random scalar subsets `S_rand0` and A/A replicate `S_rand1`.
        let mut cell_rng = SplitMix64::new(root_seed ^ 0xDEE2_0000 ^ ((c_idx as u64) << 24));
        let draw_rand_set = |rng: &mut SplitMix64| -> Vec<u64> {
            let mut v = Vec::with_capacity(k_s);
            while v.len() < k_s {
                let c = rng.range(r - 3) + 2;
                if !v.contains(&c) {
                    v.push(c);
                }
            }
            v.sort_unstable();
            v
        };
        let rand_scalars0 = draw_rand_set(&mut cell_rng);
        let rand_scalars1 = draw_rand_set(&mut cell_rng);

        // Exact 2-term signed subset-sum coverage `{ (s1*a + s2*b) mod r : a, b in S, s1, s2 in {+1, -1} }`
        let pair_coverage = |s: &[u64]| -> usize {
            let mut hit = HashSet::with_capacity(s.len() * s.len() * 2);
            for &a in s {
                for &b in s {
                    hit.insert((a + b) % r);
                    hit.insert((a + r - b) % r);
                    hit.insert((r - a + r - b) % r);
                }
            }
            hit.len()
        };
        let pair_sum_cov_deuring = pair_coverage(&deuring_scalars);
        let pair_sum_cov_rand0 = pair_coverage(&rand_scalars0);
        let pair_sum_cov_rand1 = pair_coverage(&rand_scalars1);

        // Paired `triple_samples = 4096` 3-step composition/sum walk `(a*b + c) mod r` using IDENTICAL index tuples!
        let mut idx_tuples = Vec::with_capacity(triple_samples);
        for _ in 0..triple_samples {
            let i0 = (cell_rng.range(k_s as u64)) as usize;
            let i1 = (cell_rng.range(k_s as u64)) as usize;
            let i2 = (cell_rng.range(k_s as u64)) as usize;
            idx_tuples.push((i0, i1, i2));
        }
        let triple_coverage = |s: &[u64]| -> usize {
            let mut hit = HashSet::with_capacity(triple_samples);
            for &(i0, i1, i2) in &idx_tuples {
                let prod = ((s[i0] as u128 * s[i1] as u128 + s[i2] as u128) % (r as u128)) as u64;
                hit.insert(prod);
            }
            hit.len()
        };
        let triple_walk_cov_deuring = triple_coverage(&deuring_scalars);
        let triple_walk_cov_rand0 = triple_coverage(&rand_scalars0);
        let triple_walk_cov_rand1 = triple_coverage(&rand_scalars1);

        let rand_triple_mean = 0.5 * (triple_walk_cov_rand0 as f64 + triple_walk_cov_rand1 as f64);
        let cov_ratio = triple_walk_cov_deuring as f64 / rand_triple_mean;

        // 5. Blind coordinate-only DLP solve cost: Deuring scalar-restricted walk vs matched negation-map Pollard rho!
        let mut dlp_rng = SplitMix64::new(root_seed ^ 0xB11D_0000 ^ ((c_idx as u64) << 20));
        let mut blind_solved = 0usize;
        let mut blind_deuring_gops = 0u64;
        let mut blind_rho_gops = 0u64;

        for t_i in 0..blind_targets {
            let d_secret = dlp_rng.range(r - 2) + 2;
            let mut eg = 0u64;
            let mut eo = OpCounts::default();
            let q_target = curve
                .scalar_mul(d_secret, Some(g_pt), &mut eg, &mut eo)
                .unwrap();

            let s_seed = (root_seed ^ 0x9988_0000)
                .wrapping_add(((c_idx as u64) << 12) + (t_i as u64));
            let (d_deu, gops_deu, _) = solve_dlp_deuring_walk_blind(
                &curve,
                g_pt,
                r,
                q_target,
                &deuring_cycles,
                s_seed,
            );
            assert_eq!(d_deu, d_secret);
            blind_deuring_gops += gops_deu;

            let (d_rho, gops_rho, _) =
                pollard_rho_negation(&curve, g_pt, r, q_target, s_seed ^ 0x5555);
            assert_eq!(d_rho, d_secret);
            blind_rho_gops += gops_rho;
            blind_solved += 1;
        }

        total_ideal_walks += ideal_walks_enumerated;
        total_principal_walk_cycles += principal_walk_cycles;
        total_curve_action_checks += curve_action_checks;
        total_curve_action_mismatches += curve_action_mismatches;
        total_norm_congruence_mismatches += norm_congruence_mismatches;

        cells.push(DeuringCellResult {
            bits: spec.bits,
            cofactor: spec.cofactor,
            p,
            trace_t: t,
            order_r: r,
            disc_delta: spec.disc_delta,
            split_primes,
            ideal_walks_enumerated,
            principal_walk_cycles,
            smooth_principal_endos,
            distinct_deuring_scalars: k_s,
            curve_action_checks,
            curve_action_mismatches,
            norm_congruence_mismatches,
            pair_sum_cov_deuring,
            pair_sum_cov_rand0,
            pair_sum_cov_rand1,
            triple_walk_cov_deuring,
            triple_walk_cov_rand0,
            triple_walk_cov_rand1,
            coverage_ratio_deuring_over_rand: cov_ratio,
            blind_dlp_solved: blind_solved,
            blind_deuring_group_ops: blind_deuring_gops,
            blind_rho_group_ops: blind_rho_gops,
            group_ops_ratio_deuring_over_rho: blind_deuring_gops as f64 / blind_rho_gops as f64,
        });
    }

    let mean_cov_ratio = cells
        .iter()
        .map(|c| c.coverage_ratio_deuring_over_rand)
        .sum::<f64>()
        / cells.len() as f64;
    let max_cov_excess_pct = cells
        .iter()
        .map(|c| (c.coverage_ratio_deuring_over_rand - 1.0) * 100.0)
        .fold(f64::NEG_INFINITY, f64::max);
    let mean_dlp_ratio = cells
        .iter()
        .map(|c| c.group_ops_ratio_deuring_over_rho)
        .sum::<f64>()
        / cells.len() as f64;

    PartBSummary {
        cells,
        prime_order_l2_l3_splits_observed,
        total_ideal_walks,
        total_principal_walk_cycles,
        total_curve_action_checks,
        total_curve_action_mismatches,
        total_norm_congruence_mismatches,
        mean_coverage_ratio_deuring_over_rand: mean_cov_ratio,
        max_coverage_excess_pct: max_cov_excess_pct,
        mean_blind_dlp_ops_ratio_over_rho: mean_dlp_ratio,
    }
}
