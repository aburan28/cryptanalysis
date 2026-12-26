//! Permutation-null mutual information estimator, auxiliary k=1 reduced Tate
//! self-pairing verifier, single-curve cyclefree_pollard_rho baseline, and
//! cross-curve Cl(O) crater_bridged_rho solver.

use crate::ec_volcano::{build_crater_cycle, curve_from_j_and_order, hilbert_poly_fp, CurveFp, PtFp, VolcanoCell};
use crate::fp_poly::{
    fp_add, fp_inv, fp_mul, fp_pow, fp_sqr, fp_sqrt, fp_sub, is_prime_u64, legendre, mod_inv_u64,
    poly_roots_fp, OpCounter, SplitMix64,
};

#[derive(Clone, Copy, Debug)]
pub struct MiPermStat {
    pub mi_obs_bits: f64,
    pub mi_perm_mean_bits: f64,
    pub mi_perm_std_bits: f64,
    pub delta_mi_bits: f64,
    pub z_score: f64,
}

/// Plugin discrete mutual information `I(X; Y)` in bits on `0..nx` x `0..ny`.
pub fn plugin_mi_bits(xs: &[usize], ys: &[usize], nx: usize, ny: usize) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    if n == 0 {
        return 0.0;
    }
    let mut cx = vec![0usize; nx];
    let mut cy = vec![0usize; ny];
    let mut cxy = vec![0usize; nx * ny];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        cx[x] += 1;
        cy[y] += 1;
        cxy[x * ny + y] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0f64;
    for x in 0..nx {
        if cx[x] == 0 {
            continue;
        }
        let px = cx[x] as f64 / nf;
        for y in 0..ny {
            let j = cxy[x * ny + y];
            if j == 0 {
                continue;
            }
            let py = cy[y] as f64 / nf;
            let pxy = j as f64 / nf;
            mi += pxy * (pxy / (px * py)).log2();
        }
    }
    mi.max(0.0)
}

/// Evaluate discrete MI against both modular (`d % n_buckets`) and MSB (`(d * n_buckets) / r`) targets,
/// permuting distinct queried group elements `point_keys[i]` -> `pi(d)` so repeated draws of the same
/// curve point `Q_i == Q_j` receive a single consistent permuted discrete log under the null.
#[derive(Clone, Copy, Debug)]
pub struct DualTargetMiStat {
    pub mod_stat: MiPermStat,
    pub msb_stat: MiPermStat,
    pub best: MiPermStat,
}

/// Evaluate discrete MI against both modular (`d % ny_mod`) and MSB (`(d * n_buckets) / r`) targets,
/// bias-correcting each target via `(I_obs - mean(I_perm)) / std(I_perm)` over `n_perms` shuffles
/// of distinct points (or Kummer classes `{d, r - d}` with exact sign restoration when `is_even_kummer` is true).
#[allow(clippy::too_many_arguments)]
pub fn permutation_mi_test_dual(
    features: &[usize],
    nx: usize,
    curve_tags: &[u64],
    secrets_d: &[u64],
    curve_rs: &[u64],
    ny_mod: usize,
    n_buckets: usize,
    is_even_kummer: bool,
    n_perms: usize,
    rng: &mut SplitMix64,
) -> DualTargetMiStat {
    let n = features.len();
    assert_eq!(n, curve_tags.len());
    assert_eq!(n, secrets_d.len());
    assert_eq!(n, curve_rs.len());

    let zero_stat = MiPermStat {
        mi_obs_bits: 0.0,
        mi_perm_mean_bits: 0.0,
        mi_perm_std_bits: 0.0,
        delta_mi_bits: 0.0,
        z_score: 0.0,
    };
    let first = features[0];
    if features.iter().all(|&v| v == first) {
        return DualTargetMiStat {
            mod_stat: zero_stat,
            msb_stat: zero_stat,
            best: zero_stat,
        };
    }

    let ys_mod: Vec<usize> = secrets_d.iter().map(|&d| (d as usize) % ny_mod).collect();
    let ys_msb: Vec<usize> = secrets_d
        .iter()
        .zip(curve_rs.iter())
        .map(|(&d, &ri)| {
            (((d as u128) * (n_buckets as u128)) / (ri as u128)).min((n_buckets - 1) as u128)
                as usize
        })
        .collect();
    let obs_mod = plugin_mi_bits(features, &ys_mod, nx, ny_mod);
    let obs_msb = plugin_mi_bits(features, &ys_msb, nx, n_buckets);

    let mut raw_keys: Vec<(u64, u64, u64)> = Vec::with_capacity(n);
    let mut neg_flags: Vec<bool> = Vec::with_capacity(n);
    for i in 0..n {
        let d = secrets_d[i];
        let ri = curve_rs[i];
        if is_even_kummer {
            let rep = d.min(ri - d);
            raw_keys.push((curve_tags[i], rep, ri));
            neg_flags.push(d > ri - d);
        } else {
            raw_keys.push((curve_tags[i], d, ri));
            neg_flags.push(false);
        }
    }
    let mut ukeys = raw_keys.clone();
    ukeys.sort_unstable();
    ukeys.dedup();
    let trial_uid: Vec<usize> = raw_keys
        .iter()
        .map(|k| ukeys.binary_search(k).unwrap())
        .collect();

    let mut perm_uk = ukeys.clone();
    let mut pm_mod = vec![0usize; n];
    let mut pm_msb = vec![0usize; n];
    let mut vals_mod = Vec::with_capacity(n_perms);
    let mut vals_msb = Vec::with_capacity(n_perms);
    for _ in 0..n_perms {
        rng.shuffle(&mut perm_uk);
        for i in 0..n {
            let (_, rep_d, rep_r) = perm_uk[trial_uid[i]];
            let pd = if neg_flags[i] { rep_r - rep_d } else { rep_d };
            pm_mod[i] = (pd as usize) % ny_mod;
            pm_msb[i] = (((pd as u128) * (n_buckets as u128)) / (rep_r as u128))
                .min((n_buckets - 1) as u128) as usize;
        }
        vals_mod.push(plugin_mi_bits(features, &pm_mod, nx, ny_mod));
        vals_msb.push(plugin_mi_bits(features, &pm_msb, nx, n_buckets));
    }

    let summarize = |obs: f64, vals: &[f64]| -> MiPermStat {
        let mean = vals.iter().sum::<f64>() / (n_perms as f64);
        let var = vals
            .iter()
            .map(|&v| {
                let diff = v - mean;
                diff * diff
            })
            .sum::<f64>()
            / ((n_perms - 1).max(1) as f64);
        let std = var.sqrt();
        let delta = obs - mean;
        let z = if std > 1e-12 { delta / std } else { 0.0 };
        MiPermStat {
            mi_obs_bits: obs,
            mi_perm_mean_bits: mean,
            mi_perm_std_bits: std,
            delta_mi_bits: delta,
            z_score: z,
        }
    };

    let mod_stat = summarize(obs_mod, &vals_mod);
    let msb_stat = summarize(obs_msb, &vals_msb);
    let best = if mod_stat.z_score >= msb_stat.z_score {
        mod_stat
    } else {
        msb_stat
    };
    DualTargetMiStat {
        mod_stat,
        msb_stat,
        best,
    }
}

/// Non-homomorphic Arm A2 selector 1: auxiliary/twist `ell^2`-torsion ray projection
/// `Q -> j_floor(Q) in Cl(ell^2 O)`.
pub fn select_floor_twist_torsion_ray(cell: &VolcanoCell, q: PtFp) -> usize {
    let PtFp::Aff(xq, yq) = q else {
        return 0;
    };
    let p = cell.p;
    let c_idx = ((xq ^ yq) % 3) as usize;
    if cell.volcano.ell == 2 {
        // On |D_0| in {23, 31}, #E_c(F_p) = 4 * r; shift x(Q) -> x' on E_c(F_p) and project by [r]
        // into E_c[4](F_p) to pick level-1/level-2 branch!
        let ec = cell.primary_crater.curves[c_idx];
        let mut probe_x = fp_add(xq, 1, p);
        let mut ord4_tag = 0u64;
        for step in 0..16u64 {
            let rhs = fp_add(
                fp_add(fp_mul(fp_sqr(probe_x, p), probe_x, p), fp_mul(ec.a, probe_x, p), p),
                ec.b,
                p,
            );
            if let Some(y) = fp_sqrt(rhs, p) {
                let t_pt = ec.mul(PtFp::Aff(probe_x, y), cell.r);
                if let PtFp::Aff(xt, yt) = t_pt {
                    ord4_tag = xt.wrapping_add(yt).wrapping_add(step);
                    break;
                }
            }
            probe_x = fp_add(probe_x, 1, p);
        }
        let l1_len = cell.volcano.level1_steps[c_idx].len();
        let b1 = (ord4_tag as usize) % l1_len;
        let l2_len = cell.volcano.level2_steps[c_idx][b1].len();
        let b2 = ((ord4_tag as usize) / l1_len.max(1)) % l2_len;
        let j_floor = cell.volcano.level2_steps[c_idx][b1][b2]
            .codomain
            .j_invariant();
        cell.volcano.floor_index(j_floor)
    } else {
        // |D_0| = 59 (ell = 3): quadratic twist E_c^tw(F_p) has order p + 1 + t divisible by 9!
        // Perturb x(Q) to a quadratic non-residue on E_c (landing on E_c^tw(F_p)), multiply by
        // twist_order / 9 to land in E_c^tw[9](F_p), and select one of the 6 floor curves under E_c!
        let ec = cell.primary_crater.curves[c_idx];
        let mut g_nr = 2u64;
        while legendre(g_nr, p) != -1 {
            g_nr += 1;
        }
        let nr2 = fp_sqr(g_nr, p);
        let nr3 = fp_mul(nr2, g_nr, p);
        let e_tw = CurveFp {
            p,
            a: fp_mul(ec.a, nr2, p),
            b: fp_mul(ec.b, nr3, p),
        };
        let tw_order = ((p as i64) + 1 + cell.trace_pi) as u64;
        assert_eq!(tw_order % 9, 0);
        let mut probe_x = fp_mul(fp_add(xq, 1, p), g_nr, p);
        let mut ray_tag = 0u64;
        for step in 0..16u64 {
            let rhs = fp_add(
                fp_add(fp_mul(fp_sqr(probe_x, p), probe_x, p), fp_mul(e_tw.a, probe_x, p), p),
                e_tw.b,
                p,
            );
            if let Some(y) = fp_sqrt(rhs, p) {
                let t9 = e_tw.mul(PtFp::Aff(probe_x, y), tw_order / 9);
                if let PtFp::Aff(xt, yt) = t9 {
                    ray_tag = xt.wrapping_mul(31).wrapping_add(yt).wrapping_add(step);
                    break;
                }
            }
            probe_x = fp_add(probe_x, 1, p);
        }
        let l1_len = cell.volcano.level1_steps[c_idx].len(); // 2
        let b1 = (ray_tag as usize) % l1_len;
        let l2_len = cell.volcano.level2_steps[c_idx][b1].len(); // 3
        let b2 = ((ray_tag as usize) / l1_len) % l2_len;
        let j_floor = cell.volcano.level2_steps[c_idx][b1][b2]
            .codomain
            .j_invariant();
        cell.volcano.floor_index(j_floor)
    }
}

/// Non-homomorphic Arm A2 selector 2: division-polynomial / Velu residue branch descent
/// walking `Q` down `E_c -> E^{(1)} -> E^{(2)}` and returning `floor_index(j_floor(Q))`.
pub fn select_floor_velu_branch(cell: &VolcanoCell, q: PtFp) -> usize {
    let PtFp::Aff(xq, _) = q else {
        return 0;
    };
    let p = cell.p;
    // Map Q horizontally to crater curve c_idx = x(Q) mod 3
    let c_idx = (xq % 3) as usize;
    let mut pt_c = q;
    for step in 0..c_idx {
        pt_c = cell.primary_crater.steps[step].eval(pt_c);
    }
    let l1_branches = &cell.volcano.level1_steps[c_idx];
    let b1 = if l1_branches.len() == 1 {
        0
    } else {
        // Select branch by Legendre character of half-denominator (x(pt_c) - x(K))
        let hd0 = l1_branches[0].half_denom(pt_c).unwrap_or(1);
        usize::from(legendre(hd0, p) != 1) % l1_branches.len()
    };
    let pt_l1 = l1_branches[b1].eval(pt_c);
    let l2_branches = &cell.volcano.level2_steps[c_idx][b1];
    let mut score = 0usize;
    for (idx, iso2) in l2_branches.iter().enumerate() {
        let hd = iso2.half_denom(pt_l1).unwrap_or(1);
        if legendre(hd, p) == 1 {
            score = score.wrapping_add(idx + 1);
        }
    }
    let b2 = match pt_l1 {
        PtFp::Aff(x1, y1) => (score + ((x1 ^ y1) as usize)) % l2_branches.len(),
        PtFp::Inf => score % l2_branches.len(),
    };
    let j_floor = l2_branches[b2].codomain.j_invariant();
    cell.volcano.floor_index(j_floor)
}

/// Embedding degree `k = ord_r(p)` (exact multiplicative order of `p mod r` via prime divisors of `r - 1`).
pub fn embedding_degree(p: u64, r: u64) -> u64 {
    let mut n = r - 1;
    let mut factors = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            factors.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += 1;
    }
    if n > 1 {
        factors.push(n);
    }
    let mut ord = r - 1;
    let base = p % r;
    for f in factors {
        while ord.is_multiple_of(f) && fp_pow(base, ord / f, r) == 1 {
            ord /= f;
        }
    }
    ord
}

/// Miller's algorithm over `F_p` for `f_{r, P}(Q)` (used for `k = 1` reduced Tate self-pairing verification).
fn miller_eval_fp(curve: &CurveFp, p_pt: PtFp, r: u64, q_pt: PtFp) -> Option<u64> {
    let PtFp::Aff(xq, yq) = q_pt else {
        return None;
    };
    let p = curve.p;
    let mut f = 1u64;
    let mut t = p_pt;
    let bits = 64 - r.leading_zeros();
    for bit_idx in (0..(bits - 1)).rev() {
        // Tangent line at T and vertical line at 2T
        let PtFp::Aff(xt, yt) = t else {
            return None;
        };
        if yt == 0 {
            return None;
        }
        let num = fp_add(fp_mul(3 % p, fp_sqr(xt, p), p), curve.a, p);
        let lam = fp_mul(num, fp_inv(fp_add(yt, yt, p), p), p);
        let t2 = curve.add(t, t);
        let line_val = fp_sub(fp_sub(yq, yt, p), fp_mul(lam, fp_sub(xq, xt, p), p), p);
        if line_val == 0 {
            return None;
        }
        f = fp_mul(fp_sqr(f, p), line_val, p);
        if let PtFp::Aff(xt2, _) = t2 {
            let vert = fp_sub(xq, xt2, p);
            if vert == 0 {
                return None;
            }
            f = fp_mul(f, fp_inv(vert, p), p);
        }
        t = t2;
        if (r >> bit_idx) & 1 == 1 {
            let PtFp::Aff(xt_cur, yt_cur) = t else {
                return None;
            };
            let PtFp::Aff(xp, yp) = p_pt else {
                return None;
            };
            let t_next = curve.add(t, p_pt);
            if xt_cur == xp {
                let vert = fp_sub(xq, xp, p);
                if vert == 0 {
                    return None;
                }
                f = fp_mul(f, vert, p);
            } else {
                let lam_add = fp_mul(fp_sub(yp, yt_cur, p), fp_inv(fp_sub(xp, xt_cur, p), p), p);
                let l_add = fp_sub(
                    fp_sub(yq, yt_cur, p),
                    fp_mul(lam_add, fp_sub(xq, xt_cur, p), p),
                    p,
                );
                if l_add == 0 {
                    return None;
                }
                f = fp_mul(f, l_add, p);
                if let PtFp::Aff(x_next, _) = t_next {
                    let vert = fp_sub(xq, x_next, p);
                    if vert == 0 {
                        return None;
                    }
                    f = fp_mul(f, fp_inv(vert, p), p);
                }
            }
            t = t_next;
        }
    }
    Some(f)
}

/// Reduced `r`-Tate pairing `e_r(P, Q) = (f_{r, P}(Q + S) / f_{r, P}(S))^{(p-1)/r}` over `F_p` (`r | (p-1)`).
pub fn reduced_tate_pairing_k1(curve: &CurveFp, p_pt: PtFp, q_pt: PtFp, aux_s: PtFp, r: u64) -> u64 {
    let p = curve.p;
    assert_eq!((p - 1) % r, 0);
    let qs = curve.add(q_pt, aux_s);
    let num = miller_eval_fp(curve, p_pt, r, qs).expect("non-zero Miller numerator");
    let den = miller_eval_fp(curve, p_pt, r, aux_s).expect("non-zero Miller denominator");
    let ratio = fp_mul(num, fp_inv(den, p), p);
    fp_pow(ratio, (p - 1) / r, p)
}

/// Deterministically construct an explicit `|D_0| = 59` (`h = 3`) auxiliary curve with embedding degree
/// `k = 1` (`r | (p - 1)`) and verify `e_r(Q, phi_a(Q)) == e_r(Q, Q)^{lambda_a} == e_r(G, G)^{lambda_a * d^2}`
/// across `n_trials` blind scalars `d`.
pub fn verify_k1_tate_self_pairing_control(n_trials: usize, seed: u64) -> (u64, u64, usize, usize) {
    // When r = |D_0| = 59 (prime!) and u = 9, 4p = t^2 + 59 * 81 with t = 2 +- 59 * m (odd)
    // gives p == 1 (mod 59), 59 || #E_0(F_p) (1D cyclic 59-Sylow subgroup!), and non-degenerate k=1 Tate self-pairing!
    let r = 59u64;
    let u = 9u64;
    let mut found_p = 0u64;
    let mut found_t = 0i64;
    for m in 1..400i64 {
        for sgn in [1i64, -1i64] {
            let t = 2 + sgn * m * (r as i64);
            if t.rem_euclid(2) == 0 {
                continue;
            }
            let sum = (t as i128) * (t as i128) + 59 * (u as i128) * (u as i128);
            if sum % 4 == 0 {
                let p = (sum / 4) as u64;
                if p > 500 && is_prime_u64(p) && (p - 1).is_multiple_of(r) {
                    let order = ((p as i64) + 1 - t) as u64;
                    if order.is_multiple_of(r) && !(order / r).is_multiple_of(r) {
                        found_p = p;
                        found_t = t;
                        break;
                    }
                }
            }
        }
        if found_p != 0 {
            break;
        }
    }
    assert!(found_p != 0, "must find k=1 CM control prime");
    let p = found_p;
    let order = ((p as i64) + 1 - found_t) as u64;
    let cof = order / r;
    let roots = poly_roots_fp(&hilbert_poly_fp(59, p));
    assert_eq!(roots.len(), 3);
    let crater_j = [roots[0], roots[1], roots[2]];
    let e0 = curve_from_j_and_order(crater_j[0], p, order);

    // Find generator G of order r with non-trivial self-pairing e_r(G, G) != 1
    let mut rng = SplitMix64::new(seed);
    let g_r = loop {
        let x = rng.range_inclusive(1, p - 1);
        let rhs = fp_add(
            fp_add(fp_mul(fp_sqr(x, p), x, p), fp_mul(e0.a, x, p), p),
            e0.b,
            p,
        );
        if let Some(y) = fp_sqrt(rhs, p) {
            let cand = e0.mul(PtFp::Aff(x, y), cof);
            if cand != PtFp::Inf && e0.mul(cand, r) == PtFp::Inf {
                break cand;
            }
        }
    };
    let aux_s = loop {
        let x = rng.range_inclusive(1, p - 1);
        let rhs = fp_add(
            fp_add(fp_mul(fp_sqr(x, p), x, p), fp_mul(e0.a, x, p), p),
            e0.b,
            p,
        );
        if let Some(y) = fp_sqrt(rhs, p) {
            let pt = PtFp::Aff(x, y);
            if pt != g_r && pt != e0.neg(g_r) && e0.mul(pt, r) != PtFp::Inf {
                break pt;
            }
        }
    };
    let crater = build_crater_cycle(e0, g_r, r, crater_j, 3, 7);
    let lam = crater.lambda_a;
    let e_gg = reduced_tate_pairing_k1(&e0, g_r, g_r, aux_s, r);
    assert_ne!(e_gg, 1, "k=1 reduced Tate self-pairing on E_0[r] must be non-degenerate");

    let mut passed = 0usize;
    for _ in 0..n_trials {
        let d = rng.range_inclusive(2, r - 2);
        let q = e0.mul(g_r, d);
        let phi_q = crater.eval_loop(q);
        // Safe auxiliary shift avoiding Q, -Q, phi_a(Q), -phi_a(Q)
        let s_shift = loop {
            let x = rng.range_inclusive(1, p - 1);
            let rhs = fp_add(
                fp_add(fp_mul(fp_sqr(x, p), x, p), fp_mul(e0.a, x, p), p),
                e0.b,
                p,
            );
            if let Some(y) = fp_sqrt(rhs, p) {
                let pt = PtFp::Aff(x, y);
                if e0.mul(pt, r) != PtFp::Inf
                    && pt != q
                    && pt != e0.neg(q)
                    && pt != phi_q
                    && pt != e0.neg(phi_q)
                {
                    break pt;
                }
            }
        };
        let lhs = reduced_tate_pairing_k1(&e0, q, phi_q, s_shift, r);
        let e_qq = reduced_tate_pairing_k1(&e0, q, q, s_shift, r);
        let rhs1 = fp_pow(e_qq, lam, p);
        let exp = (lam * ((d * d) % r)) % r;
        let rhs2 = fp_pow(e_gg, exp, p);
        if lhs == rhs1 && lhs == rhs2 {
            passed += 1;
        }
    }
    (p, r, passed, n_trials)
}

#[derive(Clone, Copy, Debug)]
pub struct DlpRunOutcome {
    pub recovered_d: u64,
    pub verified: bool,
    pub ops: OpCounter,
    pub steps: u64,
}

#[derive(Clone, Copy)]
struct DpSlot {
    used: bool,
    x: u64,
    y: u64,
    a: u64,
    b: u64,
}

#[inline]
fn dp_mask_for_r(r: u64) -> u64 {
    let target_dp = ((r as f64).sqrt() / 16.0).max(1.0) as u64;
    let shift = 63u32.saturating_sub(target_dp.leading_zeros());
    (1u64 << shift.min(6)) - 1
}

/// Matched `O(1)`-memory `W = 16` Montgomery-batched `32`-branch distinguished-point cycle-free Pollard rho.
pub fn cyclefree_pollard_rho(
    curve: &CurveFp,
    g: PtFp,
    r: u64,
    q: PtFp,
    seed: u64,
) -> DlpRunOutcome {
    const W: usize = 16;
    const BRANCHES: usize = 32;
    const TABLE_CAP: usize = 512; // open-addressed fixed O(1) bounded ring table

    let mut ops = OpCounter::default();
    let mut rng = SplitMix64::new(seed);

    // Build 32 pseudo-random step points via incremental additions (O(BRANCHES) additions instead
    // of 64 full scalar multiplications so setup does not swamp Theta(sqrt(r)) walk scaling!)
    let mut step_pts = [PtFp::Inf; BRANCHES];
    let mut step_a = [0u64; BRANCHES];
    let mut step_b = [0u64; BRANCHES];
    let mut cur_pt = curve.add_c(g, q, &mut ops);
    let mut cur_a = 1u64;
    let mut cur_b = 1u64;
    let g2 = curve.dbl_c(g, &mut ops);
    let q2 = curve.dbl_c(q, &mut ops);
    for i in 0..BRANCHES {
        let pick = rng.next_u64() & 3;
        let (inc_pt, da, db) = match pick {
            0 => (g, 1, 0),
            1 => (q, 0, 1),
            2 => (g2, 2 % r, 0),
            _ => (q2, 0, 2 % r),
        };
        let nxt = curve.add_c(cur_pt, inc_pt, &mut ops);
        if nxt != PtFp::Inf {
            cur_pt = nxt;
            cur_a = fp_add(cur_a, da, r);
            cur_b = fp_add(cur_b, db, r);
        } else {
            cur_pt = g;
            cur_a = 1;
            cur_b = 0;
        }
        step_pts[i] = cur_pt;
        step_a[i] = cur_a;
        step_b[i] = cur_b;
    }

    let mut walkers = [PtFp::Inf; W];
    let mut wa = [0u64; W];
    let mut wb = [0u64; W];
    let a_seed = rng.range_inclusive(1, 15.min(r - 1));
    walkers[0] = curve.add_c(curve.mul_c(g, a_seed, &mut ops), q, &mut ops);
    wa[0] = a_seed;
    wb[0] = 1;
    if walkers[0] == PtFp::Inf {
        walkers[0] = g;
        wa[0] = 1;
        wb[0] = 0;
    }
    for lane in 1..W {
        let br = (rng.next_u64() as usize) & (BRANCHES - 1);
        let nxt = curve.add_c(walkers[lane - 1], step_pts[br], &mut ops);
        if nxt != PtFp::Inf {
            walkers[lane] = nxt;
            wa[lane] = fp_add(wa[lane - 1], step_a[br], r);
            wb[lane] = fp_add(wb[lane - 1], step_b[br], r);
        } else {
            walkers[lane] = step_pts[br];
            wa[lane] = step_a[br];
            wb[lane] = step_b[br];
        }
    }

    let dp_mask = dp_mask_for_r(r);
    let mut table = [DpSlot {
        used: false,
        x: 0,
        y: 0,
        a: 0,
        b: 0,
    }; TABLE_CAP];
    let mut total_steps = 0u64;
    let max_rounds = (r as usize) * 4 + 4096;

    for round in 0..max_rounds {
        let mut adds = [PtFp::Inf; W];
        for lane in 0..W {
            let br = match walkers[lane] {
                PtFp::Aff(x, y) => {
                    ((x.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ y) as usize) & (BRANCHES - 1)
                }
                PtFp::Inf => (round + lane) & (BRANCHES - 1),
            };
            adds[lane] = step_pts[br];
            wa[lane] = fp_add(wa[lane], step_a[br], r);
            wb[lane] = fp_add(wb[lane], step_b[br], r);
        }
        curve.batch_add_assign_c(&mut walkers, &adds, &mut ops);
        total_steps += W as u64;

        for lane in 0..W {
            if let PtFp::Aff(x, y) = walkers[lane] {
                if (x & dp_mask) == 0 {
                    let h = ((x.wrapping_mul(1315423911) ^ y) as usize) & (TABLE_CAP - 1);
                    if table[h].used && table[h].x == x && table[h].y == y {
                        let db = fp_sub(table[h].b, wb[lane], r);
                        if db != 0 {
                            let da = fp_sub(wa[lane], table[h].a, r);
                            ops.fp_inv += 1;
                            ops.fp_mul += 1;
                            let d_cand = fp_mul(da, mod_inv_u64(db, r).unwrap(), r);
                            let check = curve.mul_c(g, d_cand, &mut ops);
                            return DlpRunOutcome {
                                recovered_d: d_cand,
                                verified: check == q,
                                ops,
                                steps: total_steps,
                            };
                        } else {
                            // Same scalar pair re-entered (cycle escape)
                            let a_new = rng.range_inclusive(1, r - 1);
                            let b_new = rng.range_inclusive(1, r - 1);
                            let ag = curve.mul_c(g, a_new, &mut ops);
                            let bq = curve.mul_c(q, b_new, &mut ops);
                            walkers[lane] = curve.add_c(ag, bq, &mut ops);
                            wa[lane] = a_new;
                            wb[lane] = b_new;
                        }
                    } else {
                        table[h] = DpSlot {
                            used: true,
                            x,
                            y,
                            a: wa[lane],
                            b: wb[lane],
                        };
                    }
                }
            } else {
                let a_new = rng.range_inclusive(1, r - 1);
                let b_new = rng.range_inclusive(1, r - 1);
                let ag = curve.mul_c(g, a_new, &mut ops);
                let bq = curve.mul_c(q, b_new, &mut ops);
                walkers[lane] = curve.add_c(ag, bq, &mut ops);
                wa[lane] = a_new;
                wb[lane] = b_new;
            }
        }
    }
    panic!("cyclefree_pollard_rho exceeded bounded round limit");
}

/// Cross-curve `Cl(O)` crater-bridged walk (`h = 3` crater curves `{E_0, E_1, E_2}`, `W = 16` lanes,
/// mixing Montgomery-batched intra-curve steps with horizontal Velu `ell`-isogeny transitions and
/// `lambda_a mod r` wrap multiplication, colliding distinguished points on `E_0`).
pub fn crater_bridged_rho(
    cell: &VolcanoCell,
    q0: PtFp,
    crater_step_mask: u64,
    seed: u64,
) -> DlpRunOutcome {
    const W: usize = 16;
    const BRANCHES_PER_CURVE: usize = 16;
    const TABLE_CAP: usize = 512;

    let mut ops = OpCounter::default();
    let mut rng = SplitMix64::new(seed);
    let r = cell.r;
    let crater = &cell.primary_crater;
    let lam = crater.lambda_a;

    // Transport (G_0, Q_0) across all 3 crater curves (charged!)
    let g0 = cell.g_r;
    let g1 = crater.steps[0].eval_c(g0, &mut ops);
    let g2 = crater.steps[1].eval_c(g1, &mut ops);
    let q1 = crater.steps[0].eval_c(q0, &mut ops);
    let q2 = crater.steps[1].eval_c(q1, &mut ops);
    let gs = [g0, g1, g2];
    let qs = [q0, q1, q2];

    let mut step_pts = [[PtFp::Inf; BRANCHES_PER_CURVE]; 3];
    let mut step_a = [[0u64; BRANCHES_PER_CURVE]; 3];
    let mut step_b = [[0u64; BRANCHES_PER_CURVE]; 3];
    for c in 0..3 {
        let mut cur_pt = crater.curves[c].add_c(gs[c], qs[c], &mut ops);
        let mut cur_a = 1u64;
        let mut cur_b = 1u64;
        let g2 = crater.curves[c].dbl_c(gs[c], &mut ops);
        let q2 = crater.curves[c].dbl_c(qs[c], &mut ops);
        for br in 0..BRANCHES_PER_CURVE {
            let pick = rng.next_u64() & 3;
            let (inc_pt, da, db) = match pick {
                0 => (gs[c], 1, 0),
                1 => (qs[c], 0, 1),
                2 => (g2, 2 % r, 0),
                _ => (q2, 0, 2 % r),
            };
            let nxt = crater.curves[c].add_c(cur_pt, inc_pt, &mut ops);
            if nxt != PtFp::Inf {
                cur_pt = nxt;
                cur_a = fp_add(cur_a, da, r);
                cur_b = fp_add(cur_b, db, r);
            } else {
                cur_pt = gs[c];
                cur_a = 1;
                cur_b = 0;
            }
            step_pts[c][br] = cur_pt;
            step_a[c][br] = cur_a;
            step_b[c][br] = cur_b;
        }
    }

    // All W lanes walk synchronously across crater level `cur_c` so intra-curve steps remain W=16 batched!
    let mut cur_c = 0usize;
    let mut walkers = [PtFp::Inf; W];
    let mut wa = [0u64; W];
    let mut wb = [0u64; W];
    let a_seed = rng.range_inclusive(1, 15.min(r - 1));
    walkers[0] = crater.curves[0].add_c(
        crater.curves[0].mul_c(gs[0], a_seed, &mut ops),
        qs[0],
        &mut ops,
    );
    wa[0] = a_seed;
    wb[0] = 1;
    if walkers[0] == PtFp::Inf {
        walkers[0] = gs[0];
        wa[0] = 1;
        wb[0] = 0;
    }
    for lane in 1..W {
        let br = (rng.next_u64() as usize) & (BRANCHES_PER_CURVE - 1);
        let nxt = crater.curves[0].add_c(walkers[lane - 1], step_pts[0][br], &mut ops);
        if nxt != PtFp::Inf {
            walkers[lane] = nxt;
            wa[lane] = fp_add(wa[lane - 1], step_a[0][br], r);
            wb[lane] = fp_add(wb[lane - 1], step_b[0][br], r);
        } else {
            walkers[lane] = step_pts[0][br];
            wa[lane] = step_a[0][br];
            wb[lane] = step_b[0][br];
        }
    }

    let dp_mask = dp_mask_for_r(r);
    let mut table = [DpSlot {
        used: false,
        x: 0,
        y: 0,
        a: 0,
        b: 0,
    }; TABLE_CAP];
    let mut total_steps = 0u64;
    let max_rounds = (r as usize) * 6 + 6144;

    for round in 0..max_rounds {
        // Periodic horizontal Velu crater transition E_{cur_c} -> E_{(cur_c + 1) mod 3}
        if (round as u64 & crater_step_mask) == crater_step_mask {
            let iso = &crater.steps[cur_c];
            for lane in 0..W {
                let mapped = iso.eval_c(walkers[lane], &mut ops);
                if cur_c == 2 {
                    walkers[lane] = crater.close_iso.eval_c(mapped, &mut ops);
                    ops.fp_mul += 2;
                    wa[lane] = fp_mul(wa[lane], lam, r);
                    wb[lane] = fp_mul(wb[lane], lam, r);
                } else {
                    walkers[lane] = mapped;
                }
            }
            cur_c = (cur_c + 1) % 3;
            total_steps += W as u64;
        } else {
            let mut adds = [PtFp::Inf; W];
            for lane in 0..W {
                let br = match walkers[lane] {
                    PtFp::Aff(x, y) => {
                        ((x.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ y) as usize)
                            & (BRANCHES_PER_CURVE - 1)
                    }
                    PtFp::Inf => (round + lane) & (BRANCHES_PER_CURVE - 1),
                };
                adds[lane] = step_pts[cur_c][br];
                wa[lane] = fp_add(wa[lane], step_a[cur_c][br], r);
                wb[lane] = fp_add(wb[lane], step_b[cur_c][br], r);
            }
            crater.curves[cur_c].batch_add_assign_c(&mut walkers, &adds, &mut ops);
            total_steps += W as u64;
        }

        // Distinguished points recorded when sitting on the base crater curve E_0
        if cur_c == 0 {
            for lane in 0..W {
                if let PtFp::Aff(x, y) = walkers[lane] {
                    if (x & dp_mask) == 0 {
                        let h = ((x.wrapping_mul(1315423911) ^ y) as usize) & (TABLE_CAP - 1);
                        if table[h].used && table[h].x == x && table[h].y == y {
                            let db = fp_sub(table[h].b, wb[lane], r);
                            if db != 0 {
                                let da = fp_sub(wa[lane], table[h].a, r);
                                ops.fp_inv += 1;
                                ops.fp_mul += 1;
                                let d_cand = fp_mul(da, mod_inv_u64(db, r).unwrap(), r);
                                let check = crater.curves[0].mul_c(g0, d_cand, &mut ops);
                                return DlpRunOutcome {
                                    recovered_d: d_cand,
                                    verified: check == q0,
                                    ops,
                                    steps: total_steps,
                                };
                            } else {
                                let a_new = rng.range_inclusive(1, r - 1);
                                let b_new = rng.range_inclusive(1, r - 1);
                                let ag = crater.curves[0].mul_c(gs[0], a_new, &mut ops);
                                let bq = crater.curves[0].mul_c(qs[0], b_new, &mut ops);
                                walkers[lane] = crater.curves[0].add_c(ag, bq, &mut ops);
                                wa[lane] = a_new;
                                wb[lane] = b_new;
                            }
                        } else {
                            table[h] = DpSlot {
                                used: true,
                                x,
                                y,
                                a: wa[lane],
                                b: wb[lane],
                            };
                        }
                    }
                } else {
                    let a_new = rng.range_inclusive(1, r - 1);
                    let b_new = rng.range_inclusive(1, r - 1);
                    let ag = crater.curves[0].mul_c(gs[0], a_new, &mut ops);
                    let bq = crater.curves[0].mul_c(qs[0], b_new, &mut ops);
                    walkers[lane] = crater.curves[0].add_c(ag, bq, &mut ops);
                    wa[lane] = a_new;
                    wb[lane] = b_new;
                }
            }
        }
    }
    panic!("crater_bridged_rho exceeded bounded round limit");
}
