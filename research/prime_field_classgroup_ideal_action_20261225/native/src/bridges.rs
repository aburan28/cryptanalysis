//! Panel 2: Three concrete Cl(O) <-> E(F_p) transfer bridges:
//! (B1) Frobenius-ideal scalar collapse (32 curves, 12..20b, v=1 and v>1)
//! (B2) Ell_O(F_p) smooth-ideal Velu isogeny walks, MI audit, relation yield & closed loop collapse
//! (B3) Smooth-norm principal-ideal search (single-sided & MITM) vs matched W=16 Pollard rho

use std::collections::{HashMap, HashSet};
use std::time::Instant;

use crate::ec::{
    fundamental_disc_and_conductor, is_prime_u64, isqrt_u128, kronecker_disc, mod_inv, mod_mul,
    primes_up_to, Curve, Point,
};
use crate::isogeny::{find_closed_classgroup_loop, labeled_velu_step, IsogenyChain};
use crate::rng::{ols_fit, OlsFit, SeedConfig, SplitMix64};

#[derive(Clone, Debug)]
pub struct CurveSpec {
    pub bits: u32,
    pub curve: Curve,
    pub order: u64,
    pub trace_t: i64,
    pub delta_pi: i64,
    pub delta_k: i64,
    pub conductor_v: u64,
    pub gen_p: Point,
    pub split_primes: Vec<u64>,
}

fn generate_ordinary_prime_curve(
    bits: u32,
    require_conductor_gt1: Option<bool>,
    allowed_split_primes: Option<&[u64]>,
    min_split_primes: usize,
    used_keys: &mut HashSet<(u64, u64, u64)>,
    rng: &mut SplitMix64,
) -> CurveSpec {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let span = hi - lo;

    for _ in 0..500_000 {
        let mut p = lo + rng.gen_range(span);
        p |= 1;
        if p < 67 || p > hi || !is_prime_u64(p) {
            continue;
        }
        for _ in 0..8 {
            let a = rng.gen_range(p - 1) + 1;
            let b = rng.gen_range(p - 1) + 1;
            let Some(curve) = Curve::new(p, a, b) else {
                continue;
            };
            let j = curve.j_invariant();
            if j == 0 || j == 1728 % p {
                continue;
            }
            if used_keys.contains(&(p, a, b)) {
                continue;
            }
            let n = curve.order_bsgs();
            if n < lo || n > hi || !is_prime_u64(n) {
                continue;
            }
            let t = (p as i64) + 1 - (n as i64);
            if t == 0 {
                continue; // skip supersingular
            }
            let delta_pi = t * t - 4 * (p as i64);
            if delta_pi >= 0 {
                continue;
            }
            let (delta_k, conductor_v) = fundamental_disc_and_conductor(delta_pi);
            if let Some(want_gt1) = require_conductor_gt1 {
                if want_gt1 && conductor_v <= 1 {
                    continue;
                }
                if !want_gt1 && conductor_v != 1 {
                    continue;
                }
            }
            let mut split_primes = Vec::new();
            if let Some(allowed) = allowed_split_primes {
                for &l in allowed {
                    if kronecker_disc(delta_pi, l) == 1 && (delta_pi % (l as i64)) != 0 {
                        split_primes.push(l);
                    }
                }
                if split_primes.len() < min_split_primes {
                    continue;
                }
            }
            let gen_p = curve.find_point_from(1);
            if gen_p == Point::Inf || curve.mul(gen_p, n) != Point::Inf {
                continue;
            }
            used_keys.insert((p, a, b));
            return CurveSpec {
                bits,
                curve,
                order: n,
                trace_t: t,
                delta_pi,
                delta_k,
                conductor_v,
                gen_p,
                split_primes,
            };
        }
    }
    panic!("failed to generate ordinary prime curve at {bits}b");
}

// =========================================================================
// Bridge (B1): Frobenius-Ideal Scalar Collapse
// =========================================================================

#[derive(Clone, Debug)]
pub struct B1CurveRecord {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub trace_t: i64,
    pub delta_pi: i64,
    pub delta_k: i64,
    pub conductor_v: u64,
    pub points_checked: usize,
    pub frob_fixed_ok: usize,
    pub char_poly_ok: usize,
    pub endo_evals_checked: usize,
    pub endo_scalar_collapse_ok: usize,
    pub nonmax_gen_collapse_ok: bool,
}

#[derive(Clone, Debug)]
pub struct B1Summary {
    pub total_curves: usize,
    pub maximal_v1_curves: usize,
    pub nonmax_v_gt1_curves: usize,
    pub total_points_checked: usize,
    pub total_frob_fixed_ok: usize,
    pub total_char_poly_ok: usize,
    pub total_endo_evals_checked: usize,
    pub total_endo_scalar_collapse_ok: usize,
    pub non_scalar_deviations: usize,
    pub nonmax_gen_collapse_all_ok: bool,
    pub records: Vec<B1CurveRecord>,
}

pub fn run_bridge_b1(cfg: &SeedConfig) -> B1Summary {
    let mut curve_rng = SplitMix64::new(cfg.stream("panel2_b1_curves"));
    let mut pt_rng = SplitMix64::new(cfg.stream("panel2_b1_points"));
    let mut endo_rng = SplitMix64::new(cfg.stream("panel2_b1_endos"));
    let mut used = HashSet::new();
    let mut records = Vec::new();

    for (idx, &bits) in cfg.panel2_b1_bits.iter().enumerate() {
        // Alternate explicit requirement: half v=1 maximal, half v>1 volcano orders
        let want_gt1 = Some(idx % 2 == 1);
        let spec = generate_ordinary_prime_curve(bits, want_gt1, None, 0, &mut used, &mut curve_rng);
        let c = spec.curve;
        let n = spec.order;

        let mut frob_ok = 0usize;
        let mut char_ok = 0usize;
        let mut endo_ok = 0usize;
        let mut endo_total = 0usize;

        for _ in 0..cfg.panel2_b1_points {
            let k = pt_rng.gen_range(n - 1) + 1;
            let pt = c.mul(spec.gen_p, k);
            let pi_pt = c.frobenius(pt);
            if pi_pt == pt {
                frob_ok += 1;
            }
            // pi^2(P) - [t] pi(P) + [p] P == O
            let pi2_pt = c.frobenius(pi_pt);
            let t_pi = if spec.trace_t >= 0 {
                c.mul(pi_pt, spec.trace_t as u64)
            } else {
                c.neg(c.mul(pi_pt, (-spec.trace_t) as u64))
            };
            let p_pt = c.mul(pt, c.p);
            let lhs = c.add(c.add(pi2_pt, c.neg(t_pi)), p_pt);
            let scalar_n = c.mul(pt, n);
            if lhs == Point::Inf && scalar_n == Point::Inf {
                char_ok += 1;
            }

            for _ in 0..cfg.panel2_b1_endo_pairs {
                let a = (endo_rng.gen_range(2 * n) as i64) - (n as i64);
                let b = (endo_rng.gen_range(2 * n) as i64) - (n as i64);
                let a_mod = a.rem_euclid(n as i64) as u64;
                let b_mod = b.rem_euclid(n as i64) as u64;
                let ab_mod = (a + b).rem_euclid(n as i64) as u64;
                let endo_pt = c.add(c.mul(pt, a_mod), c.mul(pi_pt, b_mod));
                let scalar_pt = c.mul(pt, ab_mod);
                endo_total += 1;
                if endo_pt == scalar_pt {
                    endo_ok += 1;
                }
            }
        }

        // For non-maximal curves (v > 1), verify omega = (pi - r) / d collapses to scalar [(1 - r) * d^{-1} mod N]
        let nonmax_ok = if spec.conductor_v > 1 {
            let d = spec.conductor_v;
            let r = (spec.trace_t.div_euclid(2)).rem_euclid(n as i64) as u64;
            if let Some(d_inv) = mod_inv(d % n, n) {
                let one_minus_r = (n + 1 - r) % n;
                let omega_scalar = mod_mul(one_minus_r, d_inv, n);
                let lhs = c.mul(c.mul(spec.gen_p, omega_scalar), d % n);
                let rhs = c.add(c.frobenius(spec.gen_p), c.neg(c.mul(spec.gen_p, r)));
                lhs == rhs
            } else {
                false
            }
        } else {
            true
        };

        records.push(B1CurveRecord {
            bits,
            p: c.p,
            order: n,
            trace_t: spec.trace_t,
            delta_pi: spec.delta_pi,
            delta_k: spec.delta_k,
            conductor_v: spec.conductor_v,
            points_checked: cfg.panel2_b1_points,
            frob_fixed_ok: frob_ok,
            char_poly_ok: char_ok,
            endo_evals_checked: endo_total,
            endo_scalar_collapse_ok: endo_ok,
            nonmax_gen_collapse_ok: nonmax_ok,
        });
    }

    let maximal_v1 = records.iter().filter(|r| r.conductor_v == 1).count();
    let nonmax_gt1 = records.iter().filter(|r| r.conductor_v > 1).count();
    let total_pts: usize = records.iter().map(|r| r.points_checked).sum();
    let total_frob: usize = records.iter().map(|r| r.frob_fixed_ok).sum();
    let total_char: usize = records.iter().map(|r| r.char_poly_ok).sum();
    let total_endo: usize = records.iter().map(|r| r.endo_evals_checked).sum();
    let total_endo_ok: usize = records.iter().map(|r| r.endo_scalar_collapse_ok).sum();

    B1Summary {
        total_curves: records.len(),
        maximal_v1_curves: maximal_v1,
        nonmax_v_gt1_curves: nonmax_gt1,
        total_points_checked: total_pts,
        total_frob_fixed_ok: total_frob,
        total_char_poly_ok: total_char,
        total_endo_evals_checked: total_endo,
        total_endo_scalar_collapse_ok: total_endo_ok,
        non_scalar_deviations: total_endo - total_endo_ok,
        nonmax_gen_collapse_all_ok: records.iter().all(|r| r.nonmax_gen_collapse_ok),
        records,
    }
}

// =========================================================================
// Bridge (B2): Ell_O(F_p) Smooth-Ideal Isogeny Walks & Loop Collapse
// =========================================================================

fn binned_mutual_information(xs: &[u64], ks: &[u64], p: u64, n: u64, bins: usize) -> f64 {
    let m = xs.len();
    assert_eq!(m, ks.len());
    let mut joint = vec![0usize; bins * bins];
    let mut marg_x = vec![0usize; bins];
    let mut marg_k = vec![0usize; bins];
    for (&x, &k) in xs.iter().zip(ks.iter()) {
        let bx = (((x as u128) * (bins as u128)) / (p as u128)).min((bins - 1) as u128) as usize;
        let bk = (((k as u128) * (bins as u128)) / (n as u128)).min((bins - 1) as u128) as usize;
        joint[bx * bins + bk] += 1;
        marg_x[bx] += 1;
        marg_k[bk] += 1;
    }
    let mf = m as f64;
    let mut mi = 0.0;
    for bx in 0..bins {
        for bk in 0..bins {
            let c = joint[bx * bins + bk];
            if c > 0 {
                let pxy = (c as f64) / mf;
                let px = (marg_x[bx] as f64) / mf;
                let pk = (marg_k[bk] as f64) / mf;
                mi += pxy * (pxy / (px * pk)).log2();
            }
        }
    }
    mi
}

fn count_3point_relations(curve: &Curve, fb: &[Point], target_q: Point) -> (usize, usize) {
    let mut fb_set = HashSet::with_capacity(fb.len() * 2);
    for &pt in fb {
        fb_set.insert(pt);
    }
    let mut homog = 0usize;
    let mut shifted = 0usize;
    let b = fb.len();
    for i in 0..b {
        for j in i..b {
            let s = curve.add(fb[i], fb[j]);
            if fb_set.contains(&s) {
                homog += 1;
            }
            let need = curve.add(target_q, curve.neg(s));
            if fb_set.contains(&need) {
                shifted += 1;
            }
        }
    }
    (homog, shifted)
}

fn bsgs_dlog_exact(curve: &Curve, gen_p: Point, target_q: Point, n: u64) -> Option<u64> {
    let m = (isqrt_u128(n as u128) as u64) + 1;
    let mut table = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = curve.add(cur, gen_p);
    }
    let giant = curve.neg(curve.mul(gen_p, m));
    let mut gamma = target_q;
    for i in 0..=m {
        if let Some(&j) = table.get(&gamma) {
            let k = i * m + j;
            if k < n && curve.mul(gen_p, k) == target_q {
                return Some(k);
            }
        }
        gamma = curve.add(gamma, giant);
    }
    None
}

#[derive(Clone, Debug)]
pub struct B2CurveRecord {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub delta_pi: i64,
    pub split_primes: Vec<u64>,
    pub walk_steps_checked: usize,
    pub equivariance_ok: usize,
    pub dual_norm_ok: usize,
    pub walks_total: usize,
    pub orbit_mi_bits: f64,
    pub orbit_mi_null_mean: f64,
    pub orbit_mi_z_abs: f64,
    pub base_homog_rels: usize,
    pub transported_homog_rels: usize,
    pub base_shifted_rels: usize,
    pub transported_shifted_rels: usize,
    pub fresh_iso_homog_rels: usize,
    pub loop_found: bool,
    pub loop_degree: u64,
    pub loop_bfs_nodes: usize,
    pub loop_eigenvalue_c: u64,
    pub loop_targets_checked: usize,
    pub loop_k_independent_ok: usize,
    pub loop_bits_leaked: f64,
}

#[derive(Clone, Debug)]
pub struct B2Summary {
    pub total_curves: usize,
    pub total_walk_steps_checked: usize,
    pub total_equivariance_ok: usize,
    pub total_walks_dual_checked: usize,
    pub total_walks_dual_ok: usize,
    pub mean_orbit_mi_bits: f64,
    pub mean_orbit_mi_null_bits: f64,
    pub max_orbit_mi_z_abs: f64,
    pub transported_homog_ratio: f64,
    pub transported_shifted_ratio: f64,
    pub fresh_vs_base_homog_ratio: f64,
    pub loops_found: usize,
    pub total_loop_targets_checked: usize,
    pub total_loop_k_independent_ok: usize,
    pub max_loop_bits_leaked: f64,
    pub records: Vec<B2CurveRecord>,
}

pub fn generate_b2_curves(cfg: &SeedConfig) -> Vec<CurveSpec> {
    let mut curve_rng = SplitMix64::new(cfg.stream("panel2_b2_curves"));
    let mut used = HashSet::new();
    let mut out = Vec::new();
    for &bits in &cfg.panel2_b2_bits {
        let spec = generate_ordinary_prime_curve(
            bits,
            None,
            Some(&cfg.panel2_b2_primes),
            2,
            &mut used,
            &mut curve_rng,
        );
        out.push(spec);
    }
    out
}

pub fn run_bridge_b2(cfg: &SeedConfig, curves: &[CurveSpec]) -> B2Summary {
    let mut walk_rng = SplitMix64::new(cfg.stream("panel2_b2_walks"));
    let mut tgt_rng = SplitMix64::new(cfg.stream("panel2_b2_targets"));
    let mut mi_rng = SplitMix64::new(cfg.stream("panel2_b2_mi_scalars"));
    let mut null_rng = SplitMix64::new(cfg.stream("panel2_b2_mi_perm_null"));
    let mut fb_rng = SplitMix64::new(cfg.stream("panel2_b2_fb"));

    let mut records = Vec::new();

    for spec in curves {
        let c0 = spec.curve;
        let n = spec.order;
        let p0 = spec.gen_p;
        let mut targets = Vec::with_capacity(cfg.panel2_b2_targets);
        for _ in 0..cfg.panel2_b2_targets {
            let k = tgt_rng.gen_range(n - 2) + 2;
            targets.push((k, c0.mul(p0, k)));
        }

        // Build canonical factor base of size fb_size on E
        let mut base_fb = Vec::with_capacity(cfg.panel2_b2_fb_size);
        let mut x_cursor = 0u64;
        while base_fb.len() < cfg.panel2_b2_fb_size && x_cursor < c0.p {
            let pt = c0.find_point_from(x_cursor);
            if let Point::Affine(px, _) = pt {
                if !base_fb.contains(&pt) {
                    base_fb.push(pt);
                }
                x_cursor = px + 1;
            } else {
                break;
            }
        }
        let (base_homog, base_shifted) = count_3point_relations(&c0, &base_fb, targets[0].1);

        let mut walk_steps_checked = 0usize;
        let mut equivariance_ok = 0usize;
        let mut dual_norm_ok = 0usize;
        let mut first_chain_end_curve = c0;
        let mut first_transported_fb = base_fb.clone();
        let mut first_transported_q = targets[0].1;
        let mut orbit_chains = Vec::new();

        for w_idx in 0..cfg.panel2_b2_walks {
            let mut cur_curve = c0;
            let mut steps = Vec::new();
            let mut labels = Vec::new();
            let mut deg_prod = 1u64;
            let mut cur_p = p0;
            let mut cur_qs: Vec<Point> = targets.iter().map(|&(_, q)| q).collect();

            for _s in 0..cfg.panel2_b2_walk_steps {
                // Pick a split prime avoiding immediate backtrack
                let mut chosen = None;
                for _try in 0..16 {
                    let l = spec.split_primes
                        [walk_rng.gen_range(spec.split_primes.len() as u64) as usize];
                    let dir = walk_rng.gen_range(2) as u8;
                    if let Some(&(pl, pdir)) = labels.last() {
                        if pl == l && pdir == 1 - dir {
                            continue;
                        }
                    }
                    if let Some(iso) = labeled_velu_step(cur_curve, spec.trace_t, l, dir) {
                        let cj = iso.codomain.j_invariant();
                        if cj != 0 && cj != 1728 % c0.p {
                            chosen = Some((l, dir, iso));
                            break;
                        }
                    }
                }
                let Some((l, dir, iso)) = chosen else {
                    break;
                };
                let next_p = iso.eval(cur_p);
                let next_curve = iso.codomain;
                assert!(next_curve.is_on_curve(next_p));
                for (t_idx, &(k, _)) in targets.iter().enumerate() {
                    let next_q = iso.eval(cur_qs[t_idx]);
                    assert!(next_curve.is_on_curve(next_q));
                    walk_steps_checked += 1;
                    let eq_ok = next_q == next_curve.mul(next_p, k);
                    let hom_ok = iso.eval(cur_curve.add(cur_p, cur_qs[t_idx]))
                        == next_curve.add(next_p, next_q);
                    if eq_ok && hom_ok {
                        equivariance_ok += 1;
                    }
                    cur_qs[t_idx] = next_q;
                }
                cur_p = next_p;
                cur_curve = next_curve;
                deg_prod = deg_prod.saturating_mul(l);
                steps.push(iso);
                labels.push((l, dir));
            }

            let chain = IsogenyChain {
                steps,
                step_labels: labels,
                degree_prod: deg_prod,
            };

            // Verify exact dual isogeny composition hat{phi}(phi(P)) == [N(a)] P & [N(a)] Q
            let p_end = chain.eval(p0);
            let q0_end = chain.eval(targets[0].1);
            let dual_p = chain.eval_dual_to_start(p_end, spec.trace_t, p0);
            let dual_q = chain.eval_dual_to_start(q0_end, spec.trace_t, p0);
            if dual_p == Some(c0.mul(p0, deg_prod % n))
                && dual_q == Some(c0.mul(targets[0].1, deg_prod % n))
            {
                dual_norm_ok += 1;
            }

            if w_idx == 0 {
                first_chain_end_curve = chain.codomain();
                first_transported_fb = base_fb.iter().map(|&pt| chain.eval(pt)).collect();
                first_transported_q = q0_end;
            }
            orbit_chains.push(chain);
        }

        // Transported factor-base relation count vs fresh factor-base on isogenous curve
        let (trans_homog, trans_shifted) = count_3point_relations(
            &first_chain_end_curve,
            &first_transported_fb,
            first_transported_q,
        );
        let mut fresh_fb = Vec::with_capacity(cfg.panel2_b2_fb_size);
        let start_x = fb_rng.gen_range(c0.p);
        let mut xc = 0u64;
        while fresh_fb.len() < cfg.panel2_b2_fb_size && xc < c0.p {
            let pt = first_chain_end_curve.find_point_from((start_x + xc) % c0.p);
            if !fresh_fb.contains(&pt) && pt != Point::Inf {
                fresh_fb.push(pt);
            }
            xc += 1;
        }
        let (fresh_homog, _) =
            count_3point_relations(&first_chain_end_curve, &fresh_fb, first_transported_q);

        // Coordinate-transfer MI audit: compute MI per distinct orbit walk (avoiding
        // duplicate-k inflation when two random walks land on the same Ell_O(F_p) vertex),
        // averaging observed MI and matched within-walk permutation-null replicates.
        let mut scalars_k = Vec::with_capacity(cfg.panel2_b2_mi_scalars);
        let mut qs_base = Vec::with_capacity(cfg.panel2_b2_mi_scalars);
        for _ in 0..cfg.panel2_b2_mi_scalars {
            let k = mi_rng.gen_range(n - 1) + 1;
            scalars_k.push(k);
            qs_base.push(c0.mul(p0, k));
        }
        let mut walk_xs: Vec<Vec<u64>> = Vec::with_capacity(orbit_chains.len());
        let mut mi_obs_sum = 0.0;
        for ch in &orbit_chains {
            let xs: Vec<u64> = qs_base
                .iter()
                .map(|&q| match ch.eval(q) {
                    Point::Affine(xq, _) => xq,
                    Point::Inf => 0,
                })
                .collect();
            mi_obs_sum +=
                binned_mutual_information(&xs, &scalars_k, c0.p, n, cfg.panel2_b2_mi_bins);
            walk_xs.push(xs);
        }
        let mi_obs = mi_obs_sum / (orbit_chains.len() as f64);

        let mut null_mis = Vec::with_capacity(cfg.panel2_b2_mi_null_reps);
        for _ in 0..cfg.panel2_b2_mi_null_reps {
            let mut rep_sum = 0.0;
            for xs in &walk_xs {
                let mut ks_perm = scalars_k.clone();
                null_rng.shuffle(&mut ks_perm);
                rep_sum +=
                    binned_mutual_information(xs, &ks_perm, c0.p, n, cfg.panel2_b2_mi_bins);
            }
            null_mis.push(rep_sum / (walk_xs.len() as f64));
        }
        let null_mean = null_mis.iter().sum::<f64>() / (null_mis.len() as f64);
        let null_var = null_mis
            .iter()
            .map(|&v| (v - null_mean) * (v - null_mean))
            .sum::<f64>()
            / ((null_mis.len() - 1).max(1) as f64);
        let null_sd = null_var.sqrt().max(1e-9);
        let z_abs = (mi_obs - null_mean).abs() / null_sd;

        // Closed Cl(O)-relation loop collapse audit
        let mut loop_found = false;
        let mut loop_degree = 0u64;
        let mut loop_bfs_nodes = 0usize;
        let mut loop_c = 0u64;
        let mut loop_k_ok = 0usize;
        let mut loop_bits_leaked = 0.0f64;

        if let Some(cl_loop) = find_closed_classgroup_loop(
            c0,
            spec.trace_t,
            &spec.split_primes,
            cfg.panel2_b2_loop_bfs_max,
        ) {
            let img_p = cl_loop.eval(p0);
            assert!(c0.is_on_curve(img_p));
            let c_eig = bsgs_dlog_exact(&c0, p0, img_p, n).expect("loop image in <P>");
            loop_found = true;
            loop_degree = cl_loop.loop_degree;
            loop_bfs_nodes = cl_loop.bfs_nodes_visited;
            loop_c = c_eig;

            let mut observed_c_vals = HashSet::new();
            for &(_, q_r) in &targets {
                let img_q = cl_loop.eval(q_r);
                assert!(c0.is_on_curve(img_q));
                let expected = c0.mul(q_r, c_eig);
                if img_q == expected {
                    loop_k_ok += 1;
                    observed_c_vals.insert(c_eig);
                } else if let Some(alt_c) = bsgs_dlog_exact(&c0, q_r, img_q, n) {
                    observed_c_vals.insert(alt_c);
                }
            }
            // Shannon entropy of observed c_loop across k targets is 0.0 bits when constant!
            loop_bits_leaked = (observed_c_vals.len() as f64).log2();
        }

        records.push(B2CurveRecord {
            bits: spec.bits,
            p: c0.p,
            order: n,
            delta_pi: spec.delta_pi,
            split_primes: spec.split_primes.clone(),
            walk_steps_checked,
            equivariance_ok,
            dual_norm_ok,
            walks_total: cfg.panel2_b2_walks,
            orbit_mi_bits: mi_obs,
            orbit_mi_null_mean: null_mean,
            orbit_mi_z_abs: z_abs,
            base_homog_rels: base_homog,
            transported_homog_rels: trans_homog,
            base_shifted_rels: base_shifted,
            transported_shifted_rels: trans_shifted,
            fresh_iso_homog_rels: fresh_homog,
            loop_found,
            loop_degree,
            loop_bfs_nodes,
            loop_eigenvalue_c: loop_c,
            loop_targets_checked: targets.len(),
            loop_k_independent_ok: loop_k_ok,
            loop_bits_leaked,
        });
    }

    let n_rec = records.len() as f64;
    let base_h_sum: usize = records.iter().map(|r| r.base_homog_rels).sum();
    let trans_h_sum: usize = records.iter().map(|r| r.transported_homog_rels).sum();
    let base_s_sum: usize = records.iter().map(|r| r.base_shifted_rels).sum();
    let trans_s_sum: usize = records.iter().map(|r| r.transported_shifted_rels).sum();
    let fresh_h_sum: usize = records.iter().map(|r| r.fresh_iso_homog_rels).sum();

    B2Summary {
        total_curves: records.len(),
        total_walk_steps_checked: records.iter().map(|r| r.walk_steps_checked).sum(),
        total_equivariance_ok: records.iter().map(|r| r.equivariance_ok).sum(),
        total_walks_dual_checked: records.iter().map(|r| r.walks_total).sum(),
        total_walks_dual_ok: records.iter().map(|r| r.dual_norm_ok).sum(),
        mean_orbit_mi_bits: records.iter().map(|r| r.orbit_mi_bits).sum::<f64>() / n_rec,
        mean_orbit_mi_null_bits: records.iter().map(|r| r.orbit_mi_null_mean).sum::<f64>() / n_rec,
        max_orbit_mi_z_abs: records
            .iter()
            .map(|r| r.orbit_mi_z_abs)
            .fold(0.0f64, f64::max),
        transported_homog_ratio: (trans_h_sum as f64) / (base_h_sum.max(1) as f64),
        transported_shifted_ratio: if base_s_sum == 0 && trans_s_sum == 0 {
            1.0
        } else {
            (trans_s_sum as f64) / (base_s_sum.max(1) as f64)
        },
        fresh_vs_base_homog_ratio: (fresh_h_sum as f64) / (base_h_sum.max(1) as f64),
        loops_found: records.iter().filter(|r| r.loop_found).count(),
        total_loop_targets_checked: records.iter().map(|r| r.loop_targets_checked).sum(),
        total_loop_k_independent_ok: records.iter().map(|r| r.loop_k_independent_ok).sum(),
        max_loop_bits_leaked: records
            .iter()
            .map(|r| r.loop_bits_leaked)
            .fold(0.0f64, f64::max),
        records,
    }
}

// =========================================================================
// Bridge (B3): Smooth-Norm Principal-Ideal Search vs Matched W=16 Pollard rho
// =========================================================================

fn pollard_rho_ec_w16(
    curve: &Curve,
    gen_p: Point,
    target_q: Point,
    n: u64,
    walk_width: usize,
    rng: &mut SplitMix64,
) -> (u64, u64) {
    let mut group_ops = 0u64;
    for _restart in 0..32 {
        let mut step_pts = Vec::with_capacity(walk_width);
        let mut step_a = Vec::with_capacity(walk_width);
        let mut step_b = Vec::with_capacity(walk_width);
        for _ in 0..walk_width {
            let a = rng.gen_range(n - 1) + 1;
            let b = rng.gen_range(n - 1) + 1;
            let pa = curve.mul(gen_p, a);
            let qb = curve.mul(target_q, b);
            step_pts.push(curve.add(pa, qb));
            step_a.push(a);
            step_b.push(b);
        }

        let step = |cur: (Point, u64, u64), ops: &mut u64| -> (Point, u64, u64) {
            let key = match cur.0 {
                Point::Inf => 0u64,
                Point::Affine(x, y) => x
                    .wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    .xor_mix(y),
            };
            let idx = ((key >> 28) as usize) % walk_width;
            let next_pt = curve.add_counted(cur.0, step_pts[idx], ops);
            let na = (cur.1 + step_a[idx]) % n;
            let nb = (cur.2 + step_b[idx]) % n;
            (next_pt, na, nb)
        };

        let a0 = rng.gen_range(n - 1) + 1;
        let b0 = rng.gen_range(n - 1) + 1;
        let start = (
            curve.add(curve.mul(gen_p, a0), curve.mul(target_q, b0)),
            a0,
            b0,
        );

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = start;
        let mut hare = step(start, &mut group_ops);
        let mut hit = false;
        while group_ops < 20_000_000 {
            if tort.0 == hare.0 {
                hit = true;
                break;
            }
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare, &mut group_ops);
            lam += 1;
        }
        if hit {
            let da = if tort.1 >= hare.1 {
                tort.1 - hare.1
            } else {
                n - (hare.1 - tort.1)
            };
            let db = if hare.2 >= tort.2 {
                hare.2 - tort.2
            } else {
                n - (tort.2 - hare.2)
            };
            if db != 0 {
                if let Some(inv_db) = mod_inv(db, n) {
                    let k = mod_mul(da, inv_db, n);
                    if curve.mul(gen_p, k) == target_q {
                        return (k, group_ops);
                    }
                }
            }
        }
    }
    panic!("EC Pollard rho W=16 failed");
}

trait XorMix {
    fn xor_mix(self, other: u64) -> u64;
}

impl XorMix for u64 {
    fn xor_mix(self, other: u64) -> u64 {
        (self ^ other.wrapping_mul(0x517C_C1B7_2722_0A95)).wrapping_mul(0x94D0_49BB_1331_11EB)
    }
}

/// Enumerate all integers `1 <= s < n` ordered by largest prime factor `P^+(s)` (ascending
/// smoothness tier), using a min-heap/tier expansion. Returns `(s, smooth_tier_prime)`.
/// Each candidate is generated by multiplying an existing smooth value by a prime `l`,
/// so testing `[s]P == Q` costs only incremental EC additions / small-prime multiplications!
fn build_smooth_order(n: u64) -> Vec<(u64, u64)> {
    let nu = n as usize;
    let mut lpf = vec![1u64; nu];
    for i in 2..nu {
        if lpf[i] == 1 {
            let mut j = i;
            while j < nu {
                lpf[j] = i as u64;
                j += i;
            }
        }
    }
    let mut items: Vec<(u64, u64)> = (1..n).map(|s| (lpf[s as usize], s)).collect();
    items.sort_unstable();
    items
}

/// Single-sided blind smooth-norm search ordered by `B`-smoothness tier `P^+(s)`.
/// Uses incremental point cache `[s]P = [s/l]P * l` (costing ~log2(l) group ops per new smooth integer,
/// or 1 ideal-probe step in the generous 1-op-per-probe model).
fn smooth_single_sided_solve(
    curve: &Curve,
    gen_p: Point,
    target_q: Point,
    smooth_order: &[(u64, u64)],
    n: u64,
) -> (u64, u64, u64) {
    // Store computed points in a compact table keyed by s to compute [l * s']P = [l]([s']P)
    // For efficiency on 12..18b, store affine points in a Vec indexed by s.
    let mut pts = vec![Point::Inf; n as usize];
    pts[1] = gen_p;
    let mut group_ops = 0u64;
    let mut probes = 0u64;

    for &(p_max, s) in smooth_order {
        probes += 1;
        let pt = if s == 1 {
            gen_p
        } else {
            let parent = (s / p_max) as usize;
            let base = pts[parent];
            if p_max == 2 {
                curve.add_counted(base, base, &mut group_ops)
            } else {
                curve.mul_counted(base, p_max, &mut group_ops)
            }
        };
        pts[s as usize] = pt;
        if pt == target_q {
            return (s, probes, group_ops);
        }
    }
    panic!("smooth single-sided search missed target");
}

/// Multiplicative smooth-norm principal-ideal MITM:
/// Precomputes baby-step table `T = { ([s1]P, s1) : s1 in S1 }` for the first `M = ceil(sqrt(N))`
/// B-smooth scalars `s1`, then steps giant-step smooth scalars `s2` testing `[s2^{-1} mod N] Q in T`.
/// Returns `(k, raw_steps, group_ops)`.
fn smooth_mitm_solve(
    curve: &Curve,
    gen_p: Point,
    target_q: Point,
    smooth_order: &[(u64, u64)],
    n: u64,
) -> (u64, u64, u64) {
    let m = (isqrt_u128(n as u128) as usize) + 1;
    let mut group_ops = 0u64;
    let mut raw_steps = 0u64;

    // Baby-step set S1: first M smoothest scalars
    let mut pts_cache = vec![Point::Inf; n as usize];
    pts_cache[1] = gen_p;
    let mut baby_table: HashMap<Point, u64> = HashMap::with_capacity(m * 2);

    for &(p_max, s1) in smooth_order.iter().take(m) {
        raw_steps += 1;
        let pt = if s1 == 1 {
            gen_p
        } else {
            let base = pts_cache[(s1 / p_max) as usize];
            if p_max == 2 {
                curve.add_counted(base, base, &mut group_ops)
            } else {
                curve.mul_counted(base, p_max, &mut group_ops)
            }
        };
        pts_cache[s1 as usize] = pt;
        baby_table.insert(pt, s1);
        if pt == target_q {
            return (s1, raw_steps, group_ops);
        }
    }

    // Giant-step set S2: iterate smooth scalars s2; compute [s2^{-1} mod N] Q
    // Using exact multiplicative tree: Q_s2 = [p_max^{-1} mod N] Q_{s2 / p_max}
    let mut q_cache: HashMap<u64, Point> = HashMap::with_capacity(m * 2);
    q_cache.insert(1, target_q);
    let mut inv_prime_cache: HashMap<u64, u64> = HashMap::new();

    for &(p_max, s2) in smooth_order.iter().skip(1) {
        raw_steps += 1;
        let parent_q = *q_cache.get(&(s2 / p_max)).expect("smooth parent present");
        let inv_p = *inv_prime_cache
            .entry(p_max)
            .or_insert_with(|| mod_inv(p_max % n, n).expect("prime < n"));
        let cur_q = curve.mul_counted(parent_q, inv_p, &mut group_ops);
        if let Some(&s1) = baby_table.get(&cur_q) {
            let k = mod_mul(s1, s2, n);
            if curve.mul(gen_p, k) == target_q {
                return (k, raw_steps, group_ops);
            }
        }
        q_cache.insert(s2, cur_q);
    }
    panic!("smooth MITM missed target");
}

#[derive(Clone, Debug)]
pub struct B3CurveRecord {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub planted_smooth_k: u64,
    pub planted_smooth_probes: u64,
    pub planted_smooth_verified: bool,
    pub targets_verified: usize,
    pub rho_mean_ops: f64,
    pub rho_s_factor: f64,
    pub rho_wall_us: u64,
    pub single_mean_probes: f64,
    pub single_mean_ops: f64,
    pub single_wall_us: u64,
    pub mitm_mean_steps: f64,
    pub mitm_steps_over_sqrt_n: f64,
    pub mitm_mean_ops: f64,
    pub mitm_wall_us: u64,
    pub mitm_ops_vs_rho_ratio: f64,
    pub single_ops_vs_rho_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct B3Summary {
    pub total_curves: usize,
    pub total_arbitrary_targets: usize,
    pub total_rho_verified: usize,
    pub total_single_verified: usize,
    pub total_mitm_verified: usize,
    pub total_planted_smooth: usize,
    pub total_planted_smooth_verified: usize,
    pub planted_mean_probe_fraction_of_n: f64,
    pub rho_ops_ols: OlsFit,
    pub single_probes_ols: OlsFit,
    pub single_ops_ols: OlsFit,
    pub mitm_steps_ols: OlsFit,
    pub mitm_ops_ols: OlsFit,
    pub mean_rho_s_factor: f64,
    pub mean_mitm_steps_over_sqrt_n: f64,
    pub mean_mitm_ops_vs_rho_ratio: f64,
    pub mean_single_ops_vs_rho_ratio: f64,
    pub rho_beats_mitm_all_curves: bool,
    pub rho_beats_single_all_curves: bool,
    pub records: Vec<B3CurveRecord>,
}

pub fn run_bridge_b3(cfg: &SeedConfig, curves: &[CurveSpec]) -> B3Summary {
    let mut tgt_rng = SplitMix64::new(cfg.stream("panel2_b3_targets"));
    let mut planted_rng = SplitMix64::new(cfg.stream("panel2_b3_planted_smooth"));
    let mut rho_rng = SplitMix64::new(cfg.stream("panel2_b3_rho_walks"));

    let mut records = Vec::new();
    let mut total_rho_v = 0usize;
    let mut total_single_v = 0usize;
    let mut total_mitm_v = 0usize;
    let mut total_planted_v = 0usize;

    for spec in curves {
        let c = spec.curve;
        let n = spec.order;
        let p0 = spec.gen_p;
        let smooth_order = build_smooth_order(n);

        // 1. Planted B-smooth k positive sanity check (B <= 11 smooth)
        let small_smooth: Vec<u64> = smooth_order
            .iter()
            .filter(|&&(lpf, s)| lpf <= 11 && s > 1)
            .map(|&(_, s)| s)
            .collect();
        let pk = small_smooth[planted_rng.gen_range(small_smooth.len() as u64) as usize];
        let pq = c.mul(p0, pk);
        let (pk_rec, pk_probes, _) = smooth_single_sided_solve(&c, p0, pq, &smooth_order, n);
        let planted_ok = pk_rec == pk && c.mul(p0, pk_rec) == pq;
        if planted_ok {
            total_planted_v += 1;
        }

        // 2. Arbitrary scalar-blind targets
        let mut targets = Vec::with_capacity(cfg.panel2_b3_targets);
        for _ in 0..cfg.panel2_b3_targets {
            let k = tgt_rng.gen_range(n - 2) + 2;
            targets.push((k, c.mul(p0, k)));
        }

        let mut rho_ops_sum = 0u64;
        let t_rho = Instant::now();
        for &(k_true, q) in &targets {
            let (k_rec, ops) =
                pollard_rho_ec_w16(&c, p0, q, n, cfg.panel2_b3_rho_width, &mut rho_rng);
            assert_eq!(k_rec, k_true);
            assert_eq!(c.mul(p0, k_rec), q);
            rho_ops_sum += ops;
            total_rho_v += 1;
        }
        let rho_wall_us = t_rho.elapsed().as_micros() as u64;

        let mut single_probes_sum = 0u64;
        let mut single_ops_sum = 0u64;
        let t_single = Instant::now();
        for &(k_true, q) in &targets {
            let (k_rec, probes, ops) = smooth_single_sided_solve(&c, p0, q, &smooth_order, n);
            assert_eq!(k_rec, k_true);
            assert_eq!(c.mul(p0, k_rec), q);
            single_probes_sum += probes;
            single_ops_sum += ops;
            total_single_v += 1;
        }
        let single_wall_us = t_single.elapsed().as_micros() as u64;

        let mut mitm_steps_sum = 0u64;
        let mut mitm_ops_sum = 0u64;
        let t_mitm = Instant::now();
        for &(k_true, q) in &targets {
            let (k_rec, steps, ops) = smooth_mitm_solve(&c, p0, q, &smooth_order, n);
            assert_eq!(k_rec, k_true);
            assert_eq!(c.mul(p0, k_rec), q);
            mitm_steps_sum += steps;
            mitm_ops_sum += ops;
            total_mitm_v += 1;
        }
        let mitm_wall_us = t_mitm.elapsed().as_micros() as u64;

        let nt = targets.len() as f64;
        let sqrt_n = (n as f64).sqrt();
        let rho_mean = (rho_ops_sum as f64) / nt;
        let single_p_mean = (single_probes_sum as f64) / nt;
        let single_o_mean = (single_ops_sum as f64) / nt;
        let mitm_s_mean = (mitm_steps_sum as f64) / nt;
        let mitm_o_mean = (mitm_ops_sum as f64) / nt;

        records.push(B3CurveRecord {
            bits: spec.bits,
            p: c.p,
            order: n,
            planted_smooth_k: pk,
            planted_smooth_probes: pk_probes,
            planted_smooth_verified: planted_ok,
            targets_verified: targets.len(),
            rho_mean_ops: rho_mean,
            rho_s_factor: rho_mean / sqrt_n,
            rho_wall_us,
            single_mean_probes: single_p_mean,
            single_mean_ops: single_o_mean,
            single_wall_us,
            mitm_mean_steps: mitm_s_mean,
            mitm_steps_over_sqrt_n: mitm_s_mean / sqrt_n,
            mitm_mean_ops: mitm_o_mean,
            mitm_wall_us,
            mitm_ops_vs_rho_ratio: mitm_o_mean / rho_mean.max(1.0),
            single_ops_vs_rho_ratio: single_o_mean / rho_mean.max(1.0),
        });
    }

    let xs: Vec<f64> = records.iter().map(|r| (r.order as f64).log2()).collect();
    let ys_rho: Vec<f64> = records.iter().map(|r| r.rho_mean_ops.log2()).collect();
    let ys_sp: Vec<f64> = records.iter().map(|r| r.single_mean_probes.log2()).collect();
    let ys_so: Vec<f64> = records.iter().map(|r| r.single_mean_ops.log2()).collect();
    let ys_ms: Vec<f64> = records.iter().map(|r| r.mitm_mean_steps.log2()).collect();
    let ys_mo: Vec<f64> = records.iter().map(|r| r.mitm_mean_ops.log2()).collect();

    let nc = records.len() as f64;
    let planted_frac = records
        .iter()
        .map(|r| (r.planted_smooth_probes as f64) / (r.order as f64))
        .sum::<f64>()
        / nc;

    let _ = primes_up_to(2); // silence unused if needed

    B3Summary {
        total_curves: records.len(),
        total_arbitrary_targets: records.len() * cfg.panel2_b3_targets,
        total_rho_verified: total_rho_v,
        total_single_verified: total_single_v,
        total_mitm_verified: total_mitm_v,
        total_planted_smooth: records.len() * cfg.panel2_b3_planted_smooth,
        total_planted_smooth_verified: total_planted_v,
        planted_mean_probe_fraction_of_n: planted_frac,
        rho_ops_ols: ols_fit(&xs, &ys_rho),
        single_probes_ols: ols_fit(&xs, &ys_sp),
        single_ops_ols: ols_fit(&xs, &ys_so),
        mitm_steps_ols: ols_fit(&xs, &ys_ms),
        mitm_ops_ols: ols_fit(&xs, &ys_mo),
        mean_rho_s_factor: records.iter().map(|r| r.rho_s_factor).sum::<f64>() / nc,
        mean_mitm_steps_over_sqrt_n: records
            .iter()
            .map(|r| r.mitm_steps_over_sqrt_n)
            .sum::<f64>()
            / nc,
        mean_mitm_ops_vs_rho_ratio: records
            .iter()
            .map(|r| r.mitm_ops_vs_rho_ratio)
            .sum::<f64>()
            / nc,
        mean_single_ops_vs_rho_ratio: records
            .iter()
            .map(|r| r.single_ops_vs_rho_ratio)
            .sum::<f64>()
            / nc,
        rho_beats_mitm_all_curves: records.iter().all(|r| r.rho_mean_ops < r.mitm_mean_ops),
        rho_beats_single_all_curves: records.iter().all(|r| r.rho_mean_ops < r.single_mean_ops),
        records,
    }
}
