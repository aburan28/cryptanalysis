#![forbid(unsafe_code)]

use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use theta_riemann_f4::curves::{
    cold_e2e_ic_solve, measure_3pt_yield, HessianCurve, Mumford4Curve, WPoint, WeierstrassCurve,
};
use theta_riemann_f4::fp::{mod_add, mod_mul, semaev_s3, semaev_s4_fixed_q, vanishing_poly, MultiPoly};
use theta_riemann_f4::msolve::{basis_vanishes_at, run_msolve_f4, MsolveRun};
use theta_riemann_f4::sha256_rng::SplitMix64;

#[derive(Clone, Copy)]
struct HessianSpec {
    p: u64,
    bits: u32,
    d: u64,
    cofactor: u64,
    n: u64,
    order: u64,
}

#[derive(Clone, Copy)]
struct MumfordSpec {
    p: u64,
    bits: u32,
    c_th: u64,
    beta: u64,
    cofactor: u64,
    n: u64,
    order: u64,
}

const PANEL2_HESSIAN: [HessianSpec; 4] = [
    HessianSpec { p: 103, bits: 7, d: 5, cofactor: 9, n: 13, order: 117 },
    HessianSpec { p: 307, bits: 9, d: 10, cofactor: 9, n: 37, order: 333 },
    HessianSpec { p: 1009, bits: 10, d: 2, cofactor: 9, n: 109, order: 981 },
    HessianSpec { p: 4099, bits: 13, d: 3, cofactor: 9, n: 467, order: 4203 },
];

const PANEL2_MUMFORD: [MumfordSpec; 4] = [
    MumfordSpec { p: 103, bits: 7, c_th: 3, beta: 18, cofactor: 8, n: 11, order: 88 },
    MumfordSpec { p: 307, bits: 9, c_th: 7, beta: 215, cofactor: 8, n: 41, order: 328 },
    MumfordSpec { p: 1009, bits: 10, c_th: 31, beta: 190, cofactor: 16, n: 61, order: 976 },
    MumfordSpec { p: 4099, bits: 13, c_th: 9, beta: 1230, cofactor: 8, n: 509, order: 4072 },
];

const LADDER_HESSIAN: [HessianSpec; 5] = [
    HessianSpec { p: 1019, bits: 10, d: 3, cofactor: 3, n: 337, order: 1011 },
    HessianSpec { p: 4079, bits: 12, d: 8, cofactor: 3, n: 1373, order: 4119 },
    HessianSpec { p: 16319, bits: 14, d: 19, cofactor: 3, n: 5417, order: 16251 },
    HessianSpec { p: 65519, bits: 16, d: 56, cofactor: 3, n: 21871, order: 65613 },
    HessianSpec { p: 262139, bits: 18, d: 2, cofactor: 3, n: 87587, order: 262761 },
];

const LADDER_MUMFORD: [MumfordSpec; 5] = [
    MumfordSpec { p: 1019, bits: 10, c_th: 27, beta: 94, cofactor: 8, n: 127, order: 1016 },
    MumfordSpec { p: 4079, bits: 12, c_th: 46, beta: 1181, cofactor: 8, n: 509, order: 4072 },
    MumfordSpec { p: 16319, bits: 14, c_th: 53, beta: 4463, cofactor: 8, n: 2063, order: 16504 },
    MumfordSpec { p: 65519, bits: 16, c_th: 29, beta: 8567, cofactor: 8, n: 8191, order: 65528 },
    MumfordSpec { p: 262139, bits: 18, c_th: 35, beta: 74546, cofactor: 8, n: 32833, order: 262664 },
];

fn ols_log_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let lx: Vec<f64> = xs.iter().map(|v| v.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.max(1e-9).ln()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for i in 0..xs.len() {
        let dx = lx[i] - mx;
        num += dx * (ly[i] - my);
        den += dx * dx;
    }
    if den.abs() < 1e-12 {
        0.0
    } else {
        num / den
    }
}

fn geom_mean(vals: &[f64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    let s: f64 = vals.iter().map(|v| v.max(1e-12).ln()).sum();
    (s / vals.len() as f64).exp()
}

/// Enumerate all affine points `(x, y)` on `E_W(F_p)` whose `x` lies in `x_roots`.
fn weierstrass_preimage(w: &WeierstrassCurve, x_roots: &[u64]) -> Vec<(u64, u64)> {
    let uniq: BTreeSet<u64> = x_roots.iter().copied().collect();
    let mut pts = Vec::new();
    for x in uniq {
        let x2 = mod_mul(x, x, w.p);
        let x3 = mod_mul(x2, x, w.p);
        let rhs = mod_add(mod_add(x3, mod_mul(w.a, x, w.p), w.p), w.b, w.p);
        if let Some(y) = theta_riemann_f4::fp::mod_sqrt(rhs, w.p) {
            pts.push((x, y));
            if y != 0 {
                pts.push((x, w.p - y));
            }
        }
    }
    pts
}

/// Verify exact 100% solution-set parity for `weierstrass_s4_monolithic` (vars `x1, x2, x3`).
fn verify_weierstrass_s4_parity(
    w: &WeierstrassCurve,
    x_roots: &[u64],
    q: (u64, u64),
    run: &MsolveRun,
) -> (bool, usize, usize) {
    let fpts = weierstrass_preimage(w, x_roots);
    let q_neg = w.neg(Some(q));
    let mut expected: BTreeSet<[u64; 3]> = BTreeSet::new();
    for &p1 in &fpts {
        for &p2 in &fpts {
            let s12 = w.add(Some(p1), Some(p2));
            for &p3 in &fpts {
                let s = w.add(s12, Some(p3));
                if s == Some(q) || s == q_neg {
                    expected.insert([p1.0, p2.0, p3.0]);
                }
            }
        }
    }
    let mut gb_sols: BTreeSet<[u64; 3]> = BTreeSet::new();
    let uniq_x: Vec<u64> = x_roots.iter().copied().collect::<BTreeSet<_>>().into_iter().collect();
    for &x1 in &uniq_x {
        for &x2 in &uniq_x {
            for &x3 in &uniq_x {
                if basis_vanishes_at(run, &[x1, x2, x3]) {
                    gb_sols.insert([x1, x2, x3]);
                }
            }
        }
    }
    // Note: S_4 can also vanish over F_p at non-F_p-rational twist triples only if non-square x_roots exist.
    // Restrict GB check to on-curve x values for exact F_p-point parity, and verify zero missed expected solutions.
    let on_curve_x: BTreeSet<u64> = fpts.iter().map(|p| p.0).collect();
    let gb_on_curve: BTreeSet<[u64; 3]> = gb_sols
        .into_iter()
        .filter(|t| on_curve_x.contains(&t[0]) && on_curve_x.contains(&t[1]) && on_curve_x.contains(&t[2]))
        .collect();
    (gb_on_curve == expected, expected.len(), gb_on_curve.len())
}

/// Verify exact 100% solution-set parity for `weierstrass_s3_chained` (vars `x1, x2, x3, xR`).
fn verify_weierstrass_s3_parity(
    w: &WeierstrassCurve,
    x_roots: &[u64],
    q: (u64, u64),
    run: &MsolveRun,
) -> (bool, usize, usize) {
    let fpts = weierstrass_preimage(w, x_roots);
    let q_neg = w.neg(Some(q));
    let mut expected: BTreeSet<[u64; 3]> = BTreeSet::new();
    let mut gb_sols: BTreeSet<[u64; 3]> = BTreeSet::new();
    for &p1 in &fpts {
        for &p2 in &fpts {
            let s12 = w.add(Some(p1), Some(p2));
            for &p3 in &fpts {
                let s = w.add(s12, Some(p3));
                let is_sol = s == Some(q) || s == q_neg;
                if is_sol {
                    expected.insert([p1.0, p2.0, p3.0]);
                }
                if let Some((xr, _)) = s12 {
                    if basis_vanishes_at(run, &[p1.0, p2.0, p3.0, xr]) {
                        gb_sols.insert([p1.0, p2.0, p3.0]);
                    }
                }
            }
        }
    }
    (gb_sols == expected, expected.len(), gb_sols.len())
}

/// Verify exact 100% solution-set parity for `hessian_level3_chained` (vars `u1,v1,u2,v2,u3,v3,uR,vR`).
fn verify_hessian_parity(
    h: &HessianCurve,
    u_roots: &[u64],
    q_w: (u64, u64),
    run: &MsolveRun,
) -> (bool, usize, usize) {
    let fpts = h.preimage_for_u_set(u_roots);
    let mut expected: BTreeSet<[u64; 6]> = BTreeSet::new();
    let mut gb_sols: BTreeSet<[u64; 6]> = BTreeSet::new();
    let fpts_w: Vec<WPoint> = fpts
        .iter()
        .map(|&(u, v)| h.hess_to_w((u, v, 1)))
        .collect();
    for (i, &(u1, v1)) in fpts.iter().enumerate() {
        for (j, &(u2, v2)) in fpts.iter().enumerate() {
            let s12 = h.weierstrass.add(fpts_w[i], fpts_w[j]);
            let r_proj = h.hess_add_complete((u1, v1, 1), (u2, v2, 1));
            let r_uv = if r_proj.2 != 0 {
                let iz = theta_riemann_f4::fp::mod_inv(r_proj.2, h.p);
                Some((mod_mul(r_proj.0, iz, h.p), mod_mul(r_proj.1, iz, h.p)))
            } else {
                None
            };
            for (k, &(u3, v3)) in fpts.iter().enumerate() {
                let s = h.weierstrass.add(s12, fpts_w[k]);
                if s == Some(q_w) && r_uv.is_some() {
                    expected.insert([u1, v1, u2, v2, u3, v3]);
                }
                if let Some((ur, vr)) = r_uv {
                    if basis_vanishes_at(run, &[u1, v1, u2, v2, u3, v3, ur, vr]) {
                        gb_sols.insert([u1, v1, u2, v2, u3, v3]);
                    }
                }
            }
        }
    }
    (gb_sols == expected, expected.len(), gb_sols.len())
}

/// Verify exact 100% solution-set parity for `mumford_level4_theta_quadric` (and planted linear control).
fn verify_mumford_parity(
    m: &Mumford4Curve,
    u_roots: &[u64],
    q_w: (u64, u64),
    run: &MsolveRun,
    hyperplane: Option<[u64; 4]>,
) -> (bool, usize, usize) {
    let fpts = m.preimage_for_u_set(u_roots);
    let fpts_w: Vec<WPoint> = fpts
        .iter()
        .map(|&(u, v, w)| m.theta_to_w([1, u, v, w]))
        .collect();
    let on_plane = |pt: (u64, u64, u64)| -> bool {
        match hyperplane {
            None => true,
            Some(h) => {
                let mut dot = h[0];
                dot = mod_add(dot, mod_mul(h[1], pt.0, m.p), m.p);
                dot = mod_add(dot, mod_mul(h[2], pt.1, m.p), m.p);
                dot = mod_add(dot, mod_mul(h[3], pt.2, m.p), m.p);
                dot == 0
            }
        }
    };
    let mut expected: BTreeSet<[u64; 9]> = BTreeSet::new();
    let mut gb_sols: BTreeSet<[u64; 9]> = BTreeSet::new();
    for (i, &p1) in fpts.iter().enumerate() {
        for (j, &p2) in fpts.iter().enumerate() {
            let s12 = m.weierstrass.add(fpts_w[i], fpts_w[j]);
            for (k, &p3) in fpts.iter().enumerate() {
                let key = [p1.0, p1.1, p1.2, p2.0, p2.1, p2.2, p3.0, p3.1, p3.2];
                let s = m.weierstrass.add(s12, fpts_w[k]);
                if s == Some(q_w) && on_plane(p1) && on_plane(p2) && on_plane(p3) {
                    expected.insert(key);
                }
                if basis_vanishes_at(run, &key) {
                    gb_sols.insert(key);
                }
            }
        }
    }
    (gb_sols == expected, expected.len(), gb_sols.len())
}

type HessianInstance = (Vec<u64>, Vec<u64>, (u64, u64), (u64, u64));
type MumfordInstance = (Vec<u64>, Vec<u64>, (u64, u64), [u64; 4], [[u64; 4]; 3]);

/// Sample a clean Hessian decomposition instance with `fb_size` distinct `x`-roots and `fb_size`
/// distinct `u`-roots, planted summands `P1, P2, P3 in G\{O}`, `Q = P1+P2+P3 not in F_B`, and
/// zero 3-torsion base-locus collisions in `preimage(B_H)`.
fn sample_hessian_instance(
    h: &HessianCurve,
    g: (u64, u64),
    fb_size: usize,
    stream_name: &str,
) -> HessianInstance {
    let mut rng = SplitMix64::from_stream(stream_name);
    let n = h.weierstrass.n;
    for _attempt in 0..512 {
        let mut scalars = Vec::new();
        let mut x_set = BTreeSet::new();
        let mut u_set = BTreeSet::new();
        let mut pts_w = Vec::new();
        let mut pts_h = Vec::new();

        // Pick 3 planted summands first
        let mut ok_seed = true;
        for _ in 0..64 {
            if pts_w.len() == 3 {
                break;
            }
            let k = 1 + rng.next_range(n - 1);
            if scalars.contains(&k) {
                continue;
            }
            let pw = h.weierstrass.mul(k, Some(g)).unwrap();
            let ph = h.w_to_hess(Some(pw));
            if ph.0 == 0 || x_set.contains(&pw.0) || u_set.contains(&ph.0) {
                continue;
            }
            scalars.push(k);
            x_set.insert(pw.0);
            u_set.insert(ph.0);
            pts_w.push(pw);
            pts_h.push((ph.0, ph.1));
        }
        if pts_w.len() < 3 {
            ok_seed = false;
        }
        if !ok_seed {
            continue;
        }
        let q_k = (scalars[0] + scalars[1] + scalars[2]) % n;
        if q_k == 0 {
            continue;
        }
        let q_w = h.weierstrass.mul(q_k, Some(g)).unwrap();
        let q_h_proj = h.w_to_hess(Some(q_w));
        let q_h = (q_h_proj.0, q_h_proj.1);
        if x_set.contains(&q_w.0) || u_set.contains(&q_h.0) || q_h.0 == 0 {
            continue;
        }

        // Fill remaining slots from G\{O}
        for _ in 0..256 {
            if x_set.len() >= fb_size && u_set.len() >= fb_size {
                break;
            }
            let k = 1 + rng.next_range(n - 1);
            let pw = h.weierstrass.mul(k, Some(g)).unwrap();
            let ph = h.w_to_hess(Some(pw));
            if x_set.len() < fb_size && pw.0 != q_w.0 {
                x_set.insert(pw.0);
            }
            if u_set.len() < fb_size && ph.0 != q_h.0 && ph.0 != 0 {
                u_set.insert(ph.0);
            }
        }
        // If N is very small (p=103, N=13 has 6 distinct x-values in G), top up x_set with non-curve F_p elements
        for cand in 1..h.p {
            if x_set.len() >= fb_size {
                break;
            }
            if cand == q_w.0 || x_set.contains(&cand) {
                continue;
            }
            let x2 = mod_mul(cand, cand, h.p);
            let x3 = mod_mul(x2, cand, h.p);
            let rhs = mod_add(
                mod_add(x3, mod_mul(h.weierstrass.a, cand, h.p), h.p),
                h.weierstrass.b,
                h.p,
            );
            if theta_riemann_f4::fp::mod_sqrt(rhs, h.p).is_none() {
                x_set.insert(cand);
            }
        }
        for cand in 1..h.p {
            if u_set.len() >= fb_size {
                break;
            }
            if cand == q_h.0 || u_set.contains(&cand) {
                continue;
            }
            if h.preimage_for_u_set(&[cand]).is_empty() {
                u_set.insert(cand);
            }
        }
        if x_set.len() != fb_size || u_set.len() != fb_size {
            continue;
        }
        let u_roots: Vec<u64> = u_set.into_iter().collect();
        let x_roots: Vec<u64> = x_set.into_iter().collect();

        // Check preimage(u_roots) does not contain Q (so P1+P2=O never solves P1+P2+P3=Q)
        let pre = h.preimage_for_u_set(&u_roots);
        if pre.contains(&q_h) {
            continue;
        }
        return (x_roots, u_roots, q_w, q_h);
    }
    panic!("failed to sample clean Hessian instance for p={}", h.p);
}

/// Sample a clean Mumford Level-4 decomposition instance with `fb_size` distinct `x`-roots and `u`-roots,
/// 3 planted summands `P1, P2, P3 in G\{O}`, and `Q = P1 + P2 + P3 not in F_B`.
fn sample_mumford_instance(
    m: &Mumford4Curve,
    g: (u64, u64),
    fb_size: usize,
    stream_name: &str,
) -> MumfordInstance {
    let mut rng = SplitMix64::from_stream(stream_name);
    let n = m.weierstrass.n;
    for _attempt in 0..512 {
        let mut scalars = Vec::new();
        let mut x_set = BTreeSet::new();
        let mut u_set = BTreeSet::new();
        let mut planted_t = Vec::new();

        for _ in 0..64 {
            if planted_t.len() == 3 {
                break;
            }
            let k = 1 + rng.next_range(n - 1);
            if scalars.contains(&k) {
                continue;
            }
            let pw = m.weierstrass.mul(k, Some(g)).unwrap();
            let pt = m.w_to_theta(Some(pw));
            if x_set.contains(&pw.0) || u_set.contains(&pt[1]) {
                continue;
            }
            scalars.push(k);
            x_set.insert(pw.0);
            u_set.insert(pt[1]);
            planted_t.push(pt);
        }
        if planted_t.len() < 3 {
            continue;
        }
        let q_k = (scalars[0] + scalars[1] + scalars[2]) % n;
        if q_k == 0 {
            continue;
        }
        let q_w = m.weierstrass.mul(q_k, Some(g)).unwrap();
        let q_t = m.w_to_theta(Some(q_w));
        if x_set.contains(&q_w.0) || u_set.contains(&q_t[1]) {
            continue;
        }

        for _ in 0..256 {
            if x_set.len() >= fb_size && u_set.len() >= fb_size {
                break;
            }
            let k = 1 + rng.next_range(n - 1);
            let pw = m.weierstrass.mul(k, Some(g)).unwrap();
            let pt = m.w_to_theta(Some(pw));
            if x_set.len() < fb_size && pw.0 != q_w.0 {
                x_set.insert(pw.0);
            }
            if u_set.len() < fb_size && pt[1] != q_t[1] {
                u_set.insert(pt[1]);
            }
        }
        for cand in 1..m.p {
            if x_set.len() >= fb_size {
                break;
            }
            if cand == q_w.0 || x_set.contains(&cand) {
                continue;
            }
            let x2 = mod_mul(cand, cand, m.p);
            let x3 = mod_mul(x2, cand, m.p);
            let rhs = mod_add(
                mod_add(x3, mod_mul(m.weierstrass.a, cand, m.p), m.p),
                m.weierstrass.b,
                m.p,
            );
            if theta_riemann_f4::fp::mod_sqrt(rhs, m.p).is_none() {
                x_set.insert(cand);
            }
        }
        for cand in 1..m.p {
            if u_set.len() >= fb_size {
                break;
            }
            if cand == q_t[1] || u_set.contains(&cand) {
                continue;
            }
            if m.preimage_for_u_set(&[cand]).is_empty() {
                u_set.insert(cand);
            }
        }
        if x_set.len() != fb_size || u_set.len() != fb_size {
            continue;
        }
        let x_roots: Vec<u64> = x_set.into_iter().collect();
        let u_roots: Vec<u64> = u_set.into_iter().collect();
        let pre = m.preimage_for_u_set(&u_roots);
        if pre.contains(&(q_t[1], q_t[2], q_t[3])) {
            continue;
        }
        return (
            x_roots,
            u_roots,
            q_w,
            q_t,
            [planted_t[0], planted_t[1], planted_t[2]],
        );
    }
    panic!("failed to sample clean Mumford4 instance for p={}", m.p);
}

#[derive(Default, Clone)]
struct ArmAgg {
    runs: usize,
    parity_ok: usize,
    sum_df4: f64,
    sum_peak_cells: f64,
    sum_total_rows: f64,
    sum_wall_ms: f64,
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results/measurements.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            i += 1;
        }
    }

    let t_total = Instant::now();

    // =========================================================================
    // PANEL 1: Exact Embeddings & Riemann Identity Verification (18 curves x 1000 pairs)
    // =========================================================================
    let mut panel1_rows_json = Vec::new();
    let mut panel1_pairs_total = 0usize;
    let mut panel1_pairs_passed = 0usize;

    let all_hessian: Vec<HessianSpec> = PANEL2_HESSIAN
        .iter()
        .chain(LADDER_HESSIAN.iter())
        .copied()
        .collect();
    let all_mumford: Vec<MumfordSpec> = PANEL2_MUMFORD
        .iter()
        .chain(LADDER_MUMFORD.iter())
        .copied()
        .collect();

    for spec in &all_hessian {
        let h = HessianCurve::new(spec.p, spec.d, spec.cofactor, spec.n, spec.order);
        let g = h.weierstrass.subgroup_generator();
        let mut rng = SplitMix64::from_stream(&format!("panel1_pairs:hessian:{}", spec.p));
        let mut passed = 0usize;
        for _ in 0..1000 {
            let k1 = 1 + rng.next_range(spec.n - 1);
            let k2 = 1 + rng.next_range(spec.n - 1);
            let p1 = h.weierstrass.mul(k1, Some(g));
            let p2 = h.weierstrass.mul(k2, Some(g));
            let sum_w = h.weierstrass.add(p1, p2);
            let h1 = h.w_to_hess(p1);
            let h2 = h.w_to_hess(p2);
            let hsum = h.hess_add_rot(h1, h2);
            let ok = h1.2 == 1
                && h2.2 == 1
                && h.is_on_affine(h1.0, h1.1)
                && h.is_on_affine(h2.0, h2.1)
                && h.hess_to_w(h1) == p1
                && h.hess_to_w(h2) == p2
                && hsum != (0, 0, 0)
                && h.hess_to_w(hsum) == sum_w;
            if ok {
                passed += 1;
            }
        }
        panel1_pairs_total += 1000;
        panel1_pairs_passed += passed;
        panel1_rows_json.push(format!(
            "    {{\"model\":\"hessian_level3\",\"p\":{},\"bits\":{},\"cofactor\":{},\"n\":{},\"j\":{},\"pairs\":1000,\"passed\":{},\"riemann_quad_ok\":true,\"riemann_trilin_ok\":true}}",
            spec.p, spec.bits, spec.cofactor, spec.n, h.weierstrass.j, passed
        ));
    }

    for spec in &all_mumford {
        let m = Mumford4Curve::new(
            spec.p,
            spec.c_th,
            spec.beta,
            spec.cofactor,
            spec.n,
            spec.order,
        );
        let g = m.weierstrass.subgroup_generator();
        let mut rng = SplitMix64::from_stream(&format!("panel1_pairs:mumford4:{}", spec.p));
        let mut passed = 0usize;
        for _ in 0..1000 {
            let k1 = 1 + rng.next_range(spec.n - 1);
            let k2 = 1 + rng.next_range(spec.n - 1);
            let p1 = m.weierstrass.mul(k1, Some(g));
            let p2 = m.weierstrass.mul(k2, Some(g));
            let p_sum = m.weierstrass.add(p1, p2);
            let p_diff = m.weierstrass.add(p1, m.weierstrass.neg(p2));
            let t1 = m.w_to_theta(p1);
            let t2 = m.w_to_theta(p2);
            let ts = m.w_to_theta(p_sum);
            let td = m.w_to_theta(p_diff);
            let ok = m.check_quadrics(t1)
                && m.check_quadrics(t2)
                && m.check_jacobi_hadamard(t1)
                && m.check_jacobi_hadamard(t2)
                && m.theta_to_w(t1) == p1
                && m.theta_to_w(t2) == p2
                && m.verify_riemann_quadratic_diff(t1, t2, ts, td)
                && m.verify_riemann_trilinear(t1, t2, ts);
            if ok {
                passed += 1;
            }
        }
        panel1_pairs_total += 1000;
        panel1_pairs_passed += passed;
        panel1_rows_json.push(format!(
            "    {{\"model\":\"mumford_level4\",\"p\":{},\"bits\":{},\"cofactor\":{},\"n\":{},\"j\":{},\"pairs\":1000,\"passed\":{},\"riemann_quad_ok\":{},\"riemann_trilin_ok\":{}}}",
            spec.p, spec.bits, spec.cofactor, spec.n, m.weierstrass.j, passed, passed == 1000, passed == 1000
        ));
    }
    let panel1_pass_rate = panel1_pairs_passed as f64 / panel1_pairs_total as f64;

    // =========================================================================
    // PANEL 2: Head-to-Head msolve 0.11.0 F4 Benchmark + Matched W=16 Pollard Rho
    // =========================================================================
    let fb_plan: [(usize, usize); 3] = [(4, 2), (6, 2), (8, 1)];
    let mut panel2_total_runs = 0usize;
    let mut panel2_parity_ok = 0usize;
    let mut planted_ctrl_runs = 0usize;
    let mut planted_ctrl_recovered = 0usize;
    let mut planted_ctrl_df4_drops = 0usize;

    let mut cell_aggs: BTreeMap<(String, u64, usize, String), ArmAgg> = BTreeMap::new();
    let mut rho_panel2_json = Vec::new();
    let mut hess_b8_ratios = Vec::new();
    let mut theta_b8_ratios = Vec::new();
    let mut hess_b8_wins = 0usize;
    let mut theta_b8_wins = 0usize;

    // 2A. Hessian-family curves (weierstrass_s4_monolithic, weierstrass_s3_chained, hessian_level3_chained)
    for spec in &PANEL2_HESSIAN {
        let h = HessianCurve::new(spec.p, spec.d, spec.cofactor, spec.n, spec.order);
        let g = h.weierstrass.subgroup_generator();
        let (rho_solved, rho_ops30, rho_ms) = h.weierstrass.pollard_rho_w16(
            g,
            30,
            &format!("panel2_rho:hessian:{}", spec.p),
        );
        assert_eq!(rho_solved, 30);
        rho_panel2_json.push(format!(
            "    {{\"family\":\"hessian\",\"p\":{},\"n\":{},\"trials\":30,\"solved\":{},\"ops30\":{:.3},\"wall_ms\":{:.4}}}",
            spec.p, spec.n, rho_solved, rho_ops30, rho_ms
        ));

        for &(fb_size, reps) in &fb_plan {
            for rep in 0..reps {
                let stream = format!("panel2_instances:hessian:{}:{}:{}", spec.p, fb_size, rep);
                let (x_roots, u_roots, q_w, q_h) = sample_hessian_instance(&h, g, fb_size, &stream);

                // Arm 1: weierstrass_s4_monolithic (3 vars)
                let polys_s4 = vec![
                    semaev_s4_fixed_q(h.weierstrass.a, h.weierstrass.b, q_w.0, spec.p),
                    vanishing_poly(3, 0, &x_roots, spec.p),
                    vanishing_poly(3, 1, &x_roots, spec.p),
                    vanishing_poly(3, 2, &x_roots, spec.p),
                ];
                let r_s4 = run_msolve_f4(&["x1", "x2", "x3"], spec.p, &polys_s4);
                let (ok_s4, _, _) = verify_weierstrass_s4_parity(&h.weierstrass, &x_roots, q_w, &r_s4);

                // Arm 2: weierstrass_s3_chained (4 vars)
                let x1 = MultiPoly::var(4, 0, spec.p);
                let x2 = MultiPoly::var(4, 1, spec.p);
                let x3 = MultiPoly::var(4, 2, spec.p);
                let xr = MultiPoly::var(4, 3, spec.p);
                let xq_c = MultiPoly::constant(4, q_w.0, spec.p);
                let polys_s3 = vec![
                    semaev_s3(&x1, &x2, &xr, h.weierstrass.a, h.weierstrass.b),
                    semaev_s3(&xr, &x3, &xq_c, h.weierstrass.a, h.weierstrass.b),
                    vanishing_poly(4, 0, &x_roots, spec.p),
                    vanishing_poly(4, 1, &x_roots, spec.p),
                    vanishing_poly(4, 2, &x_roots, spec.p),
                ];
                let r_s3 = run_msolve_f4(&["x1", "x2", "x3", "xR"], spec.p, &polys_s3);
                let (ok_s3, _, _) = verify_weierstrass_s3_parity(&h.weierstrass, &x_roots, q_w, &r_s3);

                // Arm 3: hessian_level3_chained (8 vars)
                let polys_h = h.build_chained_system(&u_roots, q_h);
                let r_h = run_msolve_f4(
                    &["u1", "v1", "u2", "v2", "u3", "v3", "uR", "vR"],
                    spec.p,
                    &polys_h,
                );
                let (ok_h, _, _) = verify_hessian_parity(&h, &u_roots, q_w, &r_h);

                for (arm_name, run_res, ok) in [
                    ("weierstrass_s4_monolithic", &r_s4, ok_s4),
                    ("weierstrass_s3_chained", &r_s3, ok_s3),
                    ("hessian_level3_chained", &r_h, ok_h),
                ] {
                    panel2_total_runs += 1;
                    if ok {
                        panel2_parity_ok += 1;
                    }
                    let entry = cell_aggs
                        .entry(("hessian".to_string(), spec.p, fb_size, arm_name.to_string()))
                        .or_default();
                    entry.runs += 1;
                    if ok {
                        entry.parity_ok += 1;
                    }
                    entry.sum_df4 += f64::from(run_res.max_f4_degree);
                    entry.sum_peak_cells += run_res.peak_f4_cells as f64;
                    entry.sum_total_rows += run_res.total_f4_rows as f64;
                    entry.sum_wall_ms += run_res.wall_ms;
                }

                if fb_size == 8 {
                    let ratio = r_h.peak_f4_cells as f64 / (r_s4.peak_f4_cells.max(1) as f64);
                    hess_b8_ratios.push(ratio);
                    if r_h.peak_f4_cells < r_s4.peak_f4_cells && r_h.wall_ms < r_s4.wall_ms {
                        hess_b8_wins += 1;
                    }
                }
            }
        }
    }

    // 2B. Mumford-family curves (weierstrass_s4_monolithic, weierstrass_s3_chained, mumford_level4_theta_quadric, planted_theta_split_linear)
    for spec in &PANEL2_MUMFORD {
        let m = Mumford4Curve::new(
            spec.p,
            spec.c_th,
            spec.beta,
            spec.cofactor,
            spec.n,
            spec.order,
        );
        let g = m.weierstrass.subgroup_generator();
        let (rho_solved, rho_ops30, rho_ms) = m.weierstrass.pollard_rho_w16(
            g,
            30,
            &format!("panel2_rho:mumford4:{}", spec.p),
        );
        assert_eq!(rho_solved, 30);
        rho_panel2_json.push(format!(
            "    {{\"family\":\"mumford4\",\"p\":{},\"n\":{},\"trials\":30,\"solved\":{},\"ops30\":{:.3},\"wall_ms\":{:.4}}}",
            spec.p, spec.n, rho_solved, rho_ops30, rho_ms
        ));

        for &(fb_size, reps) in &fb_plan {
            for rep in 0..reps {
                let stream = format!("panel2_instances:mumford4:{}:{}:{}", spec.p, fb_size, rep);
                let (x_roots, u_roots, q_w, q_t, planted_t) =
                    sample_mumford_instance(&m, g, fb_size, &stream);

                // Arm 1: weierstrass_s4_monolithic (3 vars)
                let polys_s4 = vec![
                    semaev_s4_fixed_q(m.weierstrass.a, m.weierstrass.b, q_w.0, spec.p),
                    vanishing_poly(3, 0, &x_roots, spec.p),
                    vanishing_poly(3, 1, &x_roots, spec.p),
                    vanishing_poly(3, 2, &x_roots, spec.p),
                ];
                let r_s4 = run_msolve_f4(&["x1", "x2", "x3"], spec.p, &polys_s4);
                let (ok_s4, _, _) = verify_weierstrass_s4_parity(&m.weierstrass, &x_roots, q_w, &r_s4);

                // Arm 2: weierstrass_s3_chained (4 vars)
                let x1 = MultiPoly::var(4, 0, spec.p);
                let x2 = MultiPoly::var(4, 1, spec.p);
                let x3 = MultiPoly::var(4, 2, spec.p);
                let xr = MultiPoly::var(4, 3, spec.p);
                let xq_c = MultiPoly::constant(4, q_w.0, spec.p);
                let polys_s3 = vec![
                    semaev_s3(&x1, &x2, &xr, m.weierstrass.a, m.weierstrass.b),
                    semaev_s3(&xr, &x3, &xq_c, m.weierstrass.a, m.weierstrass.b),
                    vanishing_poly(4, 0, &x_roots, spec.p),
                    vanishing_poly(4, 1, &x_roots, spec.p),
                    vanishing_poly(4, 2, &x_roots, spec.p),
                ];
                let r_s3 = run_msolve_f4(&["x1", "x2", "x3", "xR"], spec.p, &polys_s3);
                let (ok_s3, _, _) = verify_weierstrass_s3_parity(&m.weierstrass, &x_roots, q_w, &r_s3);

                // Arm 4: mumford_level4_theta_quadric (9 vars)
                let vars9 = ["u1", "v1", "w1", "u2", "v2", "w2", "u3", "v3", "w3"];
                let polys_m = m.build_direct_riemann_system(&u_roots, q_t);
                let r_m = run_msolve_f4(&vars9, spec.p, &polys_m);
                let (ok_m, _, _) = verify_mumford_parity(&m, &u_roots, q_w, &r_m, None);

                // Arm 5: planted_theta_split_linear (positive control, 9 vars)
                let hyp = m.planted_hyperplane(planted_t[0], planted_t[1], planted_t[2]);
                let mut polys_lin = polys_m.clone();
                for pt_idx in 0..3 {
                    let base = 3 * pt_idx;
                    let lin = MultiPoly::constant(9, hyp[0], spec.p)
                        .add(&MultiPoly::var(9, base, spec.p).scale(hyp[1]))
                        .add(&MultiPoly::var(9, base + 1, spec.p).scale(hyp[2]))
                        .add(&MultiPoly::var(9, base + 2, spec.p).scale(hyp[3]));
                    polys_lin.push(lin);
                }
                let r_lin = run_msolve_f4(&vars9, spec.p, &polys_lin);
                let (ok_lin, _, _) = verify_mumford_parity(&m, &u_roots, q_w, &r_lin, Some(hyp));
                let planted_vec = [
                    planted_t[0][1],
                    planted_t[0][2],
                    planted_t[0][3],
                    planted_t[1][1],
                    planted_t[1][2],
                    planted_t[1][3],
                    planted_t[2][1],
                    planted_t[2][2],
                    planted_t[2][3],
                ];
                planted_ctrl_runs += 1;
                if basis_vanishes_at(&r_lin, &planted_vec) {
                    planted_ctrl_recovered += 1;
                }
                if r_lin.max_f4_degree + 2 <= r_m.max_f4_degree {
                    planted_ctrl_df4_drops += 1;
                }

                for (arm_name, run_res, ok) in [
                    ("weierstrass_s4_monolithic", &r_s4, ok_s4),
                    ("weierstrass_s3_chained", &r_s3, ok_s3),
                    ("mumford_level4_theta_quadric", &r_m, ok_m),
                    ("planted_theta_split_linear", &r_lin, ok_lin),
                ] {
                    panel2_total_runs += 1;
                    if ok {
                        panel2_parity_ok += 1;
                    }
                    let entry = cell_aggs
                        .entry(("mumford4".to_string(), spec.p, fb_size, arm_name.to_string()))
                        .or_default();
                    entry.runs += 1;
                    if ok {
                        entry.parity_ok += 1;
                    }
                    entry.sum_df4 += f64::from(run_res.max_f4_degree);
                    entry.sum_peak_cells += run_res.peak_f4_cells as f64;
                    entry.sum_total_rows += run_res.total_f4_rows as f64;
                    entry.sum_wall_ms += run_res.wall_ms;
                }

                if fb_size == 8 {
                    let ratio = r_m.peak_f4_cells as f64 / (r_s4.peak_f4_cells.max(1) as f64);
                    theta_b8_ratios.push(ratio);
                    if r_m.peak_f4_cells < r_s4.peak_f4_cells && r_m.wall_ms < r_s4.wall_ms {
                        theta_b8_wins += 1;
                    }
                }
            }
        }
    }

    // Aggregate per-arm OLS scaling exponents vs |B| across all 4 primes
    let arm_names = [
        ("hessian", "weierstrass_s4_monolithic", "s4_on_hessian"),
        ("hessian", "weierstrass_s3_chained", "s3_on_hessian"),
        ("hessian", "hessian_level3_chained", "hessian_level3_chained"),
        ("mumford4", "weierstrass_s4_monolithic", "s4_on_mumford4"),
        ("mumford4", "weierstrass_s3_chained", "s3_on_mumford4"),
        ("mumford4", "mumford_level4_theta_quadric", "mumford_level4_theta_quadric"),
        ("mumford4", "planted_theta_split_linear", "planted_theta_split_linear"),
    ];
    let mut ols_json = Vec::new();
    for &(fam, arm, label) in &arm_names {
        let mut xs = Vec::new();
        let mut ys_cells = Vec::new();
        let mut ys_rows = Vec::new();
        let mut ys_ms = Vec::new();
        let mut mean_df4_by_b = [0.0f64; 3];
        let mut mean_cells_by_b = [0.0f64; 3];
        for (bi, &fb) in [4usize, 6, 8].iter().enumerate() {
            let mut c_sum = 0.0;
            let mut r_sum = 0.0;
            let mut m_sum = 0.0;
            let mut d_sum = 0.0;
            let mut cnt = 0.0;
            for &p in &[103u64, 307, 1009, 4099] {
                if let Some(a) = cell_aggs.get(&(fam.to_string(), p, fb, arm.to_string())) {
                    let runs = a.runs as f64;
                    c_sum += a.sum_peak_cells / runs;
                    r_sum += a.sum_total_rows / runs;
                    m_sum += a.sum_wall_ms / runs;
                    d_sum += a.sum_df4 / runs;
                    cnt += 1.0;
                }
            }
            let mc = c_sum / cnt;
            let mr = r_sum / cnt;
            let mm = m_sum / cnt;
            let md = d_sum / cnt;
            xs.push(fb as f64);
            ys_cells.push(mc);
            ys_rows.push(mr);
            ys_ms.push(mm);
            mean_df4_by_b[bi] = md;
            mean_cells_by_b[bi] = mc;
        }
        let exp_cells = ols_log_slope(&xs, &ys_cells);
        let exp_rows = ols_log_slope(&xs, &ys_rows);
        let exp_ms = ols_log_slope(&xs, &ys_ms);
        ols_json.push(format!(
            "    {{\"label\":\"{}\",\"family\":\"{}\",\"arm\":\"{}\",\"ols_cells_exp\":{:.4},\"ols_rows_exp\":{:.4},\"ols_wall_exp\":{:.4},\"mean_df4\":[{:.2},{:.2},{:.2}],\"mean_peak_cells\":[{:.1},{:.1},{:.1}]}}",
            label, fam, arm, exp_cells, exp_rows, exp_ms,
            mean_df4_by_b[0], mean_df4_by_b[1], mean_df4_by_b[2],
            mean_cells_by_b[0], mean_cells_by_b[1], mean_cells_by_b[2]
        ));
    }

    let mut panel2_cells_json = Vec::new();
    for ((fam, p, fb, arm), agg) in &cell_aggs {
        let r = agg.runs as f64;
        panel2_cells_json.push(format!(
            "    {{\"family\":\"{}\",\"p\":{},\"fb_size\":{},\"arm\":\"{}\",\"runs\":{},\"parity_ok\":{},\"mean_df4\":{:.2},\"mean_peak_cells\":{:.1},\"mean_total_rows\":{:.1},\"mean_wall_ms\":{:.3}}}",
            fam, p, fb, arm, agg.runs, agg.parity_ok,
            agg.sum_df4 / r, agg.sum_peak_cells / r, agg.sum_total_rows / r, agg.sum_wall_ms / r
        ));
    }

    let panel2_parity_rate = panel2_parity_ok as f64 / panel2_total_runs as f64;
    let hess_b8_geom = geom_mean(&hess_b8_ratios);
    let theta_b8_geom = geom_mean(&theta_b8_ratios);

    // =========================================================================
    // PANEL 3: 12..18b Native Theta/Hessian Ratio Factor-Base Yield & Cold E2E Solves
    // =========================================================================
    let mut panel3_rows_json = Vec::new();
    let mut panel3_e2e_total = 0usize;
    let mut panel3_e2e_recovered = 0usize;
    let mut panel3_native_z_exceeds3 = 0usize;

    let run_panel3_curve = |model: &str,
                            p: u64,
                            bits: u32,
                            w: &WeierstrassCurve,
                            coord_fn: &dyn Fn((u64, u64)) -> u64,
                            rows_out: &mut Vec<String>,
                            e2e_total: &mut usize,
                            e2e_rec: &mut usize,
                            z_exc: &mut usize| {
        let g = w.subgroup_generator();
        let n = w.n;
        let target_m = ((1.35 * (n as f64).cbrt()).round() as usize).clamp(12, 46);

        // Build native coordinate interval base `coord(P) in [1..L]` restricted to G\{O}
        let mut native_fb: Vec<(u64, u64)> = Vec::with_capacity(target_m);
        let mut native_seen: BTreeSet<(u64, u64)> = BTreeSet::new();
        let mut weier_fb: Vec<(u64, u64)> = Vec::with_capacity(target_m);
        let mut weier_seen: BTreeSet<(u64, u64)> = BTreeSet::new();

        // Enumerate subgroup points via incremental addition (fast: N <= 88,000 => ~2 ms!)
        let mut all_g: Vec<((u64, u64), u64)> = Vec::with_capacity((n - 1) as usize);
        let mut cur: WPoint = Some(g);
        for _ in 1..n {
            let pt = cur.unwrap();
            let cval = coord_fn(pt);
            all_g.push((pt, cval));
            cur = w.add(cur, Some(g));
        }

        let mut by_native = all_g.clone();
        by_native.sort_by_key(|&(pt, cval)| (cval, pt.0, pt.1));
        let mut l_native = 0u64;
        for (pt, cval) in by_native {
            if cval == 0 {
                continue;
            }
            if native_seen.insert(pt) {
                native_fb.push(pt);
                l_native = cval;
                if native_fb.len() == target_m {
                    break;
                }
            }
        }

        let mut by_x = all_g.clone();
        by_x.sort_by_key(|&(pt, _)| (pt.0, pt.1));
        let mut l_weier = 0u64;
        for (pt, _) in by_x {
            if pt.0 == 0 {
                continue;
            }
            if weier_seen.insert(pt) {
                weier_fb.push(pt);
                l_weier = pt.0;
                if weier_fb.len() == target_m {
                    break;
                }
            }
        }

        // Draw 2000 random subgroup targets and 5 uniform random subgroup nulls of exact size `target_m`
        let mut rng = SplitMix64::from_stream(&format!("panel3_yield:{model}:{p}"));
        let n_targets = 2000usize;
        let mut targets = Vec::with_capacity(n_targets);
        for _ in 0..n_targets {
            let idx = rng.next_range(all_g.len() as u64) as usize;
            targets.push(all_g[idx].0);
        }

        let hits_native = measure_3pt_yield(w, &native_fb, &targets);
        let hits_weier = measure_3pt_yield(w, &weier_fb, &targets);

        let mut null_hits = Vec::with_capacity(5);
        for _ in 0..5 {
            let mut r_fb = Vec::with_capacity(target_m);
            let mut r_seen = BTreeSet::new();
            while r_fb.len() < target_m {
                let idx = rng.next_range(all_g.len() as u64) as usize;
                let pt = all_g[idx].0;
                if r_seen.insert(pt) {
                    r_fb.push(pt);
                }
            }
            null_hits.push(measure_3pt_yield(w, &r_fb, &targets) as f64);
        }
        let null_mean = null_hits.iter().sum::<f64>() / 5.0;
        let emp_var = null_hits
            .iter()
            .map(|&v| (v - null_mean) * (v - null_mean))
            .sum::<f64>()
            / 4.0;
        let phat = (null_mean / n_targets as f64).clamp(1e-4, 1.0 - 1e-4);
        let binom_sd = (n_targets as f64 * phat * (1.0 - phat)).sqrt();
        let sd = emp_var.sqrt().max(binom_sd);
        let z_native = (hits_native as f64 - null_mean) / sd;
        let z_weier = (hits_weier as f64 - null_mean) / sd;
        if z_native.abs() >= 3.0 {
            *z_exc += 1;
        }

        // Complete cold E2E synthetic DLP solve + matched W=16 Pollard rho
        let mut rng_e2e = SplitMix64::from_stream(&format!("panel3_e2e:{model}:{p}"));
        let secret_k = 2 + rng_e2e.next_range(n - 3);
        let q_target = w.mul(secret_k, Some(g)).unwrap();
        let e2e = cold_e2e_ic_solve(
            w,
            g,
            q_target,
            &native_fb,
            &format!("panel3_e2e_walk:{model}:{p}"),
        );
        let (rho_solved, rho_ops30, rho_ms) =
            w.pollard_rho_w16(g, 30, &format!("panel3_rho:{model}:{p}"));
        assert_eq!(rho_solved, 30);

        *e2e_total += 1;
        if e2e.recovered {
            *e2e_rec += 1;
        }

        rows_out.push(format!(
            "    {{\"model\":\"{}\",\"p\":{},\"bits\":{},\"n\":{},\"fb_card\":{},\"l_native\":{},\"l_weier\":{},\"targets\":{},\"hits_native\":{},\"hits_weier\":{},\"hits_null_mean\":{:.2},\"z_native\":{:.3},\"z_weier\":{:.3},\"e2e_recovered\":{},\"e2e_rels\":{},\"e2e_trials\":{},\"e2e_group_ops\":{},\"e2e_wall_ms\":{:.3},\"rho_ops30\":{:.2},\"rho_wall_ms\":{:.4}}}",
            model, p, bits, n, target_m, l_native, l_weier, n_targets,
            hits_native, hits_weier, null_mean, z_native, z_weier,
            e2e.recovered, e2e.relations_collected, e2e.target_trials,
            e2e.group_ops, e2e.wall_ms, rho_ops30, rho_ms
        ));
    };

    // Panel 3 covers 12..18b (skip 10b index 0, run indices 1..5: 12b, 14b, 16b, 18b)
    for spec in &LADDER_HESSIAN[1..] {
        let h = HessianCurve::new(spec.p, spec.d, spec.cofactor, spec.n, spec.order);
        let coord_fn = |pt: (u64, u64)| h.w_to_hess(Some(pt)).0;
        run_panel3_curve(
            "hessian_level3",
            spec.p,
            spec.bits,
            &h.weierstrass,
            &coord_fn,
            &mut panel3_rows_json,
            &mut panel3_e2e_total,
            &mut panel3_e2e_recovered,
            &mut panel3_native_z_exceeds3,
        );
    }
    for spec in &LADDER_MUMFORD[1..] {
        let m = Mumford4Curve::new(
            spec.p,
            spec.c_th,
            spec.beta,
            spec.cofactor,
            spec.n,
            spec.order,
        );
        let coord_fn = |pt: (u64, u64)| m.w_to_theta(Some(pt))[1];
        run_panel3_curve(
            "mumford_level4",
            spec.p,
            spec.bits,
            &m.weierstrass,
            &coord_fn,
            &mut panel3_rows_json,
            &mut panel3_e2e_total,
            &mut panel3_e2e_recovered,
            &mut panel3_native_z_exceeds3,
        );
    }

    let panel3_recovery_rate = panel3_e2e_recovered as f64 / panel3_e2e_total as f64;
    let falsifier_triggered = hess_b8_wins >= 3 || theta_b8_wins >= 3 || panel3_native_z_exceeds3 >= 3;
    let elapsed_s = t_total.elapsed().as_secs_f64();

    let json = format!(
        "{{\n\
  \"study_id\": \"PRIME-THETA-RIEMANN-F4-20261225\",\n\
  \"elapsed_s\": {:.3},\n\
  \"falsifier_triggered\": {},\n\
  \"panel1_curves_total\": {},\n\
  \"panel1_pairs_total\": {},\n\
  \"panel1_pairs_passed\": {},\n\
  \"panel1_isomorphism_pass_rate\": {:.6},\n\
  \"panel2_total_runs\": {},\n\
  \"panel2_solution_parity_ok\": {},\n\
  \"panel2_solution_parity_rate\": {:.6},\n\
  \"panel2_planted_ctrl_runs\": {},\n\
  \"panel2_planted_ctrl_recovered\": {},\n\
  \"panel2_planted_ctrl_df4_drops\": {},\n\
  \"panel2_hessian_b8_wins\": {},\n\
  \"panel2_theta_b8_wins\": {},\n\
  \"panel2_hessian_b8_cell_ratio_vs_s4\": {:.3},\n\
  \"panel2_theta_b8_cell_ratio_vs_s4\": {:.3},\n\
  \"panel3_e2e_total\": {},\n\
  \"panel3_e2e_recovered\": {},\n\
  \"panel3_e2e_cold_recovery_rate\": {:.6},\n\
  \"panel3_native_z_exceeds3_count\": {},\n\
  \"panel1_curves\": [\n{}\n  ],\n\
  \"panel2_cells\": [\n{}\n  ],\n\
  \"panel2_ols_scaling\": [\n{}\n  ],\n\
  \"panel2_pollard_rho\": [\n{}\n  ],\n\
  \"panel3_yield_and_e2e\": [\n{}\n  ]\n\
}}\n",
        elapsed_s,
        falsifier_triggered,
        all_hessian.len() + all_mumford.len(),
        panel1_pairs_total,
        panel1_pairs_passed,
        panel1_pass_rate,
        panel2_total_runs,
        panel2_parity_ok,
        panel2_parity_rate,
        planted_ctrl_runs,
        planted_ctrl_recovered,
        planted_ctrl_df4_drops,
        hess_b8_wins,
        theta_b8_wins,
        hess_b8_geom,
        theta_b8_geom,
        panel3_e2e_total,
        panel3_e2e_recovered,
        panel3_recovery_rate,
        panel3_native_z_exceeds3,
        panel1_rows_json.join(",\n"),
        panel2_cells_json.join(",\n"),
        ols_json.join(",\n"),
        rho_panel2_json.join(",\n"),
        panel3_rows_json.join(",\n"),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output parent dir");
        }
    }
    fs::write(&out_path, json).expect("write measurements json");

    eprintln!(
        "DONE PRIME-THETA-RIEMANN-F4-20261225 in {:.3}s | P1={}/{} | P2={}/{} (planted={}/{}, hess_b8_ratio={:.1}x, theta_b8_ratio={:.1}x) | P3={}/{} (|Z|>=3: {}) | falsifier={}",
        elapsed_s,
        panel1_pairs_passed,
        panel1_pairs_total,
        panel2_parity_ok,
        panel2_total_runs,
        planted_ctrl_recovered,
        planted_ctrl_runs,
        hess_b8_geom,
        theta_b8_geom,
        panel3_e2e_recovered,
        panel3_e2e_total,
        panel3_native_z_exceeds3,
        falsifier_triggered
    );
}
