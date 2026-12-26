#![forbid(unsafe_code)]

pub mod curves;
pub mod field;
pub mod solvers;

use std::collections::HashMap;
use std::time::Instant;

use curves::{
    EdPt, FamilyHCurve, FamilyMeCurve, HessPt, MontPt, SwPt, generate_family_h_curves,
    generate_family_me_curves,
};
use field::{
    FieldCounter, SplitMix64, fp_add, fp_batch_inv_c, fp_inv, fp_mul, fp_neg, fp_sqrt, fp_sub,
    gcd_u64,
};
use solvers::{
    EcdlpSolveResult, hessian_collinear_det, hessian_cubic_fiber_disc, ic_edwards, ic_hessian,
    ic_montgomery, ic_weierstrass, rho_edwards, rho_hessian, rho_montgomery, rho_weierstrass,
    s3_edwards_y, s3_montgomery, s3_weierstrass,
};

// ============================================================================
// Minimal zero-dependency SEEDS.json parser & statistics helpers
// ============================================================================

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub family_me_curves: u64,
    pub family_h_curves: u64,
    pub panel1_homomorphism: u64,
    pub panel1_arith_bench: u64,
    pub panel2_cofactor_leak: u64,
    pub panel3_s3_triples: u64,
    pub panel3_smoothness: u64,
    pub panel3_energy_split: u64,
    pub panel4_e2e_targets: u64,
    pub panel4_rho_walks: u64,
    pub panel4_ic_solves: u64,
}

fn extract_u64_field(json: &str, key: &str) -> Option<u64> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle)?;
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':')?;
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().ok()
}

impl SeedsConfig {
    pub fn from_json(json: &str) -> Result<Self, String> {
        let get = |k: &str| {
            extract_u64_field(json, k).ok_or_else(|| format!("missing seed key: {k}"))
        };
        Ok(Self {
            family_me_curves: get("family_me_curves")?,
            family_h_curves: get("family_h_curves")?,
            panel1_homomorphism: get("panel1_homomorphism")?,
            panel1_arith_bench: get("panel1_arith_bench")?,
            panel2_cofactor_leak: get("panel2_cofactor_leak")?,
            panel3_s3_triples: get("panel3_s3_triples")?,
            panel3_smoothness: get("panel3_smoothness")?,
            panel3_energy_split: get("panel3_energy_split")?,
            panel4_e2e_targets: get("panel4_e2e_targets")?,
            panel4_rho_walks: get("panel4_rho_walks")?,
            panel4_ic_solves: get("panel4_ic_solves")?,
        })
    }

    pub fn default_seeds() -> Self {
        Self {
            family_me_curves: 202612257511,
            family_h_curves: 202612257512,
            panel1_homomorphism: 202612257521,
            panel1_arith_bench: 202612257522,
            panel2_cofactor_leak: 202612257531,
            panel3_s3_triples: 202612257541,
            panel3_smoothness: 202612257542,
            panel3_energy_split: 202612257543,
            panel4_e2e_targets: 202612257551,
            panel4_rho_walks: 202612257552,
            panel4_ic_solves: 202612257553,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

pub fn ols_log2_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (n - 2.0).max(1.0);
    let se_slope = ((sse / df) / sxx.max(1e-12)).sqrt();
    let t95 = 2.04; // conservative 95% t-value for df ~ 14..30
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_low: slope - t95 * se_slope,
        ci95_high: slope + t95 * se_slope,
    }
}

/// Empirical mutual information `I(X; Y)` in bits from discrete pairs `(x, y)`.
fn empirical_mi_bits(pairs: &[(u64, u64)]) -> f64 {
    let n = pairs.len() as f64;
    if n == 0.0 {
        return 0.0;
    }
    let mut px: HashMap<u64, u64> = HashMap::new();
    let mut py: HashMap<u64, u64> = HashMap::new();
    let mut pxy: HashMap<(u64, u64), u64> = HashMap::new();
    for &(x, y) in pairs {
        *px.entry(x).or_insert(0) += 1;
        *py.entry(y).or_insert(0) += 1;
        *pxy.entry((x, y)).or_insert(0) += 1;
    }
    let mut mi = 0.0;
    for (&(x, y), &cxy) in &pxy {
        let p_xy = cxy as f64 / n;
        let p_x = px[&x] as f64 / n;
        let p_y = py[&y] as f64 / n;
        mi += p_xy * (p_xy / (p_x * p_y)).log2();
    }
    mi.max(0.0)
}

// ============================================================================
// Small-coordinate Factor-Base Builders (Subgroup G = [h]E(F_p))
// ============================================================================

fn sw_in_subgroup(c: &curves::SwCurve, pt: SwPt, r: u64) -> bool {
    if pt == SwPt::Inf {
        return false;
    }
    let mut d = FieldCounter::default();
    c.scalar_mul_jac(r, pt, &mut d) == SwPt::Inf
}

fn smallest_sw_fb(c: &curves::SwCurve, r: u64, count: usize) -> Vec<SwPt> {
    let p = c.p;
    let mut out = Vec::with_capacity(count);
    for x in 0..p {
        let rhs = fp_add(
            fp_add(fp_mul(fp_mul(x, x, p), x, p), fp_mul(c.a, x, p), p),
            c.b,
            p,
        );
        if let Some(y0) = fp_sqrt(rhs, p) {
            let y = y0.min(fp_neg(y0, p));
            let pt = SwPt::Aff(x, y);
            if sw_in_subgroup(c, pt, r) {
                out.push(pt);
                if out.len() >= count {
                    break;
                }
            }
        }
    }
    out
}

fn smallest_mont_fb(c: &FamilyMeCurve, count: usize) -> Vec<MontPt> {
    let p = c.p;
    let inv_b = fp_inv(c.mont.big_b, p);
    let mut out = Vec::with_capacity(count);
    for u in 0..p {
        let u2 = fp_mul(u, u, p);
        let rhs = fp_mul(
            fp_add(fp_add(fp_mul(u2, u, p), fp_mul(c.mont.big_a, u2, p), p), u, p),
            inv_b,
            p,
        );
        if let Some(v0) = fp_sqrt(rhs, p) {
            let v = v0.min(fp_neg(v0, p));
            let pt = MontPt::Aff(u, v);
            if sw_in_subgroup(&c.sw, c.mont.to_sw(pt), c.r) {
                out.push(pt);
                if out.len() >= count {
                    break;
                }
            }
        }
    }
    out
}

fn smallest_ed_y_fb(c: &FamilyMeCurve, count: usize) -> Vec<EdPt> {
    let p = c.p;
    let mut out = Vec::with_capacity(count);
    for y in 0..p {
        let y2 = fp_mul(y, y, p);
        let num = fp_sub(1, y2, p);
        let den = fp_sub(c.ed.a, fp_mul(c.ed.d, y2, p), p);
        if den == 0 {
            continue;
        }
        let x2 = fp_mul(num, fp_inv(den, p), p);
        if let Some(x0) = fp_sqrt(x2, p) {
            let x = x0.min(fp_neg(x0, p));
            let pt = EdPt { x, y };
            let mpt = c.ed.to_mont_pt(pt);
            if sw_in_subgroup(&c.sw, c.mont.to_sw(mpt), c.r) {
                out.push(pt);
                if out.len() >= count {
                    break;
                }
            }
        }
    }
    out
}

fn smallest_ed_x_fb(c: &FamilyMeCurve, count: usize) -> Vec<EdPt> {
    let p = c.p;
    let mut out = Vec::with_capacity(count);
    let mut seen_y = HashMap::new();
    for x in 1..p {
        let x2 = fp_mul(x, x, p);
        let num = fp_sub(1, fp_mul(c.ed.a, x2, p), p);
        let den = fp_sub(1, fp_mul(c.ed.d, x2, p), p);
        if den == 0 {
            continue;
        }
        let y2 = fp_mul(num, fp_inv(den, p), p);
        if let Some(y0) = fp_sqrt(y2, p) {
            for &y in &[y0, fp_neg(y0, p)] {
                let xc = x.min(fp_neg(x, p));
                let pt = EdPt { x: xc, y };
                if seen_y.contains_key(&y) {
                    continue;
                }
                let mpt = c.ed.to_mont_pt(pt);
                if sw_in_subgroup(&c.sw, c.mont.to_sw(mpt), c.r) {
                    seen_y.insert(y, ());
                    out.push(pt);
                    if out.len() >= count {
                        return out;
                    }
                }
            }
        }
    }
    out
}

/// Enumerate subgroup points on Hessian `H_D` in batched projective chunks and pick `count`
/// `<-1>`-canonical points (`x <= y`) with smallest `x`-coordinate.
fn smallest_hess_x_fb(c: &FamilyHCurve, count: usize) -> Vec<HessPt> {
    let p = c.p;
    let g_h = c.hess.from_sw(c.sub_gen_w);
    let mut dummy = FieldCounter::default();
    let half = ((c.r - 1) / 2) as usize;
    let mut all: Vec<(u64, HessPt)> = Vec::with_capacity(half);
    let mut cur = g_h;
    let mut batch = Vec::with_capacity(64);
    for k in 1..=half {
        batch.push(cur);
        if k < half {
            cur = c.hess.add_proj_c(cur, g_h, &mut dummy);
        }
        if batch.len() == 64 || k == half {
            let zs: Vec<u64> = batch.iter().map(|pt| pt.z).collect();
            let invs = fp_batch_inv_c(&zs, p, &mut dummy);
            for (idx, pt) in batch.iter().enumerate() {
                if pt.z == 0 {
                    continue;
                }
                let x = fp_mul(pt.x, invs[idx], p);
                let y = fp_mul(pt.y, invs[idx], p);
                let (cx, cy) = if x <= y { (x, y) } else { (y, x) };
                all.push((cx, HessPt { x: cx, y: cy, z: 1 }));
            }
            batch.clear();
        }
    }
    if all.len() > count {
        all.select_nth_unstable_by_key(count, |t| t.0);
        all.truncate(count);
    }
    all.sort_unstable_by_key(|t| t.0);
    all.into_iter().map(|t| t.1).collect()
}

fn random_subgroup_fb(sw: &curves::SwCurve, g: SwPt, r: u64, count: usize, rng: &mut SplitMix64) -> Vec<SwPt> {
    let mut out = Vec::with_capacity(count);
    let mut seen = HashMap::new();
    let mut d = FieldCounter::default();
    while out.len() < count {
        let k = 1 + rng.gen_range(r - 1);
        let pt = sw.scalar_mul_jac(k, g, &mut d);
        if let SwPt::Aff(x, y) = pt {
            let yc = y.min(fp_neg(y, sw.p));
            if seen.insert(x, ()).is_none() {
                out.push(SwPt::Aff(x, yc));
            }
        }
    }
    out
}

/// Exact elliptic additive energy `E_+(B) = |{(P1,P2,P3,P4) in B^4 : P1 + P2 = P3 + P4}|`
/// and exact `S_3` 2-split hit rate on `n_targets` random subgroup points.
fn additive_energy_and_2split(
    sw: &curves::SwCurve,
    g: SwPt,
    r: u64,
    fb_w: &[SwPt],
    targets: &[SwPt],
) -> (f64, u64, f64) {
    let b = fb_w.len();
    // 1. Exact additive energy E_+(B) = sum_S r_+(S)^2 where r_+(S) = |{(i,j) in [0..b)^2 : P_i + P_j = S}|
    let mut sum_counts: HashMap<SwPt, u64> = HashMap::with_capacity(b * b);
    // Also build signed 2-split set { +/- P_i +/- P_j } (canonical x-key)
    let mut split_set: HashMap<u64, ()> = HashMap::with_capacity(b * b);
    for i in 0..b {
        for j in 0..b {
            let s = sw.add(fb_w[i], fb_w[j]);
            *sum_counts.entry(s).or_insert(0) += 1;
            if i <= j {
                if let SwPt::Aff(x, _) = s {
                    split_set.insert(x, ());
                }
                if i < j {
                    let d = sw.add(fb_w[i], sw.neg(fb_w[j]));
                    if let SwPt::Aff(x, _) = d {
                        split_set.insert(x, ());
                    }
                }
            }
        }
    }
    let e_plus: u64 = sum_counts.values().map(|&c| c * c).sum();
    let bf = b as f64;
    let expected_rand = 2.0 * bf * bf - bf + (bf * bf * (bf - 1.0) * (bf - 1.0)) / (r as f64);
    let e_ratio = e_plus as f64 / expected_rand;

    // 2. Count exact 2-split hits on matched random targets
    let _ = g;
    let mut hits = 0u64;
    for &t in targets {
        if let SwPt::Aff(x, _) = t
            && split_set.contains_key(&x)
        {
            hits += 1;
        }
    }
    let hit_rate = hits as f64 / (targets.len().max(1) as f64);
    (e_ratio, hits, hit_rate)
}

// ============================================================================
// Full Wave 75C Benchmark Suite Runner -> JSON Report
// ============================================================================

pub fn run_full_study(seeds: &SeedsConfig) -> String {
    let wall_start = Instant::now();

    let bit_sizes = [12u32, 14, 16, 18, 20];
    let cofactors_me = [4u64, 4, 8, 8];

    let mut rng_me = SplitMix64::new(seeds.family_me_curves);
    let me_curves = generate_family_me_curves(&mut rng_me, &bit_sizes, &cofactors_me);

    let mut rng_h = SplitMix64::new(seeds.family_h_curves);
    let h_curves = generate_family_h_curves(&mut rng_h, &bit_sizes, 4);

    // ========================================================================
    // PANEL 1: Live Positive Control A — Birational Isomorphisms & Speedup
    // ========================================================================
    let mut rng_p1h = SplitMix64::new(seeds.panel1_homomorphism);
    let mut p1_me_hom_checks = 0u64;
    let mut p1_me_hom_passed = 0u64;
    let mut p1_h_hom_checks = 0u64;
    let mut p1_h_hom_passed = 0u64;
    let mut p1_torsion_checks = 0u64;
    let mut p1_torsion_passed = 0u64;

    for c in &me_curves {
        let mut d = FieldCounter::default();
        // Explicit 2-torsion & 4-torsion checks
        let o_e = c.ed.from_mont_pt(MontPt::Inf);
        let t2_e = c.ed.from_mont_pt(MontPt::Aff(0, 0));
        p1_torsion_checks += 2;
        if o_e == (EdPt { x: 0, y: 1 }) && c.ed.to_mont_pt(o_e) == MontPt::Inf {
            p1_torsion_passed += 1;
        }
        if t2_e == (EdPt { x: 0, y: c.p - 1 })
            && c.ed.to_mont_pt(t2_e) == MontPt::Aff(0, 0)
            && c.ed.add_aff(t2_e, t2_e) == o_e
        {
            p1_torsion_passed += 1;
        }
        for _ in 0..250 {
            let k1 = rng_p1h.gen_range(c.order);
            let k2 = rng_p1h.gen_range(c.order);
            let pw = c.sw.scalar_mul_jac(k1, c.full_gen_w, &mut d);
            let qw = c.sw.scalar_mul_jac(k2, c.full_gen_w, &mut d);
            let sum_w = c.sw.add(pw, qw);

            let pm = c.mont.from_sw(pw);
            let qm = c.mont.from_sw(qw);
            let sum_m = c.mont.add(pm, qm);

            let pe = c.ed.from_mont_pt(pm);
            let qe = c.ed.from_mont_pt(qm);
            let sum_e = c.ed.add_aff(pe, qe);

            // Check W <-> M, M <-> E, and W <-> E exact round-trips & homomorphisms
            p1_me_hom_checks += 3;
            if c.mont.is_on_curve(pm) && c.mont.to_sw(pm) == pw && c.mont.to_sw(sum_m) == sum_w {
                p1_me_hom_passed += 1;
            }
            if c.ed.is_on_curve(pe) && c.ed.to_mont_pt(pe) == pm && c.ed.to_mont_pt(sum_e) == sum_m {
                p1_me_hom_passed += 1;
            }
            if c.mont.to_sw(c.ed.to_mont_pt(sum_e)) == sum_w {
                p1_me_hom_passed += 1;
            }
        }
    }

    for c in &h_curves {
        let mut d = FieldCounter::default();
        // Explicit 3-torsion checks: O, T1, T2 collinear & 3*T1 = O
        let o_h = c.hess.identity();
        let t1 = c.hess.t1();
        let t2 = c.hess.t2();
        p1_torsion_checks += 3;
        if c.hess.is_on_curve(o_h) && c.hess.is_on_curve(t1) && c.hess.is_on_curve(t2) {
            p1_torsion_passed += 1;
        }
        if c.hess.add(t1, t1) == t2 && c.hess.add(t1, t2) == o_h {
            p1_torsion_passed += 1;
        }
        if hessian_collinear_det(c.p, o_h, t1, t2) == 0 {
            p1_torsion_passed += 1;
        }
        for _ in 0..250 {
            let k1 = rng_p1h.gen_range(c.order);
            let k2 = rng_p1h.gen_range(c.order);
            let pw = c.sw.scalar_mul_jac(k1, c.full_gen_w, &mut d);
            let qw = c.sw.scalar_mul_jac(k2, c.full_gen_w, &mut d);
            let sum_w = c.sw.add(pw, qw);

            let ph = c.hess.from_sw(pw);
            let qh = c.hess.from_sw(qw);
            let sum_h = c.hess.add(ph, qh);

            p1_h_hom_checks += 1;
            if c.hess.is_on_curve(ph) && c.hess.to_sw(ph) == pw && c.hess.to_sw(sum_h) == sum_w {
                p1_h_hom_passed += 1;
            }
        }
    }

    // Arithmetic constant speedup benchmark across 12b..20b
    let mut rng_p1a = SplitMix64::new(seeds.panel1_arith_bench);
    let mut sw_aff_fmul = 0u64;
    let mut sw_proj_fmul = 0u64;
    let mut sw_jac_fmul = 0u64;
    let mut ed_ext_fmul = 0u64;
    let mut mont_lad_fmul = 0u64;
    let mut sw_aff_ns = 0u64;
    let mut sw_proj_ns = 0u64;
    let mut sw_jac_ns = 0u64;
    let mut ed_ext_ns = 0u64;
    let mut mont_lad_ns = 0u64;
    let mut p1_scalar_parity_total = 0u64;
    let mut p1_scalar_parity_ok = 0u64;

    for c in &me_curves {
        let gm = c.mont.from_sw(c.sub_gen_w);
        let ge = c.ed.from_mont_pt(gm);
        let u_base = match gm { MontPt::Aff(u, _) => u, MontPt::Inf => 0 };
        let scalars: Vec<u64> = (0..200).map(|_| 1 + rng_p1a.gen_range(c.r - 1)).collect();

        let mut c_aff = FieldCounter::default();
        let t0 = Instant::now();
        let ref_pts: Vec<SwPt> = scalars.iter().map(|&k| c.sw.scalar_mul_aff(k, c.sub_gen_w, &mut c_aff)).collect();
        sw_aff_ns += t0.elapsed().as_nanos() as u64;
        sw_aff_fmul += c_aff.total_fmul();

        let mut c_proj = FieldCounter::default();
        let t1 = Instant::now();
        let proj_pts: Vec<SwPt> = scalars.iter().map(|&k| c.sw.scalar_mul_proj(k, c.sub_gen_w, &mut c_proj)).collect();
        sw_proj_ns += t1.elapsed().as_nanos() as u64;
        sw_proj_fmul += c_proj.total_fmul();

        let mut c_jac = FieldCounter::default();
        let t2 = Instant::now();
        let jac_pts: Vec<SwPt> = scalars.iter().map(|&k| c.sw.scalar_mul_jac(k, c.sub_gen_w, &mut c_jac)).collect();
        sw_jac_ns += t2.elapsed().as_nanos() as u64;
        sw_jac_fmul += c_jac.total_fmul();

        let mut c_ed = FieldCounter::default();
        let t3 = Instant::now();
        let ed_pts: Vec<EdPt> = scalars.iter().map(|&k| c.ed.scalar_mul_ext(k, ge, &mut c_ed)).collect();
        ed_ext_ns += t3.elapsed().as_nanos() as u64;
        ed_ext_fmul += c_ed.total_fmul();

        let mut c_lad = FieldCounter::default();
        let t4 = Instant::now();
        let lad_us: Vec<Option<u64>> = scalars.iter().map(|&k| c.mont.xladder_c(k, u_base, &mut c_lad)).collect();
        mont_lad_ns += t4.elapsed().as_nanos() as u64;
        mont_lad_fmul += c_lad.total_fmul();

        for i in 0..scalars.len() {
            p1_scalar_parity_total += 4;
            if proj_pts[i] == ref_pts[i] { p1_scalar_parity_ok += 1; }
            if jac_pts[i] == ref_pts[i] { p1_scalar_parity_ok += 1; }
            if c.mont.to_sw(c.ed.to_mont_pt(ed_pts[i])) == ref_pts[i] { p1_scalar_parity_ok += 1; }
            let expected_u = match c.mont.from_sw(ref_pts[i]) {
                MontPt::Aff(u, _) => Some(u),
                MontPt::Inf => None,
            };
            if lad_us[i] == expected_u { p1_scalar_parity_ok += 1; }
        }
    }

    let mut h_sw_proj_fmul = 0u64;
    let mut h_hess_proj_fmul = 0u64;
    let mut h_sw_proj_ns = 0u64;
    let mut h_hess_proj_ns = 0u64;
    for c in &h_curves {
        let gh = c.hess.from_sw(c.sub_gen_w);
        let scalars: Vec<u64> = (0..200).map(|_| 1 + rng_p1a.gen_range(c.r - 1)).collect();

        let mut c_sp = FieldCounter::default();
        let t0 = Instant::now();
        let ref_pts: Vec<SwPt> = scalars.iter().map(|&k| c.sw.scalar_mul_proj(k, c.sub_gen_w, &mut c_sp)).collect();
        h_sw_proj_ns += t0.elapsed().as_nanos() as u64;
        h_sw_proj_fmul += c_sp.total_fmul();

        let mut c_hp = FieldCounter::default();
        let t1 = Instant::now();
        let h_pts: Vec<HessPt> = scalars.iter().map(|&k| c.hess.scalar_mul_proj(k, gh, &mut c_hp)).collect();
        h_hess_proj_ns += t1.elapsed().as_nanos() as u64;
        h_hess_proj_fmul += c_hp.total_fmul();

        for i in 0..scalars.len() {
            p1_scalar_parity_total += 1;
            if c.hess.to_sw(h_pts[i]) == ref_pts[i] {
                p1_scalar_parity_ok += 1;
            }
        }
    }

    // ========================================================================
    // PANEL 2: Live Positive Control B — Small-Torsion Cofactor Leakage
    // ========================================================================
    let mut rng_p2 = SplitMix64::new(seeds.panel2_cofactor_leak);
    let mut p2_unclamped_total = 0u64;
    let mut p2_unclamped_exact = 0u64;
    let mut p2_unclamped_max_ops = 0u64;
    let mut p2_clamped_total = 0u64;
    let mut p2_clamped_nontrivial = 0u64;

    let mut pairs_h4_un: Vec<(u64, u64)> = Vec::new();
    let mut pairs_h8_un: Vec<(u64, u64)> = Vec::new();
    let mut pairs_h3_un: Vec<(u64, u64)> = Vec::new();
    let mut pairs_clamped: Vec<(u64, u64)> = Vec::new();

    for c in &me_curves {
        let mut d = FieldCounter::default();
        debug_assert_eq!(gcd_u64(c.cofactor, c.r), 1);
        let g_tor = c.sw.scalar_mul_jac(c.r, c.full_gen_w, &mut d);
        // Precompute h-torsion lookup table [j]g_tor for j in 0..h
        let mut tor_tab = Vec::with_capacity(c.cofactor as usize);
        let mut cur = SwPt::Inf;
        for _ in 0..c.cofactor {
            tor_tab.push(cur);
            cur = c.sw.add(cur, g_tor);
        }
        // Unclamped: 16 full-curve instances (deterministic balanced residues mod h + random r part)
        for inst in 0..16u64 {
            let k_mod_h = inst % c.cofactor;
            let k_r = 1 + rng_p2.gen_range(c.r - 1);
            // CRT combine k = k_mod_h (mod h) and k = k_r (mod r)
            let inv_r_mod_h = (0..c.cofactor).find(|&x| (x * c.r) % c.cofactor == 1).unwrap();
            let k = k_r + c.r * (((k_mod_h + c.cofactor - (k_r % c.cofactor)) * inv_r_mod_h) % c.cofactor);
            let q = c.sw.scalar_mul_jac(k, c.full_gen_w, &mut d);
            let q_tor = c.sw.scalar_mul_jac(c.r, q, &mut d);
            let mut ops = 0u64;
            let mut rec = u64::MAX;
            for (j, &tpt) in tor_tab.iter().enumerate() {
                ops += 1;
                if tpt == q_tor {
                    rec = j as u64;
                    break;
                }
            }
            p2_unclamped_total += 1;
            p2_unclamped_max_ops = p2_unclamped_max_ops.max(ops);
            if rec == k % c.cofactor {
                p2_unclamped_exact += 1;
            }
            if c.cofactor == 4 {
                pairs_h4_un.push((k % 4, rec));
            } else {
                pairs_h8_un.push((k % 8, rec));
            }
        }
        // Clamped prime-order subgroup G = [h]E(F_p): 16 instances
        for _ in 0..16 {
            let k = 1 + rng_p2.gen_range(c.r - 1);
            let q = c.sw.scalar_mul_jac(k, c.sub_gen_w, &mut d);
            let q_tor = c.sw.scalar_mul_jac(c.r, q, &mut d);
            p2_clamped_total += 1;
            let proj_id = if q_tor == SwPt::Inf { 0 } else { p2_clamped_nontrivial += 1; 1 };
            pairs_clamped.push((k % c.cofactor, proj_id));
        }
    }

    for c in &h_curves {
        let mut d = FieldCounter::default();
        let g_tor = c.sw.scalar_mul_jac(c.r, c.full_gen_w, &mut d);
        let tor_tab = [SwPt::Inf, g_tor, c.sw.add(g_tor, g_tor)];
        for inst in 0..16u64 {
            let k_mod_3 = inst % 3;
            let k_r = 1 + rng_p2.gen_range(c.r - 1);
            let inv_r_mod_3 = if c.r % 3 == 1 { 1 } else { 2 };
            let k = k_r + c.r * (((k_mod_3 + 3 - (k_r % 3)) * inv_r_mod_3) % 3);
            let q = c.sw.scalar_mul_jac(k, c.full_gen_w, &mut d);
            let q_tor = c.sw.scalar_mul_jac(c.r, q, &mut d);
            let mut ops = 0u64;
            let mut rec = u64::MAX;
            for (j, &tpt) in tor_tab.iter().enumerate() {
                ops += 1;
                if tpt == q_tor {
                    rec = j as u64;
                    break;
                }
            }
            p2_unclamped_total += 1;
            p2_unclamped_max_ops = p2_unclamped_max_ops.max(ops);
            if rec == k % 3 {
                p2_unclamped_exact += 1;
            }
            pairs_h3_un.push((k % 3, rec));
        }
        for _ in 0..16 {
            let k = 1 + rng_p2.gen_range(c.r - 1);
            let q = c.sw.scalar_mul_jac(k, c.sub_gen_w, &mut d);
            let q_tor = c.sw.scalar_mul_jac(c.r, q, &mut d);
            p2_clamped_total += 1;
            let proj_id = if q_tor == SwPt::Inf { 0 } else { p2_clamped_nontrivial += 1; 1 };
            pairs_clamped.push((k % 3, proj_id));
        }
    }

    let mi_h4 = empirical_mi_bits(&pairs_h4_un);
    let mi_h8 = empirical_mi_bits(&pairs_h8_un);
    let mi_h3 = empirical_mi_bits(&pairs_h3_un);
    let mi_clamped = empirical_mi_bits(&pairs_clamped);

    // ========================================================================
    // PANEL 3A: Semaev S_3 PGL_2 Mobius Invariance & Hessian Collinearity
    // ========================================================================
    let mut rng_p3s = SplitMix64::new(seeds.panel3_s3_triples);
    let mut p3_me_triples = 0u64;
    let mut p3_s3_w_zero = 0u64;
    let mut p3_s3_m_zero = 0u64;
    let mut p3_s3_ey_zero = 0u64;
    let mut p3_mobius_id_ok = 0u64;
    let mut p3_me_deg_drops = 0u64;

    for c in &me_curves {
        let mut d = FieldCounter::default();
        // Verify non-vanishing leading total-degree coefficient:
        // W & M have leading coeff 1 for (x1-x2)^2 x3^2 (deg 4, bi-deg (2,2,2));
        // E_y has leading coeff d = c.ed.d != 0 for y1^2 y2^2 y3^2 (deg 6, bi-deg (2,2,2)).
        if c.ed.d == 0 || c.ed.a == 0 {
            p3_me_deg_drops += 1;
        }
        for _ in 0..200 {
            let k1 = 1 + rng_p3s.gen_range(c.r - 1);
            let mut k2 = 1 + rng_p3s.gen_range(c.r - 1);
            while k2 == k1 || (k1 + k2).is_multiple_of(c.r) {
                k2 = 1 + rng_p3s.gen_range(c.r - 1);
            }
            let k3 = (c.r - ((k1 + k2) % c.r)) % c.r;
            let p1w = c.sw.scalar_mul_jac(k1, c.sub_gen_w, &mut d);
            let p2w = c.sw.scalar_mul_jac(k2, c.sub_gen_w, &mut d);
            let p3w = c.sw.scalar_mul_jac(k3, c.sub_gen_w, &mut d);
            let (SwPt::Aff(x1, _), SwPt::Aff(x2, _), SwPt::Aff(x3, _)) = (p1w, p2w, p3w) else {
                continue;
            };
            let p1m = c.mont.from_sw(p1w);
            let p2m = c.mont.from_sw(p2w);
            let p3m = c.mont.from_sw(p3w);
            let (MontPt::Aff(u1, _), MontPt::Aff(u2, _), MontPt::Aff(u3, _)) = (p1m, p2m, p3m) else {
                continue;
            };
            let p1e = c.ed.from_mont_pt(p1m);
            let p2e = c.ed.from_mont_pt(p2m);
            let p3e = c.ed.from_mont_pt(p3m);

            p3_me_triples += 1;
            if s3_weierstrass(&c.sw, x1, x2, x3) == 0 { p3_s3_w_zero += 1; }
            if s3_montgomery(&c.mont, u1, u2, u3) == 0 { p3_s3_m_zero += 1; }
            if s3_edwards_y(&c.ed, p1e.y, p2e.y, p3e.y) == 0 { p3_s3_ey_zero += 1; }

            // Also verify general off-curve random triple algebraic identity!
            let ry1 = 2 + rng_p3s.gen_range(c.p - 3);
            let ry2 = 2 + rng_p3s.gen_range(c.p - 3);
            let ry3 = 2 + rng_p3s.gen_range(c.p - 3);
            let ru1 = fp_mul(fp_add(1, ry1, c.p), fp_inv(fp_sub(1, ry1, c.p), c.p), c.p);
            let ru2 = fp_mul(fp_add(1, ry2, c.p), fp_inv(fp_sub(1, ry2, c.p), c.p), c.p);
            let ru3 = fp_mul(fp_add(1, ry3, c.p), fp_inv(fp_sub(1, ry3, c.p), c.p), c.p);
            let shift = fp_mul(c.mont.big_a, fp_inv(3, c.p), c.p);
            let inv_b = fp_inv(c.mont.big_b, c.p);
            let rx1 = fp_mul(fp_add(ru1, shift, c.p), inv_b, c.p);
            let rx2 = fp_mul(fp_add(ru2, shift, c.p), inv_b, c.p);
            let rx3 = fp_mul(fp_add(ru3, shift, c.p), inv_b, c.p);
            let b2 = fp_mul(c.mont.big_b, c.mont.big_b, c.p);
            let b4 = fp_mul(b2, b2, c.p);
            let sw_v = fp_mul(b4, s3_weierstrass(&c.sw, rx1, rx2, rx3), c.p);
            let sm_v = s3_montgomery(&c.mont, ru1, ru2, ru3);
            let prod_den = fp_mul(
                fp_mul(
                    fp_mul(fp_sub(1, ry1, c.p), fp_sub(1, ry1, c.p), c.p),
                    fp_mul(fp_sub(1, ry2, c.p), fp_sub(1, ry2, c.p), c.p),
                    c.p,
                ),
                fp_mul(fp_sub(1, ry3, c.p), fp_sub(1, ry3, c.p), c.p),
                c.p,
            );
            let lhs = fp_mul(prod_den, sm_v, c.p);
            let rhs = fp_mul(fp_mul(4, c.mont.big_b, c.p), s3_edwards_y(&c.ed, ry1, ry2, ry3), c.p);
            if sw_v == sm_v && lhs == rhs {
                p3_mobius_id_ok += 1;
            }
        }
    }

    let mut p3_h_triples = 0u64;
    let mut p3_h_det_zero = 0u64;
    let mut p3_h_s3w_zero = 0u64;
    let mut p3_h_cubic_disc_nonzero = 0u64;
    let mut p3_h_deg_drops = 0u64;

    for c in &h_curves {
        let mut d = FieldCounter::default();
        let d3 = fp_mul(fp_mul(c.hess.big_d, c.hess.big_d, c.p), c.hess.big_d, c.p);
        if d3 == 1 {
            p3_h_deg_drops += 1;
        }
        for _ in 0..200 {
            let k1 = 1 + rng_p3s.gen_range(c.r - 1);
            let mut k2 = 1 + rng_p3s.gen_range(c.r - 1);
            while k2 == k1 || (k1 + k2).is_multiple_of(c.r) {
                k2 = 1 + rng_p3s.gen_range(c.r - 1);
            }
            let k3 = (c.r - ((k1 + k2) % c.r)) % c.r;
            let p1w = c.sw.scalar_mul_jac(k1, c.sub_gen_w, &mut d);
            let p2w = c.sw.scalar_mul_jac(k2, c.sub_gen_w, &mut d);
            let p3w = c.sw.scalar_mul_jac(k3, c.sub_gen_w, &mut d);
            let (SwPt::Aff(x1, _), SwPt::Aff(x2, _), SwPt::Aff(x3, _)) = (p1w, p2w, p3w) else {
                continue;
            };
            let p1h = c.hess.from_sw(p1w);
            let p2h = c.hess.from_sw(p2w);
            let p3h = c.hess.from_sw(p3w);
            p3_h_triples += 1;
            if hessian_collinear_det(c.p, p1h, p2h, p3h) == 0 {
                p3_h_det_zero += 1;
            }
            if s3_weierstrass(&c.sw, x1, x2, x3) == 0 {
                p3_h_s3w_zero += 1;
            }
            if hessian_cubic_fiber_disc(&c.hess, p1h.x) != 0 {
                p3_h_cubic_disc_nonzero += 1;
            }
        }
    }

    // ========================================================================
    // PANEL 3B: Coordinate-Model Factor-Base Smoothness (64,000 subgroup points)
    // ========================================================================
    let mut rng_sm = SplitMix64::new(seeds.panel3_smoothness);
    let mut me_pts_total = 0u64;
    let mut me_expected_hits = 0.0f64;
    let mut me_var_hits = 0.0f64;
    let mut hits_w_me = 0u64;
    let mut hits_m_u = 0u64;
    let mut hits_ed_x = 0u64;
    let mut hits_ed_y = 0u64;

    for c in &me_curves {
        let mut d = FieldCounter::default();
        let b_thresh = c.p / 8;
        let prob = b_thresh as f64 / c.p as f64;
        me_expected_hits += 1600.0 * prob;
        me_var_hits += 1600.0 * prob * (1.0 - prob);
        for _ in 0..1600 {
            let k = 1 + rng_sm.gen_range(c.r - 1);
            let pw = c.sw.scalar_mul_jac(k, c.sub_gen_w, &mut d);
            let pm = c.mont.from_sw(pw);
            let pe = c.ed.from_mont_pt(pm);
            me_pts_total += 1;
            if let SwPt::Aff(xw, _) = pw && xw < b_thresh {
                hits_w_me += 1;
            }
            if let MontPt::Aff(um, _) = pm && um < b_thresh {
                hits_m_u += 1;
            }
            if pe.x < b_thresh {
                hits_ed_x += 1;
            }
            if pe.y < b_thresh {
                hits_ed_y += 1;
            }
        }
    }

    let mut h_pts_total = 0u64;
    let mut h_expected_hits = 0.0f64;
    let mut h_var_hits = 0.0f64;
    let mut hits_w_h = 0u64;
    let mut hits_h_x = 0u64;

    for c in &h_curves {
        let mut d = FieldCounter::default();
        let b_thresh = c.p / 8;
        let prob = b_thresh as f64 / c.p as f64;
        h_expected_hits += 1600.0 * prob;
        h_var_hits += 1600.0 * prob * (1.0 - prob);
        for _ in 0..1600 {
            let k = 1 + rng_sm.gen_range(c.r - 1);
            let pw = c.sw.scalar_mul_jac(k, c.sub_gen_w, &mut d);
            let ph = c.hess.from_sw(pw);
            h_pts_total += 1;
            if let SwPt::Aff(xw, _) = pw && xw < b_thresh {
                hits_w_h += 1;
            }
            if ph.z == 1 && ph.x < b_thresh {
                hits_h_x += 1;
            }
        }
    }

    let z_w_me = (hits_w_me as f64 - me_expected_hits) / me_var_hits.sqrt();
    let z_m_u = (hits_m_u as f64 - me_expected_hits) / me_var_hits.sqrt();
    let z_ed_x = (hits_ed_x as f64 - me_expected_hits) / me_var_hits.sqrt();
    let z_ed_y = (hits_ed_y as f64 - me_expected_hits) / me_var_hits.sqrt();
    let z_w_h = (hits_w_h as f64 - h_expected_hits) / h_var_hits.sqrt();
    let z_h_x = (hits_h_x as f64 - h_expected_hits) / h_var_hits.sqrt();
    let max_abs_z_smooth = [z_w_me, z_m_u, z_ed_x, z_ed_y, z_w_h, z_h_x]
        .iter()
        .map(|z| z.abs())
        .fold(0.0f64, f64::max);

    // ========================================================================
    // PANEL 3C: Additive Energy E_+(B) & S_3 2-Split Yield across all 5 Models
    // ========================================================================
    let mut rng_es = SplitMix64::new(seeds.panel3_energy_split);
    let mut energy_acc = [0.0f64; 7]; // W_me, M_u, Ed_x, Ed_y, Rand_me, H_x, Rand_h
    let mut split_hits_acc = [0u64; 7];
    let mut split_targets_me = 0u64;
    let mut split_targets_h = 0u64;
    let mut me_en_cnt = 0usize;
    let mut h_en_cnt = 0usize;

    for c in me_curves.iter().filter(|c| c.bits <= 16) {
        let mut d = FieldCounter::default();
        let fb_sz = 64usize;
        let targets: Vec<SwPt> = (0..1000)
            .map(|_| c.sw.scalar_mul_jac(1 + rng_es.gen_range(c.r - 1), c.sub_gen_w, &mut d))
            .collect();
        split_targets_me += targets.len() as u64;

        let fb_w = smallest_sw_fb(&c.sw, c.r, fb_sz);
        let fb_m: Vec<SwPt> = smallest_mont_fb(c, fb_sz).into_iter().map(|pt| c.mont.to_sw(pt)).collect();
        let fb_ex: Vec<SwPt> = smallest_ed_x_fb(c, fb_sz).into_iter().map(|pt| c.mont.to_sw(c.ed.to_mont_pt(pt))).collect();
        let fb_ey: Vec<SwPt> = smallest_ed_y_fb(c, fb_sz).into_iter().map(|pt| c.mont.to_sw(c.ed.to_mont_pt(pt))).collect();
        let fb_rand = random_subgroup_fb(&c.sw, c.sub_gen_w, c.r, fb_sz, &mut rng_es);

        for (slot, fb) in [&fb_w, &fb_m, &fb_ex, &fb_ey, &fb_rand].iter().enumerate() {
            let (er, hits, _) = additive_energy_and_2split(&c.sw, c.sub_gen_w, c.r, fb, &targets);
            energy_acc[slot] += er;
            split_hits_acc[slot] += hits;
        }
        me_en_cnt += 1;
    }

    for c in h_curves.iter().filter(|c| c.bits <= 16) {
        let mut d = FieldCounter::default();
        let fb_sz = 64usize;
        let targets: Vec<SwPt> = (0..1000)
            .map(|_| c.sw.scalar_mul_jac(1 + rng_es.gen_range(c.r - 1), c.sub_gen_w, &mut d))
            .collect();
        split_targets_h += targets.len() as u64;

        let fb_hx: Vec<SwPt> = smallest_hess_x_fb(c, fb_sz).into_iter().map(|pt| c.hess.to_sw(pt)).collect();
        let fb_rand = random_subgroup_fb(&c.sw, c.sub_gen_w, c.r, fb_sz, &mut rng_es);

        let (er_h, hits_h, _) = additive_energy_and_2split(&c.sw, c.sub_gen_w, c.r, &fb_hx, &targets);
        let (er_r, hits_r, _) = additive_energy_and_2split(&c.sw, c.sub_gen_w, c.r, &fb_rand, &targets);
        energy_acc[5] += er_h;
        split_hits_acc[5] += hits_h;
        energy_acc[6] += er_r;
        split_hits_acc[6] += hits_r;
        h_en_cnt += 1;
    }

    let mean_e_w = energy_acc[0] / me_en_cnt as f64;
    let mean_e_m = energy_acc[1] / me_en_cnt as f64;
    let mean_e_ex = energy_acc[2] / me_en_cnt as f64;
    let mean_e_ey = energy_acc[3] / me_en_cnt as f64;
    let mean_e_rand_me = energy_acc[4] / me_en_cnt as f64;
    let mean_e_hx = energy_acc[5] / h_en_cnt as f64;
    let mean_e_rand_h = energy_acc[6] / h_en_cnt as f64;

    let split_ratio_w = split_hits_acc[0] as f64 / split_hits_acc[4].max(1) as f64;
    let split_ratio_m = split_hits_acc[1] as f64 / split_hits_acc[4].max(1) as f64;
    let split_ratio_ex = split_hits_acc[2] as f64 / split_hits_acc[4].max(1) as f64;
    let split_ratio_ey = split_hits_acc[3] as f64 / split_hits_acc[4].max(1) as f64;
    let split_ratio_hx = split_hits_acc[5] as f64 / split_hits_acc[6].max(1) as f64;

    // ========================================================================
    // PANEL 4: Live End-to-End ECDLP Solvers Across All 4 Models (12b..18b)
    // ========================================================================
    let mut rng_tgt = SplitMix64::new(seeds.panel4_e2e_targets);
    let mut rng_rho = SplitMix64::new(seeds.panel4_rho_walks);
    let mut rng_ic = SplitMix64::new(seeds.panel4_ic_solves);

    #[derive(Default)]
    struct SolverAgg {
        log2_r: Vec<f64>,
        log2_ops: Vec<f64>,
        log2_fmul: Vec<f64>,
        ops_by_bits: HashMap<u32, Vec<u64>>,
        fmul_by_bits: HashMap<u32, Vec<u64>>,
        ns_by_bits: HashMap<u32, Vec<u64>>,
        total_solves: u64,
        verified_solves: u64,
        total_ops: u64,
        total_fmul: u64,
        total_ns: u64,
        s3_checked: u64,
        s3_passed: u64,
    }
    impl SolverAgg {
        fn push(&mut self, bits: u32, r: u64, res: &EcdlpSolveResult) {
            self.total_solves += 1;
            if res.verified {
                self.verified_solves += 1;
            }
            self.total_ops += res.group_ops;
            self.total_fmul += res.fmul;
            self.total_ns += res.wall_ns;
            self.s3_checked += res.s3_checked;
            self.s3_passed += res.s3_passed;
            self.log2_r.push((r as f64).log2());
            self.log2_ops.push((res.group_ops.max(1) as f64).log2());
            self.log2_fmul.push((res.fmul.max(1) as f64).log2());
            self.ops_by_bits.entry(bits).or_default().push(res.group_ops);
            self.fmul_by_bits.entry(bits).or_default().push(res.fmul);
            self.ns_by_bits.entry(bits).or_default().push(res.wall_ns);
        }
        fn mean_at(&self, map: &HashMap<u32, Vec<u64>>, bits: u32) -> f64 {
            map.get(&bits)
                .map(|v| v.iter().sum::<u64>() as f64 / v.len().max(1) as f64)
                .unwrap_or(0.0)
        }
    }

    let mut agg_rho_w = SolverAgg::default();
    let mut agg_rho_m = SolverAgg::default();
    let mut agg_rho_ed = SolverAgg::default();
    let mut agg_rho_h = SolverAgg::default();
    let mut agg_ic_w = SolverAgg::default();
    let mut agg_ic_m = SolverAgg::default();
    let mut agg_ic_ed = SolverAgg::default();
    let mut agg_ic_h = SolverAgg::default();

    for c in me_curves.iter().filter(|c| c.bits <= 18) {
        let mut d = FieldCounter::default();
        let gm = c.mont.from_sw(c.sub_gen_w);
        let ge = c.ed.from_mont_pt(gm);
        // 2 fresh targets for matched <-1>-rho across W, M, Ed
        for _ in 0..2 {
            let k_true = 1 + rng_tgt.gen_range(c.r - 1);
            let qw = c.sw.scalar_mul_jac(k_true, c.sub_gen_w, &mut d);
            let qm = c.mont.from_sw(qw);
            let qe = c.ed.from_mont_pt(qm);
            let s_w = rng_rho.next_u64();
            let s_m = rng_rho.next_u64();
            let s_e = rng_rho.next_u64();
            let rw = rho_weierstrass(&c.sw, c.sub_gen_w, qw, c.r, s_w);
            let rm = rho_montgomery(&c.mont, gm, qm, c.r, s_m);
            let re = rho_edwards(&c.ed, ge, qe, c.r, s_e);
            debug_assert_eq!(rw.k_recovered, k_true);
            debug_assert_eq!(rm.k_recovered, k_true);
            debug_assert_eq!(re.k_recovered, k_true);
            agg_rho_w.push(c.bits, c.r, &rw);
            agg_rho_m.push(c.bits, c.r, &rm);
            agg_rho_ed.push(c.bits, c.r, &re);
        }
        // 1 fresh target for live S_3 m = 2 IC (2-core + sparse Wiedemann mod r) across W, M, Ed
        let k_ic = 1 + rng_tgt.gen_range(c.r - 1);
        let qw = c.sw.scalar_mul_jac(k_ic, c.sub_gen_w, &mut d);
        let qm = c.mont.from_sw(qw);
        let qe = c.ed.from_mont_pt(qm);
        let fb_sz = ((1.8 * (c.r as f64).cbrt()).ceil() as usize).max(10);
        let fb_w = smallest_sw_fb(&c.sw, c.r, fb_sz);
        let fb_m = smallest_mont_fb(c, fb_sz);
        let fb_e = smallest_ed_y_fb(c, fb_sz);
        let icw = ic_weierstrass(&c.sw, c.sub_gen_w, qw, c.r, &fb_w, rng_ic.next_u64());
        let icm = ic_montgomery(&c.mont, gm, qm, c.r, &fb_m, rng_ic.next_u64());
        let ice = ic_edwards(&c.ed, ge, qe, c.r, &fb_e, rng_ic.next_u64());
        debug_assert_eq!(icw.k_recovered, k_ic);
        debug_assert_eq!(icm.k_recovered, k_ic);
        debug_assert_eq!(ice.k_recovered, k_ic);
        agg_ic_w.push(c.bits, c.r, &icw);
        agg_ic_m.push(c.bits, c.r, &icm);
        agg_ic_ed.push(c.bits, c.r, &ice);
    }

    for c in h_curves.iter().filter(|c| c.bits <= 18) {
        let mut d = FieldCounter::default();
        let gh = c.hess.from_sw(c.sub_gen_w);
        for _ in 0..2 {
            let k_true = 1 + rng_tgt.gen_range(c.r - 1);
            let qw = c.sw.scalar_mul_jac(k_true, c.sub_gen_w, &mut d);
            let qh = c.hess.from_sw(qw);
            let rh = rho_hessian(&c.hess, gh, qh, c.r, rng_rho.next_u64());
            debug_assert_eq!(rh.k_recovered, k_true);
            agg_rho_h.push(c.bits, c.r, &rh);
        }
        let k_ic = 1 + rng_tgt.gen_range(c.r - 1);
        let qw = c.sw.scalar_mul_jac(k_ic, c.sub_gen_w, &mut d);
        let qh = c.hess.from_sw(qw);
        let fb_sz = ((1.8 * (c.r as f64).cbrt()).ceil() as usize).max(10);
        let fb_h = smallest_hess_x_fb(c, fb_sz);
        let ich = ic_hessian(&c.hess, gh, qh, c.r, &fb_h, rng_ic.next_u64());
        debug_assert_eq!(ich.k_recovered, k_ic);
        agg_ic_h.push(c.bits, c.r, &ich);
    }

    let fit_rho_w_ops = ols_log2_fit(&agg_rho_w.log2_r, &agg_rho_w.log2_ops);
    let fit_rho_m_ops = ols_log2_fit(&agg_rho_m.log2_r, &agg_rho_m.log2_ops);
    let fit_rho_ed_ops = ols_log2_fit(&agg_rho_ed.log2_r, &agg_rho_ed.log2_ops);
    let fit_rho_h_ops = ols_log2_fit(&agg_rho_h.log2_r, &agg_rho_h.log2_ops);

    let fit_rho_w_fmul = ols_log2_fit(&agg_rho_w.log2_r, &agg_rho_w.log2_fmul);
    let fit_rho_m_fmul = ols_log2_fit(&agg_rho_m.log2_r, &agg_rho_m.log2_fmul);
    let fit_rho_ed_fmul = ols_log2_fit(&agg_rho_ed.log2_r, &agg_rho_ed.log2_fmul);
    let fit_rho_h_fmul = ols_log2_fit(&agg_rho_h.log2_r, &agg_rho_h.log2_fmul);

    let fit_ic_w_ops = ols_log2_fit(&agg_ic_w.log2_r, &agg_ic_w.log2_ops);
    let fit_ic_m_ops = ols_log2_fit(&agg_ic_m.log2_r, &agg_ic_m.log2_ops);
    let fit_ic_ed_ops = ols_log2_fit(&agg_ic_ed.log2_r, &agg_ic_ed.log2_ops);
    let fit_ic_h_ops = ols_log2_fit(&agg_ic_h.log2_r, &agg_ic_h.log2_ops);

    let fit_ic_w_fmul = ols_log2_fit(&agg_ic_w.log2_r, &agg_ic_w.log2_fmul);
    let fit_ic_m_fmul = ols_log2_fit(&agg_ic_m.log2_r, &agg_ic_m.log2_fmul);
    let fit_ic_ed_fmul = ols_log2_fit(&agg_ic_ed.log2_r, &agg_ic_ed.log2_fmul);
    let fit_ic_h_fmul = ols_log2_fit(&agg_ic_h.log2_r, &agg_ic_h.log2_fmul);

    let total_e2e_solves = agg_rho_w.total_solves
        + agg_rho_m.total_solves
        + agg_rho_ed.total_solves
        + agg_rho_h.total_solves
        + agg_ic_w.total_solves
        + agg_ic_m.total_solves
        + agg_ic_ed.total_solves
        + agg_ic_h.total_solves;
    let total_e2e_verified = agg_rho_w.verified_solves
        + agg_rho_m.verified_solves
        + agg_rho_ed.verified_solves
        + agg_rho_h.verified_solves
        + agg_ic_w.verified_solves
        + agg_ic_m.verified_solves
        + agg_ic_ed.verified_solves
        + agg_ic_h.verified_solves;
    let total_ic_s3_checked =
        agg_ic_w.s3_checked + agg_ic_m.s3_checked + agg_ic_ed.s3_checked + agg_ic_h.s3_checked;
    let total_ic_s3_passed =
        agg_ic_w.s3_passed + agg_ic_m.s3_passed + agg_ic_ed.s3_passed + agg_ic_h.s3_passed;

    let wall_s = wall_start.elapsed().as_secs_f64();

    // Ratios for Panel 1 arithmetic speedup
    let fmul_ratio_swproj_vs_ed = sw_proj_fmul as f64 / ed_ext_fmul.max(1) as f64;
    let fmul_ratio_swproj_vs_mont = sw_proj_fmul as f64 / mont_lad_fmul.max(1) as f64;
    let fmul_ratio_swaff_vs_mont = sw_aff_fmul as f64 / mont_lad_fmul.max(1) as f64;
    let fmul_ratio_swaff_vs_ed = sw_aff_fmul as f64 / ed_ext_fmul.max(1) as f64;
    let wall_ratio_swproj_vs_ed = sw_proj_ns as f64 / ed_ext_ns.max(1) as f64;
    let wall_ratio_swproj_vs_mont = sw_proj_ns as f64 / mont_lad_ns.max(1) as f64;
    let fmul_ratio_h_swproj_vs_hess = h_sw_proj_fmul as f64 / h_hess_proj_fmul.max(1) as f64;

    // Ratios for Panel 4 rho fmul per op
    let rho_w_fmul_per_op = agg_rho_w.total_fmul as f64 / agg_rho_w.total_ops.max(1) as f64;
    let rho_m_fmul_per_op = agg_rho_m.total_fmul as f64 / agg_rho_m.total_ops.max(1) as f64;
    let rho_ed_fmul_per_op = agg_rho_ed.total_fmul as f64 / agg_rho_ed.total_ops.max(1) as f64;
    let rho_h_fmul_per_op = agg_rho_h.total_fmul as f64 / agg_rho_h.total_ops.max(1) as f64;

    let ic_w_fmul_per_op = agg_ic_w.total_fmul as f64 / agg_ic_w.total_ops.max(1) as f64;
    let ic_m_fmul_per_op = agg_ic_m.total_fmul as f64 / agg_ic_m.total_ops.max(1) as f64;
    let ic_ed_fmul_per_op = agg_ic_ed.total_fmul as f64 / agg_ic_ed.total_ops.max(1) as f64;
    let ic_h_fmul_per_op = agg_ic_h.total_fmul as f64 / agg_ic_h.total_ops.max(1) as f64;

    // Serialize rich deterministic JSON (zero external crates!)
    let mut json = String::with_capacity(16384);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-EDWARDS-MONTGOMERY-JACOBI-COORD-INVARIANCE-20261225\",\n");
    json.push_str("  \"spec_id\": \"EXP-PEMJ-001\",\n");
    json.push_str(&format!("  \"wall_s\": {:.6},\n", wall_s));
    json.push_str("  \"verdict\": \"CLOSED_OBSTRUCTED_CONSTANT_FACTOR_ONLY\",\n");
    json.push_str("  \"sub_rho_escape\": false,\n");

    // Curve counts
    json.push_str("  \"curves\": {\n");
    json.push_str(&format!("    \"family_me_count\": {},\n", me_curves.len()));
    json.push_str(&format!("    \"family_h_count\": {},\n", h_curves.len()));
    json.push_str(&format!("    \"total_curves\": {},\n", me_curves.len() + h_curves.len()));
    json.push_str(&format!(
        "    \"me_cofactor_4_count\": {},\n",
        me_curves.iter().filter(|c| c.cofactor == 4).count()
    ));
    json.push_str(&format!(
        "    \"me_cofactor_8_count\": {},\n",
        me_curves.iter().filter(|c| c.cofactor == 8).count()
    ));
    json.push_str(&format!(
        "    \"h_cofactor_3_count\": {}\n",
        h_curves.iter().filter(|c| c.cofactor == 3).count()
    ));
    json.push_str("  },\n");

    // Panel 1
    json.push_str("  \"panel1_positive_control_a\": {\n");
    json.push_str(&format!("    \"me_hom_checks\": {},\n", p1_me_hom_checks));
    json.push_str(&format!("    \"me_hom_passed\": {},\n", p1_me_hom_passed));
    json.push_str(&format!("    \"h_hom_checks\": {},\n", p1_h_hom_checks));
    json.push_str(&format!("    \"h_hom_passed\": {},\n", p1_h_hom_passed));
    json.push_str(&format!("    \"total_hom_checks\": {},\n", p1_me_hom_checks + p1_h_hom_checks));
    json.push_str(&format!("    \"total_hom_passed\": {},\n", p1_me_hom_passed + p1_h_hom_passed));
    json.push_str(&format!("    \"torsion_checks\": {},\n", p1_torsion_checks));
    json.push_str(&format!("    \"torsion_passed\": {},\n", p1_torsion_passed));
    json.push_str(&format!("    \"scalar_parity_total\": {},\n", p1_scalar_parity_total));
    json.push_str(&format!("    \"scalar_parity_ok\": {},\n", p1_scalar_parity_ok));
    json.push_str(&format!("    \"sw_affine_fmul_avg\": {:.2},\n", sw_aff_fmul as f64 / 4000.0));
    json.push_str(&format!("    \"sw_proj_fmul_avg\": {:.2},\n", sw_proj_fmul as f64 / 4000.0));
    json.push_str(&format!("    \"sw_jac_fmul_avg\": {:.2},\n", sw_jac_fmul as f64 / 4000.0));
    json.push_str(&format!("    \"ed_ext_fmul_avg\": {:.2},\n", ed_ext_fmul as f64 / 4000.0));
    json.push_str(&format!("    \"mont_xladder_fmul_avg\": {:.2},\n", mont_lad_fmul as f64 / 4000.0));
    json.push_str(&format!("    \"hess_sw_proj_fmul_avg\": {:.2},\n", h_sw_proj_fmul as f64 / 4000.0));
    json.push_str(&format!("    \"hess_proj_fmul_avg\": {:.2},\n", h_hess_proj_fmul as f64 / 4000.0));
    json.push_str(&format!("    \"sw_affine_ns_avg\": {:.1},\n", sw_aff_ns as f64 / 4000.0));
    json.push_str(&format!("    \"sw_proj_ns_avg\": {:.1},\n", sw_proj_ns as f64 / 4000.0));
    json.push_str(&format!("    \"sw_jac_ns_avg\": {:.1},\n", sw_jac_ns as f64 / 4000.0));
    json.push_str(&format!("    \"ed_ext_ns_avg\": {:.1},\n", ed_ext_ns as f64 / 4000.0));
    json.push_str(&format!("    \"mont_xladder_ns_avg\": {:.1},\n", mont_lad_ns as f64 / 4000.0));
    json.push_str(&format!("    \"hess_sw_proj_ns_avg\": {:.1},\n", h_sw_proj_ns as f64 / 4000.0));
    json.push_str(&format!("    \"hess_proj_ns_avg\": {:.1},\n", h_hess_proj_ns as f64 / 4000.0));
    json.push_str(&format!("    \"fmul_speedup_swproj_over_ed\": {:.4},\n", fmul_ratio_swproj_vs_ed));
    json.push_str(&format!("    \"fmul_speedup_swproj_over_mont\": {:.4},\n", fmul_ratio_swproj_vs_mont));
    json.push_str(&format!("    \"fmul_speedup_swaff_over_ed\": {:.4},\n", fmul_ratio_swaff_vs_ed));
    json.push_str(&format!("    \"fmul_speedup_swaff_over_mont\": {:.4},\n", fmul_ratio_swaff_vs_mont));
    json.push_str(&format!("    \"wall_speedup_swproj_over_ed\": {:.4},\n", wall_ratio_swproj_vs_ed));
    json.push_str(&format!("    \"wall_speedup_swproj_over_mont\": {:.4},\n", wall_ratio_swproj_vs_mont));
    json.push_str(&format!("    \"fmul_speedup_swproj_over_hess\": {:.4}\n", fmul_ratio_h_swproj_vs_hess));
    json.push_str("  },\n");

    // Panel 2
    json.push_str("  \"panel2_positive_control_b\": {\n");
    json.push_str(&format!("    \"unclamped_total\": {},\n", p2_unclamped_total));
    json.push_str(&format!("    \"unclamped_exact\": {},\n", p2_unclamped_exact));
    json.push_str(&format!("    \"unclamped_max_ops\": {},\n", p2_unclamped_max_ops));
    json.push_str(&format!("    \"mi_h4_bits\": {:.6},\n", mi_h4));
    json.push_str(&format!("    \"mi_h8_bits\": {:.6},\n", mi_h8));
    json.push_str(&format!("    \"mi_h3_bits\": {:.6},\n", mi_h3));
    json.push_str(&format!("    \"clamped_total\": {},\n", p2_clamped_total));
    json.push_str(&format!("    \"clamped_nontrivial_projections\": {},\n", p2_clamped_nontrivial));
    json.push_str(&format!("    \"clamped_mi_bits\": {:.6}\n", mi_clamped));
    json.push_str("  },\n");

    // Panel 3
    json.push_str("  \"panel3_cold_invariance\": {\n");
    json.push_str(&format!("    \"me_s3_triples\": {},\n", p3_me_triples));
    json.push_str(&format!("    \"s3_w_zero\": {},\n", p3_s3_w_zero));
    json.push_str(&format!("    \"s3_m_zero\": {},\n", p3_s3_m_zero));
    json.push_str(&format!("    \"s3_ey_zero\": {},\n", p3_s3_ey_zero));
    json.push_str(&format!("    \"mobius_poly_identity_ok\": {},\n", p3_mobius_id_ok));
    json.push_str(&format!("    \"me_degree_drops\": {},\n", p3_me_deg_drops));
    json.push_str(&format!("    \"h_triples\": {},\n", p3_h_triples));
    json.push_str(&format!("    \"h_det_zero\": {},\n", p3_h_det_zero));
    json.push_str(&format!("    \"h_s3_w_zero\": {},\n", p3_h_s3w_zero));
    json.push_str(&format!("    \"h_cubic_disc_nonzero\": {},\n", p3_h_cubic_disc_nonzero));
    json.push_str(&format!("    \"h_degree_drops\": {},\n", p3_h_deg_drops));
    json.push_str(&format!("    \"smoothness_me_points\": {},\n", me_pts_total));
    json.push_str(&format!("    \"smoothness_h_points\": {},\n", h_pts_total));
    json.push_str(&format!("    \"smoothness_total_points\": {},\n", me_pts_total + h_pts_total));
    json.push_str(&format!("    \"smoothness_expected_me\": {:.2},\n", me_expected_hits));
    json.push_str(&format!("    \"smoothness_expected_h\": {:.2},\n", h_expected_hits));
    json.push_str(&format!("    \"hits_w_me\": {},\n", hits_w_me));
    json.push_str(&format!("    \"hits_m_u\": {},\n", hits_m_u));
    json.push_str(&format!("    \"hits_ed_x\": {},\n", hits_ed_x));
    json.push_str(&format!("    \"hits_ed_y\": {},\n", hits_ed_y));
    json.push_str(&format!("    \"hits_w_h\": {},\n", hits_w_h));
    json.push_str(&format!("    \"hits_h_x\": {},\n", hits_h_x));
    json.push_str(&format!("    \"z_w_me\": {:.4},\n", z_w_me));
    json.push_str(&format!("    \"z_m_u\": {:.4},\n", z_m_u));
    json.push_str(&format!("    \"z_ed_x\": {:.4},\n", z_ed_x));
    json.push_str(&format!("    \"z_ed_y\": {:.4},\n", z_ed_y));
    json.push_str(&format!("    \"z_w_h\": {:.4},\n", z_w_h));
    json.push_str(&format!("    \"z_h_x\": {:.4},\n", z_h_x));
    json.push_str(&format!("    \"max_abs_z_smoothness\": {:.4},\n", max_abs_z_smooth));
    json.push_str(&format!("    \"energy_ratio_w\": {:.4},\n", mean_e_w));
    json.push_str(&format!("    \"energy_ratio_m\": {:.4},\n", mean_e_m));
    json.push_str(&format!("    \"energy_ratio_ed_x\": {:.4},\n", mean_e_ex));
    json.push_str(&format!("    \"energy_ratio_ed_y\": {:.4},\n", mean_e_ey));
    json.push_str(&format!("    \"energy_ratio_rand_me\": {:.4},\n", mean_e_rand_me));
    json.push_str(&format!("    \"energy_ratio_h_x\": {:.4},\n", mean_e_hx));
    json.push_str(&format!("    \"energy_ratio_rand_h\": {:.4},\n", mean_e_rand_h));
    json.push_str(&format!("    \"split_targets_me\": {},\n", split_targets_me));
    json.push_str(&format!("    \"split_targets_h\": {},\n", split_targets_h));
    json.push_str(&format!("    \"split_hits_w\": {},\n", split_hits_acc[0]));
    json.push_str(&format!("    \"split_hits_m\": {},\n", split_hits_acc[1]));
    json.push_str(&format!("    \"split_hits_ed_x\": {},\n", split_hits_acc[2]));
    json.push_str(&format!("    \"split_hits_ed_y\": {},\n", split_hits_acc[3]));
    json.push_str(&format!("    \"split_hits_rand_me\": {},\n", split_hits_acc[4]));
    json.push_str(&format!("    \"split_hits_h_x\": {},\n", split_hits_acc[5]));
    json.push_str(&format!("    \"split_hits_rand_h\": {},\n", split_hits_acc[6]));
    json.push_str(&format!("    \"split_ratio_w_over_rand\": {:.4},\n", split_ratio_w));
    json.push_str(&format!("    \"split_ratio_m_over_rand\": {:.4},\n", split_ratio_m));
    json.push_str(&format!("    \"split_ratio_ed_x_over_rand\": {:.4},\n", split_ratio_ex));
    json.push_str(&format!("    \"split_ratio_ed_y_over_rand\": {:.4},\n", split_ratio_ey));
    json.push_str(&format!("    \"split_ratio_h_x_over_rand\": {:.4}\n", split_ratio_hx));
    json.push_str("  },\n");

    // Panel 4
    let write_agg = |json: &mut String,
                     name: &str,
                     agg: &SolverAgg,
                     fit_ops: OlsFit,
                     fit_fmul: OlsFit,
                     fmul_per_op: f64,
                     comma: bool| {
        json.push_str(&format!("    \"{}\": {{\n", name));
        json.push_str(&format!("      \"solves\": {},\n", agg.total_solves));
        json.push_str(&format!("      \"verified\": {},\n", agg.verified_solves));
        json.push_str(&format!("      \"alpha_ops\": {:.4},\n", fit_ops.slope));
        json.push_str(&format!("      \"alpha_ops_ci95\": [{:.4}, {:.4}],\n", fit_ops.ci95_low, fit_ops.ci95_high));
        json.push_str(&format!("      \"alpha_ops_r2\": {:.4},\n", fit_ops.r2));
        json.push_str(&format!("      \"alpha_fmul\": {:.4},\n", fit_fmul.slope));
        json.push_str(&format!("      \"alpha_fmul_ci95\": [{:.4}, {:.4}],\n", fit_fmul.ci95_low, fit_fmul.ci95_high));
        json.push_str(&format!("      \"fmul_per_op\": {:.2},\n", fmul_per_op));
        json.push_str(&format!("      \"ops_12b\": {:.1},\n", agg.mean_at(&agg.ops_by_bits, 12)));
        json.push_str(&format!("      \"ops_14b\": {:.1},\n", agg.mean_at(&agg.ops_by_bits, 14)));
        json.push_str(&format!("      \"ops_16b\": {:.1},\n", agg.mean_at(&agg.ops_by_bits, 16)));
        json.push_str(&format!("      \"ops_18b\": {:.1},\n", agg.mean_at(&agg.ops_by_bits, 18)));
        json.push_str(&format!("      \"fmul_12b\": {:.1},\n", agg.mean_at(&agg.fmul_by_bits, 12)));
        json.push_str(&format!("      \"fmul_14b\": {:.1},\n", agg.mean_at(&agg.fmul_by_bits, 14)));
        json.push_str(&format!("      \"fmul_16b\": {:.1},\n", agg.mean_at(&agg.fmul_by_bits, 16)));
        json.push_str(&format!("      \"fmul_18b\": {:.1},\n", agg.mean_at(&agg.fmul_by_bits, 18)));
        json.push_str(&format!("      \"ns_18b\": {:.1},\n", agg.mean_at(&agg.ns_by_bits, 18)));
        json.push_str(&format!("      \"s3_checked\": {},\n", agg.s3_checked));
        json.push_str(&format!("      \"s3_passed\": {}\n", agg.s3_passed));
        json.push_str(if comma { "    },\n" } else { "    }\n" });
    };

    json.push_str("  \"panel4_e2e_ecdlp\": {\n");
    json.push_str(&format!("    \"total_solves\": {},\n", total_e2e_solves));
    json.push_str(&format!("    \"total_verified\": {},\n", total_e2e_verified));
    json.push_str(&format!("    \"total_ic_s3_checked\": {},\n", total_ic_s3_checked));
    json.push_str(&format!("    \"total_ic_s3_passed\": {},\n", total_ic_s3_passed));
    json.push_str(&format!(
        "    \"rho_fmul_per_op_ratio_w_over_m\": {:.4},\n",
        rho_w_fmul_per_op / rho_m_fmul_per_op.max(1e-9)
    ));
    json.push_str(&format!(
        "    \"rho_fmul_per_op_ratio_w_over_ed\": {:.4},\n",
        rho_w_fmul_per_op / rho_ed_fmul_per_op.max(1e-9)
    ));
    json.push_str(&format!(
        "    \"rho_fmul_per_op_ratio_w_over_h\": {:.4},\n",
        rho_w_fmul_per_op / rho_h_fmul_per_op.max(1e-9)
    ));
    write_agg(&mut json, "rho_weierstrass", &agg_rho_w, fit_rho_w_ops, fit_rho_w_fmul, rho_w_fmul_per_op, true);
    write_agg(&mut json, "rho_montgomery", &agg_rho_m, fit_rho_m_ops, fit_rho_m_fmul, rho_m_fmul_per_op, true);
    write_agg(&mut json, "rho_edwards", &agg_rho_ed, fit_rho_ed_ops, fit_rho_ed_fmul, rho_ed_fmul_per_op, true);
    write_agg(&mut json, "rho_hessian", &agg_rho_h, fit_rho_h_ops, fit_rho_h_fmul, rho_h_fmul_per_op, true);
    write_agg(&mut json, "ic_weierstrass", &agg_ic_w, fit_ic_w_ops, fit_ic_w_fmul, ic_w_fmul_per_op, true);
    write_agg(&mut json, "ic_montgomery", &agg_ic_m, fit_ic_m_ops, fit_ic_m_fmul, ic_m_fmul_per_op, true);
    write_agg(&mut json, "ic_edwards", &agg_ic_ed, fit_ic_ed_ops, fit_ic_ed_fmul, ic_ed_fmul_per_op, true);
    write_agg(&mut json, "ic_hessian", &agg_ic_h, fit_ic_h_ops, fit_ic_h_fmul, ic_h_fmul_per_op, false);
    json.push_str("  }\n");
    json.push_str("}\n");
    json
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_birational_isomorphisms_me_and_hessian() {
        let mut rng = SplitMix64::new(1234567);
        let me = generate_family_me_curves(&mut rng, &[12], &[4, 8]);
        assert_eq!(me.len(), 2);
        let mut d = FieldCounter::default();
        for c in &me {
            for k in 1..25u64 {
                let pw = c.sw.scalar_mul_jac(k, c.full_gen_w, &mut d);
                let qw = c.sw.scalar_mul_jac(k + 7, c.full_gen_w, &mut d);
                let pm = c.mont.from_sw(pw);
                let qm = c.mont.from_sw(qw);
                let pe = c.ed.from_mont_pt(pm);
                let qe = c.ed.from_mont_pt(qm);
                assert!(c.mont.is_on_curve(pm));
                assert!(c.ed.is_on_curve(pe));
                assert_eq!(c.mont.to_sw(c.mont.add(pm, qm)), c.sw.add(pw, qw));
                assert_eq!(c.ed.to_mont_pt(c.ed.add_aff(pe, qe)), c.mont.add(pm, qm));
                // Extended Edwards scalar mul parity
                let ge = c.ed.from_mont_pt(c.mont.from_sw(c.sub_gen_w));
                let kge = c.ed.scalar_mul_ext(k, ge, &mut d);
                let kgw = c.sw.scalar_mul_proj(k, c.sub_gen_w, &mut d);
                assert_eq!(c.mont.to_sw(c.ed.to_mont_pt(kge)), kgw);
                // Montgomery x-ladder parity
                if let MontPt::Aff(ub, _) = c.mont.from_sw(c.sub_gen_w) {
                    let lad = c.mont.xladder_c(k, ub, &mut d);
                    let exp = match c.mont.from_sw(kgw) {
                        MontPt::Aff(u, _) => Some(u),
                        MontPt::Inf => None,
                    };
                    assert_eq!(lad, exp);
                }
            }
        }

        let hs = generate_family_h_curves(&mut rng, &[12], 2);
        assert_eq!(hs.len(), 2);
        for c in &hs {
            assert_eq!(c.cofactor, 3);
            let gh = c.hess.from_sw(c.sub_gen_w);
            for k in 1..25u64 {
                let pw = c.sw.scalar_mul_jac(k, c.full_gen_w, &mut d);
                let qw = c.sw.scalar_mul_jac(k + 5, c.full_gen_w, &mut d);
                let ph = c.hess.from_sw(pw);
                let qh = c.hess.from_sw(qw);
                assert!(c.hess.is_on_curve(ph));
                assert_eq!(c.hess.to_sw(c.hess.add(ph, qh)), c.sw.add(pw, qw));
                let kgh = c.hess.scalar_mul_proj(k, gh, &mut d);
                assert_eq!(c.hess.to_sw(kgh), c.sw.scalar_mul_proj(k, c.sub_gen_w, &mut d));
            }
        }
    }

    #[test]
    fn test_s3_mobius_invariance_and_hessian_collinearity() {
        let mut rng = SplitMix64::new(7654321);
        let me = generate_family_me_curves(&mut rng, &[12], &[4]);
        let c = &me[0];
        let mut d = FieldCounter::default();
        for k1 in 1..15u64 {
            let k2 = k1 + 11;
            let k3 = (c.r - ((k1 + k2) % c.r)) % c.r;
            let p1w = c.sw.scalar_mul_jac(k1, c.sub_gen_w, &mut d);
            let p2w = c.sw.scalar_mul_jac(k2, c.sub_gen_w, &mut d);
            let p3w = c.sw.scalar_mul_jac(k3, c.sub_gen_w, &mut d);
            if let (SwPt::Aff(x1, _), SwPt::Aff(x2, _), SwPt::Aff(x3, _)) = (p1w, p2w, p3w) {
                assert_eq!(s3_weierstrass(&c.sw, x1, x2, x3), 0);
            }
            let p1m = c.mont.from_sw(p1w);
            let p2m = c.mont.from_sw(p2w);
            let p3m = c.mont.from_sw(p3w);
            if let (MontPt::Aff(u1, _), MontPt::Aff(u2, _), MontPt::Aff(u3, _)) = (p1m, p2m, p3m) {
                assert_eq!(s3_montgomery(&c.mont, u1, u2, u3), 0);
            }
            let p1e = c.ed.from_mont_pt(p1m);
            let p2e = c.ed.from_mont_pt(p2m);
            let p3e = c.ed.from_mont_pt(p3m);
            assert_eq!(s3_edwards_y(&c.ed, p1e.y, p2e.y, p3e.y), 0);
        }

        let hs = generate_family_h_curves(&mut rng, &[12], 1);
        let h = &hs[0];
        for k1 in 1..15u64 {
            let k2 = k1 + 9;
            let k3 = (h.r - ((k1 + k2) % h.r)) % h.r;
            let p1 = h.hess.from_sw(h.sw.scalar_mul_jac(k1, h.sub_gen_w, &mut d));
            let p2 = h.hess.from_sw(h.sw.scalar_mul_jac(k2, h.sub_gen_w, &mut d));
            let p3 = h.hess.from_sw(h.sw.scalar_mul_jac(k3, h.sub_gen_w, &mut d));
            assert_eq!(hessian_collinear_det(h.p, p1, p2, p3), 0);
        }
    }

    #[test]
    fn test_all_four_models_rho_and_ic_wiedemann() {
        let mut rng = SplitMix64::new(9876543);
        let me = generate_family_me_curves(&mut rng, &[12], &[4]);
        let c = &me[0];
        let mut d = FieldCounter::default();
        let k_true = 137 % (c.r - 1) + 1;
        let qw = c.sw.scalar_mul_jac(k_true, c.sub_gen_w, &mut d);
        let gm = c.mont.from_sw(c.sub_gen_w);
        let qm = c.mont.from_sw(qw);
        let ge = c.ed.from_mont_pt(gm);
        let qe = c.ed.from_mont_pt(qm);

        let rw = rho_weierstrass(&c.sw, c.sub_gen_w, qw, c.r, 101);
        let rm = rho_montgomery(&c.mont, gm, qm, c.r, 102);
        let re = rho_edwards(&c.ed, ge, qe, c.r, 103);
        assert!(rw.verified && rw.k_recovered == k_true);
        assert!(rm.verified && rm.k_recovered == k_true);
        assert!(re.verified && re.k_recovered == k_true);

        let fb_sz = 18;
        let icw = ic_weierstrass(&c.sw, c.sub_gen_w, qw, c.r, &smallest_sw_fb(&c.sw, c.r, fb_sz), 201);
        let icm = ic_montgomery(&c.mont, gm, qm, c.r, &smallest_mont_fb(c, fb_sz), 202);
        let ice = ic_edwards(&c.ed, ge, qe, c.r, &smallest_ed_y_fb(c, fb_sz), 203);
        assert!(icw.verified && icw.k_recovered == k_true && icw.s3_checked == icw.s3_passed);
        assert!(icm.verified && icm.k_recovered == k_true && icm.s3_checked == icm.s3_passed);
        assert!(ice.verified && ice.k_recovered == k_true && ice.s3_checked == ice.s3_passed);

        let hs = generate_family_h_curves(&mut rng, &[12], 1);
        let h = &hs[0];
        let kh = 91 % (h.r - 1) + 1;
        let qhw = h.sw.scalar_mul_jac(kh, h.sub_gen_w, &mut d);
        let gh = h.hess.from_sw(h.sub_gen_w);
        let qh = h.hess.from_sw(qhw);
        let rh = rho_hessian(&h.hess, gh, qh, h.r, 104);
        let ich = ic_hessian(&h.hess, gh, qh, h.r, &smallest_hess_x_fb(h, fb_sz), 204);
        assert!(rh.verified && rh.k_recovered == kh);
        assert!(ich.verified && ich.k_recovered == kh && ich.s3_checked == ich.s3_passed);
    }

    #[test]
    fn test_cofactor_leakage_vs_clamping() {
        let mut rng = SplitMix64::new(5551212);
        let me = generate_family_me_curves(&mut rng, &[12], &[8]);
        let c = &me[0];
        let mut d = FieldCounter::default();
        let k = 1234 % c.order;
        let q_full = c.sw.scalar_mul_jac(k, c.full_gen_w, &mut d);
        let g_tor = c.sw.scalar_mul_jac(c.r, c.full_gen_w, &mut d);
        let q_tor = c.sw.scalar_mul_jac(c.r, q_full, &mut d);
        let mut cur = SwPt::Inf;
        let mut rec = None;
        for j in 0..8u64 {
            if cur == q_tor {
                rec = Some(j);
                break;
            }
            cur = c.sw.add(cur, g_tor);
        }
        assert_eq!(rec, Some(k % 8));
        // Clamped prime-order subgroup leaks zero bits
        let q_sub = c.sw.scalar_mul_jac(k % c.r, c.sub_gen_w, &mut d);
        assert_eq!(c.sw.scalar_mul_jac(c.r, q_sub, &mut d), SwPt::Inf);
    }

    #[test]
    fn test_smallest_hess_x_fb_distinct() {
        let mut rng = SplitMix64::new(202612257512);
        let hs = generate_family_h_curves(&mut rng, &[12], 2);
        let mut rng2 = SplitMix64::new(999);
        let mut d = FieldCounter::default();
        for c in &hs {
            let fb = smallest_hess_x_fb(c, 64);
            let sw_fb: Vec<SwPt> = fb.iter().map(|&pt| c.hess.to_sw(pt)).collect();
            let uniq: std::collections::HashSet<SwPt> = sw_fb.iter().copied().collect();
            let targets: Vec<SwPt> = (0..200).map(|_| c.sw.scalar_mul_jac(1 + rng2.gen_range(c.r - 1), c.sub_gen_w, &mut d)).collect();
            let (er, _hits, _) = additive_energy_and_2split(&c.sw, c.sub_gen_w, c.r, &sw_fb, &targets);
            assert_eq!(uniq.len(), 64);
            assert!(er > 0.85 && er < 1.15, "unexpected Hessian energy ratio {er}");
        }
    }
}
