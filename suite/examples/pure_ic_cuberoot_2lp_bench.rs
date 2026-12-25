//! Paired A/B Pure Algebraic Index Calculus Benchmark Harness (16..39 bits, 8.38M x span):
//! - Arm 0: 0-LP `S_3` Full-FB Baseline
//! - Arm 1: 4-Way ILP Half-Montgomery 2-LP (Standard locus, 1T)
//! - Arm 2A: 8-Way ILP Half-Montgomery 2-LP (Standard locus, 1T — isolates 4W -> 8W ILP width)
//! - Arm 2B: 8-Way ILP Montgomery-Domain-Locus 2-LP (1T — isolates Montgomery locus vs Std locus)
//! - Arm 2C: 8-Way ILP Montgomery-Domain-Locus 2-LP (Multi-Thread Rayon — isolates core scaling)
//! - Arm 3: Multi-Target Shared-Reservoir Amortized 2-LP (`N` natural targets vs cold & multi-target rho)
//! - Arm 4: `L(4O)` Vieta-Pencil `s_1`-Inversion (`r=2` passive roots) & Coppersmith `S_3` Audit
//!
//! Respects `RAYON_NUM_THREADS` (defaults to physical core count).
//! Generates both `results.json` and `scaling_chart.svg` programmatically from measured data.

use cryptanalysis_suite::cryptanalysis::pure_ic_cuberoot_2lp_ilp::{
    audit_l4o_vieta_pencil_s1_inversion, certified_ordinary_ladder, solve_cold_0lp_s3_baseline,
    solve_cold_2lp_8way_mont_locus_parallel, solve_cold_2lp_ilp_pure_ic,
    solve_multitarget_shared_reservoir_2lp, verify_coppersmith_semaev_s3_bound, AffinePt, IlpWidth,
    SplitMix64,
};
use std::fs;
use std::path::Path;

fn median(mut vals: Vec<f64>) -> f64 {
    vals.sort_by(|a, b| a.total_cmp(b));
    let n = vals.len();
    if n == 0 {
        0.0
    } else if n % 2 == 1 {
        vals[n / 2]
    } else {
        0.5 * (vals[n / 2 - 1] + vals[n / 2])
    }
}

fn ols_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return (0.0, 1.0);
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    let mut sstot = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
        sstot += (y - my) * (y - my);
    }
    let slope = if den > 0.0 { num / den } else { 0.0 };
    let intercept = my - slope * mx;
    let mut ssres = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let pred = slope * x + intercept;
        ssres += (y - pred) * (y - pred);
    }
    let r2 = if sstot > 0.0 { 1.0 - ssres / sstot } else { 1.0 };
    (slope, r2)
}

fn write_svg_chart(
    out_path: &Path,
    pts_0lp: &[(f64, f64)],
    pts_4w: &[(f64, f64)],
    pts_8w_std: &[(f64, f64)],
    pts_8w_ml_1t: &[(f64, f64)],
    pts_8w_ml_mt: &[(f64, f64)],
    pts_rho: &[(f64, f64)],
    pts_cube: &[(f64, f64)],
    alpha_0lp: f64,
    alpha_4w: f64,
    alpha_8w_ml_1t: f64,
    alpha_8w_mt_asymp: f64,
    workers: usize,
) {
    let x_map = |log2_n: f64| -> f64 { 90.0 + (log2_n - 15.0) / 25.0 * 720.0 };
    let y_map = |log2_m: f64| -> f64 { 450.0 - (log2_m - 5.0) / 33.0 * 370.0 };

    let poly = |pts: &[(f64, f64)]| -> String {
        pts.iter()
            .map(|&(x, y)| format!("{:.1},{:.1}", x_map(x), y_map(y)))
            .collect::<Vec<_>>()
            .join(" ")
    };
    let dots = |pts: &[(f64, f64)], r: f64| -> String {
        pts.iter()
            .map(|&(x, y)| format!("<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"{r:.1}\"/>", x_map(x), y_map(y)))
            .collect::<Vec<_>>()
            .join("")
    };

    let svg = format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 880 540" font-family="system-ui, -apple-system, sans-serif">
  <rect width="880" height="540" fill="#0f172a" rx="10"/>
  <text x="440" y="34" fill="#f8fafc" font-size="16" font-weight="700" text-anchor="middle">Pure Algebraic IC Scaling on Strictly Ordinary Prime-Field Curves (16–39 bits, Multi-Rep Medians)</text>
  <text x="440" y="54" fill="#94a3b8" font-size="12" text-anchor="middle">log2(F_p mul-equivs) vs log2(n) — Generated Directly from results.json (IncrementalLinearBasis, |B|=8)</text>
  <rect x="90" y="80" width="720" height="370" fill="#1e293b" stroke="#334155" stroke-width="1"/>
  <g stroke="#334155" stroke-dasharray="3,3" stroke-width="1">
    <line x1="90" y1="{y10:.1}" x2="810" y2="{y10:.1}"/>
    <line x1="90" y1="{y15:.1}" x2="810" y2="{y15:.1}"/>
    <line x1="90" y1="{y20:.1}" x2="810" y2="{y20:.1}"/>
    <line x1="90" y1="{y25:.1}" x2="810" y2="{y25:.1}"/>
    <line x1="90" y1="{y30:.1}" x2="810" y2="{y30:.1}"/>
    <line x1="90" y1="{y35:.1}" x2="810" y2="{y35:.1}"/>
    <line x1="{x16:.1}" y1="80" x2="{x16:.1}" y2="450"/>
    <line x1="{x20:.1}" y1="80" x2="{x20:.1}" y2="450"/>
    <line x1="{x24:.1}" y1="80" x2="{x24:.1}" y2="450"/>
    <line x1="{x31:.1}" y1="80" x2="{x31:.1}" y2="450"/>
    <line x1="{x36:.1}" y1="80" x2="{x36:.1}" y2="450"/>
    <line x1="{x39:.1}" y1="80" x2="{x39:.1}" y2="450"/>
  </g>
  <g fill="#cbd5e1" font-size="11" text-anchor="end">
    <text x="82" y="{y10:.1}">10</text>
    <text x="82" y="{y15:.1}">15</text>
    <text x="82" y="{y20:.1}">20</text>
    <text x="82" y="{y25:.1}">25</text>
    <text x="82" y="{y30:.1}">30</text>
    <text x="82" y="{y35:.1}">35</text>
  </g>
  <text x="26" y="265" fill="#e2e8f0" font-size="12" text-anchor="middle" transform="rotate(-90 26 265)">log2(F_p mul-equivalents)</text>
  <g fill="#cbd5e1" font-size="11" text-anchor="middle">
    <text x="{x16:.1}" y="468">16</text>
    <text x="{x20:.1}" y="468">20</text>
    <text x="{x24:.1}" y="468">24</text>
    <text x="{x31:.1}" y="468">31</text>
    <text x="{x36:.1}" y="468">36</text>
    <text x="{x39:.1}" y="468">39</text>
  </g>
  <text x="450" y="492" fill="#e2e8f0" font-size="12" text-anchor="middle">Prime Subgroup Bit Length log2(n)</text>
  <polyline fill="none" stroke="#38bdf8" stroke-width="2" stroke-dasharray="6,4" points="{p_cube}"/>
  <polyline fill="none" stroke="#a855f7" stroke-width="2" stroke-dasharray="6,4" points="{p_rho}"/>
  <polyline fill="none" stroke="#f97316" stroke-width="2.5" points="{p_0lp}"/>
  <g fill="#f97316">{d_0lp}</g>
  <polyline fill="none" stroke="#eab308" stroke-width="2.5" points="{p_4w}"/>
  <g fill="#eab308">{d_4w}</g>
  <polyline fill="none" stroke="#60a5fa" stroke-width="2" stroke-dasharray="3,2" points="{p_8w_std}"/>
  <g fill="#60a5fa">{d_8w_std}</g>
  <polyline fill="none" stroke="#14b8a6" stroke-width="2.5" points="{p_8w_ml_1t}"/>
  <g fill="#14b8a6">{d_8w_ml_1t}</g>
  <polyline fill="none" stroke="#22c55e" stroke-width="3" points="{p_8w_ml_mt}"/>
  <g fill="#22c55e">{d_8w_ml_mt}</g>
  <g transform="translate(470, 305)">
    <rect width="330" height="136" fill="#0f172a" fill-opacity="0.92" stroke="#475569" rx="6"/>
    <line x1="12" y1="18" x2="34" y2="18" stroke="#f97316" stroke-width="2.5"/>
    <text x="42" y="22" fill="#f8fafc" font-size="10.5">0-LP S_3 Baseline (OLS={alpha_0lp:.3})</text>
    <line x1="12" y1="36" x2="34" y2="36" stroke="#eab308" stroke-width="2.5"/>
    <text x="42" y="40" fill="#f8fafc" font-size="10.5">4W-Std-1T (OLS={alpha_4w:.3})</text>
    <line x1="12" y1="54" x2="34" y2="54" stroke="#60a5fa" stroke-width="2" stroke-dasharray="3,2"/>
    <text x="42" y="58" fill="#f8fafc" font-size="10.5">8W-Std-1T (ILP ablation)</text>
    <line x1="12" y1="72" x2="34" y2="72" stroke="#14b8a6" stroke-width="2.5"/>
    <text x="42" y="76" fill="#f8fafc" font-size="10.5">8W-MontLocus-1T (OLS={alpha_8w_ml_1t:.3})</text>
    <line x1="12" y1="90" x2="34" y2="90" stroke="#22c55e" stroke-width="3"/>
    <text x="42" y="94" fill="#f8fafc" font-size="10.5">8W-MontLocus-{workers}T (24..39b OLS={alpha_8w_mt_asymp:.3})</text>
    <line x1="12" y1="108" x2="34" y2="108" stroke="#a855f7" stroke-width="2" stroke-dasharray="6,4"/>
    <text x="42" y="112" fill="#e2e8f0" font-size="10.5">Matched Pollard rho ref (1.2533*sqrt(n)*8)</text>
    <line x1="12" y1="126" x2="34" y2="126" stroke="#38bdf8" stroke-width="2" stroke-dasharray="6,4"/>
    <text x="42" y="130" fill="#e2e8f0" font-size="10.5">Cube-root threshold ref (n^(1/3))</text>
  </g>
</svg>
"##,
        y10 = y_map(10.0),
        y15 = y_map(15.0),
        y20 = y_map(20.0),
        y25 = y_map(25.0),
        y30 = y_map(30.0),
        y35 = y_map(35.0),
        x16 = x_map(16.0),
        x20 = x_map(20.0),
        x24 = x_map(24.0),
        x31 = x_map(31.0),
        x36 = x_map(36.0),
        x39 = x_map(39.0),
        p_cube = poly(pts_cube),
        p_rho = poly(pts_rho),
        p_0lp = poly(pts_0lp),
        d_0lp = dots(pts_0lp, 3.5),
        p_4w = poly(pts_4w),
        d_4w = dots(pts_4w, 3.5),
        p_8w_std = poly(pts_8w_std),
        d_8w_std = dots(pts_8w_std, 3.0),
        p_8w_ml_1t = poly(pts_8w_ml_1t),
        d_8w_ml_1t = dots(pts_8w_ml_1t, 3.5),
        p_8w_ml_mt = poly(pts_8w_ml_mt),
        d_8w_ml_mt = dots(pts_8w_ml_mt, 4.0),
    );
    fs::write(out_path, svg).expect("write scaling_chart.svg");
}

fn main() {
    let out_dir = Path::new("research/pure_ic_cuberoot_2lp_ilp_20261220");
    fs::create_dir_all(out_dir).expect("create output dir");

    let workers = rayon::current_num_threads();
    let ladder = certified_ordinary_ladder();
    println!(
        "=== Certified Strictly Ordinary Prime-Order Curve Ladder ({} curves, {} Rayon threads) ===",
        ladder.len(),
        workers
    );

    let mut json_rows = Vec::new();
    let mut pts_0lp = Vec::new();
    let mut pts_4w = Vec::new();
    let mut pts_8w_std = Vec::new();
    let mut pts_8w_ml_1t = Vec::new();
    let mut pts_8w_ml_mt = Vec::new();
    let mut pts_8w_ml_mt_asymp = Vec::new();
    let mut pts_rho = Vec::new();
    let mut pts_cube = Vec::new();

    let mut cold_l20_muls = 0.0f64;
    let mut cold_l22_muls = 0.0f64;

    println!("\n=== Experiment 1: Paired Multi-Rep Cold Solve Ablation (|B|=8, IncrementalLinearBasis) ===");
    for curve in &ladder {
        let bits = 64 - curve.p.leading_zeros();
        let n_f = curve.order_n as f64;
        let fb_size = 8usize;
        let lp_window = ((0.82 * n_f.sqrt()) as u64).max(40);
        let reps = if bits <= 24 {
            5usize
        } else if bits <= 36 {
            3usize
        } else {
            3usize
        };
        let run_1t = bits <= 31;
        let run_0lp = bits <= 22;

        let mut rng = SplitMix64::new(0xC0DE_2026_0000_0003 ^ curve.p);
        let mut m4s = Vec::new();
        let mut s4s = Vec::new();
        let mut p4s = Vec::new();
        let mut m8s_std = Vec::new();
        let mut s8s_std = Vec::new();
        let mut m8s_ml_1t = Vec::new();
        let mut s8s_ml_1t = Vec::new();
        let mut p8s_ml_1t = Vec::new();
        let mut m8s_mt = Vec::new();
        let mut s8s_mt = Vec::new();
        let mut p8s_mt = Vec::new();
        let mut lps_mt = Vec::new();
        let mut m0s = Vec::new();
        let mut s0s = Vec::new();

        for rep in 0..reps {
            let secret_x = 1 + rng.next_range(curve.order_n - 1);
            let q = curve.mul(curve.gen_g, secret_x);
            let seed = 0x5EED_0000_0000_0000 ^ (curve.p << 8) ^ (rep as u64);

            if run_1t {
                let r4 = solve_cold_2lp_ilp_pure_ic(curve, q, fb_size, lp_window, IlpWidth::Way4, seed)
                    .expect("4W-Std-1T");
                assert!(r4.verified && r4.recovered_x == secret_x);
                m4s.push(r4.ops.total_mul_equiv(bits) as f64);
                s4s.push(r4.wall_secs);
                p4s.push(r4.probes as f64);

                let r8s = solve_cold_2lp_ilp_pure_ic(curve, q, fb_size, lp_window, IlpWidth::Way8, seed)
                    .expect("8W-Std-1T");
                assert!(r8s.verified && r8s.recovered_x == secret_x);
                m8s_std.push(r8s.ops.total_mul_equiv(bits) as f64);
                s8s_std.push(r8s.wall_secs);

                let r8ml = solve_cold_2lp_8way_mont_locus_parallel(curve, q, fb_size, lp_window, 1, seed)
                    .expect("8W-ML-1T");
                assert!(r8ml.verified && r8ml.recovered_x == secret_x);
                m8s_ml_1t.push(r8ml.ops.total_mul_equiv(bits) as f64);
                s8s_ml_1t.push(r8ml.wall_secs);
                p8s_ml_1t.push(r8ml.probes as f64);
            }

            let r8mt = solve_cold_2lp_8way_mont_locus_parallel(curve, q, fb_size, lp_window, workers, seed)
                .expect("8W-ML-MT");
            assert!(r8mt.verified && r8mt.recovered_x == secret_x);
            m8s_mt.push(r8mt.ops.total_mul_equiv(bits) as f64);
            s8s_mt.push(r8mt.wall_secs);
            p8s_mt.push(r8mt.probes as f64);
            lps_mt.push(r8mt.active_lp_slots as f64);

            if run_0lp {
                let fb_0lp = (n_f.powf(1.0 / 3.0).round() as usize).max(16);
                let r0 = solve_cold_0lp_s3_baseline(curve, q, fb_0lp, seed).expect("0LP");
                assert!(r0.verified && r0.recovered_x == secret_x);
                m0s.push(r0.ops.total_mul_equiv(bits) as f64);
                s0s.push(r0.wall_secs);
            }
        }

        let log2_n = n_f.log2();
        let rho_ref = 1.2533 * n_f.sqrt() * 8.0; // matched Pollard rho reference (~8 F_p muls/step)
        let cube_ref = n_f.powf(1.0 / 3.0);
        pts_rho.push((log2_n, rho_ref.log2()));
        pts_cube.push((log2_n, cube_ref.log2()));

        let med_m_mt = median(m8s_mt);
        let med_s_mt = median(s8s_mt);
        let med_p_mt = median(p8s_mt);
        let med_lp = median(lps_mt);
        pts_8w_ml_mt.push((log2_n, med_m_mt.log2()));
        if bits >= 24 {
            pts_8w_ml_mt_asymp.push((log2_n, med_m_mt.log2()));
        }

        let (m4_j, s4_j, p4_j, m8s_j, s8s_j, m81_j, s81_j, p81_j) = if run_1t {
            let med_m4 = median(m4s);
            let med_s4 = median(s4s);
            let med_p4 = median(p4s);
            let med_m8s = median(m8s_std);
            let med_s8s = median(s8s_std);
            let med_m81 = median(m8s_ml_1t);
            let med_s81 = median(s8s_ml_1t);
            let med_p81 = median(p8s_ml_1t);
            pts_4w.push((log2_n, med_m4.log2()));
            pts_8w_std.push((log2_n, med_m8s.log2()));
            pts_8w_ml_1t.push((log2_n, med_m81.log2()));
            if bits == 20 {
                cold_l20_muls = med_m81;
            }
            if bits == 22 {
                cold_l22_muls = med_m81;
            }
            println!(
                "  {:12} ({:2}b, {}r) | 4W-1T: {:.3e} ({:.4}s, {:.0}M/s) | 8W-Std-1T: {:.3e} ({:.4}s, {:.0}M/s) | 8W-ML-1T: {:.3e} ({:.4}s, {:.0}M/s) | 8W-ML-{}T: {:.3e} ({:.4}s, {:.2}B/s)",
                curve.name,
                bits,
                reps,
                med_m4,
                med_s4,
                med_m4 / med_s4 / 1e6,
                med_m8s,
                med_s8s,
                med_m8s / med_s8s / 1e6,
                med_m81,
                med_s81,
                med_m81 / med_s81 / 1e6,
                workers,
                med_m_mt,
                med_s_mt,
                med_m_mt / med_s_mt / 1e9
            );
            (
                format!("{med_m4:.1}"),
                format!("{med_s4:.6}"),
                format!("{med_p4:.1}"),
                format!("{med_m8s:.1}"),
                format!("{med_s8s:.6}"),
                format!("{med_m81:.1}"),
                format!("{med_s81:.6}"),
                format!("{med_p81:.1}"),
            )
        } else {
            println!(
                "  {:12} ({:2}b, {}r) | 8W-ML-{}T: {:.3e} muls ({:.4}s, {:.2}B/s) | probes={:.0} | active_L={:.0} | MT/rho={:.1}x",
                curve.name,
                bits,
                reps,
                workers,
                med_m_mt,
                med_s_mt,
                med_m_mt / med_s_mt / 1e9,
                med_p_mt,
                med_lp,
                med_m_mt / rho_ref
            );
            (
                "null".into(),
                "null".into(),
                "null".into(),
                "null".into(),
                "null".into(),
                "null".into(),
                "null".into(),
                "null".into(),
            )
        };

        let (m0_j, s0_j) = if run_0lp {
            let med_m0 = median(m0s);
            let med_s0 = median(s0s);
            pts_0lp.push((log2_n, med_m0.log2()));
            (format!("{med_m0:.1}"), format!("{med_s0:.6}"))
        } else {
            ("null".into(), "null".into())
        };

        json_rows.push(format!(
            "    {{\"curve\":\"{}\",\"bits\":{},\"p\":{},\"n\":{},\"reps\":{},\"fb_size\":{},\"lp_window\":{},\"med_active_lps\":{:.1},\"med_muls_4w_1t\":{},\"med_sec_4w_1t\":{},\"med_probes_4w_1t\":{},\"med_muls_8w_std_1t\":{},\"med_sec_8w_std_1t\":{},\"med_muls_8w_ml_1t\":{},\"med_sec_8w_ml_1t\":{},\"med_probes_8w_ml_1t\":{},\"med_muls_8w_ml_mt\":{:.1},\"med_sec_8w_ml_mt\":{:.6},\"med_probes_8w_ml_mt\":{:.1},\"med_muls_0lp\":{},\"med_sec_0lp\":{},\"rho_ref_muls\":{:.1},\"cube_ref_n13\":{:.1}}}",
            curve.name, bits, curve.p, curve.order_n, reps, fb_size, lp_window, med_lp,
            m4_j, s4_j, p4_j, m8s_j, s8s_j, m81_j, s81_j, p81_j, med_m_mt, med_s_mt, med_p_mt,
            m0_j, s0_j, rho_ref, cube_ref
        ));
    }

    let unpack = |pts: &[(f64, f64)]| -> (Vec<f64>, Vec<f64>) {
        (pts.iter().map(|p| p.0).collect(), pts.iter().map(|p| p.1).collect())
    };
    let (x4, y4) = unpack(&pts_4w);
    let (x8s, y8s) = unpack(&pts_8w_std);
    let (x81, y81) = unpack(&pts_8w_ml_1t);
    let (xmt, ymt) = unpack(&pts_8w_ml_mt);
    let (xmta, ymta) = unpack(&pts_8w_ml_mt_asymp);
    let (x0, y0) = unpack(&pts_0lp);

    let (alpha_4w, r2_4w) = ols_slope(&x4, &y4);
    let (alpha_8w_std, r2_8w_std) = ols_slope(&x8s, &y8s);
    let (alpha_8w_1t, r2_8w_1t) = ols_slope(&x81, &y81);
    let (alpha_8w_mt_all, r2_8w_mt_all) = ols_slope(&xmt, &ymt);
    let (alpha_8w_mt_asymp, r2_8w_mt_asymp) = ols_slope(&xmta, &ymta);
    let (alpha_0lp, r2_0lp) = ols_slope(&x0, &y0);

    println!(
        "\nFitted Cold OLS Exponents (|B|=8): 4W-1T={:.4} (R2={:.4}), 8W-Std-1T={:.4} (R2={:.4}), 8W-ML-1T={:.4} (R2={:.4}), 8W-ML-{}T all={:.4} / 24..39b={:.4} (R2={:.4}), 0LP={:.4}",
        alpha_4w, r2_4w, alpha_8w_std, r2_8w_std, alpha_8w_1t, r2_8w_1t,
        workers, alpha_8w_mt_all, alpha_8w_mt_asymp, r2_8w_mt_asymp, alpha_0lp
    );

    // Experiment 2: Multi-Target Shared-Reservoir Amortized Scaling vs Cold 8W-ML-1T & Multi-Target Rho
    println!("\n=== Experiment 2: Multi-Target Shared-Reservoir Amortized 2-LP Scaling ===");
    let mut mt_json = Vec::new();
    for curve in ladder.iter().filter(|c| {
        let b = 64 - c.p.leading_zeros();
        b == 20 || b == 22
    }) {
        let bits = 64 - curve.p.leading_zeros();
        let n_f = curve.order_n as f64;
        let cold_ref = if bits == 20 { cold_l20_muls } else { cold_l22_muls };
        let fb_size = 8usize;
        let lp_window = (0.82 * n_f.sqrt()) as u64;
        let mut rng = SplitMix64::new(0x7777_1111_2026 ^ curve.p);

        for &num_t in &[1usize, 4, 16, 64] {
            let targets: Vec<AffinePt> = (0..num_t)
                .map(|_| {
                    let k = 1 + rng.next_range(curve.order_n - 1);
                    curve.mul(curve.gen_g, k)
                })
                .collect();
            let l_est = 0.41 * n_f.sqrt();
            let k_min = (2.0 * (fb_size as f64) * l_est).sqrt();
            let k_opt = (0.41 * (num_t as f64)).sqrt() * n_f.powf(0.25);
            let k_target = k_opt.max(k_min).min(0.38 * n_f.sqrt()) as usize;

            let mt = solve_multitarget_shared_reservoir_2lp(
                curve,
                &targets,
                fb_size,
                lp_window,
                k_target,
                0xABCD_0000 ^ (num_t as u64),
            )
            .expect("multi-target solve");
            assert_eq!(mt.verified_count, num_t);
            let eff_exp = mt.amortized_muls_per_target.log2() / n_f.log2();
            let vs_cold = cold_ref / mt.amortized_muls_per_target;
            let mt_rho_per_tgt = 1.2533 * (n_f / (num_t as f64)).sqrt() * 8.0;
            println!(
                "  {} | N={:2} | K_active={:4} | amort={:.3e} muls/tgt (n^{:.4}) | vs_cold_8W={:.2}x | vs_mt_rho={:.1}x | {}/{}",
                curve.name,
                num_t,
                mt.offline_active_lps,
                mt.amortized_muls_per_target,
                eff_exp,
                vs_cold,
                mt.amortized_muls_per_target / mt_rho_per_tgt,
                mt.verified_count,
                num_t
            );
            mt_json.push(format!(
                "    {{\"curve\":\"{}\",\"n\":{},\"num_targets\":{},\"k_active\":{},\"amortized_muls_per_target\":{:.1},\"effective_exp\":{:.4},\"speedup_vs_cold_8w_ml_1t\":{:.3},\"mt_rho_ref_per_tgt\":{:.1},\"verified\":{},\"wall_secs\":{:.6}}}",
                curve.name, curve.order_n, num_t, mt.offline_active_lps, mt.amortized_muls_per_target, eff_exp, vs_cold, mt_rho_per_tgt, mt.verified_count, mt.wall_secs
            ));
        }
    }

    // Experiment 3: L(4O) Vieta-Pencil s_1-Inversion & Coppersmith S_3 Heuristic Bound
    println!("\n=== Experiment 3: L(4O) Vieta-Pencil s_1-Inversion & Coppersmith S_3 Bound ===");
    let mut vieta_json = Vec::new();
    for curve in ladder.iter().take(4) {
        let n_f = curve.order_n as f64;
        let lp_window = (0.82 * n_f.sqrt()) as u64;
        let trials = (lp_window * 20).clamp(4000, 40_000);
        let aud = audit_l4o_vieta_pencil_s1_inversion(curve, lp_window, trials, 0x9999 ^ curve.p);
        assert_eq!(aud.verified_on_curve, aud.valid_2lp_edges);
        println!(
            "  {} | s1_trials={} | qr_passes={} | 2LP_edges={} (100% on-curve) | muls/edge={:.3e}",
            curve.name, aud.s1_trials, aud.qr_passes, aud.valid_2lp_edges, aud.muls_per_2lp_edge
        );
        vieta_json.push(format!(
            "    {{\"curve\":\"{}\",\"p\":{},\"lp_window\":{},\"s1_trials\":{},\"qr_passes\":{},\"valid_2lp_edges\":{},\"verified_on_curve\":{},\"muls_per_2lp_edge\":{:.1}}}",
            curve.name, aud.p, aud.lp_window, aud.s1_trials, aud.qr_passes, aud.valid_2lp_edges, aud.verified_on_curve, aud.muls_per_2lp_edge
        ));
    }

    let (beta_cop, beta_exist, obstructed) = verify_coppersmith_semaev_s3_bound();
    println!(
        "  Coppersmith S_3(e1,e2; xR) mod p (heuristic Jochemsz-May): beta_max={:.6} < beta_exist={:.6} (obstructed={})",
        beta_cop, beta_exist, obstructed
    );

    let json = format!(
        "{{\n  \"workers\": {},\n  \"alpha_4w_1t\": {:.6},\n  \"r2_4w_1t\": {:.6},\n  \"alpha_8w_std_1t\": {:.6},\n  \"r2_8w_std_1t\": {:.6},\n  \"alpha_8w_ml_1t\": {:.6},\n  \"r2_8w_ml_1t\": {:.6},\n  \"alpha_8w_ml_mt_all\": {:.6},\n  \"r2_8w_ml_mt_all\": {:.6},\n  \"alpha_8w_ml_mt_24_39\": {:.6},\n  \"r2_8w_ml_mt_24_39\": {:.6},\n  \"alpha_0lp\": {:.6},\n  \"r2_0lp\": {:.6},\n  \"coppersmith_s3\": {{\"beta_max\": {:.6}, \"beta_exist\": {:.6}, \"obstructed\": {}}},\n  \"cold_ladder\": [\n{}\n  ],\n  \"multitarget\": [\n{}\n  ],\n  \"vieta_pencil\": [\n{}\n  ]\n}}\n",
        workers,
        alpha_4w, r2_4w,
        alpha_8w_std, r2_8w_std,
        alpha_8w_1t, r2_8w_1t,
        alpha_8w_mt_all, r2_8w_mt_all,
        alpha_8w_mt_asymp, r2_8w_mt_asymp,
        alpha_0lp, r2_0lp,
        beta_cop, beta_exist, obstructed,
        json_rows.join(",\n"),
        mt_json.join(",\n"),
        vieta_json.join(",\n"),
    );
    fs::write(out_dir.join("results.json"), json).expect("write results.json");

    write_svg_chart(
        &out_dir.join("scaling_chart.svg"),
        &pts_0lp,
        &pts_4w,
        &pts_8w_std,
        &pts_8w_ml_1t,
        &pts_8w_ml_mt,
        &pts_rho,
        &pts_cube,
        alpha_0lp,
        alpha_4w,
        alpha_8w_1t,
        alpha_8w_mt_asymp,
        workers,
    );
    println!("\nWrote {} and {}", out_dir.join("results.json").display(), out_dir.join("scaling_chart.svg").display());
}
