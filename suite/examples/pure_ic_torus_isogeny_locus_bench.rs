//! Paired 10-Replicate Audit of Non-Interval Pure Algebraic Loci on Strictly Ordinary Curves:
//! - Arm A: Contiguous Interval Locus `x in [x_0, x_0 + W)`
//! - Arm B: Multiplicative Subgroup Locus `x^d == 1 (mod p)` (`d | p - 1`)
//! - Arm C: Rational Vélu 2-Isogeny Pullback Locus `x(phi(P)) in [0, W')`
//!
//! Measures (1) exact exhaustive `S_3` signed pair-sumset expansion ratio `c(L)`, and
//! (2) paired 10-rep cold 2-LP pure-IC probes, hits/probe, `S_3` ops, and total algebraic
//! ops (including membership testing), emitting `results.json` and programmatic `locus_chart.svg`.

use cryptanalysis_suite::cryptanalysis::pure_ic_cuberoot_2lp_ilp::SplitMix64;
use cryptanalysis_suite::cryptanalysis::pure_ic_torus_isogeny_locus::{
    audit_sumset_expansion, best_subgroup_order, enumerate_locus_points,
    solve_cold_2lp_with_locus, LocusKind, Ordinary2IsoCurve,
};
use std::fs;
use std::path::Path;

fn median(mut vals: Vec<f64>) -> f64 {
    vals.sort_by(|a, b| a.total_cmp(b));
    let n = vals.len();
    if n % 2 == 1 {
        vals[n / 2]
    } else {
        0.5 * (vals[n / 2 - 1] + vals[n / 2])
    }
}

/// Binary-search `param` so `enumerate_locus_points(iso, kind, param, x_excl).len()` matches `target_sz`.
fn match_locus_param(
    iso: &Ordinary2IsoCurve,
    kind: LocusKind,
    target_sz: usize,
    x_excl: u64,
) -> (u64, usize) {
    let mut lo = 10u64;
    let mut hi = (target_sz as u64 * 8).min(iso.curve.p - x_excl - 1);
    let mut best_p = lo;
    let mut best_sz = 0usize;
    let mut best_diff = usize::MAX;
    for _ in 0..24 {
        let mid = (lo + hi) / 2;
        let sz = enumerate_locus_points(iso, kind, mid, x_excl).len();
        let diff = sz.abs_diff(target_sz);
        if diff < best_diff {
            best_diff = diff;
            best_p = mid;
            best_sz = sz;
        }
        if sz < target_sz {
            lo = mid + 1;
        } else if sz > target_sz {
            hi = mid.saturating_sub(1).max(lo);
        } else {
            break;
        }
    }
    (best_p, best_sz)
}

fn main() {
    let out_dir = Path::new("research/pure_ic_torus_isogeny_locus_20261225");
    fs::create_dir_all(out_dir).expect("create output dir");

    // Primes with smooth (p - 1) so exact multiplicative subgroups H_d of size ~0.35*sqrt(n) exist.
    let primes: &[(&str, u64)] = &[
        ("ord2iso_L14", 16381),   // p-1 = 2^2 * 3^2 * 5 * 7 * 13
        ("ord2iso_L16", 65521),   // p-1 = 2^4 * 3^2 * 5 * 7 * 13
        ("ord2iso_L18", 261601),  // p-1 divisible by 240
        ("ord2iso_L20", 1047841), // p-1 divisible by 240
    ];

    let mut sumset_json = Vec::new();
    let mut solve_json = Vec::new();
    let mut svg_bars: Vec<(String, f64, f64, f64, f64, f64, f64)> = Vec::new();

    for &(name, p) in primes {
        let iso = Ordinary2IsoCurve::discover_certified(name, p)
            .unwrap_or_else(|e| panic!("failed to certify {name} (p={p}): {e}"));
        let n = iso.curve.order_n;
        let bits = 64 - p.leading_zeros();
        let fb_size = if bits <= 14 { 6usize } else { 8usize };
        let x_excl = 60u64;

        // Target subgroup order d | (p-1) so |B| + |L_sub| < 0.40 * sqrt(n) (< 0.45 * sqrt(n) gate)
        let target_d = (1.05 * (n as f64).sqrt()) as u64;
        let max_d = (1.28 * (n as f64).sqrt()) as u64;
        let d_sub = best_subgroup_order(p, target_d, max_d);
        let pts_sub = enumerate_locus_points(&iso, LocusKind::MultSubgroup, d_sub, x_excl);
        let target_sz = pts_sub.len();

        let (w_int, sz_int) = match_locus_param(&iso, LocusKind::Interval, target_sz, x_excl);
        let pts_int = enumerate_locus_points(&iso, LocusKind::Interval, w_int, x_excl);

        let (w_iso, sz_iso) =
            match_locus_param(&iso, LocusKind::Velu2IsoPullback, target_sz, x_excl);
        let pts_iso = enumerate_locus_points(&iso, LocusKind::Velu2IsoPullback, w_iso, x_excl);

        println!(
            "\n=== {} ({}b, p={}, n={}, j={}, |L_int|={}, |L_sub|={} [d={}], |L_iso|={}) ===",
            name, bits, p, n, iso.curve.j_inv, sz_int, target_sz, d_sub, sz_iso
        );

        // Experiment 1: Exact S_3 signed pair-sumset expansion ratio c(L) (14..18b)
        if bits <= 18 {
            for (kind, pts) in [
                (LocusKind::Interval, &pts_int),
                (LocusKind::MultSubgroup, &pts_sub),
                (LocusKind::Velu2IsoPullback, &pts_iso),
            ] {
                let aud = audit_sumset_expansion(&iso, kind, pts);
                println!(
                    "  Sumset {:18} | |L|={:3} | distinct_x={:5} / exp={:7.1} | c(L)={:.5}",
                    kind.label(),
                    aud.locus_size,
                    aud.distinct_sum_x,
                    aud.expected_random_x,
                    aud.expansion_ratio
                );
                sumset_json.push(format!(
                    "    {{\"curve\":\"{}\",\"bits\":{},\"locus\":\"{}\",\"locus_size\":{},\"distinct_sum_x\":{},\"expected_random_x\":{:.2},\"expansion_ratio\":{:.6}}}",
                    name, bits, kind.label(), aud.locus_size, aud.distinct_sum_x, aud.expected_random_x, aud.expansion_ratio
                ));
            }
        }

        // Experiment 2: Paired 10-rep cold 2-LP pure-IC solves
        let reps = 10usize;
        let mut rng = SplitMix64::new(0x7090_2026 ^ p);
        let mut arm_stats: [(f64, f64); 3] = [(0.0, 0.0); 3];
        let configs = [
            (LocusKind::Interval, w_int, sz_int),
            (LocusKind::MultSubgroup, d_sub, target_sz),
            (LocusKind::Velu2IsoPullback, w_iso, sz_iso),
        ];

        let mut probes_by_arm: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        let mut s3_muls_by_arm: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        let mut tot_muls_by_arm: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];

        for rep in 0..reps {
            let secret_x = 1 + rng.next_range(n - 1);
            let q = iso.curve.mul(iso.curve.gen_g, secret_x);
            let seed = 0x5EED_2150_0000 ^ (p << 8) ^ (rep as u64);
            for (idx, &(kind, param, sz)) in configs.iter().enumerate() {
                let r = solve_cold_2lp_with_locus(&iso, q, fb_size, kind, param, sz, seed)
                    .expect("paired locus solve");
                assert!(r.verified && r.recovered_x == secret_x);
                let m_s3 = r.ops_s3_only.total_mul_equiv(bits) as f64;
                let m_tot = m_s3 + (r.ops_algebraic_membership.muls as f64);
                probes_by_arm[idx].push(r.probes as f64);
                s3_muls_by_arm[idx].push(m_s3);
                tot_muls_by_arm[idx].push(m_tot);
            }
        }

        let base_probes = median(probes_by_arm[0].clone());
        let base_tot = median(tot_muls_by_arm[0].clone());
        for (idx, &(kind, param, sz)) in configs.iter().enumerate() {
            let med_p = median(probes_by_arm[idx].clone());
            let med_s3 = median(s3_muls_by_arm[idx].clone());
            let med_tot = median(tot_muls_by_arm[idx].clone());
            let p_ratio = med_p / base_probes;
            let m_ratio = med_tot / base_tot;
            arm_stats[idx] = (p_ratio, m_ratio);
            println!(
                "  Solve  {:18} | med_probes={:8.0} ({:.3}x) | med_s3_muls={:.3e} | med_tot_muls={:.3e} ({:.3}x) | 10/10 ok",
                kind.label(),
                med_p,
                p_ratio,
                med_s3,
                med_tot,
                m_ratio
            );
            solve_json.push(format!(
                "    {{\"curve\":\"{}\",\"bits\":{},\"p\":{},\"n\":{},\"reps\":{},\"locus\":\"{}\",\"param\":{},\"locus_size\":{},\"med_probes\":{:.1},\"probe_ratio_vs_interval\":{:.4},\"med_s3_muls\":{:.1},\"med_total_muls\":{:.1},\"total_mul_ratio_vs_interval\":{:.4}}}",
                name, bits, p, n, reps, kind.label(), param, sz, med_p, p_ratio, med_s3, med_tot, m_ratio
            ));
        }
        svg_bars.push((
            name.to_string(),
            arm_stats[0].0,
            arm_stats[1].0,
            arm_stats[2].0,
            arm_stats[0].1,
            arm_stats[1].1,
            arm_stats[2].1,
        ));
    }

    let json = format!(
        "{{\n  \"sumset_audits\": [\n{}\n  ],\n  \"paired_solves\": [\n{}\n  ]\n}}\n",
        sumset_json.join(",\n"),
        solve_json.join(",\n"),
    );
    fs::write(out_dir.join("results.json"), json).expect("write results.json");

    // Generate programmatic SVG comparing probe ratio & total algebraic mul ratio vs Interval
    let mut bar_elems = String::new();
    let max_val = svg_bars
        .iter()
        .map(|b| b.5.max(b.6).max(b.2).max(b.3))
        .fold(3.0f64, f64::max)
        .ceil();
    let y_of = |v: f64| -> f64 { 400.0 - (v / max_val) * 290.0 };
    for (idx, b) in svg_bars.iter().enumerate() {
        let gx = 120.0 + (idx as f64) * 180.0;
        let items = [
            (b.2, "#38bdf8", 0.0),
            (b.3, "#a855f7", 30.0),
            (b.5, "#f97316", 70.0),
            (b.6, "#22c55e", 100.0),
        ];
        for (val, color, dx) in items {
            let y = y_of(val);
            let h = 400.0 - y;
            bar_elems.push_str(&format!(
                "  <rect x=\"{:.1}\" y=\"{:.1}\" width=\"24\" height=\"{:.1}\" fill=\"{}\" rx=\"2\"/>\n  <text x=\"{:.1}\" y=\"{:.1}\" fill=\"#e2e8f0\" font-size=\"9.5\" text-anchor=\"middle\">{:.2}x</text>\n",
                gx + dx, y, h, color, gx + dx + 12.0, y - 5.0, val
            ));
        }
        bar_elems.push_str(&format!(
            "  <text x=\"{:.1}\" y=\"422\" fill=\"#cbd5e1\" font-size=\"11\" text-anchor=\"middle\">{}</text>\n",
            gx + 62.0,
            b.0
        ));
    }
    let y1 = y_of(1.0);
    let svg = format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 860 490" font-family="system-ui, -apple-system, sans-serif">
  <rect width="860" height="490" fill="#0f172a" rx="10"/>
  <text x="430" y="34" fill="#f8fafc" font-size="16" font-weight="700" text-anchor="middle">Structured Algebraic Loci vs Interval Locus (10-Rep Paired Medians, Ratio to Interval = 1.00x)</text>
  <text x="430" y="54" fill="#94a3b8" font-size="12" text-anchor="middle">Multiplicative Subgroup (x^d = 1) &amp; Vélu 2-Isogeny Pullback — Probes (Combinatorial) vs Total Algebraic F_p-Muls</text>
  <rect x="80" y="85" width="730" height="315" fill="#1e293b" stroke="#334155"/>
  <line x1="80" y1="{y1:.1}" x2="810" y2="{y1:.1}" stroke="#94a3b8" stroke-dasharray="5,4" stroke-width="1.5"/>
  <text x="72" y="{y1:.1}" fill="#cbd5e1" font-size="11" text-anchor="end">1.0x</text>
{bar_elems}
  <g transform="translate(105, 442)">
    <rect x="0" y="0" width="12" height="12" fill="#38bdf8"/><text x="18" y="10" fill="#f8fafc" font-size="11">Subgroup Probes</text>
    <rect x="150" y="0" width="12" height="12" fill="#a855f7"/><text x="168" y="10" fill="#f8fafc" font-size="11">Vélu 2-Iso Probes</text>
    <rect x="310" y="0" width="12" height="12" fill="#f97316"/><text x="328" y="10" fill="#f8fafc" font-size="11">Subgroup Total Muls</text>
    <rect x="485" y="0" width="12" height="12" fill="#22c55e"/><text x="503" y="10" fill="#f8fafc" font-size="11">Vélu 2-Iso Total Muls</text>
  </g>
</svg>
"##
    );
    fs::write(out_dir.join("locus_chart.svg"), svg).expect("write locus_chart.svg");
    println!(
        "\nWrote {} and {}",
        out_dir.join("results.json").display(),
        out_dir.join("locus_chart.svg").display()
    );
}
