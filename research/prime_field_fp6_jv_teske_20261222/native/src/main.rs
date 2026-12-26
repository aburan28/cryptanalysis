#![forbid(unsafe_code)]

mod curve;
mod field;
mod isogeny;
mod jv_sieve;
mod rho;

use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::Path;

use curve::{find_nonsquare, largest_prime_factor, Curve, Point};
use field::{Fp2, Fp6, Tower};
use isogeny::{
    bfs_to_weak, build_velu_chain, explore_weak_component, find_nonweak_curves_from_weak,
    is_jv_weak,
};
use jv_sieve::solve_jv_cold;
use rho::solve_cyclefree_pollard_rho;

fn xorshift64(state: &mut u64) -> u64 {
    let mut x = *state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    x
}

fn percentile_sorted(vals: &[usize], num: usize, den: usize) -> usize {
    if vals.is_empty() {
        return 0;
    }
    let idx = ((vals.len() - 1) * num) / den;
    vals[idx]
}

fn sample_ordinary_full2_fp6(t: &mut Tower, rng: &mut u64) -> (Curve, Fp6) {
    let q = t.fp6_size();
    let j1728 = t.fp6_from_i64(1728);
    loop {
        let idx = ((xorshift64(rng) as u128) % q) as u64;
        let lam = t.fp6_from_index(idx);
        if lam.is_zero() || lam == Fp6::ONE {
            continue;
        }
        if let Some(c) = Curve::from_legendre(t, lam) {
            let j = c.j_invariant(t);
            if !j.is_zero() && j != j1728 && c.has_full_two_torsion(t) {
                return (c, j);
            }
        }
    }
}

/// Enumerate ordinary full-2-torsion weak curves j_0 in F_{p^2} (seeded deterministically).
fn sample_weak_full2_roots(t: &mut Tower, count: usize, seed: u64) -> Vec<(Curve, Fp6, u64, u128, u128)> {
    let mut rng = seed.wrapping_add(0x1357_9bdf_2468_ace0);
    let p = t.p;
    let p2 = p * p;
    let j1728 = t.fp6_from_i64(1728);
    let mut seen_j = HashSet::new();
    let mut roots = Vec::new();
    let mut attempts = 0usize;
    while roots.len() < count && attempts < (p2 as usize) * 20 {
        attempts += 1;
        let idx = xorshift64(&mut rng) % p2;
        let a0 = idx % p;
        let a1 = idx / p;
        let j = Fp6::from_fp2(Fp2 { a0, a1 });
        if j.is_zero() || j == j1728 || seen_j.contains(&j) {
            continue;
        }
        if let Some(c) = Curve::from_j(t, j) {
            if c.has_full_two_torsion(t) {
                let (n2, q3, n6) = c.weil_order_from_fp2(t);
                // Ensure ordinary: trace t2 mod p != 0
                let p2_i = (p as i128) * (p as i128);
                let t2 = p2_i + 1 - n2 as i128;
                if t2.rem_euclid(p as i128) == 0 {
                    continue;
                }
                seen_j.insert(j);
                roots.push((c, j, n2, q3, n6));
            }
        }
    }
    roots
}

/// Pick a weak-class root with the largest odd prime trace-zero subgroup r (coprime to 2)
/// that also has at least one genuinely non-weak full-2-torsion curve (`d_walk >= 1`) in its
/// explicit Vélu 2-isogeny class.
fn best_weak_root_for_dlp(
    t: &mut Tower,
    bfs_cap: usize,
    seed: u64,
) -> (Curve, u64, u128, u128, u128, Vec<(Curve, usize)>) {
    let mut candidates = sample_weak_full2_roots(t, 64, seed);
    // Sort by largest odd prime factor r descending
    candidates.sort_by_key(|c| std::cmp::Reverse(largest_prime_factor(c.3)));
    for (c, _j, n2, q3, n6) in candidates {
        let r = largest_prime_factor(q3);
        if r.is_multiple_of(2) || r < 101 {
            continue;
        }
        let nonweak = find_nonweak_curves_from_weak(t, c, bfs_cap);
        if !nonweak.is_empty() {
            return (c, n2, q3, n6, r, nonweak);
        }
    }
    panic!("no suitable weak root with non-weak 2-isogeny neighbor found");
}

/// Find a point of exact prime order r on `c` with curve order `n6`.
fn find_generator_of_order(t: &mut Tower, c: &Curve, n6: u128, r: u128, seed: u64) -> Point {
    let h = n6 / r;
    let q = t.fp6_size();
    let mut rng = seed.wrapping_add(0xfeed_face_cafe_babe);
    loop {
        let idx = ((xorshift64(&mut rng) as u128) % q) as u64;
        let x = t.fp6_from_index(idx);
        let rhs = c.rhs(t, x);
        if let Some(y) = t.fp6_sqrt(rhs) {
            let p_raw = Point::Aff(x, y);
            let g = c.scalar_mul(t, h, p_raw);
            if g != Point::Inf && c.scalar_mul(t, r, g) == Point::Inf {
                return g;
            }
        }
    }
}

/// Given weak curve `e_w` with known order `n6` and prime subgroup order `r`, pick a
/// genuinely non-weak curve `e_start` (`d_walk >= 1`) from its explicit Vélu 2-isogeny class
/// (or `e_w` itself when `planted_d0 == true`), and construct `(g, q)` matching `e_start`.
fn build_dlp_instance_from_curve(
    t: &mut Tower,
    e_start: Curve,
    n6: u128,
    r: u128,
    seed: u64,
) -> (Curve, Point, Point, u128) {
    let g = find_generator_of_order(t, &e_start, n6, r, seed.wrapping_add(11));
    let mut rng = seed.wrapping_add(777);
    let x_secret = ((xorshift64(&mut rng) as u128) % (r - 2)) + 1;
    let q = e_start.scalar_mul(t, x_secret, g);
    (e_start, g, q, x_secret)
}

#[derive(Clone, Debug)]
struct CensusRow {
    p: u64,
    rand_samples: usize,
    rand_weak_hits: usize,
    rand_weak_frac: f64,
    weak_roots: usize,
    comp_vertices_total: usize,
    full2_vertices_total: usize,
    full2_gt4_count: usize,
    full2_gt4_frac: f64,
    d_min: usize,
    d_median: usize,
    d_p95: usize,
    d_max: usize,
    mean_walk_fpm_dge1: f64,
}

fn run_census() -> Vec<CensusRow> {
    let specs: [(u64, usize, usize, u64, u64); 4] = [
        (7, 500, 24, 100701, 200701),
        (11, 400, 32, 101101, 201101),
        (13, 300, 32, 101301, 201301),
        (17, 200, 24, 101701, 201701),
    ];
    let bfs_cap = 256usize;
    let mut rows = Vec::new();

    for (p, n_rand, n_roots, seed_rand, seed_roots) in specs {
        let mut t = Tower::new(p);
        let mut rng = seed_rand;
        let mut rand_hits = 0usize;
        for _ in 0..n_rand {
            let (_c, j) = sample_ordinary_full2_fp6(&mut t, &mut rng);
            if bfs_to_weak(&mut t, j, bfs_cap).is_some() {
                rand_hits += 1;
            }
        }

        let roots = sample_weak_full2_roots(&mut t, n_roots, seed_roots);
        let mut all_full2_dists = Vec::new();
        let mut comp_total = 0usize;
        let mut walk_fpms = Vec::new();
        for (_c, j_root, _n2, _q3, _n6) in &roots {
            let comp = explore_weak_component(&mut t, *j_root, bfs_cap);
            comp_total += comp.len();
            for (jv, d, full2) in comp {
                if full2 {
                    all_full2_dists.push(d);
                    if d >= 1 && walk_fpms.len() < 48 {
                        if let Some(cs) = Curve::from_j(&mut t, jv) {
                            t.reset_fpm();
                            if let Some((path, _)) = bfs_to_weak(&mut t, jv, bfs_cap) {
                                let _chain = build_velu_chain(&mut t, cs, &path);
                                walk_fpms.push(t.fpm);
                            }
                        }
                    }
                }
            }
        }
        all_full2_dists.sort();
        let full2_total = all_full2_dists.len();
        let gt4 = all_full2_dists.iter().filter(|&&d| d > 4).count();
        let mean_walk_fpm = if walk_fpms.is_empty() {
            0.0
        } else {
            walk_fpms.iter().sum::<u64>() as f64 / walk_fpms.len() as f64
        };
        let row = CensusRow {
            p,
            rand_samples: n_rand,
            rand_weak_hits: rand_hits,
            rand_weak_frac: rand_hits as f64 / n_rand as f64,
            weak_roots: roots.len(),
            comp_vertices_total: comp_total,
            full2_vertices_total: full2_total,
            full2_gt4_count: gt4,
            full2_gt4_frac: if full2_total == 0 {
                0.0
            } else {
                gt4 as f64 / full2_total as f64
            },
            d_min: all_full2_dists.first().copied().unwrap_or(0),
            d_median: percentile_sorted(&all_full2_dists, 1, 2),
            d_p95: percentile_sorted(&all_full2_dists, 95, 100),
            d_max: all_full2_dists.last().copied().unwrap_or(0),
            mean_walk_fpm_dge1: mean_walk_fpm,
        };
        eprintln!(
            "[census] p={p} rand={rand_hits}/{n_rand} ({:.4}) roots={} full2={} d=[{},{},{},{}] gt4={gt4} ({:.4}) walk_fpm={:.1}",
            row.rand_weak_frac,
            row.weak_roots,
            row.full2_vertices_total,
            row.d_min,
            row.d_median,
            row.d_p95,
            row.d_max,
            row.full2_gt4_frac,
            row.mean_walk_fpm_dge1,
        );
        rows.push(row);
    }
    rows
}

#[derive(Clone, Debug)]
struct BenchRow {
    arm: String,
    p: u64,
    instance_idx: usize,
    r: u128,
    d_walk: usize,
    walk_fpm: u64,
    sieve_fpm: u64,
    la_fpm: u64,
    jv_total_fpm: u64,
    rho_fpm: u64,
    jv_over_rho: f64,
    walk_over_sieve: f64,
    fb_size: usize,
    relations: usize,
    core_rows: usize,
    core_cols: usize,
    jv_verified: bool,
    rho_verified: bool,
    jv_wall_ns: u64,
    rho_wall_ns: u64,
}

fn run_bench() -> Vec<BenchRow> {
    let specs: [(u64, usize, u64, u64, u64); 3] = [
        (7, 6, 300701, 400701, 400702),
        (11, 6, 301101, 401101, 401102),
        (13, 6, 301301, 401301, 401302),
    ];
    let bfs_cap = 256usize;
    let mut rows = Vec::new();

    for (p, n_inst, seed_main, seed_aa_a, seed_aa_b) in specs {
        let mut t = Tower::new(p);
        let (e_w, _n2, _q3, n6, r, nonweak) =
            best_weak_root_for_dlp(&mut t, bfs_cap, 200000 + p * 100);
        let h = n6 / r;
        eprintln!(
            "[bench] p={p} selected weak curve with N6={n6} r={r} ({}b) h={h} nonweak_count={} d_range=[{},{}]",
            128 - r.leading_zeros(),
            nonweak.len(),
            nonweak.first().unwrap().1,
            nonweak.last().unwrap().1
        );

        // Main paired instances (all genuinely d_walk >= 1, stratified across available distances)
        for i in 0..n_inst {
            let pick = (i * nonweak.len()) / n_inst;
            let (e_cand, expected_d) = nonweak[pick];
            let s = seed_main + (i as u64) * 97;
            let (e_start, g, q, _x_sec) = build_dlp_instance_from_curve(&mut t, e_cand, n6, r, s);
            let jv = solve_jv_cold(&mut t, e_start, g, q, r, h, bfs_cap, s + 1000);
            let rh = solve_cyclefree_pollard_rho(&mut t, e_start, g, q, r, s + 2000);
            assert!(jv.d_walk >= 1 && jv.d_walk == expected_d);
            let row = BenchRow {
                arm: "main".to_string(),
                p,
                instance_idx: i,
                r,
                d_walk: jv.d_walk,
                walk_fpm: jv.walk_fpm,
                sieve_fpm: jv.sieve_fpm,
                la_fpm: jv.la_fpm,
                jv_total_fpm: jv.total_fpm,
                rho_fpm: rh.rho_fpm,
                jv_over_rho: jv.total_fpm as f64 / (rh.rho_fpm.max(1) as f64),
                walk_over_sieve: jv.walk_fpm as f64 / (jv.sieve_fpm.max(1) as f64),
                fb_size: jv.fb_size,
                relations: jv.relations_collected,
                core_rows: jv.core_rows,
                core_cols: jv.core_cols,
                jv_verified: jv.verified,
                rho_verified: rh.verified,
                jv_wall_ns: jv.wall_ns,
                rho_wall_ns: rh.wall_ns,
            };
            eprintln!(
                "[main] p={p} i={i} d={} walk={} sieve={} la={} jv={} rho={} ratio={:.2}x w/s={:.4} jv_ok={} rho_ok={}",
                row.d_walk, row.walk_fpm, row.sieve_fpm, row.la_fpm, row.jv_total_fpm, row.rho_fpm,
                row.jv_over_rho, row.walk_over_sieve, row.jv_verified, row.rho_verified
            );
            rows.push(row);
        }

        // Planted positive control (d_walk = 0)
        let (e_p, gp, qp, _xp) = build_dlp_instance_from_curve(&mut t, e_w, n6, r, 500001 + p);
        let jvp = solve_jv_cold(&mut t, e_p, gp, qp, r, h, bfs_cap, 500101 + p);
        let rhp = solve_cyclefree_pollard_rho(&mut t, e_p, gp, qp, r, 500201 + p);
        rows.push(BenchRow {
            arm: "planted_d0".to_string(),
            p,
            instance_idx: 0,
            r,
            d_walk: jvp.d_walk,
            walk_fpm: jvp.walk_fpm,
            sieve_fpm: jvp.sieve_fpm,
            la_fpm: jvp.la_fpm,
            jv_total_fpm: jvp.total_fpm,
            rho_fpm: rhp.rho_fpm,
            jv_over_rho: jvp.total_fpm as f64 / (rhp.rho_fpm.max(1) as f64),
            walk_over_sieve: jvp.walk_fpm as f64 / (jvp.sieve_fpm.max(1) as f64),
            fb_size: jvp.fb_size,
            relations: jvp.relations_collected,
            core_rows: jvp.core_rows,
            core_cols: jvp.core_cols,
            jv_verified: jvp.verified,
            rho_verified: rhp.verified,
            jv_wall_ns: jvp.wall_ns,
            rho_wall_ns: rhp.wall_ns,
        });

        // A/A replicate controls (two independent seeds on same non-weak curve & target)
        let (e_aa_curve, _) = nonweak[0];
        let (e_aa, gaa, qaa, _xaa) = build_dlp_instance_from_curve(&mut t, e_aa_curve, n6, r, seed_aa_a);
        let jv_a = solve_jv_cold(&mut t, e_aa, gaa, qaa, r, h, bfs_cap, seed_aa_a + 10);
        let rh_a = solve_cyclefree_pollard_rho(&mut t, e_aa, gaa, qaa, r, seed_aa_a + 20);
        let jv_b = solve_jv_cold(&mut t, e_aa, gaa, qaa, r, h, bfs_cap, seed_aa_b + 10);
        let rh_b = solve_cyclefree_pollard_rho(&mut t, e_aa, gaa, qaa, r, seed_aa_b + 20);
        for (label, jvr, rhr) in [("aa_a", jv_a, rh_a), ("aa_b", jv_b, rh_b)] {
            rows.push(BenchRow {
                arm: label.to_string(),
                p,
                instance_idx: 0,
                r,
                d_walk: jvr.d_walk,
                walk_fpm: jvr.walk_fpm,
                sieve_fpm: jvr.sieve_fpm,
                la_fpm: jvr.la_fpm,
                jv_total_fpm: jvr.total_fpm,
                rho_fpm: rhr.rho_fpm,
                jv_over_rho: jvr.total_fpm as f64 / (rhr.rho_fpm.max(1) as f64),
                walk_over_sieve: jvr.walk_fpm as f64 / (jvr.sieve_fpm.max(1) as f64),
                fb_size: jvr.fb_size,
                relations: jvr.relations_collected,
                core_rows: jvr.core_rows,
                core_cols: jvr.core_cols,
                jv_verified: jvr.verified,
                rho_verified: rhr.verified,
                jv_wall_ns: jvr.wall_ns,
                rho_wall_ns: rhr.wall_ns,
            });
        }
    }
    rows
}

fn write_outputs(out_dir: &Path, census: &[CensusRow], bench: &[BenchRow]) {
    fs::create_dir_all(out_dir).expect("create out_dir");

    // census.json
    let mut cj = String::from("[\n");
    for (i, c) in census.iter().enumerate() {
        let comma = if i + 1 < census.len() { "," } else { "" };
        cj.push_str(&format!(
            "  {{\"p\":{},\"rand_samples\":{},\"rand_weak_hits\":{},\"rand_weak_frac\":{:.6},\"weak_roots\":{},\"comp_vertices_total\":{},\"full2_vertices_total\":{},\"full2_gt4_count\":{},\"full2_gt4_frac\":{:.6},\"d_min\":{},\"d_median\":{},\"d_p95\":{},\"d_max\":{},\"mean_walk_fpm_dge1\":{:.2}}}{comma}\n",
            c.p, c.rand_samples, c.rand_weak_hits, c.rand_weak_frac,
            c.weak_roots, c.comp_vertices_total, c.full2_vertices_total,
            c.full2_gt4_count, c.full2_gt4_frac,
            c.d_min, c.d_median, c.d_p95, c.d_max, c.mean_walk_fpm_dge1
        ));
    }
    cj.push_str("]\n");
    fs::write(out_dir.join("census.json"), cj).unwrap();

    // bench.json
    let mut bj = String::from("[\n");
    for (i, b) in bench.iter().enumerate() {
        let comma = if i + 1 < bench.len() { "," } else { "" };
        bj.push_str(&format!(
            "  {{\"arm\":\"{}\",\"p\":{},\"instance_idx\":{},\"r\":{},\"d_walk\":{},\"walk_fpm\":{},\"sieve_fpm\":{},\"la_fpm\":{},\"jv_total_fpm\":{},\"rho_fpm\":{},\"jv_over_rho\":{:.6},\"walk_over_sieve\":{:.6},\"fb_size\":{},\"relations\":{},\"core_rows\":{},\"core_cols\":{},\"jv_verified\":{},\"rho_verified\":{},\"jv_wall_ns\":{},\"rho_wall_ns\":{}}}{comma}\n",
            b.arm, b.p, b.instance_idx, b.r, b.d_walk,
            b.walk_fpm, b.sieve_fpm, b.la_fpm, b.jv_total_fpm, b.rho_fpm,
            b.jv_over_rho, b.walk_over_sieve, b.fb_size, b.relations,
            b.core_rows, b.core_cols, b.jv_verified, b.rho_verified,
            b.jv_wall_ns, b.rho_wall_ns
        ));
    }
    bj.push_str("]\n");
    fs::write(out_dir.join("bench.json"), bj).unwrap();

    // results.csv
    let mut csv = String::from("arm,p,instance_idx,r,d_walk,walk_fpm,sieve_fpm,la_fpm,jv_total_fpm,rho_fpm,jv_over_rho,walk_over_sieve,fb_size,relations,core_rows,core_cols,jv_verified,rho_verified,jv_wall_ns,rho_wall_ns\n");
    for b in bench {
        csv.push_str(&format!(
            "{},{},{},{},{},{},{},{},{},{},{:.6},{:.6},{},{},{},{},{},{},{},{}\n",
            b.arm, b.p, b.instance_idx, b.r, b.d_walk,
            b.walk_fpm, b.sieve_fpm, b.la_fpm, b.jv_total_fpm, b.rho_fpm,
            b.jv_over_rho, b.walk_over_sieve, b.fb_size, b.relations,
            b.core_rows, b.core_cols, b.jv_verified, b.rho_verified,
            b.jv_wall_ns, b.rho_wall_ns
        ));
    }
    fs::write(out_dir.join("results.csv"), csv).unwrap();

    // summary.json (with falsifier check)
    let total_full2: usize = census.iter().map(|c| c.full2_vertices_total).sum();
    let total_gt4: usize = census.iter().map(|c| c.full2_gt4_count).sum();
    let frac_gt4 = if total_full2 == 0 {
        0.0
    } else {
        total_gt4 as f64 / total_full2 as f64
    };
    let main_rows: Vec<&BenchRow> = bench.iter().filter(|b| b.arm == "main").collect();
    let all_verified = bench.iter().all(|b| b.jv_verified && b.rho_verified);
    let mean_walk_over_sieve = if main_rows.is_empty() {
        0.0
    } else {
        main_rows.iter().map(|b| b.walk_over_sieve).sum::<f64>() / main_rows.len() as f64
    };
    let mut jv_beats_rho_pge11 = false;
    let mut per_p_json = String::new();
    for (idx, p) in [7u64, 11, 13].iter().enumerate() {
        let pr: Vec<&&BenchRow> = main_rows.iter().filter(|b| b.p == *p).collect();
        let mean_jv = pr.iter().map(|b| b.jv_total_fpm as f64).sum::<f64>() / pr.len().max(1) as f64;
        let mean_rho = pr.iter().map(|b| b.rho_fpm as f64).sum::<f64>() / pr.len().max(1) as f64;
        let mean_w = pr.iter().map(|b| b.walk_fpm as f64).sum::<f64>() / pr.len().max(1) as f64;
        let mean_s = pr.iter().map(|b| b.sieve_fpm as f64).sum::<f64>() / pr.len().max(1) as f64;
        let mean_l = pr.iter().map(|b| b.la_fpm as f64).sum::<f64>() / pr.len().max(1) as f64;
        let ratio = mean_jv / mean_rho.max(1.0);
        if *p >= 11 && mean_jv < mean_rho {
            jv_beats_rho_pge11 = true;
        }
        let comma = if idx + 1 < 3 { "," } else { "" };
        per_p_json.push_str(&format!(
            "    \"{}\": {{\"n\":{},\"mean_walk_fpm\":{:.2},\"mean_sieve_fpm\":{:.2},\"mean_la_fpm\":{:.2},\"mean_jv_total_fpm\":{:.2},\"mean_rho_fpm\":{:.2},\"jv_over_rho\":{:.6}}}{comma}\n",
            p, pr.len(), mean_w, mean_s, mean_l, mean_jv, mean_rho, ratio
        ));
    }
    let teske_dist_triggered = frac_gt4 >= 0.10;
    let teske_cost_triggered = mean_walk_over_sieve > 0.10;
    let falsifier_triggered = teske_dist_triggered || teske_cost_triggered || jv_beats_rho_pge11;
    let summary = format!(
        "{{\n  \"experiment_id\": \"FP6-JV-WALK-AND-TESKE-20261222\",\n  \"all_verified\": {},\n  \"total_full2_weak_class\": {},\n  \"total_full2_d_gt4\": {},\n  \"frac_d_gt4\": {:.6},\n  \"mean_walk_over_sieve\": {:.6},\n  \"teske_dist_triggered\": {},\n  \"teske_cost_triggered\": {},\n  \"jv_beats_rho_pge11\": {},\n  \"falsifier_triggered\": {},\n  \"per_prime_main\": {{\n{}  }}\n}}\n",
        all_verified, total_full2, total_gt4, frac_gt4, mean_walk_over_sieve,
        teske_dist_triggered, teske_cost_triggered, jv_beats_rho_pge11, falsifier_triggered,
        per_p_json
    );
    fs::write(out_dir.join("summary.json"), summary).unwrap();
    let _ = find_nonsquare;
    let _ = is_jv_weak;
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut mode = "all".to_string();
    let mut out_dir = "data".to_string();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--mode" => {
                i += 1;
                mode = args[i].clone();
            }
            "--out-dir" => {
                i += 1;
                out_dir = args[i].clone();
            }
            _ => {}
        }
        i += 1;
    }
    let census = if mode == "all" || mode == "census" {
        run_census()
    } else {
        vec![]
    };
    let bench = if mode == "all" || mode == "bench" {
        run_bench()
    } else {
        vec![]
    };
    write_outputs(Path::new(&out_dir), &census, &bench);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::isogeny::{phi2_eval, two_isogeny_neighbors, Velu2};

    #[test]
    fn test_tower_field_inverses_and_sqrt() {
        for p in [7u64, 11, 13, 17] {
            let mut t = Tower::new(p);
            for idx in [1u64, 7, 42, p * p + 3, p * p * p + 5] {
                let a = t.fp6_from_index(idx);
                let inv = t.fp6_inv(a).unwrap();
                assert_eq!(t.fp6_mul(a, inv), Fp6::ONE);
                let sq = t.fp6_sqr(a);
                let rt = t.fp6_sqrt(sq).unwrap();
                assert_eq!(t.fp6_sqr(rt), sq);
            }
        }
    }

    #[test]
    fn test_phi2_matches_velu_and_homomorphism() {
        let mut t = Tower::new(11);
        let mut rng = 12345u64;
        let (c, j) = sample_ordinary_full2_fp6(&mut t, &mut rng);
        let roots = c.two_torsion_roots(&mut t);
        assert_eq!(roots.len(), 3);
        let nbrs = two_isogeny_neighbors(&mut t, j);
        assert!(!nbrs.is_empty());

        let iso = Velu2::from_kernel(&mut t, &c, roots[0]);
        let j_prime = iso.codomain.j_invariant(&mut t);
        assert_eq!(phi2_eval(&mut t, j, j_prime), Fp6::ZERO);
        assert_eq!(phi2_eval(&mut t, j_prime, j), Fp6::ZERO);
        assert!(nbrs.contains(&j_prime));

        // Verify homomorphism phi(P + Q) == phi(P) + phi(Q)
        let mut pts = Vec::new();
        let mut idx = 1u64;
        while pts.len() < 2 {
            let x = t.fp6_from_index(idx);
            idx += 17;
            let rhs = c.rhs(&mut t, x);
            if let Some(y) = t.fp6_sqrt(rhs) {
                pts.push(Point::Aff(x, y));
            }
        }
        let p1 = pts[0];
        let p2 = pts[1];
        let sum = c.add(&mut t, p1, p2);
        let ip1 = iso.eval(&mut t, p1);
        let ip2 = iso.eval(&mut t, p2);
        let isum = iso.eval(&mut t, sum);
        assert!(iso.codomain.is_on_curve(&mut t, ip1));
        assert!(iso.codomain.is_on_curve(&mut t, ip2));
        assert_eq!(isum, iso.codomain.add(&mut t, ip1, ip2));
    }

    #[test]
    fn test_jv_and_rho_exact_recovery_p7() {
        let mut t = Tower::new(7);
        let (_e_w, _n2, _q3, n6, r, nonweak) = best_weak_root_for_dlp(&mut t, 256, 200700);
        let h = n6 / r;
        let (e_start, g, q, x_sec) =
            build_dlp_instance_from_curve(&mut t, nonweak[0].0, n6, r, 300701);
        let jv = solve_jv_cold(&mut t, e_start, g, q, r, h, 256, 301701);
        let rh = solve_cyclefree_pollard_rho(&mut t, e_start, g, q, r, 302701);
        assert!(jv.d_walk >= 1);
        assert!(jv.verified, "JV failed to recover DLP at p=7");
        assert_eq!(jv.recovered_x, Some(x_sec));
        assert!(rh.verified, "Rho failed to recover DLP at p=7");
        assert_eq!(rh.recovered_x, Some(x_sec));
    }
}
