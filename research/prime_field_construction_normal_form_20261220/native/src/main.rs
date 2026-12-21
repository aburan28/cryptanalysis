#![forbid(unsafe_code)]

use constr_nf::*;
use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::time::Instant;

const ROOT_SEED: u64 = 2026122002;
const SEEDS_PER_CONSTRUCTION: usize = 10;

struct PrimeSpec {
    p: u64,
    m: usize,
}

const SPECS: [PrimeSpec; 2] = [
    PrimeSpec { p: 12289, m: 48 },
    PrimeSpec { p: 65537, m: 64 },
];

struct SeedRun {
    nf_hash: u64,
    aut_order: usize,
    on_curve_natural: usize,
    yield_res: YieldResult,
}

fn run_otto_arm(arm: &str, p: u64) {
    let m = match p {
        12289 => 48usize,
        65537 => 64usize,
        _ => panic!("unsupported prime {p}"),
    };
    let seed_str = env::var("OTTO_SEED").unwrap_or_else(|_| "1".to_string());
    let seed: u64 = seed_str.parse().expect("OTTO_SEED must be u64");
    let metrics_path = env::var("OTTO_METRICS").expect("OTTO_METRICS env var required");

    let inv = build_inv_table(p);
    let curve = select_canonical_curve(p);
    let kummer = build_kummer(p, m);
    let (nf_kummer, _) = normal_form_pgl2(p, &kummer, &inv);

    // Fixed matched B matching the full protocol (20 at 12289, 26 at 65537 — safe <= min natural on-curve).
    let target_b = match p {
        12289 => 18usize,
        65537 => 24usize,
        _ => unreachable!(),
    };
    let mut rng = SplitMix64::new(ROOT_SEED ^ (p << 20) ^ (seed.wrapping_mul(0x9e37_79b9)));

    let (fb_points, kummer_orbit_match, neg_closed) = match arm {
        "random" | "aa_random" => (build_random_on_curve_fb(&curve, target_b, &mut rng), 0u64, 1u64),
        "interval" => {
            let xs = build_interval(m);
            let on_x = on_curve_x_coords(&curve, &xs);
            (lift_negation_closed(&curve, &on_x, target_b), 0u64, 1u64)
        }
        "shifted_interval" => {
            let mut chosen = None;
            for _ in 0..1000 {
                let shift = 1 + rng.gen_range(p - 1);
                let xs = build_shifted_interval(p, m, shift);
                let on_x = on_curve_x_coords(&curve, &xs);
                if on_x.len() >= target_b {
                    chosen = Some(lift_negation_closed(&curve, &on_x, target_b));
                    break;
                }
            }
            (chosen.expect("shifted_interval found"), 0u64, 1u64)
        }
        "kummer" => {
            let on_x = on_curve_x_coords(&curve, &kummer);
            (lift_negation_closed(&curve, &on_x, target_b), 1u64, 1u64)
        }
        "kummer_coset" => {
            let mut chosen = None;
            let mut orbit_ok = 0u64;
            for _ in 0..1000 {
                let c = 1 + rng.gen_range(p - 1);
                let xs = build_kummer_coset(p, &kummer, c);
                let on_x = on_curve_x_coords(&curve, &xs);
                if on_x.len() >= target_b {
                    let (nf, _) = normal_form_pgl2(p, &xs, &inv);
                    orbit_ok = u64::from(nf == nf_kummer);
                    chosen = Some(lift_negation_closed(&curve, &on_x, target_b));
                    break;
                }
            }
            (chosen.expect("kummer_coset found"), orbit_ok, 1u64)
        }
        "mobius_kummer" => {
            let mut chosen = None;
            let mut orbit_ok = 0u64;
            for _ in 0..1000 {
                let (xs, _) = build_mobius_kummer(p, &kummer, &mut rng, &inv);
                let on_x = on_curve_x_coords(&curve, &xs);
                if on_x.len() >= target_b {
                    let (nf, _) = normal_form_pgl2(p, &xs, &inv);
                    orbit_ok = u64::from(nf == nf_kummer);
                    chosen = Some(lift_negation_closed(&curve, &on_x, target_b));
                    break;
                }
            }
            (chosen.expect("mobius_kummer found"), orbit_ok, 1u64)
        }
        "dickson" => {
            let xs = build_dickson(p, m, &inv);
            let on_x = on_curve_x_coords(&curve, &xs);
            (lift_negation_closed(&curve, &on_x, target_b), 0u64, 1u64)
        }
        "split_graph" => {
            let x_start = rng.gen_range(p);
            (build_split_graph_fb(&curve, target_b, x_start), 0u64, 0u64)
        }
        _ => panic!("unknown arm {arm}"),
    };

    let yr = compute_arity3_yield(&curve, &fb_points, &inv);
    let json = format!(
        "{{\n  \"yield_ppm\": {},\n  \"covered_count\": {},\n  \"group_adds\": {},\n  \"field_muls\": {},\n  \"field_invs\": {},\n  \"kummer_orbit_match\": {},\n  \"neg_closed\": {},\n  \"integrity_violations\": {}\n}}\n",
        yr.yield_ppm,
        yr.covered_count,
        yr.costs.group_adds,
        yr.costs.field_muls,
        yr.costs.field_invs,
        kummer_orbit_match,
        neg_closed,
        yr.integrity_violations
    );
    fs::write(&metrics_path, json).expect("write OTTO_METRICS");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() >= 2 && args[1] == "--otto-arm" {
        let arm = &args[2];
        let p: u64 = args[3].parse().expect("prime u64");
        run_otto_arm(arm, p);
        return;
    }

    let out_path = if args.len() >= 3 && args[1] == "--out" {
        args[2].clone()
    } else {
        "../results-summary.json".to_string()
    };

    let t0 = Instant::now();
    let mut prime_blocks = Vec::new();
    let mut total_integrity_violations = 0u64;
    let mut any_falsifier_p12289 = false;
    let mut any_falsifier_p65537 = false;

    for spec in &SPECS {
        let p = spec.p;
        let m = spec.m;
        let inv = build_inv_table(p);
        let curve = select_canonical_curve(p);

        // 1. Build ambient x-sets for all 6 negation-closed structured constructions + random.
        let mut rng = SplitMix64::new(ROOT_SEED ^ (p << 16));
        let interval_xs = build_interval(m);
        let kummer_xs = build_kummer(p, m);
        let dickson_xs = build_dickson(p, m, &inv);

        let mut shifted_sets = Vec::with_capacity(SEEDS_PER_CONSTRUCTION);
        for _ in 0..SEEDS_PER_CONSTRUCTION {
            let c0 = 1 + rng.gen_range(p - 1);
            shifted_sets.push(build_shifted_interval(p, m, c0));
        }

        let mut coset_sets = Vec::with_capacity(SEEDS_PER_CONSTRUCTION);
        for _ in 0..SEEDS_PER_CONSTRUCTION {
            let c = 1 + rng.gen_range(p - 1);
            coset_sets.push(build_kummer_coset(p, &kummer_xs, c));
        }

        let mut mobius_sets = Vec::with_capacity(SEEDS_PER_CONSTRUCTION);
        for _ in 0..SEEDS_PER_CONSTRUCTION {
            let (xs, _mat) = build_mobius_kummer(p, &kummer_xs, &mut rng, &inv);
            mobius_sets.push(xs);
        }

        let mut random_ambient_sets = Vec::with_capacity(SEEDS_PER_CONSTRUCTION);
        for _ in 0..SEEDS_PER_CONSTRUCTION {
            random_ambient_sets.push(build_random_x_set(p, m, &mut rng));
        }

        // 2. Determine matched on-curve size B = min |S cap E_x| across the 6 structured negation-closed families.
        let mut min_on_curve = on_curve_x_coords(&curve, &interval_xs).len();
        min_on_curve = min_on_curve.min(on_curve_x_coords(&curve, &kummer_xs).len());
        min_on_curve = min_on_curve.min(on_curve_x_coords(&curve, &dickson_xs).len());
        for s in shifted_sets
            .iter()
            .chain(coset_sets.iter())
            .chain(mobius_sets.iter())
        {
            min_on_curve = min_on_curve.min(on_curve_x_coords(&curve, s).len());
        }
        let target_b = min_on_curve;

        // 3. Compute exact PGL_2(F_p) normal forms and exact arity-3 yields.
        let eval_neg_closed = |xs: &[u64]| -> SeedRun {
            let (nf, aut_order) = normal_form_pgl2(p, xs, &inv);
            let nf_hash = nf_fingerprint(&nf);
            let on_x = on_curve_x_coords(&curve, xs);
            let fb = lift_negation_closed(&curve, &on_x, target_b);
            let yield_res = compute_arity3_yield(&curve, &fb, &inv);
            SeedRun {
                nf_hash,
                aut_order,
                on_curve_natural: on_x.len(),
                yield_res,
            }
        };

        let run_interval = vec![eval_neg_closed(&interval_xs)];
        let run_shifted: Vec<SeedRun> = shifted_sets.iter().map(|s| eval_neg_closed(s)).collect();
        let run_kummer = vec![eval_neg_closed(&kummer_xs)];
        let run_coset: Vec<SeedRun> = coset_sets.iter().map(|s| eval_neg_closed(s)).collect();
        let run_mobius: Vec<SeedRun> = mobius_sets.iter().map(|s| eval_neg_closed(s)).collect();
        let run_dickson = vec![eval_neg_closed(&dickson_xs)];

        // Split-graph (10 seeds, one-sided y <= (p-1)/2, exact 2*B points, NOT negation-closed).
        let mut run_split = Vec::with_capacity(SEEDS_PER_CONSTRUCTION);
        for _ in 0..SEEDS_PER_CONSTRUCTION {
            let x_start = rng.gen_range(p);
            let fb = build_split_graph_fb(&curve, target_b, x_start);
            let yield_res = compute_arity3_yield(&curve, &fb, &inv);
            run_split.push(SeedRun {
                nf_hash: 0, // distinct sign-symmetry class (neg_closed = false)
                aut_order: 1,
                on_curve_natural: 2 * target_b,
                yield_res,
            });
        }

        // Random baseline (10 seeds, exact matched B on-curve x-coords -> 2*B signed points).
        let mut run_random = Vec::with_capacity(SEEDS_PER_CONSTRUCTION);
        for ambient in &random_ambient_sets {
            let (nf, aut_order) = normal_form_pgl2(p, ambient, &inv);
            let nf_hash = nf_fingerprint(&nf);
            let fb = build_random_on_curve_fb(&curve, target_b, &mut rng);
            let yield_res = compute_arity3_yield(&curve, &fb, &inv);
            run_random.push(SeedRun {
                nf_hash,
                aut_order,
                on_curve_natural: on_curve_x_coords(&curve, ambient).len(),
                yield_res,
            });
        }

        // 4. Positive control: curve scaling isomorphism (x, y) -> (u^2 x, u^3 y) on kummer.
        let u_scale = 17u64;
        let scaled_curve = curve.scale(u_scale);
        let u2 = mod_mul(u_scale, u_scale, p);
        let kummer_scaled_xs: Vec<u64> = kummer_xs.iter().map(|&x| mod_mul(u2, x, p)).collect();
        let (nf_ks, aut_ks) = normal_form_pgl2(p, &kummer_scaled_xs, &inv);
        let kummer_on_x = on_curve_x_coords(&curve, &kummer_xs);
        let kummer_fb = lift_negation_closed(&curve, &kummer_on_x, target_b);
        let kummer_scaled_fb: Vec<Point> = kummer_fb
            .iter()
            .map(|&pt| curve.scale_point(pt, u_scale))
            .collect();
        let scaled_yield = compute_arity3_yield(&scaled_curve, &kummer_scaled_fb, &inv);
        let scale_j_match = curve.j_invariant() == scaled_curve.j_invariant();
        let scale_nf_match = nf_fingerprint(&nf_ks) == run_kummer[0].nf_hash && aut_ks == run_kummer[0].aut_order;
        let scale_yield_match = scaled_yield.covered_count == run_kummer[0].yield_res.covered_count;

        // 5. Verify equivalence classes among the 7 structured constructions.
        let int_nf = run_interval[0].nf_hash;
        let kum_nf = run_kummer[0].nf_hash;
        let dic_nf = run_dickson[0].nf_hash;

        let shifted_matches_interval = run_shifted.iter().filter(|r| r.nf_hash == int_nf).count();
        let coset_matches_kummer = run_coset.iter().filter(|r| r.nf_hash == kum_nf).count();
        let mobius_matches_kummer = run_mobius.iter().filter(|r| r.nf_hash == kum_nf).count();

        let mut distinct_structured_classes: BTreeMap<(bool, u64), Vec<&str>> = BTreeMap::new();
        distinct_structured_classes.entry((true, int_nf)).or_default().push("interval");
        if shifted_matches_interval == SEEDS_PER_CONSTRUCTION {
            distinct_structured_classes.entry((true, int_nf)).or_default().push("shifted-interval");
        }
        distinct_structured_classes.entry((true, kum_nf)).or_default().push("kummer");
        if coset_matches_kummer == SEEDS_PER_CONSTRUCTION {
            distinct_structured_classes.entry((true, kum_nf)).or_default().push("kummer-coset");
        }
        if mobius_matches_kummer == SEEDS_PER_CONSTRUCTION {
            distinct_structured_classes.entry((true, kum_nf)).or_default().push("mobius-kummer");
        }
        distinct_structured_classes.entry((true, dic_nf)).or_default().push("dickson");
        distinct_structured_classes.entry((false, 0)).or_default().push("split-graph");
        let num_structured_classes = distinct_structured_classes.len();

        // 6. Random baseline mean & A/A half-split control.
        let rand_mean = run_random.iter().map(|r| r.yield_res.yield_3).sum::<f64>()
            / run_random.len() as f64;
        let rand_half1 = run_random[..5].iter().map(|r| r.yield_res.yield_3).sum::<f64>() / 5.0;
        let rand_half2 = run_random[5..].iter().map(|r| r.yield_res.yield_3).sum::<f64>() / 5.0;
        let aa_rel_gap = (rand_half1 - rand_half2).abs() / rand_mean;

        let constructions: [(&str, bool, &[SeedRun]); 8] = [
            ("interval", true, &run_interval),
            ("shifted-interval", true, &run_shifted),
            ("kummer", true, &run_kummer),
            ("kummer-coset", true, &run_coset),
            ("mobius-kummer", true, &run_mobius),
            ("dickson", true, &run_dickson),
            ("split-graph", false, &run_split),
            ("random", true, &run_random),
        ];

        // Compute max pairwise relative yield gap between distinct normal-form classes.
        let class_means: [(&str, f64); 4] = [
            (
                "interval_orbit",
                (run_interval[0].yield_res.yield_3
                    + run_shifted.iter().map(|r| r.yield_res.yield_3).sum::<f64>())
                    / (1 + run_shifted.len()) as f64,
            ),
            (
                "kummer_orbit",
                (run_kummer[0].yield_res.yield_3
                    + run_coset.iter().map(|r| r.yield_res.yield_3).sum::<f64>()
                    + run_mobius.iter().map(|r| r.yield_res.yield_3).sum::<f64>())
                    / (1 + run_coset.len() + run_mobius.len()) as f64,
            ),
            ("dickson_orbit", run_dickson[0].yield_res.yield_3),
            (
                "split_graph_orbit",
                run_split.iter().map(|r| r.yield_res.yield_3).sum::<f64>()
                    / run_split.len() as f64,
            ),
        ];

        let mut max_class_pair_rel_gap = 0.0f64;
        for i in 0..class_means.len() {
            for j in (i + 1)..class_means.len() {
                let a = class_means[i].1;
                let b = class_means[j].1;
                let rel = (a - b).abs() / a.min(b);
                if rel > max_class_pair_rel_gap {
                    max_class_pair_rel_gap = rel;
                }
            }
        }
        if p == 12289 && max_class_pair_rel_gap >= 0.25 {
            any_falsifier_p12289 = true;
        }
        if p == 65537 && max_class_pair_rel_gap >= 0.25 {
            any_falsifier_p65537 = true;
        }

        let mut constr_json_entries = Vec::new();
        for (name, neg_closed, runs) in constructions {
            let n_runs = runs.len();
            let mean_y = runs.iter().map(|r| r.yield_res.yield_3).sum::<f64>() / n_runs as f64;
            let min_y = runs
                .iter()
                .map(|r| r.yield_res.yield_3)
                .fold(f64::INFINITY, f64::min);
            let max_y = runs
                .iter()
                .map(|r| r.yield_res.yield_3)
                .fold(f64::NEG_INFINITY, f64::max);
            let rel_vs_rand = (mean_y - rand_mean) / rand_mean;
            let total_group_adds: u64 = runs.iter().map(|r| r.yield_res.costs.group_adds).sum();
            let total_field_muls: u64 = runs.iter().map(|r| r.yield_res.costs.field_muls).sum();
            let total_field_invs: u64 = runs.iter().map(|r| r.yield_res.costs.field_invs).sum();
            let viols: u64 = runs.iter().map(|r| r.yield_res.integrity_violations).sum();
            total_integrity_violations += viols;
            let mean_nat = runs.iter().map(|r| r.on_curve_natural as f64).sum::<f64>()
                / n_runs as f64;

            constr_json_entries.push(format!(
                "        {{\n          \"name\": \"{name}\",\n          \"negation_closed\": {neg_closed},\n          \"seeds\": {n_runs},\n          \"nf_hash_hex\": \"{:016x}\",\n          \"aut_pgl2_order\": {},\n          \"natural_on_curve_mean\": {:.3},\n          \"yield_3_mean\": {:.6},\n          \"yield_3_min\": {:.6},\n          \"yield_3_max\": {:.6},\n          \"rel_diff_vs_random\": {:.6},\n          \"group_adds\": {total_group_adds},\n          \"field_muls\": {total_field_muls},\n          \"field_invs\": {total_field_invs},\n          \"integrity_violations\": {viols}\n        }}",
                runs[0].nf_hash,
                runs[0].aut_order,
                mean_nat,
                mean_y,
                min_y,
                max_y,
                rel_vs_rand
            ));
        }

        let block = format!(
            "    {{\n      \"p\": {p},\n      \"curve\": {{\"a\": {}, \"b\": {}, \"order\": {}, \"j_invariant\": {}}},\n      \"ambient_size_M\": {m},\n      \"matched_on_curve_B\": {target_b},\n      \"matched_points_2B\": {},\n      \"distinct_structured_classes\": {num_structured_classes},\n      \"orbit_checks\": {{\n        \"shifted_interval_matches_interval\": {shifted_matches_interval},\n        \"kummer_coset_matches_kummer\": {coset_matches_kummer},\n        \"mobius_kummer_matches_kummer\": {mobius_matches_kummer},\n        \"seeds_total\": {SEEDS_PER_CONSTRUCTION}\n      }},\n      \"controls\": {{\n        \"scale_u\": {u_scale},\n        \"scale_j_match\": {scale_j_match},\n        \"scale_nf_match\": {scale_nf_match},\n        \"scale_yield_match\": {scale_yield_match},\n        \"random_aa_half1\": {rand_half1:.6},\n        \"random_aa_half2\": {rand_half2:.6},\n        \"random_aa_rel_gap\": {aa_rel_gap:.6}\n      }},\n      \"max_class_pair_rel_gap\": {max_class_pair_rel_gap:.6},\n      \"constructions\": [\n{}\n      ]\n    }}",
            curve.a,
            curve.b,
            curve.order,
            curve.j_invariant(),
            2 * target_b,
            constr_json_entries.join(",\n")
        );
        prime_blocks.push(block);
    }

    let elapsed_s = t0.elapsed().as_secs_f64();
    let falsifier_fired = any_falsifier_p12289 && any_falsifier_p65537;

    let full_json = format!(
        "{{\n  \"study_id\": \"CONSTR-NF-20261220\",\n  \"root_seed\": {ROOT_SEED},\n  \"elapsed_seconds\": {elapsed_s:.4},\n  \"total_integrity_violations\": {total_integrity_violations},\n  \"falsifier_fired\": {falsifier_fired},\n  \"primes\": [\n{}\n  ]\n}}\n",
        prime_blocks.join(",\n")
    );

    fs::write(&out_path, &full_json).expect("write results-summary.json");
    println!(
        "CONSTR-NF complete in {:.3}s | violations={} | falsifier_fired={} | wrote {}",
        elapsed_s, total_integrity_violations, falsifier_fired, out_path
    );
}
