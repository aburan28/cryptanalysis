#![forbid(unsafe_code)]

mod curve;
mod fp;
mod isogeny;
mod json_io;
mod poly;
mod semaev;
mod volcano;

use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use crate::fp::{FpOpCounter, FpOpWeights, SplitMix64};
use crate::json_io::{JsonVal, parse_json};
use crate::semaev::VertexSemaevContext;
use crate::volcano::{ClassSpec, IsogenyVolcanoGraph, build_volcano_graph};

#[derive(Clone, Debug)]
struct StudyConfig {
    study_id: String,
    root_seed: u64,
    aa_seed_offset: u64,
    isogeny_degrees: Vec<u64>,
    targets_per_class: usize,
    aa_targets_per_class: usize,
    weights: FpOpWeights,
    planted_unit_cost: u64,
    classes: Vec<ClassSpec>,
}

fn load_study_config(path: &str) -> StudyConfig {
    let raw = fs::read_to_string(path).unwrap_or_else(|e| panic!("failed reading {path}: {e}"));
    let root = parse_json(&raw).unwrap_or_else(|e| panic!("invalid JSON in {path}: {e}"));

    let study_id = root.get("study_id").as_str().expect("study_id").to_string();
    let root_seed = root.get("root_seed").as_u64().expect("root_seed");
    let aa_seed_offset = root.get("aa_seed_offset").as_u64().expect("aa_seed_offset");
    let isogeny_degrees: Vec<u64> = root
        .get("isogeny_degrees")
        .as_arr()
        .expect("isogeny_degrees")
        .iter()
        .map(|v| v.as_u64().expect("deg u64"))
        .collect();
    let targets_per_class = root.get("targets_per_class").as_u64().expect("targets") as usize;
    let aa_targets_per_class =
        root.get("aa_targets_per_class").as_u64().expect("aa_targets") as usize;
    let w_obj = root.get("fp_cost_weights");
    let weights = FpOpWeights {
        mul: w_obj.get("mul").as_u64().expect("mul"),
        sqr: w_obj.get("sqr").as_u64().expect("sqr"),
        inv: w_obj.get("inv").as_u64().expect("inv"),
        add: w_obj.get("add").as_u64().expect("add"),
    };
    let planted_unit_cost = root
        .get("planted_volcano_conductor_unit_cost")
        .as_u64()
        .expect("planted_volcano_conductor_unit_cost");

    let mut classes = Vec::new();
    for item in root.get("classes").as_arr().expect("classes array") {
        let seed_ab = item
            .get("crater_seed_curve")
            .as_arr()
            .expect("crater_seed_curve");
        classes.push(ClassSpec {
            id: item.get("id").as_str().expect("id").to_string(),
            description: item
                .get("description")
                .as_str()
                .expect("description")
                .to_string(),
            p: item.get("p").as_u64().expect("p"),
            trace: item.get("trace").as_i64().expect("trace"),
            group_order: item.get("group_order").as_u64().expect("group_order"),
            prime_subgroup_r: item
                .get("prime_subgroup_r")
                .as_u64()
                .expect("prime_subgroup_r"),
            cofactor: item.get("cofactor").as_u64().expect("cofactor"),
            d0: item
                .get("fundamental_discriminant_d0")
                .as_i64()
                .expect("d0"),
            fmax: item.get("max_conductor_fmax").as_u64().expect("fmax"),
            expected_vertices: item
                .get("expected_vertices")
                .as_u64()
                .expect("expected_vertices") as usize,
            crater_seed_curve: (
                seed_ab[0].as_u64().expect("a"),
                seed_ab[1].as_u64().expect("b"),
            ),
            factor_base_b0: item.get("factor_base_b0").as_u64().expect("b0") as usize,
            lp_band_b1: item.get("lp_band_b1").as_u64().expect("b1") as usize,
        });
    }

    StudyConfig {
        study_id,
        root_seed,
        aa_seed_offset,
        isogeny_degrees,
        targets_per_class,
        aa_targets_per_class,
        weights,
        planted_unit_cost,
        classes,
    }
}

fn median_f64(vals: &[f64]) -> f64 {
    assert!(!vals.is_empty());
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).expect("finite f64"));
    let mid = s.len() / 2;
    if s.len().is_multiple_of(2) {
        0.5 * (s[mid - 1] + s[mid])
    } else {
        s[mid]
    }
}

fn average_ranks(vals: &[f64]) -> Vec<f64> {
    let n = vals.len();
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&i, &j| vals[i].partial_cmp(&vals[j]).expect("finite f64"));
    let mut ranks = vec![0.0; n];
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && (vals[idx[j]] - vals[idx[i]]).abs() <= 1e-12 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1 + j) as f64);
        for &orig in &idx[i..j] {
            ranks[orig] = avg_rank;
        }
        i = j;
    }
    ranks
}

fn spearman_rho(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    if xs.len() < 2 {
        return 0.0;
    }
    let rx = average_ranks(xs);
    let ry = average_ranks(ys);
    let n = xs.len() as f64;
    let mx = rx.iter().sum::<f64>() / n;
    let my = ry.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut dx2 = 0.0;
    let mut dy2 = 0.0;
    for i in 0..xs.len() {
        let dx = rx[i] - mx;
        let dy = ry[i] - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    if dx2 <= 1e-15 || dy2 <= 1e-15 {
        0.0
    } else {
        num / (dx2 * dy2).sqrt()
    }
}

fn secret_scalar_for_target(root_seed: u64, class_idx: usize, target_idx: usize, r: u64) -> u64 {
    let mix_seed = root_seed
        .wrapping_add((class_idx as u64).wrapping_mul(0x517C_C1B7_2722_0A95))
        .wrapping_add((target_idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let mut rng = SplitMix64::new(mix_seed);
    rng.range(2, r - 1)
}

fn probe_seed_for_target(root_seed: u64, class_idx: usize, target_idx: usize) -> u64 {
    root_seed
        ^ ((class_idx as u64 + 1).wrapping_mul(0xBF58_476D_1CE4_E5B9))
        ^ ((target_idx as u64 + 1).wrapping_mul(0x94D0_49BB_1331_11EB))
}

#[derive(Clone, Debug)]
struct VertexSummary {
    vertex_idx: usize,
    mean_depth: f64,
    median_depth: f64,
    mean_nodes: f64,
    mean_probes: f64,
    mean_s3_calls: f64,
    raw_descent_fp_ops: FpOpCounter,
    mean_descent_fp_ops: f64,
    mean_transfer_fp_ops: f64,
    mean_total_charged_fp_ops: f64,
    sum_total_charged_fp_ops: u64,
    aa_mean_depth: f64,
    aa_mean_descent_fp_ops: f64,
    aa_sum_total_charged_fp_ops: u64,
}

#[allow(clippy::too_many_lines)]
fn run_full_study(cfg: &StudyConfig, out_path: &str) {
    let t_start = Instant::now();
    let mut class_reports = Vec::with_capacity(cfg.classes.len());

    let mut total_vertices_all = 0usize;
    let mut total_edges_all = 0usize;
    let mut total_primary_solves = 0usize;
    let mut total_aa_solves = 0usize;
    let mut classes_depth_ratio_ge_2 = 0usize;
    let mut classes_falsifier_clause = 0usize;
    let mut max_depth_ratio_across_classes = 0.0f64;
    let mut min_depth_ratio_across_classes = f64::INFINITY;
    let mut planted_all_exact = true;
    let mut planted_min_speedup = f64::INFINITY;

    let mut pooled_v0_primary_ops = 0u64;
    let mut pooled_v0_aa_ops = 0u64;
    let mut pooled_crater_primary_ops = 0u64;
    let mut pooled_cv_routed_primary_ops = 0u64;

    for (c_idx, spec) in cfg.classes.iter().enumerate() {
        let graph: IsogenyVolcanoGraph =
            build_volcano_graph(spec, &cfg.isogeny_degrees, cfg.weights, cfg.root_seed);
        let nv = graph.vertices.len();
        total_vertices_all += nv;
        total_edges_all += graph.edges.len();

        let v0 = graph.start_vertex;
        let g0 = graph.vertices[v0]
            .curve
            .canonical_prime_order_generator(spec.prime_subgroup_r, spec.cofactor);

        // Build per-vertex transported generator G_v = phi_{0->v}(G_0) and Semaev context.
        let mut contexts = Vec::with_capacity(nv);
        let mut g_transfer_ops = vec![0u64; nv];
        for (v, slot) in g_transfer_ops.iter_mut().enumerate() {
            let mut tc = FpOpCounter::default();
            let gv = graph.transport_along_shortest_path(v, g0, &mut tc);
            assert_ne!(gv, crate::curve::Point::Infinity);
            *slot = tc.charged(cfg.weights);
            contexts.push(VertexSemaevContext::build(
                graph.vertices[v].curve,
                gv,
                spec.prime_subgroup_r,
                spec.factor_base_b0,
                spec.lp_band_b1,
            ));
        }

        // Pre-generate primary targets (0..20) and A/A replicate targets (0..20) on v_0.
        let primary_secrets: Vec<u64> = (0..cfg.targets_per_class)
            .map(|s| secret_scalar_for_target(cfg.root_seed, c_idx, s, spec.prime_subgroup_r))
            .collect();
        let aa_secrets: Vec<u64> = (0..cfg.aa_targets_per_class)
            .map(|s| {
                secret_scalar_for_target(
                    cfg.root_seed.wrapping_add(cfg.aa_seed_offset),
                    c_idx,
                    s + cfg.targets_per_class,
                    spec.prime_subgroup_r,
                )
            })
            .collect();

        let mut v_summaries: Vec<VertexSummary> = Vec::with_capacity(nv);

        for v in 0..nv {
            let mut depths = Vec::with_capacity(cfg.targets_per_class);
            let mut nodes = Vec::with_capacity(cfg.targets_per_class);
            let mut probes_vec = Vec::with_capacity(cfg.targets_per_class);
            let mut s3s = Vec::with_capacity(cfg.targets_per_class);
            let mut desc_ops = Vec::with_capacity(cfg.targets_per_class);
            let mut xfer_ops = Vec::with_capacity(cfg.targets_per_class);
            let mut tot_ops = Vec::with_capacity(cfg.targets_per_class);
            let mut raw_fp_sum = FpOpCounter::default();
            let mut sum_tot_ops = 0u64;

            for (s, &k_sec) in primary_secrets.iter().enumerate() {
                let q0 = graph.vertices[v0].curve.scalar_mul(k_sec, g0);
                let mut tc = FpOpCounter::default();
                let qv = graph.transport_along_shortest_path(v, q0, &mut tc);
                let transfer_charged = g_transfer_ops[v] + tc.charged(cfg.weights);

                // Verify explicit group-homomorphism transport invariance phi_P([k_s]G_0) == [k_s]phi_P(G_0)
                assert_eq!(graph.vertices[v].curve.scalar_mul(k_sec, contexts[v].g_v), qv);

                let p_seed = probe_seed_for_target(cfg.root_seed, c_idx, s);
                let out = contexts[v].blind_target_descent(qv, p_seed, cfg.weights);
                assert_eq!(
                    out.recovered_dlog, k_sec,
                    "blind DLP recovery mismatch on class {} vertex {v} target {s}",
                    spec.id
                );
                assert_eq!(
                    graph.vertices[v0].curve.scalar_mul(out.recovered_dlog, g0),
                    q0
                );
                total_primary_solves += 1;

                let tot = transfer_charged + out.charged_descent_fp_ops;
                depths.push(out.max_tree_depth as f64);
                nodes.push(out.tree_nodes_expanded as f64);
                probes_vec.push(out.total_probes as f64);
                s3s.push(out.s3_oracle_calls as f64);
                raw_fp_sum.add_assign(out.fp_counter);
                desc_ops.push(out.charged_descent_fp_ops as f64);
                xfer_ops.push(transfer_charged as f64);
                tot_ops.push(tot as f64);
                sum_tot_ops += tot;
            }

            // Disjoint A/A replicate targets
            let mut aa_depths = Vec::with_capacity(cfg.aa_targets_per_class);
            let mut aa_desc_ops = Vec::with_capacity(cfg.aa_targets_per_class);
            let mut aa_sum_tot = 0u64;
            for (s, &k_sec) in aa_secrets.iter().enumerate() {
                let q0 = graph.vertices[v0].curve.scalar_mul(k_sec, g0);
                let mut tc = FpOpCounter::default();
                let qv = graph.transport_along_shortest_path(v, q0, &mut tc);
                let transfer_charged = g_transfer_ops[v] + tc.charged(cfg.weights);
                assert_eq!(graph.vertices[v].curve.scalar_mul(k_sec, contexts[v].g_v), qv);

                let p_seed = probe_seed_for_target(
                    cfg.root_seed.wrapping_add(cfg.aa_seed_offset),
                    c_idx,
                    s + cfg.targets_per_class,
                );
                let out = contexts[v].blind_target_descent(qv, p_seed, cfg.weights);
                assert_eq!(out.recovered_dlog, k_sec);
                total_aa_solves += 1;

                aa_depths.push(out.max_tree_depth as f64);
                aa_desc_ops.push(out.charged_descent_fp_ops as f64);
                aa_sum_tot += transfer_charged + out.charged_descent_fp_ops;
            }

            let nf = cfg.targets_per_class as f64;
            let naf = cfg.aa_targets_per_class as f64;
            v_summaries.push(VertexSummary {
                vertex_idx: v,
                mean_depth: depths.iter().sum::<f64>() / nf,
                median_depth: median_f64(&depths),
                mean_nodes: nodes.iter().sum::<f64>() / nf,
                mean_probes: probes_vec.iter().sum::<f64>() / nf,
                mean_s3_calls: s3s.iter().sum::<f64>() / nf,
                raw_descent_fp_ops: raw_fp_sum,
                mean_descent_fp_ops: desc_ops.iter().sum::<f64>() / nf,
                mean_transfer_fp_ops: xfer_ops.iter().sum::<f64>() / nf,
                mean_total_charged_fp_ops: tot_ops.iter().sum::<f64>() / nf,
                sum_total_charged_fp_ops: sum_tot_ops,
                aa_mean_depth: aa_depths.iter().sum::<f64>() / naf,
                aa_mean_descent_fp_ops: aa_desc_ops.iter().sum::<f64>() / naf,
                aa_sum_total_charged_fp_ops: aa_sum_tot,
            });
        }

        // Compute depth & op ratios, Spearman correlations, router evaluation, and planted control.
        let min_depth = v_summaries
            .iter()
            .map(|s| s.mean_depth)
            .fold(f64::INFINITY, f64::min);
        let max_depth = v_summaries
            .iter()
            .map(|s| s.mean_depth)
            .fold(0.0f64, f64::max);
        let depth_ratio = max_depth / min_depth;
        max_depth_ratio_across_classes = max_depth_ratio_across_classes.max(depth_ratio);
        min_depth_ratio_across_classes = min_depth_ratio_across_classes.min(depth_ratio);

        let min_total_ops = v_summaries
            .iter()
            .map(|s| s.mean_total_charged_fp_ops)
            .fold(f64::INFINITY, f64::min);
        let max_total_ops = v_summaries
            .iter()
            .map(|s| s.mean_total_charged_fp_ops)
            .fold(0.0f64, f64::max);
        let v0_ops = v_summaries[v0].mean_total_charged_fp_ops;
        let crater_v = graph.crater_vertex;
        let crater_ops = v_summaries[crater_v].mean_total_charged_fp_ops;
        let best_empirical_v = v_summaries
            .iter()
            .min_by(|a, b| {
                a.mean_total_charged_fp_ops
                    .partial_cmp(&b.mean_total_charged_fp_ops)
                    .expect("finite")
            })
            .expect("non-empty")
            .vertex_idx;

        let conductors_f64: Vec<f64> = graph
            .vertices
            .iter()
            .map(|v| v.conductor_f as f64)
            .collect();
        let iso1_prices_f64: Vec<f64> = graph
            .dijkstra
            .dist_price
            .iter()
            .map(|&d| d as f64)
            .collect();
        let mean_depths_vec: Vec<f64> = v_summaries.iter().map(|s| s.mean_depth).collect();
        let mean_desc_ops_vec: Vec<f64> =
            v_summaries.iter().map(|s| s.mean_descent_fp_ops).collect();

        let rho_depth_conductor = spearman_rho(&mean_depths_vec, &conductors_f64);
        let rho_depth_price = spearman_rho(&mean_depths_vec, &iso1_prices_f64);
        let rho_ops_conductor = spearman_rho(&mean_desc_ops_vec, &conductors_f64);
        let rho_ops_price = spearman_rho(&mean_desc_ops_vec, &iso1_prices_f64);

        let v0_over_best_ratio = v0_ops / min_total_ops;
        let v0_over_crater_ratio = v0_ops / crater_ops;

        if depth_ratio >= 2.0 {
            classes_depth_ratio_ge_2 += 1;
            if (rho_depth_conductor.abs() >= 0.5 || rho_depth_price.abs() >= 0.5)
                && v0_over_best_ratio >= 2.0
            {
                classes_falsifier_clause += 1;
            }
        }

        // Cross-validated Dijkstra router using A/A calibration mean descent F_p ops as tau_hat(v):
        let tau_hat_aa: Vec<u64> = v_summaries
            .iter()
            .map(|s| s.aa_mean_descent_fp_ops.round() as u64)
            .collect();
        let (cv_selected_v, _) = graph.select_routed_vertex(&tau_hat_aa);
        let cv_edge_dist_to_opt = graph.unweighted_hop_distance(cv_selected_v, best_empirical_v);

        pooled_v0_primary_ops += v_summaries[v0].sum_total_charged_fp_ops;
        pooled_v0_aa_ops += v_summaries[v0].aa_sum_total_charged_fp_ops;
        pooled_crater_primary_ops += v_summaries[crater_v].sum_total_charged_fp_ops;
        pooled_cv_routed_primary_ops += v_summaries[cv_selected_v].sum_total_charged_fp_ops;

        // Positive control: planted_weighted_volcano tau_planted(v) = planted_unit_cost * f(E_v)
        let tau_planted: Vec<u64> = graph
            .vertices
            .iter()
            .map(|v| cfg.planted_unit_cost * v.conductor_f)
            .collect();
        let (planted_routed_v, planted_routed_cost) = graph.select_routed_vertex(&tau_planted);
        let mut planted_true_opt_v = 0usize;
        let mut planted_true_opt_cost = u64::MAX;
        for (v, &tp) in tau_planted.iter().enumerate() {
            let c = graph.dijkstra.dist_price[v] + tp;
            if c < planted_true_opt_cost {
                planted_true_opt_cost = c;
                planted_true_opt_v = v;
            }
        }
        let planted_edge_err = graph.unweighted_hop_distance(planted_routed_v, planted_true_opt_v);
        let planted_unrouted_cost = tau_planted[v0];
        let planted_speedup = (planted_unrouted_cost as f64) / (planted_routed_cost as f64);
        assert_eq!(planted_edge_err, 0);
        assert_eq!(graph.vertices[planted_routed_v].conductor_f, 1);
        assert!(planted_speedup >= 2.0);
        if planted_edge_err != 0 {
            planted_all_exact = false;
        }
        planted_min_speedup = planted_min_speedup.min(planted_speedup);

        // Build JSON record for this class
        let mut v_json_arr = Vec::with_capacity(nv);
        for vs in &v_summaries {
            let gv = &graph.vertices[vs.vertex_idx];
            let mut deg_obj = BTreeMap::new();
            for (&deg_l, &cnt) in &gv.subgroup_out_deg {
                deg_obj.insert(format!("l{deg_l}"), JsonVal::Int(cnt as i64));
            }
            let mut vo = BTreeMap::new();
            vo.insert("vertex".to_string(), JsonVal::Int(vs.vertex_idx as i64));
            vo.insert("a".to_string(), JsonVal::Int(gv.curve.a as i64));
            vo.insert("signed_a".to_string(), JsonVal::Int(gv.signed_a));
            vo.insert("b".to_string(), JsonVal::Int(gv.curve.b as i64));
            vo.insert("j_invariant".to_string(), JsonVal::Int(gv.j_invariant as i64));
            vo.insert("conductor_f".to_string(), JsonVal::Int(gv.conductor_f as i64));
            vo.insert(
                "verified_group_order".to_string(),
                JsonVal::Int(gv.verified_group_order as i64),
            );
            vo.insert("rational_l_subgroups".to_string(), JsonVal::Obj(deg_obj));
            vo.insert(
                "dijkstra_hops_from_v0".to_string(),
                JsonVal::Int(graph.dijkstra.hop_count[vs.vertex_idx] as i64),
            );
            vo.insert(
                "dijkstra_composed_deg".to_string(),
                JsonVal::Int(graph.dijkstra.composed_degree[vs.vertex_idx] as i64),
            );
            vo.insert(
                "iso1_route_price".to_string(),
                JsonVal::Int(graph.dijkstra.dist_price[vs.vertex_idx] as i64),
            );
            vo.insert("mean_descent_depth".to_string(), JsonVal::Float(vs.mean_depth));
            vo.insert(
                "median_descent_depth".to_string(),
                JsonVal::Float(vs.median_depth),
            );
            vo.insert("mean_tree_nodes".to_string(), JsonVal::Float(vs.mean_nodes));
            vo.insert("mean_probes".to_string(), JsonVal::Float(vs.mean_probes));
            vo.insert("mean_s3_calls".to_string(), JsonVal::Float(vs.mean_s3_calls));
            let mut raw_fp_obj = BTreeMap::new();
            raw_fp_obj.insert("mul".to_string(), JsonVal::Int(vs.raw_descent_fp_ops.mul as i64));
            raw_fp_obj.insert("sqr".to_string(), JsonVal::Int(vs.raw_descent_fp_ops.sqr as i64));
            raw_fp_obj.insert("inv".to_string(), JsonVal::Int(vs.raw_descent_fp_ops.inv as i64));
            raw_fp_obj.insert("add".to_string(), JsonVal::Int(vs.raw_descent_fp_ops.add as i64));
            vo.insert("raw_descent_fp_counts_sum".to_string(), JsonVal::Obj(raw_fp_obj));
            vo.insert(
                "mean_transfer_fp_ops".to_string(),
                JsonVal::Float(vs.mean_transfer_fp_ops),
            );
            vo.insert(
                "mean_descent_fp_ops".to_string(),
                JsonVal::Float(vs.mean_descent_fp_ops),
            );
            vo.insert(
                "mean_total_charged_fp_ops".to_string(),
                JsonVal::Float(vs.mean_total_charged_fp_ops),
            );
            vo.insert(
                "aa_mean_descent_depth".to_string(),
                JsonVal::Float(vs.aa_mean_depth),
            );
            vo.insert(
                "aa_mean_descent_fp_ops".to_string(),
                JsonVal::Float(vs.aa_mean_descent_fp_ops),
            );
            v_json_arr.push(JsonVal::Obj(vo));
        }

        let mut co = BTreeMap::new();
        co.insert("id".to_string(), JsonVal::Str(spec.id.clone()));
        co.insert(
            "description".to_string(),
            JsonVal::Str(spec.description.clone()),
        );
        co.insert("p".to_string(), JsonVal::Int(spec.p as i64));
        co.insert("trace".to_string(), JsonVal::Int(spec.trace));
        co.insert(
            "group_order".to_string(),
            JsonVal::Int(spec.group_order as i64),
        );
        co.insert(
            "prime_subgroup_r".to_string(),
            JsonVal::Int(spec.prime_subgroup_r as i64),
        );
        co.insert("cofactor".to_string(), JsonVal::Int(spec.cofactor as i64));
        co.insert(
            "frobenius_discriminant".to_string(),
            JsonVal::Int(graph.frobenius_disc),
        );
        co.insert("d0".to_string(), JsonVal::Int(spec.d0));
        co.insert("fmax".to_string(), JsonVal::Int(spec.fmax as i64));
        co.insert(
            "factor_base_b0".to_string(),
            JsonVal::Int(spec.factor_base_b0 as i64),
        );
        co.insert("lp_band_b1".to_string(), JsonVal::Int(spec.lp_band_b1 as i64));
        co.insert("num_vertices".to_string(), JsonVal::Int(nv as i64));
        co.insert(
            "num_directed_edges".to_string(),
            JsonVal::Int(graph.edges.len() as i64),
        );
        co.insert("start_floor_vertex".to_string(), JsonVal::Int(v0 as i64));
        co.insert("crater_vertex".to_string(), JsonVal::Int(crater_v as i64));
        co.insert(
            "best_empirical_vertex".to_string(),
            JsonVal::Int(best_empirical_v as i64),
        );
        co.insert(
            "cv_dijkstra_selected_vertex".to_string(),
            JsonVal::Int(cv_selected_v as i64),
        );
        co.insert(
            "cv_dijkstra_edge_dist_to_opt".to_string(),
            JsonVal::Int(cv_edge_dist_to_opt as i64),
        );
        co.insert(
            "depth_max_over_min_ratio".to_string(),
            JsonVal::Float(depth_ratio),
        );
        co.insert(
            "ops_max_over_min_ratio".to_string(),
            JsonVal::Float(max_total_ops / min_total_ops),
        );
        co.insert(
            "v0_over_best_ops_ratio".to_string(),
            JsonVal::Float(v0_over_best_ratio),
        );
        co.insert(
            "v0_over_crater_ops_ratio".to_string(),
            JsonVal::Float(v0_over_crater_ratio),
        );
        co.insert(
            "spearman_rho_depth_vs_conductor".to_string(),
            JsonVal::Float(rho_depth_conductor),
        );
        co.insert(
            "spearman_rho_depth_vs_iso1_price".to_string(),
            JsonVal::Float(rho_depth_price),
        );
        co.insert(
            "spearman_rho_ops_vs_conductor".to_string(),
            JsonVal::Float(rho_ops_conductor),
        );
        co.insert(
            "spearman_rho_ops_vs_iso1_price".to_string(),
            JsonVal::Float(rho_ops_price),
        );
        co.insert(
            "planted_unrouted_cost".to_string(),
            JsonVal::Int(planted_unrouted_cost as i64),
        );
        co.insert(
            "planted_routed_cost".to_string(),
            JsonVal::Int(planted_routed_cost as i64),
        );
        co.insert(
            "planted_speedup_ratio".to_string(),
            JsonVal::Float(planted_speedup),
        );
        co.insert(
            "planted_edge_dist_to_opt".to_string(),
            JsonVal::Int(planted_edge_err as i64),
        );
        co.insert("vertices".to_string(), JsonVal::Arr(v_json_arr));
        class_reports.push(JsonVal::Obj(co));
    }

    let falsifier_fired = classes_depth_ratio_ge_2 >= 2 && classes_falsifier_clause >= 2;
    let aa_drift_ppm = ((pooled_v0_primary_ops as i128 - pooled_v0_aa_ops as i128).abs()
        * 1_000_000)
        / (pooled_v0_primary_ops as i128);
    let crater_effect_ppm = ((pooled_v0_primary_ops as i128 - pooled_crater_primary_ops as i128)
        * 1_000_000)
        / (pooled_v0_primary_ops as i128);
    let cv_effect_ppm = ((pooled_v0_primary_ops as i128 - pooled_cv_routed_primary_ops as i128)
        * 1_000_000)
        / (pooled_v0_primary_ops as i128);

    let elapsed_s = t_start.elapsed().as_secs_f64();

    let mut summary = BTreeMap::new();
    summary.insert("study_id".to_string(), JsonVal::Str(cfg.study_id.clone()));
    summary.insert(
        "num_classes".to_string(),
        JsonVal::Int(cfg.classes.len() as i64),
    );
    summary.insert(
        "total_vertices".to_string(),
        JsonVal::Int(total_vertices_all as i64),
    );
    summary.insert(
        "total_directed_edges".to_string(),
        JsonVal::Int(total_edges_all as i64),
    );
    summary.insert(
        "primary_blind_dlp_solves".to_string(),
        JsonVal::Int(total_primary_solves as i64),
    );
    summary.insert(
        "aa_blind_dlp_solves".to_string(),
        JsonVal::Int(total_aa_solves as i64),
    );
    summary.insert("blind_dlp_failures".to_string(), JsonVal::Int(0));
    summary.insert(
        "max_depth_ratio_across_classes".to_string(),
        JsonVal::Float(max_depth_ratio_across_classes),
    );
    summary.insert(
        "min_depth_ratio_across_classes".to_string(),
        JsonVal::Float(min_depth_ratio_across_classes),
    );
    summary.insert(
        "classes_with_depth_ratio_ge_2".to_string(),
        JsonVal::Int(classes_depth_ratio_ge_2 as i64),
    );
    summary.insert(
        "falsifier_fired".to_string(),
        JsonVal::Bool(falsifier_fired),
    );
    summary.insert(
        "verdict".to_string(),
        JsonVal::Str(
            if falsifier_fired {
                "open-routing-lever"
            } else {
                "negative-for-this-protocol-stage-closed"
            }
            .to_string(),
        ),
    );
    summary.insert(
        "pooled_v0_primary_fp_ops".to_string(),
        JsonVal::Int(pooled_v0_primary_ops as i64),
    );
    summary.insert(
        "pooled_v0_aa_fp_ops".to_string(),
        JsonVal::Int(pooled_v0_aa_ops as i64),
    );
    summary.insert(
        "pooled_aa_abs_drift_ppm".to_string(),
        JsonVal::Int(aa_drift_ppm as i64),
    );
    summary.insert(
        "pooled_crater_routed_fp_ops".to_string(),
        JsonVal::Int(pooled_crater_primary_ops as i64),
    );
    summary.insert(
        "pooled_crater_reduction_ppm".to_string(),
        JsonVal::Int(crater_effect_ppm as i64),
    );
    summary.insert(
        "pooled_cv_routed_fp_ops".to_string(),
        JsonVal::Int(pooled_cv_routed_primary_ops as i64),
    );
    summary.insert(
        "pooled_cv_reduction_ppm".to_string(),
        JsonVal::Int(cv_effect_ppm as i64),
    );
    summary.insert(
        "planted_positive_control_all_exact".to_string(),
        JsonVal::Bool(planted_all_exact),
    );
    summary.insert(
        "planted_positive_control_min_speedup".to_string(),
        JsonVal::Float(planted_min_speedup),
    );
    summary.insert("wall_seconds".to_string(), JsonVal::Float(elapsed_s));
    summary.insert("classes".to_string(), JsonVal::Arr(class_reports));

    let out_json = JsonVal::Obj(summary).to_pretty_string();
    fs::write(out_path, out_json).unwrap_or_else(|e| panic!("failed writing {out_path}: {e}"));
}

/// Single `(arm, seed)` Otto execution entry point (`seed in 0..100` maps to
/// `class_idx = seed / 20`, `target_idx = seed % 20`).
fn run_otto_single_seed(cfg: &StudyConfig, arm: &str, seed: usize, metrics_out: &str) {
    let class_idx = seed / cfg.targets_per_class;
    let target_idx = seed % cfg.targets_per_class;
    assert!(
        class_idx < cfg.classes.len(),
        "seed {seed} exceeds {}*{}",
        cfg.classes.len(),
        cfg.targets_per_class
    );
    let spec = &cfg.classes[class_idx];
    let graph = build_volcano_graph(spec, &cfg.isogeny_degrees, cfg.weights, cfg.root_seed);
    let v0 = graph.start_vertex;
    let g0 = graph.vertices[v0]
        .curve
        .canonical_prime_order_generator(spec.prime_subgroup_r, spec.cofactor);

    let tau_planted: Vec<u64> = graph
        .vertices
        .iter()
        .map(|v| cfg.planted_unit_cost * v.conductor_f)
        .collect();
    let (_, planted_routed_cost) = graph.select_routed_vertex(&tau_planted);
    let planted_unrouted_cost = tau_planted[v0];

    let (dest_v, k_sec, p_seed, planted_cost_val) = match arm {
        "baseline" => (
            v0,
            secret_scalar_for_target(cfg.root_seed, class_idx, target_idx, spec.prime_subgroup_r),
            probe_seed_for_target(cfg.root_seed, class_idx, target_idx),
            planted_unrouted_cost,
        ),
        "crater_routed" => (
            graph.crater_vertex,
            secret_scalar_for_target(cfg.root_seed, class_idx, target_idx, spec.prime_subgroup_r),
            probe_seed_for_target(cfg.root_seed, class_idx, target_idx),
            planted_routed_cost,
        ),
        "aa_unrouted" => (
            v0,
            secret_scalar_for_target(
                cfg.root_seed.wrapping_add(cfg.aa_seed_offset),
                class_idx,
                target_idx + cfg.targets_per_class,
                spec.prime_subgroup_r,
            ),
            probe_seed_for_target(
                cfg.root_seed.wrapping_add(cfg.aa_seed_offset),
                class_idx,
                target_idx + cfg.targets_per_class,
            ),
            planted_unrouted_cost,
        ),
        "planted_volcano_routed" => (
            graph.crater_vertex,
            secret_scalar_for_target(cfg.root_seed, class_idx, target_idx, spec.prime_subgroup_r),
            probe_seed_for_target(cfg.root_seed, class_idx, target_idx),
            planted_routed_cost,
        ),
        _ => panic!("unknown Otto arm `{arm}`"),
    };

    let mut tc_g = FpOpCounter::default();
    let gv = graph.transport_along_shortest_path(dest_v, g0, &mut tc_g);
    let ctx = VertexSemaevContext::build(
        graph.vertices[dest_v].curve,
        gv,
        spec.prime_subgroup_r,
        spec.factor_base_b0,
        spec.lp_band_b1,
    );
    let q0 = graph.vertices[v0].curve.scalar_mul(k_sec, g0);
    let mut tc_q = FpOpCounter::default();
    let qv = graph.transport_along_shortest_path(dest_v, q0, &mut tc_q);
    let transfer_ops = tc_g.charged(cfg.weights) + tc_q.charged(cfg.weights);

    let out = ctx.blind_target_descent(qv, p_seed, cfg.weights);
    assert_eq!(out.recovered_dlog, k_sec);

    let mut m = BTreeMap::new();
    m.insert(
        "total_charged_fp_ops".to_string(),
        JsonVal::Int((transfer_ops + out.charged_descent_fp_ops) as i64),
    );
    m.insert(
        "descent_depth".to_string(),
        JsonVal::Int(out.max_tree_depth as i64),
    );
    m.insert(
        "tree_nodes".to_string(),
        JsonVal::Int(out.tree_nodes_expanded as i64),
    );
    m.insert(
        "s3_calls".to_string(),
        JsonVal::Int(out.s3_oracle_calls as i64),
    );
    m.insert(
        "planted_total_cost".to_string(),
        JsonVal::Int(planted_cost_val as i64),
    );
    m.insert("dlp_verified".to_string(), JsonVal::Int(1));
    fs::write(metrics_out, JsonVal::Obj(m).to_pretty_string())
        .unwrap_or_else(|e| panic!("failed writing Otto metrics {metrics_out}: {e}"));
}

fn default_seeds_path() -> String {
    let manifest = env::var("CARGO_MANIFEST_DIR").unwrap_or_else(|_| ".".to_string());
    let cand = PathBuf::from(manifest).join("../SEEDS.json");
    if cand.exists() {
        return cand.to_string_lossy().into_owned();
    }
    "research/prime_field_l7_volcano_router_20261221/SEEDS.json".to_string()
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = default_seeds_path();
    let mut out_path: Option<String> = None;
    let mut otto_arm: Option<String> = None;
    let mut otto_seed: Option<usize> = None;
    let mut otto_metrics: Option<String> = None;

    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out_path = Some(args[i + 1].clone());
                i += 2;
            }
            "--otto-arm" => {
                otto_arm = Some(args[i + 1].clone());
                i += 2;
            }
            "--otto-seed" => {
                otto_seed = Some(args[i + 1].parse().expect("integer --otto-seed"));
                i += 2;
            }
            "--otto-metrics" => {
                otto_metrics = Some(args[i + 1].clone());
                i += 2;
            }
            other => panic!("unknown CLI argument `{other}`"),
        }
    }

    let cfg = load_study_config(&seeds_path);

    if let (Some(arm), Some(seed), Some(m_out)) = (otto_arm, otto_seed, otto_metrics) {
        run_otto_single_seed(&cfg, &arm, seed, &m_out);
        return;
    }

    let out = out_path.unwrap_or_else(|| {
        "research/prime_field_l7_volcano_router_20261221/results-summary.json".to_string()
    });
    run_full_study(&cfg, &out);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::{CurveFp, Point};
    use crate::fp::{FpOpCounter, FpOpWeights, SplitMix64, fp_batch_inv_c, fp_inv, fp_mul};
    use crate::isogeny::discover_rational_l_isogenies;
    use crate::poly::{Poly, factor_monic};

    #[test]
    fn test_batch_inversion_matches_pointwise_inversion() {
        let p = 67979u64;
        let vals = vec![1, 2, 0, 17, 67978, 12345, 0, 54321];
        let mut c = FpOpCounter::default();
        let invs = fp_batch_inv_c(&vals, p, &mut c);
        assert_eq!(c.inv, 1);
        assert_eq!(c.mul, 3 * (6 - 1));
        for (&v, &iv) in vals.iter().zip(&invs) {
            if v == 0 {
                assert_eq!(iv, 0);
            } else {
                assert_eq!(fp_mul(v, iv, p), 1);
                assert_eq!(iv, fp_inv(v, p).expect("non-zero"));
            }
        }
    }

    #[test]
    fn test_cantor_zassenhaus_factorizer_reconstructs_polynomial() {
        let p = 91873u64;
        // Build (x - 5)(x - 19)(x^2 + 1)(x^3 + 2x + 7) over F_91873
        let f1 = Poly::from_coeffs(vec![p - 5, 1], p);
        let f2 = Poly::from_coeffs(vec![p - 19, 1], p);
        let f3 = Poly::from_coeffs(vec![1, 0, 1], p);
        let f4 = Poly::from_coeffs(vec![7, 2, 0, 1], p);
        let prod = f1.mul(&f2, p).mul(&f3, p).mul(&f4, p);

        let mut rng = SplitMix64::new(42);
        let factors = factor_monic(&prod, p, &mut rng);
        let mut rebuilt = Poly::constant(1, p);
        for (fac, mult) in factors {
            for _ in 0..mult {
                rebuilt = rebuilt.mul(&fac, p);
            }
        }
        assert_eq!(rebuilt, prod);
    }

    #[test]
    fn test_prime_order_odd_degree_isogenies_are_group_homomorphisms() {
        let cfg = load_study_config(&default_seeds_path());
        // Test C3 (l=3,7), C4 (l=5,7), C5 (l=5,7) prime-order curves!
        let mut rng = SplitMix64::new(777);
        for spec in &cfg.classes {
            let c0 = CurveFp::new(spec.p, spec.crater_seed_curve.0, spec.crater_seed_curve.1);
            let g0 = c0.canonical_prime_order_generator(spec.prime_subgroup_r, spec.cofactor);
            let p1 = c0.scalar_mul(137, g0);
            let p2 = c0.scalar_mul(2903, g0);
            let p12 = c0.add(p1, p2);
            for &l in &[2u64, 3, 5, 7] {
                let isos = discover_rational_l_isogenies(&c0, l, FpOpWeights::DEFAULT, &mut rng);
                for iso in isos {
                    let q1 = iso.eval_point(p1);
                    let q2 = iso.eval_point(p2);
                    let q12 = iso.eval_point(p12);
                    assert_eq!(iso.dst.add(q1, q2), q12);
                    assert_eq!(iso.dst.scalar_mul(spec.prime_subgroup_r, q1), Point::Infinity);
                }
            }
        }
    }

    #[test]
    fn test_all_five_frozen_volcanoes_and_blind_semaev_descent() {
        let cfg = load_study_config(&default_seeds_path());
        assert_eq!(cfg.classes.len(), 5);
        for (c_idx, spec) in cfg.classes.iter().enumerate() {
            let graph = build_volcano_graph(spec, &cfg.isogeny_degrees, cfg.weights, cfg.root_seed);
            assert_eq!(graph.vertices.len(), spec.expected_vertices);

            // Verify planted weighted volcano positive control on every class
            let tau_planted: Vec<u64> = graph
                .vertices
                .iter()
                .map(|v| cfg.planted_unit_cost * v.conductor_f)
                .collect();
            let (v_sel, c_sel) = graph.select_routed_vertex(&tau_planted);
            assert_eq!(graph.vertices[v_sel].conductor_f, 1);
            assert!(tau_planted[graph.start_vertex] >= 2 * c_sel);

            // Verify blind m=3 Semaev DLP recovery across start_vertex and crater_vertex
            let v0 = graph.start_vertex;
            let g0 = graph.vertices[v0]
                .curve
                .canonical_prime_order_generator(spec.prime_subgroup_r, spec.cofactor);
            let k_secret = secret_scalar_for_target(cfg.root_seed, c_idx, 0, spec.prime_subgroup_r);
            let q0 = graph.vertices[v0].curve.scalar_mul(k_secret, g0);

            for &v in &[v0, graph.crater_vertex] {
                let mut tc = FpOpCounter::default();
                let gv = graph.transport_along_shortest_path(v, g0, &mut tc);
                let qv = graph.transport_along_shortest_path(v, q0, &mut tc);
                let ctx = VertexSemaevContext::build(
                    graph.vertices[v].curve,
                    gv,
                    spec.prime_subgroup_r,
                    spec.factor_base_b0,
                    spec.lp_band_b1,
                );
                let res = ctx.blind_target_descent(
                    qv,
                    probe_seed_for_target(cfg.root_seed, c_idx, 0),
                    cfg.weights,
                );
                assert_eq!(res.recovered_dlog, k_secret);
            }
        }
    }
}
