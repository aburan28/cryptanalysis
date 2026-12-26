#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::time::Instant;

use graeffe_filter::field::{Fp, SplitMix64};
use graeffe_filter::tower::{
    arm_cz_unfiltered, arm_graeffe_std_cz, arm_graeffe_sym_cz, arm_qring_cz,
    build_candidate_stream, build_factor_base, build_sat_repeated_stream, Instance, INSTANCES,
};

#[derive(Default, Clone, Copy)]
struct ArmAgg {
    accepts: u64,
    mul: u64,
    add: u64,
    inv: u64,
    ns: u128,
    defects: u64,
}

impl ArmAgg {
    fn mul_per_rel(&self) -> f64 {
        self.mul as f64 / self.accepts.max(1) as f64
    }
    fn ops_per_rel(&self) -> f64 {
        (self.mul + self.add) as f64 / self.accepts.max(1) as f64
    }
    fn inv_per_rel(&self) -> f64 {
        self.inv as f64 / self.accepts.max(1) as f64
    }
}

struct RatioSpec {
    name: &'static str,
    n_sat: usize,
    n_unsat_generic: usize,
    n_unsat_one_violator: usize,
}

const RATIOS: [RatioSpec; 2] = [
    RatioSpec {
        name: "ratio_1_20",
        n_sat: 20,
        n_unsat_generic: 300,
        n_unsat_one_violator: 100,
    },
    RatioSpec {
        name: "ratio_1_200",
        n_sat: 10,
        n_unsat_generic: 1500,
        n_unsat_one_violator: 500,
    },
];

fn derive_seed(inst_idx: usize, m: usize, t: u32, ratio_idx: usize, seed_set: u64, tag: u64) -> u64 {
    let mut x = 0x7c4f_2a91_e83b_6d05u64;
    x ^= (inst_idx as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    x ^= (m as u64).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x ^= (t as u64).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^= (ratio_idx as u64).wrapping_mul(0xd6e8_feb8_6659_fd93);
    x ^= seed_set.wrapping_mul(0xa5a3_564e_27f8_862d);
    x ^= tag.wrapping_mul(0x517c_c1b7_2722_0a95);
    let mut rng = SplitMix64::from_seed(x);
    rng.next_u64()
}

fn run_otto_mode(arm: &str, seed: u64) {
    let mut total_mul = 0u64;
    let mut total_ops = 0u64;
    let mut total_rel = 0u64;
    let mut mismatches = 0u64;

    for (inst_idx, &inst) in INSTANCES.iter().enumerate() {
        let mut f = Fp::new(inst.p);
        for t in [4u32, 5, 6] {
            let fb = build_factor_base(&f, inst, t);
            for m in [3usize, 4] {
                let s_stream = derive_seed(inst_idx, m, t, 1, seed, 0x1001);
                let mut stream_rng = SplitMix64::from_seed(s_stream);
                // 5 SAT + 1000 UNSAT (750 generic + 250 one-violator) = 1:200 per cell
                let stream = build_candidate_stream(&f, &fb, m, 5, 750, 250, &mut stream_rng);
                let mut cz_rng =
                    SplitMix64::from_seed(derive_seed(inst_idx, m, t, 1, seed, 0x2002));

                for (c, expected) in &stream {
                    let out = match arm {
                        "cz_unfiltered" => arm_cz_unfiltered(&mut f, c, &fb, &mut cz_rng),
                        "graeffe_std_cz" => arm_graeffe_std_cz(&mut f, c, &fb, &mut cz_rng),
                        "graeffe_sym_cz" => arm_graeffe_sym_cz(&mut f, c, &fb, &mut cz_rng),
                        "qring_cz" => arm_qring_cz(&mut f, c, &fb, &mut cz_rng),
                        other => panic!("unknown arm: {other}"),
                    };
                    if out.accept != *expected || out.defect {
                        mismatches += 1;
                    }
                    if out.accept {
                        total_rel += 1;
                    }
                    total_mul += out.mul;
                    total_ops += out.mul + out.add;
                }
            }
        }
    }

    let mul_per_relation = total_mul / total_rel.max(1);
    let ops_per_relation = total_ops / total_rel.max(1);
    println!(
        "{{\"mul_per_relation\":{mul_per_relation},\"ops_per_relation\":{ops_per_relation},\"relations\":{total_rel},\"mismatches\":{mismatches}}}"
    );
}

#[allow(clippy::too_many_arguments)]
fn format_cell_json(
    inst: Instance,
    m: usize,
    t: u32,
    c_top: u64,
    ratio_name: &str,
    candidates_per_set: usize,
    mismatches: u64,
    graeffe_parity_mismatches: u64,
    aggs_s0: &[ArmAgg; 4],
    aggs_s1: &[ArmAgg; 4],
) -> String {
    let mean_mul = |i: usize| 0.5 * (aggs_s0[i].mul_per_rel() + aggs_s1[i].mul_per_rel());
    let mean_ops = |i: usize| 0.5 * (aggs_s0[i].ops_per_rel() + aggs_s1[i].ops_per_rel());
    let mean_inv = |i: usize| 0.5 * (aggs_s0[i].inv_per_rel() + aggs_s1[i].inv_per_rel());
    let aa_gap = |i: usize| {
        let a = aggs_s0[i].mul_per_rel();
        let b = aggs_s1[i].mul_per_rel();
        100.0 * (a - b).abs() / (0.5 * (a + b)).max(1e-9)
    };
    let base_mul = mean_mul(0);
    let saving = |i: usize| 100.0 * (1.0 - mean_mul(i) / base_mul);

    format!(
        concat!(
            "    {{\n",
            "      \"instance\": \"{}\", \"kind\": \"{}\", \"p\": {}, \"m\": {}, \"t\": {}, \"c_top\": {},\n",
            "      \"ratio\": \"{}\", \"candidates_per_seed_set\": {}, \"mismatches\": {}, \"graeffe_parity_mismatches\": {},\n",
            "      \"cz_unfiltered\": {{\"mul_per_rel\": {:.4}, \"ops_per_rel\": {:.4}, \"inv_per_rel\": {:.4}, \"aa_gap_pct\": {:.4}}},\n",
            "      \"graeffe_std_cz\": {{\"mul_per_rel\": {:.4}, \"ops_per_rel\": {:.4}, \"inv_per_rel\": {:.4}, \"saving_pct\": {:.4}, \"aa_gap_pct\": {:.4}}},\n",
            "      \"graeffe_sym_cz\": {{\"mul_per_rel\": {:.4}, \"ops_per_rel\": {:.4}, \"inv_per_rel\": {:.4}, \"saving_pct\": {:.4}, \"aa_gap_pct\": {:.4}}},\n",
            "      \"qring_cz\": {{\"mul_per_rel\": {:.4}, \"ops_per_rel\": {:.4}, \"inv_per_rel\": {:.4}, \"saving_pct\": {:.4}, \"aa_gap_pct\": {:.4}}}\n",
            "    }}"
        ),
        inst.id,
        inst.kind.as_str(),
        inst.p,
        m,
        t,
        c_top,
        ratio_name,
        candidates_per_set,
        mismatches,
        graeffe_parity_mismatches,
        mean_mul(0),
        mean_ops(0),
        mean_inv(0),
        aa_gap(0),
        mean_mul(1),
        mean_ops(1),
        mean_inv(1),
        saving(1),
        aa_gap(1),
        mean_mul(2),
        mean_ops(2),
        mean_inv(2),
        saving(2),
        aa_gap(2),
        mean_mul(3),
        mean_ops(3),
        mean_inv(3),
        saving(3),
        aa_gap(3),
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.iter().any(|a| a == "--otto") {
        let mut arm = String::new();
        let mut seed = 1u64;
        let mut i = 1;
        while i < args.len() {
            match args[i].as_str() {
                "--arm" => {
                    i += 1;
                    arm = args[i].clone();
                }
                "--seed" => {
                    i += 1;
                    seed = args[i].parse().expect("u64 seed");
                }
                _ => {}
            }
            i += 1;
        }
        run_otto_mode(&arm, seed);
        return;
    }

    let mut out_path = String::from("results-summary.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" {
            i += 1;
            out_path = args[i].clone();
        }
        i += 1;
    }

    let t_start = Instant::now();
    let mut cell_jsons = Vec::new();
    let mut total_squarefree_candidates = 0u64;
    let mut total_mismatches = 0u64;
    let mut total_graeffe_parity_mismatches = 0u64;
    let mut total_sat_repeated = 0u64;
    let mut sat_rep_cz_accepts = 0u64;
    let mut sat_rep_gstd_accepts = 0u64;
    let mut sat_rep_gsym_accepts = 0u64;
    let mut sat_rep_qring_rejects = 0u64;

    let mut min_saving_sym_1_20 = f64::INFINITY;
    let mut max_saving_sym_1_20 = f64::NEG_INFINITY;
    let mut min_saving_sym_1_200 = f64::INFINITY;
    let mut max_saving_sym_1_200 = f64::NEG_INFINITY;
    let mut kummer_sym_beats_qring_1_20 = 0u32;
    let mut kummer_sym_beats_qring_1_200 = 0u32;
    let mut max_aa_gap_pct = 0.0f64;

    for (inst_idx, &inst) in INSTANCES.iter().enumerate() {
        let mut f = Fp::new(inst.p);
        for t in [4u32, 5, 6] {
            let fb = build_factor_base(&f, inst, t);
            for m in [3usize, 4] {
                for (ratio_idx, rspec) in RATIOS.iter().enumerate() {
                    let mut aggs = [[ArmAgg::default(); 4]; 2];
                    let mut cell_mismatches = 0u64;
                    let mut cell_gparity = 0u64;

                    for seed_set in 0..2u64 {
                        let s_stream =
                            derive_seed(inst_idx, m, t, ratio_idx, seed_set, 0xAAAA_0001);
                        let mut stream_rng = SplitMix64::from_seed(s_stream);
                        let stream = build_candidate_stream(
                            &f,
                            &fb,
                            m,
                            rspec.n_sat,
                            rspec.n_unsat_generic,
                            rspec.n_unsat_one_violator,
                            &mut stream_rng,
                        );
                        total_squarefree_candidates += stream.len() as u64;

                        let mut rng0 = SplitMix64::from_seed(derive_seed(
                            inst_idx, m, t, ratio_idx, seed_set, 0xBBBB_0000,
                        ));
                        let mut rng1 = SplitMix64::from_seed(derive_seed(
                            inst_idx, m, t, ratio_idx, seed_set, 0xBBBB_0001,
                        ));
                        let mut rng2 = SplitMix64::from_seed(derive_seed(
                            inst_idx, m, t, ratio_idx, seed_set, 0xBBBB_0002,
                        ));
                        let mut rng3 = SplitMix64::from_seed(derive_seed(
                            inst_idx, m, t, ratio_idx, seed_set, 0xBBBB_0003,
                        ));

                        for (c, expected) in &stream {
                            let o0 = arm_cz_unfiltered(&mut f, c, &fb, &mut rng0);
                            let o1 = arm_graeffe_std_cz(&mut f, c, &fb, &mut rng1);
                            let o2 = arm_graeffe_sym_cz(&mut f, c, &fb, &mut rng2);
                            let o3 = arm_qring_cz(&mut f, c, &fb, &mut rng3);

                            if o1.accept != o2.accept || o1.defect {
                                cell_gparity += 1;
                            }
                            if o0.accept != *expected
                                || o1.accept != *expected
                                || o2.accept != *expected
                                || o3.accept != *expected
                                || o0.roots != o1.roots
                                || o0.roots != o2.roots
                                || o0.roots != o3.roots
                            {
                                cell_mismatches += 1;
                            }

                            let outs = [&o0, &o1, &o2, &o3];
                            for k in 0..4 {
                                let a = &mut aggs[seed_set as usize][k];
                                if outs[k].accept {
                                    a.accepts += 1;
                                }
                                a.mul += outs[k].mul;
                                a.add += outs[k].add;
                                a.inv += outs[k].inv;
                                a.ns += outs[k].ns;
                                if outs[k].defect {
                                    a.defects += 1;
                                }
                            }
                        }
                    }

                    total_mismatches += cell_mismatches;
                    total_graeffe_parity_mismatches += cell_gparity;

                    let m0 = 0.5 * (aggs[0][0].mul_per_rel() + aggs[1][0].mul_per_rel());
                    let m2 = 0.5 * (aggs[0][2].mul_per_rel() + aggs[1][2].mul_per_rel());
                    let m3 = 0.5 * (aggs[0][3].mul_per_rel() + aggs[1][3].mul_per_rel());
                    let sav = 100.0 * (1.0 - m2 / m0);

                    if ratio_idx == 0 {
                        min_saving_sym_1_20 = min_saving_sym_1_20.min(sav);
                        max_saving_sym_1_20 = max_saving_sym_1_20.max(sav);
                        if inst.kind == graeffe_filter::tower::Kind::Kummer && m2 < m3 {
                            kummer_sym_beats_qring_1_20 += 1;
                        }
                    } else {
                        min_saving_sym_1_200 = min_saving_sym_1_200.min(sav);
                        max_saving_sym_1_200 = max_saving_sym_1_200.max(sav);
                        if inst.kind == graeffe_filter::tower::Kind::Kummer && m2 < m3 {
                            kummer_sym_beats_qring_1_200 += 1;
                        }
                    }

                    for (a0, a1) in aggs[0].iter().zip(aggs[1].iter()) {
                        let a = a0.mul_per_rel();
                        let b = a1.mul_per_rel();
                        let gap = 100.0 * (a - b).abs() / (0.5 * (a + b)).max(1e-9);
                        if gap > max_aa_gap_pct {
                            max_aa_gap_pct = gap;
                        }
                    }

                    cell_jsons.push(format_cell_json(
                        inst,
                        m,
                        t,
                        fb.c_top,
                        rspec.name,
                        rspec.n_sat + rspec.n_unsat_generic + rspec.n_unsat_one_violator,
                        cell_mismatches,
                        cell_gparity,
                        &aggs[0],
                        &aggs[1],
                    ));
                }

                // sat_repeated edge-case control (20 per cell per seed set)
                for seed_set in 0..2u64 {
                    let mut rep_rng =
                        SplitMix64::from_seed(derive_seed(inst_idx, m, t, 9, seed_set, 0xCCCC_0001));
                    let reps = build_sat_repeated_stream(&f, &fb, m, 20, &mut rep_rng);
                    let mut r0 = SplitMix64::from_seed(derive_seed(inst_idx, m, t, 9, seed_set, 1));
                    let mut r1 = SplitMix64::from_seed(derive_seed(inst_idx, m, t, 9, seed_set, 2));
                    let mut r2 = SplitMix64::from_seed(derive_seed(inst_idx, m, t, 9, seed_set, 3));
                    let mut r3 = SplitMix64::from_seed(derive_seed(inst_idx, m, t, 9, seed_set, 4));
                    for c in &reps {
                        total_sat_repeated += 1;
                        let o0 = arm_cz_unfiltered(&mut f, c, &fb, &mut r0);
                        let o1 = arm_graeffe_std_cz(&mut f, c, &fb, &mut r1);
                        let o2 = arm_graeffe_sym_cz(&mut f, c, &fb, &mut r2);
                        let o3 = arm_qring_cz(&mut f, c, &fb, &mut r3);
                        if o0.accept {
                            sat_rep_cz_accepts += 1;
                        }
                        if o1.accept && !o1.defect {
                            sat_rep_gstd_accepts += 1;
                        }
                        if o2.accept {
                            sat_rep_gsym_accepts += 1;
                        }
                        if !o3.accept {
                            sat_rep_qring_rejects += 1;
                        }
                        if o1.accept != o2.accept {
                            total_graeffe_parity_mismatches += 1;
                        }
                    }
                }
            }
        }
    }

    let elapsed_s = t_start.elapsed().as_secs_f64();
    let json = format!(
        concat!(
            "{{\n",
            "  \"study\": \"GRAEFFE-FILTER-20261220\",\n",
            "  \"elapsed_s\": {:.4},\n",
            "  \"summary\": {{\n",
            "    \"cells_per_ratio\": 18,\n",
            "    \"total_squarefree_candidates\": {},\n",
            "    \"total_mismatches\": {},\n",
            "    \"total_graeffe_parity_mismatches\": {},\n",
            "    \"sat_repeated_total\": {},\n",
            "    \"sat_repeated_cz_accepts\": {},\n",
            "    \"sat_repeated_graeffe_std_accepts\": {},\n",
            "    \"sat_repeated_graeffe_sym_accepts\": {},\n",
            "    \"sat_repeated_qring_rejects\": {},\n",
            "    \"graeffe_sym_saving_1_20_min_pct\": {:.4},\n",
            "    \"graeffe_sym_saving_1_20_max_pct\": {:.4},\n",
            "    \"graeffe_sym_saving_1_200_min_pct\": {:.4},\n",
            "    \"graeffe_sym_saving_1_200_max_pct\": {:.4},\n",
            "    \"kummer_graeffe_sym_beats_qring_1_20\": {},\n",
            "    \"kummer_graeffe_sym_beats_qring_1_200\": {},\n",
            "    \"max_aa_gap_pct\": {:.4}\n",
            "  }},\n",
            "  \"cells\": [\n",
            "{}\n",
            "  ]\n",
            "}}\n"
        ),
        elapsed_s,
        total_squarefree_candidates,
        total_mismatches,
        total_graeffe_parity_mismatches,
        total_sat_repeated,
        sat_rep_cz_accepts,
        sat_rep_gstd_accepts,
        sat_rep_gsym_accepts,
        sat_rep_qring_rejects,
        min_saving_sym_1_20,
        max_saving_sym_1_20,
        min_saving_sym_1_200,
        max_saving_sym_1_200,
        kummer_sym_beats_qring_1_20,
        kummer_sym_beats_qring_1_200,
        max_aa_gap_pct,
        cell_jsons.join(",\n"),
    );

    fs::write(&out_path, json).expect("write results-summary.json");
    println!(
        "GRAEFFE-FILTER done in {:.3}s | squarefree={} mismatches={} gparity={} | sym_saving_1:20=[{:.2}%, {:.2}%] sym_saving_1:200=[{:.2}%, {:.2}%] | kummer_sym<qring={}/12 (1:20), {}/12 (1:200) | max_aa_gap={:.2}%",
        elapsed_s,
        total_squarefree_candidates,
        total_mismatches,
        total_graeffe_parity_mismatches,
        min_saving_sym_1_20,
        max_saving_sym_1_20,
        min_saving_sym_1_200,
        max_saving_sym_1_200,
        kummer_sym_beats_qring_1_20,
        kummer_sym_beats_qring_1_200,
        max_aa_gap_pct,
    );
}
