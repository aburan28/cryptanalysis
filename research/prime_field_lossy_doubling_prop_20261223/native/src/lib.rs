#![forbid(unsafe_code)]
//! Zero-dependency verification and benchmark crate for
//! `LOSSY-DOUBLING-PROPAGATION-24B-20261223` (`LEAD-EXO-lossy-object-propagation`).

pub mod fp_ec;
pub mod panel1_doubling;
pub mod panel2_trellis_bp;

use std::fmt::Write as _;
use std::fs;
use std::time::Instant;

use fp_ec::{CURVES, PROJECTION_NAMES};
use panel1_doubling::{run_panel1, Panel1Output, DOUBLING_STEPS_L};
use panel2_trellis_bp::{run_panel2, Panel2Output};

pub struct FullExperimentResults {
    pub elapsed_s: f64,
    pub peak_rss_kb: u64,
    pub falsifier_triggered: bool,
    pub verdict: &'static str,
    pub panel1: Panel1Output,
    pub panel2: Panel2Output,
}

fn read_peak_rss_kb() -> u64 {
    if let Ok(status) = fs::read_to_string("/proc/self/status") {
        for line in status.lines() {
            if let Some(rest) = line.strip_prefix("VmHWM:") {
                if let Some(tok) = rest.split_whitespace().next() {
                    if let Ok(val) = tok.parse::<u64>() {
                        return val;
                    }
                }
            }
        }
    }
    0
}

pub fn run_full_suite() -> FullExperimentResults {
    let start = Instant::now();
    let panel1 = run_panel1();
    let panel2 = run_panel2();
    let elapsed_s = start.elapsed().as_secs_f64();
    let peak_rss_kb = read_peak_rss_kb();

    assert!(
        panel2.all_dlp_verified,
        "100% exact [k_hat]G == Q verification required across all Panel 2b solves"
    );
    assert!(
        panel2.all_sidechannel_sub_1ms,
        "Planted 4-bit side-channel trellis BP must recover scalars in < 1 ms mean wall time"
    );

    let falsifier_p1 = panel1.joint_22_24b_l4_6_exceed_3_5_pairs > 0;
    let falsifier_p2_bits = panel2.max_bp_bit_z_20_24b > 3.5;
    let falsifier_p2_dlp = panel2.min_bp_mitm_over_rho_ops30_20_24b < 1.0
        && panel2.min_bp_mitm_over_rho_wall_20_24b < 1.0;

    let falsifier_triggered = falsifier_p1 || falsifier_p2_bits || falsifier_p2_dlp;
    let verdict = if falsifier_triggered {
        "FALSIFIER-LOSSY-DOUBLING-OR-BP-LEAKAGE"
    } else {
        "OBSTRUCTION-CONFIRMED-RIGIDITY-AND-SPECTRAL-MIXING"
    };

    FullExperimentResults {
        elapsed_s,
        peak_rss_kb,
        falsifier_triggered,
        verdict,
        panel1,
        panel2,
    }
}

pub fn serialize_measurements_json(res: &FullExperimentResults) -> String {
    let mut s = String::with_capacity(65_536);
    let _ = writeln!(s, "{{");
    let _ = writeln!(
        s,
        "  \"experiment_id\": \"LOSSY-DOUBLING-PROPAGATION-24B-20261223\","
    );
    let _ = writeln!(
        s,
        "  \"atlas_lead\": \"LEAD-EXO-lossy-object-propagation\","
    );
    let _ = writeln!(s, "  \"verdict\": \"{}\",", res.verdict);
    let _ = writeln!(
        s,
        "  \"falsifier_triggered\": {},",
        res.falsifier_triggered
    );
    let _ = writeln!(s, "  \"elapsed_s\": {:.6},", res.elapsed_s);
    let _ = writeln!(s, "  \"peak_rss_kb\": {},", res.peak_rss_kb);
    let _ = writeln!(s, "  \"summary\": {{");
    let _ = writeln!(
        s,
        "    \"joint_22_24b_l4_6_exceed_3_5_pairs\": {},",
        res.panel1.joint_22_24b_l4_6_exceed_3_5_pairs
    );
    let _ = writeln!(
        s,
        "    \"max_22b_l4_6_z_perm\": {:.6},",
        res.panel1.max_22b_l4_6_z_perm
    );
    let _ = writeln!(
        s,
        "    \"max_24b_l4_6_z_perm\": {:.6},",
        res.panel1.max_24b_l4_6_z_perm
    );
    let _ = writeln!(
        s,
        "    \"legacy_p39119_with_rep_top3x_z\": {:.6},",
        res.panel1.legacy_p39119_replay.with_rep_top3x_z_perm
    );
    let _ = writeln!(
        s,
        "    \"legacy_p39119_random_bij_z\": {:.6},",
        res.panel1.legacy_p39119_replay.with_rep_random_bij_z_perm
    );
    let _ = writeln!(
        s,
        "    \"legacy_p39119_dedup_top3x_z\": {:.6},",
        res.panel1.legacy_p39119_replay.dedup_top3x_z_perm
    );
    let _ = writeln!(
        s,
        "    \"max_bp_bit_z_20_24b\": {:.6},",
        res.panel2.max_bp_bit_z_20_24b
    );
    let _ = writeln!(
        s,
        "    \"min_bp_mitm_over_rho_ops30_20_24b\": {:.6},",
        res.panel2.min_bp_mitm_over_rho_ops30_20_24b
    );
    let _ = writeln!(
        s,
        "    \"min_bp_mitm_over_rho_wall_20_24b\": {:.6},",
        res.panel2.min_bp_mitm_over_rho_wall_20_24b
    );
    let _ = writeln!(
        s,
        "    \"all_1440_dlp_verified\": {},",
        res.panel2.all_dlp_verified
    );
    let _ = writeln!(
        s,
        "    \"all_sidechannel_sub_1ms\": {}",
        res.panel2.all_sidechannel_sub_1ms
    );
    let _ = writeln!(s, "  }},");

    let _ = writeln!(s, "  \"curves\": [");
    for (i, c) in CURVES.iter().enumerate() {
        let comma = if i + 1 < CURVES.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"id\": \"{}\", \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"j\": {}, \"gx\": {}, \"gy\": {}}}{}",
            c.id, c.bits, c.p, c.a, c.b, c.n, c.j, c.gx, c.gy, comma
        );
    }
    let _ = writeln!(s, "  ],");

    let _ = writeln!(s, "  \"projections\": [");
    for (i, pr) in PROJECTION_NAMES.iter().enumerate() {
        let comma = if i + 1 < PROJECTION_NAMES.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(s, "    \"{}\"{}", pr, comma);
    }
    let _ = writeln!(s, "  ],");

    // Panel 1a step summaries (`25` `(bits, L)` cells)
    let _ = writeln!(s, "  \"panel1a_step_summaries\": [");
    for (i, cell) in res.panel1.step_summaries.iter().enumerate() {
        let comma = if i + 1 < res.panel1.step_summaries.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(
            s,
            "    {{\"bits\": {}, \"p\": {}, \"L\": {}, \"self_z_perm\": [{:.4}, {:.4}, {:.4}, {:.4}, {:.4}, {:.4}], \"self_mi_bits\": [{:.6}, {:.6}, {:.6}, {:.6}, {:.6}, {:.6}], \"self_sigma2\": [{:.6}, {:.6}, {:.6}, {:.6}, {:.6}, {:.6}], \"self_markov_tv\": [{:.9}, {:.9}, {:.9}, {:.9}, {:.9}, {:.9}], \"max_self_z_perm\": {:.4}, \"max_disjoint_z_perm\": {:.4}, \"max_disjoint_pair\": [\"{}\", \"{}\"], \"max_all36_z_perm\": {:.4}, \"max_all36_z_chi2\": {:.4}}}{}",
            cell.bits,
            cell.p,
            cell.step_l,
            cell.self_z_perm_by_proj[0],
            cell.self_z_perm_by_proj[1],
            cell.self_z_perm_by_proj[2],
            cell.self_z_perm_by_proj[3],
            cell.self_z_perm_by_proj[4],
            cell.self_z_perm_by_proj[5],
            cell.self_mi_bits_by_proj[0],
            cell.self_mi_bits_by_proj[1],
            cell.self_mi_bits_by_proj[2],
            cell.self_mi_bits_by_proj[3],
            cell.self_mi_bits_by_proj[4],
            cell.self_mi_bits_by_proj[5],
            cell.self_sigma2_by_proj[0],
            cell.self_sigma2_by_proj[1],
            cell.self_sigma2_by_proj[2],
            cell.self_sigma2_by_proj[3],
            cell.self_sigma2_by_proj[4],
            cell.self_sigma2_by_proj[5],
            cell.self_markov_tv_by_proj[0],
            cell.self_markov_tv_by_proj[1],
            cell.self_markov_tv_by_proj[2],
            cell.self_markov_tv_by_proj[3],
            cell.self_markov_tv_by_proj[4],
            cell.self_markov_tv_by_proj[5],
            cell.max_self_z_perm,
            cell.max_disjoint_z_perm,
            cell.max_disjoint_pair.0,
            cell.max_disjoint_pair.1,
            cell.max_all36_z_perm,
            cell.max_all36_z_chi2,
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 1b ablation cells (`10` `(bits, stream)` cells + `legacy_p39119_replay`)
    let _ = writeln!(s, "  \"panel1b_ablation\": [");
    for (i, cell) in res.panel1.ablation_cells.iter().enumerate() {
        let comma = if i + 1 < res.panel1.ablation_cells.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(
            s,
            "    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"stream\": \"{}\", \"m_eff_kummer\": {}, \"oversample_ratio\": {:.4}, \"legacy_with_rep_x_msb4_z\": {:.4}, \"legacy_with_rep_max6_z\": {:.4}, \"random_bijection_with_rep_z\": {:.4}, \"kummer_dedup_x_msb4_z\": {:.4}, \"kummer_dedup_max6_z\": {:.4}, \"zn_pos_ctrl_steps_L\": [{}, {}, {}, {}, {}], \"zn_pos_ctrl_mi_bits\": [{:.5}, {:.5}, {:.5}, {:.5}, {:.5}], \"zn_pos_ctrl_z_perm\": [{:.2}, {:.2}, {:.2}, {:.2}, {:.2}]}}{}",
            cell.bits,
            cell.p,
            cell.n,
            cell.stream,
            cell.m_eff_kummer,
            cell.oversample_ratio_n_over_meff,
            cell.legacy_with_rep_x_msb4_z_perm,
            cell.legacy_with_rep_max6_z_perm,
            cell.random_bijection_with_rep_z_perm,
            cell.kummer_dedup_x_msb4_z_perm,
            cell.kummer_dedup_max6_z_perm,
            DOUBLING_STEPS_L[0],
            DOUBLING_STEPS_L[1],
            DOUBLING_STEPS_L[2],
            DOUBLING_STEPS_L[3],
            DOUBLING_STEPS_L[4],
            cell.zn_pos_ctrl_mi_bits_l1_to_6[0],
            cell.zn_pos_ctrl_mi_bits_l1_to_6[1],
            cell.zn_pos_ctrl_mi_bits_l1_to_6[2],
            cell.zn_pos_ctrl_mi_bits_l1_to_6[3],
            cell.zn_pos_ctrl_mi_bits_l1_to_6[4],
            cell.zn_pos_ctrl_z_perm_l1_to_6[0],
            cell.zn_pos_ctrl_z_perm_l1_to_6[1],
            cell.zn_pos_ctrl_z_perm_l1_to_6[2],
            cell.zn_pos_ctrl_z_perm_l1_to_6[3],
            cell.zn_pos_ctrl_z_perm_l1_to_6[4],
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    let rep = &res.panel1.legacy_p39119_replay;
    let _ = writeln!(
        s,
        "  \"legacy_p39119_replay\": {{\"p\": {}, \"a\": {}, \"b\": {}, \"distinct_canonical_pts\": {}, \"n_samples\": {}, \"with_rep_top3x_mi_bits\": {:.6}, \"with_rep_top3x_z_perm\": {:.4}, \"with_rep_random_bij_z_perm\": {:.4}, \"dedup_top3x_mi_bits\": {:.6}, \"dedup_top3x_z_perm\": {:.4}}},",
        rep.p,
        rep.a,
        rep.b,
        rep.distinct_canonical_pts,
        rep.n_samples,
        rep.with_rep_top3x_mi_bits,
        rep.with_rep_top3x_z_perm,
        rep.with_rep_random_bij_z_perm,
        rep.dedup_top3x_mi_bits,
        rep.dedup_top3x_z_perm
    );

    // Panel 2a bit-audit cells + pooled summaries
    let _ = writeln!(s, "  \"panel2a_bp_bit_audit\": [");
    for (i, cell) in res.panel2.bit_audit_cells.iter().enumerate() {
        let comma = if i + 1 < res.panel2.bit_audit_cells.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(
            s,
            "    {{\"bits\": {}, \"p\": {}, \"stream\": \"{}\", \"n_scalars\": {}, \"total_bits\": {}, \"pooled_bit_accuracy\": {:.6}, \"pooled_mean_prob_bias\": {:.6}, \"pooled_z_vs_half\": {:.4}, \"msb_bit_accuracy\": {:.6}, \"interior_bit_accuracy\": {:.6}, \"lsb_bit_accuracy\": {:.6}, \"acc_by_proj\": [{:.5}, {:.5}, {:.5}, {:.5}, {:.5}, {:.5}], \"z_by_proj\": [{:.3}, {:.3}, {:.3}, {:.3}, {:.3}, {:.3}]}}{}",
            cell.bits,
            cell.p,
            cell.stream,
            cell.n_scalars,
            cell.total_bits,
            cell.pooled_bit_accuracy,
            cell.pooled_mean_prob_bias,
            cell.pooled_z_vs_half,
            cell.msb_bit_accuracy,
            cell.interior_bit_accuracy,
            cell.lsb_bit_accuracy,
            cell.acc_by_proj[0],
            cell.acc_by_proj[1],
            cell.acc_by_proj[2],
            cell.acc_by_proj[3],
            cell.acc_by_proj[4],
            cell.acc_by_proj[5],
            cell.z_by_proj[0],
            cell.z_by_proj[1],
            cell.z_by_proj[2],
            cell.z_by_proj[3],
            cell.z_by_proj[4],
            cell.z_by_proj[5],
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    let _ = writeln!(s, "  \"panel2a_bp_bit_audit_pooled\": [");
    for (i, cell) in res.panel2.bit_audit_pooled.iter().enumerate() {
        let comma = if i + 1 < res.panel2.bit_audit_pooled.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(
            s,
            "    {{\"bits\": {}, \"p\": {}, \"total_scalars\": {}, \"total_bits\": {}, \"pooled_bit_accuracy\": {:.6}, \"pooled_mean_prob_bias\": {:.6}, \"pooled_z_vs_half\": {:.4}, \"max_single_proj_z_vs_half\": {:.4}}}{}",
            cell.bits,
            cell.p,
            cell.total_scalars,
            cell.total_bits,
            cell.pooled_bit_accuracy,
            cell.pooled_mean_prob_bias,
            cell.pooled_z_vs_half,
            cell.max_single_proj_z_vs_half,
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 2b blind ECDLP comparison
    let _ = writeln!(s, "  \"panel2b_blind_ecdlp\": [");
    for (i, cell) in res.panel2.dlp_cells.iter().enumerate() {
        let comma = if i + 1 < res.panel2.dlp_cells.len() {
            ","
        } else {
            ""
        };
        let m = &cell.endpoint_bp_mitm;
        let r = &cell.cyclefree_pollard_rho;
        let sc = &cell.planted_sidechannel_bp;
        let _ = writeln!(
            s,
            "    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"stream\": \"{}\", \"solves\": {}, \"bp_mitm_verified\": {}, \"bp_mitm_mean_ops30\": {:.2}, \"bp_mitm_mean_steps\": {:.2}, \"bp_mitm_mean_wall_ns\": {:.1}, \"bp_mitm_rank_quantile\": {:.5}, \"rho_verified\": {}, \"rho_mean_ops30\": {:.2}, \"rho_mean_steps\": {:.2}, \"rho_mean_wall_ns\": {:.1}, \"rho_steps_over_sqrtn\": {:.4}, \"sidechannel_verified\": {}, \"sidechannel_mean_ops30\": {:.2}, \"sidechannel_mean_steps\": {:.2}, \"sidechannel_mean_wall_ns\": {:.1}, \"sidechannel_max_wall_ns\": {}, \"sidechannel_mean_frontier_width\": {:.4}, \"bp_mitm_over_rho_ops30\": {:.4}, \"bp_mitm_over_rho_wall\": {:.4}}}{}",
            cell.bits,
            cell.p,
            cell.n,
            cell.stream,
            m.total_solves,
            m.exact_verified,
            m.mean_ops30,
            m.mean_steps,
            m.mean_wall_ns,
            m.extra_metric,
            r.exact_verified,
            r.mean_ops30,
            r.mean_steps,
            r.mean_wall_ns,
            r.extra_metric,
            sc.exact_verified,
            sc.mean_ops30,
            sc.mean_steps,
            sc.mean_wall_ns,
            sc.max_wall_ns,
            sc.extra_metric,
            cell.bp_mitm_over_rho_ops30,
            cell.bp_mitm_over_rho_wall,
            comma
        );
    }
    let _ = writeln!(s, "  ]");
    let _ = writeln!(s, "}}");
    s
}

#[cfg(test)]
mod tests {
    use super::fp_ec::{
        batch_invert_counted, ec_add, ec_on_curve, ec_scalar_mul, fp_inv, fp_mul, fp_pow,
        legendre_bit, AffinePoint, ByteWindowTable, OpCounter, SplitMix64, CURVES,
    };
    use super::panel1_doubling::{analyze_contingency, markov_power_max_tv};
    use super::panel2_trellis_bp::{
        generate_sidechannel_tags, solve_cyclefree_pollard_rho, solve_endpoint_bp_mitm,
        solve_planted_sidechannel_bp, TransitionModel,
    };

    fn is_prime_u64(n: u64) -> bool {
        if n < 2 {
            return false;
        }
        if n.is_multiple_of(2) {
            return n == 2;
        }
        let mut d = 3u64;
        while d * d <= n {
            if n.is_multiple_of(d) {
                return false;
            }
            d += 2;
        }
        true
    }

    #[test]
    fn test_canonical_curves_ordinary_prime_order() {
        for c in &CURVES {
            assert!(is_prime_u64(c.p), "p must be prime for {}", c.id);
            assert!(is_prime_u64(c.n), "n must be prime for {}", c.id);
            assert_ne!(c.n, c.p, "curve must be ordinary for {}", c.id);
            assert!(c.p > (1u64 << (c.bits - 1)) && c.p < (1u64 << c.bits));
            assert!(c.n > (1u64 << c.bits), "n > 2^b required for injective b-bit scalars");
            assert!(c.j != 0 && c.j != (1728 % c.p));
            let g = AffinePoint::new(c.gx, c.gy);
            assert!(!g.inf && ec_on_curve(g, c));
            assert!(ec_scalar_mul(c.n, g, c.a, c.p).inf);
            assert!(!ec_scalar_mul(c.n - 1, g, c.a, c.p).inf);
        }
    }

    #[test]
    fn test_jacobi_legendre_matches_euler_exhaustively_c16() {
        let p = CURVES[0].p;
        for v in 0..p {
            let euler = if v == 0 {
                0
            } else if fp_pow(v, (p - 1) / 2, p) == 1 {
                1
            } else {
                0
            };
            assert_eq!(legendre_bit(v, p), euler, "mismatch at v={v}");
        }
    }

    #[test]
    fn test_batch_inversion_and_window_table() {
        let c = &CURVES[1];
        let mut rng = SplitMix64::new(42);
        let mut vals = [0u64; 16];
        for (i, slot) in vals.iter_mut().enumerate() {
            *slot = if i == 5 {
                0
            } else {
                rng.next_range_inclusive(1, c.p - 1)
            };
        }
        let mut out = [0u64; 16];
        let mut ops = OpCounter::default();
        batch_invert_counted(&vals, &mut out, c.p, &mut ops);
        assert_eq!(ops.inv, 1);
        assert_eq!(ops.mul, 3 * (15 - 1));
        for i in 0..16 {
            if vals[i] == 0 {
                assert_eq!(out[i], 0);
            } else {
                assert_eq!(fp_mul(vals[i], out[i], c.p), 1);
                assert_eq!(out[i], fp_inv(vals[i], c.p));
            }
        }

        let win = ByteWindowTable::new(c);
        let g = AffinePoint::new(c.gx, c.gy);
        for _ in 0..20 {
            let k = rng.next_range_inclusive(1, (1u64 << c.bits) - 1);
            let p1 = win.mul(k);
            let p2 = ec_scalar_mul(k, g, c.a, c.p);
            assert_eq!(p1, p2);
            assert!(ec_on_curve(p1, c));
        }
    }

    #[test]
    fn test_contingency_and_markov_contraction() {
        let mut rng = SplitMix64::new(12345);
        // Independent uniform 16-state sample
        let us: Vec<u8> = (0..4096).map(|_| (rng.next_u64() & 15) as u8).collect();
        let vs: Vec<u8> = (0..4096).map(|_| (rng.next_u64() & 15) as u8).collect();
        let res = analyze_contingency(&us, &vs, 16, 32, &mut rng);
        assert!(res.z_perm.abs() < 4.0);
        let tv1 = markov_power_max_tv(&us, &vs, 1);
        let tv4 = markov_power_max_tv(&us, &vs, 4);
        assert!(tv4 < tv1 * 0.1);
    }

    #[test]
    fn test_all_three_ecdlp_solvers_exact_recovery() {
        for c in &CURVES[..3] {
            let mut rng = SplitMix64::new(0x7777 ^ (c.bits as u64));
            let model = TransitionModel::calibrate(c, &mut rng);
            let g = AffinePoint::new(c.gx, c.gy);
            for t in 0..4 {
                let k = rng.next_range_inclusive(1, (1u64 << c.bits) - 1);
                if k == c.n - (1u64 << c.bits) {
                    continue;
                }
                let q = ec_scalar_mul(k, g, c.a, c.p);
                let tags = generate_sidechannel_tags(c, k);

                let r_mitm = solve_endpoint_bp_mitm(c, &model, q);
                assert_eq!(ec_scalar_mul(r_mitm.k_hat, g, c.a, c.p), q);

                let r_rho = solve_cyclefree_pollard_rho(c, q, 0x1234 + (t as u64));
                assert_eq!(ec_scalar_mul(r_rho.k_hat, g, c.a, c.p), q);

                let r_sc = solve_planted_sidechannel_bp(c, q, &tags);
                assert_eq!(r_sc.k_hat, k);
                assert_eq!(ec_add(ec_scalar_mul(r_sc.k_hat, g, c.a, c.p), AffinePoint::INFINITY, c.a, c.p), q);
            }
        }
    }
}
