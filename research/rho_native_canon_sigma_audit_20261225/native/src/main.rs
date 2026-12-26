#![forbid(unsafe_code)]

mod f2_131;
mod f2_small;
mod fp64;
mod panel1;
mod panel2;
mod panel3;
mod rng;

use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::time::Instant;

use panel2::RungSpec;
use panel3::PrimeCurveSpec;

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::from("SEEDS.json");
    let mut out_path = String::from("results/measurements.json");
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args[i].clone();
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }

    let wall_t0 = Instant::now();
    let raw = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let root = rng::parse_json(&raw);

    // Parse Panel 1 parameters.
    let p1_cfg = root.get("panel1_ecc2k130");
    let p1 = panel1::run_panel1(
        p1_cfg.get("normal_basis_gen_hex").as_hex_u64(),
        p1_cfg.get("rounds").as_usize(),
        p1_cfg.get("batches_per_round").as_usize(),
        p1_cfg.get("dp_log2_inv_rate").as_u64() as u32,
        p1_cfg.get("calib_ops").as_usize(),
        p1_cfg.get("init_seed").as_u64(),
        p1_cfg.get("table_seed").as_u64(),
    );

    // Parse Panel 2 parameters.
    let p2_cfg = root.get("panel2_koblitz_e2e");
    let mut rungs = Vec::new();
    for item in p2_cfg.get("rungs").as_arr() {
        rungs.push(RungSpec {
            n: item.get("n").as_usize(),
            curve_a: item.get("curve_a").as_u64(),
            irred_poly: item.get("irred_poly_hex").as_hex_u64(),
            normal_gen: item.get("normal_basis_gen_hex").as_hex_u64(),
            subgroup_order: item.get("subgroup_order").as_u64(),
            gen_x: item.get("gen_x_hex").as_hex_u64(),
            gen_y: item.get("gen_y_hex").as_hex_u64(),
            frob_eigenvalue: item.get("frob_eigenvalue").as_u64(),
            solves_per_kernel: item.get("solves_per_kernel").as_usize(),
            dp_bits_quotient: item.get("dp_bits_quotient").as_u64() as u32,
            dp_bits_plain: item.get("dp_bits_plain").as_u64() as u32,
        });
    }
    let p2 = panel2::run_panel2(
        &rungs,
        p2_cfg.get("target_scalar_seed").as_u64(),
        p2_cfg.get("walk_start_seed").as_u64(),
        p2_cfg.get("table_seed").as_u64(),
        &p1,
    );

    // Parse Panel 3 parameters.
    let p3_cfg = root.get("panel3_fp64_prime");
    let mut p3_curves = Vec::new();
    for item in p3_cfg.get("curves").as_arr() {
        p3_curves.push(PrimeCurveSpec {
            bits: item.get("bits").as_usize(),
            p: item.get("p").as_u64(),
            a: item.get("a").as_u64(),
            b: item.get("b").as_u64(),
            order: item.get("order").as_u64(),
            gen_x: item.get("gen_x").as_u64(),
            gen_y: item.get("gen_y").as_u64(),
            dp_bits: item.get("dp_bits").as_u64() as u32,
        });
    }
    let p3 = panel3::run_panel3(
        &p3_curves,
        p3_cfg.get("bench_rounds").as_usize(),
        p3_cfg.get("bench_batches_per_round").as_usize(),
        p3_cfg.get("solves_per_rung").as_usize(),
        p3_cfg.get("target_scalar_seed").as_u64(),
        p3_cfg.get("walk_start_seed").as_u64(),
        p3_cfg.get("table_seed").as_u64(),
    );

    let total_wall_ms = wall_t0.elapsed().as_millis() as u64;

    let aa_tol = p1_cfg.get("aa_tolerance_pct").as_f64();
    let p3_aa_tol = p3_cfg.get("aa_tolerance_pct").as_f64();

    let all_p1_ok = p1.basis_iso_passed == p1.basis_iso_checked
        && p1.canon_invariance_passed == p1.canon_invariance_checked
        && p1.equivariance_passed == p1.equivariance_checked
        && p1.ref_add_passed == p1.ref_add_checked
        && p1.kernels.iter().all(|k| k.on_curve_verified == k.total_lanes)
        && p1.aa_drift_pct <= aa_tol;
    let all_p2_ok = p2.total_solves_verified == p2.total_solves;
    let all_p3_ok = p3.total_bit_mismatches == 0
        && p3.total_solves_verified_branching == p3.total_solves_per_kernel
        && p3.total_solves_verified_branchfree == p3.total_solves_per_kernel
        && p3.max_aa_drift_pct <= p3_aa_tol;
    let falsifier_triggered = !(all_p1_ok
        && all_p2_ok
        && all_p3_ok
        && p1.bailey_sigma_vs_floor_ratio < 1.5
        && p1.rot_inv_vs_floor_ratio < 1.5);

    // Serialize structured JSON (zero-dependency manual formatter).
    let mut j = String::with_capacity(32768);
    let _ = writeln!(j, "{{");
    let _ = writeln!(j, "  \"study_id\": \"EXP-RHO-NATIVE-CANON-SIGMA-001\",");
    let _ = writeln!(j, "  \"p1_design_c_vs_floor_ratio\": {:.6},", p1.design_c_vs_floor_ratio);
    let _ = writeln!(j, "  \"p1_bailey_sigma_vs_floor_ratio\": {:.6},", p1.bailey_sigma_vs_floor_ratio);
    let _ = writeln!(j, "  \"p1_rot_inv_vs_floor_ratio\": {:.6},", p1.rot_inv_vs_floor_ratio);
    let _ = writeln!(j, "  \"p1_class_signed_vs_floor_ratio\": {:.6},", p1.class_signed_vs_floor_ratio);
    let _ = writeln!(j, "  \"p1_v3_table_vs_floor_ratio\": {:.6},", p1.v3_table_vs_floor_ratio);
    let _ = writeln!(j, "  \"p2_koblitz_e2e_exact_rate\": {:.6},", p2.exact_solve_rate);
    let _ = writeln!(j, "  \"p3_fp64_branchfree_speedup\": {:.6},", p3.geom_mean_speedup);
    let _ = writeln!(j, "  \"falsifier_triggered\": {},", falsifier_triggered);
    let _ = writeln!(j, "  \"total_wall_ms\": {},", total_wall_ms);

    // Panel 1
    let _ = writeln!(j, "  \"panel1\": {{");
    let _ = writeln!(j, "    \"wall_ms\": {},", p1.wall_ms);
    let _ = writeln!(j, "    \"aa_run_a_ns\": {:.4},", p1.aa_run_a_ns);
    let _ = writeln!(j, "    \"aa_run_b_ns\": {:.4},", p1.aa_run_b_ns);
    let _ = writeln!(j, "    \"aa_drift_pct\": {:.4},", p1.aa_drift_pct);
    let _ = writeln!(j, "    \"basis_iso_checked\": {},", p1.basis_iso_checked);
    let _ = writeln!(j, "    \"basis_iso_passed\": {},", p1.basis_iso_passed);
    let _ = writeln!(j, "    \"canon_invariance_checked\": {},", p1.canon_invariance_checked);
    let _ = writeln!(j, "    \"canon_invariance_passed\": {},", p1.canon_invariance_passed);
    let _ = writeln!(j, "    \"equivariance_checked\": {},", p1.equivariance_checked);
    let _ = writeln!(j, "    \"equivariance_passed\": {},", p1.equivariance_passed);
    let _ = writeln!(j, "    \"ref_add_checked\": {},", p1.ref_add_checked);
    let _ = writeln!(j, "    \"ref_add_passed\": {},", p1.ref_add_passed);
    let _ = writeln!(j, "    \"calib\": {{");
    let _ = writeln!(j, "      \"fmul_ns\": {:.4},", p1.calib.fmul_ns);
    let _ = writeln!(j, "      \"fsqr_ns\": {:.4},", p1.calib.fsqr_ns);
    let _ = writeln!(j, "      \"finv_ns\": {:.4},", p1.calib.finv_ns);
    let _ = writeln!(j, "      \"batch_inv_w64_lane_ns\": {:.4},", p1.calib.batch_inv_w64_lane_ns);
    let _ = writeln!(j, "      \"p2n_ns\": {:.4},", p1.calib.p2n_ns);
    let _ = writeln!(j, "      \"canon2_orbit_ns\": {:.4},", p1.calib.canon2_orbit_ns);
    let _ = writeln!(j, "      \"canon_poly131_ns\": {:.4},", p1.calib.canon_poly131_ns);
    let _ = writeln!(j, "      \"fmul_u64_ops\": {},", p1.calib.fmul_u64_ops);
    let _ = writeln!(j, "      \"fsqr_u64_ops\": {},", p1.calib.fsqr_u64_ops);
    let _ = writeln!(j, "      \"finv_u64_ops\": {},", p1.calib.finv_u64_ops);
    let _ = writeln!(j, "      \"batch_inv_w64_lane_u64_ops\": {:.4},", p1.calib.batch_inv_w64_lane_u64_ops);
    let _ = writeln!(j, "      \"canon2_orbit_u64_ops\": {}", p1.calib.canon2_orbit_u64_ops);
    let _ = writeln!(j, "    }},");
    let _ = writeln!(j, "    \"kernels\": [");
    for (ki, k) in p1.kernels.iter().enumerate() {
        let comma = if ki + 1 < p1.kernels.len() { "," } else { "" };
        let rounds_str: Vec<String> = k.round_ns_per_step.iter().map(|v| format!("{v:.3}")).collect();
        let _ = writeln!(j, "      {{");
        let _ = writeln!(j, "        \"name\": \"{}\",", k.name);
        let _ = writeln!(j, "        \"ns_per_step\": {:.4},", k.ns_per_step);
        let _ = writeln!(j, "        \"round_ns_per_step\": [{}],", rounds_str.join(", "));
        let _ = writeln!(j, "        \"fmul_equiv_wall\": {:.4},", k.fmul_equiv_wall);
        let _ = writeln!(j, "        \"ratio_vs_floor_wall\": {:.4},", k.ratio_vs_floor_wall);
        let _ = writeln!(j, "        \"u64_ops_per_step\": {:.2},", k.u64_ops_per_step);
        let _ = writeln!(j, "        \"fmul_equiv_u64_ops\": {:.4},", k.fmul_equiv_u64_ops);
        let _ = writeln!(j, "        \"ratio_vs_floor_u64_ops\": {:.4},", k.ratio_vs_floor_u64_ops);
        let _ = writeln!(j, "        \"dp_hits\": {},", k.dp_hits);
        let _ = writeln!(j, "        \"on_curve_verified\": {},", k.on_curve_verified);
        let _ = writeln!(j, "        \"total_lanes\": {}", k.total_lanes);
        let _ = writeln!(j, "      }}{comma}");
    }
    let _ = writeln!(j, "    ]");
    let _ = writeln!(j, "  }},");

    // Panel 2
    let _ = writeln!(j, "  \"panel2\": {{");
    let _ = writeln!(j, "    \"wall_ms\": {},", p2.wall_ms);
    let _ = writeln!(j, "    \"total_solves_verified\": {},", p2.total_solves_verified);
    let _ = writeln!(j, "    \"total_solves\": {},", p2.total_solves);
    let _ = writeln!(j, "    \"exact_solve_rate\": {:.6},", p2.exact_solve_rate);
    let _ = writeln!(j, "    \"rows\": [");
    for (ri, r) in p2.rows.iter().enumerate() {
        let comma = if ri + 1 < p2.rows.len() { "," } else { "" };
        let _ = writeln!(j, "      {{");
        let _ = writeln!(j, "        \"kernel\": \"{}\",", r.kernel);
        let _ = writeln!(j, "        \"n\": {},", r.n);
        let _ = writeln!(j, "        \"subgroup_order\": {},", r.subgroup_order);
        let _ = writeln!(j, "        \"solves_verified\": {},", r.solves_verified);
        let _ = writeln!(j, "        \"solves_total\": {},", r.solves_total);
        let _ = writeln!(j, "        \"mean_steps\": {:.3},", r.mean_steps);
        let _ = writeln!(j, "        \"median_steps\": {:.3},", r.median_steps);
        let _ = writeln!(j, "        \"ideal_floor_steps\": {:.3},", r.ideal_floor_steps);
        let _ = writeln!(j, "        \"walk_constant_c\": {:.4},", r.walk_constant_c);
        let _ = writeln!(j, "        \"speedup_vs_plain\": {:.4},", r.speedup_vs_plain);
        let _ = writeln!(j, "        \"theoretical_sqrt_2n\": {:.4},", r.theoretical_sqrt_2n);
        let _ = writeln!(j, "        \"branch_entropy_norm\": {:.5},", r.branch_entropy_norm);
        let _ = writeln!(j, "        \"num_branches\": {}", r.num_branches);
        let _ = writeln!(j, "      }}{comma}");
    }
    let _ = writeln!(j, "    ],");
    let _ = writeln!(j, "    \"projected_ecc2k130_ranking\": [");
    for (ri, r) in p2.projected_ecc2k130_ranking.iter().enumerate() {
        let comma = if ri + 1 < p2.projected_ecc2k130_ranking.len() { "," } else { "" };
        let _ = writeln!(j, "      {{");
        let _ = writeln!(j, "        \"rank\": {},", r.rank);
        let _ = writeln!(j, "        \"kernel\": \"{}\",", r.kernel);
        let _ = writeln!(j, "        \"ecc2k130_ns_per_step\": {:.4},", r.ecc2k130_ns_per_step);
        let _ = writeln!(j, "        \"n43_walk_constant_c\": {:.4},", r.n43_walk_constant_c);
        let _ = writeln!(j, "        \"orbit_sqrt_factor\": {:.4},", r.orbit_sqrt_factor);
        let _ = writeln!(j, "        \"projected_rel_ns_per_solve\": {:.4}", r.projected_rel_ns_per_solve);
        let _ = writeln!(j, "      }}{comma}");
    }
    let _ = writeln!(j, "    ]");
    let _ = writeln!(j, "  }},");

    // Panel 3
    let _ = writeln!(j, "  \"panel3\": {{");
    let _ = writeln!(j, "    \"wall_ms\": {},", p3.wall_ms);
    let _ = writeln!(j, "    \"geom_mean_speedup\": {:.4},", p3.geom_mean_speedup);
    let _ = writeln!(j, "    \"max_aa_drift_pct\": {:.4},", p3.max_aa_drift_pct);
    let _ = writeln!(j, "    \"total_bit_mismatches\": {},", p3.total_bit_mismatches);
    let _ = writeln!(j, "    \"total_solves_verified_branching\": {},", p3.total_solves_verified_branching);
    let _ = writeln!(j, "    \"total_solves_verified_branchfree\": {},", p3.total_solves_verified_branchfree);
    let _ = writeln!(j, "    \"total_solves_per_kernel\": {},", p3.total_solves_per_kernel);
    let _ = writeln!(j, "    \"ols_log2_slope\": {:.5},", p3.ols_log2_slope);
    let _ = writeln!(j, "    \"rungs\": [");
    for (ri, r) in p3.rungs.iter().enumerate() {
        let comma = if ri + 1 < p3.rungs.len() { "," } else { "" };
        let _ = writeln!(j, "      {{");
        let _ = writeln!(j, "        \"bits\": {},", r.bits);
        let _ = writeln!(j, "        \"p\": {},", r.p);
        let _ = writeln!(j, "        \"order\": {},", r.order);
        let _ = writeln!(j, "        \"branching_ns_per_step\": {:.4},", r.branching_ns_per_step);
        let _ = writeln!(j, "        \"branchfree_ns_per_step\": {:.4},", r.branchfree_ns_per_step);
        let _ = writeln!(j, "        \"speedup_ratio\": {:.4},", r.speedup_ratio);
        let _ = writeln!(j, "        \"aa_drift_pct\": {:.4},", r.aa_drift_pct);
        let _ = writeln!(j, "        \"bit_identical_steps_checked\": {},", r.bit_identical_steps_checked);
        let _ = writeln!(j, "        \"bit_identical_mismatches\": {},", r.bit_identical_mismatches);
        let _ = writeln!(j, "        \"solves_branching_verified\": {},", r.solves_branching_verified);
        let _ = writeln!(j, "        \"solves_branchfree_verified\": {},", r.solves_branchfree_verified);
        let _ = writeln!(j, "        \"solves_total\": {},", r.solves_total);
        let _ = writeln!(j, "        \"mean_steps_branching\": {:.3},", r.mean_steps_branching);
        let _ = writeln!(j, "        \"mean_steps_branchfree\": {:.3},", r.mean_steps_branchfree);
        let _ = writeln!(j, "        \"step_count_ratio\": {:.6},", r.step_count_ratio);
        let _ = writeln!(j, "        \"ideal_neg_floor_steps\": {:.3},", r.ideal_neg_floor_steps);
        let _ = writeln!(j, "        \"walk_constant_c\": {:.4}", r.walk_constant_c);
        let _ = writeln!(j, "      }}{comma}");
    }
    let _ = writeln!(j, "    ]");
    let _ = writeln!(j, "  }}");
    let _ = writeln!(j, "}}");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output dir");
        }
    }
    fs::write(&out_path, &j).expect("write measurements.json");

    eprintln!(
        "DONE in {} ms | P1 design_c/floor={:.3}x bailey/floor={:.3}x rot_inv/floor={:.3}x v3/floor={:.3}x AA={:.2}% | P2 {}/{} ({:.1}%) | P3 bf_speedup={:.3}x mismatches={} {}/{} slope={:.4} | falsifier={}",
        total_wall_ms,
        p1.design_c_vs_floor_ratio,
        p1.bailey_sigma_vs_floor_ratio,
        p1.rot_inv_vs_floor_ratio,
        p1.v3_table_vs_floor_ratio,
        p1.aa_drift_pct,
        p2.total_solves_verified,
        p2.total_solves,
        100.0 * p2.exact_solve_rate,
        p3.geom_mean_speedup,
        p3.total_bit_mismatches,
        p3.total_solves_verified_branchfree,
        p3.total_solves_per_kernel,
        p3.ols_log2_slope,
        falsifier_triggered
    );
}

#[cfg(test)]
mod tests {
    use super::f2_131::{autocorr_key_131, batch_inv_131, clmul64, v3_phase_and_pivot_131, BasisCtx131, Fe131, Pt131, N131, TOP_MASK};
    use super::f2_small::{Field2Small, KoblitzSmall};
    use super::fp64::{CurveFp64, MontFp64};
    use super::rng::SplitMix64;

    #[test]
    fn test_clmul64_bit_exact() {
        let mut rng = SplitMix64::new(12345);
        for _ in 0..256 {
            let a = rng.next_u64();
            let b = rng.next_u64();
            let (lo, hi) = clmul64(a, b);
            // Reference bit-by-bit carryless multiply in u128.
            let mut ref_p = 0u128;
            for bit in 0..64 {
                if ((b >> bit) & 1) != 0 {
                    ref_p ^= (a as u128) << bit;
                }
            }
            assert_eq!(lo, ref_p as u64);
            assert_eq!(hi, (ref_p >> 64) as u64);
        }
    }

    #[test]
    fn test_fe131_field_axioms_and_batch_inv() {
        let mut rng = SplitMix64::new(67890);
        let mut vals = [Fe131::ZERO; 64];
        let mut pref = [Fe131::ZERO; 64];
        for v in &mut vals {
            let a = Fe131([rng.next_u64(), rng.next_u64(), rng.next_u64() & TOP_MASK]);
            let b = Fe131([rng.next_u64(), rng.next_u64(), rng.next_u64() & TOP_MASK]);
            let c = Fe131([rng.next_u64(), rng.next_u64(), rng.next_u64() & TOP_MASK]);
            assert_eq!(a.mul(b), b.mul(a));
            assert_eq!(a.mul(b.add(c)), a.mul(b).add(a.mul(c)));
            assert_eq!(a.sqr(), a.mul(a));
            assert_eq!(a.mul(a.inv()), Fe131::ONE);
            *v = a;
        }
        let orig = vals;
        batch_inv_131(&mut vals, &mut pref);
        for i in 0..64 {
            assert_eq!(vals[i].mul(orig[i]), Fe131::ONE);
        }
    }

    #[test]
    fn test_normal_basis_131_equivariance_and_autocorr() {
        let ctx = BasisCtx131::new(0x3);
        let mut rng = SplitMix64::new(424242);
        for _ in 0..128 {
            let x = Fe131([rng.next_u64(), rng.next_u64(), rng.next_u64() & TOP_MASK]);
            let nb = ctx.p2n.apply(x);
            assert_eq!(ctx.n2p.apply(nb), x);
            assert_eq!(ctx.p2n.apply(x.sqr()), nb.rotl131_1());
            // Autocorrelation invariance under arbitrary Frobenius shift k.
            let k = (rng.next_u64() as usize) % N131;
            assert_eq!(autocorr_key_131(nb), autocorr_key_131(nb.rotl131(k)));
            // v3 phase shift k(tau(x)) == (k(x) + 1) % 131 and pivot shift.
            let (k0, p0, w0) = v3_phase_and_pivot_131(nb, &ctx.inv_mod131);
            let (k1, p1, w1) = v3_phase_and_pivot_131(nb.rotl131_1(), &ctx.inv_mod131);
            assert_eq!(w0, w1);
            if w0 > 0 && (w0 as usize) < N131 {
                assert_eq!(k1, (k0 + 1) % N131);
                assert_eq!(p1, (p0 + 1) % N131);
                assert_eq!(nb.get_bit(p0), 1);
            }
            // Single-bit y_nb extraction matches full p2n(y).
            let bit_idx = (rng.next_u64() as usize) % N131;
            assert_eq!(ctx.p2n_single_bit(x, bit_idx) as u64, nb.get_bit(bit_idx));
        }
    }

    #[test]
    fn test_ecc2k130_point_addition_and_canon() {
        let ctx = BasisCtx131::new(0x3);
        let mut rng = SplitMix64::new(99999);
        let mut pts = Vec::new();
        while pts.len() < 8 {
            let x = Fe131([rng.next_u64(), rng.next_u64(), rng.next_u64() & TOP_MASK]);
            if let Some(p) = Pt131::from_seed_x(x) {
                pts.push(p);
            }
        }
        for i in 0..4 {
            let sum = pts[2 * i].add_distinct(pts[2 * i + 1]);
            assert!(sum.on_curve());
            assert_eq!(sum.frob(), pts[2 * i].frob().add_distinct(pts[2 * i + 1].frob()));
            assert_eq!(sum.neg(), pts[2 * i].neg().add_distinct(pts[2 * i + 1].neg()));
            let (c1, _, _) = ctx.canon2_orbit(sum);
            let (c2, _, _) = ctx.canon2_orbit(sum.frob().frob().neg());
            assert_eq!(c1, c2);
        }
    }

    #[test]
    fn test_small_koblitz_fields_and_curves() {
        let specs = [
            (23usize, 0u64, 0x800021u64, 2095853u64, 0x727a76u64, 0x5e8aa9u64, 93194u64),
            (29, 0, 0x20000005, 134207651, 0x167c7c6e, 0x13760da, 103828048),
            (37, 0, 0x2000000053, 230603167, 0xa7aa3ba1, 0x8fc2b2566, 11075890),
            (43, 1, 0x80000000059, 4644189029, 0x6efc553ab0, 0x796608c6861, 2736903794),
        ];
        let mut rng = SplitMix64::new(777);
        for (n, a, poly, r, gx, gy, lam) in specs {
            let f = Field2Small::new(n, poly, 0x3);
            for _ in 0..32 {
                let x = rng.next_u64() & f.mask;
                if x == 0 {
                    continue;
                }
                assert_eq!(f.mul(x, f.inv(x)), 1);
                assert_eq!(f.n2p(f.p2n(x)), x);
                assert_eq!(f.p2n(f.sqr(x)), f.rotl(f.p2n(x), 1));
                let nb = f.p2n(x);
                assert_eq!(f.autocorr_key(nb), f.autocorr_key(f.rotl(nb, 7)));
            }
            let c = KoblitzSmall::new(n, a, poly, 0x3, r, gx, gy, lam);
            let p = c.scalar_mul(c.gen, 12345);
            let (cp, rot_j, neg_flip) = c.canon_orbit(p);
            let mut recon = c.frob_pt(p, rot_j);
            if neg_flip {
                recon = recon.neg();
            }
            assert_eq!(cp, recon);
        }
    }

    #[test]
    fn test_fp64_branchfree_bit_identical() {
        let curves = [
            (16777213u64, 3u64, 26u64, 16783423u64, 1u64, 3999439u64),
            (268435399, 3, 2, 268437511, 2, 4),
            (4294967291, 3, 22, 4294956467, 2, 4294967285),
            (68719476731, 3, 72, 68719124699, 1, 54339115293),
        ];
        let mut rng = SplitMix64::new(314159);
        for (p, a, b, ord, gx, gy) in curves {
            let f = MontFp64::new(p);
            for _ in 0..256 {
                let x = f.to_mont(rng.next_range(p));
                let y = f.to_mont(rng.next_range(p));
                assert_eq!(f.sub_bf(x, y), f.sub_br(x, y));
                assert_eq!(f.mul_bf(x, y), f.mul_br(x, y));
                let (yc_bf, fl_bf) = f.neg_canon_bf(y);
                let (yc_br, fl_br) = f.neg_canon_br(y);
                assert_eq!((yc_bf, fl_bf != 0), (yc_br, fl_br));
                if x != 0 {
                    assert_eq!(f.mul_bf(x, f.inv_mont(x)), f.r1);
                }
            }
            let c = CurveFp64::new(p, a, b, ord, gx, gy);
            let p1 = c.scalar_mul(c.gen, 123456);
            let p2 = c.scalar_mul(c.gen, 654321);
            assert_eq!(c.add(p1, p2), c.scalar_mul(c.gen, 123456 + 654321));
        }
    }
}
