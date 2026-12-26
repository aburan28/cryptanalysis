#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use cheon_auxin_frontier::cheon::{
    cheon_rm1_crt_solve, cheon_rm1_solve, cheon_rp1_solve, find_non_residue, find_primitive_root,
    find_torus_generator, verify_h_auxin_a86953_dual_route,
};
use cheon_auxin_frontier::deployed::run_deployed_census;
use cheon_auxin_frontier::ec::{
    cyclefree_pollard_rho, mod_mul, mod_pow, AffinePoint, Curve, FixedBaseComb, OpCounter,
    SplitMix64,
};

#[derive(Clone, Copy)]
struct Rm1CurveSpec {
    bits: u32,
    curve: Curve,
    d_half: u64,
    d_third: u64,
    d_crt1: u64,
    d_crt2: u64,
}

#[derive(Clone, Copy)]
struct Rp1CurveSpec {
    bits: u32,
    curve: Curve,
    d_rp1: u64,
}

#[derive(Clone, Copy)]
struct SafeCurveSpec {
    bits: u32,
    curve: Curve,
}

fn targets_for_bits(bits: u32) -> usize {
    match bits {
        24 | 28 | 32 => 16,
        36 => 8,
        40 => 4,
        _ => panic!("unexpected bit size {bits}"),
    }
}

fn rm1_curves() -> Vec<Rm1CurveSpec> {
    vec![
        Rm1CurveSpec {
            bits: 24,
            curve: Curve {
                p: 15_368_123,
                a: 10_223_891,
                b: 11_938_635,
                r: 15_372_289,
                j: 6_615_134,
                gen: AffinePoint::new(1, 6_885_710),
            },
            d_half: 4096,
            d_third: 256,
            d_crt1: 256,
            d_crt2: 27,
        },
        Rm1CurveSpec {
            bits: 28,
            curve: Curve {
                p: 238_847_827,
                a: 153_644_798,
                b: 22_813_923,
                r: 238_878_721,
                j: 237_963_091,
                gen: AffinePoint::new(1, 18_531_353),
            },
            d_half: 16384,
            d_third: 512,
            d_crt1: 512,
            d_crt2: 81,
        },
        Rm1CurveSpec {
            bits: 32,
            curve: Curve {
                p: 4_076_742_199,
                a: 691_377_329,
                b: 3_178_746_352,
                r: 4_076_863_489,
                j: 4_075_857_463,
                gen: AffinePoint::new(2, 666_606_012),
            },
            d_half: 65536,
            d_third: 1024,
            d_crt1: 1024,
            d_crt2: 81,
        },
        Rm1CurveSpec {
            bits: 36,
            curve: Curve {
                p: 58_764_646_669,
                a: 687_305_806,
                b: 20_046_419_427,
                r: 58_764_165_121,
                j: 58_763_761_933,
                gen: AffinePoint::new(7, 15_028_652_107),
            },
            d_half: 65536,
            d_third: 4096,
            d_crt1: 2048,
            d_crt2: 243,
        },
        Rm1CurveSpec {
            bits: 40,
            curve: Curve {
                p: 922_023_936_121,
                a: 835_752_690_633,
                b: 557_168_460_422,
                r: 922_024_083_457,
                j: 922_023_051_385,
                gen: AffinePoint::new(2, 384_086_799_483),
            },
            d_half: 65536,
            d_third: 8192,
            d_crt1: 4096,
            d_crt2: 729,
        },
    ]
}

fn rp1_curves() -> Vec<Rp1CurveSpec> {
    vec![
        Rp1CurveSpec {
            bits: 24,
            curve: Curve {
                p: 15_238_007,
                a: 11_049_708,
                b: 6_356_346,
                r: 15_237_631,
                j: 14_353_271,
                gen: AffinePoint::new(1, 6_693_615),
            },
            d_rp1: 256,
        },
        Rp1CurveSpec {
            bits: 28,
            curve: Curve {
                p: 244_760_177,
                a: 154_585_348,
                b: 64_410_519,
                r: 244_756_991,
                j: 243_875_441,
                gen: AffinePoint::new(2, 33_913_089),
            },
            d_rp1: 512,
        },
        Rp1CurveSpec {
            bits: 32,
            curve: Curve {
                p: 3_869_399_321,
                a: 2_873_764_405,
                b: 626_043_163,
                r: 3_869_395_967,
                j: 3_868_514_585,
                gen: AffinePoint::new(1, 1_271_720_996),
            },
            d_rp1: 1024,
        },
        Rp1CurveSpec {
            bits: 36,
            curve: Curve {
                p: 61_958_500_411,
                a: 52_900_240_114,
                b: 55_919_660_213,
                r: 61_958_494_207,
                j: 61_957_615_675,
                gen: AffinePoint::new(1, 30_327_556_083),
            },
            d_rp1: 2048,
        },
        Rp1CurveSpec {
            bits: 40,
            curve: Curve {
                p: 989_666_864_957,
                a: 717_653_165_220,
                b: 956_870_886_960,
                r: 989_666_844_671,
                j: 989_665_980_221,
                gen: AffinePoint::new(1, 223_307_003_700),
            },
            d_rp1: 4096,
        },
    ]
}

fn safe_curves() -> Vec<SafeCurveSpec> {
    vec![
        SafeCurveSpec {
            bits: 24,
            curve: Curve {
                p: 15_373_961,
                a: 11_418_085,
                b: 2_487_403,
                r: 15_374_027,
                j: 14_489_225,
                gen: AffinePoint::new(1, 6_871_607),
            },
        },
        SafeCurveSpec {
            bits: 28,
            curve: Curve {
                p: 242_505_709,
                a: 173_015_766,
                b: 115_343_844,
                r: 242_505_479,
                j: 241_620_973,
                gen: AffinePoint::new(7, 42_065_924),
            },
        },
        SafeCurveSpec {
            bits: 32,
            curve: Curve {
                p: 3_869_296_741,
                a: 3_235_727_681,
                b: 867_386_207,
                r: 3_869_296_787,
                j: 3_868_412_005,
                gen: AffinePoint::new(1, 753_810_467),
            },
        },
        SafeCurveSpec {
            bits: 36,
            curve: Curve {
                p: 61_853_483_963,
                a: 37_256_776_887,
                b: 24_837_851_258,
                r: 61_853_483_543,
                j: 61_852_599_227,
                gen: AffinePoint::new(1, 16_736_277_407),
            },
        },
        SafeCurveSpec {
            bits: 40,
            curve: Curve {
                p: 989_676_729_373,
                a: 376_192_908_823,
                b: 580_687_515_673,
                r: 989_676_729_143,
                j: 989_675_844_637,
                gen: AffinePoint::new(3, 230_652_777_459),
            },
        },
    ]
}

struct ArmSummary {
    family: &'static str,
    bits: u32,
    r: u64,
    arm: &'static str,
    divisor: u64,
    aux_inputs_supplied: u64,
    n_targets: usize,
    verified: usize,
    theory_steps: f64,
    mean_stage1_steps: f64,
    mean_stage2_steps: f64,
    mean_preprocess_steps: f64,
    mean_total_steps: f64,
    step_ratio_vs_theory: f64,
    mean_group_ops: f64,
    mean_ops30: f64,
    mean_peak_entries: f64,
    mean_peak_mem_bytes: f64,
    mean_table_lookups: f64,
    mean_dp_stored: f64,
    mean_wall_ms: f64,
    ops30_ratio_vs_rho: f64,
}

fn fit_log2_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    let slope = if den > 0.0 { num / den } else { 0.0 };
    let intercept = my - slope * mx;
    (slope, intercept)
}

#[allow(clippy::too_many_arguments)]
fn summarize_arm(
    family: &'static str,
    bits: u32,
    r: u64,
    arm: &'static str,
    divisor: u64,
    aux_inputs_supplied: u64,
    theory_steps: f64,
    counters: &[OpCounter],
    walls_ms: &[f64],
    verified: usize,
) -> ArmSummary {
    let n = counters.len();
    let nf = n as f64;
    let mean_stage1 = counters.iter().map(|c| c.stage1_steps as f64).sum::<f64>() / nf;
    let mean_stage2 = counters.iter().map(|c| c.stage2_steps as f64).sum::<f64>() / nf;
    let mean_pre = counters.iter().map(|c| c.preprocess_steps as f64).sum::<f64>() / nf;
    let mean_total = counters
        .iter()
        .map(|c| c.total_cheon_steps() as f64)
        .sum::<f64>()
        / nf;
    let mean_gops = counters.iter().map(|c| c.group_ops as f64).sum::<f64>() / nf;
    let mean_ops30 = counters.iter().map(|c| c.ops30() as f64).sum::<f64>() / nf;
    let mean_entries = counters
        .iter()
        .map(|c| c.peak_table_entries as f64)
        .sum::<f64>()
        / nf;
    let mean_mem = counters
        .iter()
        .map(|c| c.peak_memory_bytes as f64)
        .sum::<f64>()
        / nf;
    let mean_lookups = counters.iter().map(|c| c.table_lookups as f64).sum::<f64>() / nf;
    let mean_dp = counters.iter().map(|c| c.dp_stored as f64).sum::<f64>() / nf;
    let mean_wall = walls_ms.iter().sum::<f64>() / nf;
    ArmSummary {
        family,
        bits,
        r,
        arm,
        divisor,
        aux_inputs_supplied,
        n_targets: n,
        verified,
        theory_steps,
        mean_stage1_steps: mean_stage1,
        mean_stage2_steps: mean_stage2,
        mean_preprocess_steps: mean_pre,
        mean_total_steps: mean_total,
        step_ratio_vs_theory: mean_total / theory_steps,
        mean_group_ops: mean_gops,
        mean_ops30,
        mean_peak_entries: mean_entries,
        mean_peak_mem_bytes: mean_mem,
        mean_table_lookups: mean_lookups,
        mean_dp_stored: mean_dp,
        mean_wall_ms: mean_wall,
        ops30_ratio_vs_rho: 1.0,
    }
}

fn json_escape(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

fn main() {
    let mut out_path: Option<PathBuf> = None;
    let args: Vec<String> = env::args().collect();
    let mut idx = 1;
    while idx < args.len() {
        if args[idx] == "--out" && idx + 1 < args.len() {
            out_path = Some(PathBuf::from(&args[idx + 1]));
            idx += 2;
        } else {
            idx += 1;
        }
    }

    let t_start = Instant::now();
    let h_contract = verify_h_auxin_a86953_dual_route();
    assert!(h_contract.routes_agree, "H-AUXIN-a86953 contract failed");

    let mut target_rng = SplitMix64::new(2_026_122_501);
    let mut panel1_rows: Vec<ArmSummary> = Vec::new();
    let mut total_solves = 0usize;
    let mut total_verified = 0usize;

    // =========================================================================
    // Panel 1A: planted_r_minus_1 curves (5 arms x 60 targets = 300 solves)
    // =========================================================================
    for spec in &rm1_curves() {
        assert!(spec.curve.verify_curve_params(), "invalid rm1 curve {}", spec.bits);
        let r = spec.curve.r;
        let g = find_primitive_root(r);
        let n_t = targets_for_bits(spec.bits);
        let r_bits = 64 - r.leading_zeros();
        let mut dummy = OpCounter::default();
        let comb_p = FixedBaseComb::build(&spec.curve, spec.curve.gen, r_bits, &mut dummy);

        let mut xs = Vec::with_capacity(n_t);
        let mut qs = Vec::with_capacity(n_t);
        for _ in 0..n_t {
            let x = 2 + target_rng.next_range(r - 3);
            xs.push(x);
            qs.push(comb_p.mul_affine(&spec.curve, x, &mut dummy));
        }

        // 1) Matched cold W=16 cyclefree_pollard_rho baseline
        let mut rho_cs = Vec::with_capacity(n_t);
        let mut rho_ws = Vec::with_capacity(n_t);
        let mut rho_ok = 0usize;
        for i in 0..n_t {
            let mut c = OpCounter::default();
            let t0 = Instant::now();
            let seed = 2_026_122_503_u64
                .wrapping_add((spec.bits as u64) << 16)
                .wrapping_add(i as u64);
            let rec = cyclefree_pollard_rho(&spec.curve, qs[i], seed, &mut c);
            let wall = t0.elapsed().as_secs_f64() * 1e3;
            if let Some(xr) = rec {
                if xr == xs[i] && comb_p.mul_affine(&spec.curve, xr, &mut dummy) == qs[i] {
                    rho_ok += 1;
                }
            }
            rho_cs.push(c);
            rho_ws.push(wall);
        }
        let rho_theory = ((std::f64::consts::PI * (r as f64)) / 2.0).sqrt();
        let rho_row = summarize_arm(
            "planted_r_minus_1",
            spec.bits,
            r,
            "cyclefree_pollard_rho",
            1,
            0,
            rho_theory,
            &rho_cs,
            &rho_ws,
            rho_ok,
        );
        let rho_ops30 = rho_row.mean_ops30;
        total_solves += n_t;
        total_verified += rho_ok;

        // Helper closure for Cheon r - 1 arms
        let mut run_rm1 = |arm: &'static str, d: u64, use_dp: bool, salt: u64| {
            let mut cs = Vec::with_capacity(n_t);
            let mut ws = Vec::with_capacity(n_t);
            let mut ok = 0usize;
            for i in 0..n_t {
                let xd = mod_pow(xs[i], d, r);
                let q_d = comb_p.mul_affine(&spec.curve, xd, &mut dummy);
                let mut c = OpCounter::default();
                let t0 = Instant::now();
                let seed = 2_026_122_502_u64
                    .wrapping_add(salt << 24)
                    .wrapping_add((spec.bits as u64) << 16)
                    .wrapping_add(i as u64);
                let rec = cheon_rm1_solve(&spec.curve, g, qs[i], q_d, d, use_dp, seed, &mut c);
                let wall = t0.elapsed().as_secs_f64() * 1e3;
                if let Some(xr) = rec {
                    if xr == xs[i] && comb_p.mul_affine(&spec.curve, xr, &mut dummy) == qs[i] {
                        ok += 1;
                    }
                }
                cs.push(c);
                ws.push(wall);
            }
            let theory = (((r - 1) / d) as f64).sqrt() + (d as f64).sqrt();
            let mut row = summarize_arm(
                "planted_r_minus_1",
                spec.bits,
                r,
                arm,
                d,
                1,
                theory,
                &cs,
                &ws,
                ok,
            );
            row.ops30_ratio_vs_rho = row.mean_ops30 / rho_ops30;
            total_solves += n_t;
            total_verified += ok;
            panel1_rows.push(row);
        };

        run_rm1("cheon_rm1_dp_d_half", spec.d_half, true, 1);
        run_rm1("cheon_rm1_bsgs_d_half", spec.d_half, false, 2);
        run_rm1("cheon_rm1_dp_d_third", spec.d_third, true, 3);

        // 4) Supplied-input CRT composition: [x^{d1}]P, [x^{d2}]P, [x^{d1*d2}]P
        {
            let mut cs = Vec::with_capacity(n_t);
            let mut ws = Vec::with_capacity(n_t);
            let mut ok = 0usize;
            let d12 = spec.d_crt1 * spec.d_crt2;
            for i in 0..n_t {
                let q_d1 = comb_p.mul_affine(&spec.curve, mod_pow(xs[i], spec.d_crt1, r), &mut dummy);
                let q_d2 = comb_p.mul_affine(&spec.curve, mod_pow(xs[i], spec.d_crt2, r), &mut dummy);
                let q_d12 = comb_p.mul_affine(&spec.curve, mod_pow(xs[i], d12, r), &mut dummy);
                let mut c = OpCounter::default();
                let t0 = Instant::now();
                let seed = 2_026_122_502_u64
                    .wrapping_add(4u64 << 24)
                    .wrapping_add((spec.bits as u64) << 16)
                    .wrapping_add(i as u64);
                let rec = cheon_rm1_crt_solve(
                    &spec.curve,
                    g,
                    q_d1,
                    q_d2,
                    q_d12,
                    spec.d_crt1,
                    spec.d_crt2,
                    seed,
                    &mut c,
                );
                let wall = t0.elapsed().as_secs_f64() * 1e3;
                if let Some(xr) = rec {
                    if xr == xs[i] && comb_p.mul_affine(&spec.curve, xr, &mut dummy) == qs[i] {
                        ok += 1;
                    }
                }
                cs.push(c);
                ws.push(wall);
            }
            let theory = (((r - 1) / d12) as f64).sqrt()
                + (spec.d_crt1 as f64).sqrt()
                + (spec.d_crt2 as f64).sqrt();
            let mut row = summarize_arm(
                "planted_r_minus_1",
                spec.bits,
                r,
                "cheon_rm1_crt_composed",
                d12,
                3,
                theory,
                &cs,
                &ws,
                ok,
            );
            row.ops30_ratio_vs_rho = row.mean_ops30 / rho_ops30;
            total_solves += n_t;
            total_verified += ok;
            panel1_rows.push(row);
        }

        panel1_rows.push(rho_row);
    }

    // =========================================================================
    // Panel 1B: planted_r_plus_1 curves (3 arms x 60 targets = 180 solves)
    // =========================================================================
    for spec in &rp1_curves() {
        assert!(spec.curve.verify_curve_params(), "invalid rp1 curve {}", spec.bits);
        let r = spec.curve.r;
        let delta = find_non_residue(r);
        let zeta = find_torus_generator(r, delta);
        let n_t = targets_for_bits(spec.bits);
        let r_bits = 64 - r.leading_zeros();
        let mut dummy = OpCounter::default();
        let comb_p = FixedBaseComb::build(&spec.curve, spec.curve.gen, r_bits, &mut dummy);

        let mut xs = Vec::with_capacity(n_t);
        let mut qs = Vec::with_capacity(n_t);
        let mut aux_all = Vec::with_capacity(n_t);
        let deg = (2 * spec.d_rp1) as usize;
        for _ in 0..n_t {
            let x = 2 + target_rng.next_range(r - 3);
            xs.push(x);
            qs.push(comb_p.mul_affine(&spec.curve, x, &mut dummy));
            // Generate supplied auxiliary inputs [x^i]P for i = 0..=2d
            let mut jacs = Vec::with_capacity(deg + 1);
            let mut cur_x = 1u64;
            for _ in 0..=deg {
                jacs.push(comb_p.mul_jac(&spec.curve, cur_x, &mut dummy));
                cur_x = mod_mul(cur_x, x, r);
            }
            aux_all.push(spec.curve.batch_jac_to_affine(&jacs, &mut dummy));
        }

        // Matched cold Pollard rho
        let mut rho_cs = Vec::with_capacity(n_t);
        let mut rho_ws = Vec::with_capacity(n_t);
        let mut rho_ok = 0usize;
        for i in 0..n_t {
            let mut c = OpCounter::default();
            let t0 = Instant::now();
            let seed = 2_026_122_503_u64
                .wrapping_add(10u64 << 24)
                .wrapping_add((spec.bits as u64) << 16)
                .wrapping_add(i as u64);
            let rec = cyclefree_pollard_rho(&spec.curve, qs[i], seed, &mut c);
            let wall = t0.elapsed().as_secs_f64() * 1e3;
            if let Some(xr) = rec {
                if xr == xs[i] && comb_p.mul_affine(&spec.curve, xr, &mut dummy) == qs[i] {
                    rho_ok += 1;
                }
            }
            rho_cs.push(c);
            rho_ws.push(wall);
        }
        let rho_theory = ((std::f64::consts::PI * (r as f64)) / 2.0).sqrt();
        let rho_row = summarize_arm(
            "planted_r_plus_1",
            spec.bits,
            r,
            "cyclefree_pollard_rho",
            1,
            0,
            rho_theory,
            &rho_cs,
            &rho_ws,
            rho_ok,
        );
        let rho_ops30 = rho_row.mean_ops30;
        total_solves += n_t;
        total_verified += rho_ok;

        let mut run_rp1 = |arm: &'static str, use_dp: bool, salt: u64| {
            let mut cs = Vec::with_capacity(n_t);
            let mut ws = Vec::with_capacity(n_t);
            let mut ok = 0usize;
            for i in 0..n_t {
                let mut c = OpCounter::default();
                let t0 = Instant::now();
                let seed = 2_026_122_502_u64
                    .wrapping_add(salt << 24)
                    .wrapping_add((spec.bits as u64) << 16)
                    .wrapping_add(i as u64);
                let rec = cheon_rp1_solve(
                    &spec.curve,
                    delta,
                    zeta,
                    qs[i],
                    &aux_all[i],
                    spec.d_rp1,
                    use_dp,
                    seed,
                    &mut c,
                );
                let wall = t0.elapsed().as_secs_f64() * 1e3;
                if let Some(xr) = rec {
                    if xr == xs[i] && comb_p.mul_affine(&spec.curve, xr, &mut dummy) == qs[i] {
                        ok += 1;
                    }
                }
                cs.push(c);
                ws.push(wall);
            }
            let theory = (((r + 1) / spec.d_rp1) as f64).sqrt() + (spec.d_rp1 as f64);
            let mut row = summarize_arm(
                "planted_r_plus_1",
                spec.bits,
                r,
                arm,
                spec.d_rp1,
                2 * spec.d_rp1,
                theory,
                &cs,
                &ws,
                ok,
            );
            row.ops30_ratio_vs_rho = row.mean_ops30 / rho_ops30;
            total_solves += n_t;
            total_verified += ok;
            panel1_rows.push(row);
        };

        run_rp1("cheon_rp1_dp", true, 21);
        run_rp1("cheon_rp1_bsgs", false, 22);
        panel1_rows.push(rho_row);
    }

    // =========================================================================
    // Panel 1C: safe_prime_null curves (3 arms x 60 targets = 180 solves)
    // =========================================================================
    for spec in &safe_curves() {
        assert!(spec.curve.verify_curve_params(), "invalid safe curve {}", spec.bits);
        let r = spec.curve.r;
        let g = find_primitive_root(r);
        let n_t = targets_for_bits(spec.bits);
        let r_bits = 64 - r.leading_zeros();
        let mut dummy = OpCounter::default();
        let comb_p = FixedBaseComb::build(&spec.curve, spec.curve.gen, r_bits, &mut dummy);

        let mut xs = Vec::with_capacity(n_t);
        let mut qs = Vec::with_capacity(n_t);
        for _ in 0..n_t {
            let x = 2 + target_rng.next_range(r - 3);
            xs.push(x);
            qs.push(comb_p.mul_affine(&spec.curve, x, &mut dummy));
        }

        // Matched cold Pollard rho
        let mut rho_cs = Vec::with_capacity(n_t);
        let mut rho_ws = Vec::with_capacity(n_t);
        let mut rho_ok = 0usize;
        for i in 0..n_t {
            let mut c = OpCounter::default();
            let t0 = Instant::now();
            let seed = 2_026_122_503_u64
                .wrapping_add(30u64 << 24)
                .wrapping_add((spec.bits as u64) << 16)
                .wrapping_add(i as u64);
            let rec = cyclefree_pollard_rho(&spec.curve, qs[i], seed, &mut c);
            let wall = t0.elapsed().as_secs_f64() * 1e3;
            if let Some(xr) = rec {
                if xr == xs[i] && comb_p.mul_affine(&spec.curve, xr, &mut dummy) == qs[i] {
                    rho_ok += 1;
                }
            }
            rho_cs.push(c);
            rho_ws.push(wall);
        }
        let rho_theory = ((std::f64::consts::PI * (r as f64)) / 2.0).sqrt();
        let rho_row = summarize_arm(
            "safe_prime_null",
            spec.bits,
            r,
            "cyclefree_pollard_rho",
            1,
            0,
            rho_theory,
            &rho_cs,
            &rho_ws,
            rho_ok,
        );
        let rho_ops30 = rho_row.mean_ops30;
        total_solves += n_t;
        total_verified += rho_ok;

        let mut run_null = |arm: &'static str, d: u64, aux_cnt: u64| {
            let mut cs = Vec::with_capacity(n_t);
            let mut ws = Vec::with_capacity(n_t);
            let mut ok = 0usize;
            for i in 0..n_t {
                let q_d = if d == 1 {
                    qs[i]
                } else {
                    comb_p.mul_affine(&spec.curve, mod_pow(xs[i], d, r), &mut dummy)
                };
                let mut c = OpCounter::default();
                let t0 = Instant::now();
                let rec = cheon_rm1_solve(&spec.curve, g, qs[i], q_d, d, false, 0, &mut c);
                let wall = t0.elapsed().as_secs_f64() * 1e3;
                if let Some(xr) = rec {
                    if xr == xs[i] && comb_p.mul_affine(&spec.curve, xr, &mut dummy) == qs[i] {
                        ok += 1;
                    }
                }
                cs.push(c);
                ws.push(wall);
            }
            let theory = (((r - 1) / d) as f64).sqrt() + (d as f64).sqrt();
            let mut row = summarize_arm(
                "safe_prime_null",
                spec.bits,
                r,
                arm,
                d,
                aux_cnt,
                theory,
                &cs,
                &ws,
                ok,
            );
            row.ops30_ratio_vs_rho = row.mean_ops30 / rho_ops30;
            total_solves += n_t;
            total_verified += ok;
            panel1_rows.push(row);
        };

        run_null("cheon_rm1_null_d2", 2, 1);
        run_null("cheon_rm1_null_d1_cold", 1, 0);
        panel1_rows.push(rho_row);
    }

    // Compute fitted log2(steps) scaling exponents across 24b..40b
    let fit_arm = |fam: &str, arm_name: &str| -> f64 {
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        for row in &panel1_rows {
            if row.family == fam && row.arm == arm_name {
                xs.push((row.r as f64).log2());
                ys.push(row.mean_total_steps.log2());
            }
        }
        fit_log2_slope(&xs, &ys).0
    };
    let slope_rm1_dp_half = fit_arm("planted_r_minus_1", "cheon_rm1_dp_d_half");
    let slope_rm1_bsgs_half = fit_arm("planted_r_minus_1", "cheon_rm1_bsgs_d_half");
    let slope_rm1_crt = fit_arm("planted_r_minus_1", "cheon_rm1_crt_composed");
    let slope_rm1_rho = fit_arm("planted_r_minus_1", "cyclefree_pollard_rho");
    let slope_rp1_dp = fit_arm("planted_r_plus_1", "cheon_rp1_dp");
    let slope_rp1_bsgs = fit_arm("planted_r_plus_1", "cheon_rp1_bsgs");
    let slope_rp1_rho = fit_arm("planted_r_plus_1", "cyclefree_pollard_rho");
    let slope_safe_d2 = fit_arm("safe_prime_null", "cheon_rm1_null_d2");
    let slope_safe_d1 = fit_arm("safe_prime_null", "cheon_rm1_null_d1_cold");
    let slope_safe_rho = fit_arm("safe_prime_null", "cyclefree_pollard_rho");

    // =========================================================================
    // Panel 2: Exact BigUint 8-curve r +- 1 census & supply-capped frontier
    // =========================================================================
    let (deployed_results, p2_controls) = run_deployed_census();
    let elapsed_s = t_start.elapsed().as_secs_f64();

    // Aggregate falsifier checks
    let exact_rate = (total_verified as f64) / (total_solves as f64);
    let min_safe_null_ratio = panel1_rows
        .iter()
        .filter(|r| {
            r.family == "safe_prime_null"
                && (r.arm == "cheon_rm1_null_d2" || r.arm == "cheon_rm1_null_d1_cold")
        })
        .map(|r| r.ops30_ratio_vs_rho)
        .fold(f64::INFINITY, f64::min);

    let mut d65536_ratio_min = f64::INFINITY;
    let mut d65536_ratio_max = 0.0f64;
    for row in &panel1_rows {
        if row.family == "planted_r_minus_1"
            && row.divisor == 65536
            && (row.arm == "cheon_rm1_dp_d_half" || row.arm == "cheon_rm1_bsgs_d_half")
        {
            d65536_ratio_min = d65536_ratio_min.min(row.step_ratio_vs_theory);
            d65536_ratio_max = d65536_ratio_max.max(row.step_ratio_vs_theory);
        }
    }

    let all_facs_ok = deployed_results.iter().all(|c| {
        c.r_prime_mr40
            && c.r_distinct_from_field_p
            && c.rm1_verify.product_ok
            && c.rm1_verify.all_factors_prime_mr40
            && c.rp1_verify.product_ok
            && c.rp1_verify.all_factors_prime_mr40
    });
    let all_p2_controls_ok = p2_controls.field_prime_curve25519_rejected
        && p2_controls.field_prime_secp256k1_rejected
        && p2_controls.planted_rm1_exact_pass
        && p2_controls.planted_rp1_exact_pass
        && p2_controls.inert_safe_prime_pass;

    let max_cold_gain_bits = deployed_results
        .iter()
        .flat_map(|c| c.frontier_rows.iter())
        .filter(|r| r.dmax_log2 == 0)
        .map(|r| r.frontier_gain_bits)
        .fold(0.0f64, f64::max);

    let falsifier_triggered = total_verified != total_solves
        || min_safe_null_ratio < 0.90
        || d65536_ratio_min < 0.5
        || d65536_ratio_max > 4.0
        || max_cold_gain_bits > 1e-4
        || !all_facs_ok
        || !all_p2_controls_ok
        || !h_contract.routes_agree;

    // Emit clean JSON without external serde dependency
    let mut j = String::new();
    j.push_str("{\n");
    j.push_str("  \"experiment\": \"CHEON-AUXIN-FRONTIER-20261225\",\n");
    j.push_str("  \"atlas_leads\": [\"LEAD-RHO-cheon-toy-reproduction\", \"LEAD-RHO-cheon-deployed-applicability\"],\n");
    j.push_str("  \"ledger_refs\": [\"EXP-AUXIN-25a29a\", \"H-AUXIN-a86953\", \"H-AUXIN-6db354\", \"EXP-AUXIN-7e2e3d\"],\n");
    j.push_str(&format!("  \"elapsed_s\": {elapsed_s:.6},\n"));
    j.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));
    j.push_str(&format!("  \"panel1_total_solves\": {total_solves},\n"));
    j.push_str(&format!("  \"panel1_total_verified\": {total_verified},\n"));
    j.push_str(&format!("  \"panel1_exact_recovery_rate\": {exact_rate:.6},\n"));
    j.push_str(&format!("  \"panel1_min_safe_null_vs_rho_ops30\": {min_safe_null_ratio:.6},\n"));
    j.push_str(&format!("  \"panel1_d65536_step_ratio_min\": {d65536_ratio_min:.6},\n"));
    j.push_str(&format!("  \"panel1_d65536_step_ratio_max\": {d65536_ratio_max:.6},\n"));
    j.push_str("  \"panel1_scaling_exponents\": {\n");
    j.push_str(&format!("    \"rm1_dp_d_half\": {slope_rm1_dp_half:.6},\n"));
    j.push_str(&format!("    \"rm1_bsgs_d_half\": {slope_rm1_bsgs_half:.6},\n"));
    j.push_str(&format!("    \"rm1_crt_composed\": {slope_rm1_crt:.6},\n"));
    j.push_str(&format!("    \"rm1_pollard_rho\": {slope_rm1_rho:.6},\n"));
    j.push_str(&format!("    \"rp1_dp\": {slope_rp1_dp:.6},\n"));
    j.push_str(&format!("    \"rp1_bsgs\": {slope_rp1_bsgs:.6},\n"));
    j.push_str(&format!("    \"rp1_pollard_rho\": {slope_rp1_rho:.6},\n"));
    j.push_str(&format!("    \"safe_null_d2\": {slope_safe_d2:.6},\n"));
    j.push_str(&format!("    \"safe_null_d1_cold\": {slope_safe_d1:.6},\n"));
    j.push_str(&format!("    \"safe_null_pollard_rho\": {slope_safe_rho:.6}\n"));
    j.push_str("  },\n");
    j.push_str("  \"h_auxin_a86953_contract\": {\n");
    j.push_str(&format!("    \"bits\": {},\n", h_contract.bits));
    j.push_str(&format!("    \"divisor\": {},\n", h_contract.divisor));
    j.push_str(&format!("    \"sqrt_d\": {},\n", h_contract.sqrt_d));
    j.push_str(&format!("    \"stage2_steps\": {},\n", h_contract.stage2_steps));
    j.push_str(&format!("    \"stage2_power\": {},\n", h_contract.stage2_power));
    j.push_str(&format!("    \"stage1_steps\": {},\n", h_contract.stage1_steps));
    j.push_str(&format!("    \"pow_excess\": {},\n", h_contract.pow_excess));
    j.push_str(&format!("    \"pow_short\": {},\n", h_contract.pow_short));
    j.push_str(&format!("    \"g84_num\": {},\n", h_contract.g84_num));
    j.push_str(&format!("    \"g84_den\": {},\n", h_contract.g84_den));
    j.push_str(&format!("    \"g84_over_2\": {},\n", h_contract.g84_over_2));
    j.push_str(&format!("    \"g84_under_12_5\": {},\n", h_contract.g84_under_12_5));
    j.push_str(&format!("    \"g7_num\": {},\n", h_contract.g7_num));
    j.push_str(&format!("    \"g7_den\": {},\n", h_contract.g7_den));
    j.push_str(&format!("    \"g7_over_24\": {},\n", h_contract.g7_over_24));
    j.push_str(&format!("    \"null_excess_13\": {},\n", h_contract.null_excess_13));
    j.push_str(&format!("    \"null_short_half\": {},\n", h_contract.null_short_half));
    j.push_str(&format!("    \"routes_agree\": {}\n", h_contract.routes_agree));
    j.push_str("  },\n");
    j.push_str(&format!("  \"panel2_deployed_curves_count\": {},\n", deployed_results.len()));
    j.push_str(&format!("  \"panel2_all_factorizations_verified\": {all_facs_ok},\n"));
    j.push_str(&format!("  \"panel2_all_controls_passed\": {all_p2_controls_ok},\n"));
    j.push_str(&format!("  \"panel2_max_cold_gain_bits\": {max_cold_gain_bits:.6},\n"));
    j.push_str("  \"panel2_controls\": {\n");
    j.push_str(&format!(
        "    \"field_prime_curve25519_rejected\": {},\n",
        p2_controls.field_prime_curve25519_rejected
    ));
    j.push_str(&format!(
        "    \"field_prime_secp256k1_rejected\": {},\n",
        p2_controls.field_prime_secp256k1_rejected
    ));
    j.push_str(&format!(
        "    \"planted_rm1_exact_pass\": {},\n",
        p2_controls.planted_rm1_exact_pass
    ));
    j.push_str(&format!(
        "    \"planted_rp1_exact_pass\": {},\n",
        p2_controls.planted_rp1_exact_pass
    ));
    j.push_str(&format!(
        "    \"inert_safe_prime_pass\": {}\n",
        p2_controls.inert_safe_prime_pass
    ));
    j.push_str("  },\n");

    j.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in panel1_rows.iter().enumerate() {
        let comma = if idx + 1 < panel1_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"family\":\"{}\",\"bits\":{},\"r\":{},\"arm\":\"{}\",\"divisor\":{},\"aux_inputs_supplied\":{},\"n_targets\":{},\"verified\":{},\"theory_steps\":{:.3},\"mean_stage1_steps\":{:.3},\"mean_stage2_steps\":{:.3},\"mean_preprocess_steps\":{:.3},\"mean_total_steps\":{:.3},\"step_ratio_vs_theory\":{:.4},\"mean_group_ops\":{:.2},\"mean_ops30\":{:.2},\"mean_peak_entries\":{:.2},\"mean_peak_mem_bytes\":{:.1},\"mean_table_lookups\":{:.2},\"mean_dp_stored\":{:.2},\"mean_wall_ms\":{:.4},\"ops30_ratio_vs_rho\":{:.4}}}{comma}\n",
            r.family,
            r.bits,
            r.r,
            r.arm,
            r.divisor,
            r.aux_inputs_supplied,
            r.n_targets,
            r.verified,
            r.theory_steps,
            r.mean_stage1_steps,
            r.mean_stage2_steps,
            r.mean_preprocess_steps,
            r.mean_total_steps,
            r.step_ratio_vs_theory,
            r.mean_group_ops,
            r.mean_ops30,
            r.mean_peak_entries,
            r.mean_peak_mem_bytes,
            r.mean_table_lookups,
            r.mean_dp_stored,
            r.mean_wall_ms,
            r.ops30_ratio_vs_rho
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel2_curves\": [\n");
    for (ci, c) in deployed_results.iter().enumerate() {
        let c_comma = if ci + 1 < deployed_results.len() { "," } else { "" };
        j.push_str("    {\n");
        j.push_str(&format!("      \"curve_id\": \"{}\",\n", c.curve_id));
        j.push_str(&format!("      \"stratum\": \"{}\",\n", c.stratum));
        j.push_str(&format!("      \"r_bits\": {},\n", c.r_bits));
        j.push_str(&format!("      \"r_prime_mr40\": {},\n", c.r_prime_mr40));
        j.push_str(&format!(
            "      \"r_distinct_from_field_p\": {},\n",
            c.r_distinct_from_field_p
        ));
        j.push_str(&format!(
            "      \"rm1_verify\": {{\"status\":\"{}\",\"product_ok\":{},\"all_factors_prime_mr40\":{},\"cofactor_bits\":{},\"cofactor_is_composite\":{},\"num_certified_divisors\":{},\"pocklington_certified_count\":{},\"total_prime_factors\":{}}},\n",
            c.rm1_verify.status,
            c.rm1_verify.product_ok,
            c.rm1_verify.all_factors_prime_mr40,
            c.rm1_verify.cofactor_bits,
            c.rm1_verify.cofactor_is_composite,
            c.rm1_verify.num_certified_divisors,
            c.rm1_verify.pocklington_certified_count,
            c.rm1_verify.total_prime_factors
        ));
        j.push_str(&format!(
            "      \"rp1_verify\": {{\"status\":\"{}\",\"product_ok\":{},\"all_factors_prime_mr40\":{},\"cofactor_bits\":{},\"cofactor_is_composite\":{},\"num_certified_divisors\":{},\"pocklington_certified_count\":{},\"total_prime_factors\":{}}},\n",
            c.rp1_verify.status,
            c.rp1_verify.product_ok,
            c.rp1_verify.all_factors_prime_mr40,
            c.rp1_verify.cofactor_bits,
            c.rp1_verify.cofactor_is_composite,
            c.rp1_verify.num_certified_divisors,
            c.rp1_verify.pocklington_certified_count,
            c.rp1_verify.total_prime_factors
        ));
        j.push_str("      \"frontier_rows\": [\n");
        for (ri, fr) in c.frontier_rows.iter().enumerate() {
            let r_comma = if ri + 1 < c.frontier_rows.len() { "," } else { "" };
            j.push_str(&format!(
                "        {{\"dmax_label\":\"{}\",\"dmax_log2\":{},\"cold_rho_bits\":{:.4},\"rm1_status\":\"{}\",\"rm1_best_d\":\"{}\",\"rm1_best_d_log2\":{:.4},\"rm1_e_bits\":{:.4},\"rm1_exponent\":{:.5},\"rm1_gain_bits\":{:.4},\"rm1_analytic_floor_bits\":{:.4},\"rp1_status\":\"{}\",\"rp1_best_d\":\"{}\",\"rp1_best_d_log2\":{:.4},\"rp1_e_bits\":{:.4},\"rp1_exponent\":{:.5},\"rp1_gain_bits\":{:.4},\"rp1_analytic_floor_bits\":{:.4},\"best_branch\":\"{}\",\"frontier_e_bits\":{:.4},\"frontier_gain_bits\":{:.4},\"protocol_supply_note\":\"{}\"}}{r_comma}\n",
                fr.dmax_label,
                fr.dmax_log2,
                fr.cold_rho_bits,
                fr.rm1_status,
                fr.rm1_best_d_dec,
                fr.rm1_best_d_log2,
                fr.rm1_e_bits,
                fr.rm1_exponent,
                fr.rm1_gain_bits,
                fr.rm1_analytic_floor_bits,
                fr.rp1_status,
                fr.rp1_best_d_dec,
                fr.rp1_best_d_log2,
                fr.rp1_e_bits,
                fr.rp1_exponent,
                fr.rp1_gain_bits,
                fr.rp1_analytic_floor_bits,
                fr.best_branch,
                fr.frontier_e_bits,
                fr.frontier_gain_bits,
                json_escape(fr.protocol_supply_note)
            ));
        }
        j.push_str("      ]\n");
        j.push_str(&format!("    }}{c_comma}\n"));
    }
    j.push_str("  ]\n");
    j.push_str("}\n");

    if let Some(path) = out_path {
        if let Some(parent) = path.parent() {
            fs::create_dir_all(parent).expect("create output parent dir");
        }
        fs::write(&path, &j).expect("write measurements json");
        eprintln!(
            "Wrote {} ({} solves, {}/{} verified, elapsed={:.3}s, falsifier={})",
            path.display(),
            total_solves,
            total_verified,
            total_solves,
            elapsed_s,
            falsifier_triggered
        );
    } else {
        print!("{j}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cheon_auxin_frontier::bigint::BigUint;
    use cheon_auxin_frontier::cheon::{fq2_pow, torus_embed, torus_unembed};

    #[test]
    fn all_15_panel1_curves_verify_exact() {
        for c in rm1_curves() {
            assert!(c.curve.verify_curve_params());
            assert_eq!((c.curve.r - 1) % c.d_half, 0);
            assert_eq!((c.curve.r - 1) % c.d_third, 0);
            assert_eq!((c.curve.r - 1) % (c.d_crt1 * c.d_crt2), 0);
        }
        for c in rp1_curves() {
            assert!(c.curve.verify_curve_params());
            assert_eq!((c.curve.r + 1) % c.d_rp1, 0);
        }
        for c in safe_curves() {
            assert!(c.curve.verify_curve_params());
            assert_eq!((c.curve.r - 1) % 4, 2);
            assert!(cheon_auxin_frontier::ec::is_prime_u64((c.curve.r - 1) / 2));
        }
    }

    #[test]
    fn cheon_rm1_dp_bsgs_crt_and_rho_recover_exact_24b() {
        let spec = rm1_curves()[0];
        let r = spec.curve.r;
        let g = find_primitive_root(r);
        let x = 9_123_457u64;
        let mut dummy = OpCounter::default();
        let q = spec.curve.scalar_mul(x, spec.curve.gen, &mut dummy);
        let q_dh = spec
            .curve
            .scalar_mul(mod_pow(x, spec.d_half, r), spec.curve.gen, &mut dummy);

        let mut c1 = OpCounter::default();
        assert_eq!(
            cheon_rm1_solve(&spec.curve, g, q, q_dh, spec.d_half, true, 42, &mut c1),
            Some(x)
        );
        let mut c2 = OpCounter::default();
        assert_eq!(
            cheon_rm1_solve(&spec.curve, g, q, q_dh, spec.d_half, false, 42, &mut c2),
            Some(x)
        );

        let q_d1 = spec
            .curve
            .scalar_mul(mod_pow(x, spec.d_crt1, r), spec.curve.gen, &mut dummy);
        let q_d2 = spec
            .curve
            .scalar_mul(mod_pow(x, spec.d_crt2, r), spec.curve.gen, &mut dummy);
        let q_d12 = spec.curve.scalar_mul(
            mod_pow(x, spec.d_crt1 * spec.d_crt2, r),
            spec.curve.gen,
            &mut dummy,
        );
        let mut c3 = OpCounter::default();
        assert_eq!(
            cheon_rm1_crt_solve(
                &spec.curve,
                g,
                q_d1,
                q_d2,
                q_d12,
                spec.d_crt1,
                spec.d_crt2,
                99,
                &mut c3
            ),
            Some(x)
        );

        let mut c4 = OpCounter::default();
        assert_eq!(cyclefree_pollard_rho(&spec.curve, q, 77, &mut c4), Some(x));
    }

    #[test]
    fn cheon_rp1_dp_and_bsgs_recover_exact_24b() {
        let spec = rp1_curves()[0];
        let r = spec.curve.r;
        let delta = find_non_residue(r);
        let zeta = find_torus_generator(r, delta);
        let x = 7_654_321u64;
        let emb = torus_embed(x, delta, r);
        assert_eq!(fq2_pow(emb, r + 1, delta, r), (1, 0));
        assert_eq!(torus_unembed(emb, r), Some(x));

        let mut dummy = OpCounter::default();
        let q = spec.curve.scalar_mul(x, spec.curve.gen, &mut dummy);
        let deg = (2 * spec.d_rp1) as usize;
        let mut aux = Vec::with_capacity(deg + 1);
        let mut cur = 1u64;
        for _ in 0..=deg {
            aux.push(spec.curve.scalar_mul(cur, spec.curve.gen, &mut dummy));
            cur = mod_mul(cur, x, r);
        }

        let mut c1 = OpCounter::default();
        assert_eq!(
            cheon_rp1_solve(&spec.curve, delta, zeta, q, &aux, spec.d_rp1, true, 55, &mut c1),
            Some(x)
        );
        let mut c2 = OpCounter::default();
        assert_eq!(
            cheon_rp1_solve(&spec.curve, delta, zeta, q, &aux, spec.d_rp1, false, 55, &mut c2),
            Some(x)
        );
    }

    #[test]
    fn h_auxin_a86953_and_deployed_census_pass() {
        let h = verify_h_auxin_a86953_dual_route();
        assert!(h.routes_agree);
        assert_eq!(h.stage2_steps, 512);
        assert_eq!(h.pow_excess, 1_377_017);

        let (res, ctrls) = run_deployed_census();
        assert_eq!(res.len(), 8);
        assert!(ctrls.field_prime_curve25519_rejected);
        assert!(ctrls.field_prime_secp256k1_rejected);
        assert!(ctrls.planted_rm1_exact_pass);
        assert!(ctrls.planted_rp1_exact_pass);
        assert!(ctrls.inert_safe_prime_pass);
        for c in &res {
            assert!(c.r_prime_mr40, "{} r not prime", c.curve_id);
            assert!(c.r_distinct_from_field_p);
            assert!(c.rm1_verify.product_ok, "{} r-1 product failed", c.curve_id);
            assert!(c.rm1_verify.all_factors_prime_mr40);
            assert!(c.rp1_verify.product_ok, "{} r+1 product failed", c.curve_id);
            assert!(c.rp1_verify.all_factors_prime_mr40);
            // Cold D_max = 1 must have 0.0000 bit gain
            assert!(c.frontier_rows[0].frontier_gain_bits < 1e-9);
        }
        // Check BigUint arithmetic sanity
        let a = BigUint::from_dec("123456789012345678901234567890").unwrap();
        let b = BigUint::from_dec("98765432109876543210").unwrap();
        let (q, rem) = a.div_rem(&b);
        assert_eq!(q.mul(&b).add(&rem), a);
    }
}
