//! Full L1E experiment runner, OLS log-log exponent fitting, and Otto arm runner.

use crate::arith::{OpCounter, SplitMix64};
use crate::decoders::{
    DirectEnumDecoder, NttConvDecoder, PairMitmDecoder, SplitHornerM3Decoder,
};
use crate::ec::{Curve, Point};
use crate::rho::solve_teske_brent_rho;

pub const PRIMES: [u64; 5] = [1031, 4099, 16411, 65537, 131071];
pub const ROOT_SEED: u64 = 2026122015;
pub const TARGETS_PER_SET: usize = 5;
pub const PLANTED_PER_SET: usize = 2;
pub const RHO_TARGETS: usize = 10;

#[derive(Clone, Debug)]
pub struct DecoderMetrics {
    pub name: &'static str,
    pub coordinate_accessible: bool,
    pub setup_group_ops: u64,
    pub setup_field_ops: u64,
    pub online_group_ops_mean: f64,
    pub online_field_ops_mean: f64,
    pub amortized_group_ops: f64,
    pub amortized_field_ops: f64,
    pub amortized_set0_cost: f64,
    pub amortized_set1_cost: f64,
    pub aa_rel_gap: f64,
    pub ratio_to_bench_group: f64,
    pub ratio_to_bench_field: f64,
    pub total_hits: u64,
}

#[derive(Clone, Debug)]
pub struct CellSummary {
    pub p: u64,
    pub b_curve: u64,
    pub r: u64,
    pub m: usize,
    pub fb_size: usize,
    pub n_ntt: usize,
    pub t_bench: f64,
    pub bijection_mismatches: usize,
    pub conv2_mismatches: usize,
    pub decoders: Vec<DecoderMetrics>,
}

#[derive(Clone, Debug)]
pub struct RhoSummary {
    pub p: u64,
    pub r: u64,
    pub mean_group_ops: f64,
    pub mean_field_ops: f64,
    pub field_ops_per_group_op: f64,
    pub verified_count: usize,
    pub total_count: usize,
}

#[derive(Clone, Debug)]
pub struct ExponentFit {
    pub m: usize,
    pub decoder: &'static str,
    pub coordinate_accessible: bool,
    pub unit: &'static str,
    pub c_all: f64,
    pub c_windows: Vec<(String, f64)>,
    pub threshold: f64,
    pub falsifier_fired: bool,
}

#[derive(Clone, Debug)]
pub struct FullExperimentReport {
    pub cells: Vec<CellSummary>,
    pub rho: Vec<RhoSummary>,
    pub fits: Vec<ExponentFit>,
    pub total_bijection_mismatches: usize,
    pub total_conv2_mismatches: usize,
    pub total_rho_failures: usize,
    pub max_aa_rel_gap: f64,
    pub p1_pass: bool,
    pub p2_pass: bool,
    pub p3_pass: bool,
    pub falsifier_fired: bool,
}

pub fn factorial(m: usize) -> f64 {
    let mut acc = 1.0f64;
    for k in 2..=m {
        acc *= k as f64;
    }
    acc
}

pub fn t_benchmark(r: u64, m: usize) -> f64 {
    let exp = (m as f64 - 2.0) / (2.0 * (m as f64));
    (r as f64).powf(exp) / factorial(m)
}

pub fn ols_log_log_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let lx: Vec<f64> = xs.iter().map(|&x| x.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|&y| y.ln()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut num = 0.0f64;
    let mut den = 0.0f64;
    for i in 0..lx.len() {
        let dx = lx[i] - mx;
        num += dx * (ly[i] - my);
        den += dx * dx;
    }
    num / den
}

pub fn generate_targets(
    curve: &Curve,
    fb: &[Point],
    m: usize,
    rng: &mut SplitMix64,
    count: usize,
    planted: usize,
) -> Vec<Point> {
    let mut targets = Vec::with_capacity(count);
    let mut dummy = OpCounter::default();
    for _ in 0..planted {
        let mut acc = Point::Inf;
        for _ in 0..m {
            let idx = rng.gen_range(fb.len() as u64) as usize;
            acc = curve.add(acc, fb[idx], &mut dummy);
        }
        targets.push(acc);
    }
    while targets.len() < count {
        let k = 1 + rng.gen_range(curve.r - 1);
        targets.push(curve.scalar_mul(k, curve.g, &mut dummy));
    }
    targets
}

pub fn run_full_experiment() -> FullExperimentReport {
    let mut cells = Vec::new();
    let mut rho_summaries = Vec::new();

    for &p in &PRIMES {
        let curve = Curve::find_ordinary_prime_curve(p);
        let dlog_map = curve.build_oracle_dlog_table();

        // Matched Teske-Brent Pollard rho on 10 seeded targets
        let mut rho_rng = SplitMix64::new(ROOT_SEED ^ p.wrapping_mul(0x517cc1b727220a95));
        let mut rho_gops = 0u64;
        let mut rho_fops = 0u64;
        let mut rho_ok = 0usize;
        let mut dummy = OpCounter::default();
        for t_idx in 0..RHO_TARGETS {
            let secret_k = 1 + rho_rng.gen_range(curve.r - 1);
            let q = curve.scalar_mul(secret_k, curve.g, &mut dummy);
            let res = solve_teske_brent_rho(
                &curve,
                q,
                secret_k,
                ROOT_SEED ^ (p << 16) ^ (t_idx as u64),
            );
            if res.verified {
                rho_ok += 1;
            }
            rho_gops += res.ops.group_ops;
            rho_fops += res.ops.total_fp_ops();
        }
        let mean_rho_g = (rho_gops as f64) / (RHO_TARGETS as f64);
        let mean_rho_f = (rho_fops as f64) / (RHO_TARGETS as f64);
        let fops_per_gop = mean_rho_f / mean_rho_g;
        rho_summaries.push(RhoSummary {
            p,
            r: curve.r,
            mean_group_ops: mean_rho_g,
            mean_field_ops: mean_rho_f,
            field_ops_per_group_op: fops_per_gop,
            verified_count: rho_ok,
            total_count: RHO_TARGETS,
        });

        for &m in &[3usize, 4usize] {
            let fb_size = (curve.r as f64).powf(1.0 / (m as f64)).round() as usize;
            let mut cell_rng =
                SplitMix64::new(ROOT_SEED ^ p.wrapping_mul(0x9e3779b97f4a7c15) ^ (m as u64));
            let fb = curve.sample_factor_base(fb_size, &mut cell_rng);
            let fb_logs: Vec<u64> = fb.iter().map(|pt| *dlog_map.get(pt).unwrap()).collect();

            let targets_s0 =
                generate_targets(&curve, &fb, m, &mut cell_rng, TARGETS_PER_SET, PLANTED_PER_SET);
            let targets_s1 =
                generate_targets(&curve, &fb, m, &mut cell_rng, TARGETS_PER_SET, PLANTED_PER_SET);
            let all_targets: Vec<Point> = targets_s0
                .iter()
                .chain(targets_s1.iter())
                .copied()
                .collect();

            let enum_dec = DirectEnumDecoder::new(&fb);
            let mitm_dec = PairMitmDecoder::new(&curve, &fb);
            let ntt_dec = NttConvDecoder::new(&fb_logs, curve.r as usize, m);
            let horner_dec = if m == 3 {
                Some(SplitHornerM3Decoder::new(&curve, &fb))
            } else {
                None
            };

            let conv2_mismatches = ntt_dec.verify_conv2_identity(&fb_logs, curve.r as usize);
            let mut bijection_mismatches = 0usize;

            // Collect per-target results for each decoder
            let mut enum_res = Vec::with_capacity(all_targets.len());
            let mut mitm_res = Vec::with_capacity(all_targets.len());
            let mut ntt_res = Vec::with_capacity(all_targets.len());
            let mut horner_res = Vec::with_capacity(all_targets.len());

            for &t in &all_targets {
                let re = if m == 3 {
                    enum_dec.decode_m3(&curve, &fb, t)
                } else {
                    enum_dec.decode_m4(&curve, &fb, t)
                };
                let rm = if m == 3 {
                    mitm_dec.decode_m3(&curve, &fb, t)
                } else {
                    mitm_dec.decode_m4(&curve, t)
                };
                let t_log = *dlog_map.get(&t).unwrap();
                let rn = ntt_dec.decode(t_log);

                if re.count != rm.count || re.count != rn.count {
                    bijection_mismatches += 1;
                }
                if let Some(ref hd) = horner_dec {
                    let rh = hd.decode_m3(&curve, &fb, t);
                    if rh.count != re.count {
                        bijection_mismatches += 1;
                    }
                    // Verify witness if present
                    if let Some(ref w) = rh.witness {
                        let mut chk = Point::Inf;
                        for &idx in w {
                            chk = curve.add(chk, fb[idx], &mut dummy);
                        }
                        if chk != t {
                            bijection_mismatches += 1;
                        }
                    }
                    horner_res.push(rh);
                }
                // Verify witnesses from enum and mitm
                for w in [&re.witness, &rm.witness].into_iter().flatten() {
                    let mut chk = Point::Inf;
                    for &idx in w {
                        chk = curve.add(chk, fb[idx], &mut dummy);
                    }
                    if chk != t {
                        bijection_mismatches += 1;
                    }
                }
                enum_res.push(re);
                mitm_res.push(rm);
                ntt_res.push(rn);
            }

            let t_bench = t_benchmark(curve.r, m);
            let t_bench_field = t_bench * fops_per_gop;

            let summarize = |name: &'static str,
                             coord_acc: bool,
                             setup: OpCounter,
                             results: &[crate::decoders::DecodeResult],
                             use_field_for_aa: bool|
             -> DecoderMetrics {
                let n = results.len() as f64;
                let s0 = TARGETS_PER_SET;
                let online_g_mean =
                    results.iter().map(|r| r.ops.group_ops as f64).sum::<f64>() / n;
                let online_f_mean =
                    results.iter().map(|r| r.ops.total_field_ops() as f64).sum::<f64>() / n;
                let amort_g = (setup.group_ops as f64) / (fb_size as f64) + online_g_mean;
                let amort_f =
                    (setup.total_field_ops() as f64) / (fb_size as f64) + online_f_mean;

                let set_cost = |slice: &[crate::decoders::DecodeResult]| -> f64 {
                    let sn = slice.len() as f64;
                    if use_field_for_aa {
                        (setup.total_field_ops() as f64) / (fb_size as f64)
                            + slice.iter().map(|r| r.ops.total_field_ops() as f64).sum::<f64>()
                                / sn
                    } else {
                        (setup.group_ops as f64) / (fb_size as f64)
                            + slice.iter().map(|r| r.ops.group_ops as f64).sum::<f64>() / sn
                    }
                };
                let c0 = set_cost(&results[..s0]);
                let c1 = set_cost(&results[s0..]);
                let denom = ((c0 + c1) * 0.5).max(1e-12);
                let aa_gap = (c0 - c1).abs() / denom;
                let total_hits = results.iter().filter(|r| r.count > 0).count() as u64;

                DecoderMetrics {
                    name,
                    coordinate_accessible: coord_acc,
                    setup_group_ops: setup.group_ops,
                    setup_field_ops: setup.total_field_ops(),
                    online_group_ops_mean: online_g_mean,
                    online_field_ops_mean: online_f_mean,
                    amortized_group_ops: amort_g,
                    amortized_field_ops: amort_f,
                    amortized_set0_cost: c0,
                    amortized_set1_cost: c1,
                    aa_rel_gap: aa_gap,
                    ratio_to_bench_group: if amort_g > 0.0 {
                        amort_g / t_bench
                    } else {
                        amort_f / t_bench_field
                    },
                    ratio_to_bench_field: amort_f / t_bench_field,
                    total_hits,
                }
            };

            let mut decoders = vec![
                summarize("direct_enum", true, enum_dec.setup_ops, &enum_res, false),
                summarize("pair_mitm", true, mitm_dec.setup_ops, &mitm_res, false),
                summarize("ntt_conv", false, ntt_dec.setup_ops, &ntt_res, true),
            ];
            if let Some(ref hd) = horner_dec {
                decoders.push(summarize(
                    "split_horner",
                    true,
                    hd.setup_ops,
                    &horner_res,
                    true,
                ));
            }

            cells.push(CellSummary {
                p,
                b_curve: curve.b,
                r: curve.r,
                m,
                fb_size,
                n_ntt: ntt_dec.n_ntt,
                t_bench,
                bijection_mismatches,
                conv2_mismatches,
                decoders,
            });
        }
    }

    // Fit log-log exponents c in B for every (m, decoder)
    let mut fits = Vec::new();
    for &m in &[3usize, 4usize] {
        let threshold = (m as f64 - 1.0) / 2.0;
        let m_cells: Vec<&CellSummary> = cells.iter().filter(|c| c.m == m).collect();
        let names: Vec<(&'static str, bool, &'static str)> = if m == 3 {
            vec![
                ("direct_enum", true, "group_ops"),
                ("pair_mitm", true, "group_ops"),
                ("ntt_conv", false, "field_ops"),
                ("split_horner", true, "field_ops"),
            ]
        } else {
            vec![
                ("direct_enum", true, "group_ops"),
                ("pair_mitm", true, "group_ops"),
                ("ntt_conv", false, "field_ops"),
            ]
        };
        for (name, coord_acc, unit) in names {
            let bs: Vec<f64> = m_cells.iter().map(|c| c.fb_size as f64).collect();
            let ys: Vec<f64> = m_cells
                .iter()
                .map(|c| {
                    let d = c.decoders.iter().find(|d| d.name == name).unwrap();
                    if unit == "group_ops" {
                        d.amortized_group_ops
                    } else {
                        d.amortized_field_ops
                    }
                })
                .collect();
            let c_all = ols_log_log_slope(&bs, &ys);
            let mut c_windows = Vec::new();
            let mut any_win_below = false;
            for w in 0..=(m_cells.len() - 3) {
                let slope = ols_log_log_slope(&bs[w..w + 3], &ys[w..w + 3]);
                let label = format!(
                    "{},{},{}",
                    m_cells[w].p,
                    m_cells[w + 1].p,
                    m_cells[w + 2].p
                );
                if coord_acc && slope < threshold - 1e-9 {
                    any_win_below = true;
                }
                c_windows.push((label, slope));
            }
            fits.push(ExponentFit {
                m,
                decoder: name,
                coordinate_accessible: coord_acc,
                unit,
                c_all,
                c_windows,
                threshold,
                falsifier_fired: any_win_below,
            });
        }
    }

    let total_bijection_mismatches: usize = cells.iter().map(|c| c.bijection_mismatches).sum();
    let total_conv2_mismatches: usize = cells.iter().map(|c| c.conv2_mismatches).sum();
    let total_rho_failures: usize = rho_summaries
        .iter()
        .map(|r| r.total_count - r.verified_count)
        .sum();
    let max_aa_rel_gap = cells
        .iter()
        .flat_map(|c| c.decoders.iter().map(|d| d.aa_rel_gap))
        .fold(0.0f64, f64::max);

    let p1_pass = cells
        .iter()
        .filter(|c| c.p >= 16411)
        .flat_map(|c| c.decoders.iter().filter(|d| d.coordinate_accessible))
        .all(|d| d.ratio_to_bench_group >= 10.0 && d.ratio_to_bench_field >= 10.0);
    let p2_pass = fits.iter().all(|f| f.c_all >= f.threshold - 1e-9);
    let p3_pass = total_bijection_mismatches == 0
        && total_conv2_mismatches == 0
        && total_rho_failures == 0
        && max_aa_rel_gap <= 0.10;
    let falsifier_fired = fits.iter().any(|f| f.falsifier_fired);

    FullExperimentReport {
        cells,
        rho: rho_summaries,
        fits,
        total_bijection_mismatches,
        total_conv2_mismatches,
        total_rho_failures,
        max_aa_rel_gap,
        p1_pass,
        p2_pass,
        p3_pass,
        falsifier_fired,
    }
}

/// Single-seed Otto harness arm execution at p = 16411, m = 3 (B = 25).
/// Returns integer metrics for Otto's canonical JSON ledger.
pub fn run_otto_arm(arm: &str, seed: u64) -> String {
    let p = 16411u64;
    let m = 3usize;
    let curve = Curve::find_ordinary_prime_curve(p);
    let fb_size = (curve.r as f64).powf(1.0 / 3.0).round() as usize;
    let mut rng = SplitMix64::new(ROOT_SEED ^ seed.wrapping_mul(0x9e3779b97f4a7c15));
    let fb = curve.sample_factor_base(fb_size, &mut rng);
    let targets = generate_targets(&curve, &fb, m, &mut rng, 1, 1);
    let target = targets[0];

    let (amort_ops, field_ops, hits, mismatches) = match arm {
        "direct_enum" | "aa_direct_enum" => {
            let dec = DirectEnumDecoder::new(&fb);
            let res = dec.decode_m3(&curve, &fb, target);
            (
                res.ops.group_ops,
                res.ops.total_field_ops(),
                u64::from(res.count > 0),
                0u64,
            )
        }
        "pair_mitm" => {
            let dec = PairMitmDecoder::new(&curve, &fb);
            let res = dec.decode_m3(&curve, &fb, target);
            let ref_dec = DirectEnumDecoder::new(&fb);
            let ref_res = ref_dec.decode_m3(&curve, &fb, target);
            let mm = u64::from(res.count != ref_res.count);
            let amort_g = dec.setup_ops.group_ops / (fb_size as u64) + res.ops.group_ops;
            let amort_f =
                dec.setup_ops.total_field_ops() / (fb_size as u64) + res.ops.total_field_ops();
            (amort_g, amort_f, u64::from(res.count > 0), mm)
        }
        "ntt_conv" => {
            let dlog = curve.build_oracle_dlog_table();
            let fb_logs: Vec<u64> = fb.iter().map(|pt| *dlog.get(pt).unwrap()).collect();
            let dec = NttConvDecoder::new(&fb_logs, curve.r as usize, m);
            let res = dec.decode(*dlog.get(&target).unwrap());
            let mm = dec.verify_conv2_identity(&fb_logs, curve.r as usize) as u64;
            let amort_f = dec.setup_ops.total_field_ops() / (fb_size as u64);
            (amort_f, amort_f, u64::from(res.count > 0), mm)
        }
        "split_horner" => {
            let dec = SplitHornerM3Decoder::new(&curve, &fb);
            let res = dec.decode_m3(&curve, &fb, target);
            let ref_dec = DirectEnumDecoder::new(&fb);
            let ref_res = ref_dec.decode_m3(&curve, &fb, target);
            let mm = u64::from(res.count != ref_res.count);
            let amort_f =
                dec.setup_ops.total_field_ops() / (fb_size as u64) + res.ops.total_field_ops();
            (amort_f, amort_f, u64::from(res.count > 0), mm)
        }
        _ => panic!("unknown otto arm: {arm}"),
    };

    format!(
        "{{\"metrics\":{{\"amortized_ops\":{amort_ops},\"field_ops\":{field_ops},\"hits\":{hits},\"mismatches\":{mismatches}}}}}"
    )
}
