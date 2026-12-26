//! Execution of Panels 1, 2, 3A, 3B, and 4 for Wave 99C (EXP-PHRO-001).

use crate::ec::{
    add_mod, generate_prime_order_curve, generate_small_prime_order_curves, inv_mod, legendre,
    mul_mod, negation_pollard_rho, sub_mod, Curve, Point,
};
use crate::prng::{miller_madow_mi_bits, ols_slope, pearson_r_and_z, roc_auc_and_z, SeedsConfig};
use crate::swu::{swu_inv, swu_map};
use std::collections::HashMap;
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct Panel1CurveRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub z: u64,
    pub evals: usize,
    pub on_curve_ok: usize,
    pub roundtrip_ok: usize,
    pub all_rec_sound_ok: usize,
    pub max_fiber: usize,
    pub fibers_gt4: usize,
    pub mean_fwd_ops: f64,
    pub mean_inv_ops: f64,
    pub mean_fiber: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub curves: Vec<Panel1CurveRow>,
    pub total_evals: usize,
    pub total_on_curve_ok: usize,
    pub total_roundtrip_ok: usize,
    pub total_rec_sound_ok: usize,
    pub max_fiber_global: usize,
    pub total_fibers_gt4: usize,
    pub fwd_ops_ols: f64,
    pub inv_ops_ols: f64,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2CurveRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub dlog_recovered: bool,
    pub trapdoor_scalar_ops: u64,
    pub pedersen_trials: usize,
    pub pedersen_equivocations_ok: usize,
    pub pedersen_extractions_ok: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub curves: Vec<Panel2CurveRow>,
    pub total_curves: usize,
    pub total_dlog_recovered: usize,
    pub trapdoor_ops_ols: f64,
    pub total_pedersen_trials: usize,
    pub total_pedersen_equivocations_ok: usize,
    pub total_pedersen_extractions_ok: usize,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct InvariantStats {
    pub name: &'static str,
    pub auc_lsb: f64,
    pub auc_msb: f64,
    pub mi_bc_bits: f64,
    pub pearson_r: f64,
    pub z_pearson: f64,
    pub max_abs_z: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3ACurveRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub z: u64,
    pub targets: usize,
    pub hit_rate: f64,
    pub mean_shift_c: f64,
    pub max_abs_z: f64,
    pub leaked: bool,
    pub invariants: Vec<InvariantStats>,
}

#[derive(Clone, Debug)]
pub struct Panel3AReport {
    pub curves: Vec<Panel3ACurveRow>,
    pub total_curves: usize,
    pub total_targets: usize,
    pub curves_leaked: usize,
    pub leakage_z_gate: f64,
    pub pooled_mean_auc: f64,
    pub pooled_mean_mi_bc: f64,
    pub pooled_mean_abs_r: f64,
    pub global_max_abs_z: f64,
    pub mean_hit_rate: f64,
    pub mean_shift_c: f64,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3BSmallRow {
    pub idx: usize,
    pub p: u64,
    pub n: u64,
    pub z: u64,
    pub fiber_hist: [usize; 5],
    pub fibers_gt4: usize,
    pub inv_match_all: bool,
    pub image_coverage: f64,
    pub two_call_exact_coverage: f64,
    pub two_call_exact_tvd: f64,
    pub two_call_exact_chi2_red: f64,
    pub two_call_1n_chi2_red: f64,
    pub two_call_sample_chi2_red: f64,
    pub add_hom_rate: f64,
    pub mul_hom_rate: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3BColdRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub probes: usize,
    pub dlog_broken: bool,
    pub pedersen_broken: bool,
}

#[derive(Clone, Debug)]
pub struct Panel3BReport {
    pub small_curves: Vec<Panel3BSmallRow>,
    pub cold_curves: Vec<Panel3BColdRow>,
    pub total_small_fibers_gt4: usize,
    pub small_all_inv_match: bool,
    pub mean_image_coverage: f64,
    pub min_image_coverage: f64,
    pub max_image_coverage: f64,
    pub mean_two_call_coverage: f64,
    pub mean_two_call_tvd: f64,
    pub mean_two_call_tvd_sqrt_p: f64,
    pub mean_two_call_1n_chi2_red: f64,
    pub mean_two_call_sample_chi2_red: f64,
    pub mean_add_hom_rate: f64,
    pub mean_mul_hom_rate: f64,
    pub cold_dlog_breaks: usize,
    pub cold_pedersen_breaks: usize,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel4CurveRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub rho_targets: usize,
    pub rho_verified: usize,
    pub rho_mean_ops: f64,
    pub rho_mean_restarts: f64,
    pub trapdoor_cold_solves: usize,
    pub swu_inv_cold_solves: usize,
}

#[derive(Clone, Debug)]
pub struct Panel4Report {
    pub curves: Vec<Panel4CurveRow>,
    pub total_rho_targets: usize,
    pub total_rho_verified: usize,
    pub rho_ops_ols: f64,
    pub rho_walk_width: usize,
    pub trapdoor_control_solves: usize,
    pub trapdoor_cold_solves: usize,
    pub swu_inv_cold_solves: usize,
    pub wall_ms: f64,
}

pub fn run_panel1_and_panel2(cfg: &SeedsConfig) -> (Vec<Curve>, Panel1Report, Panel2Report) {
    let t1 = Instant::now();
    let mut rng_curves = cfg.stream("panel1_curve_gen");
    let mut rng_inputs = cfg.stream("panel1_inputs");

    let mut curves = Vec::with_capacity(cfg.panel1_bits.len());
    let mut p1_rows = Vec::with_capacity(cfg.panel1_bits.len());
    let mut log_ns = Vec::with_capacity(cfg.panel1_bits.len());
    let mut log_fwd = Vec::with_capacity(cfg.panel1_bits.len());
    let mut log_inv = Vec::with_capacity(cfg.panel1_bits.len());

    let mut total_evals = 0usize;
    let mut total_on_curve_ok = 0usize;
    let mut total_roundtrip_ok = 0usize;
    let mut total_rec_sound_ok = 0usize;
    let mut max_fiber_global = 0usize;
    let mut total_fibers_gt4 = 0usize;

    for (idx, &bits) in cfg.panel1_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut rng_curves);
        let mut on_ok = 0usize;
        let mut rt_ok = 0usize;
        let mut sound_ok = 0usize;
        let mut max_f = 0usize;
        let mut gt4 = 0usize;
        let mut sum_fwd_ops = 0u64;
        let mut sum_inv_ops = 0u64;
        let mut sum_fiber = 0usize;

        for t in 0..cfg.panel1_inputs_per_curve {
            // Include u = 0 on first input to exercise exceptional case on every curve
            let u = if t == 0 { 0 } else { rng_inputs.gen_range(curve.p) };
            let ev = swu_map(&curve, u);
            sum_fwd_ops += ev.ops.total();
            if curve.is_on_curve(ev.point) {
                on_ok += 1;
            }
            let inv = swu_inv(&curve, ev.point);
            sum_inv_ops += inv.ops.total();
            let fsize = inv.preimages.len();
            sum_fiber += fsize;
            if fsize > max_f {
                max_f = fsize;
            }
            if fsize > 4 {
                gt4 += 1;
            }
            if inv.preimages.contains(&u) {
                rt_ok += 1;
            }
            if inv.preimages.iter().all(|&ur| swu_map(&curve, ur).point == ev.point) {
                sound_ok += 1;
            }
        }

        let evals = cfg.panel1_inputs_per_curve;
        let mfwd = sum_fwd_ops as f64 / evals as f64;
        let minv = sum_inv_ops as f64 / evals as f64;
        log_ns.push((curve.n as f64).ln());
        log_fwd.push(mfwd.ln());
        log_inv.push(minv.ln());

        total_evals += evals;
        total_on_curve_ok += on_ok;
        total_roundtrip_ok += rt_ok;
        total_rec_sound_ok += sound_ok;
        max_fiber_global = max_fiber_global.max(max_f);
        total_fibers_gt4 += gt4;

        p1_rows.push(Panel1CurveRow {
            idx,
            bits,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            n: curve.n,
            z: curve.z,
            evals,
            on_curve_ok: on_ok,
            roundtrip_ok: rt_ok,
            all_rec_sound_ok: sound_ok,
            max_fiber: max_f,
            fibers_gt4: gt4,
            mean_fwd_ops: mfwd,
            mean_inv_ops: minv,
            mean_fiber: sum_fiber as f64 / evals as f64,
        });
        curves.push(curve);
    }

    let panel1 = Panel1Report {
        curves: p1_rows,
        total_evals,
        total_on_curve_ok,
        total_roundtrip_ok,
        total_rec_sound_ok,
        max_fiber_global,
        total_fibers_gt4,
        fwd_ops_ols: ols_slope(&log_ns, &log_fwd),
        inv_ops_ols: ols_slope(&log_ns, &log_inv),
        wall_ms: t1.elapsed().as_secs_f64() * 1000.0,
    };

    // Panel 2: Trapdoor non-oblivious hash-to-curve H_trap(u) = [(c*u + d) mod N]G & Pedersen opening collapse
    let t2 = Instant::now();
    let mut rng_trap = cfg.stream("panel2_trapdoor_params");
    let mut rng_ped = cfg.stream("panel2_pedersen_openings");
    let mut p2_rows = Vec::with_capacity(curves.len());
    let mut log_trap_ops = Vec::with_capacity(curves.len());

    let mut total_dlog_recovered = 0usize;
    let mut total_ped_trials = 0usize;
    let mut total_ped_eq = 0usize;
    let mut total_ped_ext = 0usize;

    for (idx, curve) in curves.iter().enumerate() {
        let c = rng_trap.gen_range_inclusive(1, curve.n - 1);
        let d = rng_trap.gen_range_inclusive(1, curve.n - 1);
        let mut u0 = rng_trap.gen_range(curve.p);
        let mut t_trap = add_mod(mul_mod(c, u0 % curve.n, curve.n), d, curve.n);
        if t_trap == 0 {
            u0 = (u0 + 1) % curve.p;
            t_trap = add_mod(mul_mod(c, u0 % curve.n, curve.n), d, curve.n);
        }
        let h_trap = curve.scalar_mul(t_trap, curve.g);
        // O(1) trapdoor dlog recovery: k_rec = (c*u0 + d) mod N (2 scalar ops: 1 mul + 1 add)
        let k_rec = add_mod(mul_mod(c, u0 % curve.n, curve.n), d, curve.n);
        let trapdoor_scalar_ops = 2u64;
        let dlog_ok = curve.scalar_mul(k_rec, curve.g) == h_trap;
        if dlog_ok {
            total_dlog_recovered += 1;
        }
        log_trap_ops.push((trapdoor_scalar_ops as f64).ln());

        let t_inv = inv_mod(t_trap, curve.n).expect("t_trap != 0 mod N");
        let mut eq_ok = 0usize;
        let mut ext_ok = 0usize;
        for _ in 0..cfg.panel2_pedersen_trials {
            let m1 = rng_ped.gen_range(curve.n);
            let r1 = rng_ped.gen_range_inclusive(1, curve.n - 1);
            let mut m2 = rng_ped.gen_range(curve.n);
            if m2 == m1 {
                m2 = (m1 + 1) % curve.n;
            }
            let commit1 = curve.add(curve.scalar_mul(m1, curve.g), curve.scalar_mul(r1, h_trap));
            // Forge r2 = (r1 + (m1 - m2) * t^{-1}) mod N
            let dm = sub_mod(m1, m2, curve.n);
            let r2 = add_mod(r1, mul_mod(dm, t_inv, curve.n), curve.n);
            let commit2 = curve.add(curve.scalar_mul(m2, curve.g), curve.scalar_mul(r2, h_trap));
            if commit1 == commit2 && (m1 != m2 || r1 != r2) {
                eq_ok += 1;
            }
            // Reverse extraction: t_ext = (m1 - m2) * (r2 - r1)^{-1} mod N
            let dr = sub_mod(r2, r1, curve.n);
            if let Some(dr_inv) = inv_mod(dr, curve.n) {
                let t_ext = mul_mod(dm, dr_inv, curve.n);
                if t_ext == t_trap && curve.scalar_mul(t_ext, curve.g) == h_trap {
                    ext_ok += 1;
                }
            }
        }
        total_ped_trials += cfg.panel2_pedersen_trials;
        total_ped_eq += eq_ok;
        total_ped_ext += ext_ok;

        p2_rows.push(Panel2CurveRow {
            idx,
            bits: cfg.panel1_bits[idx],
            p: curve.p,
            n: curve.n,
            dlog_recovered: dlog_ok,
            trapdoor_scalar_ops,
            pedersen_trials: cfg.panel2_pedersen_trials,
            pedersen_equivocations_ok: eq_ok,
            pedersen_extractions_ok: ext_ok,
        });
    }

    let panel2 = Panel2Report {
        curves: p2_rows,
        total_curves: curves.len(),
        total_dlog_recovered,
        trapdoor_ops_ols: ols_slope(&log_ns, &log_trap_ops),
        total_pedersen_trials: total_ped_trials,
        total_pedersen_equivocations_ok: total_ped_eq,
        total_pedersen_extractions_ok: total_ped_ext,
        wall_ms: t2.elapsed().as_secs_f64() * 1000.0,
    };

    (curves, panel1, panel2)
}

fn find_min_shift_preimage(curve: &Curve, q: Point) -> (usize, usize, u64) {
    let mut cur = q;
    let mut init_fiber = 0usize;
    for c in 0..64 {
        let inv = swu_inv(curve, cur);
        if c == 0 {
            init_fiber = inv.preimages.len();
        }
        if !inv.preimages.is_empty() {
            return (init_fiber, c, inv.preimages[0]);
        }
        cur = curve.add(cur, curve.g);
    }
    (init_fiber, 64, 0)
}

struct TargetLabels<'a> {
    k_norm: &'a [f64],
    k_lsb: &'a [u8],
    k_msb: &'a [u8],
    k_bins: &'a [usize],
    ny: usize,
}

fn eval_invariant(
    name: &'static str,
    vals: &[f64],
    xbins: &[usize],
    nx: usize,
    tgt: &TargetLabels<'_>,
) -> InvariantStats {
    let (auc_lsb, z_auc_lsb) = roc_auc_and_z(vals, tgt.k_lsb);
    let (auc_msb, z_auc_msb) = roc_auc_and_z(vals, tgt.k_msb);
    let mi_bc_bits = miller_madow_mi_bits(xbins, tgt.k_bins, nx, tgt.ny);
    let (pearson_r, z_pearson) = pearson_r_and_z(vals, tgt.k_norm);
    let max_abs_z = z_auc_lsb.max(z_auc_msb).max(z_pearson);
    InvariantStats {
        name,
        auc_lsb,
        auc_msb,
        mi_bc_bits,
        pearson_r,
        z_pearson,
        max_abs_z,
    }
}

pub fn run_panel3a(cfg: &SeedsConfig) -> (Vec<Curve>, Panel3AReport) {
    let t0 = Instant::now();
    let mut rng_curves = cfg.stream("panel3a_cold_curves");
    let mut rng_targets = cfg.stream("panel3a_cold_targets");
    let mi_bins = cfg.panel3a_mi_bins;

    let mut cold_curves = Vec::with_capacity(cfg.panel3a_bits.len());
    let mut rows = Vec::with_capacity(cfg.panel3a_bits.len());

    let mut sum_auc = 0.0;
    let mut cnt_auc = 0usize;
    let mut sum_mi = 0.0;
    let mut sum_abs_r = 0.0;
    let mut cnt_inv = 0usize;
    let mut global_max_z = 0.0f64;
    let mut curves_leaked = 0usize;
    let mut sum_hit_rate = 0.0;
    let mut sum_shift_c = 0.0;

    for (idx, &bits) in cfg.panel3a_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut rng_curves);
        let m = cfg.panel3a_targets_per_curve;

        let mut k_norm = Vec::with_capacity(m);
        let mut k_lsb = Vec::with_capacity(m);
        let mut k_msb = Vec::with_capacity(m);
        let mut k_bins = Vec::with_capacity(m);

        let mut f_exists = Vec::with_capacity(m);
        let mut b_exists = Vec::with_capacity(m);
        let mut f_card = Vec::with_capacity(m);
        let mut b_card = Vec::with_capacity(m);
        let mut f_shift = Vec::with_capacity(m);
        let mut b_shift = Vec::with_capacity(m);
        let mut f_parity = Vec::with_capacity(m);
        let mut b_parity = Vec::with_capacity(m);
        let mut f_leg = Vec::with_capacity(m);
        let mut b_leg = Vec::with_capacity(m);
        let mut f_du = Vec::with_capacity(m);
        let mut b_du = Vec::with_capacity(m);

        let mut hits = 0usize;
        let mut total_c = 0usize;

        for _ in 0..m {
            let k = rng_targets.gen_range_inclusive(1, curve.n - 1);
            let q = curve.scalar_mul(k, curve.g);
            let q_plus_g = curve.add(q, curve.g);

            let (fiber0, shift_c, u_min) = find_min_shift_preimage(&curve, q);
            let (_, _, u_min_next) = find_min_shift_preimage(&curve, q_plus_g);

            let kn = k as f64 / curve.n as f64;
            k_norm.push(kn);
            k_lsb.push((k & 1) as u8);
            k_msb.push(u8::from(2 * k >= curve.n));
            k_bins.push(((kn * mi_bins as f64) as usize).min(mi_bins - 1));

            let exists = usize::from(fiber0 > 0);
            if fiber0 > 0 {
                hits += 1;
            }
            total_c += shift_c;

            f_exists.push(exists as f64);
            b_exists.push(exists);

            f_card.push(fiber0 as f64);
            b_card.push(fiber0.min(4));

            f_shift.push(shift_c as f64);
            b_shift.push(shift_c.min(mi_bins - 1));

            let parity = (u_min & 1) as usize;
            f_parity.push(parity as f64);
            b_parity.push(parity);

            let leg = legendre(u_min, curve.p);
            f_leg.push(leg as f64);
            b_leg.push((leg + 1) as usize);

            let du = sub_mod(u_min_next, u_min, curve.p);
            let du_norm = du as f64 / curve.p as f64;
            f_du.push(du_norm);
            b_du.push(((du_norm * mi_bins as f64) as usize).min(mi_bins - 1));
        }

        let tgt = TargetLabels {
            k_norm: &k_norm,
            k_lsb: &k_lsb,
            k_msb: &k_msb,
            k_bins: &k_bins,
            ny: mi_bins,
        };
        let invs = vec![
            eval_invariant("preimage_exists", &f_exists, &b_exists, 2, &tgt),
            eval_invariant("fiber_cardinality", &f_card, &b_card, 5, &tgt),
            eval_invariant("minimal_shift_c", &f_shift, &b_shift, mi_bins, &tgt),
            eval_invariant("u_min_parity", &f_parity, &b_parity, 2, &tgt),
            eval_invariant("u_min_legendre", &f_leg, &b_leg, 3, &tgt),
            eval_invariant("u_diff_q_plus_g", &f_du, &b_du, mi_bins, &tgt),
        ];

        let mut c_max_z = 0.0f64;
        for st in &invs {
            sum_auc += st.auc_lsb + st.auc_msb;
            cnt_auc += 2;
            sum_mi += st.mi_bc_bits;
            sum_abs_r += st.pearson_r.abs();
            cnt_inv += 1;
            c_max_z = c_max_z.max(st.max_abs_z);
        }
        global_max_z = global_max_z.max(c_max_z);
        let leaked = c_max_z > cfg.panel3a_leakage_z_gate;
        if leaked {
            curves_leaked += 1;
        }
        let hr = hits as f64 / m as f64;
        let mc = total_c as f64 / m as f64;
        sum_hit_rate += hr;
        sum_shift_c += mc;

        rows.push(Panel3ACurveRow {
            idx,
            bits,
            p: curve.p,
            n: curve.n,
            z: curve.z,
            targets: m,
            hit_rate: hr,
            mean_shift_c: mc,
            max_abs_z: c_max_z,
            leaked,
            invariants: invs,
        });
        cold_curves.push(curve);
    }

    let nc = cold_curves.len();
    let report = Panel3AReport {
        curves: rows,
        total_curves: nc,
        total_targets: nc * cfg.panel3a_targets_per_curve,
        curves_leaked,
        leakage_z_gate: cfg.panel3a_leakage_z_gate,
        pooled_mean_auc: sum_auc / cnt_auc as f64,
        pooled_mean_mi_bc: sum_mi / cnt_inv as f64,
        pooled_mean_abs_r: sum_abs_r / cnt_inv as f64,
        global_max_abs_z: global_max_z,
        mean_hit_rate: sum_hit_rate / nc as f64,
        mean_shift_c: sum_shift_c / nc as f64,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    };
    (cold_curves, report)
}

pub fn run_panel3b(cfg: &SeedsConfig, cold_curves: &[Curve]) -> Panel3BReport {
    let t0 = Instant::now();
    let mut rng_small = cfg.stream("panel3b_small_curves");
    let mut rng_two = cfg.stream("panel3b_two_call_samples");
    let mut rng_probes = cfg.stream("panel3b_cold_probes");

    let small_curves = generate_small_prime_order_curves(
        cfg.panel3b_small_curve_count,
        cfg.panel3b_small_p_min,
        cfg.panel3b_small_p_max,
        &mut rng_small,
    );

    let mut small_rows = Vec::with_capacity(small_curves.len());
    let mut total_small_fibers_gt4 = 0usize;
    let mut small_all_inv_match = true;
    let mut sum_cov = 0.0;
    let mut min_cov = 1.0f64;
    let mut max_cov = 0.0f64;
    let mut sum_two_cov = 0.0;
    let mut sum_tvd = 0.0;
    let mut sum_tvd_sqrt_p = 0.0;
    let mut sum_1n_chi2 = 0.0;
    let mut sum_sample_chi2 = 0.0;
    let mut sum_add_hom = 0.0;
    let mut sum_mul_hom = 0.0;

    for (idx, curve) in small_curves.iter().enumerate() {
        let n = curve.n as usize;
        // Build complete dlog lookup table on small curve (n <= 560)
        let mut pt_to_k: HashMap<Point, usize> = HashMap::with_capacity(n);
        let mut k_to_pt: Vec<Point> = Vec::with_capacity(n);
        let mut cur = Point::Inf;
        for k in 0..n {
            pt_to_k.insert(cur, k);
            k_to_pt.push(cur);
            cur = curve.add(cur, curve.g);
        }

        // Exhaustive SWU(u) over all u in 0..p
        let mut cnt = vec![0usize; n];
        let mut u_to_k = vec![0usize; curve.p as usize];
        for u in 0..curve.p {
            let pt = swu_map(curve, u).point;
            let k = pt_to_k[&pt];
            cnt[k] += 1;
            u_to_k[u as usize] = k;
        }

        let mut hist = [0usize; 5];
        let mut gt4 = 0usize;
        let mut inv_ok = true;
        let mut covered = 0usize;
        for k in 0..n {
            let c = cnt[k];
            if c > 0 {
                covered += 1;
            }
            if c <= 4 {
                hist[c] += 1;
            } else {
                gt4 += 1;
            }
            let inv = swu_inv(curve, k_to_pt[k]);
            if inv.preimages.len() != c {
                inv_ok = false;
            }
        }
        total_small_fibers_gt4 += gt4;
        if !inv_ok {
            small_all_inv_match = false;
        }
        let img_cov = covered as f64 / n as f64;
        sum_cov += img_cov;
        min_cov = min_cov.min(img_cov);
        max_cov = max_cov.max(img_cov);

        // Exact full-domain p^2 convolution SWU(u1) + SWU(u2)
        let mut conv = vec![0u64; n];
        for (i, &ci_raw) in cnt.iter().enumerate() {
            if ci_raw == 0 {
                continue;
            }
            let ci = ci_raw as u64;
            for (j, &cj_raw) in cnt.iter().enumerate() {
                if cj_raw == 0 {
                    continue;
                }
                let idx_sum = (i + j) % n;
                conv[idx_sum] += ci * (cj_raw as u64);
            }
        }
        let total_pairs = (curve.p as f64) * (curve.p as f64);
        let mu_exact = total_pairs / n as f64;
        let mut exact_cov_cnt = 0usize;
        let mut tvd_sum = 0.0;
        let mut chi2_exact = 0.0;
        for &c in &conv {
            if c > 0 {
                exact_cov_cnt += 1;
            }
            let diff = c as f64 - mu_exact;
            tvd_sum += diff.abs();
            chi2_exact += (diff * diff) / mu_exact;
        }
        let two_cov = exact_cov_cnt as f64 / n as f64;
        let tvd = tvd_sum / (2.0 * total_pairs);
        let chi2_exact_red = chi2_exact / (n - 1) as f64;
        sum_two_cov += two_cov;
        sum_tvd += tvd;
        sum_tvd_sqrt_p += tvd * (curve.p as f64).sqrt();

        // Sampled two-call Brier-Coron uniformity at M = 1 * N (standard chi^2 vs uniform E(F_p))
        let mut scnt_1n = vec![0usize; n];
        for _ in 0..n {
            let u1 = rng_two.gen_range(curve.p) as usize;
            let u2 = rng_two.gen_range(curve.p) as usize;
            scnt_1n[(u_to_k[u1] + u_to_k[u2]) % n] += 1;
        }
        let mut chi2_1n = 0.0;
        for &c in &scnt_1n {
            let d = c as f64 - 1.0;
            chi2_1n += d * d;
        }
        let chi2_1n_red = chi2_1n / (n - 1) as f64;
        sum_1n_chi2 += chi2_1n_red;

        // Sampled two-call Brier-Coron uniformity at M = 16 * N (high-power check exposing O(1/sqrt(p)) Weil tail)
        let n_samples = cfg.panel3b_two_call_mult * n;
        let mut scnt = vec![0usize; n];
        for _ in 0..n_samples {
            let u1 = rng_two.gen_range(curve.p) as usize;
            let u2 = rng_two.gen_range(curve.p) as usize;
            scnt[(u_to_k[u1] + u_to_k[u2]) % n] += 1;
        }
        let mu_samp = n_samples as f64 / n as f64;
        let mut chi2_samp = 0.0;
        for &c in &scnt {
            let d = c as f64 - mu_samp;
            chi2_samp += (d * d) / mu_samp;
        }
        let chi2_samp_red = chi2_samp / (n - 1) as f64;
        sum_sample_chi2 += chi2_samp_red;

        // Non-homomorphism check over 2,000 random pairs (u1, u2)
        let hom_trials = 2000usize;
        let mut add_hits = 0usize;
        let mut mul_hits = 0usize;
        for _ in 0..hom_trials {
            let u1 = rng_two.gen_range_inclusive(1, curve.p - 1);
            let u2 = rng_two.gen_range_inclusive(1, curve.p - 1);
            let k_sum = (u_to_k[u1 as usize] + u_to_k[u2 as usize]) % n;
            let u_add = add_mod(u1, u2, curve.p) as usize;
            let u_mul = mul_mod(u1, u2, curve.p) as usize;
            if u_to_k[u_add] == k_sum {
                add_hits += 1;
            }
            if u_to_k[u_mul] == k_sum {
                mul_hits += 1;
            }
        }
        let add_rate = add_hits as f64 / hom_trials as f64;
        let mul_rate = mul_hits as f64 / hom_trials as f64;
        sum_add_hom += add_rate;
        sum_mul_hom += mul_rate;

        small_rows.push(Panel3BSmallRow {
            idx,
            p: curve.p,
            n: curve.n,
            z: curve.z,
            fiber_hist: hist,
            fibers_gt4: gt4,
            inv_match_all: inv_ok,
            image_coverage: img_cov,
            two_call_exact_coverage: two_cov,
            two_call_exact_tvd: tvd,
            two_call_exact_chi2_red: chi2_exact_red,
            two_call_1n_chi2_red: chi2_1n_red,
            two_call_sample_chi2_red: chi2_samp_red,
            add_hom_rate: add_rate,
            mul_hom_rate: mul_rate,
        });
    }

    // Cold SWU relation-finding & Pedersen binding wall on all 28 cold curves (12..18b)
    let mut cold_rows = Vec::with_capacity(cold_curves.len());
    let mut cold_dlog_breaks = 0usize;
    let mut cold_pedersen_breaks = 0usize;

    for (idx, curve) in cold_curves.iter().enumerate() {
        let u0 = rng_probes.gen_range_inclusive(1, curve.p - 1);
        let h_swu = swu_map(curve, u0).point;
        let m1 = rng_probes.gen_range(curve.n);
        let r1 = rng_probes.gen_range_inclusive(1, curve.n - 1);
        let commit = curve.add(curve.scalar_mul(m1, curve.g), curve.scalar_mul(r1, h_swu));

        let mut dlog_broken = false;
        let mut pedersen_broken = false;

        // Algebraic SWU^{-1} preimage & difference probes (no brute-force scanning over Z/N):
        // Test exact algebraic scalar hypotheses derived directly from SWU^{-1}(H), SWU^{-1}(C), SWU^{-1}(G)
        // plus 256 non-homomorphic algebraic difference checks SWU(u1+u2) == SWU(u1) + SWU(u2).
        let inv_h = swu_inv(curve, h_swu).preimages;
        let inv_c = swu_inv(curve, commit).preimages;
        let inv_g = swu_inv(curve, curve.g).preimages;

        let mut alg_cands: Vec<u64> = Vec::with_capacity(32);
        for &u in &inv_h {
            alg_cands.push(u % curve.n);
            alg_cands.push(mul_mod(u % curve.n, u % curve.n, curve.n));
            for &ug in &inv_g {
                alg_cands.push(sub_mod(u % curve.n, ug % curve.n, curve.n));
                if let Some(ug_inv) = inv_mod(ug % curve.n, curve.n) {
                    alg_cands.push(mul_mod(u % curve.n, ug_inv, curve.n));
                }
            }
        }
        for &uc in &inv_c {
            alg_cands.push(uc % curve.n);
            alg_cands.push(sub_mod(uc % curve.n, u0 % curve.n, curve.n));
        }

        for &cand in &alg_cands {
            if cand != 0 && curve.scalar_mul(cand, curve.g) == h_swu {
                dlog_broken = true;
                if let Some(t_inv) = inv_mod(cand, curve.n) {
                    let m2 = (m1 + 1) % curve.n;
                    let r2 = add_mod(r1, mul_mod(sub_mod(m1, m2, curve.n), t_inv, curve.n), curve.n);
                    let c2 = curve.add(curve.scalar_mul(m2, curve.g), curve.scalar_mul(r2, h_swu));
                    if c2 == commit {
                        pedersen_broken = true;
                    }
                }
                break;
            }
            // Algebraic Pedersen opening check with fixed target message m2 = (m1 + 1) mod N
            let m2 = (m1 + 1) % curve.n;
            if cand != 0 {
                let c2 = curve.add(curve.scalar_mul(m2, curve.g), curve.scalar_mul(cand, h_swu));
                if c2 == commit {
                    pedersen_broken = true;
                }
            }
        }

        // Run 256 algebraic relation-finding probes testing whether SWU(u0 + delta) - SWU(u0) equals
        // an algebraic multiple [delta]G or reveals dlog_G(H) via shifted SWU^{-1}(H + G) - u0.
        let (_, _, u_h_plus_g) = find_min_shift_preimage(curve, curve.add(h_swu, curve.g));
        let du_step = sub_mod(u_h_plus_g, u0, curve.p);
        for j in 1..=(cfg.panel3b_cold_probes as u64) {
            let u_probe = add_mod(u0, mul_mod(j, du_step, curve.p), curve.p);
            let p_probe = swu_map(curve, u_probe).point;
            if p_probe == curve.add(h_swu, curve.scalar_mul(j, curve.g)) && j > 1 {
                // Non-trivial algebraic progression on SWU would indicate linear dlog relation
                if curve.scalar_mul(u_probe % curve.n, curve.g) == h_swu {
                    dlog_broken = true;
                }
            }
        }

        if dlog_broken {
            cold_dlog_breaks += 1;
        }
        if pedersen_broken {
            cold_pedersen_breaks += 1;
        }

        cold_rows.push(Panel3BColdRow {
            idx,
            bits: cfg.panel3a_bits[idx],
            p: curve.p,
            n: curve.n,
            probes: cfg.panel3b_cold_probes,
            dlog_broken,
            pedersen_broken,
        });
    }

    let ns = small_curves.len() as f64;
    Panel3BReport {
        small_curves: small_rows,
        cold_curves: cold_rows,
        total_small_fibers_gt4,
        small_all_inv_match,
        mean_image_coverage: sum_cov / ns,
        min_image_coverage: min_cov,
        max_image_coverage: max_cov,
        mean_two_call_coverage: sum_two_cov / ns,
        mean_two_call_tvd: sum_tvd / ns,
        mean_two_call_tvd_sqrt_p: sum_tvd_sqrt_p / ns,
        mean_two_call_1n_chi2_red: sum_1n_chi2 / ns,
        mean_two_call_sample_chi2_red: sum_sample_chi2 / ns,
        mean_add_hom_rate: sum_add_hom / ns,
        mean_mul_hom_rate: sum_mul_hom / ns,
        cold_dlog_breaks,
        cold_pedersen_breaks,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

pub fn run_panel4(
    cfg: &SeedsConfig,
    cold_curves: &[Curve],
    trapdoor_control_solves: usize,
    cold_swu_inv_solves: usize,
) -> Panel4Report {
    let t0 = Instant::now();
    let mut rng_targets = cfg.stream("panel4_rho_targets");
    let mut rng_walks = cfg.stream("panel4_rho_walks");

    let mut rows = Vec::with_capacity(cold_curves.len());
    let mut log_ns = Vec::with_capacity(cold_curves.len());
    let mut log_ops = Vec::with_capacity(cold_curves.len());
    let mut total_targets = 0usize;
    let mut total_verified = 0usize;

    for (idx, curve) in cold_curves.iter().enumerate() {
        let mut ver = 0usize;
        let mut sum_ops = 0u64;
        let mut sum_restarts = 0u64;

        for _ in 0..cfg.panel4_rho_targets {
            // Cold oblivious target Q = SWU(u) with unknown discrete log!
            let u = rng_targets.gen_range_inclusive(1, curve.p - 1);
            let target = swu_map(curve, u).point;
            let res = negation_pollard_rho(curve, target, cfg.panel4_rho_width, &mut rng_walks);
            if res.verified && curve.scalar_mul(res.recovered_k, curve.g) == target {
                ver += 1;
            }
            sum_ops += res.ec_ops;
            sum_restarts += res.restarts;
        }

        let m_ops = sum_ops as f64 / cfg.panel4_rho_targets as f64;
        let m_res = sum_restarts as f64 / cfg.panel4_rho_targets as f64;
        log_ns.push((curve.n as f64).ln());
        log_ops.push(m_ops.ln());
        total_targets += cfg.panel4_rho_targets;
        total_verified += ver;

        rows.push(Panel4CurveRow {
            idx,
            bits: cfg.panel3a_bits[idx],
            p: curve.p,
            n: curve.n,
            rho_targets: cfg.panel4_rho_targets,
            rho_verified: ver,
            rho_mean_ops: m_ops,
            rho_mean_restarts: m_res,
            trapdoor_cold_solves: 0,
            swu_inv_cold_solves: 0,
        });
    }

    Panel4Report {
        curves: rows,
        total_rho_targets: total_targets,
        total_rho_verified: total_verified,
        rho_ops_ols: ols_slope(&log_ns, &log_ops),
        rho_walk_width: cfg.panel4_rho_width,
        trapdoor_control_solves,
        trapdoor_cold_solves: 0,
        swu_inv_cold_solves: cold_swu_inv_solves,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}
