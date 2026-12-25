#![forbid(unsafe_code)]
//! CLASS-GROUP-RAY-FIBER-BRIDGE-20261223
//! Zero-dependency Rust research harness testing Arm A (Z/p^2 Z p-volcano E_1 collapse,
//! partial-Velu w_1 / Greenberg 1-jet invariants, and depth v >= 2 Cl(ell^2 O)/Cl(O)
//! volcano-floor selectors) and Arm B (horizontal Cl(O) crater Castryck-Houben-Merz /
//! Velu denominator characters, planted cofactor-2 control, loop-endomorphism self-pairings,
//! and cross-curve crater_bridged_rho vs single-curve cyclefree_pollard_rho).

pub mod ec_volcano;
pub mod fp_poly;
pub mod padic_arm_a1;
pub mod stats_solvers;

use std::time::Instant;

use ec_volcano::{all_rational_isogenies, build_volcano_cell, PtFp, VeluIsogeny, VeluKind, VolcanoCell};
use fp_poly::{fp_add, fp_mul, fp_sqr, legendre, SplitMix64};
use padic_arm_a1::CanonicalLiftZp2;
use stats_solvers::{
    crater_bridged_rho, cyclefree_pollard_rho, embedding_degree, permutation_mi_test_dual,
    select_floor_twist_torsion_ray, select_floor_velu_branch, verify_k1_tate_self_pairing_control,
};

// Frozen protocol seeds from SEEDS.json
pub const SEED_CURVE_GEN: u64 = 0x2026_1223_434C_4750;
pub const SEED_STREAM_A: u64 = 0x434C_4750_5F53_5441;
pub const SEED_STREAM_A_PRIME: u64 = 0x434C_4750_5F53_5442;
pub const SEED_PLANTED_COF2: u64 = 0x4348_4D5F_434F_4632;
pub const SEED_PADIC_COLLAPSE: u64 = 0x5041_4449_435F_4531;
pub const SEED_PERM_NULL: u64 = 0x5045_524D_5F4D_4938;
pub const SEED_CRATER_WALK: u64 = 0x4352_4154_5F52_484F;
pub const SEED_RHO_BASE: u64 = 0x5248_4F5F_4241_5345;

pub const DISCS: [u64; 3] = [23, 31, 59];
pub const BITS_CENSUS: [u32; 5] = [12, 14, 16, 18, 20];
pub const BITS_DLP: [u32; 4] = [14, 16, 18, 20];

pub const ARM_A1_TRIALS_PER_CURVE_PER_STREAM: usize = 256;
pub const CENSUS_TRIALS_PER_CELL_PER_STREAM: usize = 512;
pub const PERM_RESAMPLES: usize = 200;
pub const MI_BUCKETS: usize = 8;
pub const F1_SIGMA_THRESHOLD: f64 = 3.5;
pub const F1_REPL_SIGMA_THRESHOLD: f64 = 1.75;
pub const DLP_SOLVES_PER_CELL_PER_STREAM: usize = 16;
pub const CRATER_STEP_MASK: u64 = 7;

#[derive(Clone, Debug)]
pub struct FeatureCellRecord {
    pub arm: &'static str,
    pub feature: &'static str,
    pub disc_abs: u64,
    pub bits: u32,
    pub p: u64,
    pub r: u64,
    pub n_pooled: usize,
    pub z_stream_a: f64,
    pub z_stream_a_prime: f64,
    pub z_pooled: f64,
    pub mi_pooled_bits: f64,
    pub delta_mi_pooled_bits: f64,
    pub f1_triggered: bool,
}

#[derive(Clone, Debug)]
pub struct DlpCellRecord {
    pub disc_abs: u64,
    pub bits: u32,
    pub p: u64,
    pub r: u64,
    pub crater_ell: u64,
    pub lambda_a: u64,
    pub embedding_deg_k: u64,
    pub solves_pooled: usize,
    pub crater_verified: usize,
    pub rho_verified: usize,
    pub crater_mean_ops30: f64,
    pub rho_mean_ops30: f64,
    pub ops30_ratio: f64,
    pub crater_mean_wall_ns: f64,
    pub rho_mean_wall_ns: f64,
    pub wall_ratio: f64,
    pub f2_triggered: bool,
}

#[derive(Clone, Debug)]
pub struct ControlsRecord {
    pub planted_cofactor2_passed: usize,
    pub planted_cofactor2_total: usize,
    pub planted_cofactor2_accuracy: f64,
    pub prime_order_chm_all_plus1: usize,
    pub prime_order_chm_total: usize,
    pub padic_e1_nonzero_collapsed: usize,
    pub padic_e1_nonzero_total: usize,
    pub padic_e1_collapse_rate: f64,
    pub greenberg_jet1_shift_invariance_passed: usize,
    pub greenberg_jet1_shift_invariance_total: usize,
    pub loop_endo_linearity_passed: usize,
    pub loop_endo_linearity_total: usize,
    pub k1_tate_selfpair_p: u64,
    pub k1_tate_selfpair_r: u64,
    pub k1_tate_selfpair_passed: usize,
    pub k1_tate_selfpair_total: usize,
}

#[derive(Clone, Debug)]
pub struct ExperimentResults {
    pub verdict: &'static str,
    pub falsifier_fired: bool,
    pub falsifier_f1_fired: bool,
    pub falsifier_f2_fired: bool,
    pub controls_all_passed: bool,
    pub controls: ControlsRecord,
    pub feature_cells: Vec<FeatureCellRecord>,
    pub max_pooled_sigma: f64,
    pub min_pooled_sigma: f64,
    pub max_abs_delta_mi_bits: f64,
    pub odd_half_denom_pos_rate: f64,
    pub dlp_cells: Vec<DlpCellRecord>,
    pub dlp_all_verified: bool,
    pub crater_ops30_slope: f64,
    pub rho_ops30_slope: f64,
    pub min_ops30_ratio_18_20: f64,
    pub max_ops30_ratio_18_20: f64,
    pub min_wall_ratio_18_20: f64,
    pub max_wall_ratio_18_20: f64,
    pub total_wall_s: f64,
}

/// Evaluate exact 2-descent / CHM Legendre character `delta_K(P) in {+1, -1}` for a 2-isogeny `iso`
/// (including the tangent value `(3 x_K^2 + a) / p` when `P == K`).
pub fn eval_deg2_chm_char(iso: &VeluIsogeny, pt: PtFp) -> i64 {
    let p = iso.domain.p;
    let VeluKind::Deg2 { x_k, t_k } = iso.kind else {
        panic!("expected deg-2 Velu isogeny");
    };
    match pt {
        PtFp::Inf => 1,
        PtFp::Aff(x, _) => {
            if x == x_k {
                let l = legendre(t_k, p);
                assert_ne!(l, 0, "separable 2-torsion point must have 3 x_k^2 + a != 0");
                l
            } else {
                let dx = if x >= x_k { x - x_k } else { p - (x_k - x) };
                legendre(dx, p)
            }
        }
    }
}

/// Full Velu denominator CHM character vector `((D_0(Q_0)/p), (D_1(Q_1)/p), (D_2(Q_2)/p)) in {+-1}^3`,
/// encoded as an integer in `0..8`.
pub fn chm_full_denom_state(cell: &VolcanoCell, q0: PtFp) -> (usize, [i64; 3]) {
    let p = cell.p;
    let mut signs = [1i64; 3];
    let mut cur = q0;
    for (i, sign_slot) in signs.iter_mut().enumerate() {
        let iso = &cell.primary_crater.steps[i];
        let s = if iso.degree == 2 {
            eval_deg2_chm_char(iso, cur)
        } else {
            let d_full = iso
                .full_denom(cur)
                .expect("prime-order point coprime to ell cannot lie in ker(phi_i)");
            legendre(d_full, p)
        };
        *sign_slot = s;
        cur = iso.eval(cur);
    }
    let mask = usize::from(signs[0] < 0)
        | (usize::from(signs[1] < 0) << 1)
        | (usize::from(signs[2] < 0) << 2);
    (mask, signs)
}

/// Odd-`ell` Velu half-denominator (kernel-root) sign vector `((d_0(Q_0)/p), (d_1(Q_1)/p), (d_2(Q_2)/p))`
/// along `cell.odd_crater`, encoded in `0..8`.
pub fn odd_half_denom_state(cell: &VolcanoCell, q0: PtFp) -> (usize, [i64; 3]) {
    let p = cell.p;
    let mut signs = [1i64; 3];
    let mut cur = q0;
    for (i, sign_slot) in signs.iter_mut().enumerate() {
        let iso = &cell.odd_crater.steps[i];
        let hd = iso
            .half_denom(cur)
            .expect("prime-order point coprime to odd ell cannot lie in ker(phi_i)");
        *sign_slot = legendre(hd, p);
        assert_ne!(*sign_slot, 0);
        cur = iso.eval(cur);
    }
    let mask = usize::from(signs[0] < 0)
        | (usize::from(signs[1] < 0) << 1)
        | (usize::from(signs[2] < 0) << 2);
    (mask, signs)
}

fn fit_ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    num / den
}

pub fn run_full_experiment() -> ExperimentResults {
    let t_start = Instant::now();

    // 1. Build the 15 primary (disc, bits) volcano cells + 3 secondary 12-bit cells for Arm A1
    let mut grid_cells: Vec<VolcanoCell> = Vec::with_capacity(15);
    for &disc in &DISCS {
        for &bits in &BITS_CENSUS {
            grid_cells.push(build_volcano_cell(disc, bits, 0, SEED_CURVE_GEN));
        }
    }
    let mut arm_a1_cells: Vec<VolcanoCell> = Vec::with_capacity(6);
    for &disc in &DISCS {
        arm_a1_cells.push(
            grid_cells
                .iter()
                .find(|c| c.disc_abs == disc && c.bits == 12)
                .unwrap()
                .clone(),
        );
        arm_a1_cells.push(build_volcano_cell(disc, 12, 1, SEED_CURVE_GEN));
    }

    // 2. Structural Control 2: Z / p^2 Z E_1 subgroup collapse & Greenberg 1-jet shift invariance
    let mut padic_e1_collapsed = 0usize;
    let mut padic_e1_total = 0usize;
    let mut jet1_inv_passed = 0usize;
    let mut jet1_inv_total = 0usize;
    let mut rng_padic_ctrl = SplitMix64::new(SEED_PADIC_COLLAPSE);

    for cell in &arm_a1_cells {
        let lift_curve = CanonicalLiftZp2::from_crater_curve(cell.disc_abs, cell.e0);
        let t_gen = lift_curve.torsion_t();
        // Exhaustively sweep all p torsor shifts k = 0..p-1 across 4 random points P in <G> \ {O}
        for _ in 0..4 {
            let d = rng_padic_ctrl.range_inclusive(2, cell.r - 2);
            let p_fp = cell.e0.mul(cell.g_r, d);
            let p_lift0 = lift_curve.hensel_y_lift(p_fp);
            let base_xi = lift_curve.greenberg_jet1_from_lift(p_fp, p_lift0, cell.r);
            let mut cur_lift = p_lift0;
            for _k in 0..cell.p {
                let xi_k = lift_curve.greenberg_jet1_from_lift(p_fp, cur_lift, cell.r);
                jet1_inv_total += 1;
                if xi_k == base_xi {
                    jet1_inv_passed += 1;
                }
                let psi = lift_curve.psi_mod_p(cur_lift, cell.r);
                if psi != 0 {
                    padic_e1_total += 1;
                    if lift_curve.verify_e1_subgroup_collapse(cur_lift, cell.r)
                        == Some(lift_curve.j_can)
                    {
                        padic_e1_collapsed += 1;
                    }
                }
                cur_lift = lift_curve.add(cur_lift, t_gen);
            }
        }
    }

    // 3. Arm A1 Blind Census (12 bits, 6 curves, 256 trials/curve/stream => 1,536/stream, 3,072 pooled)
    let mut feature_cells: Vec<FeatureCellRecord> = Vec::new();
    let mut rng_perm = SplitMix64::new(SEED_PERM_NULL);
    let mut rng_stream_a = SplitMix64::new(SEED_STREAM_A);
    let mut rng_stream_a_prime = SplitMix64::new(SEED_STREAM_A_PRIME);
    let mut rng_cof2_ctrl = SplitMix64::new(SEED_PLANTED_COF2);

    for &disc in &DISCS {
        let disc_curves: Vec<&VolcanoCell> = arm_a1_cells
            .iter()
            .filter(|c| c.disc_abs == disc)
            .collect();
        assert_eq!(disc_curves.len(), 2);

        let mut w1_a = Vec::with_capacity(512);
        let mut w1_b = Vec::with_capacity(512);
        let mut jet_a = Vec::with_capacity(512);
        let mut jet_b = Vec::with_capacity(512);
        let mut tag_a = Vec::with_capacity(512);
        let mut tag_b = Vec::with_capacity(512);
        let mut rs_a = Vec::with_capacity(512);
        let mut rs_b = Vec::with_capacity(512);
        let mut sec_a = Vec::with_capacity(512);
        let mut sec_b = Vec::with_capacity(512);

        for (c_pos, cell) in disc_curves.iter().enumerate() {
            let lift_curve = CanonicalLiftZp2::from_crater_curve(cell.disc_abs, cell.e0);
            let p = cell.p;

            for _ in 0..ARM_A1_TRIALS_PER_CURVE_PER_STREAM {
                let da = rng_stream_a.range_inclusive(2, cell.r - 2);
                let qa = cell.e0.mul(cell.g_r, da);
                let qa_lift = lift_curve.hensel_y_lift(qa);
                let (_, w1_dig_a) = lift_curve.partial_velu_w1_p1_digit(qa_lift, cell.r);
                let xi_a = lift_curve.greenberg_jet1_from_lift(qa, qa_lift, cell.r);
                w1_a.push((((w1_dig_a as u128) * (MI_BUCKETS as u128)) / (p as u128)) as usize);
                jet_a.push((((xi_a as u128) * (MI_BUCKETS as u128)) / (p as u128)) as usize);
                tag_a.push(c_pos as u64);
                rs_a.push(cell.r);
                sec_a.push(da);

                let db = rng_stream_a_prime.range_inclusive(2, cell.r - 2);
                let qb = cell.e0.mul(cell.g_r, db);
                let qb_lift = lift_curve.hensel_y_lift(qb);
                let (_, w1_dig_b) = lift_curve.partial_velu_w1_p1_digit(qb_lift, cell.r);
                let xi_b = lift_curve.greenberg_jet1_from_lift(qb, qb_lift, cell.r);
                w1_b.push((((w1_dig_b as u128) * (MI_BUCKETS as u128)) / (p as u128)) as usize);
                jet_b.push((((xi_b as u128) * (MI_BUCKETS as u128)) / (p as u128)) as usize);
                tag_b.push(c_pos as u64);
                rs_b.push(cell.r);
                sec_b.push(db);
            }
        }
        let mut tag_pool = tag_a.clone();
        tag_pool.extend_from_slice(&tag_b);
        let mut rs_pool = rs_a.clone();
        rs_pool.extend_from_slice(&rs_b);
        for (fname, fa, fb) in [
            ("velu_w1_hensel", &w1_a, &w1_b),
            ("greenberg_can_jet1", &jet_a, &jet_b),
        ] {
            let mut f_pool = fa.clone();
            f_pool.extend_from_slice(fb);
            let mut s_pool = sec_a.clone();
            s_pool.extend_from_slice(&sec_b);

            let stat_a = permutation_mi_test_dual(
                fa,
                MI_BUCKETS,
                &tag_a,
                &sec_a,
                &rs_a,
                MI_BUCKETS,
                MI_BUCKETS,
                true,
                PERM_RESAMPLES,
                &mut rng_perm,
            );
            let stat_b = permutation_mi_test_dual(
                fb,
                MI_BUCKETS,
                &tag_b,
                &sec_b,
                &rs_b,
                MI_BUCKETS,
                MI_BUCKETS,
                true,
                PERM_RESAMPLES,
                &mut rng_perm,
            );
            let stat_p = permutation_mi_test_dual(
                &f_pool,
                MI_BUCKETS,
                &tag_pool,
                &s_pool,
                &rs_pool,
                MI_BUCKETS,
                MI_BUCKETS,
                true,
                PERM_RESAMPLES,
                &mut rng_perm,
            );
            let f1 = (stat_p.mod_stat.z_score > F1_SIGMA_THRESHOLD
                && stat_a.mod_stat.z_score > F1_REPL_SIGMA_THRESHOLD
                && stat_b.mod_stat.z_score > F1_REPL_SIGMA_THRESHOLD)
                || (stat_p.msb_stat.z_score > F1_SIGMA_THRESHOLD
                    && stat_a.msb_stat.z_score > F1_REPL_SIGMA_THRESHOLD
                    && stat_b.msb_stat.z_score > F1_REPL_SIGMA_THRESHOLD);
            let (za, zb, best_p) = if stat_p.mod_stat.z_score >= stat_p.msb_stat.z_score {
                (stat_a.mod_stat.z_score, stat_b.mod_stat.z_score, stat_p.mod_stat)
            } else {
                (stat_a.msb_stat.z_score, stat_b.msb_stat.z_score, stat_p.msb_stat)
            };
            let max_delta = stat_p
                .mod_stat
                .delta_mi_bits
                .max(stat_p.msb_stat.delta_mi_bits);
            feature_cells.push(FeatureCellRecord {
                arm: "ArmA1_Zp2",
                feature: fname,
                disc_abs: disc,
                bits: 12,
                p: disc_curves[0].p,
                r: disc_curves[0].r,
                n_pooled: f_pool.len(),
                z_stream_a: za,
                z_stream_a_prime: zb,
                z_pooled: best_p.z_score,
                mi_pooled_bits: best_p.mi_obs_bits,
                delta_mi_pooled_bits: max_delta,
                f1_triggered: f1,
            });
        }
    }

    // 4. Arm A2 (Volcano-floor selectors) + Arm B(i) (CHM & odd-ell half-denominator vectors) + Controls 1 & 3
    let mut planted_cof2_passed = 0usize;
    let mut planted_cof2_total = 0usize;
    let mut prime_chm_plus1 = 0usize;
    let mut prime_chm_total = 0usize;
    let mut loop_lin_passed = 0usize;
    let mut loop_lin_total = 0usize;
    let mut odd_half_pos_signs = 0usize;
    let mut odd_half_total_signs = 0usize;

    for cell in &grid_cells {
        // Control 3: Verify loop endomorphism norm congruence & blind linearity on 32 points per cell
        let ell = cell.primary_crater.ell;
        let lam = cell.primary_crater.lambda_a;
        let ta = cell.primary_crater.trace_a;
        let norm_lhs = ((lam as i128) * (lam as i128)
            - (ta as i128) * (lam as i128)
            + (ell as i128).pow(3))
        .rem_euclid(cell.r as i128);
        assert_eq!(norm_lhs, 0, "loop endomorphism eigenvalue must satisfy quadratic norm equation");

        let n_floor = cell.volcano.floor_j_catalog.len();
        let mut f_twist_a = Vec::with_capacity(CENSUS_TRIALS_PER_CELL_PER_STREAM);
        let mut f_twist_b = Vec::with_capacity(CENSUS_TRIALS_PER_CELL_PER_STREAM);
        let mut f_velu_a = Vec::with_capacity(CENSUS_TRIALS_PER_CELL_PER_STREAM);
        let mut f_velu_b = Vec::with_capacity(CENSUS_TRIALS_PER_CELL_PER_STREAM);
        let mut f_chm_a = Vec::with_capacity(CENSUS_TRIALS_PER_CELL_PER_STREAM);
        let mut f_chm_b = Vec::with_capacity(CENSUS_TRIALS_PER_CELL_PER_STREAM);
        let mut f_half_a = Vec::with_capacity(CENSUS_TRIALS_PER_CELL_PER_STREAM);
        let mut f_half_b = Vec::with_capacity(CENSUS_TRIALS_PER_CELL_PER_STREAM);
        let mut sec_a = Vec::with_capacity(CENSUS_TRIALS_PER_CELL_PER_STREAM);
        let mut sec_b = Vec::with_capacity(CENSUS_TRIALS_PER_CELL_PER_STREAM);

        for t_idx in 0..CENSUS_TRIALS_PER_CELL_PER_STREAM {
            let da = rng_stream_a.range_inclusive(2, cell.r - 2);
            let qa = cell.e0.mul(cell.g_r, da);
            if t_idx < 32 {
                loop_lin_total += 1;
                let phi_qa = cell.primary_crater.eval_loop(qa);
                let exp_qa = cell.e0.mul(cell.g_r, fp_mul(lam, da, cell.r));
                if phi_qa == exp_qa {
                    loop_lin_passed += 1;
                }
            }
            f_twist_a.push(select_floor_twist_torsion_ray(cell, qa));
            f_velu_a.push(select_floor_velu_branch(cell, qa));
            let (chm_mask_a, chm_signs_a) = chm_full_denom_state(cell, qa);
            prime_chm_total += 1;
            if chm_signs_a == [1, 1, 1] {
                prime_chm_plus1 += 1;
            }
            f_chm_a.push(chm_mask_a);
            let (half_mask_a, half_signs_a) = odd_half_denom_state(cell, qa);
            for s in half_signs_a {
                odd_half_total_signs += 1;
                if s > 0 {
                    odd_half_pos_signs += 1;
                }
            }
            f_half_a.push(half_mask_a);
            sec_a.push(da);

            let db = rng_stream_a_prime.range_inclusive(2, cell.r - 2);
            let qb = cell.e0.mul(cell.g_r, db);
            f_twist_b.push(select_floor_twist_torsion_ray(cell, qb));
            f_velu_b.push(select_floor_velu_branch(cell, qb));
            let (chm_mask_b, chm_signs_b) = chm_full_denom_state(cell, qb);
            prime_chm_total += 1;
            if chm_signs_b == [1, 1, 1] {
                prime_chm_plus1 += 1;
            }
            f_chm_b.push(chm_mask_b);
            let (half_mask_b, half_signs_b) = odd_half_denom_state(cell, qb);
            for s in half_signs_b {
                odd_half_total_signs += 1;
                if s > 0 {
                    odd_half_pos_signs += 1;
                }
            }
            f_half_b.push(half_mask_b);
            sec_b.push(db);
        }

        let mut sec_pool = sec_a.clone();
        sec_pool.extend_from_slice(&sec_b);

        let tags_single = vec![0u64; CENSUS_TRIALS_PER_CELL_PER_STREAM];
        let tags_pool = vec![0u64; 2 * CENSUS_TRIALS_PER_CELL_PER_STREAM];
        let rs_single = vec![cell.r; CENSUS_TRIALS_PER_CELL_PER_STREAM];
        let rs_pool = vec![cell.r; 2 * CENSUS_TRIALS_PER_CELL_PER_STREAM];

        for (arm_tag, fname, nx, ny_mod, fa, fb) in [
            (
                "ArmA2_VolcanoFloor",
                "twist_torsion_ray_fiber",
                n_floor,
                6,
                &f_twist_a,
                &f_twist_b,
            ),
            (
                "ArmA2_VolcanoFloor",
                "velu_branch_selector",
                n_floor,
                6,
                &f_velu_a,
                &f_velu_b,
            ),
            (
                "ArmB1_CraterEdge",
                "chm_full_denom_vec",
                8,
                MI_BUCKETS,
                &f_chm_a,
                &f_chm_b,
            ),
            (
                "ArmB1_CraterEdge",
                "velu_half_denom_vec",
                8,
                MI_BUCKETS,
                &f_half_a,
                &f_half_b,
            ),
        ] {
            let mut f_pool = fa.clone();
            f_pool.extend_from_slice(fb);
            let sa = permutation_mi_test_dual(
                fa,
                nx,
                &tags_single,
                &sec_a,
                &rs_single,
                ny_mod,
                MI_BUCKETS,
                true,
                PERM_RESAMPLES,
                &mut rng_perm,
            );
            let sb = permutation_mi_test_dual(
                fb,
                nx,
                &tags_single,
                &sec_b,
                &rs_single,
                ny_mod,
                MI_BUCKETS,
                true,
                PERM_RESAMPLES,
                &mut rng_perm,
            );
            let sp = permutation_mi_test_dual(
                &f_pool,
                nx,
                &tags_pool,
                &sec_pool,
                &rs_pool,
                ny_mod,
                MI_BUCKETS,
                true,
                PERM_RESAMPLES,
                &mut rng_perm,
            );
            let f1 = (sp.mod_stat.z_score > F1_SIGMA_THRESHOLD
                && sa.mod_stat.z_score > F1_REPL_SIGMA_THRESHOLD
                && sb.mod_stat.z_score > F1_REPL_SIGMA_THRESHOLD)
                || (sp.msb_stat.z_score > F1_SIGMA_THRESHOLD
                    && sa.msb_stat.z_score > F1_REPL_SIGMA_THRESHOLD
                    && sb.msb_stat.z_score > F1_REPL_SIGMA_THRESHOLD);
            let (za, zb, best_p) = if sp.mod_stat.z_score >= sp.msb_stat.z_score {
                (sa.mod_stat.z_score, sb.mod_stat.z_score, sp.mod_stat)
            } else {
                (sa.msb_stat.z_score, sb.msb_stat.z_score, sp.msb_stat)
            };
            let max_delta = sp.mod_stat.delta_mi_bits.max(sp.msb_stat.delta_mi_bits);
            feature_cells.push(FeatureCellRecord {
                arm: arm_tag,
                feature: fname,
                disc_abs: cell.disc_abs,
                bits: cell.bits,
                p: cell.p,
                r: cell.r,
                n_pooled: f_pool.len(),
                z_stream_a: za,
                z_stream_a_prime: zb,
                z_pooled: best_p.z_score,
                mi_pooled_bits: best_p.mi_obs_bits,
                delta_mi_pooled_bits: max_delta,
                f1_triggered: f1,
            });
        }

        // Control 1: Planted cofactor-2 horizontal 2-isogeny CHM character control on |D_0| in {23, 31}
        if let Some(g_2r) = cell.g_2r {
            let horiz_isos: Vec<VeluIsogeny> = all_rational_isogenies(&cell.e0, 2)
                .into_iter()
                .filter(|iso| cell.volcano.crater_j.contains(&iso.codomain.j_invariant()))
                .collect();
            assert_eq!(horiz_isos.len(), 2);
            let active_iso = horiz_isos
                .iter()
                .find(|iso| eval_deg2_chm_char(iso, g_2r) == -1)
                .expect("non-degenerate 2-Tate pairing must yield -1 on at least one horizontal crater edge");

            for _ in 0..(2 * CENSUS_TRIALS_PER_CELL_PER_STREAM) {
                let d = rng_cof2_ctrl.range_inclusive(1, 2 * cell.r - 1);
                let q_ctrl = cell.e0.mul(g_2r, d);
                let ch = eval_deg2_chm_char(active_iso, q_ctrl);
                let pred_mod2 = u64::from(ch == -1);
                planted_cof2_total += 1;
                if pred_mod2 == (d & 1) {
                    planted_cof2_passed += 1;
                }
            }
        }
    }

    // Auxiliary k=1 reduced Tate self-pairing control (64 blind trials)
    let (k1_p, k1_r, k1_passed, k1_total) =
        verify_k1_tate_self_pairing_control(64, SEED_CURVE_GEN ^ 0x7461_7465);

    // 5. Arm B(ii): Cold Blind ECDLP Scaling (14, 16, 18, 20 bits x |D_0| in {23, 31, 59})
    let mut dlp_cells: Vec<DlpCellRecord> = Vec::with_capacity(12);
    for &disc in &DISCS {
        for &bits in &BITS_DLP {
            let cell = grid_cells
                .iter()
                .find(|c| c.disc_abs == disc && c.bits == bits)
                .unwrap();
            let emb_k = embedding_degree(cell.p, cell.r);

            let mut crater_verified = 0usize;
            let mut rho_verified = 0usize;
            let mut crater_ops_sum = 0u64;
            let mut rho_ops_sum = 0u64;
            let mut crater_ns_sum = 0u128;
            let mut rho_ns_sum = 0u128;

            for (s_idx, &base_seed) in [SEED_STREAM_A, SEED_STREAM_A_PRIME].iter().enumerate() {
                let mut rt = SplitMix64::new(
                    base_seed ^ 0x444C_505F ^ (disc << 24) ^ ((bits as u64) << 8),
                );
                for solve_i in 0..DLP_SOLVES_PER_CELL_PER_STREAM {
                    let secret_d = rt.range_inclusive(2, cell.r - 2);
                    let q0 = cell.e0.mul(cell.g_r, secret_d);
                    let trial_tag =
                        (disc << 40) ^ ((bits as u64) << 24) ^ ((s_idx as u64) << 12) ^ (solve_i as u64);

                    // Interleave execution order across even/odd trials to eliminate cache bias
                    if solve_i % 2 == 0 {
                        let t0 = Instant::now();
                        let out_c = crater_bridged_rho(
                            cell,
                            q0,
                            CRATER_STEP_MASK,
                            SEED_CRATER_WALK ^ trial_tag,
                        );
                        crater_ns_sum += t0.elapsed().as_nanos();
                        crater_ops_sum += out_c.ops.ops30();
                        if out_c.verified && out_c.recovered_d == secret_d {
                            crater_verified += 1;
                        }

                        let t1 = Instant::now();
                        let out_r = cyclefree_pollard_rho(
                            &cell.e0,
                            cell.g_r,
                            cell.r,
                            q0,
                            SEED_RHO_BASE ^ trial_tag,
                        );
                        rho_ns_sum += t1.elapsed().as_nanos();
                        rho_ops_sum += out_r.ops.ops30();
                        if out_r.verified && out_r.recovered_d == secret_d {
                            rho_verified += 1;
                        }
                    } else {
                        let t1 = Instant::now();
                        let out_r = cyclefree_pollard_rho(
                            &cell.e0,
                            cell.g_r,
                            cell.r,
                            q0,
                            SEED_RHO_BASE ^ trial_tag,
                        );
                        rho_ns_sum += t1.elapsed().as_nanos();
                        rho_ops_sum += out_r.ops.ops30();
                        if out_r.verified && out_r.recovered_d == secret_d {
                            rho_verified += 1;
                        }

                        let t0 = Instant::now();
                        let out_c = crater_bridged_rho(
                            cell,
                            q0,
                            CRATER_STEP_MASK,
                            SEED_CRATER_WALK ^ trial_tag,
                        );
                        crater_ns_sum += t0.elapsed().as_nanos();
                        crater_ops_sum += out_c.ops.ops30();
                        if out_c.verified && out_c.recovered_d == secret_d {
                            crater_verified += 1;
                        }
                    }
                }
            }

            let solves_pooled = 2 * DLP_SOLVES_PER_CELL_PER_STREAM;
            let crater_mean_ops30 = (crater_ops_sum as f64) / (solves_pooled as f64);
            let rho_mean_ops30 = (rho_ops_sum as f64) / (solves_pooled as f64);
            let ops30_ratio = crater_mean_ops30 / rho_mean_ops30;
            let crater_mean_wall_ns = (crater_ns_sum as f64) / (solves_pooled as f64);
            let rho_mean_wall_ns = (rho_ns_sum as f64) / (solves_pooled as f64);
            let wall_ratio = crater_mean_wall_ns / rho_mean_wall_ns;
            let f2 = bits >= 18
                && crater_verified == solves_pooled
                && ops30_ratio < 1.0
                && wall_ratio < 1.0;

            dlp_cells.push(DlpCellRecord {
                disc_abs: disc,
                bits,
                p: cell.p,
                r: cell.r,
                crater_ell: cell.primary_crater.ell,
                lambda_a: cell.primary_crater.lambda_a,
                embedding_deg_k: emb_k,
                solves_pooled,
                crater_verified,
                rho_verified,
                crater_mean_ops30,
                rho_mean_ops30,
                ops30_ratio,
                crater_mean_wall_ns,
                rho_mean_wall_ns,
                wall_ratio,
                f2_triggered: f2,
            });
        }
    }

    let controls = ControlsRecord {
        planted_cofactor2_passed: planted_cof2_passed,
        planted_cofactor2_total: planted_cof2_total,
        planted_cofactor2_accuracy: (planted_cof2_passed as f64) / (planted_cof2_total as f64),
        prime_order_chm_all_plus1: prime_chm_plus1,
        prime_order_chm_total: prime_chm_total,
        padic_e1_nonzero_collapsed: padic_e1_collapsed,
        padic_e1_nonzero_total: padic_e1_total,
        padic_e1_collapse_rate: (padic_e1_collapsed as f64) / (padic_e1_total as f64),
        greenberg_jet1_shift_invariance_passed: jet1_inv_passed,
        greenberg_jet1_shift_invariance_total: jet1_inv_total,
        loop_endo_linearity_passed: loop_lin_passed,
        loop_endo_linearity_total: loop_lin_total,
        k1_tate_selfpair_p: k1_p,
        k1_tate_selfpair_r: k1_r,
        k1_tate_selfpair_passed: k1_passed,
        k1_tate_selfpair_total: k1_total,
    };

    let controls_all_passed = planted_cof2_passed == planted_cof2_total
        && prime_chm_plus1 == prime_chm_total
        && padic_e1_collapsed == padic_e1_total
        && jet1_inv_passed == jet1_inv_total
        && loop_lin_passed == loop_lin_total
        && k1_passed == k1_total;

    let max_pooled_sigma = feature_cells
        .iter()
        .map(|c| c.z_pooled)
        .fold(f64::NEG_INFINITY, f64::max);
    let min_pooled_sigma = feature_cells
        .iter()
        .map(|c| c.z_pooled)
        .fold(f64::INFINITY, f64::min);
    let max_abs_delta_mi_bits = feature_cells
        .iter()
        .map(|c| c.delta_mi_pooled_bits.abs())
        .fold(0.0f64, f64::max);

    let dlp_all_verified = dlp_cells
        .iter()
        .all(|c| c.crater_verified == c.solves_pooled && c.rho_verified == c.solves_pooled);

    let log_rs: Vec<f64> = dlp_cells.iter().map(|c| (c.r as f64).log2()).collect();
    let log_c_ops: Vec<f64> = dlp_cells
        .iter()
        .map(|c| c.crater_mean_ops30.log2())
        .collect();
    let log_r_ops: Vec<f64> = dlp_cells.iter().map(|c| c.rho_mean_ops30.log2()).collect();
    let crater_ops30_slope = fit_ols_slope(&log_rs, &log_c_ops);
    let rho_ops30_slope = fit_ols_slope(&log_rs, &log_r_ops);

    let cells_18_20: Vec<&DlpCellRecord> = dlp_cells.iter().filter(|c| c.bits >= 18).collect();
    let min_ops30_ratio_18_20 = cells_18_20
        .iter()
        .map(|c| c.ops30_ratio)
        .fold(f64::INFINITY, f64::min);
    let max_ops30_ratio_18_20 = cells_18_20
        .iter()
        .map(|c| c.ops30_ratio)
        .fold(f64::NEG_INFINITY, f64::max);
    let min_wall_ratio_18_20 = cells_18_20
        .iter()
        .map(|c| c.wall_ratio)
        .fold(f64::INFINITY, f64::min);
    let max_wall_ratio_18_20 = cells_18_20
        .iter()
        .map(|c| c.wall_ratio)
        .fold(f64::NEG_INFINITY, f64::max);

    let falsifier_f1_fired = feature_cells.iter().any(|c| c.f1_triggered);
    let falsifier_f2_fired = dlp_cells.iter().any(|c| c.f2_triggered);
    let falsifier_fired = falsifier_f1_fired || falsifier_f2_fired;
    let verdict = if !falsifier_fired {
        "OBSTRUCTION_CONFIRMED"
    } else {
        "FALSIFIER_FIRED_OPEN_LEAD"
    };

    ExperimentResults {
        verdict,
        falsifier_fired,
        falsifier_f1_fired,
        falsifier_f2_fired,
        controls_all_passed,
        controls,
        feature_cells,
        max_pooled_sigma,
        min_pooled_sigma,
        max_abs_delta_mi_bits,
        odd_half_denom_pos_rate: (odd_half_pos_signs as f64) / (odd_half_total_signs as f64),
        dlp_cells,
        dlp_all_verified,
        crater_ops30_slope,
        rho_ops30_slope,
        min_ops30_ratio_18_20,
        max_ops30_ratio_18_20,
        min_wall_ratio_18_20,
        max_wall_ratio_18_20,
        total_wall_s: t_start.elapsed().as_secs_f64(),
    }
}

/// Format `ExperimentResults` as pretty deterministic JSON without external dependencies.
pub fn format_results_json(res: &ExperimentResults) -> String {
    let mut s = String::with_capacity(32768);
    s.push_str("{\n");
    s.push_str("  \"experiment_id\": \"CLASS-GROUP-RAY-FIBER-BRIDGE-20261223\",\n");
    s.push_str(&format!("  \"verdict\": \"{}\",\n", res.verdict));
    s.push_str(&format!("  \"falsifier_fired\": {},\n", res.falsifier_fired));
    s.push_str(&format!("  \"falsifier_f1_fired\": {},\n", res.falsifier_f1_fired));
    s.push_str(&format!("  \"falsifier_f2_fired\": {},\n", res.falsifier_f2_fired));
    s.push_str(&format!("  \"controls_all_passed\": {},\n", res.controls_all_passed));

    s.push_str("  \"controls\": {\n");
    s.push_str(&format!(
        "    \"planted_cofactor2_passed\": {},\n",
        res.controls.planted_cofactor2_passed
    ));
    s.push_str(&format!(
        "    \"planted_cofactor2_total\": {},\n",
        res.controls.planted_cofactor2_total
    ));
    s.push_str(&format!(
        "    \"planted_cofactor2_accuracy\": {:.6},\n",
        res.controls.planted_cofactor2_accuracy
    ));
    s.push_str(&format!(
        "    \"prime_order_chm_all_plus1\": {},\n",
        res.controls.prime_order_chm_all_plus1
    ));
    s.push_str(&format!(
        "    \"prime_order_chm_total\": {},\n",
        res.controls.prime_order_chm_total
    ));
    s.push_str(&format!(
        "    \"padic_e1_nonzero_collapsed\": {},\n",
        res.controls.padic_e1_nonzero_collapsed
    ));
    s.push_str(&format!(
        "    \"padic_e1_nonzero_total\": {},\n",
        res.controls.padic_e1_nonzero_total
    ));
    s.push_str(&format!(
        "    \"padic_e1_collapse_rate\": {:.6},\n",
        res.controls.padic_e1_collapse_rate
    ));
    s.push_str(&format!(
        "    \"greenberg_jet1_shift_invariance_passed\": {},\n",
        res.controls.greenberg_jet1_shift_invariance_passed
    ));
    s.push_str(&format!(
        "    \"greenberg_jet1_shift_invariance_total\": {},\n",
        res.controls.greenberg_jet1_shift_invariance_total
    ));
    s.push_str(&format!(
        "    \"loop_endo_linearity_passed\": {},\n",
        res.controls.loop_endo_linearity_passed
    ));
    s.push_str(&format!(
        "    \"loop_endo_linearity_total\": {},\n",
        res.controls.loop_endo_linearity_total
    ));
    s.push_str(&format!(
        "    \"k1_tate_selfpair_p\": {},\n",
        res.controls.k1_tate_selfpair_p
    ));
    s.push_str(&format!(
        "    \"k1_tate_selfpair_r\": {},\n",
        res.controls.k1_tate_selfpair_r
    ));
    s.push_str(&format!(
        "    \"k1_tate_selfpair_passed\": {},\n",
        res.controls.k1_tate_selfpair_passed
    ));
    s.push_str(&format!(
        "    \"k1_tate_selfpair_total\": {}\n",
        res.controls.k1_tate_selfpair_total
    ));
    s.push_str("  },\n");

    s.push_str("  \"census_summary\": {\n");
    s.push_str(&format!("    \"feature_cell_count\": {},\n", res.feature_cells.len()));
    s.push_str(&format!("    \"max_pooled_sigma\": {:.6},\n", res.max_pooled_sigma));
    s.push_str(&format!("    \"min_pooled_sigma\": {:.6},\n", res.min_pooled_sigma));
    s.push_str(&format!(
        "    \"max_abs_delta_mi_bits\": {:.6},\n",
        res.max_abs_delta_mi_bits
    ));
    s.push_str(&format!(
        "    \"odd_half_denom_pos_rate\": {:.6}\n",
        res.odd_half_denom_pos_rate
    ));
    s.push_str("  },\n");

    s.push_str("  \"dlp_summary\": {\n");
    s.push_str(&format!("    \"all_verified\": {},\n", res.dlp_all_verified));
    s.push_str(&format!("    \"dlp_cell_count\": {},\n", res.dlp_cells.len()));
    s.push_str(&format!(
        "    \"crater_ops30_slope\": {:.6},\n",
        res.crater_ops30_slope
    ));
    s.push_str(&format!("    \"rho_ops30_slope\": {:.6},\n", res.rho_ops30_slope));
    s.push_str(&format!(
        "    \"min_ops30_ratio_18_20\": {:.6},\n",
        res.min_ops30_ratio_18_20
    ));
    s.push_str(&format!(
        "    \"max_ops30_ratio_18_20\": {:.6},\n",
        res.max_ops30_ratio_18_20
    ));
    s.push_str(&format!(
        "    \"min_wall_ratio_18_20\": {:.6},\n",
        res.min_wall_ratio_18_20
    ));
    s.push_str(&format!(
        "    \"max_wall_ratio_18_20\": {:.6}\n",
        res.max_wall_ratio_18_20
    ));
    s.push_str("  },\n");

    s.push_str("  \"feature_cells\": [\n");
    for (idx, c) in res.feature_cells.iter().enumerate() {
        s.push_str("    {\n");
        s.push_str(&format!("      \"arm\": \"{}\",\n", c.arm));
        s.push_str(&format!("      \"feature\": \"{}\",\n", c.feature));
        s.push_str(&format!("      \"disc_abs\": {},\n", c.disc_abs));
        s.push_str(&format!("      \"bits\": {},\n", c.bits));
        s.push_str(&format!("      \"p\": {},\n", c.p));
        s.push_str(&format!("      \"r\": {},\n", c.r));
        s.push_str(&format!("      \"n_pooled\": {},\n", c.n_pooled));
        s.push_str(&format!("      \"z_stream_a\": {:.6},\n", c.z_stream_a));
        s.push_str(&format!(
            "      \"z_stream_a_prime\": {:.6},\n",
            c.z_stream_a_prime
        ));
        s.push_str(&format!("      \"z_pooled\": {:.6},\n", c.z_pooled));
        s.push_str(&format!("      \"mi_pooled_bits\": {:.6},\n", c.mi_pooled_bits));
        s.push_str(&format!(
            "      \"delta_mi_pooled_bits\": {:.6},\n",
            c.delta_mi_pooled_bits
        ));
        s.push_str(&format!("      \"f1_triggered\": {}\n", c.f1_triggered));
        if idx + 1 < res.feature_cells.len() {
            s.push_str("    },\n");
        } else {
            s.push_str("    }\n");
        }
    }
    s.push_str("  ],\n");

    s.push_str("  \"dlp_cells\": [\n");
    for (idx, c) in res.dlp_cells.iter().enumerate() {
        s.push_str("    {\n");
        s.push_str(&format!("      \"disc_abs\": {},\n", c.disc_abs));
        s.push_str(&format!("      \"bits\": {},\n", c.bits));
        s.push_str(&format!("      \"p\": {},\n", c.p));
        s.push_str(&format!("      \"r\": {},\n", c.r));
        s.push_str(&format!("      \"crater_ell\": {},\n", c.crater_ell));
        s.push_str(&format!("      \"lambda_a\": {},\n", c.lambda_a));
        s.push_str(&format!("      \"embedding_deg_k\": {},\n", c.embedding_deg_k));
        s.push_str(&format!("      \"solves_pooled\": {},\n", c.solves_pooled));
        s.push_str(&format!("      \"crater_verified\": {},\n", c.crater_verified));
        s.push_str(&format!("      \"rho_verified\": {},\n", c.rho_verified));
        s.push_str(&format!(
            "      \"crater_mean_ops30\": {:.2},\n",
            c.crater_mean_ops30
        ));
        s.push_str(&format!("      \"rho_mean_ops30\": {:.2},\n", c.rho_mean_ops30));
        s.push_str(&format!("      \"ops30_ratio\": {:.6},\n", c.ops30_ratio));
        s.push_str(&format!(
            "      \"crater_mean_wall_ns\": {:.2},\n",
            c.crater_mean_wall_ns
        ));
        s.push_str(&format!(
            "      \"rho_mean_wall_ns\": {:.2},\n",
            c.rho_mean_wall_ns
        ));
        s.push_str(&format!("      \"wall_ratio\": {:.6},\n", c.wall_ratio));
        s.push_str(&format!("      \"f2_triggered\": {}\n", c.f2_triggered));
        if idx + 1 < res.dlp_cells.len() {
            s.push_str("    },\n");
        } else {
            s.push_str("    }\n");
        }
    }
    s.push_str("  ],\n");

    s.push_str(&format!("  \"total_wall_s\": {:.6}\n", res.total_wall_s));
    s.push_str("}\n");
    s
}

/// verify partial-Velu exact torsor derivative law:
/// `w_1(P_tilde_0 + k * T) == w_1(P_tilde_0) + k * p * sum_{1<=m<=(p-1)/2, r\nmid m} 12 * m * x([m]P) * y([m]P) (mod p^2)`!
pub fn verify_partial_velu_torsor_derivative(cell: &VolcanoCell, pt: PtFp) -> bool {
    let lift_curve = CanonicalLiftZp2::from_crater_curve(cell.disc_abs, cell.e0);
    let p = cell.p;
    let p2 = lift_curve.p2;
    let lift0 = lift_curve.hensel_y_lift(pt);
    let (w1_0, _) = lift_curve.partial_velu_w1_p1_digit(lift0, cell.r);

    // Compute exact F_p derivative C(P) = sum_{1 <= m <= (p-1)/2, r \nmid m} 12 * m * x([m]P) * y([m]P) mod p
    let half = (p - 1) / 2;
    let mut cur_fp = PtFp::Inf;
    let mut c_deriv = 0u64;
    for m in 1..=half {
        cur_fp = cell.e0.add(cur_fp, pt);
        if m.is_multiple_of(cell.r) {
            continue;
        }
        if let PtFp::Aff(xm, ym) = cur_fp {
            let term = fp_mul(fp_mul(12 % p, m % p, p), fp_mul(xm, ym, p), p);
            c_deriv = fp_add(c_deriv, term, p);
        }
    }

    let t_gen = lift_curve.torsion_t();
    let mut cur_lift = lift0;
    for k in 0..8u64 {
        let (w1_k, _) = lift_curve.partial_velu_w1_p1_digit(cur_lift, cell.r);
        let shift = ((k * c_deriv) % p) * p;
        let expected = (w1_0 + shift) % p2;
        if w1_k != expected {
            return false;
        }
        cur_lift = lift_curve.add(cur_lift, t_gen);
    }
    let _ = fp_sqr(c_deriv, p);
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_volcano_construction_and_velu_homomorphisms_all_discs() {
        for &disc in &DISCS {
            let cell = build_volcano_cell(disc, 12, 0, SEED_CURVE_GEN);
            assert!(cell.e0.on_curve(cell.g_r));
            assert_eq!(cell.e0.mul(cell.g_r, cell.r), PtFp::Inf);

            // Check both primary_crater (ell in {2,3}) and odd_crater (ell in {3,5}) are true homomorphisms
            for crater in [&cell.primary_crater, &cell.odd_crater] {
                let p1 = cell.e0.mul(cell.g_r, 7);
                let p2 = cell.e0.mul(cell.g_r, 19);
                let p12 = cell.e0.add(p1, p2);

                let q1 = crater.steps[0].eval(p1);
                let q2 = crater.steps[0].eval(p2);
                let q12 = crater.steps[0].eval(p12);
                assert!(crater.curves[1].on_curve(q1));
                assert_eq!(crater.curves[1].add(q1, q2), q12);

                // Closed loop endomorphism linearity
                let loop12 = crater.eval_loop(p12);
                assert_eq!(loop12, cell.e0.mul(p12, crater.lambda_a));
            }

            // Volcano floor catalog size: 6 for ell=2 (3 crater * 1 * 2), 18 for ell=3 (3 crater * 2 * 3)
            let expected_floors = if disc == 59 { 18 } else { 6 };
            assert_eq!(cell.volcano.floor_j_catalog.len(), expected_floors);
        }
    }

    #[test]
    fn test_padic_e1_collapse_greenberg_invariance_and_velu_derivative() {
        for &disc in &DISCS {
            let cell = build_volcano_cell(disc, 12, 0, SEED_CURVE_GEN);
            let q = cell.e0.mul(cell.g_r, 29);
            assert!(verify_partial_velu_torsor_derivative(&cell, q));

            let lift_curve = CanonicalLiftZp2::from_crater_curve(disc, cell.e0);
            let l0 = lift_curve.hensel_y_lift(q);
            let t = lift_curve.torsion_t();
            let xi0 = lift_curve.greenberg_jet1_from_lift(q, l0, cell.r);
            let mut cur = l0;
            let mut collapsed = 0usize;
            for _ in 0..cell.p {
                assert_eq!(lift_curve.greenberg_jet1_from_lift(q, cur, cell.r), xi0);
                if lift_curve.psi_mod_p(cur, cell.r) != 0 {
                    assert_eq!(
                        lift_curve.verify_e1_subgroup_collapse(cur, cell.r),
                        Some(lift_curve.j_can)
                    );
                    collapsed += 1;
                }
                cur = lift_curve.add(cur, t);
            }
            assert_eq!(collapsed as u64, cell.p - 1);
        }
    }

    #[test]
    fn test_planted_cofactor2_vs_prime_order_chm_and_k1_tate() {
        for &disc in &[23u64, 31u64] {
            let cell = build_volcano_cell(disc, 14, 0, SEED_CURVE_GEN);
            let g_2r = cell.g_2r.unwrap();
            let horiz_isos: Vec<VeluIsogeny> = all_rational_isogenies(&cell.e0, 2)
                .into_iter()
                .filter(|iso| cell.volcano.crater_j.contains(&iso.codomain.j_invariant()))
                .collect();
            let active_iso = horiz_isos
                .iter()
                .find(|iso| eval_deg2_chm_char(iso, g_2r) == -1)
                .unwrap();

            for d in [1u64, 2, 17, 18, cell.r, cell.r + 1, 2 * cell.r - 1] {
                let q_cof = cell.e0.mul(g_2r, d);
                let sign = eval_deg2_chm_char(active_iso, q_cof);
                assert_eq!(u64::from(sign == -1), d & 1);
            }
            for d in [2u64, 3, 19, 44] {
                let q_prime = cell.e0.mul(cell.g_r, d);
                let (_, signs) = chm_full_denom_state(&cell, q_prime);
                assert_eq!(signs, [1, 1, 1]);
            }
        }
        let (_, _, passed, total) = verify_k1_tate_self_pairing_control(16, SEED_CURVE_GEN);
        assert_eq!(passed, total);
    }

    #[test]
    fn test_crater_bridged_rho_and_cyclefree_pollard_rho_exact_recovery() {
        for &disc in &DISCS {
            let cell = build_volcano_cell(disc, 14, 0, SEED_CURVE_GEN);
            let secret_d = 123u64.min(cell.r - 2);
            let q = cell.e0.mul(cell.g_r, secret_d);
            let out_rho = cyclefree_pollard_rho(&cell.e0, cell.g_r, cell.r, q, SEED_RHO_BASE);
            assert!(out_rho.verified);
            assert_eq!(out_rho.recovered_d, secret_d);

            let out_crater = crater_bridged_rho(&cell, q, CRATER_STEP_MASK, SEED_CRATER_WALK);
            assert!(out_crater.verified);
            assert_eq!(out_crater.recovered_d, secret_d);
        }
    }

    #[test]
    fn test_permutation_mi_null_unbiased_on_repeated_draws_and_detects_planted_leak() {
        // When N=1024 > r=607, an independent point-level hash must remain calibrated (|z| < 3.5),
        // while a genuine parity leak f(d) = d mod 2 must exceed +20 sigma!
        let r = 607u64;
        let mut rng = SplitMix64::new(0x1234_5678_9ABC_DEF0);
        let mut point_hash = vec![0usize; r as usize];
        for slot in &mut point_hash {
            *slot = (rng.next_u64() as usize) & 7;
        }
        let mut secrets = Vec::with_capacity(1024);
        let mut null_feats = Vec::with_capacity(1024);
        let mut leak_feats = Vec::with_capacity(1024);
        for _ in 0..1024 {
            let d = rng.range_inclusive(2, r - 2);
            secrets.push(d);
            // Mixed Kummer + sign feature (like x(Q)%4 * 2 + sign(y(Q)))
            let krep = d.min(r - d) as usize;
            let sbit = usize::from(d > r - d);
            null_feats.push(((point_hash[krep] & 3) << 1) | sbit);
            leak_feats.push((d & 1) as usize);
        }
        let tags = vec![0u64; 1024];
        let rs = vec![r; 1024];
        let s_null = permutation_mi_test_dual(
            &null_feats,
            8,
            &tags,
            &secrets,
            &rs,
            8,
            8,
            true,
            200,
            &mut rng,
        )
        .best;
        assert!(
            s_null.z_score.abs() < 3.5,
            "unbiased Kummer-orbit null z={}",
            s_null.z_score
        );
        let s_leak = permutation_mi_test_dual(
            &leak_feats,
            2,
            &tags,
            &secrets,
            &rs,
            8,
            8,
            true,
            200,
            &mut rng,
        )
        .best;
        assert!(
            s_leak.z_score > 20.0,
            "planted leak must fire strongly, z={}",
            s_leak.z_score
        );
    }
}
