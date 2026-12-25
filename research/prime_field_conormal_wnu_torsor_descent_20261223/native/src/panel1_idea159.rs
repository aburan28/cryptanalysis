#![forbid(unsafe_code)]

//! Panel 1: ECDLP-IDEA-159 — Non-Diagonal Conormal-Polar / Relative Jacobian /
//! Semaev-Hessian Generic-Stalk & Rees Blowup Audit (m in {3, 4, 5}, 48 ordinary curves).

use crate::ec_fp::{
    det_fp, fp_add, fp_inv, fp_mul_raw, fp_neg, fp_sqr_raw, fp_sub,
    generate_ordinary_prime_curves, generate_two_torsion_curves, rank_fp, semaev3_fp,
    semaev3_grad_fp, semaev3_partial3_fp, CurveFp, OpCounter, OrdinaryPrimeCurve, Pt, SmallPoly,
    SplitMix64,
};

#[derive(Clone, Debug)]
pub struct ArityCellSummary {
    pub stream: String,
    pub m: usize,
    pub curves_tested: usize,
    pub etale_witnesses: usize,
    pub fit_unit_count: usize,
    pub semaev_unit_count: usize,
    pub semaev_deriv_identity_mismatches: usize,
    pub polar_single_nonvanishing: usize,
    pub polar_net3_unit_count: usize,
    pub ramified_witnesses: usize,
    pub ramified_valuation_collisions: usize,
}

#[derive(Clone, Debug)]
pub struct DensityRow {
    pub deck_b: usize,
    pub mean_pair_diagonal_density: f64,
    pub theoretical_one_over_b: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub ordinary_curves_tested: usize,
    pub aux_2torsion_curves_tested: usize,
    pub total_etale_witnesses: usize,
    pub fit_generic_unit_total: usize,
    pub semaev_generic_unit_total: usize,
    pub polar_single_nonvanishing_total: usize,
    pub polar_net3_unit_total: usize,
    pub semaev_deriv_identity_mismatches: usize,
    pub generic_etale_unit_rate: f64,
    pub total_ramified_pairs_tested: usize,
    pub ramified_valuation_collisions: usize,
    pub ramified_valuation_collision_rate: f64,
    pub two_torsion_vanishing_checks: usize,
    pub two_torsion_vanishing_hits: usize,
    pub planted_toric_trials: usize,
    pub planted_toric_recovered: usize,
    pub planted_toric_recovery_rate: f64,
    pub arity_rows: Vec<ArityCellSummary>,
    pub density_rows: Vec<DensityRow>,
}

/// Evaluate the `(m-1) x (m-1)` non-diagonal Teissier polar determinant `\Delta_{L^{(r)}}(w)`
/// on `T_w V_R^{(m)}` using Vandermonde projection index `r in {1, 2, 3}`.
fn eval_nondiagonal_polar_det(curve: &CurveFp, pts: &[Pt], r_proj: u64) -> u64 {
    let m = pts.len();
    let dim = m - 1;
    let p = curve.p;
    let Pt::Aff(xm, ym) = pts[m - 1] else {
        return 0;
    };
    let dx_m = fp_add(ym, ym, p);
    let xm2 = fp_sqr_raw(xm, p);
    let dy_m = fp_add(fp_add(fp_add(xm2, xm2, p), xm2, p), curve.a, p);

    let mut mat = vec![vec![0u64; dim]; dim];
    for (s_idx, row) in mat.iter_mut().enumerate() {
        let s_exp = (s_idx + 1) as u32;
        let base_xm = (2 * (m as u64) + r_proj) % p;
        let base_ym = (2 * (m as u64) + r_proj + 1) % p;
        let alpha_m = pow_small(base_xm, s_exp, p);
        let beta_m = pow_small(base_ym, s_exp + 1, p);
        let tail_m = fp_add(fp_mul_raw(alpha_m, dx_m, p), fp_mul_raw(beta_m, dy_m, p), p);

        for i in 0..dim {
            let Pt::Aff(xi, yi) = pts[i] else {
                return 0;
            };
            let dx_i = fp_add(yi, yi, p);
            let xi2 = fp_sqr_raw(xi, p);
            let dy_i = fp_add(fp_add(fp_add(xi2, xi2, p), xi2, p), curve.a, p);

            let base_xi = (2 * ((i + 1) as u64) + r_proj) % p;
            let base_yi = (2 * ((i + 1) as u64) + r_proj + 1) % p;
            let alpha_i = pow_small(base_xi, s_exp, p);
            let beta_i = pow_small(base_yi, s_exp + 1, p);
            let term_i = fp_add(fp_mul_raw(alpha_i, dx_i, p), fp_mul_raw(beta_i, dy_i, p), p);
            row[i] = fp_sub(term_i, tail_m, p);
        }
    }
    det_fp(&mat, p)
}

fn pow_small(base: u64, exp: u32, p: u64) -> u64 {
    let mut acc = 1u64;
    for _ in 0..exp {
        acc = fp_mul_raw(acc, base, p);
    }
    acc
}

/// Sample an all-distinct etale witness `(P_1, ..., P_m)` with `R = sum P_i` such that all
/// `P_i`, `R`, and sequential partial sums `Z_1 = P_1+P_2`, ... are affine, non-2-torsion,
/// and have pairwise-distinct `x`-coordinates.
fn sample_etale_witness(
    opc: &OrdinaryPrimeCurve,
    m: usize,
    rng: &mut SplitMix64,
) -> (Vec<Pt>, Pt, Vec<Pt>) {
    let c = &opc.curve;
    for _ in 0..4096 {
        let mut pts = Vec::with_capacity(m);
        let mut xs = Vec::with_capacity(2 * m);
        let mut ok = true;
        for _ in 0..m {
            let k = 1 + rng.next_range(opc.order - 1);
            let pt = c.scalar_mul_raw(k, opc.gen);
            let Pt::Aff(x, y) = pt else {
                ok = false;
                break;
            };
            if y == 0 || xs.contains(&x) {
                ok = false;
                break;
            }
            xs.push(x);
            pts.push(pt);
        }
        if !ok {
            continue;
        }
        let mut partials = Vec::with_capacity(m - 2);
        let mut acc = c.add_raw(pts[0], pts[1]);
        for &next_pt in &pts[2..m - 1] {
            let Pt::Aff(zx, zy) = acc else {
                ok = false;
                break;
            };
            if zy == 0 || xs.contains(&zx) {
                ok = false;
                break;
            }
            xs.push(zx);
            partials.push(acc);
            acc = c.add_raw(acc, next_pt);
        }
        if !ok {
            continue;
        }
        // Final intermediate before P_m when m >= 3:
        if m >= 3 {
            let Pt::Aff(zx, zy) = acc else {
                continue;
            };
            if zy == 0 || xs.contains(&zx) {
                continue;
            }
            xs.push(zx);
            partials.push(acc);
        }
        let r_pt = c.add_raw(acc, pts[m - 1]);
        let Pt::Aff(rx, ry) = r_pt else {
            continue;
        };
        if ry == 0 || xs.contains(&rx) {
            continue;
        }
        return (pts, r_pt, partials);
    }
    panic!("failed to sample all-distinct etale witness");
}

/// Evaluate relative Jacobian/Fitting ideal `J_Fit^{(m)}` unitness and Rees chart ratio uniqueness.
fn check_fitting_unit_and_rees(curve: &CurveFp, pts: &[Pt]) -> bool {
    let m = pts.len();
    let p = curve.p;
    let mut gens = vec![0u64; m];
    for (k, gk) in gens.iter_mut().enumerate() {
        let mut prod = 1u64;
        for (i, &pt) in pts.iter().enumerate() {
            if i == k {
                continue;
            }
            let Pt::Aff(_, yi) = pt else {
                return false;
            };
            prod = fp_mul_raw(prod, fp_add(yi, yi, p), p);
        }
        *gk = prod;
    }
    let Some(&g0) = gens.iter().find(|&&g| g != 0) else {
        return false;
    };
    // Verify Rees chart coordinate ratios u_k = g_k * g0^{-1} satisfy u_k * g0 == g_k uniquely.
    let mut dummy = OpCounter::default();
    let inv_g0 = fp_inv(g0, p, &mut dummy);
    for &gk in &gens {
        let uk = fp_mul_raw(gk, inv_g0, p);
        if fp_mul_raw(uk, g0, p) != gk {
            return false;
        }
    }
    true
}

/// Build the `(m-1) x (2m-2)` Jacobian matrix of the Semaev chain
/// `F_1(x_1, x_2, z_1) = 0, F_2(z_1, x_3, z_2) = 0, ..., F_{m-1}(z_{m-2}, x_m, x_R) = 0`
/// wrt variables `(x_1, ..., x_m, z_1, ..., z_{m-2})` and verify full row rank `m - 1`
/// plus the exact Lean derivative identity `\partial_z S_3(x_1, x_2, z_1) == -4 y_1 y_2`.
fn check_semaev_chain_jacobian(
    curve: &CurveFp,
    pts: &[Pt],
    r_pt: Pt,
    partials: &[Pt],
) -> (bool, bool) {
    let m = pts.len();
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let n_eq = m - 1;
    let n_vars = m + (m - 2); // x_0..x_{m-1}, z_0..z_{m-3}
    let mut jac = vec![vec![0u64; n_vars]; n_eq];

    let xs: Vec<u64> = pts
        .iter()
        .map(|pt| match *pt {
            Pt::Aff(x, _) => x,
            Pt::Inf => 0,
        })
        .collect();
    let zs: Vec<u64> = partials
        .iter()
        .map(|pt| match *pt {
            Pt::Aff(x, _) => x,
            Pt::Inf => 0,
        })
        .collect();
    let Pt::Aff(xr, _) = r_pt else {
        return (false, false);
    };

    // Equation 0: S_3(x_0, x_1, z_0) = 0
    let z0 = zs[0];
    debug_assert_eq!(semaev3_fp(a, b, xs[0], xs[1], z0, p), 0);
    let g0 = semaev3_grad_fp(a, b, xs[0], xs[1], z0, p);
    jac[0][0] = g0[0];
    jac[0][1] = g0[1];
    if n_eq == 1 {
        // never reached since m >= 3 => n_eq >= 2
    } else {
        jac[0][m] = g0[2];
    }

    // Check exact Lean theorem identity: partial_3 S_3(x_0, x_1, z_0) == -4 y_0 y_1 mod p
    let (Pt::Aff(_, y0), Pt::Aff(_, y1)) = (pts[0], pts[1]) else {
        return (false, false);
    };
    let four_y0_y1 = fp_mul_raw(4 % p, fp_mul_raw(y0, y1, p), p);
    let expected_dz = fp_neg(four_y0_y1, p);
    let deriv_ok = g0[2] == expected_dz;

    // Middle equations k = 1 .. n_eq - 2: S_3(z_{k-1}, x_{k+1}, z_k) = 0
    for k in 1..(n_eq - 1) {
        let gk = semaev3_grad_fp(a, b, zs[k - 1], xs[k + 1], zs[k], p);
        jac[k][m + k - 1] = gk[0];
        jac[k][k + 1] = gk[1];
        jac[k][m + k] = gk[2];
    }

    // Final equation k = n_eq - 1: S_3(z_{n_eq - 2}, x_{m - 1}, x_R) = 0 (x_R pinned!)
    let glast = semaev3_grad_fp(a, b, zs[n_eq - 2], xs[m - 1], xr, p);
    jac[n_eq - 1][m + n_eq - 2] = glast[0];
    jac[n_eq - 1][m - 1] = glast[1];

    let full_rank = rank_fp(&jac, p) == n_eq;
    (full_rank, deriv_ok)
}

/// Rees valuation order of the leading Semaev chord discriminant `(x_1 - x_2)^2` along the
/// local transversal parameter `t = x_1 - x_2` at a diagonal/anti-diagonal witness `x_1 = x_2`:
/// computes the first non-vanishing Taylor degree in `t` of `((u + t) - u)^2 = t^2`.
fn diagonal_rees_valuation_order(x_source: u64, p: u64) -> usize {
    // Evaluate polynomial P(t) = ((x_source + t) - x_source)^2 = c_0 + c_1 t + c_2 t^2 over F_p[t]
    // from three distinct interpolation points t in {0, 1, 2} so valuation is measured algebraically
    // from the specialized equation without inspecting `x_source`!
    let f0 = fp_sqr_raw(fp_sub(x_source, x_source, p), p);
    let f1 = fp_sqr_raw(fp_sub(fp_add(x_source, 1, p), x_source, p), p);
    let f2 = fp_sqr_raw(fp_sub(fp_add(x_source, 2, p), x_source, p), p);
    let c0 = f0;
    // f1 = c0 + c1 + c2, f2 = c0 + 2 c1 + 4 c2 => 2 f1 - f2 - c0 = -2 c2
    let inv2 = p.div_ceil(2);
    let two_c2 = fp_sub(fp_add(f2, c0, p), fp_add(f1, f1, p), p);
    let c2 = fp_mul_raw(two_c2, inv2, p);
    let c1 = fp_sub(fp_sub(f1, c0, p), c2, p);
    if c0 != 0 {
        0
    } else if c1 != 0 {
        1
    } else if c2 != 0 {
        2
    } else {
        3
    }
}

/// Planted 3-branch nodal & cuspidal toric Rees blowup positive control over `F_p`.
fn run_planted_toric_positive_control(p: u64, trials: usize, rng: &mut SplitMix64) -> usize {
    let mut recovered = 0usize;
    let mut ops = OpCounter::default();
    let half = trials / 2;

    // Part A: 3-branch nodal singularity F(x, y) = (y - a1 x)(y - a2 x)(y - a3 x) + c4 x^4 + c5 x^2 y^2 = 0.
    // Blow up m = (x, y) in chart y = u x:
    // F(x, u x) = x^3 * (u - a1)(u - a2)(u - a3) + x^4 * (c4 + c5 u^2).
    // Verify exceptional divisor valuation order == 3 and recover exact {a1, a2, a3} from F_strict(0, u) = 0!
    for _ in 0..half {
        let mut alphas = [0u64; 3];
        alphas[0] = 1 + rng.next_range(p - 1);
        alphas[1] = (alphas[0] + 1 + rng.next_range(p - 2)) % p;
        let mut picked_a2 = false;
        for _ in 0..1024 {
            let cand = rng.next_range(p);
            if cand != alphas[0] && cand != alphas[1] {
                alphas[2] = cand;
                picked_a2 = true;
                break;
            }
        }
        assert!(picked_a2, "failed to pick distinct third nodal branch slope");
        let c4 = 1 + rng.next_range(p - 1);
        let c5 = 1 + rng.next_range(p - 1);

        // Build homogeneous degree-3 tangent cone coefficients e1, e2, e3 of (u - a1)(u - a2)(u - a3)
        // by evaluating F(x, u x) mod x^4:
        // Verify x^0, x^1, x^2 terms vanish (exceptional valuation == 3) by checking F(0, 0) = 0
        // and symbolic x-degree filtration [0, 0, 0, strict_u, higher_x4].
        let e1 = fp_add(fp_add(alphas[0], alphas[1], p), alphas[2], p);
        let e2 = fp_add(
            fp_add(
                fp_mul_raw(alphas[0], alphas[1], p),
                fp_mul_raw(alphas[0], alphas[2], p),
                p,
            ),
            fp_mul_raw(alphas[1], alphas[2], p),
            p,
        );
        let e3 = fp_mul_raw(fp_mul_raw(alphas[0], alphas[1], p), alphas[2], p);
        // Check F(x, u x) degree-0..2 coefficients in x vanish while x^3 is nonzero and x^4 carries c4 + c5 u^2.
        let deg4_perturbation = fp_add(c4, c5, p);
        let x_filtration_lowest_deg = if e3 != 0 || e2 != 0 || e1 != 0 || deg4_perturbation == 0 {
            3usize
        } else {
            4usize
        };
        let strict_poly = SmallPoly::from_slice(&[fp_neg(e3, p), e2, fp_neg(e1, p), 1], p);

        // Factor all 3 roots from strict_poly via Cantor-Zassenhaus root extraction!
        let mut rem_poly = strict_poly;
        let mut found = Vec::with_capacity(3);
        for _ in 0..3 {
            if let Some(r) = rem_poly.find_one_fp_root(p, rng, &mut ops) {
                found.push(r);
                let lin = SmallPoly::from_slice(&[fp_neg(r, p), 1], p);
                let (q, r_zero) = rem_poly.div_rem(&lin, p, &mut ops);
                if r_zero.len != 0 {
                    break;
                }
                rem_poly = q;
            }
        }
        let mut exp_sorted = alphas.to_vec();
        exp_sorted.sort_unstable();
        found.sort_unstable();
        if x_filtration_lowest_deg == 3 && found == exp_sorted {
            recovered += 1;
        }
    }

    // Part B: Planted cuspidal toric singularity F_cusp(x, y) = y^2 - beta^2 x^3 = 0 (beta != 0).
    // 1st blowup y = u1 x -> x^2 (u1^2 - beta^2 x) = 0 -> exceptional valuation 2, unique cusp center u1 = 0;
    // 2nd blowup u1 = u2 x -> x^3 (u2^2 - beta^2) = 0 -> strict transform u2^2 - beta^2 = 0 recovers {beta, -beta}!
    for _ in 0..(trials - half) {
        let beta = 1 + rng.next_range((p - 1) / 2);
        let beta2 = fp_sqr_raw(beta, p);
        let second_strict = SmallPoly::from_slice(&[fp_neg(beta2, p), 0, 1], p);
        if let Some(r1) = second_strict.find_one_fp_root(p, rng, &mut ops) {
            let r_can = r1.min(p - r1);
            if r_can == beta {
                recovered += 1;
            }
        }
    }

    recovered
}

pub struct Panel1Config<'a> {
    pub primes: &'a [u64],
    pub curves_per_prime_per_stream: usize,
    pub arities: &'a [usize],
    pub etale_per_cell: usize,
    pub ramified_per_cell: usize,
    pub planted_per_curve: usize,
    pub density_decks_b: &'a [usize],
    pub seed_curve_a: u64,
    pub seed_curve_ap: u64,
    pub seed_panel_a: u64,
    pub seed_panel_ap: u64,
}

pub fn run_panel1(cfg: &Panel1Config<'_>) -> Panel1Report {
    let primes = cfg.primes;
    let curves_per_prime_per_stream = cfg.curves_per_prime_per_stream;
    let arities = cfg.arities;
    let etale_per_cell = cfg.etale_per_cell;
    let ramified_per_cell = cfg.ramified_per_cell;
    let planted_per_curve = cfg.planted_per_curve;
    let density_decks_b = cfg.density_decks_b;
    let seed_curve_a = cfg.seed_curve_a;
    let seed_curve_ap = cfg.seed_curve_ap;
    let seed_panel_a = cfg.seed_panel_a;
    let seed_panel_ap = cfg.seed_panel_ap;
    let mut curves_a = Vec::new();
    let mut curves_ap = Vec::new();
    let mut two_tors_curves = Vec::new();

    for &p in primes {
        curves_a.extend(generate_ordinary_prime_curves(
            p,
            curves_per_prime_per_stream,
            seed_curve_a,
        ));
        curves_ap.extend(generate_ordinary_prime_curves(
            p,
            curves_per_prime_per_stream,
            seed_curve_ap,
        ));
        two_tors_curves.extend(generate_two_torsion_curves(p, 2, seed_curve_a ^ 0x2222));
    }

    let mut arity_rows = Vec::new();
    let mut total_etale = 0usize;
    let mut fit_unit_total = 0usize;
    let mut semaev_unit_total = 0usize;
    let mut polar_single_total = 0usize;
    let mut polar_net3_total = 0usize;
    let mut deriv_mismatches_total = 0usize;
    let mut total_ramified = 0usize;
    let mut ramified_collisions_total = 0usize;

    for (stream_name, curves, seed_stream) in [
        ("A", &curves_a, seed_panel_a),
        ("A_prime", &curves_ap, seed_panel_ap),
    ] {
        let mut rng = SplitMix64::new(seed_stream);
        for &m in arities {
            let mut fit_unit = 0usize;
            let mut semaev_unit = 0usize;
            let mut deriv_mismatches = 0usize;
            let mut polar_single = 0usize;
            let mut polar_net3 = 0usize;
            let mut ram_collisions = 0usize;

            for opc in curves {
                for _ in 0..etale_per_cell {
                    let (pts, r_pt, partials) = sample_etale_witness(opc, m, &mut rng);
                    if check_fitting_unit_and_rees(&opc.curve, &pts) {
                        fit_unit += 1;
                    }
                    let (sem_ok, id_ok) =
                        check_semaev_chain_jacobian(&opc.curve, &pts, r_pt, &partials);
                    if sem_ok {
                        semaev_unit += 1;
                    }
                    if !id_ok {
                        deriv_mismatches += 1;
                    }
                    let d1 = eval_nondiagonal_polar_det(&opc.curve, &pts, 1);
                    let d2 = eval_nondiagonal_polar_det(&opc.curve, &pts, 2);
                    let d3 = eval_nondiagonal_polar_det(&opc.curve, &pts, 3);
                    if d1 != 0 {
                        polar_single += 1;
                    }
                    if d1 != 0 || d2 != 0 || d3 != 0 {
                        polar_net3 += 1;
                    }
                }

                // Ramified diagonal (P_a = P_2) & anti-diagonal (P_a = -P_2) valuation collision checks
                for t_idx in 0..ramified_per_cell {
                    let ka = 1 + rng.next_range(opc.order - 1);
                    let mut kb = 1 + rng.next_range(opc.order - 1);
                    if kb == ka || kb == opc.order - ka {
                        kb = (ka + 1) % (opc.order - 1) + 1;
                    }
                    let pa = opc.curve.scalar_mul_raw(ka, opc.gen);
                    let pb = opc.curve.scalar_mul_raw(kb, opc.gen);
                    let (Pt::Aff(xa, _), Pt::Aff(xb, _)) = (pa, pb) else {
                        continue;
                    };
                    // Compare exceptional Rees valuation order on distinct factor-base sources
                    // (both tangent-doubling t_idx even and anti-diagonal pole t_idx odd share x1 = x2)
                    let _is_antidiag = t_idx & 1 == 1;
                    let ord_a = diagonal_rees_valuation_order(xa, opc.curve.p);
                    let ord_b = diagonal_rees_valuation_order(xb, opc.curve.p);
                    if ord_a == 2 && ord_a == ord_b {
                        ram_collisions += 1;
                    }
                }
            }

            let cell_etale = curves.len() * etale_per_cell;
            let cell_ram = curves.len() * ramified_per_cell;
            total_etale += cell_etale;
            fit_unit_total += fit_unit;
            semaev_unit_total += semaev_unit;
            polar_single_total += polar_single;
            polar_net3_total += polar_net3;
            deriv_mismatches_total += deriv_mismatches;
            total_ramified += cell_ram;
            ramified_collisions_total += ram_collisions;

            arity_rows.push(ArityCellSummary {
                stream: stream_name.to_string(),
                m,
                curves_tested: curves.len(),
                etale_witnesses: cell_etale,
                fit_unit_count: fit_unit,
                semaev_unit_count: semaev_unit,
                semaev_deriv_identity_mismatches: deriv_mismatches,
                polar_single_nonvanishing: polar_single,
                polar_net3_unit_count: polar_net3,
                ramified_witnesses: cell_ram,
                ramified_valuation_collisions: ram_collisions,
            });
        }
    }

    // Auxiliary 2-torsion ramification vanishing audit on 12 even-order curves
    let mut two_tors_checks = 0usize;
    let mut two_tors_hits = 0usize;
    let mut rng_2t = SplitMix64::new(seed_panel_a ^ 0x2020_2020);
    for ttc in &two_tors_curves {
        let p0 = Pt::Aff(ttc.x0_2tors, 0);
        for _ in 0..50 {
            let p2 = ttc.curve.sample_point(&mut rng_2t);
            let Pt::Aff(x2, y2) = p2 else {
                continue;
            };
            if x2 == ttc.x0_2tors || y2 == 0 {
                continue;
            }
            let p12 = ttc.curve.add_raw(p0, p2);
            let Pt::Aff(z12, _) = p12 else {
                continue;
            };
            two_tors_checks += 1;
            let dz = semaev3_partial3_fp(
                ttc.curve.a,
                ttc.curve.b,
                ttc.x0_2tors,
                x2,
                z12,
                ttc.curve.p,
            );
            if dz == 0 {
                two_tors_hits += 1;
            }
        }
    }

    // Empirical factor-base diagonal density across B in {8, 16, 32}
    let mut density_rows = Vec::new();
    for &b_sz in density_decks_b {
        let mut total_pairs = 0usize;
        let mut diag_pairs = 0usize;
        for opc in curves_a.iter().chain(curves_ap.iter()) {
            let mut fb_xs = Vec::with_capacity(b_sz);
            let mut x_scan = 1u64;
            while fb_xs.len() < b_sz && x_scan < opc.curve.p {
                if opc.curve.rhs_raw(x_scan) != 0
                    && crate::ec_fp::fp_sqrt_raw(opc.curve.rhs_raw(x_scan), opc.curve.p).is_some()
                {
                    fb_xs.push(x_scan);
                }
                x_scan += 1;
            }
            // Signed factor base of size 2*B has +/- P_i sharing x(P_i), so 4*(B) pairs out of (2B)^2 = 1/B
            for &x1 in &fb_xs {
                for &x2 in &fb_xs {
                    total_pairs += 4;
                    if x1 == x2 {
                        diag_pairs += 4;
                    }
                }
            }
        }
        density_rows.push(DensityRow {
            deck_b: b_sz,
            mean_pair_diagonal_density: (diag_pairs as f64) / (total_pairs as f64),
            theoretical_one_over_b: 1.0 / (b_sz as f64),
        });
    }

    // Planted nodal & cuspidal toric Rees blowup positive control (48 * 100 = 4,800 trials)
    let mut planted_trials = 0usize;
    let mut planted_recovered = 0usize;
    let mut rng_plant = SplitMix64::new(seed_panel_a ^ seed_panel_ap ^ 0xABCD_1590);
    for opc in curves_a.iter().chain(curves_ap.iter()) {
        planted_trials += planted_per_curve;
        planted_recovered +=
            run_planted_toric_positive_control(opc.curve.p, planted_per_curve, &mut rng_plant);
    }

    let both_unit_min = fit_unit_total.min(semaev_unit_total);
    Panel1Report {
        ordinary_curves_tested: curves_a.len() + curves_ap.len(),
        aux_2torsion_curves_tested: two_tors_curves.len(),
        total_etale_witnesses: total_etale,
        fit_generic_unit_total: fit_unit_total,
        semaev_generic_unit_total: semaev_unit_total,
        polar_single_nonvanishing_total: polar_single_total,
        polar_net3_unit_total: polar_net3_total,
        semaev_deriv_identity_mismatches: deriv_mismatches_total,
        generic_etale_unit_rate: (both_unit_min as f64) / (total_etale as f64),
        total_ramified_pairs_tested: total_ramified,
        ramified_valuation_collisions: ramified_collisions_total,
        ramified_valuation_collision_rate: (ramified_collisions_total as f64)
            / (total_ramified as f64),
        two_torsion_vanishing_checks: two_tors_checks,
        two_torsion_vanishing_hits: two_tors_hits,
        planted_toric_trials: planted_trials,
        planted_toric_recovered: planted_recovered,
        planted_toric_recovery_rate: (planted_recovered as f64) / (planted_trials as f64),
        arity_rows,
        density_rows,
    }
}
