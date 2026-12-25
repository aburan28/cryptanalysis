#![forbid(unsafe_code)]

use crate::groebner_s6::K5Calibration;
use crate::oakley_field::OakleyAuditRow;
use crate::sat_arm::Panel3Report;

fn l2add(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        return b;
    }
    if b == f64::NEG_INFINITY {
        return a;
    }
    let m = a.max(b);
    m + (2.0f64.powf(a - m) + 2.0f64.powf(b - m)).log2()
}

fn golden_min<F: Fn(f64) -> f64>(f: F, mut a: f64, mut b: f64) -> (f64, f64) {
    let g = (5.0f64.sqrt() - 1.0) / 2.0;
    let mut c = b - g * (b - a);
    let mut d = a + g * (b - a);
    let mut fc = f(c);
    let mut fd = f(d);
    for _ in 0..90 {
        if fc <= fd {
            b = d;
            d = c;
            fd = fc;
            c = b - g * (b - a);
            fc = f(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + g * (b - a);
            fd = f(d);
        }
    }
    let x = 0.5 * (a + b);
    let mut best = (f(x), x);
    for cand in [a, b] {
        let v = f(cand);
        if v < best.0 {
            best = (v, cand);
        }
    }
    best
}

#[derive(Clone, Debug)]
pub struct RoutePricingRow {
    pub oakley_group: String,
    pub m: usize,
    pub p: usize,
    pub r_log2: f64,
    pub route: String,
    pub log2_ctrial: f64,
    pub worker_state_bits: f64,
    pub m0_time_bits: f64,
    pub m1_mesh_at_bits: f64,
    pub m2_txm_p0_bits: f64,
    pub m2_txm_best_bits: f64,
    pub margin_vs_rho_m0: f64,
    pub margin_vs_rho_m1: f64,
    pub margin_vs_rho_m2_p0: f64,
    pub margin_vs_ghs_m0: f64,
    pub margin_vs_ghs_m1: f64,
    pub margin_vs_ghs_m2_p0: f64,
}

#[derive(Clone, Debug)]
pub struct BreakEvenRow {
    pub oakley_group: String,
    pub p: usize,
    pub rho_m0_bits: f64,
    pub ghs_m0_bits: f64,
    pub min_trials_2lp_log2: f64,
    pub k5_breakeven_vs_rho_m0_log2: f64,
    pub k5_breakeven_vs_ghs_m0_log2: f64,
    pub measured_k5_frob_sparse_log2: f64,
    pub gap_frob_sparse_vs_ghs_m0_bits: f64,
}

#[derive(Clone, Debug)]
pub struct Panel4Report {
    pub rows: Vec<RoutePricingRow>,
    pub breakevens: Vec<BreakEvenRow>,
    pub best_direct_vs_ghs_m0_margin: f64,
    pub best_direct_vs_ghs_m1_margin: f64,
    pub best_direct_vs_ghs_m2_margin: f64,
    pub best_direct_vs_rho_m0_margin: f64,
    pub closure_verdict: String,
}

/// Three-metric cost evaluator for direct n=5 Gaudry-Diem (with optimal 2LP vs no-2LP).
struct DirectN5Model {
    p: f64,
    r_log2: f64,
    log_n: f64,
    la_c: f64,
    u_mul: f64,
    ws: f64,
    log_ctrial: f64,
    rho_area: f64,
    p_mesh_max: f64,
}

impl DirectN5Model {
    fn new(m: usize, p: usize, r_log2: f64, log_ctrial: f64, ws_bits: f64) -> Self {
        let mf = m as f64;
        let pf = p as f64;
        let log_n = pf - 1.0; // |FB| = 2^(p-1) liftable points up to negation
        let t_rho_bitops = 10.0 * mf * mf;
        let b_wied = 3.0;
        let w_row = 10.0; // 5-summand + 2LP merged row weight
        let per_s2 = b_wied * w_row * r_log2 * r_log2 + 7.0 * r_log2 * r_log2;
        let la_c = (per_s2 / t_rho_bitops).log2();
        let u_mul = (r_log2 * r_log2 / t_rho_bitops).log2();
        Self {
            p: pf,
            r_log2,
            log_n,
            la_c,
            u_mul,
            ws: ws_bits,
            log_ctrial,
            rho_area: 2.0f64.powi(16),
            p_mesh_max: 2.0f64.powi(40),
        }
    }

    /// Optimal trials at active FB size s = 2^x: takes min of (no-2LP full FB) and (2LP with 3 in S + 2 LP).
    fn log_trials_2lp(&self, x: f64) -> f64 {
        let lx = x - self.log_n;
        let frac = 2.0f64.powf(lx).min(1.0 - 1e-12);
        let l1mx = (1.0 - frac).max(1e-300).log2();
        let l_ns = self.log_n + l1mx;
        // C(5,2) = 10 ways to pick 2 large primes, p_dec = 1/120 => 10/120 = 1/12
        // Need (N - s)/2 edges => log2(N-s) - 1 - log2(1/12) - 3*lx - 2*l1mx
        let t_2lp = l_ns - 1.0 + (12.0f64).log2() - 3.0 * lx - 2.0 * l1mx;
        // Full-FB no-2LP: need N relations at prob 1/120 => N * 120
        let t_full = self.log_n + (120.0f64).log2();
        if x >= self.log_n - 0.05 {
            t_full.min(t_2lp)
        } else {
            t_2lp
        }
    }

    fn log_rc(&self, x: f64) -> f64 {
        self.log_trials_2lp(x) + self.log_ctrial
    }

    fn log_la(&self, x: f64) -> f64 {
        self.la_c + 2.0 * x
    }

    fn log_time(&self, x: f64) -> f64 {
        l2add(self.log_rc(x), self.log_la(x))
    }

    fn mem_a(&self, x: f64) -> f64 {
        x + (10.0 * self.p + 4.0 * self.r_log2).log2()
    }

    fn m0_time(&self) -> (f64, f64) {
        let (v_opt, x_opt) = golden_min(|x| self.log_time(x), 0.0, self.log_n - 1e-4);
        let v_full = l2add(
            self.log_n + (120.0f64).log2() + self.log_ctrial,
            self.log_la(self.log_n),
        );
        if v_full < v_opt {
            (v_full, self.log_n)
        } else {
            (v_opt, x_opt)
        }
    }

    fn m1_mesh_at(&self) -> f64 {
        let ra = self.rho_area.log2();
        let pw = self.p_mesh_max.log2();
        let eval = |x: f64| {
            let rc = self.log_rc(x);
            let at_rc = l2add(
                rc + l2add(0.0, self.ws - ra),
                self.mem_a(x) - ra + rc - pw.min(self.log_trials_2lp(x)),
            );
            let cells = l2add(x + (10.0f64).log2(), x + 2.0);
            let cell_bits = (self.p + self.r_log2).log2();
            let area = cells + cell_bits - ra;
            let tla = (3.0f64).log2() + x + 0.5 * cells + self.u_mul;
            l2add(at_rc, area + tla)
        };
        let (v_opt, _) = golden_min(eval, 0.0, self.log_n - 1e-4);
        let v_full = eval(self.log_n - 1e-4);
        v_opt.min(v_full)
    }

    fn m2_txm(&self, p_log2: f64) -> f64 {
        let eval = |x: f64| {
            (self.log_time(x) - p_log2) + l2add(self.mem_a(x), self.ws + p_log2)
        };
        let (v_opt, _) = golden_min(eval, 0.0, self.log_n - 1e-4);
        let v_full = eval(self.log_n - 1e-4);
        v_opt.min(v_full)
    }

    fn m2_txm_best(&self) -> f64 {
        let mut best = f64::INFINITY;
        for p in [0.0, 20.0, 40.0] {
            best = best.min(self.m2_txm(p));
        }
        best
    }
}

pub fn run_panel4(
    oakley_rows: &[OakleyAuditRow],
    k5: &K5Calibration,
    sat: &Panel3Report,
) -> Panel4Report {
    let ghs_m0_adv = [1.1f64, 10.9f64];
    let rho_area = 2.0f64.powi(16);

    let mut rows = Vec::new();
    let mut breakevens = Vec::new();
    let mut best_dir_ghs_m0 = f64::NEG_INFINITY;
    let mut best_dir_ghs_m1 = f64::NEG_INFINITY;
    let mut best_dir_ghs_m2 = f64::NEG_INFINITY;
    let mut best_dir_rho_m0 = f64::NEG_INFINITY;

    let sat_slope_fit = sat
        .cadical_n5_unsat_slope_k
        .max(sat.kissat_n5_unsat_slope_k)
        .max(4.0);

    for (idx, orow) in oakley_rows.iter().enumerate() {
        let m = orow.m;
        let p = orow.p;
        let r_log2 = orow.subgroup_log2;

        // 1. Matched Pollard rho / vOW baseline (negation orbit size 2, no Frobenius endomorphism)
        let rho_m0 = 0.5 * r_log2 + (std::f64::consts::PI / 4.0).sqrt().log2();
        let a_rho = 3.0 * r_log2 / rho_area;
        let rho_m1 = rho_m0 + (1.0 + a_rho + 2.0 * a_rho.sqrt()).log2();
        let rho_m2_vow = (6.0 * m as f64).log2() + rho_m0;

        // 2. GHS Genus-16 Transfer Comparator (LEAD-ICB-oakley-quintic-tower corrected B-4 pricing)
        // GTTD genus-16 over F_{2^p}: factor base size s_ghs ~ q^(1 - 1/16) = 2^(15*p/16),
        // tiny worker state ~ 64*p bits << rho_area, memory = s_ghs * (16*p + 4*r_log2).
        let ghs_m0 = rho_m0 - ghs_m0_adv[idx];
        let x_ghs = 15.0 * (p as f64) / 16.0;
        let ws_ghs = (64.0 * p as f64).log2();
        let mem_ghs = x_ghs + (16.0 * p as f64 + 4.0 * r_log2).log2();
        let ra = rho_area.log2();
        // M1 Mesh AT for GHS: RC AT (worker area 1x rho_area) + LA AT on s_ghs
        let t_rho_bitops = 10.0 * (m as f64) * (m as f64);
        let u_mul = (r_log2 * r_log2 / t_rho_bitops).log2();
        let ghs_at_rc = l2add(
            ghs_m0 + l2add(0.0, ws_ghs - ra),
            mem_ghs - ra + ghs_m0 - 40.0f64.min(ghs_m0),
        );
        let ghs_cells = l2add(x_ghs + (16.0f64).log2(), x_ghs + 2.0);
        let ghs_area = ghs_cells + (p as f64 + r_log2).log2() - ra;
        let ghs_tla = (3.0f64).log2() + x_ghs + 0.5 * ghs_cells + u_mul;
        let ghs_m1 = l2add(ghs_at_rc, ghs_area + ghs_tla);
        let ghs_m2_p0 = ghs_m0 + l2add(mem_ghs, ws_ghs);
        let mut ghs_m2_best = f64::INFINITY;
        for pp in [0.0, 20.0, 40.0] {
            ghs_m2_best = ghs_m2_best.min((ghs_m0 - pp) + l2add(mem_ghs, ws_ghs + pp));
        }

        // Push baseline rows
        rows.push(RoutePricingRow {
            oakley_group: orow.name.clone(),
            m,
            p,
            r_log2,
            route: "matched_rho_vow".to_string(),
            log2_ctrial: 0.0,
            worker_state_bits: (3.0 * r_log2).log2(),
            m0_time_bits: rho_m0,
            m1_mesh_at_bits: rho_m1,
            m2_txm_p0_bits: rho_m2_vow,
            m2_txm_best_bits: rho_m2_vow,
            margin_vs_rho_m0: 0.0,
            margin_vs_rho_m1: 0.0,
            margin_vs_rho_m2_p0: 0.0,
            margin_vs_ghs_m0: ghs_m0 - rho_m0,
            margin_vs_ghs_m1: ghs_m1 - rho_m1,
            margin_vs_ghs_m2_p0: ghs_m2_p0 - rho_m2_vow,
        });
        rows.push(RoutePricingRow {
            oakley_group: orow.name.clone(),
            m,
            p,
            r_log2,
            route: "ghs_genus16_transfer".to_string(),
            log2_ctrial: 0.0,
            worker_state_bits: ws_ghs,
            m0_time_bits: ghs_m0,
            m1_mesh_at_bits: ghs_m1,
            m2_txm_p0_bits: ghs_m2_p0,
            m2_txm_best_bits: ghs_m2_best,
            margin_vs_rho_m0: rho_m0 - ghs_m0,
            margin_vs_rho_m1: rho_m1 - ghs_m1,
            margin_vs_rho_m2_p0: rho_m2_vow - ghs_m2_p0,
            margin_vs_ghs_m0: 0.0,
            margin_vs_ghs_m1: 0.0,
            margin_vs_ghs_m2_p0: 0.0,
        });

        // Direct n=5 routes
        let ws_frob = if idx == 0 {
            k5.worker_state_frob_bits_g3
        } else {
            k5.worker_state_frob_bits_g4
        };
        let ws_unred = if idx == 0 {
            k5.worker_state_unred_bits_g3
        } else {
            k5.worker_state_unred_bits_g4
        };
        let ws_sat = (20.0 * p as f64 * 64.0).log2(); // compact CDCL clause database

        let direct_specs: [(&str, f64, f64); 6] = [
            ("direct_n5_frob_sparse_fglm", k5.k5_frob_sparse_rho_log2, ws_frob),
            ("direct_n5_frob_dense_fglm", k5.k5_frob_dense_rho_log2, ws_frob),
            ("direct_n5_unred_sparse_fglm", k5.k5_unred_sparse_rho_log2, ws_unred),
            ("direct_n5_unred_dense_fglm", k5.k5_unred_dense_rho_log2, ws_unred),
            ("direct_n5_sat_affine_4p_lb", 4.0 * p as f64, ws_sat),
            ("direct_n5_sat_cdcl_fitted", sat_slope_fit * p as f64, ws_sat),
        ];

        for &(rname, c_t, ws) in &direct_specs {
            let mdl = DirectN5Model::new(m, p, r_log2, c_t, ws);
            let (m0, _) = mdl.m0_time();
            let m1 = mdl.m1_mesh_at();
            let m2_p0 = mdl.m2_txm(0.0);
            let m2_best = mdl.m2_txm_best();

            let mg_ghs_m0 = ghs_m0 - m0;
            let mg_ghs_m1 = ghs_m1 - m1;
            let mg_ghs_m2 = ghs_m2_p0 - m2_p0;
            let mg_rho_m0 = rho_m0 - m0;
            if mg_ghs_m0 > best_dir_ghs_m0 {
                best_dir_ghs_m0 = mg_ghs_m0;
            }
            if mg_ghs_m1 > best_dir_ghs_m1 {
                best_dir_ghs_m1 = mg_ghs_m1;
            }
            if mg_ghs_m2 > best_dir_ghs_m2 {
                best_dir_ghs_m2 = mg_ghs_m2;
            }
            if mg_rho_m0 > best_dir_rho_m0 {
                best_dir_rho_m0 = mg_rho_m0;
            }

            rows.push(RoutePricingRow {
                oakley_group: orow.name.clone(),
                m,
                p,
                r_log2,
                route: rname.to_string(),
                log2_ctrial: c_t,
                worker_state_bits: ws,
                m0_time_bits: m0,
                m1_mesh_at_bits: m1,
                m2_txm_p0_bits: m2_p0,
                m2_txm_best_bits: m2_best,
                margin_vs_rho_m0: mg_rho_m0,
                margin_vs_rho_m1: rho_m1 - m1,
                margin_vs_rho_m2_p0: rho_m2_vow - m2_p0,
                margin_vs_ghs_m0: mg_ghs_m0,
                margin_vs_ghs_m1: mg_ghs_m1,
                margin_vs_ghs_m2_p0: mg_ghs_m2,
            });
        }

        // Exact break-even K_5* on M0 (minimum trials across optimal 2LP vs full FB)
        let mdl0 = DirectN5Model::new(m, p, r_log2, 0.0, ws_frob);
        let (min_tr, _) = golden_min(|x| mdl0.log_trials_2lp(x), 0.0, mdl0.log_n - 1e-4);
        let min_tr = min_tr.min(mdl0.log_n + (120.0f64).log2());
        let k5_be_rho = rho_m0 - min_tr;
        let k5_be_ghs = ghs_m0 - min_tr;
        breakevens.push(BreakEvenRow {
            oakley_group: orow.name.clone(),
            p,
            rho_m0_bits: rho_m0,
            ghs_m0_bits: ghs_m0,
            min_trials_2lp_log2: min_tr,
            k5_breakeven_vs_rho_m0_log2: k5_be_rho,
            k5_breakeven_vs_ghs_m0_log2: k5_be_ghs,
            measured_k5_frob_sparse_log2: k5.k5_frob_sparse_rho_log2,
            gap_frob_sparse_vs_ghs_m0_bits: k5_be_ghs - k5.k5_frob_sparse_rho_log2,
        });
    }

    let direct_n5_beats_ghs_anywhere =
        best_dir_ghs_m0 >= 0.0 || best_dir_ghs_m1 >= 0.0 || best_dir_ghs_m2 >= 0.0;
    let closure_verdict = if !direct_n5_beats_ghs_anywhere {
        "closed_dominated_by_ghs_genus16".to_string()
    } else {
        "direct_n5_beats_ghs_on_some_metric".to_string()
    };

    Panel4Report {
        rows,
        breakevens,
        best_direct_vs_ghs_m0_margin: best_dir_ghs_m0,
        best_direct_vs_ghs_m1_margin: best_dir_ghs_m1,
        best_direct_vs_ghs_m2_margin: best_dir_ghs_m2,
        best_direct_vs_rho_m0_margin: best_dir_rho_m0,
        closure_verdict,
    }
}
