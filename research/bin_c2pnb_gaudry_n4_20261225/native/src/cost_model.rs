#![forbid(unsafe_code)]

use crate::arm_a_c::C2PNB_SPECS;
use crate::arm_b_dlp::ExtrapolatedCtrial;
use crate::bigint::{weil_order_pow2, BigUint};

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

fn holdd_floor(n_bits: f64, m: usize, korb: f64) -> f64 {
    let mut mfact = 1.0;
    for i in 2..=m {
        mfact *= i as f64;
    }
    golden_min(
        |l| {
            l2add(
                mfact.log2() + n_bits - ((m - 1) as f64) * l - korb.log2(),
                (m as f64).log2() + 2.0 * l - 2.0 * korb.log2(),
            )
        },
        0.0,
        n_bits,
    )
    .0
}

fn vow_minprod_bits(nbits: f64, w_bits: f64) -> f64 {
    (6.0 * nbits).log2() + w_bits
}

#[derive(Clone, Debug)]
pub struct C1Params {
    pub p_dec: f64,
    pub kappa: f64,
    pub c_trial: f64,
    pub c_gen: f64,
    pub b_wied: f64,
    pub w_row: f64,
    pub d_fglm: f64,
    pub rho_area: f64,
    pub p_mm1: f64,
    pub p_la_max: f64,
    pub dp_per_proc: f64,
    pub rho_mults: f64,
    pub c_route: f64,
    pub p_mesh_max: f64,
}

impl Default for C1Params {
    fn default() -> Self {
        Self {
            p_dec: 1.0 / 24.0,
            kappa: 1.0,
            c_trial: 2.0f64.powi(30),
            c_gen: 1.0,
            b_wied: 3.0,
            w_row: 8.0,
            d_fglm: 4096.0,
            rho_area: 2.0f64.powi(16),
            p_mm1: 2.0f64.powi(20),
            p_la_max: 2.0f64.powi(10),
            dp_per_proc: 2.0f64.powi(10),
            rho_mults: 10.0,
            c_route: 1.0,
            p_mesh_max: 2.0f64.powi(40),
        }
    }
}

struct RowModel {
    nf: f64,
    l_bits: f64,
    osz: f64,
    log_n: f64,
    la_c: f64,
    u_mul: f64,
    ws: f64,
    w_rho: f64,
    prm: C1Params,
}

impl RowModel {
    fn new(k: usize, r_log2: f64, rho_w: f64, prm: C1Params) -> Self {
        let nf = (16 * k) as f64;
        let qb = (4 * k) as f64;
        let osz = (2 * k) as f64;
        let log_n = qb - osz.log2();
        let t_rho_bitops = prm.rho_mults * nf * nf;
        let per_s2 = prm.b_wied * prm.w_row * r_log2 * r_log2 + 7.0 * r_log2 * r_log2;
        let la_c = (per_s2 / t_rho_bitops).log2();
        let u_mul = (r_log2 * r_log2 / t_rho_bitops).log2();
        let ws = (prm.d_fglm * prm.d_fglm * qb).log2();
        Self {
            nf,
            l_bits: r_log2,
            osz,
            log_n,
            la_c,
            u_mul,
            ws,
            w_rho: rho_w,
            prm,
        }
    }

    fn log_trials(&self, x: f64) -> f64 {
        let lx = x - self.log_n;
        let l1mx = (1.0 - 2.0f64.powf(lx)).max(1e-300).log2();
        let l_ns = self.log_n + l1mx;
        self.prm.kappa.log2() + l_ns - 1.0 - (6.0 * self.prm.p_dec).log2() - 2.0 * lx - 2.0 * l1mx
    }

    fn log_rc(&self, x: f64) -> f64 {
        let c = self.prm.c_trial + self.prm.c_gen;
        self.log_trials(x) + c.log2()
    }

    fn log_la(&self, x: f64) -> f64 {
        self.la_c + 2.0 * x
    }

    fn log_time(&self, x: f64) -> f64 {
        l2add(self.log_rc(x), self.log_la(x))
    }

    fn idx_bits(&self, x: f64) -> f64 {
        x + self.osz.log2()
    }

    fn mem_a(&self, x: f64) -> f64 {
        x + (self.prm.w_row * self.idx_bits(x) + 4.0 * self.l_bits).log2()
    }

    fn mem_b(&self, x: f64) -> f64 {
        let edge = 2.0 * (self.log_n + self.osz.log2()) + 2.0 * self.idx_bits(x);
        let g = self.prm.kappa.log2() + self.log_n - 1.0 + edge.log2();
        g.max(self.mem_a(x))
    }

    fn mem(&self, x: f64, model_b: bool) -> f64 {
        if model_b {
            self.mem_b(x)
        } else {
            self.mem_a(x)
        }
    }

    fn m0_time_margin(&self) -> (f64, f64) {
        let (v, _) = golden_min(|x| self.log_time(x), 0.0, self.log_n - 1e-3);
        (v, self.w_rho - v)
    }

    fn m1_mesh_margin(&self, model_b: bool) -> (f64, f64) {
        let ra = self.prm.rho_area.log2();
        let pw = self.prm.p_mesh_max.log2();
        let (v, _) = golden_min(
            |x| {
                let rc = self.log_rc(x);
                let at_rc = l2add(
                    rc + l2add(0.0, self.ws - ra),
                    self.mem(x, model_b) - ra + rc - pw.min(self.log_trials(x)),
                );
                let cells = l2add(x + self.prm.w_row.log2(), x + 2.0);
                let cell_bits = (self.idx_bits(x) + self.l_bits).log2();
                let area = cells + cell_bits - ra;
                let tla = self.prm.b_wied.log2()
                    + x
                    + self.prm.c_route.log2()
                    + 0.5 * cells
                    + self.u_mul;
                l2add(at_rc, area + tla)
            },
            0.0,
            self.log_n - 1e-3,
        );
        let a = 3.0 * self.l_bits / self.prm.rho_area;
        let base = self.w_rho + (1.0 + a + 2.0 * a.sqrt()).log2();
        (v, base - v)
    }

    fn m2_txm_margin(&self, model_b: bool, p_log2: f64) -> (f64, f64) {
        let (v, _) = golden_min(
            |x| (self.log_time(x) - p_log2) + l2add(self.mem(x, model_b), self.ws + p_log2),
            0.0,
            self.log_n - 1e-3,
        );
        let base = vow_minprod_bits(self.nf, self.w_rho);
        (v, base - v)
    }

    fn m2_txm_best_margin(&self, model_b: bool) -> (f64, f64) {
        let mut best = (f64::INFINITY, f64::NEG_INFINITY);
        for p in [0.0, 20.0, 40.0] {
            let (v, m) = self.m2_txm_margin(model_b, p);
            if m > best.1 {
                best = (v, m);
            }
        }
        best
    }

    fn m2_mm1_margin(&self, model_b: bool) -> (f64, f64) {
        let p = self.prm.p_mm1.log2();
        let ra = self.prm.rho_area.log2();
        let pla = p.min(self.prm.p_la_max.log2());
        let (v, _) = golden_min(
            |x| {
                let rc_wall = self.log_rc(x) - p;
                let rc_mem = l2add(self.mem(x, model_b), self.ws + p);
                let fc_rc = l2add(p, rc_mem - ra) + rc_wall;
                let la_wall = self.log_la(x) - pla;
                let fc_la = l2add(p, self.mem_a(x) - ra) + la_wall;
                l2add(fc_rc, fc_la)
            },
            0.0,
            self.log_n - 1e-3,
        );
        let dp = self.prm.dp_per_proc.log2();
        let base = l2add(p, p + dp + (3.0 * self.l_bits).log2() - ra)
            + l2add(self.w_rho - p, self.w_rho - p - dp);
        (v, base - v)
    }
}

#[derive(Clone, Debug)]
pub struct CostRowSummary {
    pub curve_name: String,
    pub regime: String,
    pub d_fglm: usize,
    pub log2_ctrial: f64,
    pub m0_time_margin: f64,
    pub m1_mesh_a_margin: f64,
    pub m1_mesh_b_margin: f64,
    pub m2_txm_a_p0_margin: f64,
    pub m2_txm_b_p0_margin: f64,
    pub m2_txm_a_best_margin: f64,
    pub m2_txm_b_best_margin: f64,
    pub m2_mm1_a_margin: f64,
}

#[derive(Clone, Debug)]
pub struct ArmDResult {
    pub t0_repro_pass: bool,
    pub t0_max_diff_bits: f64,
    pub rows: Vec<CostRowSummary>,
    pub breakeven_mesh_a_304_d4096: f64,
    pub breakeven_mesh_a_368_d4096: f64,
    pub breakeven_mesh_a_304_d512: f64,
    pub breakeven_mesh_a_368_d512: f64,
    pub m1_mesh_a_304_frob_sparse_margin: f64,
    pub m1_mesh_a_368_frob_sparse_margin: f64,
    pub m1_mesh_a_304_frob_dense_margin: f64,
    pub m2_txm_p0_max_margin_all_regimes: f64,
    pub m2_mm1_a_max_margin_all_regimes: f64,
    pub gate_ctrial_le_2p27_frob_reduced: bool,
    pub gate_ctrial_le_2p27_unreduced_dense: bool,
}

fn breakeven_mesh_a(k: usize, r_log2: f64, rho_w: f64, d_fglm: f64) -> f64 {
    let mut lo = -10.0f64;
    let mut hi = 80.0f64;
    for _ in 0..70 {
        let mid = 0.5 * (lo + hi);
        let prm = C1Params {
            c_trial: 2.0f64.powf(mid),
            d_fglm,
            ..Default::default()
        };
        let rm = RowModel::new(k, r_log2, rho_w, prm);
        if rm.m1_mesh_margin(false).1 > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

pub fn run_arm_d(extrapolated: &[ExtrapolatedCtrial]) -> ArmDResult {
    // 1. Reproduce all c1_model.py T0 program assertions to <= 0.05 bit!
    let mut max_diff = 0.0f64;
    let mut derived = Vec::new();
    for spec in &C2PNB_SPECS {
        let nk = weil_order_pow2(spec.trace_t, 16, spec.k);
        let (r, rem) = nk.div_rem(&BigUint::from_u64(spec.cofactor_h));
        assert!(rem.is_zero());
        let r_log2 = r.log2_f64();
        let rho = 0.5 * (std::f64::consts::PI.log2() + r_log2 - ((4 * spec.k) as f64).log2());
        max_diff = max_diff.max((rho - spec.frozen_rho_bits).abs());
        derived.push((spec.name, spec.k, r_log2, rho));
    }
    let vow_refs: [(f64, f64); 5] = [
        (163.0, 91.2591),
        (233.0, 126.7745),
        (283.0, 152.0550),
        (409.0, 215.5863),
        (571.0, 297.0677),
    ];
    for (n, ref_v) in vow_refs {
        let mine = vow_minprod_bits(n, 0.886f64.log2() + n / 2.0);
        max_diff = max_diff.max((mine - ref_v).abs());
    }
    let holdd_refs: [(f64, usize, f64, f64, f64); 4] = [
        (160.0, 4, 11.0, 68.0, 62.5),
        (192.0, 4, 13.0, 80.8, 74.9),
        (256.0, 4, 17.0, 106.4, 99.9),
        (256.0, 5, 17.0, 90.1, 83.3),
    ];
    for (n, m, k, rp, ro) in holdd_refs {
        max_diff = max_diff.max((holdd_floor(n, m, 1.0) - rp).abs());
        max_diff = max_diff.max((holdd_floor(n, m, k) - ro).abs());
    }
    let t0_repro_pass = max_diff <= 0.05;

    // 2. Evaluate all 5 c2pnb curves across 5 regimes:
    //    (a) frob_D512_sparse, (b) frob_D512_conservative_xor, (c) frob_D512_dense,
    //    (d) unred_D4096_sparse, (e) unred_D4096_dense
    let mut rows = Vec::new();
    for (i, &(cname, k, r_log2, rho_w)) in derived.iter().enumerate() {
        let ext = &extrapolated[i];
        assert_eq!(ext.curve_name, cname);
        let regimes: [(&str, usize, f64); 5] = [
            ("frob_D512_sparse_FGLM", 512, ext.frob_sparse_log2),
            ("frob_D512_conservative_XOR", 512, ext.frob_conservative_xor_log2),
            ("frob_D512_dense_FGLM", 512, ext.frob_dense_log2),
            ("unreduced_D4096_sparse_FGLM", 4096, ext.unreduced_sparse_log2),
            ("unreduced_D4096_dense_FGLM", 4096, ext.unreduced_dense_log2),
        ];
        for (rlabel, d_val, l2c) in regimes {
            let prm = C1Params {
                c_trial: 2.0f64.powf(l2c),
                d_fglm: d_val as f64,
                ..Default::default()
            };
            let rm = RowModel::new(k, r_log2, rho_w, prm);
            rows.push(CostRowSummary {
                curve_name: cname.to_string(),
                regime: rlabel.to_string(),
                d_fglm: d_val,
                log2_ctrial: l2c,
                m0_time_margin: rm.m0_time_margin().1,
                m1_mesh_a_margin: rm.m1_mesh_margin(false).1,
                m1_mesh_b_margin: rm.m1_mesh_margin(true).1,
                m2_txm_a_p0_margin: rm.m2_txm_margin(false, 0.0).1,
                m2_txm_b_p0_margin: rm.m2_txm_margin(true, 0.0).1,
                m2_txm_a_best_margin: rm.m2_txm_best_margin(false).1,
                m2_txm_b_best_margin: rm.m2_txm_best_margin(true).1,
                m2_mm1_a_margin: rm.m2_mm1_margin(false).1,
            });
        }
    }

    let (_, k304, r304, rho304) = derived[3];
    let (_, k368, r368, rho368) = derived[4];
    let breakeven_mesh_a_304_d4096 = breakeven_mesh_a(k304, r304, rho304, 4096.0);
    let breakeven_mesh_a_368_d4096 = breakeven_mesh_a(k368, r368, rho368, 4096.0);
    let breakeven_mesh_a_304_d512 = breakeven_mesh_a(k304, r304, rho304, 512.0);
    let breakeven_mesh_a_368_d512 = breakeven_mesh_a(k368, r368, rho368, 512.0);

    let find_row = |curve: &str, reg: &str| -> &CostRowSummary {
        rows.iter()
            .find(|r| r.curve_name == curve && r.regime == reg)
            .unwrap()
    };
    let m1_mesh_a_304_frob_sparse_margin =
        find_row("c2pnb304w1", "frob_D512_sparse_FGLM").m1_mesh_a_margin;
    let m1_mesh_a_368_frob_sparse_margin =
        find_row("c2pnb368w1", "frob_D512_sparse_FGLM").m1_mesh_a_margin;
    let m1_mesh_a_304_frob_dense_margin =
        find_row("c2pnb304w1", "frob_D512_dense_FGLM").m1_mesh_a_margin;
    let m2_txm_p0_max_margin_all_regimes = rows
        .iter()
        .map(|r| r.m2_txm_a_p0_margin)
        .fold(f64::NEG_INFINITY, f64::max);
    let m2_mm1_a_max_margin_all_regimes = rows
        .iter()
        .map(|r| r.m2_mm1_a_margin)
        .fold(f64::NEG_INFINITY, f64::max);

    let gate_ctrial_le_2p27_frob_reduced =
        extrapolated[3].frob_sparse_log2 <= 27.0 && extrapolated[3].frob_dense_log2 <= 27.0;
    let gate_ctrial_le_2p27_unreduced_dense = extrapolated[3].unreduced_dense_log2 <= 27.0;

    ArmDResult {
        t0_repro_pass,
        t0_max_diff_bits: max_diff,
        rows,
        breakeven_mesh_a_304_d4096,
        breakeven_mesh_a_368_d4096,
        breakeven_mesh_a_304_d512,
        breakeven_mesh_a_368_d512,
        m1_mesh_a_304_frob_sparse_margin,
        m1_mesh_a_368_frob_sparse_margin,
        m1_mesh_a_304_frob_dense_margin,
        m2_txm_p0_max_margin_all_regimes,
        m2_mm1_a_max_margin_all_regimes,
        gate_ctrial_le_2p27_frob_reduced,
        gate_ctrial_le_2p27_unreduced_dense,
    }
}
