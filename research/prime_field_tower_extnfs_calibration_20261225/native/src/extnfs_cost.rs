#![forbid(unsafe_code)]

//! Panel 2: Exact Dickman-`rho` quadrature, transparent 3-phase memory-charged
//! exTNFS / SexTNFS cost engine (`Sieve + Block Wiedemann LA + Schirokauer Descent`),
//! 6-anchor published-record retrodiction, deployed-curve polynomial-selection
//! ensembles (`10th / 50th / 90th` percentiles + RAM in TiB), and Sensitivity Table.

#[derive(Clone, Debug)]
pub struct DickmanRho {
    table: Vec<f64>,
    step: f64,
}

impl DickmanRho {
    /// Composite Simpson delay-integral quadrature for Dickman's `rho(u)` on `[0, u_max]`.
    pub fn new(u_max: f64, step: f64) -> Self {
        let n = (u_max / step).round() as usize;
        let m = (1.0 / step).round() as usize;
        assert!(m.is_multiple_of(2), "1/step must be an even integer for Simpson rule");
        let mut table = vec![0.0f64; n + 1];
        for (i, slot) in table.iter_mut().enumerate().take(n + 1) {
            let u = (i as f64) * step;
            if u <= 1.0 {
                *slot = 1.0;
            } else if u <= 2.0 {
                *slot = 1.0 - u.ln();
            } else {
                break;
            }
        }
        let start = (2.0 / step).round() as usize + 1;
        for i in start..=n {
            let u = (i as f64) * step;
            let mut s = table[i - m];
            for j in 1..m {
                let w = if j % 2 == 1 { 4.0 } else { 2.0 };
                s += w * table[i - m + j];
            }
            table[i] = ((step / 3.0) * s) / (u - step / 3.0);
        }
        Self { table, step }
    }

    pub fn eval(&self, u: f64) -> f64 {
        if u <= 1.0 {
            return 1.0;
        }
        let idx = u / self.step;
        let i = idx as usize;
        if i + 1 >= self.table.len() {
            return 1e-300;
        }
        let f = idx - (i as f64);
        self.table[i] * (1.0 - f) + self.table[i + 1] * f
    }
}

#[derive(Clone, Copy, Debug)]
pub enum CostModel {
    OpsOnly,       // M0: T
    MeshSqrtM,     // M1: sqrt(M_words) * T
    AreaTimeFullM, // M2: M_words * T
}

impl CostModel {
    pub fn mem_exp(self) -> f64 {
        match self {
            CostModel::OpsOnly => 0.0,
            CostModel::MeshSqrtM => 0.5,
            CostModel::AreaTimeFullM => 1.0,
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            CostModel::OpsOnly => "M0_ops_only",
            CostModel::MeshSqrtM => "M1_mesh_sqrtM_T",
            CostModel::AreaTimeFullM => "M2_at_M_T",
        }
    }
}

#[derive(Clone, Debug)]
pub struct CostQuery {
    pub p_bits: f64,
    pub k: usize,
    pub eta: usize,
    pub kappa: usize,
    pub r_bits: f64,
    pub method: String,
    pub special_deg_p: usize,
    pub galois_sieve: usize,
    pub galois_la: usize,
    pub alpha_bits: f64,
    pub allow_swap: bool,
    pub include_descent: bool,
    pub filter_shift_bits: f64, // default 2.0 (4x matrix shrink)
    pub row_weight: f64,        // default 100.0
    pub sieve_const_bits: f64,  // default 2.0 (4 ops/candidate)
}

#[derive(Clone, Debug)]
pub struct CostResult {
    pub log2_total_cost: f64,
    pub log2_ops_only: f64,
    pub log2_sieve_ops: f64,
    pub log2_la_ops: f64,
    pub log2_descent_ops: f64,
    pub log2_b: f64,
    pub log2_e: f64,
    pub log2_nmat: f64,
    pub log2_peak_ram_words: f64,
    pub log2_peak_ram_tib: f64,
    pub opt_eta: usize,
    pub opt_kappa: usize,
    pub opt_d0: usize,
    pub opt_d1: usize,
    pub opt_t_deg: usize,
}

fn log2_sum3(a: f64, b: f64, c: f64) -> f64 {
    let mx = a.max(b).max(c);
    mx + ((a - mx).exp2() + (b - mx).exp2() + (c - mx).exp2()).log2()
}

pub fn evaluate_extnfs_cost(rho: &DickmanRho, q: &CostQuery, model: CostModel) -> CostResult {
    let mem_exp = model.mem_exp();
    let mut configs: Vec<(usize, usize, usize, usize, f64, f64)> = Vec::new();
    match q.method.as_str() {
        "Conjugation" => {
            configs.push((q.eta, q.kappa, 2 * q.kappa, q.kappa, 1.5, 0.5 * q.p_bits));
            if q.allow_swap && q.eta > 1 && q.kappa > 1 && q.eta != q.kappa {
                configs.push((q.kappa, q.eta, 2 * q.eta, q.eta, 1.5, 0.5 * q.p_bits));
            }
        }
        "JLSV1" => {
            configs.push((q.eta, q.kappa, q.kappa, q.kappa, 0.5 * q.p_bits, 0.5 * q.p_bits));
        }
        "GJL" => {
            for d_gjl in (q.kappa + 1)..=(q.kappa + 3) {
                configs.push((
                    q.eta,
                    q.kappa,
                    d_gjl,
                    d_gjl - 1,
                    1.5,
                    q.p_bits * (q.kappa as f64) / (d_gjl as f64),
                ));
            }
        }
        "SarkarSingh" => {
            configs.push((q.eta, q.kappa, 2 * q.kappa, q.kappa, 1.5, 0.5 * q.p_bits));
            configs.push((
                q.eta,
                q.kappa,
                q.kappa + 2,
                q.kappa,
                1.5,
                q.p_bits * (q.kappa as f64) / ((q.kappa + 2) as f64),
            ));
        }
        "TNFS_no_ex" => {
            // Non-extended TNFS (eta = k, kappa = 1, general prime p -> d0=2, d1=1, c1=0.5*p)
            configs.push((q.k, 1, 2, 1, 1.5, 0.5 * q.p_bits));
        }
        "SexTNFS" => {
            let lam = q.special_deg_p.max(1);
            for e_deg in 1..=q.k {
                if q.k.is_multiple_of(e_deg) && e_deg <= 12 {
                    let kap = q.k / e_deg;
                    configs.push((e_deg, kap, lam * kap, kap, 2.5, q.p_bits / (lam as f64)));
                }
            }
            if q.eta > 1 && q.kappa > 1 {
                configs.push((q.eta, q.kappa, 2 * q.kappa, q.kappa, 1.5, 0.5 * q.p_bits));
                configs.push((q.kappa, q.eta, 2 * q.eta, q.eta, 1.5, 0.5 * q.p_bits));
            }
        }
        other => panic!("unknown exTNFS method {other}"),
    }

    let mut best: Option<CostResult> = None;
    let words_r = (q.r_bits / 64.0).ceil().max(1.0);
    let gs_log2 = (q.galois_sieve.max(1) as f64).log2();
    let gl_log2 = (q.galois_la.max(1) as f64).log2();

    for &(e_deg, kap, d0, d1, c0_bits, c1_bits) in &configs {
        let e_f = e_deg as f64;
        let h_pen = 0.5 * e_f * (e_deg.max(2) as f64).log2();
        for t_deg in [2usize, 3usize] {
            let dim = t_deg * e_deg;
            if dim > 24 {
                continue;
            }
            let dim_f = dim as f64;
            let tm1 = (t_deg - 1) as f64;
            for lb_step in 30..=180 {
                if lb_step % 2 != 0 {
                    continue;
                }
                let log2_b = (lb_step as f64) * 0.5;
                let ln_b = log2_b * std::f64::consts::LN_2;
                let log2_fb = log2_b - ln_b.log2() + 1.0;
                let log2_req_rel = log2_fb - gs_log2 + 0.3;

                for le_step in (4..=160).step_by(2) {
                    let log2_e = (le_step as f64) * 0.25;
                    let log2_vol = dim_f * (log2_e + 1.0) - 1.0;
                    let log2_n0 = e_f * (tm1 * c0_bits + (d0 as f64) * log2_e) + h_pen + q.alpha_bits;
                    let log2_n1 = e_f * (tm1 * c1_bits + (d1 as f64) * log2_e) + h_pen + q.alpha_bits;
                    let u0 = log2_n0 / log2_b;
                    let u1 = log2_n1 / log2_b;
                    if u0 > 28.0 || u1 > 28.0 {
                        continue;
                    }
                    let p0 = rho.eval(u0);
                    let p1 = rho.eval(u1);
                    if p0 <= 0.0 || p1 <= 0.0 {
                        continue;
                    }
                    let log2_prob = p0.log2() + p1.log2();
                    if log2_vol + log2_prob < log2_req_rel {
                        continue;
                    }

                    let log2_sieve = (log2_req_rel - log2_prob) + q.sieve_const_bits;
                    let log2_nmat = (log2_fb - q.filter_shift_bits - gl_log2).max(1.0);
                    let log2_la = 2.0 * log2_nmat + (q.row_weight * words_r).log2();
                    let log2_desc = if q.include_descent {
                        (log2_sieve - 4.0).max(20.0)
                    } else {
                        -100.0
                    };

                    let log2_m_sieve_words = log2_fb + 1.0;
                    let log2_m_la_words = log2_nmat + (q.row_weight + 192.0 * words_r).log2();
                    let log2_m_peak_words = log2_m_sieve_words.max(log2_m_la_words);
                    let log2_ram_tib = log2_m_peak_words - 37.0; // 1 TiB = 2^40 B = 2^37 64-bit words

                    let log2_ops = log2_sum3(log2_sieve, log2_la, log2_desc);
                    let c_sieve = log2_sieve + mem_exp * log2_m_sieve_words;
                    let c_la = log2_la + mem_exp * log2_m_la_words;
                    let c_desc = if q.include_descent {
                        log2_desc + mem_exp * log2_m_sieve_words
                    } else {
                        -100.0
                    };
                    let log2_tot = log2_sum3(c_sieve, c_la, c_desc);

                    let better = best.as_ref().is_none_or(|b| log2_tot < b.log2_total_cost);
                    if better {
                        best = Some(CostResult {
                            log2_total_cost: log2_tot,
                            log2_ops_only: log2_ops,
                            log2_sieve_ops: log2_sieve,
                            log2_la_ops: log2_la,
                            log2_descent_ops: if q.include_descent { log2_desc } else { 0.0 },
                            log2_b,
                            log2_e,
                            log2_nmat,
                            log2_peak_ram_words: log2_m_peak_words,
                            log2_peak_ram_tib: log2_ram_tib,
                            opt_eta: e_deg,
                            opt_kappa: kap,
                            opt_d0: d0,
                            opt_d1: d1,
                            opt_t_deg: t_deg,
                        });
                    }
                    break;
                }
            }
        }
    }
    best.expect("exTNFS grid failed to find feasible (B, E)")
}

#[derive(Clone, Debug)]
pub struct RetrodictionRow {
    pub id: String,
    pub citation: String,
    pub k: usize,
    pub eta: usize,
    pub kappa: usize,
    pub q_bits: usize,
    pub method: String,
    pub published_log2_ops: f64,
    pub predicted_log2_ops: f64,
    pub residual_bits: f64,
    pub abs_residual_bits: f64,
    pub within_5b_band: bool,
    pub log2_peak_ram_tib: f64,
    pub opt_log2_b: f64,
}

#[derive(Clone, Debug)]
pub struct EnsembleStats {
    pub model: String,
    pub method: String,
    pub p10_bits: f64,
    pub median_bits: f64,
    pub p90_bits: f64,
    pub spread_p90_m_p10: f64,
    pub median_log2_ram_tib: f64,
    pub median_log2_b: f64,
    pub median_log2_nmat: f64,
}

#[derive(Clone, Debug)]
pub struct SensitivityRow {
    pub lever: String,
    pub low_setting: String,
    pub high_setting: String,
    pub bn254_swing_bits: f64,
    pub bls12_381_swing_bits: f64,
    pub max_swing_bits: f64,
}

struct AnchorSpec {
    id: &'static str,
    cite: &'static str,
    pb: f64,
    k: usize,
    eta: usize,
    kap: usize,
    qb: usize,
    rb: f64,
    meth: &'static str,
    sp: usize,
    gs: usize,
    gl: usize,
    pub_b: f64,
    allow_swap: bool,
}

pub fn run_published_retrodiction(rho: &DickmanRho) -> Vec<RetrodictionRow> {
    let anchors = [
        AnchorSpec { id: "GFp6_422b_Gremy_2017", cite: "Gremy-Guillevic-Morain-Thome 2017 (ePrint 2017/1013)", pb: 71.0, k: 6, eta: 2, kap: 3, qb: 422, rb: 132.0, meth: "Conjugation", sp: 0, gs: 2, gl: 1, pub_b: 54.31, allow_swap: false },
        AnchorSpec { id: "GFp6_521b_DeMicheli_2020", cite: "De Micheli-Gaudry-Pierrot ASIACRYPT 2021 (KN-LIT-4634)", pb: 87.0, k: 6, eta: 2, kap: 3, qb: 521, rb: 160.0, meth: "Conjugation", sp: 0, gs: 6, gl: 2, pub_b: 53.68, allow_swap: false },
        AnchorSpec { id: "GFp2_595b_Barbulescu_2015", cite: "Barbulescu-Gaudry-Guillevic-Morain EUROCRYPT 2015", pb: 298.0, k: 2, eta: 1, kap: 2, qb: 595, rb: 256.0, meth: "Conjugation", sp: 0, gs: 2, gl: 2, pub_b: 57.51, allow_swap: false },
        AnchorSpec { id: "GFp3_593b_Guillevic_2016", cite: "Guillevic-Morain-Thome 2016", pb: 198.0, k: 3, eta: 1, kap: 3, qb: 593, rb: 256.0, meth: "Conjugation", sp: 0, gs: 3, gl: 1, pub_b: 54.89, allow_swap: false },
        AnchorSpec { id: "GFp12_588b_exTNFS_bench", cite: "Kim-Barbulescu / Guillevic-Singh GF(p^12) 588-bit exTNFS anchor", pb: 49.0, k: 12, eta: 3, kap: 4, qb: 588, rb: 160.0, meth: "Conjugation", sp: 0, gs: 4, gl: 2, pub_b: 56.55, allow_swap: true },
        AnchorSpec { id: "BN254_BD2019_anchor", cite: "Barbulescu-Duquesne J. Cryptol. 2019 Sect. 6.2 (KN-LIT-30605a)", pb: 254.0, k: 12, eta: 3, kap: 4, qb: 3044, rb: 254.0, meth: "SexTNFS", sp: 4, gs: 6, gl: 2, pub_b: 99.69, allow_swap: true },
    ];

    let mut rows = Vec::new();
    for a in &anchors {
        let q = CostQuery {
            p_bits: a.pb,
            k: a.k,
            eta: a.eta,
            kappa: a.kap,
            r_bits: a.rb,
            method: a.meth.to_string(),
            special_deg_p: a.sp,
            galois_sieve: a.gs,
            galois_la: a.gl,
            alpha_bits: 0.0,
            allow_swap: a.allow_swap,
            include_descent: true,
            filter_shift_bits: 2.0,
            row_weight: 100.0,
            sieve_const_bits: 2.0,
        };
        let res = evaluate_extnfs_cost(rho, &q, CostModel::OpsOnly);
        let diff = res.log2_total_cost - a.pub_b;
        rows.push(RetrodictionRow {
            id: a.id.to_string(),
            citation: a.cite.to_string(),
            k: a.k,
            eta: a.eta,
            kappa: a.kap,
            q_bits: a.qb,
            method: a.meth.to_string(),
            published_log2_ops: a.pub_b,
            predicted_log2_ops: res.log2_total_cost,
            residual_bits: diff,
            abs_residual_bits: diff.abs(),
            within_5b_band: diff.abs() <= 5.0,
            log2_peak_ram_tib: res.log2_peak_ram_tib,
            opt_log2_b: res.log2_b,
        });
    }
    rows
}

/// Deterministic `n_cand = 64` polynomial-selection Murphy-alpha / skewness ensemble
/// producing realistic root-property & coefficient-norm variance (`alpha_bits in [-18, +24]`).
pub fn run_poly_selection_ensemble(
    rho: &DickmanRho,
    base_query: &CostQuery,
    model: CostModel,
    n_cand: usize,
    seed_init: u64,
) -> EnsembleStats {
    let mut seed = seed_init;
    let mut costs = Vec::with_capacity(n_cand);
    let mut rams = Vec::with_capacity(n_cand);
    let mut bs = Vec::with_capacity(n_cand);
    let mut nmats = Vec::with_capacity(n_cand);

    for _ in 0..n_cand {
        // Sum of 4 uniform deviates -> smooth bell-shaped Murphy-alpha + skewness distribution
        let mut u_sum = 0.0f64;
        for _ in 0..4 {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let u = ((seed >> 11) as f64) / ((1u64 << 53) as f64);
            u_sum += u;
        }
        // Zero-mean centered perturbation in bits on log2(N_0), log2(N_1):
        // std ~ 10 bits of norm variance (realistic root-property alpha + h(t) skewness tail)
        let alpha_shift = (u_sum - 2.0) * 16.0;
        let mut q = base_query.clone();
        q.alpha_bits = alpha_shift;
        let r = evaluate_extnfs_cost(rho, &q, model);
        costs.push(r.log2_total_cost);
        rams.push(r.log2_peak_ram_tib);
        bs.push(r.log2_b);
        nmats.push(r.log2_nmat);
    }

    let mut order: Vec<usize> = (0..n_cand).collect();
    order.sort_by(|&a, &b| costs[a].total_cmp(&costs[b]));
    let i10 = (n_cand * 10) / 100;
    let i50 = n_cand / 2;
    let i90 = (n_cand * 90) / 100;

    let p10 = costs[order[i10]];
    let med = costs[order[i50]];
    let p90 = costs[order[i90]];

    EnsembleStats {
        model: model.name().to_string(),
        method: base_query.method.clone(),
        p10_bits: p10,
        median_bits: med,
        p90_bits: p90,
        spread_p90_m_p10: p90 - p10,
        median_log2_ram_tib: rams[order[i50]],
        median_log2_b: bs[order[i50]],
        median_log2_nmat: nmats[order[i50]],
    }
}

/// Build the ranked `RQ-PAIR-f2e31f` / `GOAL-PAIR-001` Sensitivity Table for `BN254` and `BLS12-381`.
pub fn build_sensitivity_table(
    rho: &DickmanRho,
    bn_q: &CostQuery,
    bls_q: &CostQuery,
    bn_ens: &EnsembleStats,
    bls_ens: &EnsembleStats,
) -> Vec<SensitivityRow> {
    let mut rows = Vec::new();

    // 1. Memory charging (M0 ops-only vs M2 AT M*T)
    let bn_m0 = evaluate_extnfs_cost(rho, bn_q, CostModel::OpsOnly).log2_total_cost;
    let bn_m1 = evaluate_extnfs_cost(rho, bn_q, CostModel::MeshSqrtM).log2_total_cost;
    let bn_m2 = evaluate_extnfs_cost(rho, bn_q, CostModel::AreaTimeFullM).log2_total_cost;
    let bls_m0 = evaluate_extnfs_cost(rho, bls_q, CostModel::OpsOnly).log2_total_cost;
    let bls_m1 = evaluate_extnfs_cost(rho, bls_q, CostModel::MeshSqrtM).log2_total_cost;
    let bls_m2 = evaluate_extnfs_cost(rho, bls_q, CostModel::AreaTimeFullM).log2_total_cost;
    rows.push(SensitivityRow {
        lever: "Memory model (M0 ops-only -> M2 AT M*T)".to_string(),
        low_setting: "M0 RAM-free".to_string(),
        high_setting: "M2 AT (M*T)".to_string(),
        bn254_swing_bits: (bn_m2 - bn_m0).abs(),
        bls12_381_swing_bits: (bls_m2 - bls_m0).abs(),
        max_swing_bits: (bn_m2 - bn_m0).abs().max((bls_m2 - bls_m0).abs()),
    });
    rows.push(SensitivityRow {
        lever: "Memory model (M0 ops-only -> M1 Mesh M^{1/2}*T)".to_string(),
        low_setting: "M0 RAM-free".to_string(),
        high_setting: "M1 Mesh (sqrt(M)*T)".to_string(),
        bn254_swing_bits: (bn_m1 - bn_m0).abs(),
        bls12_381_swing_bits: (bls_m1 - bls_m0).abs(),
        max_swing_bits: (bn_m1 - bn_m0).abs().max((bls_m1 - bls_m0).abs()),
    });

    // 2. Polynomial selection family (SexTNFS vs Conjugation vs GJL vs non-extended TNFS)
    let mut bn_noex = bn_q.clone();
    bn_noex.method = "TNFS_no_ex".to_string();
    let mut bls_noex = bls_q.clone();
    bls_noex.method = "TNFS_no_ex".to_string();
    let bn_noex_c = evaluate_extnfs_cost(rho, &bn_noex, CostModel::OpsOnly).log2_total_cost;
    let bls_noex_c = evaluate_extnfs_cost(rho, &bls_noex, CostModel::OpsOnly).log2_total_cost;
    rows.push(SensitivityRow {
        lever: "Polynomial family (SexTNFS -> non-extended TNFS)".to_string(),
        low_setting: "SexTNFS (special p=P(u))".to_string(),
        high_setting: "TNFS (no ex-split, general p)".to_string(),
        bn254_swing_bits: (bn_noex_c - bn_m0).abs(),
        bls12_381_swing_bits: (bls_noex_c - bls_m0).abs(),
        max_swing_bits: (bn_noex_c - bn_m0).abs().max((bls_noex_c - bls_m0).abs()),
    });

    let mut bn_conj = bn_q.clone();
    bn_conj.method = "Conjugation".to_string();
    let mut bls_conj = bls_q.clone();
    bls_conj.method = "Conjugation".to_string();
    let bn_conj_c = evaluate_extnfs_cost(rho, &bn_conj, CostModel::OpsOnly).log2_total_cost;
    let bls_conj_c = evaluate_extnfs_cost(rho, &bls_conj, CostModel::OpsOnly).log2_total_cost;
    rows.push(SensitivityRow {
        lever: "Special-prime exploitation (SexTNFS -> general Conj-exTNFS)".to_string(),
        low_setting: "SexTNFS".to_string(),
        high_setting: "Conjugation-exTNFS".to_string(),
        bn254_swing_bits: (bn_conj_c - bn_m0).abs(),
        bls12_381_swing_bits: (bls_conj_c - bls_m0).abs(),
        max_swing_bits: (bn_conj_c - bn_m0).abs().max((bls_conj_c - bls_m0).abs()),
    });

    // 3. Galois automorphism acceleration (k=1 no Galois vs k=12 sieve+LA per KN-LIT-7643)
    let mut bn_g1 = bn_q.clone();
    bn_g1.galois_sieve = 1;
    bn_g1.galois_la = 1;
    let mut bn_g12 = bn_q.clone();
    bn_g12.galois_sieve = 12;
    bn_g12.galois_la = 12;
    let mut bls_g1 = bls_q.clone();
    bls_g1.galois_sieve = 1;
    bls_g1.galois_la = 1;
    let mut bls_g12 = bls_q.clone();
    bls_g12.galois_sieve = 12;
    bls_g12.galois_la = 12;
    let bn_g_sw = (evaluate_extnfs_cost(rho, &bn_g1, CostModel::OpsOnly).log2_total_cost
        - evaluate_extnfs_cost(rho, &bn_g12, CostModel::OpsOnly).log2_total_cost)
        .abs();
    let bls_g_sw = (evaluate_extnfs_cost(rho, &bls_g1, CostModel::OpsOnly).log2_total_cost
        - evaluate_extnfs_cost(rho, &bls_g12, CostModel::OpsOnly).log2_total_cost)
        .abs();
    rows.push(SensitivityRow {
        lever: "Galois automorphism (k=1 -> k=12 sieve+LA, KN-LIT-7643)".to_string(),
        low_setting: "galois=(12, 12)".to_string(),
        high_setting: "galois=(1, 1)".to_string(),
        bn254_swing_bits: bn_g_sw,
        bls12_381_swing_bits: bls_g_sw,
        max_swing_bits: bn_g_sw.max(bls_g_sw),
    });

    // 4. Polynomial-selection tail (10th vs 90th percentile of 64-candidate ensemble)
    rows.push(SensitivityRow {
        lever: "Polynomial-selection tail (10th -> 90th percentile, N=64)".to_string(),
        low_setting: "10th pct lucky poly".to_string(),
        high_setting: "90th pct unlucky poly".to_string(),
        bn254_swing_bits: bn_ens.spread_p90_m_p10,
        bls12_381_swing_bits: bls_ens.spread_p90_m_p10,
        max_swing_bits: bn_ens.spread_p90_m_p10.max(bls_ens.spread_p90_m_p10),
    });

    // 5. Filtering & sieve constant assumptions
    let mut bn_opt = bn_q.clone();
    bn_opt.filter_shift_bits = 3.0;
    bn_opt.sieve_const_bits = 0.0;
    let mut bn_cons = bn_q.clone();
    bn_cons.filter_shift_bits = 1.0;
    bn_cons.sieve_const_bits = 4.0;
    let mut bls_opt = bls_q.clone();
    bls_opt.filter_shift_bits = 3.0;
    bls_opt.sieve_const_bits = 0.0;
    let mut bls_cons = bls_q.clone();
    bls_cons.filter_shift_bits = 1.0;
    bls_cons.sieve_const_bits = 4.0;
    let bn_f_sw = (evaluate_extnfs_cost(rho, &bn_cons, CostModel::OpsOnly).log2_total_cost
        - evaluate_extnfs_cost(rho, &bn_opt, CostModel::OpsOnly).log2_total_cost)
        .abs();
    let bls_f_sw = (evaluate_extnfs_cost(rho, &bls_cons, CostModel::OpsOnly).log2_total_cost
        - evaluate_extnfs_cost(rho, &bls_opt, CostModel::OpsOnly).log2_total_cost)
        .abs();
    rows.push(SensitivityRow {
        lever: "Filtering & sieve overhead (c_sieve in [1,16], filter 2x..8x)".to_string(),
        low_setting: "optimistic (8x filter, 1 op)".to_string(),
        high_setting: "conservative (2x filter, 16 ops)".to_string(),
        bn254_swing_bits: bn_f_sw,
        bls12_381_swing_bits: bls_f_sw,
        max_swing_bits: bn_f_sw.max(bls_f_sw),
    });

    // 6. Schirokauer-map & Q-tree descent inclusion
    let mut bn_nd = bn_q.clone();
    bn_nd.include_descent = false;
    let mut bls_nd = bls_q.clone();
    bls_nd.include_descent = false;
    let bn_d_sw = (bn_m0 - evaluate_extnfs_cost(rho, &bn_nd, CostModel::OpsOnly).log2_total_cost).abs();
    let bls_d_sw = (bls_m0 - evaluate_extnfs_cost(rho, &bls_nd, CostModel::OpsOnly).log2_total_cost).abs();
    rows.push(SensitivityRow {
        lever: "Individual-log descent (omitted vs Schirokauer+Q-tree)".to_string(),
        low_setting: "descent omitted".to_string(),
        high_setting: "descent charged".to_string(),
        bn254_swing_bits: bn_d_sw,
        bls12_381_swing_bits: bls_d_sw,
        max_swing_bits: bn_d_sw.max(bls_d_sw),
    });

    rows.sort_by(|a, b| b.max_swing_bits.total_cmp(&a.max_swing_bits));
    rows
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_dickman_rho_precision() {
        let rho = DickmanRho::new(30.0, 0.005);
        assert!((rho.eval(1.0) - 1.0).abs() < 1e-12);
        assert!((rho.eval(2.0) - (1.0 - 2.0f64.ln())).abs() < 1e-10);
        // Reference rho(3) = 0.04860838829113158, rho(4) = 0.00491092564776083
        assert!((rho.eval(3.0) - 0.04860838829113158).abs() < 1e-8);
        assert!((rho.eval(4.0) - 0.00491092564776083).abs() < 1e-8);
    }

    #[test]
    fn test_retrodiction_within_5b_band() {
        let rho = DickmanRho::new(30.0, 0.005);
        let rows = run_published_retrodiction(&rho);
        assert_eq!(rows.len(), 6);
        assert!(rows.iter().all(|r| r.within_5b_band));
    }
}
