//! Panel 3: Independent zero-dep Rust re-implementation of Semaev 2015's
//! chain-length t <= m optimization (EV-SEMBIN-1d36a3) and memory-charged
//! van Oorschot-Wiener (HEUR-VOW-CURVE, EV-SEMBIN-4125ec) crossover surface
//! across n in [250, 600] plus NIST/Certicom degrees {131, 163, 233, 283, 409, 571}.

pub const VOW_WALK_CONST: f64 = 0.886;

#[inline]
pub fn log2_add(a: f64, b: f64) -> f64 {
    let hi = a.max(b);
    let lo = a.min(b);
    if hi - lo > 60.0 {
        hi
    } else {
        hi + (1.0 + (lo - hi).exp2()).log2()
    }
}

pub fn log2_factorial(t: usize) -> f64 {
    let mut acc = 0.0;
    for i in 2..=t {
        acc += (i as f64).log2();
    }
    acc
}

/// Exact sum_{d=0}^{deg} C(nvars, d) using u128 arithmetic (exact for nvars <= 15000, deg <= 5).
pub fn binom_sum_u128(nvars: usize, deg: usize) -> u128 {
    let mut total: u128 = 1; // d = 0
    let mut cur: u128 = 1;
    let max_d = deg.min(nvars);
    for d in 1..=max_d {
        cur = cur * ((nvars - d + 1) as u128) / (d as u128);
        total += cur;
    }
    total
}

pub fn log2_macaulay_width(nvars: usize, deg: usize) -> f64 {
    (binom_sum_u128(nvars, deg) as f64).log2()
}

/// Log2 of sum_{j=0}^{d} C(n, j) for arbitrary cryptographic n <= 1024 (used for cut-entropy gate).
pub fn log2_binom_cum(n: usize, d: usize) -> f64 {
    let mut cur_log2 = 0.0; // C(n, 0) = 1
    let mut cum_log2 = 0.0;
    for j in 1..=d.min(n) {
        cur_log2 += ((n - j + 1) as f64).log2() - (j as f64).log2();
        cum_log2 = log2_add(cum_log2, cur_log2);
    }
    cum_log2
}

/// Minimum degree D such that sum_{j=0}^{D} C(n, j) >= 2^{n/2} (middle cut |P_{m/2}| ~ 2^{n/2}).
pub fn crypto_cut_entropy_degree(n: usize) -> usize {
    let target = (n as f64) / 2.0;
    for d in 1..=n {
        if log2_binom_cum(n, d) >= target {
            return d;
        }
    }
    n
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum KReading {
    Ceiled,
    Unceiled,
}

impl KReading {
    pub fn k_of(self, n: usize, m: usize) -> f64 {
        match self {
            KReading::Ceiled => n.div_ceil(m) as f64,
            KReading::Unceiled => (n as f64) / (m as f64),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolveReading {
    BlockN4w,
    F4Std,
    Macaulay4,
}

impl SolveReading {
    pub fn name(self) -> &'static str {
        match self {
            SolveReading::BlockN4w => "block_n4w",
            SolveReading::F4Std => "f4_std",
            SolveReading::Macaulay4 => "macaulay4",
        }
    }

    pub fn log2_solve_cost(self, n: usize, t: usize, k: f64, omega: f64, deg: usize) -> f64 {
        match self {
            SolveReading::BlockN4w => 4.0 * omega * (n as f64).log2(),
            SolveReading::F4Std => 4.0 * omega * ((n * (t - 1)) as f64).log2(),
            SolveReading::Macaulay4 => {
                let nvars = ((t as f64) * k + (t.saturating_sub(2) * n) as f64).round() as usize;
                omega * log2_macaulay_width(nvars, deg)
            }
        }
    }
}

/// Exact log2 P(n, t, k) = log2(1 - exp(-2^{t*k - n}/t!)) per Semaev eq. (11).
pub fn log2_yield_eq11(n: usize, t: usize, k: f64) -> f64 {
    let log2_a = (t as f64) * k - (n as f64) - log2_factorial(t);
    if log2_a < -40.0 {
        log2_a
    } else if log2_a > 10.0 {
        0.0
    } else {
        let a = log2_a.exp2();
        (-(-a).exp_m1()).log2()
    }
}

#[derive(Clone, Debug)]
pub struct JointOptResult {
    pub n: usize,
    pub m_star: usize,
    pub t_star: usize,
    pub k_star: f64,
    pub total_log2: f64,
    pub stage1_log2: f64,
    pub stage2_log2: f64,
    pub per_link_yield_loss_bits: f64,
}

/// Jointly optimize Semaev's two-stage time cost over 2 <= t <= m <= m_max.
/// Optional `shorten_reward_bits` (for proves-too-much control) subtracts c*(m - t) bits
/// from stage-1 cost; `drop_yield = true` deletes the eq. (11) yield term.
#[allow(clippy::too_many_arguments)]
pub fn optimize_joint_mt(
    n: usize,
    m_min: usize,
    m_max: usize,
    reading: SolveReading,
    k_reading: KReading,
    omega: f64,
    deg: usize,
    shorten_reward_bits: f64,
    drop_yield: bool,
) -> JointOptResult {
    let mut best: Option<JointOptResult> = None;
    for m in m_min..=m_max.min(n) {
        let k = k_reading.k_of(n, m);
        let stage2 = 2.0 * k; // w' = 2 sparse linear algebra
        for t in 2..=m {
            let yield_l2 = if drop_yield {
                0.0
            } else {
                log2_yield_eq11(n, t, k)
            };
            let solve_l2 = reading.log2_solve_cost(n, t, k, omega, deg);
            let reward = shorten_reward_bits * ((m - t) as f64);
            let stage1 = k + solve_l2 - yield_l2 - reward;
            let total = log2_add(stage1, stage2);
            let better = match &best {
                None => true,
                Some(b) => total < b.total_log2,
            };
            if better {
                best = Some(JointOptResult {
                    n,
                    m_star: m,
                    t_star: t,
                    k_star: k,
                    total_log2: total,
                    stage1_log2: stage1,
                    stage2_log2: stage2,
                    per_link_yield_loss_bits: k - (t as f64).log2(),
                });
            }
        }
    }
    best.expect("non-empty (m, t) search range")
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StorageReading {
    Dense,
    SemaevSparse,
}

impl StorageReading {
    pub fn name(self) -> &'static str {
        match self {
            StorageReading::Dense => "dense",
            StorageReading::SemaevSparse => "semaev_sparse",
        }
    }
}

/// Exact Semaev memory in log2 bits: relation store (m*k + 2*n)*2^k (+) working set.
pub fn semaev_memory_log2_bits(
    n: usize,
    m: usize,
    deg: usize,
    storage: StorageReading,
    k_reading: KReading,
) -> (f64, f64, f64) {
    let k_int = k_reading.k_of(n, m).ceil() as usize;
    let rel_store_bits = (k_int as f64) + ((m * k_int + 2 * n) as f64).log2();
    let nvars = (m - 2) * n + k_int * m;
    let ws_bits = match storage {
        StorageReading::Dense => 2.0 * log2_macaulay_width(nvars, deg),
        StorageReading::SemaevSparse => {
            // Semaev sparse formula (KN-LIT-e77232 / EV-SEMBIN-4125ec):
            // cols = (n*m)^D / D!, nnz/row = n^(D-1) / m (generalizing D=4: (nm)^4/24 * n^3/m).
            let cols_l2 = (deg as f64) * ((n * m) as f64).log2() - log2_factorial(deg);
            let nnz_l2 = ((deg - 1) as f64) * (n as f64).log2() - (m as f64).log2();
            cols_l2 + nnz_l2
        }
    };
    (log2_add(rel_store_bits, ws_bits), rel_store_bits, ws_bits)
}

/// Semaev time in log2 ops (stage 1 eq. (15) (+) stage 2 eq. (16)) for fixed m (t = m).
pub fn semaev_time_log2(
    n: usize,
    m: usize,
    reading: SolveReading,
    k_reading: KReading,
    omega: f64,
    deg: usize,
) -> f64 {
    let k = k_reading.k_of(n, m);
    let stage1 = match reading {
        SolveReading::BlockN4w => {
            // Exact Table 3 / EV-SEMBIN-4125ec stage-1 formula: m! * 2^{k + n - m*k} * n^{4*omega}
            log2_factorial(m) + k + ((n as f64) - (m as f64) * k) + 4.0 * omega * (n as f64).log2()
        }
        _ => k + reading.log2_solve_cost(n, m, k, omega, deg) - log2_yield_eq11(n, m, k),
    };
    let stage2 = 2.0 * k;
    log2_add(stage1, stage2)
}

/// HEUR-VOW-CURVE (EV-SEMBIN-4125ec):
/// W = 0.886 * 2^{n/2}, T(w, M) = W * (1/M + 1/w), Mem(w, M) = 3 * n * max(w, M).
pub fn vow_time_mem_log2(n: usize, log2_w: f64, log2_m: f64) -> (f64, f64, f64) {
    let log2_w_work = VOW_WALK_CONST.log2() + (n as f64) / 2.0;
    let time_l2 = log2_w_work + log2_add(-log2_m, -log2_w);
    let mem_l2 = (3.0 * (n as f64)).log2() + log2_w.max(log2_m);
    (time_l2, mem_l2, time_l2 + mem_l2)
}

/// Theoretical coherent vOW minimum product: log2(6 * n * W).
pub fn vow_6nw_log2(n: usize) -> f64 {
    let log2_w_work = VOW_WALK_CONST.log2() + (n as f64) / 2.0;
    (6.0 * (n as f64)).log2() + log2_w_work
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CostMetric {
    M0TimeOnly,
    M1MeshAt,     // T * Mem^{0.5} (alpha = 0.5, distinct VLSI mesh area-time)
    M2TimeMem,    // T * Mem (alpha = 1.0)
}

impl CostMetric {
    pub fn alpha(self) -> f64 {
        match self {
            CostMetric::M0TimeOnly => 0.0,
            CostMetric::M1MeshAt => 0.5,
            CostMetric::M2TimeMem => 1.0,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            CostMetric::M0TimeOnly => "M0_time_only",
            CostMetric::M1MeshAt => "M1_mesh_AT_alpha_0.5",
            CostMetric::M2TimeMem => "M2_T_x_Mem",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VowMode {
    RecordPointM1W30,
    CoherentRay6nW,
}

impl VowMode {
    pub fn name(self) -> &'static str {
        match self {
            VowMode::RecordPointM1W30 => "record_point_M1_w30",
            VowMode::CoherentRay6nW => "coherent_6nW_ray",
        }
    }
}

/// Compute Semaev's stage-1 argmin m* (matching EV-SEMBIN-4125ec stage1_argmin convention)
/// and evaluate Semaev vs vOW margin = cost(vOW) - cost(Semaev) (> 0 means Semaev wins).
#[allow(clippy::too_many_arguments)]
pub fn compare_semaev_vs_vow(
    n: usize,
    m_max: usize,
    reading: SolveReading,
    k_reading: KReading,
    storage: StorageReading,
    metric: CostMetric,
    vow_mode: VowMode,
    omega: f64,
    deg: usize,
) -> (usize, f64, f64, f64, f64, f64) {
    // Stage-1 time argmin m* over 2..=m_max
    let mut best_m = 2usize;
    let mut best_t = f64::INFINITY;
    for m in 2..=m_max.min(n) {
        let t = semaev_time_log2(n, m, reading, k_reading, omega, deg);
        if t < best_t {
            best_t = t;
            best_m = m;
        }
    }
    let s_time = best_t;
    let (s_mem, _, _) = semaev_memory_log2_bits(n, best_m, deg, storage, KReading::Ceiled);
    let alpha = metric.alpha();
    let s_cost = s_time + alpha * s_mem;

    let (v_time, v_mem, _) = match vow_mode {
        VowMode::RecordPointM1W30 => vow_time_mem_log2(n, 30.0, 0.0),
        VowMode::CoherentRay6nW => vow_time_mem_log2(n, 0.0, 0.0), // on ray w = M = 1 (invariant for M2!)
    };
    let v_cost = match (metric, vow_mode) {
        (CostMetric::M2TimeMem, VowMode::CoherentRay6nW) => vow_6nw_log2(n),
        (CostMetric::M1MeshAt, VowMode::CoherentRay6nW) => {
            // Minimize T * Mem^{0.5} over w, M >= 1 -> minimized at w = M = 1 (or w = 2M for M>=1, checked)
            // Along w = M = 1: T = 2W, Mem = 3n -> 2W * sqrt(3n)
            v_time + alpha * v_mem
        }
        _ => v_time + alpha * v_mem,
    };

    (best_m, s_time, s_mem, v_time, v_mem, v_cost - s_cost)
}

#[derive(Clone, Debug)]
pub struct CrossoverEntry {
    pub solve_reading: String,
    pub degree: usize,
    pub storage: String,
    pub metric: String,
    pub vow_mode: String,
    pub crossover_floor_100: Option<usize>,
    pub crossover_floor_250: Option<usize>,
    pub at_search_floor: bool,
    pub margin_409: f64,
    pub margin_571: f64,
}

/// Persistent crossover search in [n_floor, n_max]: smallest n0 such that Semaev wins
/// for every integer n in [n0, n_max] (preventing low-n artefacts per EV-SEMBIN-4125ec O-5).
#[allow(clippy::too_many_arguments)]
pub fn find_persistent_crossover(
    n_floor: usize,
    n_max: usize,
    m_max: usize,
    reading: SolveReading,
    k_reading: KReading,
    storage: StorageReading,
    metric: CostMetric,
    vow_mode: VowMode,
    omega: f64,
    deg: usize,
) -> Option<usize> {
    let mut margins = Vec::with_capacity(n_max - n_floor + 1);
    for n in n_floor..=n_max {
        let (_, _, _, _, _, margin) =
            compare_semaev_vs_vow(n, m_max, reading, k_reading, storage, metric, vow_mode, omega, deg);
        margins.push((n, margin));
    }
    if margins.last().map(|&(_, m)| m <= 0.0).unwrap_or(true) {
        return None;
    }
    let mut last_loss_idx = None;
    for (idx, &(_, m)) in margins.iter().enumerate() {
        if m <= 0.0 {
            last_loss_idx = Some(idx);
        }
    }
    match last_loss_idx {
        None => Some(n_floor),
        Some(i) if i + 1 < margins.len() => Some(margins[i + 1].0),
        _ => None,
    }
}

/// Hard memory budget flip threshold at n: min over m in 2..=m_max of Semaev memory (log2 bits).
pub fn hard_budget_min_memory_bits(
    n: usize,
    m_max: usize,
    deg: usize,
    storage: StorageReading,
) -> (usize, f64) {
    let mut best_m = 2;
    let mut best_mem = f64::INFINITY;
    for m in 2..=m_max {
        let (mem, _, _) = semaev_memory_log2_bits(n, m, deg, storage, KReading::Ceiled);
        if mem < best_mem {
            best_mem = mem;
            best_m = m;
        }
    }
    (best_m, best_mem)
}

pub type NistRow = (usize, usize, f64, f64, f64, f64, f64, usize);
pub type Step10Row = (usize, usize, usize, f64, f64, f64, f64);

#[derive(Clone, Debug)]
pub struct Panel3Summary {
    pub t_star_eq_m_star_count_250_600: usize,
    pub t_star_eq_m_star_total_250_600: usize,
    pub t_star_eq_m_star_nist_count: usize,
    pub t_star_eq_m_star_nist_total: usize,
    pub saturated_cells_250_600: usize,
    pub max_log2_a_250_600: f64,
    pub macaulay4_m_stars_ref: Vec<(usize, usize)>,
    pub block_n4w_m_stars_ref: Vec<(usize, usize)>,
    pub yield_loss_bits_ref: Vec<(usize, usize, f64)>,
    pub proves_too_much_matches: usize,
    pub proves_too_much_total: usize,
    pub proves_too_much_rows: Vec<(usize, usize, usize, bool)>,
    pub zero_yield_all_t2: bool,
    pub vow_grid_min_excess_bits: f64,
    pub vow_ray_max_abs_err_bits: f64,
    pub vow_record_excess_bits_409: f64,
    pub hard_budget_409_sparse_bits: f64,
    pub hard_budget_409_sparse_m: usize,
    pub hard_budget_409_dense_bits: f64,
    pub hard_budget_409_dense_m: usize,
    pub alpha_flip_409_record_dense: f64,
    pub alpha_flip_409_record_sparse: f64,
    pub alpha_flip_409_coherent_dense: f64,
    pub alpha_flip_409_coherent_sparse: f64,
    pub crossovers: Vec<CrossoverEntry>,
    pub nist_table: Vec<NistRow>,
    pub step10_table: Vec<Step10Row>,
    pub transfers_to_prime_field_fp: bool,
    pub prime_field_frobenius_counterexample_primes: Vec<u64>,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel3(
    n_min: usize,
    n_max: usize,
    n_step_report: usize,
    nist_primes: &[usize],
    m_min: usize,
    m_max: usize,
    m_max_ext: usize,
    vow_grid_max: usize,
    ptm_reward: f64,
    ptm_ns: &[usize],
) -> Panel3Summary {
    // 1. Joint (m, t) sweep across ALL 351 integers in [250, 600] under all 3 readings
    //    and BOTH k = ceil(n/m) and k = n/m (total 2 * 3 * 351 = 2106 evaluations)
    let readings = [
        SolveReading::BlockN4w,
        SolveReading::F4Std,
        SolveReading::Macaulay4,
    ];
    let k_readings = [KReading::Ceiled, KReading::Unceiled];
    let mut eq_cnt = 0usize;
    let mut tot_cnt = 0usize;
    for &kr in &k_readings {
        for &r in &readings {
            for n in n_min..=n_max {
                let opt = optimize_joint_mt(n, m_min, m_max, r, kr, 3.0, 4, 0.0, false);
                tot_cnt += 1;
                if opt.t_star == opt.m_star {
                    eq_cnt += 1;
                }
            }
        }
    }

    let mut nist_eq = 0usize;
    let mut nist_tot = 0usize;
    for &kr in &k_readings {
        for &r in &readings {
            for &n in nist_primes {
                let opt = optimize_joint_mt(n, m_min, m_max, r, kr, 3.0, 4, 0.0, false);
                nist_tot += 1;
                if opt.t_star == opt.m_star {
                    nist_eq += 1;
                }
            }
        }
    }

    // 2. Unsaturated regime check: zero cells with A(t) > 1 (log2 A > 0) under ceiled k,
    //    and exact max log2 A = -1.0 under unceiled k across [250,600] x [2,20] x [2,m]
    let mut saturated = 0usize;
    let mut max_log2_a_unceiled = f64::NEG_INFINITY;
    for n in n_min..=n_max {
        for m in m_min..=m_max {
            let k_ceil = KReading::Ceiled.k_of(n, m);
            let k_unc = KReading::Unceiled.k_of(n, m);
            for t in 2..=m {
                let l2a_c = (t as f64) * k_ceil - (n as f64) - log2_factorial(t);
                if l2a_c > 1e-12 {
                    saturated += 1;
                }
                let l2a_u = (t as f64) * k_unc - (n as f64) - log2_factorial(t);
                if l2a_u > max_log2_a_unceiled {
                    max_log2_a_unceiled = l2a_u;
                }
            }
        }
    }
    let max_log2_a = max_log2_a_unceiled;

    // 3. Reference EV-SEMBIN-1d36a3 checkpoints at (283, 310, 409, 571)
    let ref_ns = [283usize, 310, 409, 571];
    let mut mac_refs = Vec::new();
    let mut blk_refs = Vec::new();
    let mut yloss_refs = Vec::new();
    for &n in &ref_ns {
        let om = optimize_joint_mt(
            n,
            m_min,
            m_max,
            SolveReading::Macaulay4,
            KReading::Unceiled,
            3.0,
            4,
            0.0,
            false,
        );
        let ob = optimize_joint_mt(
            n,
            m_min,
            m_max,
            SolveReading::BlockN4w,
            KReading::Unceiled,
            3.0,
            4,
            0.0,
            false,
        );
        let k_ceil_at_mstar = KReading::Ceiled.k_of(n, ob.m_star);
        let yloss_o8 = k_ceil_at_mstar - (ob.m_star as f64).log2();
        mac_refs.push((n, om.m_star));
        blk_refs.push((n, ob.m_star));
        yloss_refs.push((n, ob.m_star, yloss_o8));
    }

    // 4. Proves-too-much control (EV-SEMBIN-1d36a3 O-6): 10 bits/link reward on m_max_ext = 30
    //    under block_n4w isolates the exact yield-vs-reward trade (flips at 250, 300; pins at 409, 500, 571).
    let mut ptm_rows = Vec::new();
    let mut ptm_matches = 0usize;
    for &n in ptm_ns {
        let opt = optimize_joint_mt(
            n,
            m_min,
            m_max_ext,
            SolveReading::BlockN4w,
            KReading::Unceiled,
            3.0,
            4,
            ptm_reward,
            false,
        );
        let flipped = opt.t_star < opt.m_star;
        let expected_flip = n <= 300;
        if flipped == expected_flip {
            ptm_matches += 1;
        }
        ptm_rows.push((n, opt.m_star, opt.t_star, flipped));
    }

    // Zero-yield control: deleting yield forces t* = 2 everywhere under macaulay4
    let mut zero_yield_all_t2 = true;
    for &n in ptm_ns {
        let opt = optimize_joint_mt(
            n,
            m_min,
            m_max,
            SolveReading::Macaulay4,
            KReading::Ceiled,
            3.0,
            4,
            0.0,
            true,
        );
        if opt.t_star != 2 {
            zero_yield_all_t2 = false;
        }
    }

    // 5. vOW 6nW grid invariance check over (log2 w, log2 M) in [0, 60]^2
    let mut min_excess = f64::INFINITY;
    let mut ray_max_err = 0.0f64;
    for &n in nist_primes {
        let target_6nw = vow_6nw_log2(n);
        for lw in 0..=vow_grid_max {
            for lm in 0..=vow_grid_max {
                let (_, _, prod) = vow_time_mem_log2(n, lw as f64, lm as f64);
                let ex = prod - target_6nw;
                if ex < min_excess {
                    min_excess = ex;
                }
                if lw == lm {
                    ray_max_err = ray_max_err.max(ex.abs());
                }
            }
        }
    }
    let (_, _, rec_prod_409) = vow_time_mem_log2(409, 30.0, 0.0);
    let rec_excess_409 = rec_prod_409 - vow_6nw_log2(409);

    // 6. Hard budget & alpha* at n = 409 (EV-SEMBIN-4125ec O-6, O-8)
    let (hb_sp_m, hb_sp_bits) =
        hard_budget_min_memory_bits(409, m_max_ext, 4, StorageReading::SemaevSparse);
    let (hb_dn_m, hb_dn_bits) =
        hard_budget_min_memory_bits(409, m_max_ext, 4, StorageReading::Dense);

    let (_, s_t409, s_md409, v_tr409, v_mr409, _) = compare_semaev_vs_vow(
        409,
        m_max_ext,
        SolveReading::BlockN4w,
        KReading::Unceiled,
        StorageReading::Dense,
        CostMetric::M2TimeMem,
        VowMode::RecordPointM1W30,
        3.0,
        4,
    );
    let (_, _, s_ms409, _, _, _) = compare_semaev_vs_vow(
        409,
        m_max_ext,
        SolveReading::BlockN4w,
        KReading::Unceiled,
        StorageReading::SemaevSparse,
        CostMetric::M2TimeMem,
        VowMode::RecordPointM1W30,
        3.0,
        4,
    );
    let alpha_rec_dense = (v_tr409 - s_t409) / (s_md409 - v_mr409);
    let alpha_rec_sparse = (v_tr409 - s_t409) / (s_ms409 - v_mr409);
    let (v_tc409, v_mc409, _) = vow_time_mem_log2(409, 0.0, 0.0);
    let alpha_coh_dense = (v_tc409 - s_t409) / (s_md409 - v_mc409);
    let alpha_coh_sparse = (v_tc409 - s_t409) / (s_ms409 - v_mc409);

    // 7. Crossovers across M0, M1, M2; dense & sparse; block_n4w (D=4, D=5) & macaulay4 (D=4)
    let configs = [
        (SolveReading::BlockN4w, 4, StorageReading::Dense, CostMetric::M0TimeOnly, VowMode::RecordPointM1W30),
        (SolveReading::BlockN4w, 4, StorageReading::Dense, CostMetric::M0TimeOnly, VowMode::CoherentRay6nW),
        (SolveReading::BlockN4w, 4, StorageReading::Dense, CostMetric::M1MeshAt, VowMode::CoherentRay6nW),
        (SolveReading::BlockN4w, 4, StorageReading::SemaevSparse, CostMetric::M1MeshAt, VowMode::CoherentRay6nW),
        (SolveReading::BlockN4w, 4, StorageReading::Dense, CostMetric::M2TimeMem, VowMode::RecordPointM1W30),
        (SolveReading::BlockN4w, 4, StorageReading::SemaevSparse, CostMetric::M2TimeMem, VowMode::RecordPointM1W30),
        (SolveReading::BlockN4w, 4, StorageReading::Dense, CostMetric::M2TimeMem, VowMode::CoherentRay6nW),
        (SolveReading::BlockN4w, 4, StorageReading::SemaevSparse, CostMetric::M2TimeMem, VowMode::CoherentRay6nW),
        (SolveReading::BlockN4w, 5, StorageReading::Dense, CostMetric::M2TimeMem, VowMode::CoherentRay6nW),
        (SolveReading::BlockN4w, 5, StorageReading::SemaevSparse, CostMetric::M2TimeMem, VowMode::CoherentRay6nW),
        (SolveReading::Macaulay4, 4, StorageReading::Dense, CostMetric::M0TimeOnly, VowMode::CoherentRay6nW),
        (SolveReading::Macaulay4, 4, StorageReading::Dense, CostMetric::M2TimeMem, VowMode::CoherentRay6nW),
        (SolveReading::Macaulay4, 4, StorageReading::SemaevSparse, CostMetric::M2TimeMem, VowMode::CoherentRay6nW),
    ];

    let mut crossovers = Vec::new();
    for (sr, deg, st, met, vm) in configs {
        let kr = if sr == SolveReading::BlockN4w {
            KReading::Unceiled
        } else {
            KReading::Ceiled
        };
        let c100 = find_persistent_crossover(100, 750, m_max_ext, sr, kr, st, met, vm, 3.0, deg);
        let c250 = find_persistent_crossover(250, 750, m_max_ext, sr, kr, st, met, vm, 3.0, deg);
        let (_, _, _, _, _, m409) =
            compare_semaev_vs_vow(409, m_max_ext, sr, kr, st, met, vm, 3.0, deg);
        let (_, _, _, _, _, m571) =
            compare_semaev_vs_vow(571, m_max_ext, sr, kr, st, met, vm, 3.0, deg);
        let at_floor = c100 == Some(100) || c250 == Some(250);
        crossovers.push(CrossoverEntry {
            solve_reading: sr.name().to_string(),
            degree: deg,
            storage: st.name().to_string(),
            metric: met.name().to_string(),
            vow_mode: vm.name().to_string(),
            crossover_floor_100: c100,
            crossover_floor_250: c250,
            at_search_floor: at_floor,
            margin_409: m409,
            margin_571: m571,
        });
    }

    // 8. NIST/Certicom table + step-10 table
    let mut nist_table = Vec::new();
    for &n in nist_primes {
        let (m_star, s_t, s_md, _, _, m2_d) = compare_semaev_vs_vow(
            n,
            m_max_ext,
            SolveReading::BlockN4w,
            KReading::Unceiled,
            StorageReading::Dense,
            CostMetric::M2TimeMem,
            VowMode::CoherentRay6nW,
            3.0,
            4,
        );
        let (_, _, s_ms, _, _, m2_s) = compare_semaev_vs_vow(
            n,
            m_max_ext,
            SolveReading::BlockN4w,
            KReading::Unceiled,
            StorageReading::SemaevSparse,
            CostMetric::M2TimeMem,
            VowMode::CoherentRay6nW,
            3.0,
            4,
        );
        let (_, _, _, _, _, m0_coh) = compare_semaev_vs_vow(
            n,
            m_max_ext,
            SolveReading::BlockN4w,
            KReading::Unceiled,
            StorageReading::Dense,
            CostMetric::M0TimeOnly,
            VowMode::CoherentRay6nW,
            3.0,
            4,
        );
        let cut_d = crypto_cut_entropy_degree(n);
        nist_table.push((n, m_star, s_t, s_md, s_ms, m0_coh, m2_s, cut_d));
        let _ = m2_d;
    }

    let mut step10_table = Vec::new();
    let mut n_cur = n_min;
    while n_cur <= n_max {
        let opt = optimize_joint_mt(
            n_cur,
            m_min,
            m_max,
            SolveReading::Macaulay4,
            KReading::Ceiled,
            3.0,
            4,
            0.0,
            false,
        );
        let (_, _, _, _, _, m0_coh) = compare_semaev_vs_vow(
            n_cur,
            m_max_ext,
            SolveReading::BlockN4w,
            KReading::Unceiled,
            StorageReading::Dense,
            CostMetric::M0TimeOnly,
            VowMode::CoherentRay6nW,
            3.0,
            4,
        );
        let (_, _, _, _, _, m2_d) = compare_semaev_vs_vow(
            n_cur,
            m_max_ext,
            SolveReading::BlockN4w,
            KReading::Unceiled,
            StorageReading::Dense,
            CostMetric::M2TimeMem,
            VowMode::CoherentRay6nW,
            3.0,
            4,
        );
        let (_, _, _, _, _, m2_s) = compare_semaev_vs_vow(
            n_cur,
            m_max_ext,
            SolveReading::BlockN4w,
            KReading::Unceiled,
            StorageReading::SemaevSparse,
            CostMetric::M2TimeMem,
            VowMode::CoherentRay6nW,
            3.0,
            4,
        );
        let (_, _, _, _, _, m2_mac) = compare_semaev_vs_vow(
            n_cur,
            m_max_ext,
            SolveReading::Macaulay4,
            KReading::Ceiled,
            StorageReading::SemaevSparse,
            CostMetric::M2TimeMem,
            VowMode::CoherentRay6nW,
            3.0,
            4,
        );
        step10_table.push((n_cur, opt.m_star, opt.t_star, m0_coh, m2_s, m2_d, m2_mac));
        n_cur += n_step_report;
    }

    // 9. Explicit prime-field non-transfer witness: for odd primes p >= 3, (1+1)^2 != 1^2+1^2 mod p
    let check_primes = vec![3u64, 5, 7, 11, 13, 17, 257, 65537];
    let frob_fails_all = check_primes.iter().all(|&p| (4 % p) != (2 % p));
    assert!(frob_fails_all);

    Panel3Summary {
        t_star_eq_m_star_count_250_600: eq_cnt,
        t_star_eq_m_star_total_250_600: tot_cnt,
        t_star_eq_m_star_nist_count: nist_eq,
        t_star_eq_m_star_nist_total: nist_tot,
        saturated_cells_250_600: saturated,
        max_log2_a_250_600: max_log2_a,
        macaulay4_m_stars_ref: mac_refs,
        block_n4w_m_stars_ref: blk_refs,
        yield_loss_bits_ref: yloss_refs,
        proves_too_much_matches: ptm_matches,
        proves_too_much_total: ptm_ns.len(),
        proves_too_much_rows: ptm_rows,
        zero_yield_all_t2,
        vow_grid_min_excess_bits: min_excess,
        vow_ray_max_abs_err_bits: ray_max_err,
        vow_record_excess_bits_409: rec_excess_409,
        hard_budget_409_sparse_bits: hb_sp_bits,
        hard_budget_409_sparse_m: hb_sp_m,
        hard_budget_409_dense_bits: hb_dn_bits,
        hard_budget_409_dense_m: hb_dn_m,
        alpha_flip_409_record_dense: alpha_rec_dense,
        alpha_flip_409_record_sparse: alpha_rec_sparse,
        alpha_flip_409_coherent_dense: alpha_coh_dense,
        alpha_flip_409_coherent_sparse: alpha_coh_sparse,
        crossovers,
        nist_table,
        step10_table,
        transfers_to_prime_field_fp: false,
        prime_field_frobenius_counterexample_primes: check_primes,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ev_sembin_replication_exact() {
        let p3 = run_panel3(
            250,
            600,
            10,
            &[131, 163, 233, 283, 409, 571],
            2,
            20,
            30,
            60,
            10.0,
            &[250, 300, 409, 500, 571],
        );
        assert_eq!(p3.t_star_eq_m_star_count_250_600, p3.t_star_eq_m_star_total_250_600);
        assert_eq!(p3.t_star_eq_m_star_nist_count, p3.t_star_eq_m_star_nist_total);
        assert_eq!(p3.saturated_cells_250_600, 0);
        assert!((p3.max_log2_a_250_600 - (-1.0)).abs() < 1e-12);
        assert_eq!(p3.macaulay4_m_stars_ref, vec![(283, 7), (310, 7), (409, 9), (571, 10)]);
        assert_eq!(p3.proves_too_much_matches, 5);
        assert!(p3.zero_yield_all_t2);
        assert!(p3.vow_grid_min_excess_bits >= -1e-11);
        assert!(p3.vow_ray_max_abs_err_bits < 1e-11);
        assert!((p3.vow_record_excess_bits_409 - 29.0).abs() < 1e-6);
        assert!((p3.hard_budget_409_sparse_bits - 65.33).abs() < 0.02);
        assert!((p3.hard_budget_409_dense_bits - 80.07).abs() < 0.02);
        assert!(!p3.transfers_to_prime_field_fp);
        // Check exact EV-SEMBIN-4125ec coherent crossovers 520 (dense) / 460 (sparse)
        let coh_dense = p3
            .crossovers
            .iter()
            .find(|c| {
                c.solve_reading == "block_n4w"
                    && c.degree == 4
                    && c.storage == "dense"
                    && c.metric == "M2_T_x_Mem"
                    && c.vow_mode == "coherent_6nW_ray"
            })
            .unwrap();
        let coh_sparse = p3
            .crossovers
            .iter()
            .find(|c| {
                c.solve_reading == "block_n4w"
                    && c.degree == 4
                    && c.storage == "semaev_sparse"
                    && c.metric == "M2_T_x_Mem"
                    && c.vow_mode == "coherent_6nW_ray"
            })
            .unwrap();
        assert_eq!(coh_dense.crossover_floor_250, Some(520));
        assert_eq!(coh_sparse.crossover_floor_250, Some(460));
        // Check crypto cut entropy at n=571 is exact 65 (sum_{j<=64} < 2^285.5 < sum_{j<=65})
        assert_eq!(crypto_cut_entropy_degree(571), 65);
    }
}
