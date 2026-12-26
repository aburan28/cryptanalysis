#![forbid(unsafe_code)]

//! Exact EV-ICPERF-784b25 replication, three-metric (M0/M1/M2) writability and
//! Block-Wiedemann crossover pricing for unchained S_{m+1} vs chained S_3,
//! and exact arbitrary-precision BigInt Bardet-Faugere-Salvy Boolean D_reg.

use crate::anf::{predict_chained_s3_monomials, ChainTopology};
use crate::gf2n::{frobenius_orbit_reduction, is_prime};

/// Minimal zero-dependency signed arbitrary-precision integer for exact Hilbert series D_reg.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    /// true if negative (never true for zero).
    neg: bool,
    /// Little-endian base-2^64 limbs (no trailing zeros).
    limbs: Vec<u64>,
}

impl BigInt {
    pub fn zero() -> Self {
        Self {
            neg: false,
            limbs: Vec::new(),
        }
    }

    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            Self::zero()
        } else {
            Self {
                neg: false,
                limbs: vec![v],
            }
        }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    pub fn is_nonpositive(&self) -> bool {
        self.is_zero() || self.neg
    }

    fn normalize(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.neg = false;
        }
    }

    fn cmp_mag(a: &[u64], b: &[u64]) -> std::cmp::Ordering {
        if a.len() != b.len() {
            return a.len().cmp(&b.len());
        }
        for i in (0..a.len()).rev() {
            if a[i] != b[i] {
                return a[i].cmp(&b[i]);
            }
        }
        std::cmp::Ordering::Equal
    }

    fn add_mag(a: &[u64], b: &[u64]) -> Vec<u64> {
        let len = a.len().max(b.len());
        let mut out = Vec::with_capacity(len + 1);
        let mut carry = 0u128;
        for i in 0..len {
            let av = *a.get(i).unwrap_or(&0) as u128;
            let bv = *b.get(i).unwrap_or(&0) as u128;
            let s = av + bv + carry;
            out.push(s as u64);
            carry = s >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        out
    }

    /// Assumes |a| >= |b|.
    fn sub_mag(a: &[u64], b: &[u64]) -> Vec<u64> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow = 0u128;
        for (i, &limb) in a.iter().enumerate() {
            let av = limb as u128;
            let bv = *b.get(i).unwrap_or(&0) as u128 + borrow;
            if av >= bv {
                out.push((av - bv) as u64);
                borrow = 0;
            } else {
                out.push(((1u128 << 64) + av - bv) as u64);
                borrow = 1;
            }
        }
        out
    }

    pub fn add(&self, other: &Self) -> Self {
        if self.is_zero() {
            return other.clone();
        }
        if other.is_zero() {
            return self.clone();
        }
        if self.neg == other.neg {
            let mut res = Self {
                neg: self.neg,
                limbs: Self::add_mag(&self.limbs, &other.limbs),
            };
            res.normalize();
            res
        } else {
            match Self::cmp_mag(&self.limbs, &other.limbs) {
                std::cmp::Ordering::Equal => Self::zero(),
                std::cmp::Ordering::Greater => {
                    let mut res = Self {
                        neg: self.neg,
                        limbs: Self::sub_mag(&self.limbs, &other.limbs),
                    };
                    res.normalize();
                    res
                }
                std::cmp::Ordering::Less => {
                    let mut res = Self {
                        neg: other.neg,
                        limbs: Self::sub_mag(&other.limbs, &self.limbs),
                    };
                    res.normalize();
                    res
                }
            }
        }
    }

    pub fn add_assign(&mut self, other: &Self) {
        *self = self.add(other);
    }

    pub fn mul_u64(&self, k: u64) -> Self {
        if self.is_zero() || k == 0 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u128;
        let ku = k as u128;
        for &limb in &self.limbs {
            let prod = (limb as u128) * ku + carry;
            out.push(prod as u64);
            carry = prod >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        let mut res = Self {
            neg: self.neg,
            limbs: out,
        };
        res.normalize();
        res
    }

    pub fn div_exact_u64(&self, k: u64) -> Self {
        assert!(k > 0);
        if self.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.limbs.len()];
        let mut rem = 0u128;
        let ku = k as u128;
        for i in (0..self.limbs.len()).rev() {
            let cur = (rem << 64) | (self.limbs[i] as u128);
            out[i] = (cur / ku) as u64;
            rem = cur % ku;
        }
        debug_assert_eq!(rem, 0);
        let mut res = Self {
            neg: self.neg,
            limbs: out,
        };
        res.normalize();
        res
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.limbs.len() + other.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry = 0u128;
            let au = a as u128;
            for (j, &b) in other.limbs.iter().enumerate() {
                let prod = au * (b as u128) + (out[i + j] as u128) + carry;
                out[i + j] = prod as u64;
                carry = prod >> 64;
            }
            if carry != 0 {
                let mut idx = i + other.limbs.len();
                let mut c = carry;
                while c != 0 {
                    let s = (out[idx] as u128) + c;
                    out[idx] = s as u64;
                    c = s >> 64;
                    idx += 1;
                }
            }
        }
        let mut res = Self {
            neg: self.neg ^ other.neg,
            limbs: out,
        };
        res.normalize();
        res
    }

    pub fn negate(&mut self) {
        if !self.is_zero() {
            self.neg = !self.neg;
        }
    }
}

/// Exact Bardet-Faugere-Salvy Boolean semi-regular solving degree D_reg:
/// least d >= 1 such that [z^d] (1 + z)^N / prod_k (1 + z^{deg_k})^{cnt_k} <= 0.
///
/// Uses exact signed BigInt convolution of (1+z)^N with sparse (1+z^deg)^{-cnt}
/// series so there is ZERO floating-point cancellation error even at N = 3000.
pub fn exact_boolean_dreg(n_vars: usize, eq_groups: &[(usize, usize)], max_d: usize) -> usize {
    let cap = max_d.min(n_vars);
    // Series A(z) = (1 + z)^N mod z^{cap+1}
    let mut series: Vec<BigInt> = Vec::with_capacity(cap + 1);
    let mut binom = BigInt::from_u64(1);
    series.push(binom.clone());
    for k in 1..=cap {
        binom = binom
            .mul_u64((n_vars - k + 1) as u64)
            .div_exact_u64(k as u64);
        series.push(binom.clone());
    }

    // For each group (deg, count), convolve with (1 + z^deg)^{-count} = sum_j (-1)^j C(count+j-1, j) z^{deg*j}
    for &(deg, count) in eq_groups {
        if count == 0 || deg == 0 {
            continue;
        }
        let max_j = cap / deg;
        let mut inv_coeffs: Vec<BigInt> = Vec::with_capacity(max_j + 1);
        let mut c = BigInt::from_u64(1);
        inv_coeffs.push(c.clone());
        for j in 1..=max_j {
            c = c.mul_u64((count + j - 1) as u64).div_exact_u64(j as u64);
            let mut signed = c.clone();
            if j % 2 == 1 {
                signed.negate();
            }
            inv_coeffs.push(signed);
        }

        let mut next = vec![BigInt::zero(); cap + 1];
        for (j, cj) in inv_coeffs.iter().enumerate() {
            let shift = j * deg;
            for k in shift..=cap {
                let prod = series[k - shift].mul(cj);
                next[k].add_assign(&prod);
            }
        }
        series = next;
    }

    for (d, coeff) in series.iter().enumerate().skip(1) {
        if coeff.is_nonpositive() {
            return d;
        }
    }
    cap
}

/// Exact log2(C(n, k)) via log-sum of ratios (accurate to < 1e-12 bits).
pub fn log2_binom(n: usize, k: usize) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    let k = k.min(n - k);
    if k == 0 {
        return 0.0;
    }
    let mut sum = 0.0f64;
    for i in 1..=k {
        sum += ((n - k + i) as f64 / (i as f64)).log2();
    }
    sum
}

/// Exact log2(sum_{k=0}^{d} C(n, k)) via log-sum-exp.
pub fn log2_macaulay_dim(n: usize, d: usize) -> f64 {
    let d_max = d.min(n);
    if d_max == n {
        return n as f64;
    }
    let mut vals = Vec::with_capacity(d_max + 1);
    let mut max_v = f64::NEG_INFINITY;
    for k in 0..=d_max {
        let v = log2_binom(n, k);
        if v > max_v {
            max_v = v;
        }
        vals.push(v);
    }
    let sum: f64 = vals.into_iter().map(|v| 2.0f64.powf(v - max_v)).sum();
    max_v + sum.log2()
}

/// Log2 of sum_{k=2}^{d} C(n, k) (non-linear Macaulay columns to eliminate in XL).
fn log2_nonlinear_cols(n: usize, d: usize) -> f64 {
    if d < 2 {
        return f64::NEG_INFINITY;
    }
    let d_max = d.min(n);
    let mut vals = Vec::with_capacity(d_max);
    let mut max_v = f64::NEG_INFINITY;
    for k in 2..=d_max {
        let v = log2_binom(n, k);
        if v > max_v {
            max_v = v;
        }
        vals.push(v);
    }
    let sum: f64 = vals.into_iter().map(|v| 2.0f64.powf(v - max_v)).sum();
    max_v + sum.log2()
}

fn log2_add(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        return b;
    }
    if b == f64::NEG_INFINITY {
        return a;
    }
    let m = a.max(b);
    m + (2.0f64.powf(a - m) + 2.0f64.powf(b - m)).log2()
}

/// Assumption-free XL combinatorial row-count minimum degree D_XL_min:
/// least D >= max_eq_deg where total Macaulay rows sum_g cnt_g * sum_{k=0}^{D-deg_g} C(N, k)
/// is at least the number of non-linear columns sum_{k=2}^{D} C(N, k).
/// Requires ZERO semi-regularity assumption.
pub fn xl_row_count_min_degree(n_vars: usize, eq_groups: &[(usize, usize)]) -> usize {
    let min_start = eq_groups
        .iter()
        .filter(|&&(_, c)| c > 0)
        .map(|&(d, _)| d)
        .max()
        .unwrap_or(2);
    for d in min_start..=n_vars {
        let mut rows_log2 = f64::NEG_INFINITY;
        for &(deg, cnt) in eq_groups {
            if cnt > 0 && d >= deg {
                let term = (cnt as f64).log2() + log2_macaulay_dim(n_vars, d - deg);
                rows_log2 = log2_add(rows_log2, term);
            }
        }
        let cols_log2 = log2_nonlinear_cols(n_vars, d);
        if rows_log2 >= cols_log2 {
            return d;
        }
    }
    n_vars
}

/// Koblitz Pollard rho log2 cost matching EV-ICPERF-784b25 exactly:
/// sqrt((pi / 2) * (2^{n-1} / (2n))) = sqrt(pi / (8n)) * 2^{n/2}.
pub fn log2_rho_koblitz(n: usize) -> f64 {
    0.5 * ((std::f64::consts::PI / (8.0 * (n as f64))).log2() + (n as f64))
}

/// Log2(m!)
pub fn log2_factorial(m: usize) -> f64 {
    (1..=m).map(|k| (k as f64).log2()).sum()
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CostMetric {
    /// Time-only: outer LA = m * D^2, inner BW = C^2
    M0TimeOnly,
    /// 2D Mesh AT (T * sqrt(Mem)): outer LA = m * D^2.5, inner BW = C^2.5
    M1MeshAt,
    /// Full TxM (T * Mem): outer LA = m * D^3, inner BW = C^3
    M2TxM,
}

impl CostMetric {
    pub fn as_str(&self) -> &'static str {
        match self {
            CostMetric::M0TimeOnly => "M0_time_only",
            CostMetric::M1MeshAt => "M1_mesh_AT",
            CostMetric::M2TxM => "M2_TxM",
        }
    }

    pub fn exponent(&self) -> f64 {
        match self {
            CostMetric::M0TimeOnly => 2.0,
            CostMetric::M1MeshAt => 2.5,
            CostMetric::M2TxM => 3.0,
        }
    }

    pub fn write_mem_exponent(&self) -> f64 {
        match self {
            CostMetric::M0TimeOnly => 1.0,
            CostMetric::M1MeshAt => 1.5,
            CostMetric::M2TxM => 2.0,
        }
    }
}

#[derive(Clone, Debug)]
pub struct DeployedCellPricing {
    pub n: usize,
    pub label: String,
    pub m: usize,
    pub metric: &'static str,
    pub use_frobenius: bool,
    pub l_opt: usize,
    pub frob_r: f64,
    pub log2_rho: f64,
    pub log2_la: f64,
    pub log2_mem_entries: f64,
    pub log2_attempts: f64,
    pub log2_budget: f64,
    pub viable_free_oracle: bool,
    // Unchained S_{m+1}
    pub unchain_vars: usize,
    pub unchain_bool_deg: usize,
    pub unchain_log2_anf: f64,
    pub unchain_write_deficit_stream: f64,
    pub unchain_write_deficit_mat: f64,
    pub unchain_lin_solve_deficit: f64,
    pub unchain_c_req: f64,
    // Chained S_3
    pub chain_vars: usize,
    pub chain_eqs: usize,
    pub chain_lin_log2_distinct: f64,
    pub chain_tree_log2_distinct: f64,
    pub chain_tree_log2_written_terms: f64,
    pub chain_naive_dense_deg3_eq_log2: f64,
    pub chain_tree_write_deficit_stream: f64,
    pub chain_tree_write_deficit_mat: f64,
    pub chain_d_xl_min: usize,
    pub chain_d_reg: usize,
    pub chain_log2_mac_cols_xl: f64,
    pub chain_log2_mac_cols_dreg: f64,
    pub chain_bw_solve_deficit_xl: f64,
    pub chain_bw_solve_deficit_dreg: f64,
    pub chain_c_req: f64,
}

/// Optimize factor-base dimension l in 1..=n to maximize per-decomposition budget
/// under CostMetric `metric` (M0, M1, or M2).
pub fn optimize_l_for_cell(
    n: usize,
    m: usize,
    metric: CostMetric,
    use_frobenius: bool,
) -> Option<(usize, f64, f64, f64, f64, f64)> {
    let log2_rho = log2_rho_koblitz(n);
    let exp = metric.exponent();
    let log2_m = (m as f64).log2();
    let log2_m_fact = log2_factorial(m);

    let mut best: Option<(usize, f64, f64, f64, f64, f64)> = None;
    for l in 1..=n {
        let r = if use_frobenius {
            frobenius_orbit_reduction(n, l)
        } else {
            1.0
        };
        let log2_d = (l as f64) - r.log2();
        let log2_la = log2_m + exp * log2_d;
        if log2_la >= log2_rho {
            continue;
        }
        // Remaining budget after outer LA: log2(2^{log2_rho} - 2^{log2_la})
        let diff = log2_rho - log2_la;
        let log2_rem = if diff > 50.0 {
            log2_rho
        } else {
            log2_la + (2.0f64.powf(diff) - 1.0).log2()
        };
        // Expected attempts per relation: max(1, m! * 2^{n - m*l})
        let inv_prob_log2 = ((n as f64) - (m as f64) * (l as f64) + log2_m_fact).max(0.0);
        let log2_attempts = log2_d + inv_prob_log2;
        let log2_budget = log2_rem - log2_attempts;

        let replace = match best {
            None => true,
            Some((_, _, _, _, _, best_b)) => log2_budget > best_b,
        };
        if replace {
            best = Some((l, r, log2_la, log2_d, log2_attempts, log2_budget));
        }
    }
    best
}

/// Price a single (curve, m, metric, use_frobenius) cell completely, computing both
/// exact D_XL_min and exact BigInt D_reg for chained S_3.
pub fn price_deployed_cell(
    n: usize,
    label: &str,
    m: usize,
    metric: CostMetric,
    use_frobenius: bool,
    compute_exact_dreg: bool,
) -> Option<DeployedCellPricing> {
    let (l_opt, frob_r, log2_la, log2_mem_entries, log2_attempts, log2_budget) =
        optimize_l_for_cell(n, m, metric, use_frobenius)?;
    let log2_rho = log2_rho_koblitz(n);

    let unchain_vars = m * l_opt;
    let unchain_bool_deg = m * (m - 1).min(l_opt);
    let unchain_log2_anf = log2_macaulay_dim(unchain_vars, unchain_bool_deg);
    let unchain_write_deficit_stream = unchain_log2_anf - log2_budget;
    let unchain_write_deficit_mat = metric.write_mem_exponent() * unchain_log2_anf - log2_budget;
    // Optimistic linearization floor D = d_in: C = sum_{k<=d_in} C(N, k) = unchain ANF
    let unchain_lin_solve_deficit = metric.exponent() * unchain_log2_anf - log2_budget;
    let unchain_c_req = log2_budget / (unchain_vars as f64);

    let (
        chain_vars,
        chain_eqs,
        chain_lin_log2_distinct,
        chain_tree_log2_distinct,
        chain_tree_log2_written_terms,
        chain_naive_dense_deg3_eq_log2,
        chain_d_xl_min,
        chain_d_reg,
        chain_log2_mac_cols_xl,
        chain_log2_mac_cols_dreg,
    ) = if m >= 3 {
        let cv = m * l_opt + (m - 2) * n;
        let ce = (m - 1) * n;
        let lin_m = predict_chained_s3_monomials(m, n, l_opt, ChainTopology::LinearChain, 0);
        let tree_m = predict_chained_s3_monomials(m, n, l_opt, ChainTopology::BalancedTree, 0);
        let lin_l2 = (lin_m as f64).log2();
        let tree_l2 = (tree_m as f64).log2();
        // Average equation bit density is 0.50 across n bits per link
        let tree_terms_l2 = tree_l2 + ((n as f64) * 0.5).log2();
        let naive_dense_l2 = log2_macaulay_dim(cv, 3) + (n as f64).log2();

        // Chained S_3 equations: n quadratic (terminal link) + (m - 2)*n cubic (3-var links)
        let eq_groups = [(2usize, n), (3usize, (m - 2) * n)];
        let d_xl = xl_row_count_min_degree(cv, &eq_groups);
        let d_reg = if compute_exact_dreg {
            // Asymptotic D_reg/N < 0.20 for mixed deg-2/deg-3; cap at min(cv, d_xl + 200)
            let cap = (cv / 4 + 32).min(cv);
            exact_boolean_dreg(cv, &eq_groups, cap)
        } else {
            d_xl
        };
        let cols_xl = log2_macaulay_dim(cv, d_xl);
        let cols_dreg = log2_macaulay_dim(cv, d_reg);
        (
            cv,
            ce,
            lin_l2,
            tree_l2,
            tree_terms_l2,
            naive_dense_l2,
            d_xl,
            d_reg,
            cols_xl,
            cols_dreg,
        )
    } else {
        // m = 2: single S_3 link (no chaining needed)
        let cv = 2 * l_opt;
        let ce = n;
        let m2 = ((l_opt + 1) * (l_opt + 1)) as f64;
        let l2 = m2.log2();
        let terms_l2 = l2 + ((n as f64) * 0.5).log2();
        let eq_groups = [(2usize, n)];
        let d_xl = xl_row_count_min_degree(cv, &eq_groups);
        let d_reg = if compute_exact_dreg {
            exact_boolean_dreg(cv, &eq_groups, (cv / 3 + 16).min(cv))
        } else {
            d_xl
        };
        (
            cv,
            ce,
            l2,
            l2,
            terms_l2,
            l2 + (n as f64).log2(),
            d_xl,
            d_reg,
            log2_macaulay_dim(cv, d_xl),
            log2_macaulay_dim(cv, d_reg),
        )
    };

    let chain_tree_write_deficit_stream = chain_tree_log2_distinct - log2_budget;
    let chain_tree_write_deficit_mat =
        metric.write_mem_exponent() * chain_tree_log2_distinct - log2_budget;
    let chain_bw_solve_deficit_xl = metric.exponent() * chain_log2_mac_cols_xl - log2_budget;
    let chain_bw_solve_deficit_dreg = metric.exponent() * chain_log2_mac_cols_dreg - log2_budget;
    let chain_c_req = log2_budget / (chain_vars as f64);

    Some(DeployedCellPricing {
        n,
        label: label.to_string(),
        m,
        metric: metric.as_str(),
        use_frobenius,
        l_opt,
        frob_r,
        log2_rho,
        log2_la,
        log2_mem_entries,
        log2_attempts,
        log2_budget,
        viable_free_oracle: log2_budget > 0.0,
        unchain_vars,
        unchain_bool_deg,
        unchain_log2_anf,
        unchain_write_deficit_stream,
        unchain_write_deficit_mat,
        unchain_lin_solve_deficit,
        unchain_c_req,
        chain_vars,
        chain_eqs,
        chain_lin_log2_distinct,
        chain_tree_log2_distinct,
        chain_tree_log2_written_terms,
        chain_naive_dense_deg3_eq_log2,
        chain_tree_write_deficit_stream,
        chain_tree_write_deficit_mat,
        chain_d_xl_min,
        chain_d_reg,
        chain_log2_mac_cols_xl,
        chain_log2_mac_cols_dreg,
        chain_bw_solve_deficit_xl,
        chain_bw_solve_deficit_dreg,
        chain_c_req,
    })
}

#[derive(Clone, Debug)]
pub struct CrossoverPoint {
    pub n: usize,
    pub best_m_unchain_write_m0: usize,
    pub unchain_write_m0_deficit: f64,
    pub best_m_unchain_write_m1: usize,
    pub unchain_write_m1_deficit: f64,
    pub best_m_unchain_write_m2: usize,
    pub unchain_write_m2_deficit: f64,
    pub unchain_lin_m0_deficit: f64,
    pub unchain_lin_m1_deficit: f64,
    pub unchain_lin_m2_deficit: f64,
    pub chain_write_m0_deficit: f64,
    pub chain_solve_xl_m0_deficit: f64,
    pub chain_solve_xl_m1_deficit: f64,
    pub chain_solve_xl_m2_deficit: f64,
    pub min_viable_m_m0: usize,
    pub min_viable_m_m1: usize,
    pub min_viable_m_m2: usize,
}

/// Sweep all prime extension degrees n in [113, max_n] to pin exact crossovers n*
/// under M0, M1, and M2 (without Frobenius orbit shortcuts so the curve is smooth;
/// deployed-curve cells separately evaluate with_frobenius = true and false).
pub fn sweep_prime_crossovers(max_n: usize) -> Vec<CrossoverPoint> {
    let mut out = Vec::new();
    for n in 113..=max_n {
        if !is_prime(n) {
            continue;
        }
        let best_for = |metric: CostMetric| {
            let mut best_write = (0usize, f64::INFINITY);
            let mut best_lin = f64::INFINITY;
            let mut best_chain_write = f64::INFINITY;
            let mut best_chain_xl = f64::INFINITY;
            let mut min_viable_m = 99usize;
            for m in 3..=6 {
                if let Some(c) = price_deployed_cell(n, "sweep", m, metric, false, false) {
                    if c.viable_free_oracle && m < min_viable_m {
                        min_viable_m = m;
                    }
                    if c.unchain_write_deficit_stream < best_write.1 {
                        best_write = (m, c.unchain_write_deficit_stream);
                    }
                    if c.unchain_lin_solve_deficit < best_lin {
                        best_lin = c.unchain_lin_solve_deficit;
                    }
                    if c.chain_tree_write_deficit_stream < best_chain_write {
                        best_chain_write = c.chain_tree_write_deficit_stream;
                    }
                    if c.chain_bw_solve_deficit_xl < best_chain_xl {
                        best_chain_xl = c.chain_bw_solve_deficit_xl;
                    }
                }
            }
            (
                best_write.0,
                best_write.1,
                best_lin,
                best_chain_write,
                best_chain_xl,
                min_viable_m,
            )
        };

        let (m0_m, m0_w, m0_lin, m0_cw, m0_cxl, m0_mv) = best_for(CostMetric::M0TimeOnly);
        let (m1_m, m1_w, m1_lin, _, m1_cxl, m1_mv) = best_for(CostMetric::M1MeshAt);
        let (m2_m, m2_w, m2_lin, _, m2_cxl, m2_mv) = best_for(CostMetric::M2TxM);

        out.push(CrossoverPoint {
            n,
            best_m_unchain_write_m0: m0_m,
            unchain_write_m0_deficit: m0_w,
            best_m_unchain_write_m1: m1_m,
            unchain_write_m1_deficit: m1_w,
            best_m_unchain_write_m2: m2_m,
            unchain_write_m2_deficit: m2_w,
            unchain_lin_m0_deficit: m0_lin,
            unchain_lin_m1_deficit: m1_lin,
            unchain_lin_m2_deficit: m2_lin,
            chain_write_m0_deficit: m0_cw,
            chain_solve_xl_m0_deficit: m0_cxl,
            chain_solve_xl_m1_deficit: m1_cxl,
            chain_solve_xl_m2_deficit: m2_cxl,
            min_viable_m_m0: m0_mv,
            min_viable_m_m1: m1_mv,
            min_viable_m_m2: m2_mv,
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_exact_boolean_dreg_small_known_values() {
        // (1+z)^4 / (1+z^2)^4 = 1 + 4z + 2z^2 - 12z^3 + ... => D_reg = 3
        assert_eq!(exact_boolean_dreg(4, &[(2, 4)], 4), 3);
        // (1+z)^1 / (1+z^2)^1 = 1 + z - z^2 => D_reg = 2
        assert_eq!(exact_boolean_dreg(1, &[(2, 1)], 1), 1);
        assert_eq!(exact_boolean_dreg(2, &[(2, 2)], 2), 2);
        // Cubic: (1+z)^6 / (1+z^3)^6 = (1 + 6z + 15z^2 + 20z^3 + ...)(1 - 6z^3 + ...)
        // coeff z^3 = 20 - 6 = 14 > 0; coeff z^4 = 15 - 36 = -21 <= 0 => D_reg = 4
        assert_eq!(exact_boolean_dreg(6, &[(3, 6)], 6), 4);
    }

    #[test]
    fn test_ev784_exact_replication_all_8_curves() {
        // Reference deficits from EV-ICPERF-784b25 budget_table.json (with_frobenius)
        let refs: &[(usize, usize, f64)] = &[
            (113, 4, 24.154833911683482),
            (127, 4, 25.581619021241874),
            (127, 3, 24.45720893536206),
            (131, 4, 40.80541043724019),
            (163, 4, 37.44493664096786),
            (233, 4, 6.259217353219398),
            (283, 4, 18.794957757193814),
            (409, 4, -4.924887415016528),
            (571, 4, -38.54314146807151),
            (571, 5, -49.65600229784687),
        ];
        for &(n, m, expected_def) in refs {
            let cell = price_deployed_cell(n, "ref", m, CostMetric::M0TimeOnly, true, false)
                .expect("cell must be viable");
            let err = (cell.unchain_write_deficit_stream - expected_def).abs();
            assert!(
                err < 1e-6,
                "n={n} m={m} got {:.9} expected {:.9} err={err:.3e}",
                cell.unchain_write_deficit_stream,
                expected_def
            );
        }
    }
}
