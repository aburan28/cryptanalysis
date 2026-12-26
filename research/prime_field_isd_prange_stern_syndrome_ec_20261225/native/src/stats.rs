#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub r2: f64,
    pub ops30: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0 => 0.0,
        1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11 => 2.201,
        12 => 2.179,
        13..=15 => 2.145,
        16..=20 => 2.093,
        21..=30 => 2.048,
        _ => 1.96,
    }
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 2);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let resid = y - (intercept + slope * x);
        sse += resid * resid;
    }
    let r2 = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let se_slope = if n > 2 && sxx > 0.0 {
        ((sse / (n - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let margin = t_crit_95(n.saturating_sub(2)) * se_slope;
    let ops30 = 2.0_f64.powf(intercept + 30.0 * slope);
    OlsFit {
        slope,
        intercept,
        ci95_low: slope - margin,
        ci95_high: slope + margin,
        r2,
        ops30,
        n,
    }
}

pub fn choose_u128(n: u32, k: u32) -> u128 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut acc: u128 = 1;
    for i in 1..=k {
        acc = acc * (n - k + i) as u128 / i as u128;
    }
    acc
}

/// Simple zero-dep big unsigned integer (base 10^9 limbs) for exact secp256k1 binomials.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigDec {
    limbs: Vec<u32>,
}

const BASE: u64 = 1_000_000_000;

impl BigDec {
    pub fn from_u64(mut v: u64) -> Self {
        if v == 0 {
            return Self { limbs: vec![0] };
        }
        let mut limbs = Vec::new();
        while v > 0 {
            limbs.push((v % BASE) as u32);
            v /= BASE;
        }
        Self { limbs }
    }

    pub fn mul_u64(&mut self, rhs: u64) {
        let mut carry: u64 = 0;
        for limb in &mut self.limbs {
            let prod = (*limb as u64) * rhs + carry;
            *limb = (prod % BASE) as u32;
            carry = prod / BASE;
        }
        while carry > 0 {
            self.limbs.push((carry % BASE) as u32);
            carry /= BASE;
        }
        self.trim();
    }

    pub fn div_exact_u64(&mut self, rhs: u64) {
        assert!(rhs > 0);
        let mut rem: u64 = 0;
        for limb in self.limbs.iter_mut().rev() {
            let cur = rem * BASE + (*limb as u64);
            *limb = (cur / rhs) as u32;
            rem = cur % rhs;
        }
        assert_eq!(rem, 0, "BigDec division was not exact");
        self.trim();
    }

    fn trim(&mut self) {
        while self.limbs.len() > 1 && *self.limbs.last().unwrap() == 0 {
            self.limbs.pop();
        }
    }

    pub fn to_decimal(&self) -> String {
        let mut out = String::new();
        for (idx, &limb) in self.limbs.iter().rev().enumerate() {
            if idx == 0 {
                out.push_str(&format!("{limb}"));
            } else {
                out.push_str(&format!("{limb:09}"));
            }
        }
        out
    }

    pub fn to_f64(&self) -> f64 {
        let mut acc = 0.0_f64;
        for &limb in self.limbs.iter().rev() {
            acc = acc * (BASE as f64) + (limb as f64);
        }
        acc
    }

    pub fn log2(&self) -> f64 {
        self.to_f64().log2()
    }
}

pub fn choose_bigdec(n: u64, k: u64) -> BigDec {
    if k > n {
        return BigDec::from_u64(0);
    }
    let k = k.min(n - k);
    let mut acc = BigDec::from_u64(1);
    for i in 1..=k {
        acc.mul_u64(n - k + i);
        acc.div_exact_u64(i);
    }
    acc
}

/// Exact ROC AUC for continuous scores (e.g. x(Q)/p) predicting binary labels.
pub fn roc_auc(scores: &[f64], labels: &[bool]) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let n_pos = labels.iter().filter(|&&l| l).count() as f64;
    let n_neg = labels.len() as f64 - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for item in &pairs[i..j] {
            if item.1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0;
    u / (n_pos * n_neg)
}

/// Miller-Madow bias-corrected mutual information (in bits) between binned scores and binary label.
pub fn mi_bc_bits(scores: &[f64], labels: &[bool], num_bins: usize) -> (f64, f64) {
    assert_eq!(scores.len(), labels.len());
    let n = scores.len();
    if n == 0 || num_bins < 2 {
        return (0.0, 0.0);
    }
    let mut counts = vec![[0usize; 2]; num_bins];
    let mut col_totals = [0usize; 2];
    for (&s, &l) in scores.iter().zip(labels.iter()) {
        let b = ((s * num_bins as f64).floor() as isize).clamp(0, (num_bins - 1) as isize) as usize;
        let c = usize::from(l);
        counts[b][c] += 1;
        col_totals[c] += 1;
    }
    let nf = n as f64;
    let mut mi_raw = 0.0_f64;
    let mut nonempty_bins = 0usize;
    let mut nonempty_joint = 0usize;
    for row in &counts {
        let r_tot = row[0] + row[1];
        if r_tot > 0 {
            nonempty_bins += 1;
        }
        for (c, &cnt) in row.iter().enumerate() {
            if cnt > 0 {
                nonempty_joint += 1;
                let p_xy = cnt as f64 / nf;
                let p_x = r_tot as f64 / nf;
                let p_y = col_totals[c] as f64 / nf;
                mi_raw += p_xy * (p_xy / (p_x * p_y)).log2();
            }
        }
    }
    let nonempty_y = col_totals.iter().filter(|&&c| c > 0).count();
    // Miller-Madow correction in bits: (|X_obs| - 1)(|Y_obs| - 1) / (2 * N * ln 2)
    let df_mm = nonempty_joint
        .saturating_sub(nonempty_bins)
        .saturating_sub(nonempty_y)
        .saturating_add(1);
    let bias = (df_mm as f64) / (2.0 * nf * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - bias).max(0.0);
    (mi_raw, mi_bc)
}
