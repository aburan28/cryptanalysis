use std::collections::BTreeMap;

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn gen_range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        assert!(lo <= hi);
        let span = hi - lo;
        if span == u64::MAX {
            self.next_u64()
        } else {
            lo + self.gen_range(span + 1)
        }
    }
}

/// Minimal zero-dependency parser for named integer seeds in SEEDS.json.
pub fn parse_seed_streams(json_text: &str) -> BTreeMap<String, u64> {
    let mut map = BTreeMap::new();
    for line in json_text.lines() {
        let trimmed = line.trim().trim_end_matches(',');
        if let Some((k_part, v_part)) = trimmed.split_once(':') {
            let k = k_part.trim().trim_matches('"');
            let v_str = v_part.trim();
            if let Ok(v) = v_str.parse::<u64>() {
                map.insert(k.to_string(), v);
            }
        }
    }
    map
}

pub fn get_seed(streams: &BTreeMap<String, u64>, key: &str, default_val: u64) -> u64 {
    streams.get(key).copied().unwrap_or(default_val)
}

/// Compute ordinary least squares slope, intercept, and 95% CI half-width for (x_i, y_i).
#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub slope_ci95_lo: f64,
    pub slope_ci95_hi: f64,
    pub r2: f64,
    pub n: usize,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    if n < 2 {
        return OlsFit {
            slope: 0.0,
            intercept: 0.0,
            slope_ci95_lo: 0.0,
            slope_ci95_hi: 0.0,
            r2: 0.0,
            n,
        };
    }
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
    if sxx == 0.0 {
        return OlsFit {
            slope: 0.0,
            intercept: my,
            slope_ci95_lo: 0.0,
            slope_ci95_hi: 0.0,
            r2: 0.0,
            n,
        };
    }
    let slope = sxy / sxx;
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
    let se_slope = if n > 2 {
        (sse / ((n - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let t_mult = 1.96;
    OlsFit {
        slope,
        intercept,
        slope_ci95_lo: slope - t_mult * se_slope,
        slope_ci95_hi: slope + t_mult * se_slope,
        r2,
        n,
    }
}

/// Binary predictor metrics against binary ground-truth labels.
#[derive(Clone, Debug)]
pub struct BinaryPredStats {
    pub total: usize,
    pub accuracy: f64,
    pub auc: f64,
    pub mi_bc_bits: f64,
    pub z_score: f64,
}

pub fn eval_binary_predictor(preds: &[u8], labels: &[u8]) -> BinaryPredStats {
    assert_eq!(preds.len(), labels.len());
    let n = preds.len();
    let mut counts = [[0usize; 2]; 2]; // [pred][label]
    for (&pr, &lb) in preds.iter().zip(labels.iter()) {
        counts[(pr & 1) as usize][(lb & 1) as usize] += 1;
    }
    let correct = counts[0][0] + counts[1][1];
    let nf = n as f64;
    let accuracy = correct as f64 / nf;
    let pos = (counts[0][1] + counts[1][1]) as f64;
    let neg = (counts[0][0] + counts[1][0]) as f64;
    let tpr = if pos > 0.0 {
        counts[1][1] as f64 / pos
    } else {
        0.5
    };
    let tnr = if neg > 0.0 {
        counts[0][0] as f64 / neg
    } else {
        0.5
    };
    let auc = 0.5 * (tpr + tnr);

    let mut mi_raw = 0.0;
    for (p_idx, row) in counts.iter().enumerate() {
        let p_pred = (row[0] + row[1]) as f64 / nf;
        for (l_idx, &c) in row.iter().enumerate() {
            if c == 0 {
                continue;
            }
            let p_joint = c as f64 / nf;
            let p_label = (counts[0][l_idx] + counts[1][l_idx]) as f64 / nf;
            let _ = p_idx;
            mi_raw += p_joint * (p_joint / (p_pred * p_label)).log2();
        }
    }
    // Miller-Madow bias correction for 2x2 contingency table: (2-1)(2-1)/(2*n*ln 2)
    let mm_bias = 1.0 / (2.0 * nf * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - mm_bias).max(0.0);
    let z_score = (accuracy - 0.5) / (0.25 / nf).sqrt();

    BinaryPredStats {
        total: n,
        accuracy,
        auc,
        mi_bc_bits: mi_bc,
        z_score,
    }
}
