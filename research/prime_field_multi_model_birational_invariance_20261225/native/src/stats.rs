//! Statistical pseudorandomness tests (Pearson |r|, 16x16 MI, 512-pt FWHT vs 200-perm null),
//! exact m=2 and m=3 small-coordinate relation-yield tests, OLS log-log scaling regression,
//! W=16 Pollard rho, and cold m=2 small-coordinate Index Calculus across all curve models.

use crate::fp::{mod_add, mod_inv, mod_mul, mod_sub, SplitMix64};
use crate::models::{
    EPoint, EdwardsCurve, HPoint, HessianCurve, MPoint, MontgomeryCurve, WPoint, WeierstrassCurve,
};
use std::collections::{HashMap, HashSet, VecDeque};

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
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
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let dof = (xs.len() as f64 - 2.0).max(1.0);
    let se_slope = ((sse / dof) / sxx.max(1e-18)).sqrt();
    let half = 1.96 * se_slope;
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_low: slope - half,
        ci95_high: slope + half,
    }
}

pub fn pearson_abs_r(vals: &[f64]) -> f64 {
    let n = vals.len() as f64;
    let mx = (n + 1.0) / 2.0;
    let my = vals.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for (i, &y) in vals.iter().enumerate() {
        let dx = (i as f64 + 1.0) - mx;
        let dy = y - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    let denom = (sxx * syy).sqrt();
    if denom <= 1e-18 {
        0.0
    } else {
        (sxy / denom).abs()
    }
}

pub fn mutual_info_16x16(vals: &[u64], p: u64, bins: usize) -> f64 {
    let n = vals.len();
    let mut counts = vec![0u32; bins * bins];
    let mut row_c = vec![0u32; bins];
    let mut col_c = vec![0u32; bins];
    for (i, &v) in vals.iter().enumerate() {
        let r = (i * bins) / n;
        let c = ((u128::from(v) * bins as u128) / u128::from(p)) as usize;
        let c = c.min(bins - 1);
        counts[r * bins + c] += 1;
        row_c[r] += 1;
        col_c[c] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0;
    for r in 0..bins {
        for c in 0..bins {
            let cnt = counts[r * bins + c];
            if cnt > 0 {
                let pxy = cnt as f64 / nf;
                let px = row_c[r] as f64 / nf;
                let py = col_c[c] as f64 / nf;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    mi
}

pub fn fwht_norm_peak(vals: &[u64], p: u64) -> f64 {
    let n = vals.len();
    debug_assert!(n.is_power_of_two());
    let pf = p as f64;
    let mut a: Vec<f64> = vals.iter().map(|&v| 2.0 * (v as f64) / pf - 1.0).collect();
    let mut h = 1usize;
    while h < n {
        let mut i = 0;
        while i < n {
            for j in i..(i + h) {
                let x = a[j];
                let y = a[j + h];
                a[j] = x + y;
                a[j + h] = x - y;
            }
            i += 2 * h;
        }
        h *= 2;
    }
    let scale = (n as f64).sqrt();
    let mut peak = 0.0f64;
    for &v in &a[1..] {
        let mag = v.abs() / scale;
        if mag > peak {
            peak = mag;
        }
    }
    peak
}

#[derive(Clone, Copy, Debug)]
pub struct PseudoMetrics {
    pub z_pearson: f64,
    pub z_mi: f64,
    pub z_fwht: f64,
}

pub fn pseudorandom_perm_battery(
    coords: &[u64],
    p: u64,
    bins: usize,
    n_perm: usize,
    rng: &mut SplitMix64,
) -> PseudoMetrics {
    let fvals: Vec<f64> = coords.iter().map(|&v| v as f64).collect();
    let obs_p = pearson_abs_r(&fvals);
    let obs_m = mutual_info_16x16(coords, p, bins);
    let obs_f = fwht_norm_peak(coords, p);

    let mut perm = coords.to_vec();
    let mut ps = Vec::with_capacity(n_perm);
    let mut ms = Vec::with_capacity(n_perm);
    let mut fs = Vec::with_capacity(n_perm);
    for _ in 0..n_perm {
        rng.shuffle(&mut perm);
        let fp: Vec<f64> = perm.iter().map(|&v| v as f64).collect();
        ps.push(pearson_abs_r(&fp));
        ms.push(mutual_info_16x16(&perm, p, bins));
        fs.push(fwht_norm_peak(&perm, p));
    }
    let z_score = |obs: f64, arr: &[f64]| -> f64 {
        let mean = arr.iter().sum::<f64>() / (arr.len() as f64);
        let var = arr.iter().map(|&v| (v - mean) * (v - mean)).sum::<f64>() / ((arr.len() - 1) as f64);
        let sd = var.sqrt().max(1e-12);
        (obs - mean) / sd
    };
    PseudoMetrics {
        z_pearson: z_score(obs_p, &ps),
        z_mi: z_score(obs_m, &ms),
        z_fwht: z_score(obs_f, &fs),
    }
}

/// Evaluate exact m=2 and m=3 relation yield on subgroup scalars {1..r-1} given
/// coordinate values `coord_by_scalar[k]` for k = 1..r-1 (length r, index 0 unused).
/// Because scalar addition mod r is an exact isomorphism to G_r, computing P_i + P_j = Q
/// via scalar indices (i + j) mod r is 100% exact and instant!
pub struct RelationYieldResult {
    pub m2_small_rate: f64,
    pub m2_rand_rate: f64,
    pub m2_z: f64,
    pub m3_small_rate: f64,
    pub m3_rand_rate: f64,
    pub m3_z: f64,
}

fn eval_m2_hits(fb: &[u64], targets: &[u64], r: u64) -> usize {
    let mut sums = HashSet::with_capacity(fb.len() * fb.len() / 2 + 16);
    for i in 0..fb.len() {
        for j in i..fb.len() {
            sums.insert((fb[i] + fb[j]) % r);
        }
    }
    targets.iter().filter(|&&q| sums.contains(&q)).count()
}

fn eval_m3_hits(fb: &[u64], targets: &[u64], r: u64) -> usize {
    let mut pair_sums = HashSet::with_capacity(fb.len() * fb.len() / 2 + 16);
    for i in 0..fb.len() {
        for j in i..fb.len() {
            pair_sums.insert((fb[i] + fb[j]) % r);
        }
    }
    let mut hits = 0usize;
    for &q in targets {
        let mut found = false;
        for &b in fb {
            let need = if q >= b { q - b } else { r + q - b };
            if pair_sums.contains(&need) {
                found = true;
                break;
            }
        }
        if found {
            hits += 1;
        }
    }
    hits
}

pub struct RelYieldConfig {
    pub r: u64,
    pub neg_invariant: bool,
    pub b2_size: usize,
    pub b3_size: usize,
    pub rand_trials: usize,
}

pub fn eval_relation_yield(
    coord_by_scalar: &[u64],
    cfg: &RelYieldConfig,
    targets: &[u64],
    rng: &mut SplitMix64,
) -> RelationYieldResult {
    let r = cfg.r;
    let neg_invariant = cfg.neg_invariant;
    let b2_size = cfg.b2_size;
    let b3_size = cfg.b3_size;
    let rand_trials = cfg.rand_trials;
    let rm1 = (r - 1) as usize;
    let b2_sz = b2_size.min(rm1 - 2).max(6);
    let b3_sz = b3_size.min(rm1 - 2).max(6);

    // Build sorted scalar list by coordinate value
    let mut small_fb2: Vec<u64>;
    let mut small_fb3: Vec<u64>;
    if neg_invariant {
        let half = ((r - 1) / 2) as usize;
        let mut pairs: Vec<(u64, u64)> = (1..=half)
            .map(|k| (coord_by_scalar[k], k as u64))
            .collect();
        pairs.sort_unstable();
        let take2 = (b2_sz / 2).min(half).max(3);
        let take3 = (b3_sz / 2).min(half).max(3);
        small_fb2 = Vec::with_capacity(take2 * 2);
        for &(_, k) in &pairs[..take2] {
            small_fb2.push(k);
            small_fb2.push(r - k);
        }
        small_fb3 = Vec::with_capacity(take3 * 2);
        for &(_, k) in &pairs[..take3] {
            small_fb3.push(k);
            small_fb3.push(r - k);
        }
    } else {
        let mut items: Vec<(u64, u64)> = (1..r)
            .map(|k| (coord_by_scalar[k as usize], k))
            .collect();
        items.sort_unstable();
        small_fb2 = items[..b2_sz].iter().map(|&(_, k)| k).collect();
        small_fb3 = items[..b3_sz].iter().map(|&(_, k)| k).collect();
    }

    let m2_small_hits = eval_m2_hits(&small_fb2, targets, r);
    let m3_small_hits = eval_m3_hits(&small_fb3, targets, r);

    let mut m2_rand_rates = Vec::with_capacity(rand_trials);
    let mut m3_rand_rates = Vec::with_capacity(rand_trials);
    let nt = targets.len() as f64;
    let half = ((r - 1) / 2) as usize;

    for _ in 0..rand_trials {
        let (rfb2, rfb3) = if neg_invariant {
            let mut pool: Vec<u64> = (1..=(half as u64)).collect();
            rng.shuffle(&mut pool);
            let t2 = small_fb2.len() / 2;
            let mut f2 = Vec::with_capacity(small_fb2.len());
            for &k in &pool[..t2] {
                f2.push(k);
                f2.push(r - k);
            }
            rng.shuffle(&mut pool);
            let t3 = small_fb3.len() / 2;
            let mut f3 = Vec::with_capacity(small_fb3.len());
            for &k in &pool[..t3] {
                f3.push(k);
                f3.push(r - k);
            }
            (f2, f3)
        } else {
            let mut pool: Vec<u64> = (1..r).collect();
            rng.shuffle(&mut pool);
            let f2 = pool[..small_fb2.len()].to_vec();
            rng.shuffle(&mut pool);
            let f3 = pool[..small_fb3.len()].to_vec();
            (f2, f3)
        };
        m2_rand_rates.push(eval_m2_hits(&rfb2, targets, r) as f64 / nt);
        m3_rand_rates.push(eval_m3_hits(&rfb3, targets, r) as f64 / nt);
    }

    let compute_z = |obs_hits: usize, rand_rates: &[f64]| -> (f64, f64, f64) {
        let p_obs = obs_hits as f64 / nt;
        let p_rand = rand_rates.iter().sum::<f64>() / (rand_rates.len() as f64);
        // Combined variance: between-FB variance (empirical) + binomial sampling variance
        let emp_var = if rand_rates.len() > 1 {
            rand_rates
                .iter()
                .map(|&v| (v - p_rand) * (v - p_rand))
                .sum::<f64>()
                / ((rand_rates.len() - 1) as f64)
        } else {
            0.0
        };
        let binom_var = p_rand * (1.0 - p_rand) / nt;
        let se = (emp_var * (1.0 + 1.0 / (rand_rates.len() as f64)) + binom_var).sqrt().max(1e-9);
        (p_obs, p_rand, (p_obs - p_rand) / se)
    };

    let (m2_s, m2_r, m2_z) = compute_z(m2_small_hits, &m2_rand_rates);
    let (m3_s, m3_r, m3_z) = compute_z(m3_small_hits, &m3_rand_rates);
    RelationYieldResult {
        m2_small_rate: m2_s,
        m2_rand_rate: m2_r,
        m2_z,
        m3_small_rate: m3_s,
        m3_rand_rate: m3_r,
        m3_z,
    }
}

// ---------------------------------------------------------------------------
// Generic W=16 Pollard rho across ANY algebraic curve model
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
pub struct SolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub group_ops: u64,
}

pub trait CurveModelGroup {
    type Point: Copy + Eq + std::hash::Hash;
    fn identity(&self) -> Self::Point;
    fn add(&self, p1: Self::Point, p2: Self::Point) -> Self::Point;
    fn coord_hash(&self, pt: Self::Point) -> u64;
    fn mul(&self, pt: Self::Point, mut k: u64) -> Self::Point {
        let mut acc = self.identity();
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }
}

impl CurveModelGroup for WeierstrassCurve {
    type Point = WPoint;
    fn identity(&self) -> WPoint {
        WPoint::Inf
    }
    fn add(&self, p1: WPoint, p2: WPoint) -> WPoint {
        WeierstrassCurve::add(self, p1, p2)
    }
    fn coord_hash(&self, pt: WPoint) -> u64 {
        match pt {
            WPoint::Inf => 0,
            WPoint::Aff(x, y) => x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ y,
        }
    }
}

impl CurveModelGroup for MontgomeryCurve {
    type Point = MPoint;
    fn identity(&self) -> MPoint {
        MPoint::Inf
    }
    fn add(&self, p1: MPoint, p2: MPoint) -> MPoint {
        MontgomeryCurve::add(self, p1, p2)
    }
    fn coord_hash(&self, pt: MPoint) -> u64 {
        match pt {
            MPoint::Inf => 0,
            MPoint::Aff(u, v) => u.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ v,
        }
    }
}

impl CurveModelGroup for EdwardsCurve {
    type Point = EPoint;
    fn identity(&self) -> EPoint {
        EdwardsCurve::identity()
    }
    fn add(&self, p1: EPoint, p2: EPoint) -> EPoint {
        EdwardsCurve::add(self, p1, p2)
    }
    fn coord_hash(&self, pt: EPoint) -> u64 {
        pt.x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ pt.y
    }
}

impl CurveModelGroup for HessianCurve {
    type Point = HPoint;
    fn identity(&self) -> HPoint {
        HessianCurve::identity(self)
    }
    fn add(&self, p1: HPoint, p2: HPoint) -> HPoint {
        HessianCurve::add(self, p1, p2)
    }
    fn coord_hash(&self, pt: HPoint) -> u64 {
        pt.x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ pt.y
    }
}

/// W=16 additive Pollard rho (Floyd cycle detection) on any curve model.
pub fn pollard_rho_w16<C: CurveModelGroup>(
    curve: &C,
    g: C::Point,
    q: C::Point,
    r: u64,
    rng: &mut SplitMix64,
) -> SolveResult {
    const W: usize = 16;
    let mut total_ops = 0u64;
    for _attempt in 0..64 {
        let mut step_pts = [curve.identity(); W];
        let mut step_a = [0u64; W];
        let mut step_b = [0u64; W];
        for i in 0..W {
            let ai = 1 + rng.gen_range(r - 1);
            let bi = 1 + rng.gen_range(r - 1);
            step_a[i] = ai;
            step_b[i] = bi;
            step_pts[i] = curve.add(curve.mul(g, ai), curve.mul(q, bi));
        }
        let step = |pt: C::Point, a: u64, b: u64, ops: &mut u64| -> (C::Point, u64, u64) {
            let idx = (curve.coord_hash(pt) as usize) & (W - 1);
            *ops += 1;
            (
                curve.add(pt, step_pts[idx]),
                mod_add(a, step_a[idx], r),
                mod_add(b, step_b[idx], r),
            )
        };
        let a0 = 1 + rng.gen_range(r - 1);
        let b0 = 1 + rng.gen_range(r - 1);
        let p0 = curve.add(curve.mul(g, a0), curve.mul(q, b0));

        let (mut tx, mut ta, mut tb) = (p0, a0, b0);
        let (mut hx, mut ha, mut hb) = (p0, a0, b0);
        let max_steps = (r as f64).sqrt() as u64 * 20 + 256;
        for _ in 0..max_steps {
            (tx, ta, tb) = step(tx, ta, tb, &mut total_ops);
            (hx, ha, hb) = step(hx, ha, hb, &mut total_ops);
            (hx, ha, hb) = step(hx, ha, hb, &mut total_ops);
            if tx == hx {
                let db = mod_sub(tb, hb, r);
                if db != 0 {
                    let da = mod_sub(ha, ta, r);
                    let k_rec = mod_mul(da, mod_inv(db, r).expect("r prime"), r);
                    let verified = curve.mul(g, k_rec) == q;
                    return SolveResult {
                        k_rec,
                        verified,
                        group_ops: total_ops,
                    };
                }
                break;
            }
        }
    }
    SolveResult {
        k_rec: 0,
        verified: false,
        group_ops: total_ops,
    }
}

/// Cold m=2 small-coordinate Index Calculus solver in any curve model:
/// 1. Given the small-coordinate factor base `fb` (points ONLY, NO discrete logs known!),
/// 2. Build the exact B + B sum table (`|B|*(|B|+1)/2` group additions),
/// 3. Walk random combinations R = [a]G + [b]Q to collect 2-sparse relations
///    `P_u + P_v = [a]G + [b]Q` (edges in the signed factor-base graph),
/// 4. Solve the signed cycle linear system over F_r via exact BFS parity-cycle elimination,
/// 5. Verify `[k_rec]G == Q`.
pub fn cold_ic_m2<C: CurveModelGroup>(
    curve: &C,
    g: C::Point,
    q: C::Point,
    r: u64,
    fb: &[C::Point],
    rng: &mut SplitMix64,
) -> SolveResult {
    let mut ops = 0u64;
    let m = fb.len();
    let mut sum_table: HashMap<C::Point, (usize, usize)> = HashMap::with_capacity(m * m / 2 + 16);
    for i in 0..m {
        for j in i..m {
            let s = curve.add(fb[i], fb[j]);
            ops += 1;
            sum_table.entry(s).or_insert((i, j));
        }
    }

    // Signed relation graph: edge (u, v, a, b) means P_u + P_v = a*G + b*Q.
    // Maintain adjacency list and check for resolving cycles whenever a new edge is added.
    let mut adj: Vec<Vec<(usize, u64, u64)>> = vec![Vec::new(); m];

    // Helper: BFS from `u` to find path to `v` of parity 0 (even) or 1 (odd)
    // A path v0 - v1 - ... - vL with alternating signs gives:
    //   if L is odd:  P_{v0} + P_{vL} = sum_{j=0}^{L-1} (-1)^j (a_j*G + b_j*Q)
    //   if L is even: P_{v0} - P_{vL} = sum_{j=0}^{L-1} (-1)^j (a_j*G + b_j*Q)
    // Combined with edge P_u + P_v = a*G + b*Q:
    //   If we find an ODD-length path from u to v (L odd), then P_u + P_v = alpha*G + beta*Q,
    //   subtracting the new edge gives 0 = (a - alpha)*G + (b - beta)*Q!
    //   If we have an EVEN-length path from u to v (L even), then P_u - P_v = alpha*G + beta*Q,
    //   so adding the edge gives 2*P_u = (a + alpha)*G + (b + beta)*Q (stored as self-loop info)!
    let mut known_2p: Vec<Option<(u64, u64)>> = vec![None; m];

    // Walk with a random additive step table (W=16) so each step is 1 group op!
    let mut step_pts = Vec::with_capacity(16);
    let mut step_a = Vec::with_capacity(16);
    let mut step_b = Vec::with_capacity(16);
    for _ in 0..16 {
        let ai = 1 + rng.gen_range(r - 1);
        let bi = 1 + rng.gen_range(r - 1);
        step_a.push(ai);
        step_b.push(bi);
        step_pts.push(curve.add(curve.mul(g, ai), curve.mul(q, bi)));
    }
    let mut cur_a = 1 + rng.gen_range(r - 1);
    let mut cur_b = 1 + rng.gen_range(r - 1);
    let mut cur_p = curve.add(curve.mul(g, cur_a), curve.mul(q, cur_b));

    let try_eliminate = |a_diff: u64, b_diff: u64| -> Option<u64> {
        if b_diff == 0 {
            return None;
        }
        // a_diff*G + b_diff*Q = 0 => k = -a_diff / b_diff mod r
        let neg_a = if a_diff == 0 { 0 } else { r - a_diff };
        Some(mod_mul(neg_a, mod_inv(b_diff, r).expect("r prime"), r))
    };

    let max_trials = r * 4 + 4096;
    for _ in 0..max_trials {
        let idx = (rng.next_u64() as usize) & 15;
        cur_p = curve.add(cur_p, step_pts[idx]);
        cur_a = mod_add(cur_a, step_a[idx], r);
        cur_b = mod_add(cur_b, step_b[idx], r);
        ops += 1;

        if let Some(&(u, v)) = sum_table.get(&cur_p) {
            let a = cur_a;
            let b = cur_b;
            // Self-edge u == v gives 2*P_u = a*G + b*Q directly!
            if u == v {
                if let Some((a0, b0)) = known_2p[u] {
                    if let Some(k_rec) = try_eliminate(mod_sub(a, a0, r), mod_sub(b, b0, r)) {
                        let verified = curve.mul(g, k_rec) == q;
                        if verified {
                            return SolveResult {
                                k_rec,
                                verified,
                                group_ops: ops,
                            };
                        }
                    }
                } else {
                    known_2p[u] = Some((a, b));
                }
            }
            // BFS over (node, parity) from (u, 0):
            // state (w, 0) means P_u - P_w = da*G + db*Q
            // state (w, 1) means P_u + P_w = da*G + db*Q
            let mut visited: Vec<[Option<(u64, u64)>; 2]> = vec![[None, None]; m];
            let mut queue = VecDeque::new();
            visited[u][0] = Some((0, 0));
            queue.push_back((u, 0usize, 0u64, 0u64));
            while let Some((w, par, da, db)) = queue.pop_front() {
                // Check if we can resolve against known_2p[w]
                if let Some((a2, b2)) = known_2p[w] {
                    // 2*P_w = a2*G + b2*Q.
                    // If par==0: P_u - P_w = da*G+db*Q => 2*P_u = (2*da+a2)*G + (2*db+b2)*Q
                    // If par==1: P_u + P_w = da*G+db*Q => 2*P_u = (2*da-a2)*G + (2*db-b2)*Q
                    let (au, bu) = if par == 0 {
                        (
                            mod_add(mod_add(da, da, r), a2, r),
                            mod_add(mod_add(db, db, r), b2, r),
                        )
                    } else {
                        (
                            mod_sub(mod_add(da, da, r), a2, r),
                            mod_sub(mod_add(db, db, r), b2, r),
                        )
                    };
                    if let Some((a0, b0)) = known_2p[u] {
                        if let Some(k_rec) =
                            try_eliminate(mod_sub(au, a0, r), mod_sub(bu, b0, r))
                        {
                            let verified = curve.mul(g, k_rec) == q;
                            if verified {
                                return SolveResult {
                                    k_rec,
                                    verified,
                                    group_ops: ops,
                                };
                            }
                        }
                    } else {
                        known_2p[u] = Some((au, bu));
                    }
                }
                for &(nxt, ea, eb) in &adj[w] {
                    // Edge: P_w + P_nxt = ea*G + eb*Q
                    // If par == 0: P_u - P_w = da, add edge => P_u + P_nxt = (da+ea, db+eb) [par=1]
                    // If par == 1: P_u + P_w = da, sub edge => P_u - P_nxt = (da-ea, db-eb) [par=0]
                    let (npar, nda, ndb) = if par == 0 {
                        (1, mod_add(da, ea, r), mod_add(db, eb, r))
                    } else {
                        (0, mod_sub(da, ea, r), mod_sub(db, eb, r))
                    };
                    if visited[nxt][npar].is_none() {
                        visited[nxt][npar] = Some((nda, ndb));
                        queue.push_back((nxt, npar, nda, ndb));
                    }
                }
            }
            // Check if (v, 1) was reached: P_u + P_v = da*G + db*Q vs new edge P_u + P_v = a*G + b*Q!
            if let Some((da, db)) = visited[v][1] {
                if let Some(k_rec) = try_eliminate(mod_sub(a, da, r), mod_sub(b, db, r)) {
                    let verified = curve.mul(g, k_rec) == q;
                    if verified {
                        return SolveResult {
                            k_rec,
                            verified,
                            group_ops: ops,
                        };
                    }
                }
            }
            // Check if (v, 0) was reached: P_u - P_v = da*G + db*Q; add edge => 2*P_u = (a+da, b+db)
            if let Some((da, db)) = visited[v][0] {
                let au = mod_add(a, da, r);
                let bu = mod_add(b, db, r);
                if let Some((a0, b0)) = known_2p[u] {
                    if let Some(k_rec) = try_eliminate(mod_sub(au, a0, r), mod_sub(bu, b0, r)) {
                        let verified = curve.mul(g, k_rec) == q;
                        if verified {
                            return SolveResult {
                                k_rec,
                                verified,
                                group_ops: ops,
                            };
                        }
                    }
                } else {
                    known_2p[u] = Some((au, bu));
                }
            }
            if u != v {
                adj[u].push((v, a, b));
                adj[v].push((u, a, b));
            }
        }
    }
    SolveResult {
        k_rec: 0,
        verified: false,
        group_ops: ops,
    }
}
