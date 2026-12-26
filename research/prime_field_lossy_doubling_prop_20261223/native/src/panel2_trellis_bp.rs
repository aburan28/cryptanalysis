//! Panel 2:
//! - Panel 2a: Forward-backward HMM trellis belief propagation over the `16 x 16` lossy transition
//!   matrices `(M_0, M_1)` along the `b`-bit double-and-add chain `S_0 = G -> ... -> S_b = [2^b]G + Q`
//!   given public endpoints `(G, Q)` only (`256` scalars/stream x `2` streams x `5` curves = `2,560`
//!   scalars, `51,200` bit predictions), measuring posterior bit accuracy, probability bias
//!   `E[Pr_BP[k_i == true]] - 0.50`, and binomial `z`-score vs `0.5000`.
//! - Panel 2b: Cold blind ECDLP cost (`ops30 = mul + sqr + 30 * inv` and wall `ns/solve`) across
//!   `48` paired targets/stream x `2` streams x `5` curves (`1,440` verified solves):
//!   1. `endpoint_bp_mitm_dlp` (Trellis BP + BP-ranked MITM split search),
//!   2. `cyclefree_pollard_rho` (`O(1)`-memory `W = 16` Montgomery-batched cycle-free DP rho),
//!   3. `planted_sidechannel_bp_dlp` (`4`-bit intermediate `x_msb4(S_t)` leaky hint control).

use std::time::Instant;

use crate::fp_ec::{
    batch_invert_fast, ec_add, ec_add_batch_counted, ec_add_c, ec_double, ec_double_batch_with_inv2y,
    ec_double_c, ec_neg, ec_scalar_mul, ec_scalar_mul_c, eval_projections,
    eval_projections_with_inv2y, eval_x_msb4, fp_add, fp_inv, sample_distinct_1_to, AffinePoint,
    ByteWindowTable, CurveSpec, OpCounter, SplitMix64, CURVES, PROJECTION_NAMES,
};

pub const PANEL2_CAL_SAMPLES: usize = 32_768;
pub const PANEL2A_SCALARS_PER_STREAM: usize = 256;
pub const PANEL2B_SOLVES_PER_STREAM: usize = 48;
pub const RHO_BATCH_W: usize = 16;

#[derive(Clone)]
pub struct TransitionModel {
    /// `m0[proj][u][v] = Pr[h([2]P) = v | h(P) = u]`
    pub m0: [[[f64; 16]; 16]; 6],
    /// `m1[proj][u][v] = Pr[h([2]P + G) = v | h(P) = u]`
    pub m1: [[[f64; 16]; 16]; 6],
}

impl TransitionModel {
    pub fn calibrate(curve: &CurveSpec, rng: &mut SplitMix64) -> Self {
        let p = curve.p;
        let a = curve.a;
        let g = AffinePoint::new(curve.gx, curve.gy);
        let max_k = curve.n - 1;
        let count = PANEL2_CAL_SAMPLES.min(max_k as usize);
        let scalars = sample_distinct_1_to(max_k, count, rng);
        let win = ByteWindowTable::new(curve);

        let pts: Vec<AffinePoint> = scalars.iter().map(|&s| win.mul(s)).collect();
        let mut pts_dbl = vec![AffinePoint::INFINITY; count];
        let mut inv2y_src = vec![0u64; count];
        ec_double_batch_with_inv2y(&pts, &mut pts_dbl, &mut inv2y_src, a, p);

        let pts_dbl_add_g: Vec<AffinePoint> =
            pts_dbl.iter().map(|&d| ec_add(d, g, a, p)).collect();

        let mut two_y0 = vec![0u64; count];
        let mut inv2y_0 = vec![0u64; count];
        let mut two_y1 = vec![0u64; count];
        let mut inv2y_1 = vec![0u64; count];
        for i in 0..count {
            if !pts_dbl[i].inf {
                two_y0[i] = fp_add(pts_dbl[i].y, pts_dbl[i].y, p);
            }
            if !pts_dbl_add_g[i].inf {
                two_y1[i] = fp_add(pts_dbl_add_g[i].y, pts_dbl_add_g[i].y, p);
            }
        }
        batch_invert_fast(&two_y0, &mut inv2y_0, p);
        batch_invert_fast(&two_y1, &mut inv2y_1, p);

        let mut c0 = [[[0u32; 16]; 16]; 6];
        let mut c1 = [[[0u32; 16]; 16]; 6];

        for i in 0..count {
            if pts_dbl[i].inf || pts_dbl_add_g[i].inf {
                continue;
            }
            let src = eval_projections_with_inv2y(pts[i], inv2y_src[i], a, p);
            let dst0 = eval_projections_with_inv2y(pts_dbl[i], inv2y_0[i], a, p);
            let dst1 = eval_projections_with_inv2y(pts_dbl_add_g[i], inv2y_1[i], a, p);
            for pr in 0..6 {
                c0[pr][src[pr] as usize][dst0[pr] as usize] += 1;
                c1[pr][src[pr] as usize][dst1[pr] as usize] += 1;
            }
        }

        let alpha = 0.05f64;
        let mut m0 = [[[1.0 / 16.0; 16]; 16]; 6];
        let mut m1 = [[[1.0 / 16.0; 16]; 16]; 6];
        for pr in 0..6 {
            for u in 0..16 {
                let sum0: f64 = (0..16).map(|v| c0[pr][u][v] as f64 + alpha).sum();
                let sum1: f64 = (0..16).map(|v| c1[pr][u][v] as f64 + alpha).sum();
                for v in 0..16 {
                    m0[pr][u][v] = (c0[pr][u][v] as f64 + alpha) / sum0;
                    m1[pr][u][v] = (c1[pr][u][v] as f64 + alpha) / sum1;
                }
            }
        }
        Self { m0, m1 }
    }
}

pub struct BpDecodeResult {
    /// `per_proj_post_one[proj][bit_i] = Pr_BP^{(proj)}[k_i = 1 | h(S_0), h(S_b)]` for `i = 0..b-1`.
    pub per_proj_post_one: [[f64; 24]; 6],
    /// Log-odds pool across all 6 projections for `i = 0..b-1`.
    pub pooled_post_one: [f64; 24],
}

/// Forward-backward HMM trellis belief propagation along the `b`-step double-and-add chain
/// `S_0 = G`, `S_{t+1} = [2]S_t + k_{b-1-t} G` (`t = 0..b-1`), ending at `S_b = [2^b]G + Q`.
pub fn trellis_bp_decode(
    curve: &CurveSpec,
    model: &TransitionModel,
    s0_tags: &[u8; 6],
    sb_tags: &[u8; 6],
) -> BpDecodeResult {
    let b = curve.bits as usize;
    assert!(b <= 24);
    let mut per_proj_post_one = [[0.5f64; 24]; 6];
    let mut logit_sum = [0.0f64; 24];

    for pr in 0..6 {
        let m0 = &model.m0[pr];
        let m1 = &model.m1[pr];
        let u0 = s0_tags[pr] as usize;
        let ub = sb_tags[pr] as usize;

        // Forward messages `alpha[t][u]` for `t = 0..=b`
        let mut alpha = [[0.0f64; 16]; 25];
        alpha[0][u0] = 1.0;
        for t in 0..b {
            let mut row_sum = 0.0;
            for v in 0..16 {
                let mut s = 0.0;
                for u in 0..16 {
                    s += alpha[t][u] * 0.5 * (m0[u][v] + m1[u][v]);
                }
                alpha[t + 1][v] = s;
                row_sum += s;
            }
            if row_sum > 0.0 {
                for slot in &mut alpha[t + 1] {
                    *slot /= row_sum;
                }
            }
        }

        // Backward messages `beta[t][u]` for `t = b..=0`
        let mut beta = [[0.0f64; 16]; 25];
        beta[b][ub] = 1.0;
        for t in (0..b).rev() {
            let mut row_sum = 0.0;
            for u in 0..16 {
                let mut s = 0.0;
                for v in 0..16 {
                    s += 0.5 * (m0[u][v] + m1[u][v]) * beta[t + 1][v];
                }
                beta[t][u] = s;
                row_sum += s;
            }
            if row_sum > 0.0 {
                for slot in &mut beta[t] {
                    *slot /= row_sum;
                }
            }
        }

        // Posterior bit marginals at step `t` (which corresponds to bit index `bit_i = b - 1 - t`)
        for t in 0..b {
            let bit_i = b - 1 - t;
            let mut w0 = 0.0f64;
            let mut w1 = 0.0f64;
            for u in 0..16 {
                let au = alpha[t][u];
                if au == 0.0 {
                    continue;
                }
                for v in 0..16 {
                    let bv = beta[t + 1][v];
                    if bv == 0.0 {
                        continue;
                    }
                    let prod = au * bv;
                    w0 += prod * m0[u][v];
                    w1 += prod * m1[u][v];
                }
            }
            let tot = w0 + w1;
            let p1 = if tot > 0.0 {
                (w1 / tot).clamp(1e-6, 1.0 - 1e-6)
            } else {
                0.5
            };
            per_proj_post_one[pr][bit_i] = p1;
            logit_sum[bit_i] += (p1 / (1.0 - p1)).ln();
        }
    }

    let mut pooled_post_one = [0.5f64; 24];
    for i in 0..b {
        pooled_post_one[i] = 1.0 / (1.0 + (-logit_sum[i]).exp());
    }

    BpDecodeResult {
        per_proj_post_one,
        pooled_post_one,
    }
}

#[derive(Clone, Debug)]
pub struct Panel2aBitAuditCell {
    pub bits: u32,
    pub p: u64,
    pub stream: &'static str,
    pub n_scalars: usize,
    pub total_bits: usize,
    pub pooled_bit_accuracy: f64,
    pub pooled_mean_prob_bias: f64,
    pub pooled_z_vs_half: f64,
    pub msb_bit_accuracy: f64,
    pub interior_bit_accuracy: f64,
    pub lsb_bit_accuracy: f64,
    pub acc_by_proj: [f64; 6],
    pub z_by_proj: [f64; 6],
}

#[derive(Clone, Debug)]
pub struct Panel2aCurvePooledSummary {
    pub bits: u32,
    pub p: u64,
    pub total_scalars: usize,
    pub total_bits: usize,
    pub pooled_bit_accuracy: f64,
    pub pooled_mean_prob_bias: f64,
    pub pooled_z_vs_half: f64,
    pub max_single_proj_z_vs_half: f64,
}

#[derive(Clone, Debug)]
pub struct SolverArmMetrics {
    pub exact_verified: usize,
    pub total_solves: usize,
    pub mean_ops30: f64,
    pub mean_ops10: f64,
    pub mean_steps: f64,
    pub mean_wall_ns: f64,
    pub max_wall_ns: u64,
    pub extra_metric: f64, // rank quantile for BP-MITM, steps/sqrt(n) for rho, mean frontier width for side-channel
}

#[derive(Clone, Debug)]
pub struct Panel2bDlpCell {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub stream: &'static str,
    pub endpoint_bp_mitm: SolverArmMetrics,
    pub cyclefree_pollard_rho: SolverArmMetrics,
    pub planted_sidechannel_bp: SolverArmMetrics,
    pub bp_mitm_over_rho_ops30: f64,
    pub bp_mitm_over_rho_wall: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Output {
    pub bit_audit_cells: Vec<Panel2aBitAuditCell>,
    pub bit_audit_pooled: Vec<Panel2aCurvePooledSummary>,
    pub dlp_cells: Vec<Panel2bDlpCell>,
    pub max_bp_bit_z_20_24b: f64,
    pub min_bp_mitm_over_rho_ops30_20_24b: f64,
    pub min_bp_mitm_over_rho_wall_20_24b: f64,
    pub all_dlp_verified: bool,
    pub all_sidechannel_sub_1ms: bool,
}

#[inline]
fn sample_valid_b_bit_scalar(curve: &CurveSpec, rng: &mut SplitMix64) -> u64 {
    let max_val = (1u64 << curve.bits) - 1;
    let forbidden = curve.n - (1u64 << curve.bits); // single point where [2^b + k]G == O
    loop {
        let k = rng.next_range_inclusive(1, max_val);
        if k != forbidden {
            return k;
        }
    }
}

/// Open-addressed baby-step hash table mapping `x -> Vec<(y, low_scalar)>` via compact flat chaining.
struct BabyHashTable {
    buckets: Vec<u32>,
    mask: usize,
    entries_x: Vec<u64>,
    entries_y: Vec<u64>,
    entries_scalar: Vec<u64>,
    entries_next: Vec<u32>,
    has_infinity: bool,
    inf_scalar: u64,
}

impl BabyHashTable {
    fn with_capacity(n_items: usize) -> Self {
        let cap = (n_items * 2).next_power_of_two().max(16);
        Self {
            buckets: vec![u32::MAX; cap],
            mask: cap - 1,
            entries_x: Vec::with_capacity(n_items),
            entries_y: Vec::with_capacity(n_items),
            entries_scalar: Vec::with_capacity(n_items),
            entries_next: Vec::with_capacity(n_items),
            has_infinity: false,
            inf_scalar: 0,
        }
    }

    #[inline]
    fn insert(&mut self, pt: AffinePoint, scalar: u64) {
        if pt.inf {
            self.has_infinity = true;
            self.inf_scalar = scalar;
            return;
        }
        let h = ((pt.x.wrapping_mul(0x9E37_79B9_7F4A_7C15)) as usize) & self.mask;
        let idx = self.entries_x.len() as u32;
        self.entries_x.push(pt.x);
        self.entries_y.push(pt.y);
        self.entries_scalar.push(scalar);
        self.entries_next.push(self.buckets[h]);
        self.buckets[h] = idx;
    }

    #[inline]
    fn find(&self, pt: AffinePoint) -> Option<u64> {
        if pt.inf {
            return if self.has_infinity {
                Some(self.inf_scalar)
            } else {
                None
            };
        }
        let h = ((pt.x.wrapping_mul(0x9E37_79B9_7F4A_7C15)) as usize) & self.mask;
        let mut cur = self.buckets[h];
        while cur != u32::MAX {
            let ci = cur as usize;
            if self.entries_x[ci] == pt.x && self.entries_y[ci] == pt.y {
                return Some(self.entries_scalar[ci]);
            }
            cur = self.entries_next[ci];
        }
        None
    }
}

pub struct SingleSolveOutcome {
    pub k_hat: u64,
    pub ops: OpCounter,
    pub steps: u64,
    pub wall_ns: u64,
    pub extra: f64,
}

/// Solver 1: Endpoint-only `(G, Q)` Trellis BP + BP-Ranked MITM Scalar Search.
/// Receives only `(curve, model, q_target)` (strictly blind).
pub fn solve_endpoint_bp_mitm(
    curve: &CurveSpec,
    model: &TransitionModel,
    q_target: AffinePoint,
) -> SingleSolveOutcome {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let a = curve.a;
    let p = curve.p;
    let b = curve.bits as usize;
    let g = AffinePoint::new(curve.gx, curve.gy);

    // Precompute `[2^i]G` for `i = 0..=b` (charging `b` doublings)
    let mut pow2_g = [AffinePoint::INFINITY; 25];
    pow2_g[0] = g;
    for i in 1..=b {
        pow2_g[i] = ec_double_c(pow2_g[i - 1], a, p, &mut ops);
    }
    let sb_pt = ec_add_c(pow2_g[b], q_target, a, p, &mut ops);
    if sb_pt.inf {
        return SingleSolveOutcome {
            k_hat: curve.n - (1u64 << curve.bits),
            ops,
            steps: (b as u64) + 1,
            wall_ns: t0.elapsed().as_nanos() as u64,
            extra: 0.0,
        };
    }

    // Evaluate endpoint projections (`1` inversion each for `dbl_slope_msb4` on `S_0` and `S_b`)
    ops.inv += 2;
    ops.mul += 8;
    ops.sqr += 2;
    let s0_tags = eval_projections(g, a, p);
    let sb_tags = eval_projections(sb_pt, a, p);
    let bp = trellis_bp_decode(curve, model, &s0_tags, &sb_tags);

    // Rank bit indices `0..b` ascending by confidence `|p_i - 0.5|`
    let mut bit_order: Vec<usize> = (0..b).collect();
    bit_order.sort_by(|&i, &j| {
        let ci = (bp.pooled_post_one[i] - 0.5).abs();
        let cj = (bp.pooled_post_one[j] - 0.5).abs();
        ci.partial_cmp(&cj).unwrap_or(core::cmp::Ordering::Equal)
    });

    // Sub-sqrt(n) BP-pruned MITM split (`M = 2^{b/2 - 2} = sqrt(n)/4` uncertain baby bits,
    // `b_high = b/2 + 2` BP-confident bits ranked descending by BP posterior log-likelihood):
    // if BP carries real bit bias, true candidate rank << 2^{b_high - 1} prunes search below
    // sqrt(n); if BP carries 0 bits, expected rank is 2^{b_high - 1} = 2*sqrt(n) giant probes.
    let b_low = (b / 2).saturating_sub(2);
    let b_high = b - b_low;
    let low_bits = &bit_order[..b_low];
    let high_bits = &bit_order[b_low..];

    // Build `2^{b_low}` baby-step points incrementally using `W = 16` Montgomery batch additions
    let m_baby = 1usize << b_low;
    let mut baby_pts = vec![AffinePoint::INFINITY; m_baby];
    let mut baby_scalars = vec![0u64; m_baby];
    let mut steps_done = 0u64;

    for (lvl, &bit_idx) in low_bits.iter().enumerate() {
        let span = 1usize << lvl;
        let add_pt = pow2_g[bit_idx];
        let bit_val = 1u64 << bit_idx;
        let mut offset = 0usize;
        let rhs_buf = [add_pt; RHO_BATCH_W];
        while offset < span {
            let chunk = (span - offset).min(RHO_BATCH_W);
            let mut out_buf = [AffinePoint::INFINITY; RHO_BATCH_W];
            ec_add_batch_counted(
                &baby_pts[offset..offset + chunk],
                &rhs_buf[..chunk],
                &mut out_buf[..chunk],
                a,
                p,
                &mut ops,
            );
            for k in 0..chunk {
                baby_pts[span + offset + k] = out_buf[k];
                baby_scalars[span + offset + k] = baby_scalars[offset + k] | bit_val;
            }
            steps_done += chunk as u64;
            offset += chunk;
        }
    }

    let mut table = BabyHashTable::with_capacity(m_baby);
    for idx in 0..m_baby {
        table.insert(baby_pts[idx], baby_scalars[idx]);
    }

    // Factor `high_bits` into two small nibbles (`hb0 <= 6`, `hb1 <= 6`, `<= 64` entries each)
    // so arbitrary BP-sorted giant candidates are evaluated on the fly in `W = 16` batches!
    let hb0 = b_high / 2;
    let hb1 = b_high - hb0;
    let n0 = 1usize << hb0;
    let n1 = 1usize << hb1;
    let mut nib0_pts = vec![AffinePoint::INFINITY; n0];
    let mut nib0_sc = vec![0u64; n0];
    for lvl in 0..hb0 {
        let span = 1usize << lvl;
        let add_pt = pow2_g[high_bits[lvl]];
        let bval = 1u64 << high_bits[lvl];
        for idx in 0..span {
            nib0_pts[span + idx] = ec_add_c(nib0_pts[idx], add_pt, a, p, &mut ops);
            nib0_sc[span + idx] = nib0_sc[idx] | bval;
            steps_done += 1;
        }
    }
    let mut nib1_pts = vec![AffinePoint::INFINITY; n1];
    let mut nib1_sc = vec![0u64; n1];
    for lvl in 0..hb1 {
        let span = 1usize << lvl;
        let add_pt = pow2_g[high_bits[hb0 + lvl]];
        let bval = 1u64 << high_bits[hb0 + lvl];
        for idx in 0..span {
            nib1_pts[span + idx] = ec_add_c(nib1_pts[idx], add_pt, a, p, &mut ops);
            nib1_sc[span + idx] = nib1_sc[idx] | bval;
            steps_done += 1;
        }
    }

    // Score & sort all `2^{b_high}` giant masks descending by BP posterior log-likelihood
    let m_giant = 1usize << b_high;
    let mut log_p1 = [0.0f64; 16];
    let mut log_p0 = [0.0f64; 16];
    for (j, &bit_idx) in high_bits.iter().enumerate() {
        let p1 = bp.pooled_post_one[bit_idx].clamp(1e-9, 1.0 - 1e-9);
        log_p1[j] = p1.ln();
        log_p0[j] = (1.0 - p1).ln();
    }
    let mut cands: Vec<(f64, u32)> = Vec::with_capacity(m_giant);
    for mask in 0..m_giant {
        let mut score = 0.0f64;
        for j in 0..b_high {
            if ((mask >> j) & 1) != 0 {
                score += log_p1[j];
            } else {
                score += log_p0[j];
            }
        }
        cands.push((score, mask as u32));
    }
    cands.sort_by(|x, y| y.0.partial_cmp(&x.0).unwrap_or(core::cmp::Ordering::Equal));

    // Probe giant candidates in BP-sorted order using `W = 16` Montgomery batches
    let lo_mask = (1usize << hb0) - 1;
    let mut rank_cursor = 0usize;
    while rank_cursor < m_giant {
        let chunk = (m_giant - rank_cursor).min(RHO_BATCH_W);
        let mut lhs0 = [AffinePoint::INFINITY; RHO_BATCH_W];
        let mut rhs0 = [AffinePoint::INFINITY; RHO_BATCH_W];
        let mut gamma = [AffinePoint::INFINITY; RHO_BATCH_W];
        let mut high_sc = [0u64; RHO_BATCH_W];

        for k in 0..chunk {
            let m = cands[rank_cursor + k].1 as usize;
            let i0 = m & lo_mask;
            let i1 = m >> hb0;
            lhs0[k] = nib0_pts[i0];
            rhs0[k] = nib1_pts[i1];
            high_sc[k] = nib0_sc[i0] | nib1_sc[i1];
        }
        ec_add_batch_counted(&lhs0[..chunk], &rhs0[..chunk], &mut gamma[..chunk], a, p, &mut ops);

        let q_arr = [q_target; RHO_BATCH_W];
        let mut neg_gamma = [AffinePoint::INFINITY; RHO_BATCH_W];
        let mut probes = [AffinePoint::INFINITY; RHO_BATCH_W];
        for k in 0..chunk {
            neg_gamma[k] = ec_neg(gamma[k], p);
        }
        ec_add_batch_counted(
            &q_arr[..chunk],
            &neg_gamma[..chunk],
            &mut probes[..chunk],
            a,
            p,
            &mut ops,
        );
        steps_done += chunk as u64;

        for k in 0..chunk {
            if let Some(low_sc) = table.find(probes[k]) {
                let k_hat = low_sc | high_sc[k];
                if k_hat >= 1 {
                    let winner_rank = rank_cursor + k;
                    let rank_quantile = (winner_rank as f64 + 0.5) / (m_giant as f64);
                    return SingleSolveOutcome {
                        k_hat,
                        ops,
                        steps: steps_done,
                        wall_ns: t0.elapsed().as_nanos() as u64,
                        extra: rank_quantile,
                    };
                }
            }
        }
        rank_cursor += chunk;
    }

    unreachable!("BP-MITM spans all 2^b scalars and must recover k_hat")
}

struct DpTable {
    buckets: Vec<u32>,
    mask: usize,
    xs: Vec<u64>,
    ys: Vec<u64>,
    as_coeff: Vec<u64>,
    bs_coeff: Vec<u64>,
    next: Vec<u32>,
}

impl DpTable {
    fn new(cap_pow2: usize) -> Self {
        let cap = cap_pow2.next_power_of_two().max(64);
        Self {
            buckets: vec![u32::MAX; cap],
            mask: cap - 1,
            xs: Vec::with_capacity(cap / 2),
            ys: Vec::with_capacity(cap / 2),
            as_coeff: Vec::with_capacity(cap / 2),
            bs_coeff: Vec::with_capacity(cap / 2),
            next: Vec::with_capacity(cap / 2),
        }
    }

    fn insert_or_find(&mut self, x: u64, y: u64, a_c: u64, b_c: u64) -> Option<(u64, u64)> {
        let h = ((x.wrapping_mul(0x9E37_79B9_7F4A_7C15)) as usize) & self.mask;
        let mut cur = self.buckets[h];
        while cur != u32::MAX {
            let ci = cur as usize;
            if self.xs[ci] == x && self.ys[ci] == y {
                return Some((self.as_coeff[ci], self.bs_coeff[ci]));
            }
            cur = self.next[ci];
        }
        let idx = self.xs.len() as u32;
        self.xs.push(x);
        self.ys.push(y);
        self.as_coeff.push(a_c);
        self.bs_coeff.push(b_c);
        self.next.push(self.buckets[h]);
        self.buckets[h] = idx;
        None
    }
}

/// Solver 2: `O(1)`-Memory `W = 16` Montgomery-Batched Cycle-Free DP Pollard Rho (`32`-branch `r`-adding walk).
pub fn solve_cyclefree_pollard_rho(
    curve: &CurveSpec,
    q_target: AffinePoint,
    seed: u64,
) -> SingleSolveOutcome {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mut rng = SplitMix64::new(seed ^ 0xC0FF_EE77_2026_1223);
    let a = curve.a;
    let p = curve.p;
    let n = curve.n;
    let g = AffinePoint::new(curve.gx, curve.gy);
    let dp_mask = (1u64 << curve.rho_dp_bits) - 1;
    let escape_limit = 24u32 * (1u32 << curve.rho_dp_bits);

    // Precompute `[2^i]G` and `[2^i]Q` (`i = 0..b`) via batched doublings (`b` shared inversions)
    // and build the 32-entry r-adding walk table `R[j]` + `W = 16` initial lanes via `W = 16`
    // Montgomery-batched additions (`O(b)` setup instead of 96 unbatched scalar multiplications).
    let b_bits = curve.bits as usize;
    let mut pow_g = [AffinePoint::INFINITY; 25];
    let mut pow_q = [AffinePoint::INFINITY; 25];
    pow_g[0] = g;
    pow_q[0] = q_target;
    for i in 1..b_bits {
        let lhs_d = [pow_g[i - 1], pow_q[i - 1]];
        let mut out_d = [AffinePoint::INFINITY; 2];
        ec_add_batch_counted(&lhs_d, &lhs_d, &mut out_d, a, p, &mut ops);
        pow_g[i] = out_d[0];
        pow_q[i] = out_d[1];
    }

    // Build `48` random linear combinations (`32` walk steps `R[0..31]` + `16` initial lanes)
    // using 4 random bit positions of `G` and 4 random bit positions of `Q`, batched `W = 16` at a time.
    let mut init_pts = [AffinePoint::INFINITY; 48];
    let mut init_a = [0u64; 48];
    let mut init_b = [0u64; 48];
    for chunk_idx in 0..3 {
        let base_idx = chunk_idx * RHO_BATCH_W;
        let mut acc_pts = [AffinePoint::INFINITY; RHO_BATCH_W];
        let mut acc_a = [0u64; RHO_BATCH_W];
        let mut acc_b = [0u64; RHO_BATCH_W];
        for lane in 0..RHO_BATCH_W {
            let ig = rng.next_bounded(b_bits as u64) as usize;
            acc_pts[lane] = pow_g[ig];
            acc_a[lane] = (1u64 << ig) % n;
        }
        // Add 3 more random `2^i G` terms and 4 random `2^i Q` terms in `W = 16` Montgomery batches
        for term in 0..7 {
            let mut rhs = [AffinePoint::INFINITY; RHO_BATCH_W];
            let mut nxt = [AffinePoint::INFINITY; RHO_BATCH_W];
            for lane in 0..RHO_BATCH_W {
                let ib = rng.next_bounded(b_bits as u64) as usize;
                let val = (1u64 << ib) % n;
                if term < 3 {
                    rhs[lane] = pow_g[ib];
                    acc_a[lane] = (acc_a[lane] + val) % n;
                } else {
                    rhs[lane] = pow_q[ib];
                    acc_b[lane] = (acc_b[lane] + val) % n;
                }
            }
            ec_add_batch_counted(&acc_pts, &rhs, &mut nxt, a, p, &mut ops);
            acc_pts = nxt;
        }
        for lane in 0..RHO_BATCH_W {
            if acc_pts[lane].inf || acc_b[lane] == 0 {
                acc_pts[lane] = ec_add_c(g, q_target, a, p, &mut ops);
                acc_a[lane] = 1;
                acc_b[lane] = 1;
            }
            init_pts[base_idx + lane] = acc_pts[lane];
            init_a[base_idx + lane] = acc_a[lane];
            init_b[base_idx + lane] = acc_b[lane];
        }
    }

    let mut r_pts = [AffinePoint::INFINITY; 32];
    let mut r_alpha = [0u64; 32];
    let mut r_beta = [0u64; 32];
    r_pts.copy_from_slice(&init_pts[..32]);
    r_alpha.copy_from_slice(&init_a[..32]);
    r_beta.copy_from_slice(&init_b[..32]);

    let mut w_pts = [AffinePoint::INFINITY; RHO_BATCH_W];
    let mut w_a = [0u64; RHO_BATCH_W];
    let mut w_b = [0u64; RHO_BATCH_W];
    let mut w_since_dp = [0u32; RHO_BATCH_W];
    w_pts.copy_from_slice(&init_pts[32..48]);
    w_a.copy_from_slice(&init_a[32..48]);
    w_b.copy_from_slice(&init_b[32..48]);

    let mut dp_table = DpTable::new(1024);
    let mut total_steps = 0u64;

    loop {
        let mut step_rhs = [AffinePoint::INFINITY; RHO_BATCH_W];
        let mut next_pts = [AffinePoint::INFINITY; RHO_BATCH_W];
        for lane in 0..RHO_BATCH_W {
            let h = w_pts[lane].x.wrapping_mul(0xBF58_476D_1CE4_E5B9);
            let br = ((h ^ (h >> 29)) & 31) as usize;
            step_rhs[lane] = r_pts[br];
            w_a[lane] = (w_a[lane] + r_alpha[br]) % n;
            w_b[lane] = (w_b[lane] + r_beta[br]) % n;
        }
        ec_add_batch_counted(&w_pts, &step_rhs, &mut next_pts, a, p, &mut ops);
        w_pts = next_pts;
        total_steps += RHO_BATCH_W as u64;

        for lane in 0..RHO_BATCH_W {
            let pt = w_pts[lane];
            if pt.inf {
                if w_b[lane] != 0 {
                    ops.inv += 1;
                    let inv_b = fp_inv(w_b[lane], n);
                    let k_hat = ((n - w_a[lane]) % n * inv_b) % n;
                    return SingleSolveOutcome {
                        k_hat,
                        ops,
                        steps: total_steps,
                        wall_ns: t0.elapsed().as_nanos() as u64,
                        extra: (total_steps as f64) / (n as f64).sqrt(),
                    };
                }
                // Re-seed lane
                let al = rng.next_range_inclusive(1, n - 1);
                w_pts[lane] = ec_scalar_mul_c(al, g, a, p, &mut ops);
                w_a[lane] = al;
                w_b[lane] = 0;
                w_since_dp[lane] = 0;
                continue;
            }

            w_since_dp[lane] += 1;
            if (pt.x & dp_mask) == 0 {
                w_since_dp[lane] = 0;
                if let Some((prev_a, prev_b)) =
                    dp_table.insert_or_find(pt.x, pt.y, w_a[lane], w_b[lane])
                {
                    if prev_b != w_b[lane] {
                        // prev_a * G + prev_b * Q == cur_a * G + cur_b * Q
                        // => (prev_a - cur_a) * G == (cur_b - prev_b) * Q
                        let num = (prev_a + n - w_a[lane]) % n;
                        let den = (w_b[lane] + n - prev_b) % n;
                        ops.inv += 1;
                        let k_hat = (num * fp_inv(den, n)) % n;
                        return SingleSolveOutcome {
                            k_hat,
                            ops,
                            steps: total_steps,
                            wall_ns: t0.elapsed().as_nanos() as u64,
                            extra: (total_steps as f64) / (n as f64).sqrt(),
                        };
                    }
                    // Trivial same-(a,b) collision: stateless escape via doubling + random R[0]
                    w_pts[lane] = ec_double_c(w_pts[lane], a, p, &mut ops);
                    w_a[lane] = (2 * w_a[lane]) % n;
                    w_b[lane] = (2 * w_b[lane]) % n;
                    let esc = (rng.next_u64() & 31) as usize;
                    w_pts[lane] = ec_add_c(w_pts[lane], r_pts[esc], a, p, &mut ops);
                    w_a[lane] = (w_a[lane] + r_alpha[esc]) % n;
                    w_b[lane] = (w_b[lane] + r_beta[esc]) % n;
                }
            } else if w_since_dp[lane] >= escape_limit {
                // Stateless cycle-free doubling escape
                w_pts[lane] = ec_double_c(w_pts[lane], a, p, &mut ops);
                w_a[lane] = (2 * w_a[lane]) % n;
                w_b[lane] = (2 * w_b[lane]) % n;
                w_since_dp[lane] = 0;
                total_steps += 1;
            }
        }
    }
}

/// Generate the `b` true intermediate 4-bit `x_msb4(S_t)` side-channel tags (`t = 1..=b`)
/// outside the blind solver for the planted side-channel positive control.
pub fn generate_sidechannel_tags(curve: &CurveSpec, k_secret: u64) -> Vec<u8> {
    let b = curve.bits as usize;
    let g = AffinePoint::new(curve.gx, curve.gy);
    let mut s = g;
    let mut tags = Vec::with_capacity(b);
    for t in 0..b {
        let bit = (k_secret >> (b - 1 - t)) & 1;
        s = ec_double(s, curve.a, curve.p);
        if bit == 1 {
            s = ec_add(s, g, curve.a, curve.p);
        }
        tags.push(eval_x_msb4(s, curve.p));
    }
    tags
}

/// Solver 3: Planted Leaky 4-Bit Intermediate Side-Channel Trellis Decoder.
/// Receives `(curve, q_target, leaked_tags)` (NOT `k_secret`) and prunes the exact double-and-add
/// trellis (`2 x 1/16 = 1/8 < 1` subcritical branching), recovering `[k_hat]G == Q` in `< 1 ms`.
pub fn solve_planted_sidechannel_bp(
    curve: &CurveSpec,
    q_target: AffinePoint,
    leaked_tags: &[u8],
) -> SingleSolveOutcome {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let a = curve.a;
    let p = curve.p;
    let b = curve.bits as usize;
    assert_eq!(leaked_tags.len(), b);
    let g = AffinePoint::new(curve.gx, curve.gy);

    let mut frontier: Vec<(u64, AffinePoint)> = vec![(0u64, g)];
    let mut next_frontier: Vec<(u64, AffinePoint)> = Vec::with_capacity(8);
    let mut frontier_width_sum = 0usize;
    let mut steps = 0u64;

    for &obs_tag in leaked_tags.iter().take(b) {
        next_frontier.clear();
        for &(pref, pt) in &frontier {
            let d0 = ec_double_c(pt, a, p, &mut ops);
            steps += 1;
            if eval_x_msb4(d0, p) == obs_tag {
                next_frontier.push((pref << 1, d0));
            }
            let d1 = ec_add_c(d0, g, a, p, &mut ops);
            steps += 1;
            if eval_x_msb4(d1, p) == obs_tag {
                next_frontier.push(((pref << 1) | 1, d1));
            }
        }
        frontier_width_sum += next_frontier.len();
        core::mem::swap(&mut frontier, &mut next_frontier);
    }

    // Compute exact terminal target `S_b = [2^b]G + Q` to disambiguate any remaining survivors
    let mut pow2b_g = g;
    for _ in 0..b {
        pow2b_g = ec_double_c(pow2b_g, a, p, &mut ops);
        steps += 1;
    }
    let sb_expected = ec_add_c(pow2b_g, q_target, a, p, &mut ops);
    steps += 1;

    let mut winner = 0u64;
    for &(k_cand, pt) in &frontier {
        if pt == sb_expected && k_cand >= 1 {
            winner = k_cand;
            break;
        }
    }
    assert!(winner >= 1, "planted sidechannel trellis must retain true path");

    SingleSolveOutcome {
        k_hat: winner,
        ops,
        steps,
        wall_ns: t0.elapsed().as_nanos() as u64,
        extra: (frontier_width_sum as f64) / (b as f64),
    }
}

pub fn run_panel2() -> Panel2Output {
    let mut bit_audit_cells = Vec::with_capacity(CURVES.len() * 2);
    let mut bit_audit_pooled = Vec::with_capacity(CURVES.len());
    let mut dlp_cells = Vec::with_capacity(CURVES.len() * 2);

    let mut max_bp_bit_z_20_24b = f64::NEG_INFINITY;
    let mut min_bp_mitm_over_rho_ops30_20_24b = f64::INFINITY;
    let mut min_bp_mitm_over_rho_wall_20_24b = f64::INFINITY;
    let mut all_dlp_verified = true;
    let mut all_sidechannel_sub_1ms = true;

    for (c_idx, curve) in CURVES.iter().enumerate() {
        let b = curve.bits as usize;
        let g = AffinePoint::new(curve.gx, curve.gy);
        let s0_tags = eval_projections(g, curve.a, curve.p);
        let pow2b_g = ec_scalar_mul(1u64 << b, g, curve.a, curve.p);
        let win = ByteWindowTable::new(curve);

        let mut pool_correct = 0usize;
        let mut pool_total_bits = 0usize;
        let mut pool_prob_bias_sum = 0.0f64;
        let mut pool_proj_correct = [0usize; 6];

        for (s_idx, (stream_name, cal_seed, bp_seed, dlp_seed)) in [
            (
                "A",
                0x5555_DB02_2026_1223u64,
                0x7777_DB02_2026_1223u64,
                0x9999_DB02_2026_1223u64,
            ),
            (
                "A_prime",
                0x6666_DB02_2026_1223u64,
                0x8888_DB02_2026_1223u64,
                0xAAAA_DB02_2026_1223u64,
            ),
        ]
        .into_iter()
        .enumerate()
        {
            let salt = ((c_idx as u64) << 16) ^ ((s_idx as u64) * 0x9E37);
            let mut rng_cal = SplitMix64::new(cal_seed ^ salt);
            let model = TransitionModel::calibrate(curve, &mut rng_cal);

            // Panel 2a: Endpoint-only `(G, Q)` trellis BP bit-bias census
            let mut rng_bp = SplitMix64::new(bp_seed ^ salt);
            let mut correct_pooled = 0usize;
            let mut msb_correct = 0usize;
            let mut lsb_correct = 0usize;
            let mut interior_correct = 0usize;
            let mut prob_bias_sum = 0.0f64;
            let mut correct_by_proj = [0usize; 6];

            for _ in 0..PANEL2A_SCALARS_PER_STREAM {
                let k_sec = sample_valid_b_bit_scalar(curve, &mut rng_bp);
                let q = win.mul(k_sec);
                let sb = ec_add(pow2b_g, q, curve.a, curve.p);
                let sb_tags = eval_projections(sb, curve.a, curve.p);
                let bp = trellis_bp_decode(curve, &model, &s0_tags, &sb_tags);

                for i in 0..b {
                    let true_bit = ((k_sec >> i) & 1) == 1;
                    let p1 = bp.pooled_post_one[i];
                    let pred_bit = p1 >= 0.5;
                    let prob_true = if true_bit { p1 } else { 1.0 - p1 };
                    prob_bias_sum += prob_true - 0.5;

                    if pred_bit == true_bit {
                        correct_pooled += 1;
                        if i == b - 1 {
                            msb_correct += 1;
                        } else if i == 0 {
                            lsb_correct += 1;
                        } else {
                            interior_correct += 1;
                        }
                    }
                    for (pr, slot) in correct_by_proj.iter_mut().enumerate() {
                        let pred_pr = bp.per_proj_post_one[pr][i] >= 0.5;
                        if pred_pr == true_bit {
                            *slot += 1;
                        }
                    }
                }
            }

            let tot_bits = PANEL2A_SCALARS_PER_STREAM * b;
            let acc_pooled = (correct_pooled as f64) / (tot_bits as f64);
            let z_pooled = ((correct_pooled as f64) - 0.5 * (tot_bits as f64))
                / (0.25 * (tot_bits as f64)).sqrt();
            let mut acc_by_proj = [0.0f64; 6];
            let mut z_by_proj = [0.0f64; 6];
            for pr in 0..6 {
                acc_by_proj[pr] = (correct_by_proj[pr] as f64) / (tot_bits as f64);
                z_by_proj[pr] = ((correct_by_proj[pr] as f64) - 0.5 * (tot_bits as f64))
                    / (0.25 * (tot_bits as f64)).sqrt();
                pool_proj_correct[pr] += correct_by_proj[pr];
            }

            pool_correct += correct_pooled;
            pool_total_bits += tot_bits;
            pool_prob_bias_sum += prob_bias_sum;

            bit_audit_cells.push(Panel2aBitAuditCell {
                bits: curve.bits,
                p: curve.p,
                stream: stream_name,
                n_scalars: PANEL2A_SCALARS_PER_STREAM,
                total_bits: tot_bits,
                pooled_bit_accuracy: acc_pooled,
                pooled_mean_prob_bias: prob_bias_sum / (tot_bits as f64),
                pooled_z_vs_half: z_pooled,
                msb_bit_accuracy: (msb_correct as f64) / (PANEL2A_SCALARS_PER_STREAM as f64),
                interior_bit_accuracy: (interior_correct as f64)
                    / ((PANEL2A_SCALARS_PER_STREAM * (b - 2)) as f64),
                lsb_bit_accuracy: (lsb_correct as f64) / (PANEL2A_SCALARS_PER_STREAM as f64),
                acc_by_proj,
                z_by_proj,
            });

            // Panel 2b: Cold blind ECDLP comparison across `48` paired targets
            let mut rng_dlp = SplitMix64::new(dlp_seed ^ salt);
            let mut mitm_outcomes = Vec::with_capacity(PANEL2B_SOLVES_PER_STREAM);
            let mut rho_outcomes = Vec::with_capacity(PANEL2B_SOLVES_PER_STREAM);
            let mut sc_outcomes = Vec::with_capacity(PANEL2B_SOLVES_PER_STREAM);
            let mut mitm_ok = 0usize;
            let mut rho_ok = 0usize;
            let mut sc_ok = 0usize;

            for trial in 0..PANEL2B_SOLVES_PER_STREAM {
                let k_sec = sample_valid_b_bit_scalar(curve, &mut rng_dlp);
                let q = win.mul(k_sec);
                let leaked_tags = generate_sidechannel_tags(curve, k_sec);

                // Interleave execution order across even/odd trials to eliminate cache/thermal bias
                let rho_trial_seed = dlp_seed ^ salt ^ ((trial as u64) * 0x94D0_49BB_1331_11EB);
                let (o_mitm, o_rho) = if (trial & 1) == 0 {
                    let m = solve_endpoint_bp_mitm(curve, &model, q);
                    let r = solve_cyclefree_pollard_rho(curve, q, rho_trial_seed);
                    (m, r)
                } else {
                    let r = solve_cyclefree_pollard_rho(curve, q, rho_trial_seed);
                    let m = solve_endpoint_bp_mitm(curve, &model, q);
                    (m, r)
                };
                let o_sc = solve_planted_sidechannel_bp(curve, q, &leaked_tags);

                if ec_scalar_mul(o_mitm.k_hat, g, curve.a, curve.p) == q {
                    mitm_ok += 1;
                }
                if ec_scalar_mul(o_rho.k_hat, g, curve.a, curve.p) == q {
                    rho_ok += 1;
                }
                if ec_scalar_mul(o_sc.k_hat, g, curve.a, curve.p) == q {
                    sc_ok += 1;
                }
                mitm_outcomes.push(o_mitm);
                rho_outcomes.push(o_rho);
                sc_outcomes.push(o_sc);
            }

            if mitm_ok != PANEL2B_SOLVES_PER_STREAM
                || rho_ok != PANEL2B_SOLVES_PER_STREAM
                || sc_ok != PANEL2B_SOLVES_PER_STREAM
            {
                all_dlp_verified = false;
            }

            let m_metrics = summarize_arm(&mitm_outcomes, mitm_ok);
            let r_metrics = summarize_arm(&rho_outcomes, rho_ok);
            let sc_metrics = summarize_arm(&sc_outcomes, sc_ok);

            if sc_metrics.mean_wall_ns >= 1_000_000.0 {
                all_sidechannel_sub_1ms = false;
            }

            let ops30_ratio = m_metrics.mean_ops30 / r_metrics.mean_ops30;
            let wall_ratio = m_metrics.mean_wall_ns / r_metrics.mean_wall_ns;
            if curve.bits >= 20 {
                if ops30_ratio < min_bp_mitm_over_rho_ops30_20_24b {
                    min_bp_mitm_over_rho_ops30_20_24b = ops30_ratio;
                }
                if wall_ratio < min_bp_mitm_over_rho_wall_20_24b {
                    min_bp_mitm_over_rho_wall_20_24b = wall_ratio;
                }
            }

            dlp_cells.push(Panel2bDlpCell {
                bits: curve.bits,
                p: curve.p,
                n: curve.n,
                stream: stream_name,
                endpoint_bp_mitm: m_metrics,
                cyclefree_pollard_rho: r_metrics,
                planted_sidechannel_bp: sc_metrics,
                bp_mitm_over_rho_ops30: ops30_ratio,
                bp_mitm_over_rho_wall: wall_ratio,
            });
        }

        let pool_z = ((pool_correct as f64) - 0.5 * (pool_total_bits as f64))
            / (0.25 * (pool_total_bits as f64)).sqrt();
        let mut max_proj_z = f64::NEG_INFINITY;
        for &pc in &pool_proj_correct {
            let pz = ((pc as f64) - 0.5 * (pool_total_bits as f64))
                / (0.25 * (pool_total_bits as f64)).sqrt();
            if pz > max_proj_z {
                max_proj_z = pz;
            }
        }
        if curve.bits >= 20 {
            let hi_z = pool_z.max(max_proj_z);
            if hi_z > max_bp_bit_z_20_24b {
                max_bp_bit_z_20_24b = hi_z;
            }
        }
        let _ = PROJECTION_NAMES;
        bit_audit_pooled.push(Panel2aCurvePooledSummary {
            bits: curve.bits,
            p: curve.p,
            total_scalars: 2 * PANEL2A_SCALARS_PER_STREAM,
            total_bits: pool_total_bits,
            pooled_bit_accuracy: (pool_correct as f64) / (pool_total_bits as f64),
            pooled_mean_prob_bias: pool_prob_bias_sum / (pool_total_bits as f64),
            pooled_z_vs_half: pool_z,
            max_single_proj_z_vs_half: max_proj_z,
        });
    }

    Panel2Output {
        bit_audit_cells,
        bit_audit_pooled,
        dlp_cells,
        max_bp_bit_z_20_24b,
        min_bp_mitm_over_rho_ops30_20_24b,
        min_bp_mitm_over_rho_wall_20_24b,
        all_dlp_verified,
        all_sidechannel_sub_1ms,
    }
}

fn summarize_arm(outcomes: &[SingleSolveOutcome], verified: usize) -> SolverArmMetrics {
    let n = outcomes.len() as f64;
    let sum_ops30: u64 = outcomes.iter().map(|o| o.ops.ops30()).sum();
    let sum_ops10: u64 = outcomes.iter().map(|o| o.ops.ops10()).sum();
    let sum_steps: u64 = outcomes.iter().map(|o| o.steps).sum();
    let sum_wall: u64 = outcomes.iter().map(|o| o.wall_ns).sum();
    let max_wall: u64 = outcomes.iter().map(|o| o.wall_ns).max().unwrap_or(0);
    let sum_extra: f64 = outcomes.iter().map(|o| o.extra).sum();

    SolverArmMetrics {
        exact_verified: verified,
        total_solves: outcomes.len(),
        mean_ops30: (sum_ops30 as f64) / n,
        mean_ops10: (sum_ops10 as f64) / n,
        mean_steps: (sum_steps as f64) / n,
        mean_wall_ns: (sum_wall as f64) / n,
        max_wall_ns: max_wall,
        extra_metric: sum_extra / n,
    }
}
