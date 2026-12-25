//! Driven-diffusion / Fokker-Planck rank-growth ODE/SDE integrators, closed-form
//! `m = 2` mean/variance solutions, Erdős–Rényi hypergraph rank reference, and
//! backward-induction Bellman optimal-stopping dynamic program (`solve_bellman_sdp`).

use crate::field::{sub_mod, SplitMix64};
use crate::linalg::OnlineEchelon;

/// Closed-form 1D rank-closure Fokker-Planck mean `r(c) = E[R(cB)] / B` and
/// linear-noise scaled variance `v(c) = Var[R(cB)] / B` for `m = 2`.
pub fn closed_form_fp_m2(c: f64) -> (f64, f64) {
    if c <= 0.0 {
        return (0.0, 0.0);
    }
    let r = c.tanh();
    let num = 0.25 * (2.0 * c).sinh() - 0.5 * c;
    let den = c.cosh().powi(4);
    (r, (num / den).max(0.0))
}

#[inline]
fn fp_rhs(m: usize, r: f64, v: f64) -> (f64, f64) {
    let rm1 = r.powi((m as i32) - 1);
    let rm = rm1 * r;
    let mu = (1.0 - rm).max(0.0);
    let dmu = -(m as f64) * rm1;
    let dr = mu;
    let dv = 2.0 * dmu * v + mu * (1.0 - mu);
    (dr, dv)
}

/// RK4 integration of 1D rank-closure Fokker-Planck ODE/SDE:
/// `dr/dc = 1 - r^m`, `dv/dc = -2 m r^{m-1} v + (1 - r^m) r^m`.
pub fn integrate_fp_1d_at(arity_m: usize, checkpoints_c: &[f64]) -> Vec<(f64, f64)> {
    let dc = 1e-4_f64;
    let mut r = 0.0_f64;
    let mut v = 0.0_f64;
    let mut c = 0.0_f64;
    let mut out = Vec::with_capacity(checkpoints_c.len());

    for &target_c in checkpoints_c {
        while c + dc <= target_c + 1e-12 {
            let (k1r, k1v) = fp_rhs(arity_m, r, v);
            let (k2r, k2v) = fp_rhs(arity_m, r + 0.5 * dc * k1r, v + 0.5 * dc * k1v);
            let (k3r, k3v) = fp_rhs(arity_m, r + 0.5 * dc * k2r, v + 0.5 * dc * k2v);
            let (k4r, k4v) = fp_rhs(arity_m, r + dc * k3r, v + dc * k3v);
            r += (dc / 6.0) * (k1r + 2.0 * k2r + 2.0 * k3r + k4r);
            v += (dc / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v);
            c += dc;
        }
        let rem = target_c - c;
        if rem > 1e-12 {
            let (k1r, k1v) = fp_rhs(arity_m, r, v);
            let (k2r, k2v) = fp_rhs(arity_m, r + 0.5 * rem * k1r, v + 0.5 * rem * k1v);
            let (k3r, k3v) = fp_rhs(arity_m, r + 0.5 * rem * k2r, v + 0.5 * rem * k2v);
            let (k4r, k4v) = fp_rhs(arity_m, r + rem * k3r, v + rem * k3v);
            r += (rem / 6.0) * (k1r + 2.0 * k2r + 2.0 * k3r + k4r);
            v += (rem / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v);
            c = target_c;
        }
        out.push((r.clamp(0.0, 1.0), v.max(0.0)));
    }
    out
}

/// Exact asymptotic signed Erdős–Rényi `m = 2` graph rank fraction via Cayley tree series:
/// `r_{ER,2}(c) = 1 - sum_{s=1}^{64} (s^{s-2} / s!) (2c)^{s-1} e^{-2 c s}`.
pub fn er_m2_cayley_rank_fraction(c: f64) -> f64 {
    if c <= 0.0 {
        return 0.0;
    }
    let mut tree_sum = 0.0_f64;
    let mut log_fact = 0.0_f64;
    for s in 1..=64usize {
        let sf = s as f64;
        if s > 1 {
            log_fact += sf.ln();
        }
        // ln(s^{s-2} / s! * (2c)^{s-1} * e^{-2 c s})
        let log_term = ((s as i32 - 2) as f64) * sf.ln() - log_fact
            + ((s - 1) as f64) * (2.0 * c).ln()
            - 2.0 * c * sf;
        tree_sum += log_term.exp();
    }
    (1.0 - tree_sum).clamp(0.0, c.min(1.0))
}

/// Monte Carlo Erdős–Rényi uniform `m`-sparse hypergraph rank reference over `F_r`
/// (`mc_trials` trajectories, recording `(mean_rank, var_rank)` at `hit_checkpoints`).
pub fn erdos_renyi_hypergraph_profile(
    fb_size: usize,
    arity_m: usize,
    r_mod: u64,
    hit_checkpoints: &[usize],
    mc_trials: usize,
    seed: u64,
) -> Vec<(f64, f64)> {
    let max_hits = *hit_checkpoints.iter().max().unwrap_or(&0);
    let mut sum_r = vec![0.0_f64; hit_checkpoints.len()];
    let mut sum_r2 = vec![0.0_f64; hit_checkpoints.len()];
    let mut rng = SplitMix64::new(seed);
    let mut row = Vec::with_capacity(arity_m);

    for _ in 0..mc_trials {
        let mut ech = OnlineEchelon::new(fb_size, r_mod);
        let mut cp_idx = 0usize;
        for h in 1..=max_hits {
            row.clear();
            while row.len() < arity_m {
                let c = rng.next_range(fb_size as u64) as u16;
                if !row.iter().any(|&(col, _)| col == c) {
                    let val = if (rng.next_u64() & 1) == 0 {
                        1u64
                    } else {
                        sub_mod(0, 1, r_mod)
                    };
                    row.push((c, val));
                }
            }
            row.sort_by_key(|x| x.0);
            let _ = ech.insert_row(&row);
            while cp_idx < hit_checkpoints.len() && hit_checkpoints[cp_idx] == h {
                let rk = ech.rank.min(fb_size - 1) as f64;
                sum_r[cp_idx] += rk;
                sum_r2[cp_idx] += rk * rk;
                cp_idx += 1;
            }
        }
    }

    let nf = mc_trials as f64;
    sum_r
        .into_iter()
        .zip(sum_r2)
        .map(|(s1, s2)| {
            let mean = s1 / nf;
            let var = if mc_trials > 1 {
                ((s2 - nf * mean * mean) / ((mc_trials - 1) as f64)).max(0.0)
            } else {
                0.0
            };
            (mean, var)
        })
        .collect()
}

/// Backward-induction Bellman Stochastic Dynamic Program for optimal rank-verification
/// batch cadence `delta*(R)` from verified rank `R in {0, ..., B - 2}` to target `B - 1`.
#[derive(Clone, Debug)]
pub struct BellmanPolicy {
    pub opt_delta: Vec<usize>,
    pub value: Vec<f64>,
}

pub fn solve_bellman_sdp(
    fb_size: usize,
    arity_m: usize,
    c_hit: f64,
    c_check: f64,
    max_delta: usize,
    zero_excess_only: bool,
) -> BellmanPolicy {
    let target = fb_size - 1;
    let max_d_global = max_delta.clamp(1, target);
    let mut value = vec![0.0_f64; target + 1];
    let mut opt_delta = vec![0usize; target + 1];

    // Effective per-step rank-increment probability p_+(R) in [1/B, 1]
    let mut p_inc = vec![0.0_f64; target + 1];
    let bf = fb_size as f64;
    for (rk, slot) in p_inc.iter_mut().enumerate().take(target) {
        let rf = (rk as f64) / bf;
        *slot = (1.0 - rf.powi(arity_m as i32)).max(1.0 / bf);
    }

    let mut dist = vec![0.0_f64; target + 1];
    let mut next_dist = vec![0.0_f64; target + 1];

    for r in (0..target).rev() {
        let span = target - r;
        let max_d = if zero_excess_only {
            span.min(max_d_global)
        } else {
            max_d_global
        };
        dist[..=span].fill(0.0);
        dist[0] = 1.0;

        let mut best_v = f64::INFINITY;
        let mut best_d = 1usize;

        for d in 1..=max_d {
            let max_s = (d - 1).min(span);
            next_dist[..=(max_s + 1).min(span)].fill(0.0);
            for s in 0..=max_s {
                let prob = dist[s];
                if prob == 0.0 {
                    continue;
                }
                if s == span {
                    next_dist[span] += prob;
                } else {
                    let p = p_inc[r + s];
                    next_dist[s] += prob * (1.0 - p);
                    next_dist[s + 1] += prob * p;
                }
            }
            let new_max_s = d.min(span);
            dist[..=new_max_s].copy_from_slice(&next_dist[..=new_max_s]);

            let stay_prob = dist[0];
            if stay_prob >= 1.0 - 1e-15 {
                continue;
            }
            let mut future = 0.0_f64;
            for s in 1..=new_max_s {
                future += dist[s] * value[r + s];
            }
            let cand_v = ((d as f64) * c_hit + c_check + future) / (1.0 - stay_prob);
            if cand_v < best_v - 1e-12 {
                best_v = cand_v;
                best_d = d;
            }
        }
        value[r] = best_v;
        opt_delta[r] = best_d;
    }

    BellmanPolicy { opt_delta, value }
}
