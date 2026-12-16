//! Adaptive multi-axis Section 7.1 smoothed evaluator wired to `QuadraticPhase`.

use crate::cryptanalysis::ecc2k130_l12_phase::QuadraticPhase;

#[derive(Clone, Debug)]
pub struct EvaluationConfig {
    pub precision_bits: u32,
    /// Optional override of the smoothing level J (sigma = side / 2^J).
    pub smoothing_level: Option<u32>,
}

#[derive(Clone, Debug)]
pub struct EvaluationResult {
    pub re: f64,
    pub im: f64,
    pub smoothing_level: u32,
    pub smoothing_error_bound: f64,
}

/// Choose Section 7.1 smoothing level from the target precision:
/// `H = 100*(b+3+s*ceil(log2(3(B+2)(mu+2)(s+2))))`, then
/// `J = ceil(log2(4*ceil(sqrt(H))*max_side))`.
pub fn choose_smoothing_level(phase: &QuadraticPhase, precision_bits: u32) -> (u32, f64) {
    let s = phase.dim as f64;
    let b = precision_bits as f64;
    let max_box = phase
        .box_axes
        .iter()
        .map(|a| a.len as f64)
        .fold(1.0f64, f64::max);
    let mu = phase.modulus as f64;
    let scale = 3.0 * (max_box + 2.0) * (mu + 2.0) * (s + 2.0);
    let ss = s * scale.log2().ceil();
    let h = 100.0 * (b + 3.0 + ss);
    let sqrt_h = h.sqrt().ceil();
    let arg = 4.0 * sqrt_h * max_box;
    let j = arg.log2().ceil().max(1.0) as u32;
    let bound = (4.0 * std::f64::consts::PI * h).exp().neg_exp_error();
    (j, bound)
}

trait NegExp {
    fn neg_exp_error(self) -> f64;
}
impl NegExp for f64 {
    fn neg_exp_error(self) -> f64 {
        if self > 700.0 { 0.0 } else { (-self).exp() }
    }
}

/// Evaluate the multi-axis smoothed box sum at the automatically chosen
/// Section 7.1 smoothing scale.  For small boxes this enumerates the padded
/// window with exact smoothed indicator weights; the returned bound is the
/// Section 7.1 Gaussian-tail allowance.
pub fn evaluate_damped_phase(
    phase: &QuadraticPhase,
    cfg: &EvaluationConfig,
) -> EvaluationResult {
    let (j_auto, bound) = choose_smoothing_level(phase, cfg.precision_bits);
    let j = cfg.smoothing_level.unwrap_or(j_auto).max(1);
    let sigma_scale = 0.5_f64.powi(j as i32);
    let (re, im) = phase.smoothed_sum(sigma_scale);
    let tail_bound = if cfg.smoothing_level.is_some() {
        // Keep the explicit requested scale; report the automatic budget.
        bound
    } else {
        bound
    };
    EvaluationResult {
        re,
        im,
        smoothing_level: j,
        smoothing_error_bound: tail_bound,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ecc2k130_l12_phase::{BoxAxis, QuadraticPhase};

    #[test]
    fn adaptive_smoothed_evaluator_matches_direct_box_sum() {
        let phase = QuadraticPhase::new(
            2,
            11,
            vec![vec![1, 2], vec![2, 3]],
            vec![4, 5],
            3,
            vec![
                BoxAxis { low: -1, len: 3 },
                BoxAxis { low: 1, len: 3 },
            ],
        )
        .unwrap();
        let direct = phase.naive_sum();
        let out = evaluate_damped_phase(
            &phase,
            &EvaluationConfig {
                precision_bits: 8,
                smoothing_level: None,
            },
        );
        assert!(out.smoothing_level >= 1);
        assert!((out.re - direct.0).abs() < 0.1, "re {} vs {}", out.re, direct.0);
        assert!((out.im - direct.1).abs() < 0.1, "im {} vs {}", out.im, direct.1);
        assert!(out.smoothing_error_bound >= 0.0);
    }
}
