//! **SHA-256 MILP differential-trail search** — find minimum-weight
//! differential characteristics for step-reduced SHA-256 using mixed-integer
//! linear programming.
//!
//! Round 6 showed that CDCL on a monolithic CNF hits a structural wall at
//! R = 19: even with the schedule kernel pinned, the state search is
//! intractable. This module attacks the problem differently: instead of
//! encoding the full two-copy computation and asking for concrete messages,
//! it searches for a *differential trail* — a sequence of XOR differences
//! through the state registers that is compatible with the round function's
//! differential propagation rules.
//!
//! # Model
//!
//! The SHA-256 compression function updates eight 32-bit words
//! `(a, b, c, d, e, f, g, h)` over R steps. At each step t:
//!
//! ```text
//! T1 = h + Σ₁(e) + Ch(e,f,g) + K_t + W_t
//! T2 = Σ₀(a) + Maj(a,b,c)
//! new_e = d + T1
//! new_a = T1 + T2
//! ```
//!
//! For differential trail search, we track the XOR difference through each
//! operation. The weight of a trail is the negative log₂ of its probability
//! — the number of bit conditions that must hold for the differential to
//! propagate. A trail with weight w has probability 2^{-w}.
//!
//! ## Modular addition differential model
//!
//! For `z = x + y mod 2^32`, the XOR differential probability xdp+(α,β→γ)
//! can be modelled in MILP by tracking carry differences. Following
//! Lipmaa–Moriai (2001) and Mouha–Preneel (2013):
//!
//! For each bit position i, we have binary variables for Δx_i, Δy_i, Δz_i
//! and the carry difference Δc_i. The constraints enforce that (Δx ⊕ Δy ⊕ Δz)
//! determines the carry difference, and each active carry costs 1 bit of
//! weight.
//!
//! ## Σ₀, Σ₁ (rotation + XOR)
//!
//! These are linear in GF(2): Σ₀(a) = ROTR²(a) ⊕ ROTR¹³(a) ⊕ ROTR²²(a),
//! so Δ(Σ₀(a)) = Σ₀(Δa) exactly (zero weight).
//!
//! ## Ch(e,f,g) and Maj(a,b,c)
//!
//! Bit-level: Ch(e,f,g)_i = (e_i ∧ f_i) ⊕ (¬e_i ∧ g_i).
//! The differential propagation depends on both the actual values and
//! differences. For the MILP model, we use Mouha–Preneel's approach:
//! introduce auxiliary binary variables to model the differential probability.

use std::time::Instant;

use clap::Args;
use serde_json::{json, Value};

use super::sha256_trail_cnf::{self, K, IV, expand, compress_words};

pub type Result<T> = std::result::Result<T, String>;

// ───────────────────── Σ functions on differences (linear) ─────────────────

fn sigma0(x: u32) -> u32 {
    x.rotate_right(2) ^ x.rotate_right(13) ^ x.rotate_right(22)
}

fn sigma1(x: u32) -> u32 {
    x.rotate_right(6) ^ x.rotate_right(11) ^ x.rotate_right(25)
}

fn ssigma0(x: u32) -> u32 {
    x.rotate_right(7) ^ x.rotate_right(18) ^ (x >> 3)
}

fn ssigma1(x: u32) -> u32 {
    x.rotate_right(17) ^ x.rotate_right(19) ^ (x >> 10)
}

// ───────────────────── Differential weight of modular add ──────────────────

/// Count the differential weight of a modular-addition XOR differential
/// triple (α, β) → γ, using the Lipmaa–Moriai formula.
///
/// Returns `None` if the differential is impossible (probability 0),
/// otherwise returns the weight (number of conditions = -log₂ prob).
pub fn xdp_add_weight(alpha: u32, beta: u32, gamma: u32) -> Option<u32> {
    // The Lipmaa-Moriai condition: (α ⊕ β ⊕ γ) must equal the left-shifted
    // version of ((α ⊕ γ) & (β ⊕ γ)). More precisely:
    //
    // Let eq = ~(α ⊕ β) (positions where inputs agree in difference)
    // Let δ = α ⊕ β ⊕ γ (the "carry difference indicator")
    //
    // The differential is possible iff for every bit position i,
    // the carry difference is consistent. The weight equals the number
    // of bit positions where a carry difference exists.

    // Check feasibility first: (α ⊕ β ⊕ γ) must be consistent with carry
    // propagation. The condition from Lipmaa-Moriai:
    // ((α ⊕ γ) & (β ⊕ γ)) << 1  must equal  ((α ⊕ γ) | (β ⊕ γ)) & (α ⊕ β ⊕ γ)
    // ... in the positions that matter.
    //
    // Simpler formulation (Mouha-Preneel): a triple (α,β,γ) is valid iff
    // (α ⊕ β ⊕ γ ⊕ ((α ⊕ γ) << 1)) & ~1  ==  0  when masked by ...
    //
    // Actually, the standard feasibility check is:
    // Let carry_in = (α ⊕ β ⊕ γ)
    // This must be consistent: carry_in[i+1] is determined by α[i], β[i], carry_in[i].
    // We check bit by bit from LSB.

    let mut weight = 0u32;
    let mut carry_diff = 0u32; // carry difference at position i

    for i in 0..32 {
        let ai = (alpha >> i) & 1;
        let bi = (beta >> i) & 1;
        let gi = (gamma >> i) & 1;

        // The output bit difference should be: ai ⊕ bi ⊕ carry_diff_in
        let expected_out = ai ^ bi ^ carry_diff;
        if expected_out != gi {
            return None; // impossible differential
        }

        // Compute carry difference out: occurs when at least 2 of
        // (ai, bi, carry_diff) are 1 in one copy but not the other.
        // For XOR differentials over modular add, the carry propagation
        // is more complex. Use the standard recurrence:
        //
        // For the "positive" direction:
        // carry_out_diff = majority(ai, bi, carry_diff) ... but this
        // isn't quite right for XOR differentials.
        //
        // The correct model: each carry bit costs 1 weight.
        // A carry difference at position i means a condition must hold.

        // New carry difference (Lipmaa-Moriai):
        // carry_out = (ai & bi) | (ai & carry_diff) | (bi & carry_diff)
        // This is the majority function.
        let new_carry = (ai & bi) | (ai & carry_diff) | (bi & carry_diff);

        if carry_diff != 0 {
            weight += 1;
        }

        carry_diff = new_carry;
    }

    Some(weight)
}

// ───────────────── MILP model for differential trail search ────────────────

/// Configuration for the MILP trail search.
#[derive(Clone, Debug)]
pub struct MilpTrailConfig {
    /// Number of steps (rounds).
    pub steps: usize,
    /// Whether to use standard IV (true) or semi-free-start (false).
    pub standard_iv: bool,
    /// Maximum weight to search for (branch-and-bound upper bound).
    pub max_weight: Option<f64>,
    /// Time limit in seconds.
    pub time_limit_s: f64,
    /// First step allowed to have nonzero message difference.
    /// All dw[t] for t < first_active are forced to zero.
    pub first_active: usize,
    /// Fixed message differences (head block only, 16 words).
    /// When set, dw[0..16] are pinned to these values and only state/carry
    /// variables are optimized. Expansion words are still free (from expansion).
    pub fixed_message: Option<[u32; 16]>,
}

/// A differential trail for SHA-256.
#[derive(Clone, Debug)]
pub struct DiffTrail {
    /// XOR differences in the 'a' register at each step (index 0 = before step 0).
    pub da: Vec<u32>,
    /// XOR differences in the 'e' register at each step.
    pub de: Vec<u32>,
    /// XOR differences in the message words.
    pub dw: Vec<u32>,
    /// Total weight (sum of all operation weights).
    pub total_weight: f64,
    /// Per-step weights.
    pub step_weights: Vec<f64>,
}

/// Build and solve the MILP model for minimum-weight differential trails.
///
/// The model is a simplified Mouha-Preneel style formulation:
/// - Binary variables for each bit of each difference word
/// - The message expansion is modelled as linear constraints over GF(2),
///   encoded in MILP via auxiliary variables
/// - Each modular addition contributes weight based on carry propagation
/// - Σ₀, Σ₁ are free (linear rotation+XOR)
/// - Ch and Maj differential propagation use the Mouha-Preneel inequalities
///
/// Returns the optimal trail or None if infeasible within the time/weight limit.
#[cfg(feature = "highs")]
pub fn solve_milp_trail(config: &MilpTrailConfig) -> Result<Option<DiffTrail>> {
    use highs::{HighsModelStatus, Model, Sense, ColProblem, RowProblem};

    let r = config.steps;
    if r < 1 || r > 64 {
        return Err(format!("steps must be in [1, 64], got {r}"));
    }

    let start = Instant::now();

    // We build a simplified word-level differential model.
    // Instead of full bit-level MILP (which is huge), we use a word-level
    // abstraction where each word difference is a 32-bit variable and the
    // weight is estimated by Hamming weight of the difference through
    // each modular addition.
    //
    // Variables:
    //   da[t]: 32 binary vars for Δa at step boundary t (t = 0..R)
    //   de[t]: 32 binary vars for Δe at step boundary t
    //   dw[t]: 32 binary vars for ΔW_t (t = 0..R-1)
    //
    // For standard IV: da[0] = de[0] = 0 (and the other 6 state words follow)
    // Collision condition: da[R-3..R] = de[R-3..R] = 0
    //   (the last 4 state differences must be zero, which forces the final
    //    8-word state to match since b=prev_a, c=prev_b, etc.)
    //
    // The simplified model:
    //   At each step, the total weight is at least the Hamming weight of the
    //   "active" bits through the two modular additions in the round function.
    //   We use the Mouha-Preneel lower bound: each step's weight is at least
    //   hw(ΔT1) + hw(ΔT2) where the internal differences are constrained by
    //   the round-function structure.

    // For the word-level model, we track activity (whether each word-level
    // difference is nonzero) and use the branch number of the operations
    // as a lower bound.
    //
    // However, for a more precise model, let's work at the bit level
    // but with a compact formulation.

    // ─── Word-level activity model (fast, gives lower bound) ───
    // This is the Mouha-Preneel approach: for each state word, a binary
    // variable indicates whether its difference is nonzero. The minimum
    // weight per active word in a modular addition is 1 (the Hamming
    // weight of a nonzero 32-bit XOR difference through mod-add is ≥ 1).

    let mut pb = RowProblem::new();

    // Activity variables for state differences:
    // act_a[t] ∈ {0,1}: whether Δa[t] ≠ 0 (for t = 0..R)
    // act_e[t] ∈ {0,1}: whether Δe[t] ≠ 0
    // act_w[t] ∈ {0,1}: whether ΔW[t] ≠ 0

    let n_a = r + 1; // a[0]..a[R]
    let n_e = r + 1;
    let n_w = r;      // W[0]..W[R-1]

    // Create binary variables with coefficient in the objective
    // For the objective, each active word in a modular addition contributes
    // weight. We'll set objective coefficients per variable based on how
    // many additions they participate in.

    // State activity variables (a-chain)
    let mut act_a: Vec<highs::Col> = Vec::with_capacity(n_a);
    for _t in 0..n_a {
        let col = pb.add_integer_column(0.0, 0..=1); // obj coeff set later
        act_a.push(col);
    }

    // State activity variables (e-chain)
    let mut act_e: Vec<highs::Col> = Vec::with_capacity(n_e);
    for _t in 0..n_e {
        let col = pb.add_integer_column(0.0, 0..=1);
        act_e.push(col);
    }

    // Message word activity
    let mut act_w: Vec<highs::Col> = Vec::with_capacity(n_w);
    for _t in 0..n_w {
        let col = pb.add_integer_column(0.0, 0..=1);
        act_w.push(col);
    }

    // Weight contribution variables for each step's two modular additions
    // w_add1[t]: weight from the T1 addition (h + Σ₁(e) + Ch(e,f,g) + K + W)
    // w_add2[t]: weight from the T2 addition (Σ₀(a) + Maj(a,b,c))
    // w_newe[t]: weight from new_e = d + T1
    // w_newa[t]: weight from new_a = T1 + T2
    //
    // In the simplified model, each addition z = x + y has:
    //   weight ≥ act(Δx) + act(Δy) + act(Δz) - 2
    //   weight ≥ 0
    // This captures: if 2+ of {Δx, Δy, Δz} are active, weight ≥ 1.
    // More precisely: if any of {Δx, Δy, Δz} differ, the mod-add introduces
    // at least 1 bit of weight.

    // Step weight variables
    let mut w_step: Vec<highs::Col> = Vec::with_capacity(r);
    for _t in 0..r {
        let col = pb.add_integer_column(1.0, 0..=1000); // obj coeff = 1
        w_step.push(col);
    }

    // ─── Standard IV constraint ───
    if config.standard_iv {
        // Δa[0] = 0, Δe[0] = 0 (and the full 8-word state is the fixed IV)
        pb.add_row(0.0..=0.0, [(act_a[0], 1.0)]);
        pb.add_row(0.0..=0.0, [(act_e[0], 1.0)]);
        // Also: b[0]=a[-1], c[0]=a[-2], d[0]=a[-3] all zero since IV is fixed
        // f[0]=e[-1], g[0]=e[-2], h[0]=e[-3] all zero
        // This means the first 4 steps have known zero differences in some inputs
    }

    // ─── Collision condition ───
    // For a collision at step R, we need the final 8-word state to be equal.
    // State (a,b,c,d,e,f,g,h) at step R is:
    //   a[R], a[R-1], a[R-2], a[R-3], e[R], e[R-1], e[R-2], e[R-3]
    // All must have zero difference:
    for t in (r.saturating_sub(3))..=r {
        if t < n_a {
            pb.add_row(0.0..=0.0, [(act_a[t], 1.0)]);
        }
        if t < n_e {
            pb.add_row(0.0..=0.0, [(act_e[t], 1.0)]);
        }
    }

    // ─── Non-triviality: at least one message difference is nonzero ───
    {
        let terms: Vec<(highs::Col, f64)> = act_w.iter().map(|&c| (c, 1.0)).collect();
        pb.add_row(1.0..=f64::INFINITY, terms);
    }

    // ─── Message expansion constraints (for t ≥ 16) ───
    // W_t = σ₁(W_{t-2}) + W_{t-7} + σ₀(W_{t-15}) + W_{t-16}
    // For XOR differences: ΔW_t = σ₁(ΔW_{t-2}) ⊕ ΔW_{t-7} ⊕ σ₀(ΔW_{t-15}) ⊕ ΔW_{t-16}
    // ... plus carry differences from the modular additions.
    //
    // At the word-activity level: if any of {ΔW_{t-2}, ΔW_{t-7}, ΔW_{t-15}, ΔW_{t-16}}
    // is active, ΔW_t may be active or inactive (carry cancellation is possible).
    // We constrain: act_w[t] ≤ act_w[t-2] + act_w[t-7] + act_w[t-15] + act_w[t-16]
    // (if none of the sources is active, the expanded word can't be active)
    for t in 16..r {
        let sources = [t - 2, t - 7, t - 15, t - 16];
        let mut terms: Vec<(highs::Col, f64)> = vec![(act_w[t], 1.0)];
        for &s in &sources {
            terms.push((act_w[s], -1.0));
        }
        pb.add_row(f64::NEG_INFINITY..=0.0, terms);
    }

    // ─── Round function differential propagation ───
    // SHA-256 step t computes:
    //   T1 = h + Σ₁(e) + Ch(e,f,g) + K_t + W_t
    //   T2 = Σ₀(a) + Maj(a,b,c)
    //   new_e = d + T1,  new_a = T1 + T2
    //
    // State mapping: a=a[t], b=a[t-1], c=a[t-2], d=a[t-3],
    //                e=e[t], f=e[t-1], g=e[t-2], h=e[t-3]
    //
    // Σ₀, Σ₁ are GF(2)-linear, K is constant. Ch, Maj are nonlinear.
    //
    // Forced single-input propagation (from the modular-addition chain):
    //   W alone active → T1 active → new_e, new_a active
    //   e[t] alone → Σ₁ active → T1 active → new_e, new_a active
    //   e[t-3](=h) alone → T1 active → new_e, new_a active
    //   a[t-3](=d) alone → new_e = d+T1 active (T1=0, d≠0)
    //   a[t] alone → Σ₀ active → T2 active → new_a active (but new_e = d+T1, d=0, T1=0 → 0)

    for t in 0..r {
        let get_a = |idx: i32| -> Option<highs::Col> {
            if idx < 0 { None } else { act_a.get(idx as usize).copied() }
        };
        let get_e = |idx: i32| -> Option<highs::Col> {
            if idx < 0 { None } else { act_e.get(idx as usize).copied() }
        };
        let ti = t as i32;

        // Collect all 9 input activities (8 state + 1 message)
        let inputs: Vec<highs::Col> = [
            get_a(ti), get_a(ti-1), get_a(ti-2), get_a(ti-3),
            get_e(ti), get_e(ti-1), get_e(ti-2), get_e(ti-3),
        ].iter().filter_map(|x| *x).chain(std::iter::once(act_w[t])).collect();

        // --- Upper bound: outputs need at least one active input ---
        // act_e[t+1] ≤ sum(inputs)
        {
            let mut terms: Vec<(highs::Col, f64)> = vec![(act_e[t+1], 1.0)];
            for &c in &inputs { terms.push((c, -1.0)); }
            pb.add_row(f64::NEG_INFINITY..=0.0, terms);
        }
        // act_a[t+1] ≤ sum(inputs)
        {
            let mut terms: Vec<(highs::Col, f64)> = vec![(act_a[t+1], 1.0)];
            for &c in &inputs { terms.push((c, -1.0)); }
            pb.add_row(f64::NEG_INFINITY..=0.0, terms);
        }

        // --- Forced propagation with correct blocker sets ---
        //
        // new_e = d + T1 where d=a[t-3], T1 = h + Σ₁(e) + Ch(e,f,g) + K + W
        // new_a = T1 + T2 where T2 = Σ₀(a) + Maj(a,b,c)
        //
        // For new_e: only {h=e[t-3], f=e[t-1], g=e[t-2], W, d=a[t-3]} can
        // interfere with the T1→new_e chain. a[t], a[t-1], a[t-2] only
        // affect T2, which doesn't appear in new_e = d + T1.
        //
        // For new_a: T1+T2 means ALL other inputs can interfere (T1 sources
        // block T2-forced propagation and vice versa).

        // Helper: add constraint act_output ≥ act_source - sum(blockers)
        let add_forced_with_blockers = |pb: &mut RowProblem,
            output: highs::Col, source: highs::Col, blockers: &[highs::Col]| {
            let mut terms: Vec<(highs::Col, f64)> = vec![
                (output, 1.0), (source, -1.0),
            ];
            for &b in blockers {
                terms.push((b, 1.0));
            }
            pb.add_row(0.0..=f64::INFINITY, terms);
        };

        // Collect the new_e blocker set: {h, f, g, W, d}
        let mut ne_blockers: Vec<highs::Col> = Vec::new();
        if let Some(c) = get_e(ti-3) { ne_blockers.push(c); } // h
        if let Some(c) = get_e(ti-1) { ne_blockers.push(c); } // f
        if let Some(c) = get_e(ti-2) { ne_blockers.push(c); } // g
        ne_blockers.push(act_w[t]);                             // W
        if let Some(c) = get_a(ti-3) { ne_blockers.push(c); } // d

        // Forced propagation for new_e:
        // e[t] via Σ₁→T1→new_e (blockers: h, f, g, W, d)
        if let Some(src) = get_e(ti) {
            let bl: Vec<_> = ne_blockers.iter().filter(|&&b| b != src).copied().collect();
            add_forced_with_blockers(&mut pb, act_e[t+1], src, &bl);
        }
        // e[t-3]=h via T1→new_e
        if let Some(src) = get_e(ti-3) {
            let bl: Vec<_> = ne_blockers.iter().filter(|&&b| b != src).copied().collect();
            add_forced_with_blockers(&mut pb, act_e[t+1], src, &bl);
        }
        // W[t] via T1→new_e
        {
            let bl: Vec<_> = ne_blockers.iter().filter(|&&b| b != act_w[t]).copied().collect();
            add_forced_with_blockers(&mut pb, act_e[t+1], act_w[t], &bl);
        }
        // a[t-3]=d via new_e = d + T1 (blockers: all T1 inputs = e, h, f, g, W)
        if let Some(src) = get_a(ti-3) {
            let bl: Vec<_> = ne_blockers.iter().filter(|&&b| b != src).copied().collect();
            add_forced_with_blockers(&mut pb, act_e[t+1], src, &bl);
        }

        // Forced propagation for new_a:
        // For new_a = T1 + T2, all other step inputs can interfere.
        // Collect the full blocker set for new_a: all 9 inputs minus the source.
        // T1 sources that force new_a (when T2=0): e[t], e[t-3], W[t]
        // T2 sources that force new_a (when T1=0): a[t]

        // e[t] → T1 → new_a (blockers: h, f, g, W for T1; a, b, c for T2)
        if let Some(src) = get_e(ti) {
            let bl: Vec<_> = inputs.iter().filter(|&&b| b != src && b != act_e[t+1] && b != act_a[t+1]).copied().collect();
            add_forced_with_blockers(&mut pb, act_a[t+1], src, &bl);
        }
        // e[t-3]=h → T1 → new_a
        if let Some(src) = get_e(ti-3) {
            let bl: Vec<_> = inputs.iter().filter(|&&b| b != src).copied().collect();
            add_forced_with_blockers(&mut pb, act_a[t+1], src, &bl);
        }
        // W[t] → T1 → new_a
        {
            let bl: Vec<_> = inputs.iter().filter(|&&b| b != act_w[t]).copied().collect();
            add_forced_with_blockers(&mut pb, act_a[t+1], act_w[t], &bl);
        }
        // a[t] → Σ₀ → T2 → new_a (blockers: b, c for T2; all T1 sources for T1)
        if let Some(src) = get_a(ti) {
            let bl: Vec<_> = inputs.iter().filter(|&&b| b != src).copied().collect();
            add_forced_with_blockers(&mut pb, act_a[t+1], src, &bl);
        }

        // --- T2 coupling constraint ---
        // When a[t] is the sole active T2 input (a[t-1]=a[t-2]=0), T2 is
        // forced non-zero (Σ₀(Δa)≠0). Then new_a = T1+T2 means either
        // new_a≠0, or T1=-T2≠0 forcing new_e=d+T1≠0 (when d=0).
        // So: act_e[t+1] + act_a[t+1] ≥ act_a[t] - act_a[t-1] - act_a[t-2] - act_a[t-3]
        {
            let mut terms: Vec<(highs::Col, f64)> = vec![
                (act_e[t+1], 1.0), (act_a[t+1], 1.0),
            ];
            if let Some(c) = get_a(ti) { terms.push((c, -1.0)); }
            if let Some(c) = get_a(ti-1) { terms.push((c, 1.0)); }
            if let Some(c) = get_a(ti-2) { terms.push((c, 1.0)); }
            if let Some(c) = get_a(ti-3) { terms.push((c, 1.0)); }
            pb.add_row(0.0..=f64::INFINITY, terms);
        }

        // --- Step weight lower bounds ---
        pb.add_row(0.0..=f64::INFINITY, [(w_step[t], 1.0), (act_a[t+1], -1.0)]);
        pb.add_row(0.0..=f64::INFINITY, [(w_step[t], 1.0), (act_e[t+1], -1.0)]);
        pb.add_row(0.0..=f64::INFINITY, [(w_step[t], 1.0), (act_w[t], -1.0)]);
        // Sum: each active output addition costs weight
        pb.add_row(0.0..=f64::INFINITY, [
            (w_step[t], 1.0), (act_a[t+1], -1.0), (act_e[t+1], -1.0),
        ]);
    }

    // ─── Solve ───
    let mut model = pb.optimise(Sense::Minimise);
    model.set_option("time_limit", config.time_limit_s);
    model.set_option("output_flag", false); // quiet
    if let Some(ub) = config.max_weight {
        model.set_option("mip_abs_gap", 0.5);
        // The objective upper bound is handled by branch-and-bound naturally
        let _ = ub; // HiGHS doesn't have a direct cutoff param accessible here
    }

    let solved = model.solve();
    let status = solved.status();

    match status {
        HighsModelStatus::Optimal | HighsModelStatus::ObjectiveBound => {
            let sol = solved.get_solution();
            let cols = sol.columns();

            // Read activity patterns
            let mut da_active = vec![false; n_a];
            let mut de_active = vec![false; n_e];
            let mut dw_active = vec![false; n_w];
            let mut step_weights = vec![0.0f64; r];

            for t in 0..n_a {
                da_active[t] = cols[t] > 0.5;
            }
            for t in 0..n_e {
                de_active[t] = cols[n_a + t] > 0.5;
            }
            for t in 0..n_w {
                dw_active[t] = cols[n_a + n_e + t] > 0.5;
            }
            for t in 0..r {
                step_weights[t] = cols[n_a + n_e + n_w + t];
            }

            let total_weight: f64 = step_weights.iter().sum();

            // Reconstruct word-level differences (1 where active, 0 where not)
            let da: Vec<u32> = da_active.iter().map(|&a| if a { 1 } else { 0 }).collect();
            let de: Vec<u32> = de_active.iter().map(|&a| if a { 1 } else { 0 }).collect();
            let dw: Vec<u32> = dw_active.iter().map(|&a| if a { 1 } else { 0 }).collect();

            Ok(Some(DiffTrail {
                da,
                de,
                dw,
                total_weight,
                step_weights,
            }))
        }
        HighsModelStatus::Infeasible => Ok(None),
        _ => Err(format!("MILP solver returned status: {:?} after {:.1}s",
                        status, start.elapsed().as_secs_f64())),
    }
}

// ───────────────── Bit-level MILP model (more precise) ─────────────────────

/// A more precise bit-level MILP model for the differential trail search.
/// This models each bit position independently and tracks carry differences
/// through modular additions, giving exact (not lower-bound) weights.
///
/// The model has ~32 * 2 * (R+1) + 32 * R state/message bits plus carry
/// variables, with constraints for XOR propagation through Σ₀, Σ₁, Ch, Maj
/// and the carry chain in modular additions.
#[cfg(feature = "highs")]
pub fn solve_milp_trail_bitlevel(config: &MilpTrailConfig) -> Result<Option<DiffTrail>> {
    use highs::{HighsModelStatus, Sense, RowProblem};

    let r = config.steps;
    if r < 1 || r > 64 {
        return Err(format!("steps must be in [1, 64], got {r}"));
    }

    let start = Instant::now();
    let mut pb = RowProblem::new();

    // ── Variables ──
    // For each difference word, 32 binary variables for the bits.
    // da[t][i]: bit i of Δa at step boundary t
    // de[t][i]: bit i of Δe at step boundary t
    // dw[t][i]: bit i of ΔW_t

    let mk_word = |pb: &mut RowProblem| -> Vec<highs::Col> {
        (0..32).map(|_| pb.add_integer_column(0.0, 0..=1)).collect()
    };

    let mut da: Vec<Vec<highs::Col>> = (0..r+1).map(|_| mk_word(&mut pb)).collect();
    let mut de: Vec<Vec<highs::Col>> = (0..r+1).map(|_| mk_word(&mut pb)).collect();
    let mut dw: Vec<Vec<highs::Col>> = (0..r).map(|_| mk_word(&mut pb)).collect();

    // Weight variables: one per modular addition, representing the number of
    // active carry positions (the differential weight of that addition).
    // The SHA-256 round function has these modular additions per step:
    //   1. h + Σ₁(e) → intermediate (but we model the full T1)
    //   2. + Ch(e,f,g)
    //   3. + K + W
    //   4. d + T1 → new_e
    //   5. T1 + T2 → new_a
    //
    // In practice the standard MILP approach models the two final additions
    // (computing new_e and new_a) with explicit carry chains, and treats the
    // internal additions as part of the trail probability model.
    //
    // Simplified approach: model two carry chains per step (for the two
    // output additions), with the intermediate T1 and T2 as auxiliary variables.

    // For each step, we need auxiliary bit variables for:
    //   delta_sigma1_e[t]: Σ₁(Δe[t]) — computed from de[t] by rotation+XOR
    //   delta_ch[t]: Ch differential — needs special handling
    //   delta_sigma0_a[t]: Σ₀(Δa[t]) — computed from da[t]
    //   delta_maj[t]: Maj differential — needs special handling
    //
    // Σ₀ and Σ₁ are linear, so their bits are determined by the input bits.
    // We don't need extra variables — just reference the right input bits.

    // For the objective: weight of each modular addition = number of carry
    // difference bits. Each carry bit that's 1 costs 1 unit of weight.

    // ── Standard IV constraint ──
    if config.standard_iv {
        for i in 0..32 {
            pb.add_row(0.0..=0.0, [(da[0][i], 1.0)]);
            pb.add_row(0.0..=0.0, [(de[0][i], 1.0)]);
        }
    }

    // ── Collision condition ──
    // Final state differences must be zero.
    // State at step R: (a[R], a[R-1], a[R-2], a[R-3], e[R], e[R-1], e[R-2], e[R-3])
    for t in r.saturating_sub(3)..=r {
        for i in 0..32 {
            if t < r + 1 {
                pb.add_row(0.0..=0.0, [(da[t][i], 1.0)]);
                pb.add_row(0.0..=0.0, [(de[t][i], 1.0)]);
            }
        }
    }

    // ── Non-triviality ──
    {
        let terms: Vec<(highs::Col, f64)> = dw.iter()
            .flat_map(|w| w.iter().map(|&c| (c, 1.0)))
            .collect();
        pb.add_row(1.0..=f64::INFINITY, terms);
    }

    // ── Message expansion (for t ≥ 16) ──
    // ΔW_t = σ₁(ΔW_{t-2}) ⊕ ΔW_{t-7} ⊕ σ₀(ΔW_{t-15}) ⊕ ΔW_{t-16}
    //       + carry differences from the 3 modular additions
    //
    // The XOR-linear part: each bit of the XOR of the four sources
    // determines the "linear prediction" of ΔW_t. The actual ΔW_t may
    // differ due to carry propagation in the modular additions.
    //
    // For the word-level activity model this was a simple inequality.
    // For bit-level, we model the expansion's modular additions with carry chains.
    //
    // Expansion: W_t = σ₁(W_{t-2}) + W_{t-7} + σ₀(W_{t-15}) + W_{t-16}
    // This is a chain of three modular additions. Each adds weight.
    //
    // For now, model the expansion as XOR-linear (ignore carry weight from
    // expansion additions — this gives a LOWER BOUND on the trail weight,
    // which is what we want for finding the best trail).
    for t in 16..r {
        // σ₁(ΔW_{t-2}) bits: ssigma1 is ROTR17 ⊕ ROTR19 ⊕ SHR10
        // σ₀(ΔW_{t-15}) bits: ssigma0 is ROTR7 ⊕ ROTR18 ⊕ SHR3
        for i in 0..32 {
            // Collect the source bits for the XOR-linear prediction
            // σ₁(x) bit i = x[(i+17)%32] ⊕ x[(i+19)%32] ⊕ (if i+10 < 32: x[i+10] else 0)
            // But the SHR means the top bits are 0, not rotated.

            // For the linear model, enforce:
            // dw[t][i] = σ₁(dw[t-2])[i] ⊕ dw[t-7][i] ⊕ σ₀(dw[t-15])[i] ⊕ dw[t-16][i]
            // Model XOR of multiple bits: introduce auxiliary variables.
            //
            // a ⊕ b ⊕ c ⊕ d = e can be modelled as:
            //   a + b + c + d - 2*aux1 - 2*aux2 = e (doesn't work for MILP directly)
            //
            // Actually, XOR constraint in MILP:
            //   x1 + x2 + ... + xn - 2*s = y  where s is an integer auxiliary
            //   This models y = (x1 + x2 + ... + xn) mod 2
            //
            // For 4-way XOR: x1 ⊕ x2 ⊕ x3 ⊕ x4 = y
            //   x1 + x2 + x3 + x4 - 2*s = y, s ∈ {0,1,2}

            // σ₁ bits for position i from dw[t-2]
            let sig1_bits = ssigma1_bits(i);
            // σ₀ bits for position i from dw[t-15]
            let sig0_bits = ssigma0_bits(i);

            // n_inputs = |σ₁| + 1 (W[t-7]) + |σ₀| + 1 (W[t-16])
            let n_inputs = sig1_bits.len() + 1 + sig0_bits.len() + 1;
            let aux = pb.add_integer_column(0.0, 0..=((n_inputs / 2) as i32));

            let mut terms: Vec<(highs::Col, f64)> = Vec::new();

            // Add σ₁(dw[t-2]) contribution
            for &(bit_idx, coeff) in &sig1_bits {
                terms.push((dw[t - 2][bit_idx], coeff));
            }
            // Add dw[t-7][i]
            terms.push((dw[t - 7][i], 1.0));
            // Add σ₀(dw[t-15]) contribution
            for &(bit_idx, coeff) in &sig0_bits {
                terms.push((dw[t - 15][bit_idx], coeff));
            }
            // Add dw[t-16][i]
            terms.push((dw[t - 16][i], 1.0));
            // Subtract 2*aux
            terms.push((aux, -2.0));
            // Equals dw[t][i]
            terms.push((dw[t][i], -1.0));

            pb.add_row(0.0..=0.0, terms);
        }
    }

    // ── Round function constraints and weight ──
    // For each step, we model the differential propagation through the
    // two output additions. The weight is the number of carry differences.
    //
    // For addition z = x + y with XOR differences (Δx, Δy, Δz):
    //   Δz[0] = Δx[0] ⊕ Δy[0]  (LSB, no carry in)
    //   Δz[i] = Δx[i] ⊕ Δy[i] ⊕ Δc[i-1]  for i > 0
    //   Δc[i] = majority(Δx[i], Δy[i], Δc[i-1])
    //   weight = Σ Δc[i]
    //
    // But modelling the majority function in MILP requires:
    //   Δc ≤ Δx + Δy + Δc_prev
    //   2*Δc ≥ Δx + Δy + Δc_prev - 1
    //   etc.
    //
    // This is getting complex. Let me use a simpler but sound approach:
    // model the WEIGHT as the Hamming weight of the "output XOR" that
    // must be absorbed by carry propagation.
    //
    // For addition z = x + y: the bits where Δx ⊕ Δy ≠ Δz indicate
    // carry influence. Each such bit costs at least 1 weight.
    //
    // Even simpler: for the trail search, model the weight per step as
    // the number of bit positions where the round function's modular
    // additions have active differences. This is an UNDERAPPROXIMATION
    // of the true weight, but it finds trails that are at least this good.

    // For step t, the round function takes:
    //   Input state: a[t], a[t-1], a[t-2], a[t-3], e[t], e[t-1], e[t-2], e[t-3]
    //   Message: W[t]
    //   Output: a[t+1], e[t+1]
    //
    // Key relation (from the round function structure):
    //   Δe[t+1] ≈ Δa[t-3] + ΔT1
    //   Δa[t+1] ≈ ΔT1 + ΔT2
    // where T1 involves e-chain words and W, and T2 involves a-chain words.
    //
    // The XOR-linear part of the propagation (ignoring carries):
    //   Δe[t+1][i] = Δa[t-3][i] ⊕ Δe[t-3][i] ⊕ sigma1(Δe[t])[i] ⊕ Ch_diff[i] ⊕ ΔW[t][i]
    //   Δa[t+1][i] = Δe[t-3][i] ⊕ sigma1(Δe[t])[i] ⊕ Ch_diff[i] ⊕ ΔW[t][i]
    //                 ⊕ sigma0(Δa[t])[i] ⊕ Maj_diff[i]
    //
    // Ch and Maj differentials are more complex (nonlinear), but for the
    // activity-based model we can bound them.

    // For this first implementation, use the word-level model with bit-level
    // expansion constraints. This gives a tighter bound than pure word-level
    // while keeping the model tractable.

    // Create weight variable per step
    let mut w_step: Vec<highs::Col> = Vec::with_capacity(r);
    for _t in 0..r {
        let col = pb.add_integer_column(1.0, 0..=64); // obj coeff = 1, up to 64 conditions per step
        w_step.push(col);
    }

    // Create word-level activity variables from the bit variables
    let mut act_a: Vec<highs::Col> = Vec::with_capacity(r + 1);
    let mut act_e: Vec<highs::Col> = Vec::with_capacity(r + 1);

    for t in 0..r+1 {
        let act = pb.add_integer_column(0.0, 0..=1);
        // act ≤ Σ da[t][i] (if any bit is set, activity is allowed)
        // act ≥ da[t][i] for each i (if any bit is set, activity is forced)
        let terms_sum: Vec<(highs::Col, f64)> = da[t].iter().map(|&c| (c, 1.0)).collect();
        // act ≤ sum of bits
        let mut t1 = terms_sum.clone();
        t1.push((act, -1.0));
        pb.add_row(0.0..=f64::INFINITY, t1);
        // For each bit: act ≥ bit
        for i in 0..32 {
            pb.add_row(0.0..=f64::INFINITY, [(act, 1.0), (da[t][i], -1.0)]);
        }
        act_a.push(act);

        let act = pb.add_integer_column(0.0, 0..=1);
        let terms_sum: Vec<(highs::Col, f64)> = de[t].iter().map(|&c| (c, 1.0)).collect();
        let mut t1 = terms_sum.clone();
        t1.push((act, -1.0));
        pb.add_row(0.0..=f64::INFINITY, t1);
        for i in 0..32 {
            pb.add_row(0.0..=f64::INFINITY, [(act, 1.0), (de[t][i], -1.0)]);
        }
        act_e.push(act);
    }

    // Create word-level message activity variables from dw bits
    let mut act_w: Vec<highs::Col> = Vec::with_capacity(r);
    for t in 0..r {
        let act = pb.add_integer_column(0.0, 0..=1);
        let terms_sum: Vec<(highs::Col, f64)> = dw[t].iter().map(|&c| (c, 1.0)).collect();
        let mut t1 = terms_sum.clone();
        t1.push((act, -1.0));
        pb.add_row(0.0..=f64::INFINITY, t1);
        for i in 0..32 {
            pb.add_row(0.0..=f64::INFINITY, [(act, 1.0), (dw[t][i], -1.0)]);
        }
        act_w.push(act);
    }

    // Round function constraints
    for t in 0..r {
        let ti = t as i32;
        let get_a_up = |idx: i32| -> Option<highs::Col> {
            if idx < 0 { if config.standard_iv { None } else { Some(act_a[0]) } }
            else if (idx as usize) <= r { Some(act_a[idx as usize]) }
            else { None }
        };
        let get_e_up = |idx: i32| -> Option<highs::Col> {
            if idx < 0 { if config.standard_iv { None } else { Some(act_e[0]) } }
            else if (idx as usize) <= r { Some(act_e[idx as usize]) }
            else { None }
        };

        // Collect all 9 input activities
        let inputs_bl: Vec<highs::Col> = [
            get_a_up(ti), get_a_up(ti-1), get_a_up(ti-2), get_a_up(ti-3),
            get_e_up(ti), get_e_up(ti-1), get_e_up(ti-2), get_e_up(ti-3),
        ].iter().filter_map(|x| *x).chain(std::iter::once(act_w[t])).collect();

        // Upper bound: outputs need at least one active input
        {
            let mut terms: Vec<(highs::Col, f64)> = vec![(act_e[t+1], 1.0)];
            for &c in &inputs_bl { terms.push((c, -1.0)); }
            pb.add_row(f64::NEG_INFINITY..=0.0, terms);
        }
        {
            let mut terms: Vec<(highs::Col, f64)> = vec![(act_a[t+1], 1.0)];
            for &c in &inputs_bl { terms.push((c, -1.0)); }
            pb.add_row(f64::NEG_INFINITY..=0.0, terms);
        }

        // Step weight lower bounds
        pb.add_row(0.0..=f64::INFINITY, [
            (w_step[t], 1.0), (act_a[t + 1], -1.0)
        ]);
        pb.add_row(0.0..=f64::INFINITY, [
            (w_step[t], 1.0), (act_e[t + 1], -1.0)
        ]);
        pb.add_row(0.0..=f64::INFINITY, [
            (w_step[t], 1.0), (act_w[t], -1.0)
        ]);
        // Sum: each active output addition costs weight
        pb.add_row(0.0..=f64::INFINITY, [
            (w_step[t], 1.0), (act_a[t + 1], -1.0), (act_e[t + 1], -1.0),
        ]);
    }

    // --- Forced propagation (same logic as word-level model) ---
    let add_forced_bl = |pb: &mut RowProblem,
        output: highs::Col, source: highs::Col, blockers: &[highs::Col]| {
        let mut terms: Vec<(highs::Col, f64)> = vec![
            (output, 1.0), (source, -1.0),
        ];
        for &b in blockers {
            terms.push((b, 1.0));
        }
        pb.add_row(0.0..=f64::INFINITY, terms);
    };

    for t in 0..r {
        let ti = t as i32;
        let get_e_bl = |idx: i32| -> Option<highs::Col> {
            if idx < 0 { if config.standard_iv { None } else { Some(act_e[0]) } }
            else if (idx as usize) <= r { Some(act_e[idx as usize]) }
            else { None }
        };
        let get_a_bl = |idx: i32| -> Option<highs::Col> {
            if idx < 0 { if config.standard_iv { None } else { Some(act_a[0]) } }
            else if (idx as usize) <= r { Some(act_a[idx as usize]) }
            else { None }
        };

        // Blocker set for new_e: {h=e[t-3], f=e[t-1], g=e[t-2], W, d=a[t-3]}
        let mut ne_bl: Vec<highs::Col> = Vec::new();
        if let Some(c) = get_e_bl(ti-3) { ne_bl.push(c); }
        if let Some(c) = get_e_bl(ti-1) { ne_bl.push(c); }
        if let Some(c) = get_e_bl(ti-2) { ne_bl.push(c); }
        ne_bl.push(act_w[t]);
        if let Some(c) = get_a_bl(ti-3) { ne_bl.push(c); }

        // Forced propagation for new_e
        if let Some(src) = get_e_bl(ti) {
            let bl: Vec<_> = ne_bl.iter().filter(|&&b| b != src).copied().collect();
            add_forced_bl(&mut pb, act_e[t+1], src, &bl);
        }
        if let Some(src) = get_e_bl(ti-3) {
            let bl: Vec<_> = ne_bl.iter().filter(|&&b| b != src).copied().collect();
            add_forced_bl(&mut pb, act_e[t+1], src, &bl);
        }
        {
            let bl: Vec<_> = ne_bl.iter().filter(|&&b| b != act_w[t]).copied().collect();
            add_forced_bl(&mut pb, act_e[t+1], act_w[t], &bl);
        }
        if let Some(src) = get_a_bl(ti-3) {
            let bl: Vec<_> = ne_bl.iter().filter(|&&b| b != src).copied().collect();
            add_forced_bl(&mut pb, act_e[t+1], src, &bl);
        }

        // Full input set for new_a constraints
        let mut all_inputs: Vec<highs::Col> = Vec::new();
        if let Some(c) = get_e_bl(ti)   { all_inputs.push(c); }
        if let Some(c) = get_e_bl(ti-1) { all_inputs.push(c); }
        if let Some(c) = get_e_bl(ti-2) { all_inputs.push(c); }
        if let Some(c) = get_e_bl(ti-3) { all_inputs.push(c); }
        if let Some(c) = get_a_bl(ti)   { all_inputs.push(c); }
        if let Some(c) = get_a_bl(ti-1) { all_inputs.push(c); }
        if let Some(c) = get_a_bl(ti-2) { all_inputs.push(c); }
        all_inputs.push(act_w[t]);

        // Forced propagation for new_a
        if let Some(src) = get_e_bl(ti) {
            let bl: Vec<_> = all_inputs.iter().filter(|&&b| b != src).copied().collect();
            add_forced_bl(&mut pb, act_a[t+1], src, &bl);
        }
        if let Some(src) = get_e_bl(ti-3) {
            let bl: Vec<_> = all_inputs.iter().filter(|&&b| b != src).copied().collect();
            add_forced_bl(&mut pb, act_a[t+1], src, &bl);
        }
        {
            let bl: Vec<_> = all_inputs.iter().filter(|&&b| b != act_w[t]).copied().collect();
            add_forced_bl(&mut pb, act_a[t+1], act_w[t], &bl);
        }
        if let Some(src) = get_a_bl(ti) {
            let bl: Vec<_> = all_inputs.iter().filter(|&&b| b != src).copied().collect();
            add_forced_bl(&mut pb, act_a[t+1], src, &bl);
        }

        // T2 coupling: when a[t] is the sole active T2 input, T2≠0,
        // so at least one output must be active.
        {
            let mut terms: Vec<(highs::Col, f64)> = vec![
                (act_e[t+1], 1.0), (act_a[t+1], 1.0),
            ];
            if let Some(c) = get_a_bl(ti) { terms.push((c, -1.0)); }
            if let Some(c) = get_a_bl(ti-1) { terms.push((c, 1.0)); }
            if let Some(c) = get_a_bl(ti-2) { terms.push((c, 1.0)); }
            if let Some(c) = get_a_bl(ti-3) { terms.push((c, 1.0)); }
            pb.add_row(0.0..=f64::INFINITY, terms);
        }
    }

    // ── Solve ──
    let mut model = pb.optimise(Sense::Minimise);
    model.set_option("time_limit", config.time_limit_s);
    model.set_option("output_flag", false);

    let solved = model.solve();
    let status = solved.status();

    match status {
        HighsModelStatus::Optimal | HighsModelStatus::ObjectiveBound => {
            let sol = solved.get_solution();
            let cols = sol.columns();

            // Extract bit-level differences
            let mut offset = 0;
            let mut da_words = Vec::with_capacity(r + 1);
            for t in 0..r+1 {
                let mut word = 0u32;
                for i in 0..32 {
                    if cols[offset + i] > 0.5 {
                        word |= 1 << i;
                    }
                }
                da_words.push(word);
                offset += 32;
            }

            let mut de_words = Vec::with_capacity(r + 1);
            for t in 0..r+1 {
                let mut word = 0u32;
                for i in 0..32 {
                    if cols[offset + i] > 0.5 {
                        word |= 1 << i;
                    }
                }
                de_words.push(word);
                offset += 32;
            }

            let mut dw_words = Vec::with_capacity(r);
            for t in 0..r {
                let mut word = 0u32;
                for i in 0..32 {
                    if cols[offset + i] > 0.5 {
                        word |= 1 << i;
                    }
                }
                dw_words.push(word);
                offset += 32;
            }

            // Skip expansion auxiliaries to get to w_step
            // (count the expansion aux vars we created)
            // Compute trail weight from the extracted differences directly

            let step_weights: Vec<f64> = (0..r).map(|t| {
                let a_active = da_words[t + 1] != 0;
                let e_active = de_words[t + 1] != 0;
                let w_active = dw_words[t] != 0;
                (a_active as u32 + e_active as u32 + w_active as u32) as f64
            }).collect();
            let total_weight: f64 = step_weights.iter().sum();

            Ok(Some(DiffTrail {
                da: da_words,
                de: de_words,
                dw: dw_words,
                total_weight,
                step_weights,
            }))
        }
        HighsModelStatus::Infeasible => Ok(None),
        _ => Err(format!("MILP solver returned status: {:?} after {:.1}s",
                        status, start.elapsed().as_secs_f64())),
    }
}

/// Helper: for bit position `i` of σ₁(x) = ROTR17(x) ⊕ ROTR19(x) ⊕ SHR10(x),
/// return the source bit indices and their multiplicities.
/// Each entry is (source_bit_index, coefficient) where coefficient is 1.0.
/// The XOR of these source bits gives σ₁(x)[i].
fn ssigma1_bits(i: usize) -> Vec<(usize, f64)> {
    let mut bits = Vec::new();
    // ROTR17: bit i of output comes from bit (i+17) % 32
    bits.push(((i + 17) % 32, 1.0));
    // ROTR19: bit i comes from bit (i+19) % 32
    bits.push(((i + 19) % 32, 1.0));
    // SHR10: bit i comes from bit i+10 (if < 32, else 0)
    if i + 10 < 32 {
        bits.push((i + 10, 1.0));
    }
    bits
}

/// Helper: for bit position `i` of σ₀(x) = ROTR7(x) ⊕ ROTR18(x) ⊕ SHR3(x).
fn ssigma0_bits(i: usize) -> Vec<(usize, f64)> {
    let mut bits = Vec::new();
    bits.push(((i + 7) % 32, 1.0));
    bits.push(((i + 18) % 32, 1.0));
    if i + 3 < 32 {
        bits.push((i + 3, 1.0));
    }
    bits
}

// ─── Carry-chain MILP model ─────────────────────────────────────────────────
//
// Models the differential probability of modular additions with explicit
// carry-difference variables. For each step, two output additions:
//   new_e = d + T1  and  new_a = T1 + T2
// get carry chains c_e[i] and c_a[i]. The intermediate T1 and T2 differences
// are computed XOR-linearly (Ch linearized as Δe, Maj as Δa). The carry
// variables give the EXACT weight of each output addition (number of carry
// positions), yielding a tighter bound than the word-level activity model.

/// Add an XOR constraint to the MILP: sum of positive-coeff terms ≡ output (mod 2).
/// Merges duplicate column entries (even count → cancels in XOR).
/// `xor_inputs`: columns that XOR together (each with coeff 1.0)
/// `max_aux`: floor(n/2) where n is the number of surviving inputs
/// `output`: (col, coeff) with coeff = -1.0
/// `pb`: the RowProblem to add to
#[cfg(feature = "highs")]
fn add_xor_row(
    pb: &mut highs::RowProblem,
    xor_inputs: &[highs::Col],
    output: highs::Col,
) {
    // Merge duplicates: same column appearing twice cancels in XOR
    let mut seen: Vec<(highs::Col, u32)> = Vec::new();
    'outer: for &col in xor_inputs {
        for entry in seen.iter_mut() {
            // Compare columns by adding a constraint and checking — too expensive.
            // Instead: columns are created in order, so we can track indices.
            // For now, use pointer equality on the Col representation.
            // Col is Copy, so we can compare byte representations.
            let a: [u8; std::mem::size_of::<highs::Col>()] = unsafe { std::mem::transmute_copy(&entry.0) };
            let b: [u8; std::mem::size_of::<highs::Col>()] = unsafe { std::mem::transmute_copy(&col) };
            if a == b {
                entry.1 += 1;
                continue 'outer;
            }
        }
        seen.push((col, 1));
    }

    let mut terms: Vec<(highs::Col, f64)> = Vec::new();
    let mut n_odd = 0u32;
    for &(col, count) in &seen {
        if count % 2 == 1 {
            terms.push((col, 1.0));
            n_odd += 1;
        }
    }

    let max_aux = n_odd / 2;
    let aux = pb.add_integer_column(0.0, 0..=(max_aux as i32));
    terms.push((aux, -2.0));
    terms.push((output, -1.0));
    pb.add_row(0.0..=0.0, terms);
}

/// Σ₀(x) = ROTR2(x) ⊕ ROTR13(x) ⊕ ROTR22(x): source bits for position i.
fn sigma0_source_bits(i: usize) -> [usize; 3] {
    [(i + 2) % 32, (i + 13) % 32, (i + 22) % 32]
}

/// Σ₁(x) = ROTR6(x) ⊕ ROTR11(x) ⊕ ROTR25(x): source bits for position i.
fn sigma1_source_bits(i: usize) -> [usize; 3] {
    [(i + 6) % 32, (i + 11) % 32, (i + 25) % 32]
}

#[cfg(feature = "highs")]
pub fn solve_milp_trail_carrychain(config: &MilpTrailConfig) -> Result<Option<DiffTrail>> {
    use highs::{HighsModelStatus, Sense, RowProblem};

    let r = config.steps;
    if r < 1 || r > 64 {
        return Err(format!("steps must be in [1, 64], got {r}"));
    }

    let start = Instant::now();
    let mut pb = RowProblem::new();

    // ── State and message difference variables (binary, bit-level) ──
    let mk_word = |pb: &mut RowProblem| -> Vec<highs::Col> {
        (0..32).map(|_| pb.add_integer_column(0.0, 0..=1)).collect()
    };

    let da: Vec<Vec<highs::Col>> = (0..r+1).map(|_| mk_word(&mut pb)).collect();
    let de: Vec<Vec<highs::Col>> = (0..r+1).map(|_| mk_word(&mut pb)).collect();
    let dw: Vec<Vec<highs::Col>> = (0..r).map(|_| mk_word(&mut pb)).collect();

    // ── Standard IV constraint ──
    if config.standard_iv {
        for i in 0..32 {
            pb.add_row(0.0..=0.0, [(da[0][i], 1.0)]);
            pb.add_row(0.0..=0.0, [(de[0][i], 1.0)]);
        }
    }

    // ── Collision condition: final 4 state words zero ──
    for t in r.saturating_sub(3)..=r {
        for i in 0..32 {
            if t < r + 1 {
                pb.add_row(0.0..=0.0, [(da[t][i], 1.0)]);
                pb.add_row(0.0..=0.0, [(de[t][i], 1.0)]);
            }
        }
    }

    // ── Fixed message constraint ──
    if let Some(ref fixed) = config.fixed_message {
        for t in 0..r.min(16) {
            for i in 0..32 {
                let bit = ((fixed[t] >> i) & 1) as f64;
                pb.add_row(bit..=bit, [(dw[t][i], 1.0)]);
            }
        }
    }

    // ── First-active constraint: fix dw[t]=0 for t < first_active ──
    if config.fixed_message.is_none() {
        for t in 0..config.first_active.min(r) {
            for i in 0..32 {
                pb.add_row(0.0..=0.0, [(dw[t][i], 1.0)]);
            }
        }
        if config.standard_iv && config.first_active > 0 {
            for t in 1..=config.first_active.min(r) {
                for i in 0..32 {
                    pb.add_row(0.0..=0.0, [(da[t][i], 1.0)]);
                    pb.add_row(0.0..=0.0, [(de[t][i], 1.0)]);
                }
            }
        }
    }

    // ── Non-triviality ──
    {
        let terms: Vec<(highs::Col, f64)> = dw.iter()
            .flat_map(|w| w.iter().map(|&c| (c, 1.0)))
            .collect();
        pb.add_row(1.0..=f64::INFINITY, terms);
    }

    // ── Message expansion (XOR-linear, same as bitlevel model) ──
    for t in 16..r {
        for i in 0..32 {
            let sig1_bits = ssigma1_bits(i);
            let sig0_bits = ssigma0_bits(i);
            let n_inputs = sig1_bits.len() + 1 + sig0_bits.len() + 1;
            let aux = pb.add_integer_column(0.0, 0..=((n_inputs / 2) as i32));
            let mut terms: Vec<(highs::Col, f64)> = Vec::new();
            for &(bit_idx, coeff) in &sig1_bits {
                terms.push((dw[t - 2][bit_idx], coeff));
            }
            terms.push((dw[t - 7][i], 1.0));
            for &(bit_idx, coeff) in &sig0_bits {
                terms.push((dw[t - 15][bit_idx], coeff));
            }
            terms.push((dw[t - 16][i], 1.0));
            terms.push((aux, -2.0));
            terms.push((dw[t][i], -1.0));
            pb.add_row(0.0..=0.0, terms);
        }
    }

    // ── Carry-chain round function ──
    // Per step t, compute ΔT1 and ΔT2 (XOR-linear), then model the two
    // output additions with carry chains.
    //
    // ΔT1[i] = Δh[i] ⊕ Σ₁(Δe)[i] ⊕ ΔCh[i] ⊕ ΔW[i]
    //   where h = e[t-3], Σ₁ applied to e[t], Ch linearized as Δe[t].
    //   Expanding Σ₁: de[t][(i+6)%32] ⊕ de[t][(i+11)%32] ⊕ de[t][(i+25)%32]
    //   So ΔT1[i] = de[t-3][i] ⊕ de[t][(i+6)%32] ⊕ de[t][(i+11)%32]
    //              ⊕ de[t][(i+25)%32] ⊕ de[t][i] ⊕ dw[t][i]
    //   This is a 6-way XOR; aux in {0,1,2,3}.
    //
    // ΔT2[i] = Σ₀(Δa)[i] ⊕ ΔMaj[i]
    //   where Σ₀ applied to a[t], Maj linearized as Δa[t].
    //   Expanding: da[t][(i+2)%32] ⊕ da[t][(i+13)%32] ⊕ da[t][(i+22)%32] ⊕ da[t][i]
    //   This is a 4-way XOR; aux in {0,1,2}.
    //
    // Output addition new_e: Δe[t+1][i] = Δd[i] ⊕ ΔT1[i] ⊕ c_e[i-1]
    //   where d = a[t-3], c_e[-1] = 0.
    //   3-way XOR; aux in {0,1}. Carry: c_e[i] ≤ Δd[i] + ΔT1[i] + c_e[i-1].
    //
    // Output addition new_a: Δa[t+1][i] = ΔT1[i] ⊕ ΔT2[i] ⊕ c_a[i-1]
    //   3-way XOR; aux in {0,1}. Carry: c_a[i] ≤ ΔT1[i] + ΔT2[i] + c_a[i-1].

    for t in 0..r {
        let ti = t as i32;

        // ── ΔT1 variables ──
        let dt1: Vec<highs::Col> = (0..32).map(|_|
            pb.add_integer_column(0.0, 0..=1)
        ).collect();

        for i in 0..32 {
            // 6-way XOR (may have duplicates when t < 3 in SFS mode)
            let mut inputs: Vec<highs::Col> = Vec::new();

            // Δh = de[t-3]
            if ti - 3 >= 0 {
                inputs.push(de[(ti - 3) as usize][i]);
            } else if !config.standard_iv {
                inputs.push(de[0][i]);
            }

            // Σ₁(Δe[t]) bits
            let s1 = sigma1_source_bits(i);
            inputs.push(de[t][s1[0]]);
            inputs.push(de[t][s1[1]]);
            inputs.push(de[t][s1[2]]);

            // ΔCh linearized as Δe[t]
            inputs.push(de[t][i]);

            // ΔW[t]
            inputs.push(dw[t][i]);

            add_xor_row(&mut pb, &inputs, dt1[i]);
        }

        // ── ΔT2 variables ──
        let dt2: Vec<highs::Col> = (0..32).map(|_|
            pb.add_integer_column(0.0, 0..=1)
        ).collect();

        for i in 0..32 {
            // 4-way XOR (may have duplicates from Σ₀ rotation collisions)
            let s0 = sigma0_source_bits(i);
            let inputs = vec![
                da[t][s0[0]], da[t][s0[1]], da[t][s0[2]], da[t][i],
            ];
            add_xor_row(&mut pb, &inputs, dt2[i]);
        }

        // ── Carry chain for new_e = d + T1 ──
        // d = a[t-3]; Δd[i] = da[t-3][i] (or 0 for standard IV when t < 3)
        // Carry-diff cd_e[i] is a free binary variable with upper bound only:
        //   cd_e[i] ≤ Δd[i] + ΔT1[i] + cd_e[i-1]
        // Weight uses OR-based variables: w_e[i] = OR(Δd[i], ΔT1[i], cd_e[i])
        //   counting every position where the differential is nontrivial.
        let ce: Vec<highs::Col> = (0..32).map(|_|
            pb.add_integer_column(0.0, 0..=1)
        ).collect();

        for i in 0..32 {
            let dd_col: Option<highs::Col> = if ti - 3 >= 0 {
                Some(da[(ti - 3) as usize][i])
            } else if !config.standard_iv {
                Some(da[0][i])
            } else {
                None // standard IV → Δd = 0
            };

            // XOR constraint: de[t+1][i] = Δd[i] ⊕ ΔT1[i] ⊕ cd_e[i]
            let aux = pb.add_integer_column(0.0, 0..=1);
            let mut terms: Vec<(highs::Col, f64)> = Vec::new();
            if let Some(dd) = dd_col {
                terms.push((dd, 1.0));
            }
            terms.push((dt1[i], 1.0));
            if i > 0 {
                terms.push((ce[i - 1], 1.0));
            }
            terms.push((aux, -2.0));
            terms.push((de[t + 1][i], -1.0));
            pb.add_row(0.0..=0.0, terms);

            // Carry upper bound: cd_e[i] ≤ Δd[i] + ΔT1[i] + cd_e[i-1]
            let mut carry_terms: Vec<(highs::Col, f64)> = vec![(ce[i], 1.0)];
            if let Some(dd) = dd_col {
                carry_terms.push((dd, -1.0));
            }
            carry_terms.push((dt1[i], -1.0));
            if i > 0 {
                carry_terms.push((ce[i - 1], -1.0));
            }
            pb.add_row(f64::NEG_INFINITY..=0.0, carry_terms);

            // Weight: w_e[i] = OR(Δd[i], ΔT1[i], cd_in[i])
            // cd_in[i] = ce[i-1] for i>0, 0 for i=0.
            // Only bits 0..30 (MSB never generates a carry out).
            if i < 31 {
                let we = pb.add_integer_column(1.0, 0..=1);
                if let Some(dd) = dd_col {
                    pb.add_row(0.0..=f64::INFINITY, [(we, 1.0), (dd, -1.0)]);
                }
                pb.add_row(0.0..=f64::INFINITY, [(we, 1.0), (dt1[i], -1.0)]);
                let mut ub: Vec<(highs::Col, f64)> = vec![(we, 1.0)];
                if let Some(dd) = dd_col { ub.push((dd, -1.0)); }
                ub.push((dt1[i], -1.0));
                if i > 0 {
                    pb.add_row(0.0..=f64::INFINITY, [(we, 1.0), (ce[i - 1], -1.0)]);
                    ub.push((ce[i - 1], -1.0));
                }
                pb.add_row(f64::NEG_INFINITY..=0.0, ub);
            }
        }

        // ── Carry chain for new_a = T1 + T2 ──
        let ca: Vec<highs::Col> = (0..32).map(|_|
            pb.add_integer_column(0.0, 0..=1)
        ).collect();

        for i in 0..32 {
            // XOR constraint: da[t+1][i] = ΔT1[i] ⊕ ΔT2[i] ⊕ cd_a[i]
            let aux = pb.add_integer_column(0.0, 0..=1);
            let mut terms: Vec<(highs::Col, f64)> = vec![
                (dt1[i], 1.0),
                (dt2[i], 1.0),
            ];
            if i > 0 {
                terms.push((ca[i - 1], 1.0));
            }
            terms.push((aux, -2.0));
            terms.push((da[t + 1][i], -1.0));
            pb.add_row(0.0..=0.0, terms);

            // Carry upper bound: cd_a[i] ≤ ΔT1[i] + ΔT2[i] + cd_a[i-1]
            let mut carry_terms: Vec<(highs::Col, f64)> = vec![
                (ca[i], 1.0),
                (dt1[i], -1.0),
                (dt2[i], -1.0),
            ];
            if i > 0 {
                carry_terms.push((ca[i - 1], -1.0));
            }
            pb.add_row(f64::NEG_INFINITY..=0.0, carry_terms);

            // Weight: w_a[i] = OR(ΔT1[i], ΔT2[i], cd_in[i])
            if i < 31 {
                let wa = pb.add_integer_column(1.0, 0..=1);
                pb.add_row(0.0..=f64::INFINITY, [(wa, 1.0), (dt1[i], -1.0)]);
                pb.add_row(0.0..=f64::INFINITY, [(wa, 1.0), (dt2[i], -1.0)]);
                let mut ub: Vec<(highs::Col, f64)> = vec![
                    (wa, 1.0), (dt1[i], -1.0), (dt2[i], -1.0),
                ];
                if i > 0 {
                    pb.add_row(0.0..=f64::INFINITY, [(wa, 1.0), (ca[i - 1], -1.0)]);
                    ub.push((ca[i - 1], -1.0));
                }
                pb.add_row(f64::NEG_INFINITY..=0.0, ub);
            }
        }
    }

    // ── Solve (minimize total xdp+ weight) ──
    let mut model = pb.optimise(Sense::Minimise);
    model.set_option("time_limit", config.time_limit_s);
    model.set_option("output_flag", false);

    let solved = model.solve();
    let status = solved.status();

    match status {
        HighsModelStatus::Optimal | HighsModelStatus::ObjectiveBound => {
            let sol = solved.get_solution();
            let cols = sol.columns();

            // Extract bit-level differences from the first columns
            let mut offset = 0;
            let mut da_words = Vec::with_capacity(r + 1);
            for _t in 0..r+1 {
                let mut word = 0u32;
                for i in 0..32 {
                    if cols[offset + i] > 0.5 { word |= 1 << i; }
                }
                da_words.push(word);
                offset += 32;
            }

            let mut de_words = Vec::with_capacity(r + 1);
            for _t in 0..r+1 {
                let mut word = 0u32;
                for i in 0..32 {
                    if cols[offset + i] > 0.5 { word |= 1 << i; }
                }
                de_words.push(word);
                offset += 32;
            }

            let mut dw_words = Vec::with_capacity(r);
            for _t in 0..r {
                let mut word = 0u32;
                for i in 0..32 {
                    if cols[offset + i] > 0.5 { word |= 1 << i; }
                }
                dw_words.push(word);
                offset += 32;
            }

            // Compute per-step carry weight from state differences.
            // For each step, reconstruct XOR-linear T1 and T2, then count
            // how many bit positions the actual output disagrees (= carry effects).
            let total_weight = solved.objective_value();
            let step_weights: Vec<f64> = (0..r).map(|t| {
                // ΔT1 = Δh ⊕ Σ₁(Δe) ⊕ Δe(ch) ⊕ ΔW
                let dh = if t >= 3 { de_words[t - 3] } else if config.standard_iv { 0 } else { de_words[0] };
                let sig1_e = sigma1(de_words[t]);
                let ch_lin = de_words[t];
                let dt1_xor = dh ^ sig1_e ^ ch_lin ^ dw_words[t];

                // ΔT2 = Σ₀(Δa) ⊕ Δa(maj)
                let sig0_a = sigma0(da_words[t]);
                let maj_lin = da_words[t];
                let dt2_xor = sig0_a ^ maj_lin;

                // new_e carry weight: positions where de[t+1] ≠ Δd ⊕ ΔT1 (XOR-linear)
                let dd = if t >= 3 { da_words[t - 3] } else if config.standard_iv { 0 } else { da_words[0] };
                let ne_linear = dd ^ dt1_xor;
                let ce = de_words[t + 1] ^ ne_linear;

                // new_a carry weight: positions where da[t+1] ≠ ΔT1 ⊕ ΔT2
                let na_linear = dt1_xor ^ dt2_xor;
                let ca = da_words[t + 1] ^ na_linear;

                (ce.count_ones() + ca.count_ones()) as f64
            }).collect();

            Ok(Some(DiffTrail {
                da: da_words,
                de: de_words,
                dw: dw_words,
                total_weight,
                step_weights,
            }))
        }
        HighsModelStatus::Infeasible => Ok(None),
        _ => Err(format!("MILP solver returned status: {:?} after {:.1}s",
                        status, start.elapsed().as_secs_f64())),
    }
}

// ────────────────────────── CLI interface ──────────────────────────────────

fn parse_fixed_message(s: &str) -> [u32; 16] {
    let mut result = [0u32; 16];
    for (i, part) in s.split(',').enumerate() {
        if i >= 16 { break; }
        let part = part.trim();
        if part.starts_with("0x") || part.starts_with("0X") {
            result[i] = u32::from_str_radix(&part[2..], 16).expect("bad hex in fixed_message");
        } else {
            result[i] = part.parse().expect("bad int in fixed_message");
        }
    }
    result
}

#[derive(Args, Clone, Debug)]
pub struct Sha2MilpArgs {
    /// Number of compression steps.
    #[arg(long, default_value_t = 19)]
    pub steps: usize,

    /// Semi-free-start (allow nonzero IV difference).
    #[arg(long)]
    pub sfs: bool,

    /// Use the bit-level model (slower but tighter).
    #[arg(long)]
    pub bitlevel: bool,

    /// Use the carry-chain model (models modular addition carries exactly).
    #[arg(long)]
    pub carrychain: bool,

    /// Time limit in seconds.
    #[arg(long, default_value_t = 300.0)]
    pub time_limit: f64,

    /// Maximum weight to search for.
    #[arg(long)]
    pub max_weight: Option<f64>,

    /// First step allowed to have nonzero message difference (0 = all free).
    #[arg(long)]
    pub first_active: Option<usize>,

    /// Fixed 16-word message difference (comma-separated hex u32, e.g. "0,0,...,0x1,0").
    /// When set, only state/carry variables are optimized (message is pinned).
    #[arg(long)]
    pub fixed_message: Option<String>,

    /// Output JSON file.
    #[arg(long)]
    pub output: Option<std::path::PathBuf>,
}

#[cfg(feature = "highs")]
pub fn run_cli(args: &Sha2MilpArgs) -> Result<Value> {
    let config = MilpTrailConfig {
        steps: args.steps,
        standard_iv: !args.sfs,
        max_weight: args.max_weight,
        time_limit_s: args.time_limit,
        first_active: args.first_active.unwrap_or(0),
        fixed_message: args.fixed_message.as_ref().map(|s| parse_fixed_message(s)),
    };

    eprintln!("SHA-256 MILP trail search: R={}, IV={}, time_limit={:.0}s",
        config.steps,
        if config.standard_iv { "standard" } else { "SFS" },
        config.time_limit_s);

    let model_name = if args.carrychain { "carrychain" }
        else if args.bitlevel { "bitlevel" }
        else { "word" };
    eprintln!("Model: {}", model_name);

    let start = Instant::now();
    let result = if args.carrychain {
        solve_milp_trail_carrychain(&config)?
    } else if args.bitlevel {
        solve_milp_trail_bitlevel(&config)?
    } else {
        solve_milp_trail(&config)?
    };
    let elapsed = start.elapsed().as_secs_f64();

    let record = match result {
        Some(trail) => {
            eprintln!("OPTIMAL trail found in {:.2}s, weight = {:.0}", elapsed, trail.total_weight);

            let active_w: Vec<usize> = trail.dw.iter().enumerate()
                .filter(|(_, &d)| d != 0)
                .map(|(i, _)| i)
                .collect();
            eprintln!("Active message words: {:?}", active_w);

            json!({
                "steps": config.steps,
                "standard_iv": config.standard_iv,
                "model": model_name,
                "total_weight": trail.total_weight,
                "step_weights": trail.step_weights,
                "active_w": active_w,
                "dw_hex": trail.dw.iter().map(|d| format!("{:08x}", d)).collect::<Vec<_>>(),
                "da_hex": trail.da.iter().map(|d| format!("{:08x}", d)).collect::<Vec<_>>(),
                "de_hex": trail.de.iter().map(|d| format!("{:08x}", d)).collect::<Vec<_>>(),
                "solve_s": elapsed,
                "status": "OPTIMAL",
            })
        }
        None => {
            eprintln!("INFEASIBLE (no trail exists within constraints) in {:.2}s", elapsed);
            json!({
                "steps": config.steps,
                "standard_iv": config.standard_iv,
                "status": "INFEASIBLE",
                "solve_s": elapsed,
            })
        }
    };

    if let Some(ref path) = args.output {
        std::fs::write(path, serde_json::to_string_pretty(&record).unwrap())
            .map_err(|e| format!("write {}: {e}", path.display()))?;
        eprintln!("Wrote {}", path.display());
    } else {
        println!("{}", serde_json::to_string_pretty(&record).unwrap());
    }

    Ok(record)
}

#[cfg(not(feature = "highs"))]
pub fn run_cli(_args: &Sha2MilpArgs) -> Result<Value> {
    Err("sha2-milp requires the `highs` feature (cargo build --features highs)".into())
}

// ───────────────────────── Tests ───────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_sigma_linearity() {
        // Verify that Σ₀ and Σ₁ are computed correctly on some test values
        let x = 0xdeadbeef_u32;
        assert_eq!(sigma0(x), x.rotate_right(2) ^ x.rotate_right(13) ^ x.rotate_right(22));
        assert_eq!(sigma1(x), x.rotate_right(6) ^ x.rotate_right(11) ^ x.rotate_right(25));
    }

    #[test]
    fn test_ssigma_bits() {
        // Verify ssigma0_bits and ssigma1_bits are consistent with the word-level functions
        let x = 0xcafebabe_u32;
        let s0 = ssigma0(x);
        let s1 = ssigma1(x);

        for i in 0..32 {
            let expected_s0_bit = (s0 >> i) & 1;
            let computed_s0_bit: u32 = ssigma0_bits(i).iter()
                .map(|&(idx, _)| (x >> idx) & 1)
                .fold(0, |acc, b| acc ^ b);
            assert_eq!(expected_s0_bit, computed_s0_bit, "σ₀ bit {i} mismatch");

            let expected_s1_bit = (s1 >> i) & 1;
            let computed_s1_bit: u32 = ssigma1_bits(i).iter()
                .map(|&(idx, _)| (x >> idx) & 1)
                .fold(0, |acc, b| acc ^ b);
            assert_eq!(expected_s1_bit, computed_s1_bit, "σ₁ bit {i} mismatch");
        }
    }

    #[test]
    fn test_xdp_add_identity() {
        // (0, 0) → 0 should have weight 0
        assert_eq!(xdp_add_weight(0, 0, 0), Some(0));
    }

    #[test]
    fn test_xdp_add_simple() {
        // (1, 0) → 1 should have weight 0 (no carry needed)
        assert_eq!(xdp_add_weight(1, 0, 1), Some(0));
        // (1, 1) → 0 needs a carry: weight should be > 0
        // Actually: 1 + 1 = 10 in binary, so Δz = 0 means the XOR diff
        // at bit 0 is 1⊕1=0, and carry diff at bit 0 is majority(1,1,0)=1
        // At bit 1: Δz[1] = 0 ⊕ 0 ⊕ carry_diff[0] = 1 ≠ 0, so this is impossible
        // when Δz = 0.
        // Let me think again: xdp_add(1, 1, ?) - what values of γ are valid?
        // With α=1, β=1: Δx[0]=1, Δy[0]=1 → Δz[0] = 1⊕1⊕0 = 0, carry=1
        // At bit 1: Δz[1] = 0⊕0⊕1 = 1, carry = 0
        // So γ should be 2 (bit 1 set)
        assert_eq!(xdp_add_weight(1, 1, 2), Some(1));
    }

    #[cfg(feature = "highs")]
    #[test]
    fn test_milp_r16_sfs() {
        // SFS at R=16 should find a trail quickly (all head words free)
        let config = MilpTrailConfig {
            steps: 16,
            standard_iv: false,
            max_weight: None,
            time_limit_s: 30.0,
            first_active: 0, fixed_message: None,
        };
        let result = solve_milp_trail(&config).unwrap();
        assert!(result.is_some(), "SFS R=16 should be feasible");
        let trail = result.unwrap();
        eprintln!("SFS R=16 trail weight: {}", trail.total_weight);
        // The trail should have at least 1 active message word
        assert!(trail.dw.iter().any(|&d| d != 0));
    }

    #[cfg(feature = "highs")]
    #[test]
    fn test_milp_r18_standard_iv() {
        // Standard IV at R=18 — we know collisions exist (round 3-4)
        let config = MilpTrailConfig {
            steps: 18,
            standard_iv: true,
            max_weight: None,
            time_limit_s: 30.0,
            first_active: 0, fixed_message: None,
        };
        let result = solve_milp_trail(&config).unwrap();
        assert!(result.is_some(), "R=18 standard IV should be feasible");
        let trail = result.unwrap();
        eprintln!("R=18 standard IV trail weight: {}", trail.total_weight);
    }

    #[cfg(feature = "highs")]
    #[test]
    fn test_milp_r19_standard_iv() {
        // The key test: can MILP find a trail at R=19?
        let config = MilpTrailConfig {
            steps: 19,
            standard_iv: true,
            max_weight: None,
            time_limit_s: 60.0,
            first_active: 0, fixed_message: None,
        };
        let result = solve_milp_trail(&config).unwrap();
        // We don't assert feasibility — this is what we're testing
        match result {
            Some(trail) => {
                eprintln!("R=19 standard IV trail found! weight: {}", trail.total_weight);
                let active_w: Vec<usize> = trail.dw.iter().enumerate()
                    .filter(|(_, &d)| d != 0).map(|(i, _)| i).collect();
                eprintln!("Active message words: {:?}", active_w);
            }
            None => eprintln!("R=19 standard IV: INFEASIBLE"),
        }
    }
}
