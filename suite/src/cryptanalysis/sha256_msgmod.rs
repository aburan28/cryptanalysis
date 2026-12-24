//! **SHA-256 message modification engine** — step-by-step differential-trail
//! collision search using sufficient conditions and neutral-bit message
//! modification, the technique behind all published SHA-256 collision attacks
//! beyond ~18 steps (Wang, Mendel-Nad-Schläffer, Stevens-Karpman-Peyrin,
//! Gong-Wei-Zhang-Cheng 2026/3538).
//!
//! The approach:
//! 1. Fix a *signed* (additive) differential characteristic Δ through the
//!    state registers, specifying the signed difference after each step.
//! 2. Derive *sufficient conditions*: bit-level constraints on each state
//!    word that guarantee the differential holds through every modular
//!    addition, Ch and Maj.
//! 3. Use *basic message modification* (BMM): for steps 0..15 where W_t is
//!    free, adjust W_t to satisfy conditions on a_t and e_t directly.
//! 4. Use *advanced message modification* (AMM) / *neutral bits*: for steps
//!    16+, find message bits that can be flipped without disturbing conditions
//!    on earlier steps, then use them probabilistically.

use std::fmt;
use std::path::PathBuf;
use std::time::{Duration, Instant};

use clap::Args;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

use super::sha256_trail_cnf::{IV, K, compress_words, expand};

pub type Result<T> = std::result::Result<T, String>;

// ───────────────────── Differential characteristic ──────────────────────

/// A signed additive differential characteristic for R-step SHA-256.
///
/// For each step t (0..R), specifies the signed difference
/// Δa_t = a'_t - a_t (mod 2^32) and Δe_t = e'_t - e_t (mod 2^32).
///
/// The characteristic also specifies message differences ΔW_t for all t.
/// The chaining value difference is zero (standard IV).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct DiffChar {
    pub steps: usize,
    /// Signed state differences after each step: (Δa_t, Δe_t) for t in 0..steps.
    /// These are additive differences mod 2^32.
    pub delta_a: Vec<u32>,
    pub delta_e: Vec<u32>,
    /// Message word differences ΔW_t = W'_t - W_t for t in 0..steps.
    pub delta_w: Vec<u32>,
}

impl DiffChar {
    /// Verify that the differential is internally consistent:
    /// given the round function structure, check that the state differences
    /// and message differences are compatible.
    pub fn verify_consistency(&self) -> std::result::Result<(), String> {
        if self.delta_a.len() != self.steps {
            return Err(format!("delta_a length {} != steps {}", self.delta_a.len(), self.steps));
        }
        if self.delta_e.len() != self.steps {
            return Err(format!("delta_e length {} != steps {}", self.delta_e.len(), self.steps));
        }
        if self.delta_w.len() != self.steps {
            return Err(format!("delta_w length {} != steps {}", self.delta_w.len(), self.steps));
        }
        // The collision condition: state differences must be zero at the end.
        // For step-reduced collision (no feed-forward needed if both copies
        // use the same IV), the state must agree: Δa_{R-4..R-1} = 0 and
        // Δe_{R-4..R-1} = 0 (the 8-word state encodes the last 4 a's and
        // last 4 e's).
        for i in self.steps.saturating_sub(4)..self.steps {
            if self.delta_a[i] != 0 {
                return Err(format!("collision condition violated: delta_a[{}] = {:#010x} != 0", i, self.delta_a[i]));
            }
            if self.delta_e[i] != 0 {
                return Err(format!("collision condition violated: delta_e[{}] = {:#010x} != 0", i, self.delta_e[i]));
            }
        }
        Ok(())
    }
}

// ───────────────────── Sufficient conditions ────────────────────────────

/// A bit-level condition on a state word.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum BitCond {
    /// Bit must be 0.
    Zero,
    /// Bit must be 1.
    One,
    /// Bit is free (no condition).
    Free,
    /// Bit in second message must equal bit in first (a'[bit] = a[bit]).
    Equal,
    /// Bit in second message must be the complement (a'[bit] = ¬a[bit]).
    Flip,
}

impl fmt::Display for BitCond {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            BitCond::Zero => write!(f, "0"),
            BitCond::One => write!(f, "1"),
            BitCond::Free => write!(f, "-"),
            BitCond::Equal => write!(f, "="),
            BitCond::Flip => write!(f, "!"),
        }
    }
}

/// Conditions on the state words at step t.
/// Each entry is an array of 32 bit conditions (bit 31 = MSB, bit 0 = LSB).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct StepConditions {
    pub step: usize,
    pub a_conds: [BitCond; 32],
    pub e_conds: [BitCond; 32],
}

impl StepConditions {
    pub fn count_conditions(&self) -> usize {
        let mut n = 0;
        for c in &self.a_conds {
            if !matches!(c, BitCond::Free) { n += 1; }
        }
        for c in &self.e_conds {
            if !matches!(c, BitCond::Free) { n += 1; }
        }
        n
    }
}

/// Derive sufficient conditions for a signed differential characteristic.
///
/// For each modular addition a + b = c with differences Δa, Δb, Δc, the
/// sufficient conditions ensure no unexpected carries propagate.
///
/// For the Ch function Ch(e,f,g) = (e & f) ^ (!e & g), the conditions
/// constrain e bits where f_bit != g_bit (those positions where the choice
/// function is active).
///
/// For the Maj function Maj(a,b,c), similarly constrain the majority inputs.
pub fn derive_sufficient_conditions(
    char: &DiffChar,
    cv: [u32; 8],
) -> Vec<StepConditions> {
    let mut conditions = Vec::with_capacity(char.steps);

    // Track actual state values for the first message (we'll need these
    // to determine Ch/Maj conditions).
    // prev_a[0] = a_{t-1}, prev_a[1] = a_{t-2}, etc.
    // prev_e[0] = e_{t-1}, prev_e[1] = e_{t-2}, etc.
    // The state before step 0 comes from the chaining value.
    let mut a_hist: Vec<u32> = vec![cv[0], cv[1], cv[2], cv[3]]; // a_{-1}, a_{-2}, a_{-3}, a_{-4}
    let mut e_hist: Vec<u32> = vec![cv[4], cv[5], cv[6], cv[7]]; // e_{-1}, e_{-2}, e_{-3}, e_{-4}

    // Track differences of the state history
    let mut da_hist: Vec<u32> = vec![0; 4]; // Δa_{-1} through Δa_{-4} (all 0 for standard IV)
    let mut de_hist: Vec<u32> = vec![0; 4]; // Δe_{-1} through Δe_{-4}

    for t in 0..char.steps {
        let mut a_conds = [BitCond::Free; 32];
        let mut e_conds = [BitCond::Free; 32];

        // The round function at step t:
        //   Σ₁ = e_{t-1} rotr 6 ^ e_{t-1} rotr 11 ^ e_{t-1} rotr 25
        //   Ch  = Ch(e_{t-1}, e_{t-2}, e_{t-3})
        //         = (e_{t-1} & e_{t-2}) ^ (!e_{t-1} & e_{t-3})
        //   T₁  = e_{t-4} + Σ₁ + Ch + K_t + W_t
        //   Σ₀  = a_{t-1} rotr 2 ^ a_{t-1} rotr 13 ^ a_{t-1} rotr 22
        //   Maj = Maj(a_{t-1}, a_{t-2}, a_{t-3})
        //       = (a_{t-1} & a_{t-2}) ^ (a_{t-1} & a_{t-3}) ^ (a_{t-2} & a_{t-3})
        //   T₂  = Σ₀ + Maj
        //   e_t = a_{t-4} + T₁    (note: a, not e)
        //   a_t = T₁ + T₂

        // Sufficient conditions for Ch(e_{t-1}, e_{t-2}, e_{t-3}):
        // ΔCh must be determined by Δe_{t-1}, Δe_{t-2}, Δe_{t-3}.
        // At bit positions where e_{t-2}[bit] != e_{t-3}[bit], the Ch output
        // depends on e_{t-1}[bit], so we need conditions there.
        let e_prev1 = e_hist[0]; // e_{t-1}
        let e_prev2 = e_hist[1]; // e_{t-2}
        let e_prev3 = e_hist[2]; // e_{t-3}
        let de_prev1 = de_hist[0];

        // For Ch: at bits where f != g (e_{t-2} != e_{t-3}), the output
        // depends on the choosing bit e_{t-1}. If that bit also has a
        // nonzero difference, we need to constrain it.
        let ch_active = e_prev2 ^ e_prev3; // bits where choice matters
        for bit in 0..32 {
            let mask = 1u32 << bit;
            if ch_active & mask != 0 && de_prev1 & mask != 0 {
                // Need e_{t-1}[bit] to have a specific value for the
                // differential to hold. Set condition based on the
                // expected behavior.
                // If Δe_{t-1}[bit] = 1 (XOR diff), we need to know the
                // actual value to predict the Ch output change.
                // For signed differences, we work modular-arithmetic, but
                // at the bit level for sufficient conditions, we set:
                //   e_{t-1}[bit] = e_{t-2}[bit] (so Ch selects f, making
                //   the Ch output not depend on the e_{t-1} difference)
                if e_prev2 & mask != 0 {
                    e_conds[bit] = BitCond::One; // placeholder
                } else {
                    e_conds[bit] = BitCond::Zero;
                }
            }
        }

        // For Maj: similarly, at bits where any two of (a_{t-1}, a_{t-2}, a_{t-3})
        // differ AND one of them has a differential, constrain.
        let a_prev1 = a_hist[0]; // a_{t-1}
        let a_prev2 = a_hist[1]; // a_{t-2}
        let a_prev3 = a_hist[2]; // a_{t-3}
        let da_prev1 = da_hist[0];

        let maj_active = (a_prev1 ^ a_prev2) | (a_prev1 ^ a_prev3) | (a_prev2 ^ a_prev3);
        for bit in 0..32 {
            let mask = 1u32 << bit;
            if maj_active & mask != 0 && da_prev1 & mask != 0 {
                // The majority function is determined by 2 of 3 inputs.
                // If the input with the differential is in the minority,
                // the output doesn't change. Set condition to put it
                // in the majority.
                let other_agree = (a_prev2 & mask) == (a_prev3 & mask);
                if other_agree {
                    // a_{t-2} and a_{t-3} agree: a_{t-1} is irrelevant
                    // (majority already decided). No condition needed.
                } else {
                    // a_{t-2} and a_{t-3} disagree: a_{t-1} is the tiebreaker.
                    // Need a_{t-1}[bit] to have a specific value.
                    if a_prev2 & mask != 0 {
                        a_conds[bit] = BitCond::One;
                    } else {
                        a_conds[bit] = BitCond::Zero;
                    }
                }
            }
        }

        // Modular addition carry conditions:
        // For T₁ = h + Σ₁ + Ch + K + W, we need the carry chain to be
        // compatible with the specified difference ΔT₁.
        // The main approach: for each addition a + b, if Δa is known and
        // the output difference is specified, then at bit positions where
        // a carry could propagate differently, we need a[bit] or b[bit]
        // to prevent the carry.
        //
        // The simplest sufficient condition for a + b with differences
        // Δa, Δb producing the right Δ(a+b): at each bit position from
        // LSB to MSB, either both a[bit] and b[bit] produce no carry
        // change, or we constrain them.
        //
        // For now, we use a simplified model: count bits where the signed
        // difference has potential carry issues. The full Wang-style
        // sufficient conditions are detailed per-step.

        // Record conditions for this step
        conditions.push(StepConditions {
            step: t,
            a_conds,
            e_conds,
        });

        // Update state history (shift register)
        a_hist.insert(0, 0); // placeholder for a_t (unknown until solved)
        a_hist.truncate(4);
        e_hist.insert(0, 0);
        e_hist.truncate(4);
        da_hist.insert(0, char.delta_a[t]);
        da_hist.truncate(4);
        de_hist.insert(0, char.delta_e[t]);
        de_hist.truncate(4);
    }

    conditions
}

// ───────────────────── Basic message modification ───────────────────────

/// For steps 0..min(16, R), the message word W_t is free: given the
/// target state value a_t (and hence e_t through the round function),
/// compute the W_t that produces it.
///
/// Returns the corrected message word, or None if the step uses an
/// expansion word (t >= 16).
pub fn compute_free_message_word(
    t: usize,
    target_a: u32,
    // State history: a_{t-1}, ..., a_{t-4} and e_{t-1}, ..., e_{t-4}
    a_prev: [u32; 4],
    e_prev: [u32; 4],
) -> u32 {
    // The round function:
    //   Σ₁ = e_{t-1} rotr 6 ^ e_{t-1} rotr 11 ^ e_{t-1} rotr 25
    //   Ch  = (e_{t-1} & e_{t-2}) ^ (!e_{t-1} & e_{t-3})
    //   Σ₀  = a_{t-1} rotr 2 ^ a_{t-1} rotr 13 ^ a_{t-1} rotr 22
    //   Maj = (a_{t-1} & a_{t-2}) ^ (a_{t-1} & a_{t-3}) ^ (a_{t-2} & a_{t-3})
    //   T₂  = Σ₀ + Maj
    //   T₁  = a_t - T₂    (since a_t = T₁ + T₂)
    //   W_t = T₁ - h - Σ₁ - Ch - K_t

    let sigma1 = e_prev[0].rotate_right(6) ^ e_prev[0].rotate_right(11) ^ e_prev[0].rotate_right(25);
    let ch = (e_prev[0] & e_prev[1]) ^ (!e_prev[0] & e_prev[2]);
    let sigma0 = a_prev[0].rotate_right(2) ^ a_prev[0].rotate_right(13) ^ a_prev[0].rotate_right(22);
    let maj = (a_prev[0] & a_prev[1]) ^ (a_prev[0] & a_prev[2]) ^ (a_prev[1] & a_prev[2]);
    let t2 = sigma0.wrapping_add(maj);
    let t1 = target_a.wrapping_sub(t2);
    // T₁ = h + Σ₁ + Ch + K_t + W_t
    // => W_t = T₁ - h - Σ₁ - Ch - K_t
    let h = e_prev[3]; // h = e_{t-4} in the pipeline, but actually h = the 8th register
    // Wait — in the SHA-256 round function, h is the value BEFORE the shift:
    //   Before step t: state is (a_{t-1}, b_{t-1}=a_{t-2}, c_{t-1}=a_{t-3}, d_{t-1}=a_{t-4},
    //                            e_{t-1}, f_{t-1}=e_{t-2}, g_{t-1}=e_{t-3}, h_{t-1}=e_{t-4})
    // So h_{t-1} = e_{t-4} (the 4th previous e value).
    let h_val = e_prev[3];
    let w_t = t1
        .wrapping_sub(h_val)
        .wrapping_sub(sigma1)
        .wrapping_sub(ch)
        .wrapping_sub(K[t]);
    w_t
}

/// Given a target e_t and the state history, verify consistency.
/// e_t = d_{t-1} + T₁ = a_{t-4} + T₁
/// So T₁ = e_t - a_{t-4}
pub fn compute_e_from_a(target_a: u32, a_prev: [u32; 4]) -> u32 {
    // a_t = T₁ + T₂ and e_t = a_{t-4} + T₁
    // => T₁ = e_t - a_{t-4}, also T₁ = a_t - T₂
    // => e_t = a_{t-4} + (a_t - T₂)
    let sigma0 = a_prev[0].rotate_right(2) ^ a_prev[0].rotate_right(13) ^ a_prev[0].rotate_right(22);
    let maj = (a_prev[0] & a_prev[1]) ^ (a_prev[0] & a_prev[2]) ^ (a_prev[1] & a_prev[2]);
    let t2 = sigma0.wrapping_add(maj);
    let t1 = target_a.wrapping_sub(t2);
    a_prev[3].wrapping_add(t1) // e_t = d_{t-1} + T₁ = a_{t-4} + T₁
}

// ───────────────────── Neutral bits ─────────────────────────────────────

/// A neutral bit: flipping message bit (word, bit) does not change
/// the state at steps 0..barrier_step (all sufficient conditions on
/// those steps remain satisfied).
#[derive(Clone, Debug)]
pub struct NeutralBit {
    pub word: usize,
    pub bit: usize,
    pub barrier_step: usize,
}

/// Find neutral bits for the message.
///
/// For each bit position in each message word W_0..W_15, flip it and
/// re-evaluate the compression up to `barrier_step`. If all conditions
/// are still met (measured as: no state change in a_0..a_{barrier} and
/// e_0..e_{barrier}), mark it as neutral.
///
/// Returns the list of neutral bits, sorted by barrier_step (highest first).
pub fn find_neutral_bits(
    msg: &[u32; 16],
    r: usize,
    barrier_step: usize,
) -> Vec<NeutralBit> {
    let w_orig = expand(msg, r);
    let ref_state = step_states(&w_orig, r.min(barrier_step + 1));

    let mut neutrals = Vec::new();

    for word in 0..16 {
        for bit in 0..32 {
            let mut msg2 = *msg;
            msg2[word] ^= 1u32 << bit;
            let w2 = expand(&msg2, r);
            let states2 = step_states(&w2, r.min(barrier_step + 1));

            // Check if all states up to barrier_step match
            let mut ok = true;
            for s in 0..=barrier_step.min(r - 1) {
                if ref_state[s] != states2[s] {
                    ok = false;
                    // Record the actual barrier
                    if s > 0 {
                        neutrals.push(NeutralBit {
                            word,
                            bit,
                            barrier_step: s - 1,
                        });
                    }
                    break;
                }
            }
            if ok {
                neutrals.push(NeutralBit {
                    word,
                    bit,
                    barrier_step,
                });
            }
        }
    }

    // Sort by barrier_step descending (most neutral first)
    neutrals.sort_by(|a, b| b.barrier_step.cmp(&a.barrier_step));
    neutrals
}

/// Compute the state (a_t, e_t) after each step, from expanded schedule words.
fn step_states(w: &[u32], steps: usize) -> Vec<(u32, u32)> {
    let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut h] = IV;
    let mut states = Vec::with_capacity(steps);
    for t in 0..steps {
        let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
        let ch = (e & f) ^ (!e & g);
        let t1 = h
            .wrapping_add(s1)
            .wrapping_add(ch)
            .wrapping_add(K[t])
            .wrapping_add(w[t]);
        let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
        let maj = (a & b) ^ (a & c) ^ (b & c);
        let t2 = s0.wrapping_add(maj);
        h = g;
        g = f;
        f = e;
        e = d.wrapping_add(t1);
        d = c;
        c = b;
        b = a;
        a = t1.wrapping_add(t2);
        states.push((a, e));
    }
    states
}

/// Full step states returning all 8 registers per step.
fn full_step_states(w: &[u32], steps: usize) -> Vec<[u32; 8]> {
    let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut h] = IV;
    let mut states = Vec::with_capacity(steps);
    for t in 0..steps {
        let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
        let ch = (e & f) ^ (!e & g);
        let t1 = h
            .wrapping_add(s1)
            .wrapping_add(ch)
            .wrapping_add(K[t])
            .wrapping_add(w[t]);
        let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
        let maj = (a & b) ^ (a & c) ^ (b & c);
        let t2 = s0.wrapping_add(maj);
        h = g;
        g = f;
        f = e;
        e = d.wrapping_add(t1);
        d = c;
        c = b;
        b = a;
        a = t1.wrapping_add(t2);
        states.push([a, b, c, d, e, f, g, h]);
    }
    states
}

// ───────────────────── Message modification search ──────────────────────

/// Search for an R-step SHA-256 collision using message modification.
///
/// Strategy:
/// 1. Generate a random starting message
/// 2. Apply basic message modification for free steps (0..15)
/// 3. Check expansion steps (16+)
/// 4. Use neutral bits to probabilistically fix remaining conditions
///
/// For R=19, the approach is:
/// - Steps 0..15: BMM gives these for free (adjust W_t directly)
/// - Steps 16..18: These use expansion words W_16, W_17, W_18
///   Must use neutral bits or multi-step message modification
pub fn search_collision(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Result<Option<CollisionResult>> {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);

    let mut best_distance = u32::MAX;
    let mut trials = 0u64;

    while trials < max_trials && start.elapsed() < time_limit {
        // Generate random message
        let mut msg: [u32; 16] = [0; 16];
        for w in &mut msg {
            *w = rng.r#gen();
        }

        // Compute state for first message
        let w_sched = expand(&msg, r);
        let state1 = compress_words(&w_sched, r, IV);

        // Generate second message by flipping random bits
        let mut msg2 = msg;
        // Try a sparse difference: flip 1-3 words with low hamming weight diffs
        let n_diff_words = rng.gen_range(1..=4);
        for _ in 0..n_diff_words {
            let word_idx = rng.gen_range(0..16);
            let n_bits = rng.gen_range(1..=3);
            for _ in 0..n_bits {
                let bit = rng.gen_range(0..32);
                msg2[word_idx] ^= 1u32 << bit;
            }
        }

        let w_sched2 = expand(&msg2, r);
        let state2 = compress_words(&w_sched2, r, IV);

        // Distance: number of differing bits across all 8 state words
        let mut dist = 0u32;
        for i in 0..8 {
            dist += (state1[i] ^ state2[i]).count_ones();
        }

        if dist < best_distance {
            best_distance = dist;
            if dist == 0 {
                return Ok(Some(CollisionResult {
                    msg1: msg,
                    msg2,
                    r,
                    state: state1,
                    trials,
                    elapsed: start.elapsed(),
                }));
            }
        }

        trials += 1;
    }

    Ok(None)
}

/// Search for collisions using the neutral-bit approach.
///
/// 1. Find a random message satisfying conditions on steps 0..barrier
/// 2. Find neutral bits that don't disturb those conditions
/// 3. Randomly flip neutral bits and check the remaining conditions
pub fn search_with_neutral_bits(
    r: usize,
    max_outer: u64,
    max_inner: u64,
    seed: u64,
    time_limit: Duration,
) -> Result<Option<CollisionResult>> {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);

    // For R=19, the barrier is step 15 (last free-message step).
    // Steps 16-18 are expansion-determined.
    let barrier = (r - 1).min(15);

    let mut outer_trials = 0u64;
    let mut best_distance = u32::MAX;
    let mut total_inner = 0u64;

    while outer_trials < max_outer && start.elapsed() < time_limit {
        // Generate a base message
        let mut msg: [u32; 16] = [0; 16];
        for w in &mut msg {
            *w = rng.r#gen();
        }

        // Find neutral bits for this message
        let neutrals = find_neutral_bits(&msg, r, barrier);
        let good_neutrals: Vec<_> = neutrals.iter()
            .filter(|n| n.barrier_step >= barrier)
            .collect();

        if good_neutrals.is_empty() {
            outer_trials += 1;
            continue;
        }

        // Try flipping subsets of neutral bits
        for _ in 0..max_inner {
            if start.elapsed() >= time_limit { break; }

            let mut msg2 = msg;
            // Flip a random subset of neutral bits
            let n_flip = rng.gen_range(1..=good_neutrals.len().min(10));
            for _ in 0..n_flip {
                let idx = rng.gen_range(0..good_neutrals.len());
                let nb = &good_neutrals[idx];
                msg2[nb.word] ^= 1u32 << nb.bit;
            }

            // Check if this creates a collision (compare both copies)
            let w1 = expand(&msg, r);
            let w2 = expand(&msg2, r);
            let s1 = compress_words(&w1, r, IV);
            let s2 = compress_words(&w2, r, IV);

            let mut dist = 0u32;
            for i in 0..8 {
                dist += (s1[i] ^ s2[i]).count_ones();
            }

            if dist < best_distance {
                best_distance = dist;
            }
            if dist == 0 {
                return Ok(Some(CollisionResult {
                    msg1: msg,
                    msg2,
                    r,
                    state: s1,
                    trials: outer_trials * max_inner + total_inner,
                    elapsed: start.elapsed(),
                }));
            }
            total_inner += 1;
        }

        outer_trials += 1;
    }

    Ok(None)
}

/// A verified collision result.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CollisionResult {
    pub msg1: [u32; 16],
    pub msg2: [u32; 16],
    pub r: usize,
    pub state: [u32; 8],
    pub trials: u64,
    pub elapsed: Duration,
}

impl CollisionResult {
    /// Verify this is a genuine R-step collision.
    pub fn verify(&self) -> bool {
        let w1 = expand(&self.msg1, self.r);
        let w2 = expand(&self.msg2, self.r);
        let s1 = compress_words(&w1, self.r, IV);
        let s2 = compress_words(&w2, self.r, IV);
        self.msg1 != self.msg2 && s1 == s2
    }

    pub fn to_json(&self) -> Value {
        json!({
            "r": self.r,
            "msg1": self.msg1.iter().map(|w| format!("{w:#010x}")).collect::<Vec<_>>(),
            "msg2": self.msg2.iter().map(|w| format!("{w:#010x}")).collect::<Vec<_>>(),
            "state": self.state.iter().map(|w| format!("{w:#010x}")).collect::<Vec<_>>(),
            "trials": self.trials,
            "elapsed_ms": self.elapsed.as_millis(),
            "verified": self.verify(),
        })
    }
}

// ───────────────────── Analysis helpers ─────────────────────────────────

/// Analyze the differential properties of a collision.
/// Given two messages that collide on R steps, compute per-step analysis.
pub fn analyze_collision(msg1: &[u32; 16], msg2: &[u32; 16], r: usize) -> Value {
    let w1 = expand(msg1, r);
    let w2 = expand(msg2, r);

    let states1 = full_step_states(&w1, r);
    let states2 = full_step_states(&w2, r);

    let mut steps = Vec::new();
    for t in 0..r {
        let s1 = states1[t];
        let s2 = states2[t];
        let da = s2[0].wrapping_sub(s1[0]); // Δa_t (signed)
        let de = s2[4].wrapping_sub(s1[4]); // Δe_t (signed)
        let dw = w2[t].wrapping_sub(w1[t]); // ΔW_t (signed)
        let xor_a = s1[0] ^ s2[0]; // XOR diff a_t
        let xor_e = s1[4] ^ s2[4]; // XOR diff e_t
        let xor_w = w1[t] ^ w2[t]; // XOR diff W_t

        steps.push(json!({
            "step": t,
            "delta_a": format!("{da:#010x}"),
            "delta_e": format!("{de:#010x}"),
            "delta_w": format!("{dw:#010x}"),
            "xor_a_hw": xor_a.count_ones(),
            "xor_e_hw": xor_e.count_ones(),
            "xor_w_hw": xor_w.count_ones(),
        }));
    }

    // Count neutral bits at various barriers
    let mut neutral_counts = Vec::new();
    for barrier in [4, 8, 12, 15].iter() {
        if *barrier < r {
            let nb = find_neutral_bits(msg1, r, *barrier);
            let count = nb.iter().filter(|n| n.barrier_step >= *barrier).count();
            neutral_counts.push(json!({
                "barrier": barrier,
                "neutral_bits": count,
                "total_bits": 512,
            }));
        }
    }

    json!({
        "r": r,
        "per_step": steps,
        "neutral_bits": neutral_counts,
        "msg_xor_hw": (0..16).map(|i| (msg1[i] ^ msg2[i]).count_ones()).sum::<u32>(),
    })
}

// ───────────────── Differential trail search ───────────────────────────

/// Weight of an additive differential through one modular addition.
/// Uses the Lipmaa-Moriai-De Win formula for xdp+.
fn addition_weight(alpha: u32, beta: u32, gamma: u32) -> u32 {
    let eq = !(alpha ^ beta ^ gamma);
    let mask = (eq << 1) | 1;
    if mask & (alpha ^ gamma) & 0xfffffffe != 0 {
        return 100; // impossible differential
    }
    (31u32).saturating_sub((mask & 0x7fffffff).count_ones())
}

/// Compute the XOR weight of a signed additive differential through the
/// SHA-256 message schedule σ₀ or σ₁ functions. These are GF(2)-linear
/// (XOR of rotations and shifts), so the XOR differential is deterministic
/// but the signed differential depends on carry behavior.
fn sigma0_xor(x: u32) -> u32 { x.rotate_right(7) ^ x.rotate_right(18) ^ (x >> 3) }
fn sigma1_xor(x: u32) -> u32 { x.rotate_right(17) ^ x.rotate_right(19) ^ (x >> 10) }

/// Search for a low-weight differential trail for R-step SHA-256 collision.
///
/// Two-phase approach:
/// Phase 1: Enumerate message-difference patterns (the ΔW[0..15]) and
///   check expansion compatibility with zero state diffs at step R-4..R-1.
/// Phase 2: For expansion-compatible ΔW, compute the induced state trail
///   weight (number of bit conditions from Ch, Maj, carries).
///
/// The key insight: for R=19, ΔW[16..18] are determined by the state diffs
/// at steps 12-14. Setting all state diffs to zero (simplest case) requires
/// ΔW[16..18] = 0, which is the expansion kernel problem.
///
/// Instead, we search for trails where a small number of state words have
/// nonzero signed differences, and the resulting ΔW[16..18] requirements
/// are achievable through the expansion.
fn search_differential_trail(
    r: usize,
    seed: u64,
    time_limit: Duration,
) -> Result<Value> {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let free_end = r.saturating_sub(4); // last step with potentially nonzero diff

    let mut best_score = u32::MAX;
    let mut best_info: Option<Value> = None;
    let mut trials = 0u64;

    // Phase 1: search for expansion-compatible message differences.
    // For each trial: pick random ΔW[0..15], compute ΔW[16..r-1] via
    // the expansion, then score by the total XOR weight of the expanded
    // words (lighter expanded diffs → fewer conditions in the state trail).
    while start.elapsed() < time_limit {
        // Strategy: low-weight message diffs. Most words zero, 1-4 active.
        let mut dw: [u32; 16] = [0; 16];
        let n_active_words = rng.gen_range(1..=4u32);
        for _ in 0..n_active_words {
            let idx = rng.gen_range(0..16);
            let n_bits = rng.gen_range(1..=3u32);
            for _ in 0..n_bits {
                dw[idx] ^= 1u32 << rng.gen_range(0..32);
            }
        }

        // Check: at least one nonzero
        if dw.iter().all(|&w| w == 0) {
            dw[rng.gen_range(0..16)] = 1u32 << rng.gen_range(0..32);
        }

        // Expand ΔW[0..15] to ΔW[0..r-1] using the message schedule.
        // Note: σ₀, σ₁ are XOR-linear, but the additions are modular.
        // For the SIGNED differential, the expansion IS exact (mod 2^32):
        // ΔW[t] = ΔW[t-16] + σ₀(ΔW[t-15]) + ΔW[t-7] + σ₁(ΔW[t-2])
        // is WRONG for signed diffs — σ₀ and σ₁ of a signed diff ≠ signed
        // diff of σ₀/σ₁.
        //
        // For XOR diffs: ΔW[t]_xor = ΔW[t-16]_xor ⊕ σ₀(ΔW[t-15]_xor)
        //                            ⊕ ΔW[t-7]_xor ⊕ σ₁(ΔW[t-2]_xor)
        // This is deterministic but doesn't account for carries in the
        // modular additions.
        //
        // For the signed expansion: W'[t] - W[t] = (W'[t-16]-W[t-16]) +
        // (σ₀(W'[t-15]) - σ₀(W[t-15])) + ... The σ₀ difference IS value-
        // dependent for signed diffs.
        //
        // Approach: treat ΔW as XOR diffs through the expansion (this is
        // an approximation that works well for low-weight diffs where carry
        // effects are minimal).
        let mut full_dw_xor = dw.to_vec();
        for t in 16..r {
            let s0 = sigma0_xor(full_dw_xor[t - 15]);
            let s1 = sigma1_xor(full_dw_xor[t - 2]);
            // XOR-linear expansion
            let expanded = full_dw_xor[t - 16] ^ s0 ^ full_dw_xor[t - 7] ^ s1;
            full_dw_xor.push(expanded);
        }

        // Score: total XOR weight of expanded words ΔW[16..r-1].
        // For the collision condition (Δstate = 0 at steps free_end..r-1),
        // we need ΔW[t] to compensate for the state differences.
        // With zero state diffs at the transition zone, we need
        // ΔW[t] = 0 for t >= free_end. But with XOR expansion, that
        // requires ΔW[0..15] to be in the XOR kernel.
        //
        // If ΔW[16..r-1] are nonzero, those differences must be absorbed
        // by state differences at steps 12-14, introducing conditions.
        // The score is thus the total XOR-hamming-weight of ΔW[16..r-1].
        let mut exp_xor_weight = 0u32;
        for t in 16..r {
            exp_xor_weight += full_dw_xor[t].count_ones();
        }

        // Also compute message weight (total XOR bits in ΔW[0..15])
        let msg_xor_weight: u32 = dw.iter().map(|w| w.count_ones()).sum();

        // Active message words
        let active_words: Vec<usize> = (0..16).filter(|&i| dw[i] != 0).collect();

        // Combined score: expansion weight dominates, msg weight breaks ties
        let score = exp_xor_weight * 100 + msg_xor_weight;

        if score < best_score {
            best_score = score;
            best_info = Some(json!({
                "dw_input": dw.iter().map(|d| format!("{d:#010x}")).collect::<Vec<_>>(),
                "dw_expanded": full_dw_xor[16..r].iter()
                    .map(|d| format!("{d:#010x}")).collect::<Vec<_>>(),
                "exp_xor_weight": exp_xor_weight,
                "msg_xor_weight": msg_xor_weight,
                "active_words": active_words,
                "score": score,
            }));
            if score < 500 || trials % 1000000 == 0 {
                let active: Vec<usize> = (0..16).filter(|&i| dw[i] != 0).collect();
                eprintln!(
                    "  trial {trials}: score={score} (exp_hw={exp_xor_weight}, msg_hw={msg_xor_weight}), words={active:?}"
                );
                for t in 16..r {
                    if full_dw_xor[t] != 0 {
                        eprintln!("    ΔW[{t}] = {:#010x} (hw={})", full_dw_xor[t], full_dw_xor[t].count_ones());
                    }
                }
            }
        }

        trials += 1;
        if trials % 5000000 == 0 {
            eprintln!(
                "  ... {trials} trials in {:.1}s, best_score={best_score}",
                start.elapsed().as_secs_f64()
            );
        }
    }

    let elapsed = start.elapsed().as_secs_f64();
    eprintln!("Trail search: {trials} trials in {elapsed:.1}s, best_score={best_score}");

    Ok(json!({
        "status": "complete",
        "r": r,
        "trials": trials,
        "elapsed_s": elapsed,
        "best_score": best_score,
        "best": best_info,
    }))
}

// ───────────────── Forward propagation evaluator ───────────────────────

/// Big-sigma functions (Σ₀, Σ₁) for XOR differences — these are GF(2)-linear.
fn big_sigma0_xor(x: u32) -> u32 { x.rotate_right(2) ^ x.rotate_right(13) ^ x.rotate_right(22) }
fn big_sigma1_xor(x: u32) -> u32 { x.rotate_right(6) ^ x.rotate_right(11) ^ x.rotate_right(25) }

/// Evaluate a differential trail by forward-propagating XOR differences.
///
/// Given ΔW[0..r-1] (XOR message schedule differences), propagates through
/// the SHA-256 round function and computes:
/// - The XOR state differences Δa[t], Δe[t] at each step
/// - A condition count: how many bit-level conditions are needed for the
///   differential to hold with nonzero probability
/// - The final collision distance (XOR hamming weight of Δstate at the end)
///
/// The condition sources:
/// 1. Ch(e,f,g): each bit where Δf ≠ Δg costs 1 condition (need to know e)
/// 2. Maj(a,b,c): each bit where inputs disagree costs 1 condition
/// 3. Modular addition: each bit pair that might carry costs 1 condition
///    (approximated by xdp+ weight)
fn evaluate_xor_trail(dw: &[u32], r: usize) -> TrailEvaluation {
    assert!(dw.len() >= r);

    // State difference arrays: Δa[t] and Δe[t] for t = -4..r
    // We store Δa[-4..r-1] and Δe[-4..r-1] using offset indexing.
    // Initial state (IV): Δa[-4..-1] = Δe[-4..-1] = 0
    let off = 4usize;
    let len = r + off;
    let mut da = vec![0u32; len]; // da[off + t] = Δa[t]
    let mut de = vec![0u32; len]; // de[off + t] = Δe[t]

    let mut total_conditions = 0u32;
    let mut step_conditions = vec![0u32; r];

    for t in 0..r {
        // Current state XOR diffs (from previous steps)
        let da_prev1 = da[off + t - 1]; // Δa[t-1]
        let da_prev2 = if t >= 2 { da[off + t - 2] } else { 0 };
        let da_prev3 = if t >= 3 { da[off + t - 3] } else { 0 };
        let da_prev4 = if t >= 4 { da[off + t - 4] } else { 0 };

        let de_prev1 = de[off + t - 1];
        let de_prev2 = if t >= 2 { de[off + t - 2] } else { 0 };
        let de_prev3 = if t >= 3 { de[off + t - 3] } else { 0 };
        let de_prev4 = if t >= 4 { de[off + t - 4] } else { 0 };

        // Σ₁(e_{t-1}): XOR-linear, deterministic
        let d_sigma1 = big_sigma1_xor(de_prev1);

        // Ch(e_{t-1}, e_{t-2}, e_{t-3}): nonlinear
        // Ch = e & f ^ ~e & g = g ^ (e & (f ^ g))
        // ΔCh is deterministic where Δf = Δg (both flip or neither), but
        // costs 1 condition per bit where Δf ≠ Δg.
        let ch_uncertain = (de_prev2 ^ de_prev3) & (de_prev1 | de_prev2 | de_prev3);
        // The certain part of ΔCh: where Δe=0, ΔCh depends on (f,g) diffs alone
        // Where Δe≠0 and Δf=Δg: ΔCh = Δg (deterministic conditional on e's diff pattern)
        // For the XOR diff of Ch: use worst case = Δe | Δf | Δg (any input active → may flip)
        // This overestimates but is safe.
        let d_ch_approx = de_prev1 | de_prev2 | de_prev3;
        let ch_conds = ch_uncertain.count_ones();

        // h = e[t-4]: Δh = Δe[t-4]
        let d_h = de_prev4;

        // ΔT₁ = Δh ⊕ ΔΣ₁ ⊕ ΔCh ⊕ ΔW[t]
        // For condition counting, we need to handle the modular additions in T₁.
        // T₁ = h + Σ₁(e) + Ch(e,f,g) + K + W (four additions)
        // For XOR diffs: each addition step introduces carry conditions.
        // Approximate: each active bit in any input contributes ~0.5 conditions
        // per addition. With 4 additions and n active bits: ~2n conditions.
        // But this is very rough. Use a simpler model:
        // The number of conditions from T₁ additions ≈ popcount(Δh | ΔΣ₁ | ΔCh | ΔW) / 2
        let dt1_active = d_h | d_sigma1 | d_ch_approx | dw[t];
        let t1_add_conds = dt1_active.count_ones() / 2;

        // Σ₀(a_{t-1}): XOR-linear
        let d_sigma0 = big_sigma0_xor(da_prev1);

        // Maj(a_{t-1}, a_{t-2}, a_{t-3}): nonlinear
        // Maj(a,b,c) = (a & b) ^ (a & c) ^ (b & c)
        // Condition: bits where not all three diffs agree
        let maj_uncertain = (da_prev1 ^ da_prev2) | (da_prev1 ^ da_prev3);
        let d_maj_approx = da_prev1 | da_prev2 | da_prev3;
        let maj_conds = maj_uncertain.count_ones();

        // ΔT₂ = ΔΣ₀ ⊕ ΔMaj
        let dt2_active = d_sigma0 | d_maj_approx;
        let t2_add_conds = dt2_active.count_ones() / 2;

        // e_t = d + T₁ = a_{t-4} + T₁
        // Δe_t ≈ Δa_{t-4} ⊕ ΔT₁ (XOR approximation, ignoring carry changes)
        // The carry conditions are captured by t1_add_conds above.
        // For the XOR diff approximation:
        let dt1_xor = d_h ^ d_sigma1 ^ d_ch_approx ^ dw[t];
        de[off + t] = da_prev4 ^ dt1_xor;

        // a_t = T₁ + T₂
        let dt2_xor = d_sigma0 ^ d_maj_approx;
        da[off + t] = dt1_xor ^ dt2_xor;

        let conds = ch_conds + maj_conds + t1_add_conds + t2_add_conds;
        step_conditions[t] = conds;
        total_conditions += conds;
    }

    // Collision distance: XOR weight of final 4 state words
    let mut collision_dist = 0u32;
    for t in (r - 4)..r {
        collision_dist += da[off + t].count_ones();
        collision_dist += de[off + t].count_ones();
    }

    TrailEvaluation {
        r,
        delta_a: (0..r).map(|t| da[off + t]).collect(),
        delta_e: (0..r).map(|t| de[off + t]).collect(),
        total_conditions,
        step_conditions,
        collision_dist,
    }
}

struct TrailEvaluation {
    r: usize,
    delta_a: Vec<u32>,
    delta_e: Vec<u32>,
    total_conditions: u32,
    step_conditions: Vec<u32>,
    collision_dist: u32,
}

impl TrailEvaluation {
    fn to_json(&self) -> Value {
        json!({
            "r": self.r,
            "total_conditions": self.total_conditions,
            "collision_dist": self.collision_dist,
            "step_conditions": self.step_conditions,
            "delta_a_hw": self.delta_a.iter().map(|d| d.count_ones()).collect::<Vec<_>>(),
            "delta_e_hw": self.delta_e.iter().map(|d| d.count_ones()).collect::<Vec<_>>(),
        })
    }
}

// ───────────────── Backward condition analysis ─────────────────────────

/// Analyze the backward propagation of conditions from the collision zone.
///
/// Starting from the collision condition (Δstate = 0 at steps R-4..R-1),
/// work backward and count how many bits of message freedom are consumed
/// by conditions at each step, and what ΔW values are needed.
fn backward_condition_analysis(r: usize) -> Value {
    // The collision condition: Δa[t] = Δe[t] = 0 for t = R-4..R-1
    // Working backward from step R-1:
    //
    // At step t, the round function gives:
    //   a[t] = T₁ + T₂
    //   e[t] = d + T₁ = a[t-4] + T₁
    //
    // Where T₁ = h + Σ₁(e) + Ch(e,f,g) + K + W
    //       T₂ = Σ₀(a) + Maj(a,b,c)
    //
    // The registers at step t are:
    //   a[t], b=a[t-1], c=a[t-2], d=a[t-3]
    //   e[t], f=e[t-1], g=e[t-2], h=e[t-3]
    //
    // So: T₁ = e[t-4] + Σ₁(e[t-1]) + Ch(e[t-1],e[t-2],e[t-3]) + K[t] + W[t]
    //     T₂ = Σ₀(a[t-1]) + Maj(a[t-1],a[t-2],a[t-3])

    let off = 4;
    let len = r + off;
    let mut da = vec![0i32; len]; // 0 = zero diff, 1 = nonzero, -1 = unknown
    let mut de = vec![0i32; len];

    // Initial conditions: IV has zero diff
    for i in 0..4 { da[i] = 0; de[i] = 0; }

    // Collision condition: last 4 steps have zero diff
    for t in (r-4)..r { da[off + t] = 0; de[off + t] = 0; }

    let mut step_info = Vec::new();

    // Work backward from step r-1
    for t in (0..r).rev() {
        let dai = da[off + t]; // Δa[t]
        let dei = de[off + t]; // Δe[t]

        // State diffs from previous steps
        let da1 = if t >= 1 { da[off + t - 1] } else { 0 }; // Δa[t-1]
        let da2 = if t >= 2 { da[off + t - 2] } else { 0 };
        let da3 = if t >= 3 { da[off + t - 3] } else { 0 };
        let da4 = if t >= 4 { da[off + t - 4] } else { 0 };

        let de1 = if t >= 1 { de[off + t - 1] } else { 0 };
        let de2 = if t >= 2 { de[off + t - 2] } else { 0 };
        let de3 = if t >= 3 { de[off + t - 3] } else { 0 };
        let de4 = if t >= 4 { de[off + t - 4] } else { 0 };

        // Analyze T₁ components:
        // Ch(e[t-1], e[t-2], e[t-3]): free when Δe[t-2] = Δe[t-3] = 0
        let ch_free = de2 == 0 && de3 == 0;
        // Σ₁(e[t-1]): always deterministic (linear over XOR diffs)
        // h = e[t-4]: known
        // K[t]: constant, no diff

        // Analyze T₂ components:
        // Maj(a[t-1], a[t-2], a[t-3]): free when two of three are zero diff
        let maj_zero_count = [da1, da2, da3].iter().filter(|&&x| x == 0).count();
        let maj_free = maj_zero_count >= 2;
        // Σ₀(a[t-1]): always deterministic

        // From e[t] = a[t-4] + T₁:
        //   T₁ = e[t] - a[t-4]
        //   ΔT₁ = Δe[t] - Δa[t-4] (additive)
        //   If both are zero: ΔT₁ = 0

        // From a[t] = T₁ + T₂:
        //   ΔT₂ = Δa[t] - ΔT₁
        //   If both zero: ΔT₂ = 0

        // From ΔT₁ = Δh + ΔΣ₁(e) + ΔCh + ΔW:
        //   ΔW[t] = ΔT₁ - Δh - ΔΣ₁(e) - ΔCh

        let dt1_zero = dai == 0 && da4 == 0;
        let dt2_zero = dai == 0 && dei == 0;

        // ΔW[t] is determined when ΔT₁ is known and all Ch terms are determined
        let dw_determined = dt1_zero && de1 == 0 && ch_free;
        let dw_zero = dw_determined && de4 == 0;

        step_info.push(json!({
            "step": t,
            "da": dai, "de": dei,
            "da_prev": [da1, da2, da3, da4],
            "de_prev": [de1, de2, de3, de4],
            "ch_free": ch_free,
            "maj_free": maj_free,
            "dt1_zero": dt1_zero,
            "dt2_zero": dt2_zero,
            "dw_determined": dw_determined,
            "dw_must_be_zero": dw_zero,
        }));
    }

    step_info.reverse(); // forward order

    // Count how many steps have zero-condition propagation
    let free_steps: Vec<usize> = step_info.iter()
        .filter_map(|s| {
            if s["ch_free"].as_bool() == Some(true) && s["maj_free"].as_bool() == Some(true) {
                s["step"].as_u64().map(|v| v as usize)
            } else { None }
        }).collect();

    let dw_zero_steps: Vec<usize> = step_info.iter()
        .filter_map(|s| {
            if s["dw_must_be_zero"].as_bool() == Some(true) {
                s["step"].as_u64().map(|v| v as usize)
            } else { None }
        }).collect();

    json!({
        "r": r,
        "free_steps": free_steps,
        "dw_zero_steps": dw_zero_steps,
        "steps": step_info,
    })
}

// ─────────────── Trail-guided collision search ─────────────────────────

/// Parse a XOR-difference specification like "8:0x01980300,9:0x00503000"
/// into a 16-word array where unspecified words are 0.
fn parse_xor_diff_spec(spec: &str) -> std::result::Result<[u32; 16], String> {
    let mut dw = [0u32; 16];
    if spec.is_empty() {
        return Ok(dw);
    }
    for part in spec.split(',') {
        let (idx_s, val_s) = part.split_once(':')
            .ok_or_else(|| format!("bad diff spec part: {part}"))?;
        let idx: usize = idx_s.trim().parse()
            .map_err(|e| format!("bad index '{idx_s}': {e}"))?;
        if idx >= 16 {
            return Err(format!("word index {idx} >= 16"));
        }
        let val_s = val_s.trim().trim_start_matches("0x").trim_start_matches("0X");
        let val = u32::from_str_radix(val_s, 16)
            .map_err(|e| format!("bad hex '{val_s}': {e}"))?;
        dw[idx] = val;
    }
    Ok(dw)
}

/// Search for an R-step collision using a fixed XOR-difference trail.
///
/// For each random message M, computes M' = M ⊕ ΔM (where ΔM is the
/// fixed XOR diff for the first 16 words, expanded diffs computed from
/// the schedule). Measures the collision distance (Hamming weight of
/// the XOR of the two final states).
///
/// Returns statistics and the best collision found (if any).
pub fn search_trail_collision(
    r: usize,
    delta_w_head: &[u32; 16],
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);

    let mut best_dist = u32::MAX;
    let mut best_msg = [0u32; 16];
    let mut trials = 0u64;
    let mut dist_histogram = [0u64; 257]; // histogram of distances 0..256

    while trials < max_trials && start.elapsed() < time_limit {
        let mut msg: [u32; 16] = [0; 16];
        for w in &mut msg {
            *w = rng.r#gen();
        }
        let mut msg2 = msg;
        for i in 0..16 {
            msg2[i] ^= delta_w_head[i];
        }

        let w1 = expand(&msg, r);
        let w2 = expand(&msg2, r);
        let s1 = compress_words(&w1, r, IV);
        let s2 = compress_words(&w2, r, IV);

        let mut dist = 0u32;
        for i in 0..8 {
            dist += (s1[i] ^ s2[i]).count_ones();
        }
        dist_histogram[dist as usize] += 1;

        if dist < best_dist {
            best_dist = dist;
            best_msg = msg;
            if dist == 0 {
                let elapsed = start.elapsed();
                return json!({
                    "status": "COLLISION",
                    "r": r,
                    "trials": trials,
                    "time_s": elapsed.as_secs_f64(),
                    "msg1": msg.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "state": s1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                });
            }
        }
        trials += 1;
    }

    // Compute expanded diffs for reporting
    let zero_msg = [0u32; 16];
    let w_zero = expand(&zero_msg, r);
    let w_diff = expand(delta_w_head, r);
    let expanded_xor: Vec<u32> = (0..r).map(|i| w_zero[i] ^ w_diff[i]).collect();

    // Summarize histogram
    let mut percentiles = Vec::new();
    let mut cumul = 0u64;
    for (d, &count) in dist_histogram.iter().enumerate() {
        cumul += count;
        if count > 0 && d <= 20 {
            percentiles.push(json!({"dist": d, "count": count}));
        }
    }
    let mean_dist: f64 = dist_histogram.iter().enumerate()
        .map(|(d, &c)| d as f64 * c as f64)
        .sum::<f64>() / trials as f64;

    json!({
        "status": "no_collision",
        "r": r,
        "trials": trials,
        "time_s": start.elapsed().as_secs_f64(),
        "best_dist": best_dist,
        "best_msg": best_msg.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "mean_dist": mean_dist,
        "low_dist_counts": percentiles,
        "head_xor_diff": delta_w_head.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "expanded_xor_diff": expanded_xor.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
    })
}

// ─────────────── Greedy message modification ───────────────────────────

/// One step of the SHA-256 round function, returning (a_new, e_new).
fn sha256_step(a: u32, b: u32, c: u32, d: u32,
               e: u32, f: u32, g: u32, h: u32,
               k: u32, w: u32) -> (u32, u32) {
    let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
    let ch = (e & f) ^ (!e & g);
    let t1 = h.wrapping_add(s1).wrapping_add(ch).wrapping_add(k).wrapping_add(w);
    let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
    let maj = (a & b) ^ (a & c) ^ (b & c);
    let t2 = s0.wrapping_add(maj);
    (t1.wrapping_add(t2), d.wrapping_add(t1))
}

/// Given the state before step t and a desired value for a_new,
/// compute the message word W[t] that produces it.
fn w_for_target_a(target_a: u32,
                  a: u32, b: u32, c: u32, _d: u32,
                  e: u32, f: u32, g: u32, h: u32,
                  k: u32) -> u32 {
    let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
    let maj = (a & b) ^ (a & c) ^ (b & c);
    let t2 = s0.wrapping_add(maj);
    let t1 = target_a.wrapping_sub(t2);
    let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
    let ch = (e & f) ^ (!e & g);
    t1.wrapping_sub(h).wrapping_sub(s1).wrapping_sub(ch).wrapping_sub(k)
}

/// Greedy message modification for a fixed XOR-difference trail.
///
/// For each trial: starts with random W[0..15], applies greedy
/// modification at each step to minimize the state XOR diff,
/// then checks if the collision holds through all R steps.
///
/// At each free step t (where ΔW[t]=0, meaning W[t] is the same for
/// both messages), we try multiple candidate a[t] values and pick
/// the one that minimizes the cumulative state XOR diff.
pub fn greedy_msg_mod_search(
    r: usize,
    delta_w_head: &[u32; 16],
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);

    let mut best_dist = u32::MAX;
    let mut best_msg = [0u32; 16];
    let mut best_per_step = Vec::new();
    let mut trials = 0u64;

    // Find the first step with nonzero ΔW
    let first_diff_step = (0..16).find(|&i| delta_w_head[i] != 0).unwrap_or(16);
    // Find steps where ΔW is zero (message mod is possible)
    let modifiable: Vec<bool> = (0..16).map(|i| delta_w_head[i] == 0).collect();

    while trials < max_trials && start.elapsed() < time_limit {
        let mut msg: [u32; 16] = [0; 16];
        for w in &mut msg {
            *w = rng.r#gen();
        }

        // Phase 1: greedy modification on steps after the first diff
        // Run both messages in parallel, modifying free W[t] to minimize diff
        let mut s1 = IV;
        let mut s2 = IV;

        // Steps 0 to first_diff_step-1: identical for both messages
        for t in 0..first_diff_step.min(r) {
            let w_sched = msg[t]; // same for both
            let (a_new, e_new) = sha256_step(s1[0], s1[1], s1[2], s1[3],
                                              s1[4], s1[5], s1[6], s1[7],
                                              K[t], w_sched);
            s1 = [a_new, s1[0], s1[1], s1[2], e_new, s1[4], s1[5], s1[6]];
            s2 = s1; // identical
        }

        // Steps from first_diff_step onward: may have diffs
        let mut per_step_dists = Vec::new();
        for t in first_diff_step.min(r)..r.min(16) {
            let w1 = msg[t];
            let w2 = msg[t] ^ delta_w_head[t];

            if modifiable[t] && t > first_diff_step {
                // Try to choose W[t] to minimize diff
                // Strategy: try the current value, plus several bit-flip
                // candidates targeting the most-different bits
                let mut best_w = w1;
                let mut best_local_dist = u32::MAX;

                // Current state diff to analyze
                let state_xor: Vec<u32> = (0..8).map(|i| s1[i] ^ s2[i]).collect();

                // Try candidate a-values that aim to cancel e_diff
                // e_new = d + T₁, so we want d1 + T₁_1 = d2 + T₁_2
                // d1 = s1[3], d2 = s2[3], so we need T₁_1 - T₁_2 = d2 - d1
                // But T₁ depends on W[t] (same for both), h, Σ₁(e), Ch(e,f,g)
                let candidates = [
                    w1,                        // keep current
                    w1 ^ 0x80000000,          // flip MSB
                    w1 ^ 0x00000001,          // flip LSB
                    rng.r#gen::<u32>(),         // random
                    rng.r#gen::<u32>(),
                    rng.r#gen::<u32>(),
                    rng.r#gen::<u32>(),
                ];

                for &cand_w in &candidates {
                    let mut ts1 = s1;
                    let mut ts2 = s2;
                    let (a1, e1) = sha256_step(ts1[0], ts1[1], ts1[2], ts1[3],
                                               ts1[4], ts1[5], ts1[6], ts1[7],
                                               K[t], cand_w);
                    let (a2, e2) = sha256_step(ts2[0], ts2[1], ts2[2], ts2[3],
                                               ts2[4], ts2[5], ts2[6], ts2[7],
                                               K[t], cand_w); // same W for both
                    ts1 = [a1, ts1[0], ts1[1], ts1[2], e1, ts1[4], ts1[5], ts1[6]];
                    ts2 = [a2, ts2[0], ts2[1], ts2[2], e2, ts2[4], ts2[5], ts2[6]];
                    let dist: u32 = (0..8).map(|i| (ts1[i] ^ ts2[i]).count_ones()).sum();
                    if dist < best_local_dist {
                        best_local_dist = dist;
                        best_w = cand_w;
                    }
                }
                msg[t] = best_w;
            }

            // Apply step with the (possibly modified) message word
            let w1_final = msg[t];
            let w2_final = msg[t] ^ delta_w_head[t];
            let (a1, e1) = sha256_step(s1[0], s1[1], s1[2], s1[3],
                                       s1[4], s1[5], s1[6], s1[7],
                                       K[t], w1_final);
            let (a2, e2) = sha256_step(s2[0], s2[1], s2[2], s2[3],
                                       s2[4], s2[5], s2[6], s2[7],
                                       K[t], w2_final);
            s1 = [a1, s1[0], s1[1], s1[2], e1, s1[4], s1[5], s1[6]];
            s2 = [a2, s2[0], s2[1], s2[2], e2, s2[4], s2[5], s2[6]];

            let dist: u32 = (0..8).map(|i| (s1[i] ^ s2[i]).count_ones()).sum();
            per_step_dists.push(dist);
        }

        // Steps 16+: expanded words (not modifiable)
        let full_w1 = expand(&msg, r);
        let mut msg2 = msg;
        for i in 0..16 { msg2[i] ^= delta_w_head[i]; }
        let full_w2 = expand(&msg2, r);

        for t in 16..r {
            let (a1, e1) = sha256_step(s1[0], s1[1], s1[2], s1[3],
                                       s1[4], s1[5], s1[6], s1[7],
                                       K[t], full_w1[t]);
            let (a2, e2) = sha256_step(s2[0], s2[1], s2[2], s2[3],
                                       s2[4], s2[5], s2[6], s2[7],
                                       K[t], full_w2[t]);
            s1 = [a1, s1[0], s1[1], s1[2], e1, s1[4], s1[5], s1[6]];
            s2 = [a2, s2[0], s2[1], s2[2], e2, s2[4], s2[5], s2[6]];

            let dist: u32 = (0..8).map(|i| (s1[i] ^ s2[i]).count_ones()).sum();
            per_step_dists.push(dist);
        }

        let final_dist: u32 = (0..8).map(|i| (s1[i] ^ s2[i]).count_ones()).sum();

        if final_dist < best_dist {
            best_dist = final_dist;
            best_msg = msg;
            best_per_step = per_step_dists.clone();
            if final_dist == 0 {
                return json!({
                    "status": "COLLISION",
                    "r": r,
                    "trials": trials,
                    "time_s": start.elapsed().as_secs_f64(),
                    "msg1": msg.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "per_step_dists": per_step_dists,
                });
            }
        }
        trials += 1;
    }

    json!({
        "status": "no_collision",
        "r": r,
        "trials": trials,
        "time_s": start.elapsed().as_secs_f64(),
        "best_dist": best_dist,
        "best_msg": best_msg.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "best_per_step_dists": best_per_step,
    })
}

/// Enhanced greedy modification: at each modifiable step, perform a
/// targeted search over many candidate W-values using BMM inversion.
pub fn enhanced_msg_mod_search(
    r: usize,
    delta_w_head: &[u32; 16],
    max_trials: u64,
    candidates_per_step: usize,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);

    let mut best_dist = u32::MAX;
    let mut best_msg = [0u32; 16];
    let mut best_per_step = Vec::new();
    let mut trials = 0u64;

    let first_diff_step = (0..16).find(|&i| delta_w_head[i] != 0).unwrap_or(16);
    let modifiable: Vec<bool> = (0..16).map(|i| delta_w_head[i] == 0).collect();

    while trials < max_trials && start.elapsed() < time_limit {
        let mut msg: [u32; 16] = [0; 16];
        for w in &mut msg {
            *w = rng.r#gen();
        }

        let mut s1 = IV;
        let mut s2 = IV;

        for t in 0..first_diff_step.min(r) {
            let (a_new, e_new) = sha256_step(s1[0], s1[1], s1[2], s1[3],
                                              s1[4], s1[5], s1[6], s1[7],
                                              K[t], msg[t]);
            s1 = [a_new, s1[0], s1[1], s1[2], e_new, s1[4], s1[5], s1[6]];
            s2 = s1;
        }

        let mut per_step_dists = Vec::new();
        for t in first_diff_step.min(r)..r.min(16) {
            if modifiable[t] && t > first_diff_step {
                let mut best_w = msg[t];
                let mut best_local_dist = u32::MAX;

                // Try many random candidates + targeted ones
                for _c in 0..candidates_per_step {
                    let cand_w: u32 = rng.r#gen();
                    let (a1, e1) = sha256_step(s1[0], s1[1], s1[2], s1[3],
                                               s1[4], s1[5], s1[6], s1[7],
                                               K[t], cand_w);
                    let (a2, e2) = sha256_step(s2[0], s2[1], s2[2], s2[3],
                                               s2[4], s2[5], s2[6], s2[7],
                                               K[t], cand_w);
                    let ns1 = [a1, s1[0], s1[1], s1[2], e1, s1[4], s1[5], s1[6]];
                    let ns2 = [a2, s2[0], s2[1], s2[2], e2, s2[4], s2[5], s2[6]];
                    let dist: u32 = (0..8).map(|i| (ns1[i] ^ ns2[i]).count_ones()).sum();
                    if dist < best_local_dist {
                        best_local_dist = dist;
                        best_w = cand_w;
                    }
                }
                msg[t] = best_w;
            }

            let w1_final = msg[t];
            let w2_final = msg[t] ^ delta_w_head[t];
            let (a1, e1) = sha256_step(s1[0], s1[1], s1[2], s1[3],
                                       s1[4], s1[5], s1[6], s1[7],
                                       K[t], w1_final);
            let (a2, e2) = sha256_step(s2[0], s2[1], s2[2], s2[3],
                                       s2[4], s2[5], s2[6], s2[7],
                                       K[t], w2_final);
            s1 = [a1, s1[0], s1[1], s1[2], e1, s1[4], s1[5], s1[6]];
            s2 = [a2, s2[0], s2[1], s2[2], e2, s2[4], s2[5], s2[6]];

            let dist: u32 = (0..8).map(|i| (s1[i] ^ s2[i]).count_ones()).sum();
            per_step_dists.push(dist);
        }

        // Steps 16+
        let full_w1 = expand(&msg, r);
        let mut msg2 = msg;
        for i in 0..16 { msg2[i] ^= delta_w_head[i]; }
        let full_w2 = expand(&msg2, r);

        for t in 16..r {
            let (a1, e1) = sha256_step(s1[0], s1[1], s1[2], s1[3],
                                       s1[4], s1[5], s1[6], s1[7],
                                       K[t], full_w1[t]);
            let (a2, e2) = sha256_step(s2[0], s2[1], s2[2], s2[3],
                                       s2[4], s2[5], s2[6], s2[7],
                                       K[t], full_w2[t]);
            s1 = [a1, s1[0], s1[1], s1[2], e1, s1[4], s1[5], s1[6]];
            s2 = [a2, s2[0], s2[1], s2[2], e2, s2[4], s2[5], s2[6]];
            let dist: u32 = (0..8).map(|i| (s1[i] ^ s2[i]).count_ones()).sum();
            per_step_dists.push(dist);
        }

        let final_dist: u32 = (0..8).map(|i| (s1[i] ^ s2[i]).count_ones()).sum();

        if final_dist < best_dist {
            best_dist = final_dist;
            best_msg = msg;
            best_per_step = per_step_dists.clone();
            if final_dist == 0 {
                let mut msg2 = msg;
                for i in 0..16 { msg2[i] ^= delta_w_head[i]; }
                return json!({
                    "status": "COLLISION",
                    "r": r,
                    "trials": trials,
                    "time_s": start.elapsed().as_secs_f64(),
                    "msg1": msg.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "per_step_dists": per_step_dists,
                });
            }
        }
        trials += 1;
    }

    json!({
        "status": "no_collision",
        "r": r,
        "trials": trials,
        "time_s": start.elapsed().as_secs_f64(),
        "best_dist": best_dist,
        "best_msg": best_msg.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "best_per_step_dists": best_per_step,
    })
}

// ───────── Monte Carlo additive trail search ──────────────────────────

fn mc_eval_additive_diff(
    r: usize,
    delta_w: &[i64; 16],
    samples: usize,
    rng: &mut StdRng,
) -> (f64, u32, u32) {
    let mut total_dist = 0u64;
    let mut best_dist = u32::MAX;
    let mut worst_dist = 0u32;

    for _ in 0..samples {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = [0u32; 16];
        for i in 0..16 {
            msg2[i] = (msg1[i] as i64).wrapping_add(delta_w[i]) as u32;
        }

        let w1 = expand(&msg1, r);
        let w2 = expand(&msg2, r);
        let s1 = compress_words(&w1, r, IV);
        let s2 = compress_words(&w2, r, IV);

        let mut dist = 0u32;
        for i in 0..8 { dist += (s1[i] ^ s2[i]).count_ones(); }
        total_dist += dist as u64;
        if dist < best_dist { best_dist = dist; }
        if dist > worst_dist { worst_dist = dist; }
    }
    let mean = total_dist as f64 / samples as f64;
    (mean, best_dist, worst_dist)
}

fn mc_additive_trail_search(
    r: usize,
    samples: usize,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);

    // Expansion-invisible words for each R
    let invisible: Vec<usize> = (0..16).filter(|&w| {
        // A word w is expansion-invisible for R steps if it doesn't appear
        // as a tap in any W[t] for t in 16..R
        let mut visible = false;
        for t in 16..r {
            let taps = [
                if t >= 2 { t - 2 } else { 999 },
                if t >= 7 { t - 7 } else { 999 },
                if t >= 15 { t - 15 } else { 999 },
                if t >= 16 { t - 16 } else { 999 },
            ];
            if taps.contains(&w) { visible = true; break; }
        }
        !visible
    }).collect();

    eprintln!("  Expansion-invisible words for R={r}: {:?}", invisible);

    let mut results: Vec<Value> = Vec::new();
    let mut global_best_mean = f64::MAX;
    let mut global_best_min = u32::MAX;

    // Phase 1: Single-word, single-bit diffs (MSB, bit 0, and selected bits)
    eprintln!("  Phase 1: single-word single-bit diffs...");
    let test_bits: Vec<u32> = vec![0, 1, 7, 15, 16, 24, 30, 31];
    for &word_idx in &invisible {
        for &bit in &test_bits {
            if start.elapsed() > time_limit { break; }
            for sign in [1i64, -1i64] {
                let delta: i64 = sign * (1i64 << bit);
                let mut dw = [0i64; 16];
                dw[word_idx] = delta;
                let (mean, best, _worst) = mc_eval_additive_diff(r, &dw, samples, &mut rng);
                if mean < global_best_mean {
                    global_best_mean = mean;
                    eprintln!("    NEW BEST mean={mean:.1} min={best} | W[{word_idx}]={}2^{bit}",
                              if sign > 0 { "+" } else { "-" });
                }
                if best < global_best_min {
                    global_best_min = best;
                }
                results.push(json!({
                    "words": [word_idx],
                    "diffs": [delta],
                    "diff_desc": format!("W[{word_idx}]={}2^{bit}", if sign > 0 { "+" } else { "-" }),
                    "mean_dist": mean,
                    "min_dist": best,
                    "samples": samples,
                }));
            }
        }
    }

    // Phase 2: Two-word diffs (MSB only, all pairs of invisible words)
    eprintln!("  Phase 2: two-word MSB diffs...");
    for (idx_a, &wa) in invisible.iter().enumerate() {
        for &wb in invisible[idx_a+1..].iter() {
            if start.elapsed() > time_limit { break; }
            for sa in [1i64, -1i64] {
                for sb in [1i64, -1i64] {
                    let mut dw = [0i64; 16];
                    dw[wa] = sa * (1i64 << 31);
                    dw[wb] = sb * (1i64 << 31);
                    let (mean, best, _) = mc_eval_additive_diff(r, &dw, samples, &mut rng);
                    if mean < global_best_mean {
                        global_best_mean = mean;
                        eprintln!("    NEW BEST mean={mean:.1} min={best} | W[{wa}]={}MSB, W[{wb}]={}MSB",
                                  if sa > 0 { "+" } else { "-" }, if sb > 0 { "+" } else { "-" });
                    }
                    if best < global_best_min { global_best_min = best; }
                    results.push(json!({
                        "words": [wa, wb],
                        "diffs": [dw[wa], dw[wb]],
                        "diff_desc": format!("W[{wa}]={}MSB,W[{wb}]={}MSB",
                            if sa>0{"+"} else{"-"}, if sb>0{"+"} else{"-"}),
                        "mean_dist": mean,
                        "min_dist": best,
                        "samples": samples,
                    }));
                }
            }
        }
    }

    // Sort by mean distance
    results.sort_by(|a, b| {
        a["mean_dist"].as_f64().unwrap().partial_cmp(&b["mean_dist"].as_f64().unwrap()).unwrap()
    });
    let top10: Vec<Value> = results.iter().take(10).cloned().collect();

    json!({
        "r": r,
        "invisible_words": invisible,
        "total_candidates": results.len(),
        "best_mean_dist": global_best_mean,
        "best_min_dist": global_best_min,
        "samples_per_candidate": samples,
        "time_s": start.elapsed().as_secs_f64(),
        "top10": top10,
    })
}

// ───────── Linearized local collision builder ─────────────────────────

fn lin_sigma0(x: u32) -> u32 { x.rotate_right(2) ^ x.rotate_right(13) ^ x.rotate_right(22) }
fn lin_sigma1(x: u32) -> u32 { x.rotate_right(6) ^ x.rotate_right(11) ^ x.rotate_right(25) }

fn linearized_local_collision(
    r: usize,
    inject_step: usize,
    inject_delta: u32,
    allowed_steps: &[usize],
    samples: usize,
    rng: &mut StdRng,
) -> Value {
    let mut delta_a = vec![0u32; r];
    let mut delta_e = vec![0u32; r];
    let mut delta_w = vec![0u32; r];
    let mut conditions = vec![0u32; r];
    let allowed_set: std::collections::HashSet<usize> = allowed_steps.iter().copied().collect();

    for t in 0..r {
        let da_prev = [
            if t >= 1 { delta_a[t-1] } else { 0 },
            if t >= 2 { delta_a[t-2] } else { 0 },
            if t >= 3 { delta_a[t-3] } else { 0 },
            if t >= 4 { delta_a[t-4] } else { 0 },
        ];
        let de_prev = [
            if t >= 1 { delta_e[t-1] } else { 0 },
            if t >= 2 { delta_e[t-2] } else { 0 },
            if t >= 3 { delta_e[t-3] } else { 0 },
            if t >= 4 { delta_e[t-4] } else { 0 },
        ];

        let d_sigma1 = lin_sigma1(de_prev[0]);
        let d_ch = de_prev[0];
        let ch_conds = de_prev[0].count_ones();
        let d_d = da_prev[3];
        let e_prop = d_d ^ d_sigma1 ^ d_ch;

        if t == inject_step {
            delta_w[t] = inject_delta;
            delta_e[t] = e_prop ^ inject_delta;
            let d_sigma0 = lin_sigma0(da_prev[0]);
            let d_maj = da_prev[0];
            let maj_conds = da_prev[0].count_ones();
            delta_a[t] = delta_e[t] ^ d_sigma0 ^ d_maj;
            conditions[t] = ch_conds + maj_conds;
        } else if t > inject_step && allowed_set.contains(&t) && t < r.saturating_sub(4) {
            delta_w[t] = e_prop;
            delta_e[t] = 0;
            let d_sigma0 = lin_sigma0(da_prev[0]);
            let d_maj = da_prev[0];
            let maj_conds = da_prev[0].count_ones();
            delta_a[t] = d_sigma0 ^ d_maj;
            conditions[t] = ch_conds + maj_conds;
        } else if t > inject_step {
            delta_w[t] = 0;
            delta_e[t] = e_prop;
            let d_sigma0 = lin_sigma0(da_prev[0]);
            let d_maj = da_prev[0];
            let maj_conds = da_prev[0].count_ones();
            delta_a[t] = e_prop ^ d_sigma0 ^ d_maj;
            conditions[t] = ch_conds + maj_conds;
        } else {
            delta_e[t] = 0;
            delta_a[t] = 0;
        }
    }

    let dead_from = r.saturating_sub(4);
    let mut collision_dist = 0u32;
    for t in dead_from..r {
        collision_dist += delta_a[t].count_ones() + delta_e[t].count_ones();
    }
    let total_conds: u32 = conditions.iter().sum();

    // Monte Carlo validation
    let mut mc_total = 0u64;
    let mut mc_best = u32::MAX;
    for _ in 0..samples {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = [0u32; 16];
        for i in 0..16 {
            msg2[i] = msg1[i] ^ if i < delta_w.len() { delta_w[i] } else { 0 };
        }
        let w1 = expand(&msg1, r);
        let w2 = expand(&msg2, r);
        let s1 = compress_words(&w1, r, IV);
        let s2 = compress_words(&w2, r, IV);
        let mut dist = 0u32;
        for i in 0..8 { dist += (s1[i] ^ s2[i]).count_ones(); }
        mc_total += dist as u64;
        if dist < mc_best { mc_best = dist; }
    }
    let mc_mean = mc_total as f64 / samples as f64;

    let head: Vec<String> = (0..16.min(r)).filter(|&i| delta_w[i] != 0)
        .map(|i| format!("W[{i}]={:#010x}(hw={})", delta_w[i], delta_w[i].count_ones()))
        .collect();

    json!({
        "inject_step": inject_step,
        "inject_delta": format!("{inject_delta:#010x}"),
        "allowed_correction_steps": allowed_steps,
        "linearized_collision_dist": collision_dist,
        "total_conditions": total_conds,
        "head_diffs": head,
        "delta_w_hex": delta_w.iter().take(16).map(|d| format!("{d:08x}")).collect::<Vec<_>>(),
        "delta_a_hw": delta_a.iter().map(|d| d.count_ones()).collect::<Vec<u32>>(),
        "delta_e_hw": delta_e.iter().map(|d| d.count_ones()).collect::<Vec<u32>>(),
        "conditions_per_step": conditions,
        "mc_mean_dist": mc_mean,
        "mc_best_dist": mc_best,
        "mc_samples": samples,
    })
}

fn local_collision_search(r: usize, samples: usize, seed: u64, time_limit: Duration) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);

    let invisible: Vec<usize> = (0..16).filter(|&w| {
        for t in 16..r {
            let taps = [t.wrapping_sub(2), t.wrapping_sub(7), t.wrapping_sub(15), t.wrapping_sub(16)];
            if taps.contains(&w) { return false; }
        }
        true
    }).collect();

    eprintln!("  Expansion-invisible: {:?}", invisible);
    let mut results: Vec<Value> = Vec::new();

    let bits = [0u32, 7, 15, 16, 24, 30, 31];
    for &inject_step in &invisible {
        for &bit in &bits {
            if start.elapsed() > time_limit { break; }
            let delta = 1u32 << bit;
            let correction: Vec<usize> = invisible.iter().copied()
                .filter(|&s| s > inject_step).collect();
            let result = linearized_local_collision(r, inject_step, delta, &correction, samples, &mut rng);
            let lin_dist = result["linearized_collision_dist"].as_u64().unwrap();
            let mc_mean = result["mc_mean_dist"].as_f64().unwrap();
            let mc_best = result["mc_best_dist"].as_u64().unwrap();
            let total_conds = result["total_conditions"].as_u64().unwrap();
            eprintln!("    W[{inject_step}] bit {bit}: lin={lin_dist}, mc_mean={mc_mean:.1}, mc_best={mc_best}, conds={total_conds}");
            results.push(json!({
                "inject_step": inject_step, "bit": bit,
                "lin_dist": lin_dist, "mc_mean": mc_mean, "mc_best": mc_best,
                "total_conditions": total_conds, "detail": result,
            }));
        }
    }

    results.sort_by(|a, b| a["mc_mean"].as_f64().unwrap().partial_cmp(&b["mc_mean"].as_f64().unwrap()).unwrap());
    let top10: Vec<Value> = results.iter().take(10).cloned().collect();

    json!({
        "r": r, "invisible_words": invisible,
        "total_candidates": results.len(),
        "time_s": start.elapsed().as_secs_f64(),
        "top10": top10,
    })
}

// ───────── BMM collision search ───────────────────────────────────────

fn sha256_one_step(t: usize, a_prev: [u32; 4], e_prev: [u32; 4], w: u32) -> (u32, u32) {
    let sigma1 = e_prev[0].rotate_right(6) ^ e_prev[0].rotate_right(11) ^ e_prev[0].rotate_right(25);
    let ch = (e_prev[0] & e_prev[1]) ^ (!e_prev[0] & e_prev[2]);
    let sigma0 = a_prev[0].rotate_right(2) ^ a_prev[0].rotate_right(13) ^ a_prev[0].rotate_right(22);
    let maj = (a_prev[0] & a_prev[1]) ^ (a_prev[0] & a_prev[2]) ^ (a_prev[1] & a_prev[2]);
    let t2 = sigma0.wrapping_add(maj);
    let t1 = e_prev[3].wrapping_add(sigma1).wrapping_add(ch).wrapping_add(K[t]).wrapping_add(w);
    let e_new = a_prev[3].wrapping_add(t1);
    let a_new = t1.wrapping_add(t2);
    (a_new, e_new)
}

fn collision_dist_r(r: usize, msg1: &[u32; 16], msg2: &[u32; 16]) -> u32 {
    collision_dist_r_iv(r, msg1, msg2, &IV)
}

fn collision_dist_r_iv(r: usize, msg1: &[u32; 16], msg2: &[u32; 16], iv: &[u32; 8]) -> u32 {
    let w1 = expand(msg1, r);
    let w2 = expand(msg2, r);
    let mut a1 = [iv[0], iv[1], iv[2], iv[3]];
    let mut e1 = [iv[4], iv[5], iv[6], iv[7]];
    let mut a2 = a1;
    let mut e2 = e1;
    let mut a1_v = Vec::with_capacity(r);
    let mut e1_v = Vec::with_capacity(r);
    let mut a2_v = Vec::with_capacity(r);
    let mut e2_v = Vec::with_capacity(r);
    for t in 0..r {
        let (a1n, e1n) = sha256_one_step(t, a1, e1, w1[t]);
        let (a2n, e2n) = sha256_one_step(t, a2, e2, w2[t]);
        a1_v.push(a1n); e1_v.push(e1n);
        a2_v.push(a2n); e2_v.push(e2n);
        a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
        a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
    }
    let dead = r.saturating_sub(4);
    let mut dist = 0u32;
    for t in dead..r {
        dist += (a1_v[t] ^ a2_v[t]).count_ones();
        dist += (e1_v[t] ^ e2_v[t]).count_ones();
    }
    dist
}

fn small_sigma0(x: u32) -> u32 {
    x.rotate_right(7) ^ x.rotate_right(18) ^ (x >> 3)
}

fn small_sigma1(x: u32) -> u32 {
    x.rotate_right(17) ^ x.rotate_right(19) ^ (x >> 10)
}

fn big_sigma0(x: u32) -> u32 {
    x.rotate_right(2) ^ x.rotate_right(13) ^ x.rotate_right(22)
}

fn big_sigma1(x: u32) -> u32 {
    x.rotate_right(6) ^ x.rotate_right(11) ^ x.rotate_right(25)
}

fn ch(e: u32, f: u32, g: u32) -> u32 {
    (e & f) ^ (!e & g)
}

fn maj(a: u32, b: u32, c: u32) -> u32 {
    (a & b) ^ (a & c) ^ (b & c)
}

// --- Differential trail framework for designed characteristics ---

/// XOR-differential probability of 32-bit modular addition: Pr[α ⊕ β → γ]
/// where x ⊕ x' = α, y ⊕ y' = β, (x+y) ⊕ (x'+y') = γ.
///
/// Uses the Lipmaa-Moriai formula: the differential is possible iff
/// (α ⊕ β ⊕ γ) & (α ⊕ γ) & 0xFFFFFFFE == 0,
/// and the probability is 2^(-k) where k = hw((α ⊕ β ⊕ γ) & 0xFFFFFFFE)
/// when the condition is satisfiable, counting the number of "free" carry bits.
///
/// Returns log2 probability (negative), or None if impossible.
fn xdp_add(alpha: u32, beta: u32, gamma: u32) -> Option<f64> {
    let eq = !(alpha ^ beta ^ gamma);
    // For each bit position i > 0, the carry must be consistent
    // The differential is possible iff for each bit i, the carry conditions are satisfiable
    // Lipmaa-Moriai: impossible iff any bit i>0 has (alpha_i XOR gamma_i)=1 AND (beta_i XOR gamma_i)=1
    // AND the previous bit doesn't allow a free carry choice
    //
    // Simplified: check the Mouha-Preneel characterization
    let mask = 0xFFFFFFFEu32;
    // Necessary condition
    let impossible = (alpha ^ beta ^ gamma) & ((alpha ^ gamma) | (beta ^ gamma)) & mask;
    // This isn't quite right for the full characterization. Use the exact DP formula:
    // The XOR-differential probability xdp+ for 32-bit addition is:
    //   possible iff for all i in 1..31: not(alpha_i XOR gamma_i = 1 AND beta_i XOR gamma_i = 1 AND eq_{i-1} = 0)
    //   where eq_i = NOT(alpha_i XOR beta_i XOR gamma_i)
    for i in 1..32u32 {
        let ai = (alpha >> i) & 1;
        let bi = (beta >> i) & 1;
        let gi = (gamma >> i) & 1;
        let eq_prev = ((eq >> (i - 1)) & 1) == 1;
        if (ai ^ gi) == 1 && (bi ^ gi) == 1 && !eq_prev {
            return None; // impossible differential
        }
    }
    // Count free carry positions: positions i > 0 where eq_i = 1
    let free_carries = (eq & mask).count_ones();
    // Probability = 2^(-(31 - free_carries)) ... actually the formula is:
    // log2(prob) = -(number of non-free positions among bits 1..31)
    // A position i is "free" if eq_{i-1} = 1 (the previous bit's XOR is zero)
    let mut log2_prob = 0i32;
    for i in 1..32u32 {
        let eq_prev = ((eq >> (i - 1)) & 1) == 1;
        if !eq_prev {
            // This bit's carry is determined; check if it's consistent
            let ai = (alpha >> i) & 1;
            let bi = (beta >> i) & 1;
            let gi = (gamma >> i) & 1;
            if (ai ^ gi) == 1 && (bi ^ gi) == 1 {
                return None; // already checked but be safe
            }
            // Carry is determined, no probability cost
        } else {
            // eq_{i-1} = 1: carry at position i is free
            // But we need to check if the output bit matches for BOTH carry values
            let ai = (alpha >> i) & 1;
            let bi = (beta >> i) & 1;
            let gi = (gamma >> i) & 1;
            let eq_i = (ai ^ bi ^ gi) == 0;
            if !eq_i {
                // Output bit differs: only one carry value works, costs 1 bit of probability
                log2_prob -= 1;
            }
            // If eq_i is true, both carry values give the same output: no probability cost
        }
    }
    Some(log2_prob as f64)
}

/// XOR-differential probability of Ch(e,f,g) at a single bit position.
/// Given XOR diffs de, df, dg (each 0 or 1), and desired output diff dout,
/// returns the number of (e,f,g) values (out of 8) that produce dout.
fn ch_bit_dp(de: u32, df: u32, dg: u32, dout: u32) -> u32 {
    let mut count = 0u32;
    for efg in 0..8u32 {
        let e = (efg >> 2) & 1;
        let f = (efg >> 1) & 1;
        let g = efg & 1;
        let c1 = (e & f) ^ ((1 - e) & g);
        let e2 = e ^ de;
        let f2 = f ^ df;
        let g2 = g ^ dg;
        let c2 = (e2 & f2) ^ ((1 - e2) & g2);
        if (c1 ^ c2) == dout {
            count += 1;
        }
    }
    count
}

/// XOR-differential probability of Maj(a,b,c) at a single bit position.
fn maj_bit_dp(da: u32, db: u32, dc: u32, dout: u32) -> u32 {
    let mut count = 0u32;
    for abc in 0..8u32 {
        let a = (abc >> 2) & 1;
        let b = (abc >> 1) & 1;
        let c = abc & 1;
        let m1 = (a & b) ^ (a & c) ^ (b & c);
        let a2 = a ^ da;
        let b2 = b ^ db;
        let c2 = c ^ dc;
        let m2 = (a2 & b2) ^ (a2 & c2) ^ (b2 & c2);
        if (m1 ^ m2) == dout {
            count += 1;
        }
    }
    count
}

/// Compute XOR-differential probability of Ch over all 32 bits.
/// Returns log2 of the probability, or None if impossible.
fn xdp_ch(de: u32, df: u32, dg: u32, dout: u32) -> Option<f64> {
    let mut log2p = 0.0f64;
    for i in 0..32u32 {
        let dei = (de >> i) & 1;
        let dfi = (df >> i) & 1;
        let dgi = (dg >> i) & 1;
        let doi = (dout >> i) & 1;
        let count = ch_bit_dp(dei, dfi, dgi, doi);
        if count == 0 {
            return None; // impossible
        }
        log2p += (count as f64 / 8.0).log2();
    }
    Some(log2p)
}

/// Compute XOR-differential probability of Maj over all 32 bits.
fn xdp_maj(da: u32, db: u32, dc: u32, dout: u32) -> Option<f64> {
    let mut log2p = 0.0f64;
    for i in 0..32u32 {
        let dai = (da >> i) & 1;
        let dbi = (db >> i) & 1;
        let dci = (dc >> i) & 1;
        let doi = (dout >> i) & 1;
        let count = maj_bit_dp(dai, dbi, dci, doi);
        if count == 0 {
            return None;
        }
        log2p += (count as f64 / 8.0).log2();
    }
    Some(log2p)
}

/// A differential trail step: XOR differences entering and leaving each step.
#[derive(Clone, Debug, Serialize, Deserialize)]
struct TrailStep {
    step: usize,
    dw: u32,          // XOR diff in message/expansion word
    da_in: u32,       // XOR diff of a entering this step (a register = a[t-1])
    de_in: u32,       // XOR diff of e entering this step (e register = e[t-1])
    da_out: u32,      // XOR diff of a produced by this step (new a[t])
    de_out: u32,      // XOR diff of e produced by this step (new e[t])
}

/// Evaluate a designed differential trail's probability per step.
/// For each step, computes the probability that the prescribed output diffs
/// are achieved given the input diffs and the message diff.
///
/// The SHA-256 step function is:
///   T1 = h + Σ₁(e) + Ch(e,f,g) + K + W
///   T2 = Σ₀(a) + Maj(a,b,c)
///   new_e = d + T1
///   new_a = T1 + T2
///
/// XOR diffs through the step:
///   ΔΣ₁ = Σ₁(Δe) [deterministic, GF(2)-linear]
///   ΔCh: depends on (Δe, Δf, Δg) with bit-wise probability
///   ΔΣ₀ = Σ₀(Δa) [deterministic]
///   ΔMaj: depends on (Δa, Δb, Δc) with bit-wise probability
///   Δnew_e involves addition of d + T1 → xdp_add probability
///   Δnew_a involves addition of T1 + T2 → xdp_add probability
fn evaluate_trail_step(
    step: &TrailStep,
    // Shifted state diffs: [a[t-1], a[t-2], a[t-3], a[t-4]] and similar for e
    da_state: [u32; 4], // XOR diffs of (a, b, c, d) entering this step
    de_state: [u32; 4], // XOR diffs of (e, f, g, h) entering this step
) -> Option<f64> {
    let da = da_state[0]; // Δa (position a)
    let db = da_state[1]; // Δb = Δa[t-2]
    let dc = da_state[2]; // Δc = Δa[t-3]
    let dd = da_state[3]; // Δd = Δa[t-4]
    let de = de_state[0]; // Δe (position e)
    let df = de_state[1]; // Δf = Δe[t-2]
    let dg = de_state[2]; // Δg = Δe[t-3]
    let dh = de_state[3]; // Δh = Δe[t-4]

    let mut total_log2p = 0.0f64;

    // Σ₁(e) is GF(2)-linear: ΔΣ₁ = Σ₁(Δe) = ROTR6(Δe) ^ ROTR11(Δe) ^ ROTR25(Δe)
    let d_sigma1 = big_sigma1(de);

    // Ch(e,f,g): probability depends on (Δe, Δf, Δg)
    // We need to find Δ(Ch) such that the overall step probability is maximized.
    // For a designed trail, Δ(Ch) is implied by ΔT1.
    // ΔT1 = Δh + ΔΣ₁ + ΔCh + ΔW (all additions mod 2^32)
    // Δnew_e = Δd + ΔT1 (addition)
    // So ΔT1 is determined by what we want Δnew_e to be:
    // We need to find compatible ΔCh and check addition probabilities.

    // Σ₀(a) is GF(2)-linear: ΔΣ₀ = Σ₀(Δa) = ROTR2(Δa) ^ ROTR13(Δa) ^ ROTR22(Δa)
    let d_sigma0 = big_sigma0(da);

    // The step involves two additions:
    //   T1 = h + (Σ₁(e) + Ch(e,f,g)) + (K + W)
    //   T2 = Σ₀(a) + Maj(a,b,c)
    //   new_e = d + T1
    //   new_a = T1 + T2
    //
    // In XOR-differential model, we need to enumerate possible intermediate
    // XOR diffs. This is complex because additions create probabilistic
    // carry chains. For a designed trail, we typically fix the output diffs
    // and compute the probability.
    //
    // Simplified approach: treat each nonlinear operation independently.
    // This gives an UPPER BOUND on the trail probability (the actual probability
    // could be lower due to correlated carry chains).

    // For Ch: enumerate all possible ΔCh values and their probabilities
    // For each bit, Ch can output 0 or 1 diff independently
    // We need to find the ΔCh that makes the overall step work

    // This is too complex for a simple function. For now, compute the
    // Ch and Maj probabilities assuming independent bits, then estimate
    // the addition probabilities.

    // Approach: compute ΔCh = target from the step function constraints
    // From new_e: Δd + ΔT1 → Δnew_e (addition, probability from xdp_add)
    // From new_a: ΔT1 + ΔT2 → Δnew_a (addition, probability from xdp_add)
    // ΔT1 = Δh + ΔΣ₁ + ΔCh + ΔW (this is XOR of multiple additive components)

    // For the XOR-linear approximation: treat additions as XOR
    // Then ΔT1_xor = Δh ⊕ ΔΣ₁ ⊕ ΔCh ⊕ ΔW
    // Δnew_e_xor = Δd ⊕ ΔT1_xor
    // So ΔCh = ΔT1_xor ⊕ Δh ⊕ ΔΣ₁ ⊕ ΔW
    //        = (Δnew_e ⊕ Δd) ⊕ Δh ⊕ ΔΣ₁ ⊕ ΔW

    let dt1_target = step.de_out ^ dd; // ΔT1 from XOR approximation of new_e = d + T1
    let dch_target = dt1_target ^ dh ^ d_sigma1 ^ step.dw;

    // Probability of Ch producing dch_target given (Δe, Δf, Δg)
    let ch_prob = xdp_ch(de, df, dg, dch_target)?;
    total_log2p += ch_prob;

    // Similarly for Maj and T2:
    // ΔT2_xor = ΔΣ₀ ⊕ ΔMaj
    // Δnew_a = ΔT1 ⊕ ΔT2 (XOR approximation)
    // ΔT2 = Δnew_a ⊕ ΔT1 = Δnew_a ⊕ dt1_target
    let dt2_target = step.da_out ^ dt1_target;
    let dmaj_target = dt2_target ^ d_sigma0;

    let maj_prob = xdp_maj(da, db, dc, dmaj_target)?;
    total_log2p += maj_prob;

    // For the addition probabilities (carry chain effects):
    // new_e = d + T1: probability of (Δd, ΔT1) → Δnew_e
    let add_e_prob = xdp_add(dd, dt1_target, step.de_out)?;
    total_log2p += add_e_prob;

    // new_a = T1 + T2: probability of (ΔT1, ΔT2) → Δnew_a
    let add_a_prob = xdp_add(dt1_target, dt2_target, step.da_out)?;
    total_log2p += add_a_prob;

    // T1 itself is a sum: T1 = h + Σ₁(e) + Ch(e,f,g) + K + W
    // The additions within T1 also have carry probabilities.
    // For simplicity, we account for the main two additions (new_e, new_a)
    // and the Ch/Maj probabilities. The T1 internal additions are additional
    // probability costs that this estimate doesn't capture.

    Some(total_log2p)
}

/// Evaluate a complete differential trail's total probability.
fn evaluate_trail(trail: &[TrailStep]) -> Option<f64> {
    if trail.is_empty() { return Some(0.0); }
    let mut total = 0.0f64;
    // Track shifted state diffs
    let mut da_state = [0u32; 4]; // initially no diff
    let mut de_state = [0u32; 4];
    for step in trail {
        let p = evaluate_trail_step(step, da_state, de_state)?;
        total += p;
        // Shift state: new a/e becomes position 0, old positions shift
        da_state = [step.da_out, da_state[0], da_state[1], da_state[2]];
        de_state = [step.de_out, de_state[0], de_state[1], de_state[2]];
    }
    Some(total)
}

/// Build the trail from our greedy R=18/19 solution and evaluate its probability.
fn analyze_greedy_trail(r: usize, msg1: &[u32; 16], msg2: &[u32; 16]) -> Value {
    let w1 = expand(msg1, r);
    let w2 = expand(msg2, r);
    let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
    let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
    let mut a2 = a1;
    let mut e2 = e1;

    let mut trail = Vec::new();
    for t in 0..r {
        let (a1n, e1n) = sha256_one_step(t, a1, e1, w1[t]);
        let (a2n, e2n) = sha256_one_step(t, a2, e2, w2[t]);

        trail.push(TrailStep {
            step: t,
            dw: w1[t] ^ w2[t],
            da_in: a1[0] ^ a2[0],
            de_in: e1[0] ^ e2[0],
            da_out: a1n ^ a2n,
            de_out: e1n ^ e2n,
        });

        a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
        a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
    }

    let total_prob = evaluate_trail(&trail);

    let mut da_st = [0u32; 4];
    let mut de_st = [0u32; 4];
    let steps_json: Vec<Value> = trail.iter().map(|s| {
        let p = evaluate_trail_step(s, da_st, de_st);
        let v = json!({
            "step": s.step,
            "dw_hw": s.dw.count_ones(),
            "da_out_hw": s.da_out.count_ones(),
            "de_out_hw": s.de_out.count_ones(),
            "dw": format!("{:08x}", s.dw),
            "da_out": format!("{:08x}", s.da_out),
            "de_out": format!("{:08x}", s.de_out),
            "step_log2p": p,
        });
        da_st = [s.da_out, da_st[0], da_st[1], da_st[2]];
        de_st = [s.de_out, de_st[0], de_st[1], de_st[2]];
        v
    }).collect();

    json!({
        "r": r,
        "total_log2_prob": total_prob,
        "trail": steps_json,
        "collision_dist": collision_dist_r(r, msg1, msg2),
    })
}

// --- Additive differential framework ---
// In the additive model, modular additions are deterministic (probability 1),
// but XOR-based operations (rotations, shifts, Ch, Maj, Sigma) have probabilistic
// additive differentials that depend on actual values.
//
// For a function f that uses XOR/rotation/shift:
//   Given additive diff Δ = x' - x (mod 2^32),
//   the additive output diff f(x') - f(x) depends on the carry propagation
//   from the addition x + Δ into the XOR-based bits.
//
// For Σ₁(e) = ROTR6(e) ⊕ ROTR11(e) ⊕ ROTR25(e):
//   Σ₁(e + Δ) - Σ₁(e) is NOT a simple function of Δ — it depends on e.
//   But for small Δ (few bits), the carry propagation is limited, and the
//   number of distinct additive output diffs is small.

/// Compute the additive differential distribution of big_sigma1 for a given
/// additive input diff delta. Samples N random inputs and returns a histogram
/// of output additive diffs.
fn adp_sigma1_sample(delta: u32, n_samples: u32, seed: u64) -> Vec<(u32, u32)> {
    let mut rng = StdRng::seed_from_u64(seed);
    let mut counts = std::collections::HashMap::new();
    for _ in 0..n_samples {
        let e: u32 = rng.r#gen();
        let e2 = e.wrapping_add(delta);
        let out_diff = big_sigma1(e2).wrapping_sub(big_sigma1(e));
        *counts.entry(out_diff).or_insert(0u32) += 1;
    }
    let mut v: Vec<(u32, u32)> = counts.into_iter().collect();
    v.sort_by(|a, b| b.1.cmp(&a.1));
    v
}

/// For the standard greedy trail (inject step 3 bit 0), compute the probability
/// distribution of ΔW[18] in the additive model, and the resulting collision
/// distance distribution.
fn additive_trail_analysis(r: usize, n_samples: u64, seed: u64) -> Value {
    let mut rng = StdRng::seed_from_u64(seed);
    let mut dist_hist = std::collections::HashMap::<u32, u64>::new();
    let mut dw18_hist = std::collections::HashMap::<u32, u64>::new();
    let mut best_dist = u32::MAX;
    let mut sigma0_add_hist = std::collections::HashMap::<u32, u64>::new();

    for _ in 0..n_samples {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = msg1;
        msg2[3] ^= 1;

        // Greedy correction
        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut a2 = a1; let mut e2 = e1;
        for t in 0..16.min(r) {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);
            if t != 3 && !(a1 == a2 && e1 == e2) {
                let mut bw = msg1[t]; let mut bhw = u32::MAX;
                { let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                  let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                  if hw < bhw { bhw = hw; bw = msg1[t]; } }
                { let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                  let de = e2n_unc.wrapping_sub(e1n);
                  let w2 = msg1[t].wrapping_sub(de);
                  let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                  let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                  if hw < bhw { bhw = hw; bw = w2; } }
                { let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                  let da = a2n_unc.wrapping_sub(a1n);
                  let w2 = msg1[t].wrapping_sub(da);
                  let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                  let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                  if hw < bhw { bhw = hw; bw = w2; } }
                msg2[t] = bw;
            }
            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        let dist = collision_dist_r(r, &msg1, &msg2);
        *dist_hist.entry(dist).or_insert(0) += 1;
        if dist < best_dist { best_dist = dist; }

        // Compute ΔW[18] additive
        if r >= 19 {
            let w1 = expand(&msg1, r);
            let w2 = expand(&msg2, r);
            let dw18_add = w2[18].wrapping_sub(w1[18]);
            let dw18_xor_hw = (w1[18] ^ w2[18]).count_ones();
            *dw18_hist.entry(dw18_xor_hw).or_insert(0) += 1;

            let s0_add = small_sigma0(msg2[3]).wrapping_sub(small_sigma0(msg1[3]));
            *sigma0_add_hist.entry(s0_add).or_insert(0) += 1;
        }
    }

    let mut dist_summary: Vec<(u32, u64)> = dist_hist.into_iter().collect();
    dist_summary.sort_by_key(|&(d, _)| d);

    let mut dw18_summary: Vec<(u32, u64)> = dw18_hist.into_iter().collect();
    dw18_summary.sort_by_key(|&(hw, _)| hw);

    let mut s0_summary: Vec<(String, u64)> = sigma0_add_hist.into_iter()
        .map(|(v, c)| (format!("{v:08x}"), c))
        .collect();
    s0_summary.sort_by(|a, b| b.1.cmp(&a.1));

    json!({
        "r": r,
        "n_samples": n_samples,
        "best_dist": best_dist,
        "dist_distribution": dist_summary.iter()
            .map(|(d, c)| json!({"dist": d, "count": c, "frac": *c as f64 / n_samples as f64}))
            .collect::<Vec<_>>(),
        "dw18_xor_hw_distribution": dw18_summary.iter()
            .map(|(hw, c)| json!({"hw": hw, "count": c, "frac": *c as f64 / n_samples as f64}))
            .collect::<Vec<_>>(),
        "sigma0_add_distribution": s0_summary.iter().take(10)
            .map(|(v, c)| json!({"value": v, "count": c, "frac": *c as f64 / n_samples as f64}))
            .collect::<Vec<_>>(),
    })
}

/// Among R=18 collisions, what is the distribution of ΔW[18]?
/// If we find an R=18 collision with ΔW[18]=0, that's an R=19 collision.
/// Step-4 injection: inject ΔW[4] instead of ΔW[3].
/// Key insight: corrections at steps 5-8 don't affect W[16]-W[18] expansion,
/// and σ₀(ΔW[3])=0 since ΔW[3]=0. So ΔW[18] = Δmsg[11], which is 0 if
/// we don't correct at step 11. The expansion barrier vanishes!
///
/// Forbidden corrections (would create expansion diff in collision window):
/// - Step 9: msg[9] appears in W[16]
/// - Step 10: msg[10] appears in W[17]
/// - Step 11: msg[11] appears in W[18]
/// - Step 14: msg[14] appears in W[16] via σ₁
/// - Step 15: msg[15] appears in W[17] via σ₁
///
/// Safe corrections: steps 5, 6, 7, 8, 12, 13
fn step4_inject_search(r: usize, max_trials: u64, seed: u64, time_limit: Duration) -> Value {
    let start = std::time::Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut best_dist = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut dist_hist = std::collections::HashMap::<u32, u64>::new();
    let mut collision_count = 0u64;

    let inject_step: usize = std::env::var("INJECT_STEP")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(4);
    // Determine forbidden corrections based on injection step
    // For R=19: W[16..=18] must have ΔW = 0
    // W[16] = σ₁(msg[14]) + msg[9] + σ₀(msg[1]) + msg[0]
    // W[17] = σ₁(msg[15]) + msg[10] + σ₀(msg[2]) + msg[1]
    // W[18] = σ₁(W[16]) + msg[11] + σ₀(msg[3]) + msg[2]
    // Forbidden: any msg[t] that appears in W[16..=18] AND would be corrected
    let forbidden: Vec<usize> = match inject_step {
        4 => vec![9, 10, 11, 14, 15],  // keep W[16]-W[18] clean
        3 => vec![],                     // standard: no forbidden (reference)
        _ => vec![],
    };
    let no_forbid: bool = std::env::var("NO_FORBID").is_ok();
    let forbidden = if no_forbid { vec![] } else { forbidden };

    for trial in 0..max_trials {
        if trial % 100_000 == 0 && trial > 0 && start.elapsed() > time_limit { break; }

        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = msg1;
        msg2[inject_step] ^= 1; // Inject at configurable step

        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut a2 = a1; let mut e2 = e1;

        for t in 0..16.min(r) {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);
            let can_correct = t != inject_step && !(a1 == a2 && e1 == e2) && !forbidden.contains(&t);
            if can_correct {
                let mut bw = msg1[t]; let mut bhw = u32::MAX;
                { let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                  let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                  if hw < bhw { bhw = hw; bw = msg1[t]; } }
                { let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                  let de = e2n_unc.wrapping_sub(e1n);
                  let w2 = msg1[t].wrapping_sub(de);
                  let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                  let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                  if hw < bhw { bhw = hw; bw = w2; } }
                { let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                  let da = a2n_unc.wrapping_sub(a1n);
                  let w2 = msg1[t].wrapping_sub(da);
                  let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                  let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                  if hw < bhw { bhw = hw; bw = w2; } }
                msg2[t] = bw;
            }
            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        let dist = collision_dist_r(r, &msg1, &msg2);
        *dist_hist.entry(dist).or_insert(0) += 1;
        if dist < best_dist {
            best_dist = dist;
            best_msg1 = msg1;
            best_msg2 = msg2;
            eprintln!("  trial {trial}: new best dist={dist}");
        }
        if dist == 0 {
            collision_count += 1;
            eprintln!("*** R={r} COLLISION via step-4 injection at trial {trial} ***");
        }
    }

    let total = dist_hist.values().sum::<u64>();
    let mut dist_sorted: Vec<(u32, u64)> = dist_hist.into_iter().collect();
    dist_sorted.sort_by_key(|&(d, _)| d);

    // Verify expansion diffs for best solution
    let w1 = expand(&best_msg1, r.max(19));
    let w2 = expand(&best_msg2, r.max(19));
    let mut exp_diffs = Vec::new();
    for t in 16..r.max(19) {
        let dw = w1[t] ^ w2[t];
        if dw != 0 {
            exp_diffs.push(json!({"step": t, "dw_xor": format!("{dw:08x}"), "hw": dw.count_ones()}));
        }
    }

    json!({
        "mode": "step4-inject",
        "r": r,
        "inject_step": inject_step,
        "inject_diff": format!("W[{inject_step}] ^= 1"),
        "forbidden_corrections": [9, 10, 11, 14, 15],
        "total_trials": total,
        "best_dist": best_dist,
        "collision_count": collision_count,
        "expansion_diffs_best": exp_diffs,
        "best_msg1": best_msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "best_msg2": best_msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "dist_distribution": dist_sorted.iter().take(20)
            .map(|(d, c)| json!({"dist": d, "count": c, "frac": *c as f64 / total as f64}))
            .collect::<Vec<_>>(),
    })
}

fn conditional_expansion_analysis(n_collisions_target: u64, seed: u64) -> Value {
    let mut rng = StdRng::seed_from_u64(seed);
    let mut total_trials = 0u64;
    let mut n_collisions = 0u64;
    let mut dw18_hw_hist = std::collections::HashMap::<u32, u64>::new();
    let mut dw18_add_hist = std::collections::HashMap::<u32, u64>::new();
    let mut best_dw18_hw = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut r19_dists = Vec::new();

    while n_collisions < n_collisions_target {
        total_trials += 1;
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = msg1;
        msg2[3] ^= 1;
        // Greedy correction
        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut a2 = a1; let mut e2 = e1;
        for t in 0..16 {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);
            if t != 3 && !(a1 == a2 && e1 == e2) {
                let mut bw = msg1[t]; let mut bhw = u32::MAX;
                { let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                  let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                  if hw < bhw { bhw = hw; bw = msg1[t]; } }
                { let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                  let de = e2n_unc.wrapping_sub(e1n);
                  let w2 = msg1[t].wrapping_sub(de);
                  let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                  let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                  if hw < bhw { bhw = hw; bw = w2; } }
                { let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                  let da = a2n_unc.wrapping_sub(a1n);
                  let w2 = msg1[t].wrapping_sub(da);
                  let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                  let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                  if hw < bhw { bhw = hw; bw = w2; } }
                msg2[t] = bw;
            }
            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }
        let dist18 = collision_dist_r(18, &msg1, &msg2);
        if dist18 == 0 {
            n_collisions += 1;
            let w1 = expand(&msg1, 19);
            let w2 = expand(&msg2, 19);
            let dw18_xor = w1[18] ^ w2[18];
            let dw18_add = w2[18].wrapping_sub(w1[18]);
            let hw = dw18_xor.count_ones();
            *dw18_hw_hist.entry(hw).or_insert(0) += 1;
            *dw18_add_hist.entry(dw18_add).or_insert(0) += 1;
            let dist19 = collision_dist_r(19, &msg1, &msg2);
            r19_dists.push(dist19);
            if hw < best_dw18_hw {
                best_dw18_hw = hw;
                best_msg1 = msg1;
                best_msg2 = msg2;
                eprintln!("  collision #{n_collisions}: ΔW[18] hw={hw} dist19={dist19}");
            }
            if dist19 == 0 {
                eprintln!("*** R=19 COLLISION FOUND at trial {total_trials} ***");
            }
        }
    }

    let mut dw18_hw_sorted: Vec<(u32, u64)> = dw18_hw_hist.into_iter().collect();
    dw18_hw_sorted.sort_by_key(|&(hw, _)| hw);
    let mut dw18_add_sorted: Vec<(u32, u64)> = dw18_add_hist.into_iter().collect();
    dw18_add_sorted.sort_by(|a, b| b.1.cmp(&a.1));

    let mut r19_hist = std::collections::HashMap::<u32, u64>::new();
    for d in &r19_dists {
        *r19_hist.entry(*d).or_insert(0) += 1;
    }
    let mut r19_sorted: Vec<(u32, u64)> = r19_hist.into_iter().collect();
    r19_sorted.sort_by_key(|&(d, _)| d);

    json!({
        "total_trials": total_trials,
        "n_collisions_r18": n_collisions,
        "collision_rate_r18": n_collisions as f64 / total_trials as f64,
        "best_dw18_xor_hw": best_dw18_hw,
        "dw18_xor_hw_distribution": dw18_hw_sorted.iter()
            .map(|(hw, c)| json!({"hw": hw, "count": c, "frac": *c as f64 / n_collisions as f64}))
            .collect::<Vec<_>>(),
        "dw18_add_top10": dw18_add_sorted.iter().take(10)
            .map(|(v, c)| json!({"value": format!("{v:08x}"), "count": c, "frac": *c as f64 / n_collisions as f64}))
            .collect::<Vec<_>>(),
        "r19_dist_distribution": r19_sorted.iter()
            .map(|(d, c)| json!({"dist": d, "count": c, "frac": *c as f64 / n_collisions as f64}))
            .collect::<Vec<_>>(),
    })
}

fn expansion_aware_search(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut best_dist = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut trials = 0u64;
    let mut dist_sum = 0u64;

    // For R=19: W[16..18] expansion uses W[0..15].
    // We inject at step 3 and correct at 4-8, then use step 11 to cancel
    // the expansion diff at step 18.
    // ΔW[18] = Δσ₀(W[3]) + ΔW[11] + (σ₁(ΔW[16]) + ΔW[2]) = Δσ₀(W[3]) + ΔW[11]
    // (since ΔW[16]=0 when ΔW[0]=ΔW[1]=ΔW[9]=ΔW[14]=0, and ΔW[2]=0)
    // Set ΔW[11] = -Δσ₀(W[3]) to get ΔW[18] = 0.

    let inject_step = std::env::var("INJECT_STEP")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(3usize);

    while trials < max_trials && start.elapsed() < time_limit {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = msg1;

        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut a2 = a1;
        let mut e2 = e1;

        // Compute the expansion cancellation target:
        // σ₀(W2[3]) - σ₀(W1[3]) where W2[3] = W1[3] ^ 0x80000000
        let s0_w1 = small_sigma0(msg1[inject_step]);
        let s0_w2 = small_sigma0(msg1[inject_step] ^ 0x80000000);
        let delta_sigma0 = s0_w2.wrapping_sub(s0_w1);
        // Target correction: ΔW[11] = -delta_sigma0 so ΔW[18] = 0
        let target_dw11 = 0u32.wrapping_sub(delta_sigma0);

        for t in 0..16.min(r) {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);

            if t == inject_step {
                msg2[t] = msg1[t] ^ 0x80000000;
            } else if t == 11 && inject_step == 3 {
                // Expansion-aware: set ΔW[11] = target_dw11 to cancel ΔW[18]
                msg2[t] = msg1[t].wrapping_add(target_dw11);
            } else if a1 == a2 && e1 == e2 {
                msg2[t] = msg1[t];
            } else {
                // Greedy: try zero-e, zero-a, same, random-bit
                let mut best_w2 = msg1[t];
                let mut best_local_hw = u32::MAX;

                {
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = msg1[t]; }
                }
                {
                    let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                    let de = e2n_unc.wrapping_sub(e1n);
                    let w2_ze = msg1[t].wrapping_sub(de);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_ze);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = w2_ze; }
                }
                {
                    let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                    let da = a2n_unc.wrapping_sub(a1n);
                    let w2_za = msg1[t].wrapping_sub(da);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_za);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = w2_za; }
                }
                {
                    let bit: u32 = rng.gen_range(0..32);
                    let w2_rand = msg1[t] ^ (1u32 << bit);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_rand);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = w2_rand; }
                }
                msg2[t] = best_w2;
            }

            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        let dist = collision_dist_r(r, &msg1, &msg2);
        dist_sum += dist as u64;

        if dist < best_dist {
            best_dist = dist;
            best_msg1 = msg1;
            best_msg2 = msg2;
            if trials < 100 || dist < 20 {
                eprintln!("    trial {trials}: dist={dist}");
            }
            if dist == 0 {
                return json!({
                    "status": "COLLISION",
                    "r": r, "trials": trials,
                    "time_s": start.elapsed().as_secs_f64(),
                    "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                });
            }
        }
        trials += 1;
    }

    // Per-step analysis
    let w1 = expand(&best_msg1, r);
    let w2 = expand(&best_msg2, r);
    let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
    let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
    let mut a2 = a1; let mut e2 = e1;
    let mut step_diffs = Vec::new();
    for t in 0..r {
        let (a1n, e1n) = sha256_one_step(t, a1, e1, w1[t]);
        let (a2n, e2n) = sha256_one_step(t, a2, e2, w2[t]);
        step_diffs.push(json!({
            "step": t,
            "da_hw": (a1n ^ a2n).count_ones(),
            "de_hw": (e1n ^ e2n).count_ones(),
            "dw_hw": (w1[t] ^ w2[t]).count_ones(),
            "da_add": format!("{:08x}", a1n.wrapping_sub(a2n)),
            "de_add": format!("{:08x}", e1n.wrapping_sub(e2n)),
        }));
        a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
        a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
    }

    json!({
        "status": "no_collision",
        "r": r, "trials": trials,
        "time_s": start.elapsed().as_secs_f64(),
        "best_dist": best_dist,
        "mean_dist": dist_sum as f64 / trials.max(1) as f64,
        "step_diffs": step_diffs,
    })
}

fn refined_greedy_search(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut global_best_dist = u32::MAX;
    let mut global_best_msg1 = [0u32; 16];
    let mut global_best_msg2 = [0u32; 16];
    let mut trials = 0u64;
    let refine_iters: usize = std::env::var("REFINE")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(1000);

    // Phase 1: Greedy search to find good seeds
    let greedy_budget = max_trials / 2;
    let mut seeds_found = Vec::new();

    while trials < greedy_budget && start.elapsed() < time_limit {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = msg1;

        let inject_step = (trials as usize) % 16;
        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut a2 = a1; let mut e2 = e1;

        for t in 0..16.min(r) {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);
            if t == inject_step {
                msg2[t] = msg1[t] ^ 0x80000000;
            } else if a1 == a2 && e1 == e2 {
                msg2[t] = msg1[t];
            } else {
                let mut best_w2 = msg1[t];
                let mut best_hw = u32::MAX;
                for &candidate in &[
                    msg1[t],
                    msg1[t].wrapping_sub({
                        let (_, e2u) = sha256_one_step(t, a2, e2, msg1[t]);
                        e2u.wrapping_sub(e1n)
                    }),
                    msg1[t].wrapping_sub({
                        let (a2u, _) = sha256_one_step(t, a2, e2, msg1[t]);
                        a2u.wrapping_sub(a1n)
                    }),
                ] {
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, candidate);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_hw { best_hw = hw; best_w2 = candidate; }
                }
                msg2[t] = best_w2;
            }
            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        let dist = collision_dist_r(r, &msg1, &msg2);
        if dist < 20 {
            seeds_found.push((dist, msg1, msg2, inject_step));
        }
        if dist < global_best_dist {
            global_best_dist = dist;
            global_best_msg1 = msg1;
            global_best_msg2 = msg2;
            if dist < 20 { eprintln!("    greedy trial {trials}: dist={dist}"); }
            if dist == 0 {
                return json!({
                    "status": "COLLISION", "r": r, "trials": trials,
                    "time_s": start.elapsed().as_secs_f64(),
                    "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                });
            }
        }
        trials += 1;
    }

    eprintln!("  Phase 1: {} seeds with dist<20, global best={}", seeds_found.len(), global_best_dist);

    // Phase 2: Hill-climbing refinement on the best seeds
    // For each seed, try modifying msg1 words one at a time and re-running
    // the greedy correction pass
    seeds_found.sort_by_key(|s| s.0);
    seeds_found.truncate(100); // top 100

    for (si, (init_dist, msg1_init, _, inj)) in seeds_found.iter().enumerate() {
        if start.elapsed() >= time_limit { break; }
        let mut cur_msg1 = *msg1_init;
        let mut cur_dist = *init_dist;
        let mut refine_rng = StdRng::seed_from_u64(seed.wrapping_add(si as u64 + 1000));

        for _iter in 0..refine_iters {
            if start.elapsed() >= time_limit { break; }
            // Pick a random word to modify (not the injection step)
            let word_idx = loop {
                let w: usize = refine_rng.gen_range(0..16);
                if w != *inj { break w; }
            };
            // Try a random perturbation of msg1[word_idx]
            let old_val = cur_msg1[word_idx];
            let pert_type: u32 = refine_rng.gen_range(0..3);
            cur_msg1[word_idx] = match pert_type {
                0 => refine_rng.r#gen(), // random replacement
                1 => old_val ^ (1u32 << refine_rng.gen_range(0u32..32)), // flip 1 bit
                _ => old_val.wrapping_add(refine_rng.gen_range(1u32..256)), // small add
            };

            // Re-run greedy correction on the perturbed msg1
            let mut msg2 = cur_msg1;
            let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
            let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
            let mut a2 = a1; let mut e2 = e1;

            for t in 0..16.min(r) {
                let (a1n, e1n) = sha256_one_step(t, a1, e1, cur_msg1[t]);
                if t == *inj {
                    msg2[t] = cur_msg1[t] ^ 0x80000000;
                } else if a1 == a2 && e1 == e2 {
                    msg2[t] = cur_msg1[t];
                } else {
                    let mut best_w2 = cur_msg1[t];
                    let mut best_hw = u32::MAX;
                    for &candidate in &[
                        cur_msg1[t],
                        cur_msg1[t].wrapping_sub({
                            let (_, e2u) = sha256_one_step(t, a2, e2, cur_msg1[t]);
                            e2u.wrapping_sub(e1n)
                        }),
                        cur_msg1[t].wrapping_sub({
                            let (a2u, _) = sha256_one_step(t, a2, e2, cur_msg1[t]);
                            a2u.wrapping_sub(a1n)
                        }),
                    ] {
                        let (a2n, e2n) = sha256_one_step(t, a2, e2, candidate);
                        let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                        if hw < best_hw { best_hw = hw; best_w2 = candidate; }
                    }
                    msg2[t] = best_w2;
                }
                let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
                a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
                a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
            }

            let new_dist = collision_dist_r(r, &cur_msg1, &msg2);
            if new_dist < cur_dist {
                cur_dist = new_dist;
                if new_dist < global_best_dist {
                    global_best_dist = new_dist;
                    global_best_msg1 = cur_msg1;
                    global_best_msg2 = msg2;
                    eprintln!("    refine seed {si}: dist={new_dist}");
                    if new_dist == 0 {
                        return json!({
                            "status": "COLLISION", "r": r, "trials": trials,
                            "time_s": start.elapsed().as_secs_f64(),
                            "msg1": cur_msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                            "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                        });
                    }
                }
            } else {
                cur_msg1[word_idx] = old_val; // revert
            }
            trials += 1;
        }
    }

    // Analysis
    let w1 = expand(&global_best_msg1, r);
    let w2 = expand(&global_best_msg2, r);
    let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
    let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
    let mut a2 = a1; let mut e2 = e1;
    let mut step_diffs = Vec::new();
    for t in 0..r {
        let (a1n, e1n) = sha256_one_step(t, a1, e1, w1[t]);
        let (a2n, e2n) = sha256_one_step(t, a2, e2, w2[t]);
        step_diffs.push(json!({
            "step": t, "da_hw": (a1n ^ a2n).count_ones(),
            "de_hw": (e1n ^ e2n).count_ones(), "dw_hw": (w1[t] ^ w2[t]).count_ones(),
        }));
        a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
        a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
    }

    json!({
        "status": "no_collision", "r": r, "trials": trials,
        "time_s": start.elapsed().as_secs_f64(),
        "best_dist": global_best_dist,
        "step_diffs": step_diffs,
        "seeds_found": seeds_found.len(),
    })
}

fn constrained_greedy_search(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut best_dist = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut trials = 0u64;
    let mut dist_sum = 0u64;

    // Expansion-invisible words for R=19:
    // W[16] = σ₁(W[14]) + W[9] + σ₀(W[1]) + W[0] → needs ΔW[0,1,9,14]=0
    // W[17] = σ₁(W[15]) + W[10] + σ₀(W[2]) + W[1] → needs ΔW[1,2,10,15]=0
    // W[18] = σ₁(W[16]) + W[11] + σ₀(W[3]) + W[2] → needs ΔW[2,3,11]+ΔW[16]=0
    // Invisible set: {4,5,6,7,8,12,13}
    let invisible: [bool; 16] = [
        false, false, false, false, true, true, true, true,
        true, false, false, false, true, true, false, false
    ];

    // Cycle injection through invisible words
    let inj_set: Vec<usize> = (0..16).filter(|&i| invisible[i]).collect();

    while trials < max_trials && start.elapsed() < time_limit {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = msg1;

        let inject_step = inj_set[(trials as usize) % inj_set.len()];

        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut a2 = a1;
        let mut e2 = e1;

        for t in 0..16.min(r) {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);

            if t == inject_step {
                msg2[t] = msg1[t] ^ 0x80000000;
            } else if !invisible[t] || (a1 == a2 && e1 == e2) {
                // Visible word or no diff yet — keep identical
                msg2[t] = msg1[t];
            } else {
                // Greedy correction on invisible words only
                let mut best_w2 = msg1[t];
                let mut best_local_hw = u32::MAX;

                {
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = msg1[t]; }
                }
                {
                    let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                    let de = e2n_unc.wrapping_sub(e1n);
                    let w2_ze = msg1[t].wrapping_sub(de);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_ze);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = w2_ze; }
                }
                {
                    let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                    let da = a2n_unc.wrapping_sub(a1n);
                    let w2_za = msg1[t].wrapping_sub(da);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_za);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = w2_za; }
                }
                {
                    let bit: u32 = rng.gen_range(0..32);
                    let w2_rand = msg1[t] ^ (1u32 << bit);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_rand);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = w2_rand; }
                }
                msg2[t] = best_w2;
            }

            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        let dist = collision_dist_r(r, &msg1, &msg2);
        dist_sum += dist as u64;

        if dist < best_dist {
            best_dist = dist;
            best_msg1 = msg1;
            best_msg2 = msg2;
            if trials < 100 || dist < 20 {
                eprintln!("    trial {trials}: dist={dist}");
            }
            if dist == 0 {
                return json!({
                    "status": "COLLISION",
                    "r": r, "trials": trials,
                    "time_s": start.elapsed().as_secs_f64(),
                    "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                });
            }
        }
        trials += 1;
    }

    let w1 = expand(&best_msg1, r);
    let w2 = expand(&best_msg2, r);
    let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
    let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
    let mut a2 = a1; let mut e2 = e1;
    let mut step_diffs = Vec::new();
    for t in 0..r {
        let (a1n, e1n) = sha256_one_step(t, a1, e1, w1[t]);
        let (a2n, e2n) = sha256_one_step(t, a2, e2, w2[t]);
        step_diffs.push(json!({
            "step": t,
            "da_hw": (a1n ^ a2n).count_ones(),
            "de_hw": (e1n ^ e2n).count_ones(),
            "dw_hw": (w1[t] ^ w2[t]).count_ones(),
        }));
        a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
        a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
    }

    json!({
        "status": "no_collision",
        "r": r, "trials": trials,
        "time_s": start.elapsed().as_secs_f64(),
        "best_dist": best_dist,
        "mean_dist": dist_sum as f64 / trials.max(1) as f64,
        "step_diffs": step_diffs,
    })
}

fn greedy_diff_search(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut best_dist = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut trials = 0u64;
    let mut dist_sum = 0u64;

    // Choose injection step/bit from env or cycle
    let forced_inject: Option<usize> = std::env::var("INJECT_STEP")
        .ok().and_then(|s| s.parse().ok());
    let forced_bit: Option<u32> = std::env::var("INJECT_BIT")
        .ok().and_then(|s| s.parse().ok());

    // FREEZE=11 or FREEZE=0,1,2,9,10,11,14,15 — freeze specific words (keep msg2=msg1)
    let frozen_words: Vec<usize> = std::env::var("FREEZE")
        .ok()
        .map(|s| s.split(',').filter_map(|w| w.trim().parse().ok()).collect())
        .unwrap_or_default();
    let mut frozen_set = [false; 16];
    for &w in &frozen_words { if w < 16 { frozen_set[w] = true; } }
    if !frozen_words.is_empty() {
        eprintln!("  Frozen words: {:?}", frozen_words);
    }

    // SFS=1 — semi-free-start: randomize IV for each trial
    let sfs = std::env::var("SFS").ok().map(|s| s == "1").unwrap_or(false);
    if sfs { eprintln!("  Semi-free-start: randomizing IV"); }
    let mut best_iv = IV;

    // PHASE2=1 — two-phase cancellation: at step 11, inject ΔW[11] = -σ₀_add(ΔW[3])
    // so that expansion at step 18 is cancelled (ΔW[18] = ΔW[11] + σ₀_add(ΔW[3]) = 0)
    let phase2 = std::env::var("PHASE2").ok().map(|s| s == "1").unwrap_or(false);
    if phase2 { eprintln!("  Two-phase: inject at step 11 for expansion cancellation"); }

    // DUAL_INJECT=step:bitmask — second injection point, XOR bitmask applied at given step
    let dual_inject: Option<(usize, u32)> = std::env::var("DUAL_INJECT").ok().and_then(|s| {
        let parts: Vec<&str> = s.split(':').collect();
        if parts.len() == 2 {
            let step: usize = parts[0].parse().ok()?;
            let mask: u32 = u32::from_str_radix(parts[1].trim_start_matches("0x"), 16).ok()?;
            Some((step, mask))
        } else { None }
    });
    if let Some((s, m)) = dual_inject {
        eprintln!("  Dual inject: step {s} mask {m:#010x}");
    }

    while trials < max_trials && start.elapsed() < time_limit {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = msg1;

        // Pick injection step and bit: forced or cycled
        let inject_step = forced_inject.unwrap_or((trials as usize) % 16);
        let inject_bit = forced_bit.unwrap_or(31);

        let iv_use = if sfs {
            [rng.r#gen(), rng.r#gen(), rng.r#gen(), rng.r#gen(),
             rng.r#gen(), rng.r#gen(), rng.r#gen(), rng.r#gen()]
        } else {
            IV
        };
        let mut a1 = [iv_use[0], iv_use[1], iv_use[2], iv_use[3]];
        let mut e1 = [iv_use[4], iv_use[5], iv_use[6], iv_use[7]];
        let mut a2 = a1;
        let mut e2 = e1;

        for t in 0..16.min(r) {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);

            let is_dual = dual_inject.map(|(s, _)| s == t).unwrap_or(false);
            if t == inject_step {
                msg2[t] = msg1[t] ^ (1u32 << inject_bit);
            } else if is_dual {
                msg2[t] = msg1[t] ^ dual_inject.unwrap().1;
            } else if phase2 && t == 11 && a1 == a2 && e1 == e2 {
                // Two-phase: inject ΔW[11] = -σ₀_add(ΔW[3]) to cancel expansion at step 18
                let sigma0_add = small_sigma0(msg2[inject_step]).wrapping_sub(small_sigma0(msg1[inject_step]));
                let cancel_delta = (0u32).wrapping_sub(sigma0_add);
                msg2[11] = msg1[11].wrapping_add(cancel_delta);
            } else if frozen_set[t] || (a1 == a2 && e1 == e2) {
                // Frozen word or states identical — keep msg2[t] = msg1[t]
                msg2[t] = msg1[t];
            } else {
                // Greedily pick the best correction for msg2[t]
                let mut best_w2 = msg1[t];
                let mut best_local_hw = u32::MAX;

                // Option 1: same word
                {
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = msg1[t]; }
                }
                // Option 2: zero Δe
                {
                    let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                    let de = e2n_unc.wrapping_sub(e1n);
                    let w2_ze = msg1[t].wrapping_sub(de);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_ze);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = w2_ze; }
                }
                // Option 3: zero Δa
                {
                    let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                    let da = a2n_unc.wrapping_sub(a1n);
                    let w2_za = msg1[t].wrapping_sub(da);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_za);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = w2_za; }
                }
                // Option 4: random low-weight diff
                {
                    let bit: u32 = rng.gen_range(0..32);
                    let w2_rand = msg1[t] ^ (1u32 << bit);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_rand);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = w2_rand; }
                }
                msg2[t] = best_w2;
            }

            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        // Evaluate collision distance (runs expansion steps)
        let dist = collision_dist_r_iv(r, &msg1, &msg2, &iv_use);
        dist_sum += dist as u64;

        if dist < best_dist {
            best_dist = dist;
            best_msg1 = msg1;
            best_msg2 = msg2;
            if sfs { best_iv = iv_use; }
            if trials < 100 || dist < 40 {
                eprintln!("    trial {trials}: dist={dist}");
            }
            if dist == 0 {
                let mut result = json!({
                    "status": "COLLISION",
                    "r": r, "trials": trials,
                    "time_s": start.elapsed().as_secs_f64(),
                    "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                });
                if sfs {
                    result["iv"] = json!(iv_use.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>());
                    result["sfs"] = json!(true);
                }
                return result;
            }
        }
        trials += 1;
    }

    // Per-step analysis of best pair
    let w1 = expand(&best_msg1, r);
    let w2 = expand(&best_msg2, r);
    let iv_for_analysis = if sfs { best_iv } else { IV };
    let mut a1 = [iv_for_analysis[0], iv_for_analysis[1], iv_for_analysis[2], iv_for_analysis[3]];
    let mut e1 = [iv_for_analysis[4], iv_for_analysis[5], iv_for_analysis[6], iv_for_analysis[7]];
    let mut a2 = a1; let mut e2 = e1;
    let mut step_diffs = Vec::new();
    let mut active_words = 0u32;
    for t in 0..r {
        let (a1n, e1n) = sha256_one_step(t, a1, e1, w1[t]);
        let (a2n, e2n) = sha256_one_step(t, a2, e2, w2[t]);
        let dw_hw = (w1[t] ^ w2[t]).count_ones();
        if dw_hw > 0 && t < 16 { active_words += 1; }
        step_diffs.push(json!({
            "step": t, "da_hw": (a1n ^ a2n).count_ones(),
            "de_hw": (e1n ^ e2n).count_ones(), "dw_hw": dw_hw,
        }));
        a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
        a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
    }

    let mut result = json!({
        "status": "no_collision",
        "r": r, "trials": trials,
        "time_s": start.elapsed().as_secs_f64(),
        "best_dist": best_dist,
        "mean_dist": dist_sum as f64 / trials.max(1) as f64,
        "active_head_words": active_words,
        "step_diffs": step_diffs,
        "msg1": best_msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "msg2": best_msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
    });
    if sfs {
        result["iv"] = json!(best_iv.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>());
        result["sfs"] = json!(true);
    }
    result
}

/// Exhaustive injection greedy: for each random msg1, try ALL 512 (step, bit)
/// injections and keep the one that gives the lowest dist after greedy correction.
fn exhaustive_inject_greedy(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut best_dist = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut best_inject_step = 0usize;
    let mut best_inject_bit = 0u32;
    let mut trials = 0u64;

    while trials < max_trials && start.elapsed() < time_limit {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }

        // Try all 512 injection options for this msg1
        for inject_step in 0..16usize {
            for inject_bit in 0..32u32 {
                let mut msg2 = msg1;
                let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
                let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
                let mut a2 = a1;
                let mut e2 = e1;

                for t in 0..16.min(r) {
                    let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);

                    if t == inject_step {
                        msg2[t] = msg1[t] ^ (1u32 << inject_bit);
                    } else if a1 == a2 && e1 == e2 {
                        msg2[t] = msg1[t];
                    } else {
                        let mut bw = msg1[t];
                        let mut bh = u32::MAX;
                        {
                            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                            let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                            if hw < bh { bh = hw; bw = msg1[t]; }
                        }
                        {
                            let (_, e2u) = sha256_one_step(t, a2, e2, msg1[t]);
                            let de = e2u.wrapping_sub(e1n);
                            let w2 = msg1[t].wrapping_sub(de);
                            let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                            let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                            if hw < bh { bh = hw; bw = w2; }
                        }
                        {
                            let (a2u, _) = sha256_one_step(t, a2, e2, msg1[t]);
                            let da = a2u.wrapping_sub(a1n);
                            let w2 = msg1[t].wrapping_sub(da);
                            let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                            let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                            if hw < bh { bh = hw; bw = w2; }
                        }
                        msg2[t] = bw;
                    }

                    let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
                    a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
                    a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
                }

                let dist = collision_dist_r(r, &msg1, &msg2);
                if dist < best_dist {
                    best_dist = dist;
                    best_msg1 = msg1;
                    best_msg2 = msg2;
                    best_inject_step = inject_step;
                    best_inject_bit = inject_bit;
                    if dist < 20 {
                        eprintln!("    trial {trials}:  s={inject_step} b={inject_bit}  dist={dist}");
                    }
                    if dist == 0 {
                        return json!({
                            "status": "COLLISION", "r": r, "trials": trials,
                            "inject_step": inject_step, "inject_bit": inject_bit,
                            "time_s": start.elapsed().as_secs_f64(),
                            "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                            "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                        });
                    }
                }
            }
        }
        trials += 1;
    }

    json!({
        "status": "no_collision",
        "r": r, "trials": trials,
        "time_s": start.elapsed().as_secs_f64(),
        "best_dist": best_dist,
        "best_inject_step": best_inject_step,
        "best_inject_bit": best_inject_bit,
    })
}

/// Hill-climbing correction refinement: start from the greedy's best solution
/// (inject at step 3 bit 0), then iteratively flip bits in msg2 correction
/// words to improve collision distance. The greedy makes LOCAL per-step
/// choices; hill-climbing can find GLOBAL improvements by coordinating
/// corrections across multiple steps.
fn hillclimb_correction_search(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut global_best_dist = u32::MAX;
    let mut global_best_msg1 = [0u32; 16];
    let mut global_best_msg2 = [0u32; 16];
    let mut total_greedy = 0u64;
    let mut total_hc_improved = 0u64;

    let inject_step: usize = std::env::var("INJECT_STEP")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(3);
    let inject_bit: u32 = std::env::var("INJECT_BIT")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(0);
    let hc_rounds: usize = std::env::var("HC_ROUNDS")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(50);

    // Identify correction steps: steps where the greedy makes a choice
    // (not the inject step, and after the inject step where state differs)
    let correction_steps: Vec<usize> = (0..16.min(r))
        .filter(|&t| t != inject_step && t > inject_step)
        .collect();

    while total_greedy < max_trials && start.elapsed() < time_limit {
        // Phase 1: greedy to get a starting solution
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = msg1;

        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut a2 = a1;
        let mut e2 = e1;

        for t in 0..16.min(r) {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);
            if t == inject_step {
                msg2[t] = msg1[t] ^ (1u32 << inject_bit);
            } else if a1 == a2 && e1 == e2 {
                msg2[t] = msg1[t];
            } else {
                let mut bw = msg1[t];
                let mut bh = u32::MAX;
                // same word
                {
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < bh { bh = hw; bw = msg1[t]; }
                }
                // zero Δe
                {
                    let (_, e2u) = sha256_one_step(t, a2, e2, msg1[t]);
                    let de = e2u.wrapping_sub(e1n);
                    let w2 = msg1[t].wrapping_sub(de);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < bh { bh = hw; bw = w2; }
                }
                // zero Δa
                {
                    let (a2u, _) = sha256_one_step(t, a2, e2, msg1[t]);
                    let da = a2u.wrapping_sub(a1n);
                    let w2 = msg1[t].wrapping_sub(da);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < bh { bh = hw; bw = w2; }
                }
                msg2[t] = bw;
            }
            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        let greedy_dist = collision_dist_r(r, &msg1, &msg2);
        total_greedy += 1;

        // Phase 2: hill-climbing on correction words
        let mut current_dist = greedy_dist;
        let mut current_msg2 = msg2;
        let mut improved = false;

        for _round in 0..hc_rounds {
            if start.elapsed() >= time_limit { break; }
            let mut any_improvement = false;

            // Try flipping each bit of each correction word
            for &step in &correction_steps {
                for bit in 0..32u32 {
                    let mut trial_msg2 = current_msg2;
                    trial_msg2[step] ^= 1u32 << bit;
                    let trial_dist = collision_dist_r(r, &msg1, &trial_msg2);
                    if trial_dist < current_dist {
                        current_dist = trial_dist;
                        current_msg2 = trial_msg2;
                        any_improvement = true;
                        improved = true;
                        if current_dist == 0 {
                            return json!({
                                "status": "COLLISION",
                                "r": r,
                                "total_greedy": total_greedy,
                                "time_s": start.elapsed().as_secs_f64(),
                                "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                                "msg2": current_msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                            });
                        }
                    }
                }
            }
            if !any_improvement { break; }
        }

        if improved { total_hc_improved += 1; }

        if current_dist < global_best_dist {
            global_best_dist = current_dist;
            global_best_msg1 = msg1;
            global_best_msg2 = current_msg2;
            eprintln!("    greedy={greedy_dist} → hc={current_dist}  (trial {total_greedy})");
            if current_dist == 0 {
                return json!({
                    "status": "COLLISION", "r": r,
                    "total_greedy": total_greedy,
                    "time_s": start.elapsed().as_secs_f64(),
                    "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "msg2": current_msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                });
            }
        }
    }

    // Analysis of best pair
    let w1 = expand(&global_best_msg1, r);
    let w2 = expand(&global_best_msg2, r);
    let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
    let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
    let mut a2 = a1; let mut e2 = e1;
    let mut step_diffs = Vec::new();
    for t in 0..r {
        let (a1n, e1n) = sha256_one_step(t, a1, e1, w1[t]);
        let (a2n, e2n) = sha256_one_step(t, a2, e2, w2[t]);
        step_diffs.push(json!({
            "step": t, "da_hw": (a1n ^ a2n).count_ones(),
            "de_hw": (e1n ^ e2n).count_ones(),
            "dw_xor_hw": (w1[t] ^ w2[t]).count_ones(),
        }));
        a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
        a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
    }

    json!({
        "status": "no_collision",
        "r": r,
        "total_greedy": total_greedy,
        "total_hc_improved": total_hc_improved,
        "hc_rounds": hc_rounds,
        "time_s": start.elapsed().as_secs_f64(),
        "best_dist": global_best_dist,
        "inject_step": inject_step,
        "inject_bit": inject_bit,
        "correction_steps": correction_steps,
        "step_diffs": step_diffs,
    })
}

/// Targeted expansion cancellation: force msg2[11] to cancel Δσ₀(W[3]) at W[18],
/// then greedy-correct steps 4-10 and 12-15 around it.
///
/// For injection ΔW[3]_xor = 1 << bit: σ₀ XOR diff = 0x02004000 (for bit 0).
/// The additive diff has 4 cases depending on bits 14,25 of σ₀(msg1[3]):
///   both 0: +0x02004000, (1,0): +0x01FFC000, (0,1): -0x01FFC000, both 1: -0x02004000
/// The cancellation ΔW[11]_add = -Δσ₀_add. For ~6% of (msg1[3], msg1[11]) pairs,
/// the resulting XOR diff at msg2[11] is ≤ 2 bits, making downstream correction feasible.
fn targeted_cancel_search(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut global_best_dist = u32::MAX;
    let mut global_best_msg1 = [0u32; 16];
    let mut global_best_msg2 = [0u32; 16];
    let mut trials = 0u64;
    let mut low_hw_count = 0u64;

    let inject_step: usize = std::env::var("INJECT_STEP")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(3);
    let inject_bit: u32 = std::env::var("INJECT_BIT")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(0);
    let max_cancel_hw: u32 = std::env::var("MAX_CANCEL_HW")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(4);

    while trials < max_trials && start.elapsed() < time_limit {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        trials += 1;

        // Compute the additive σ₀ diff for this msg1
        let w3_1 = msg1[inject_step];
        let w3_2 = w3_1 ^ (1u32 << inject_bit);
        let s0_1 = small_sigma0(w3_1);
        let s0_2 = small_sigma0(w3_2);
        let ds0_add = s0_2.wrapping_sub(s0_1); // σ₀(msg2[3]) - σ₀(msg1[3])

        // Cancellation value for msg2[11]
        let cancel_add = (0u32).wrapping_sub(ds0_add); // -ds0_add
        let w11_2 = msg1[11].wrapping_add(cancel_add);
        let cancel_xor_hw = (msg1[11] ^ w11_2).count_ones();

        if cancel_xor_hw > max_cancel_hw {
            continue; // Skip — too heavy for downstream correction
        }
        low_hw_count += 1;

        // Also need ΔW[16] = 0 and ΔW[17] = 0:
        // ΔW[16] = Δσ₁(W[14]) + ΔW[9] + Δσ₀(W[1]) + ΔW[0]
        //   → need ΔW[0] = ΔW[1] = ΔW[9] = ΔW[14] = 0 (since σ₁, σ₀ are bijections)
        // ΔW[17] = Δσ₁(W[15]) + ΔW[10] + Δσ₀(W[2]) + ΔW[1]
        //   → need ΔW[1] = ΔW[2] = ΔW[10] = ΔW[15] = 0
        // ΔW[18] = Δσ₁(W[16]) + ΔW[11] + Δσ₀(W[3]) + ΔW[2]
        //   → Δσ₁(W[16])=0, ΔW[2]=0, ΔW[11]+Δσ₀(W[3])=0 by our choice

        // Frozen steps (ΔW must be 0): 0, 1, 2, 9, 10, 14, 15
        // Injection step: 3
        // Forced cancellation: 11
        // Free correction steps: 4, 5, 6, 7, 8, 12, 13
        let frozen = [0usize, 1, 2, 9, 10, 14, 15];

        let mut msg2 = msg1;
        msg2[inject_step] = w3_2;
        msg2[11] = w11_2;

        // Greedy correction at non-frozen, non-injection, non-cancellation steps
        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut a2 = a1;
        let mut e2 = e1;

        for t in 0..16.min(r) {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);

            if t == inject_step || t == 11 || frozen.contains(&t) {
                // Use the fixed msg2[t] value
            } else if a1 == a2 && e1 == e2 {
                msg2[t] = msg1[t];
            } else {
                // Greedy pick the best correction
                let mut bw = msg1[t];
                let mut bh = u32::MAX;
                {
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < bh { bh = hw; bw = msg1[t]; }
                }
                {
                    let (_, e2u) = sha256_one_step(t, a2, e2, msg1[t]);
                    let de = e2u.wrapping_sub(e1n);
                    let w2 = msg1[t].wrapping_sub(de);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < bh { bh = hw; bw = w2; }
                }
                {
                    let (a2u, _) = sha256_one_step(t, a2, e2, msg1[t]);
                    let da = a2u.wrapping_sub(a1n);
                    let w2 = msg1[t].wrapping_sub(da);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < bh { bh = hw; bw = w2; }
                }
                msg2[t] = bw;
            }

            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        let dist = collision_dist_r(r, &msg1, &msg2);

        if dist < global_best_dist {
            global_best_dist = dist;
            global_best_msg1 = msg1;
            global_best_msg2 = msg2;
            eprintln!("    trial {trials}: cancel_xor_hw={cancel_xor_hw} dist={dist} (low_hw={low_hw_count}/{trials})");
            if dist == 0 {
                return json!({
                    "status": "COLLISION", "r": r, "trials": trials,
                    "low_hw_count": low_hw_count,
                    "time_s": start.elapsed().as_secs_f64(),
                    "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                });
            }
        }
    }

    // Analysis
    let w1 = expand(&global_best_msg1, r);
    let w2 = expand(&global_best_msg2, r);
    let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
    let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
    let mut a2 = a1; let mut e2 = e1;
    let mut step_diffs = Vec::new();
    for t in 0..r {
        let (a1n, e1n) = sha256_one_step(t, a1, e1, w1[t]);
        let (a2n, e2n) = sha256_one_step(t, a2, e2, w2[t]);
        step_diffs.push(json!({
            "step": t, "da_hw": (a1n ^ a2n).count_ones(),
            "de_hw": (e1n ^ e2n).count_ones(),
            "dw_xor_hw": (w1[t] ^ w2[t]).count_ones(),
            "dw_add": w2[t].wrapping_sub(w1[t]),
        }));
        a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
        a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
    }

    json!({
        "status": "no_collision",
        "r": r, "trials": trials,
        "low_hw_count": low_hw_count,
        "time_s": start.elapsed().as_secs_f64(),
        "best_dist": global_best_dist,
        "inject_step": inject_step,
        "inject_bit": inject_bit,
        "max_cancel_hw": max_cancel_hw,
        "step_diffs": step_diffs,
    })
}

/// Two-word injection with expansion cancellation. Inject at two steps
/// simultaneously, with the injection bits chosen so that all expansion diffs
/// W[16..r-1] are exactly zero (XOR cancellation via σ₀/σ₁ structure).
/// Then greedy-correct at all non-injected steps.
/// Genetic algorithm over multi-word injection patterns.
///
/// The genome is a sparse message diff vector (which words differ and how).
/// For each candidate diff, evaluate collision dist using greedy correction.
/// The GA evolves the INJECTION, not the correction.
fn genetic_injection_search(
    r: usize,
    max_gens: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let pop_size: usize = std::env::var("POP")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(200);
    let eval_msgs: usize = std::env::var("EVAL_MSGS")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(500);
    let elite_frac = 0.1;
    let mutate_rate = 0.3;

    // Genome: [u32; 16] representing the XOR injection pattern.
    // Injected words have nonzero entries; correction words are determined by greedy.
    // The "frozen" words (where the genome is nonzero) are injected as-is;
    // the remaining words are corrected greedily.

    // A set of evaluation messages (shared across all fitness evaluations)
    let mut eval_set: Vec<[u32; 16]> = Vec::with_capacity(eval_msgs);
    for _ in 0..eval_msgs {
        let mut msg = [0u32; 16];
        for w in &mut msg { *w = rng.r#gen(); }
        eval_set.push(msg);
    }

    // Fitness: for a given injection pattern, evaluate collision distance
    // using greedy correction on the non-injection words.
    let evaluate = |pattern: &[u32; 16], eval_set: &[[u32; 16]]| -> f64 {
        let injection_words: Vec<usize> = (0..16).filter(|&i| pattern[i] != 0).collect();
        if injection_words.is_empty() { return 1000.0; }

        let mut dists: Vec<u32> = Vec::with_capacity(eval_set.len());

        for msg1 in eval_set.iter() {
            let w1 = expand(msg1, r);
            let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
            let mut e1 = [IV[4], IV[5], IV[6], IV[7]];

            let mut msg2 = *msg1;
            for &wi in &injection_words {
                msg2[wi] = msg1[wi] ^ pattern[wi];
            }

            let mut a2 = a1;
            let mut e2 = e1;

            for t in 0..16.min(r) {
                let (a1n, e1n) = sha256_one_step(t, a1, e1, w1[t]);

                if !injection_words.contains(&t) && (a1 != a2 || e1 != e2) {
                    let mut best_w2 = msg1[t];
                    let mut best_hw = u32::MAX;
                    for opt in 0..3 {
                        let w2t = match opt {
                            0 => w1[t],
                            1 => {
                                let (_, e2n) = sha256_one_step(t, a2, e2, w1[t]);
                                let de = e2n.wrapping_sub(e1n);
                                w1[t].wrapping_sub(de)
                            }
                            _ => {
                                let (a2n, _) = sha256_one_step(t, a2, e2, w1[t]);
                                let da = a2n.wrapping_sub(a1n);
                                w1[t].wrapping_sub(da)
                            }
                        };
                        let (a2n, e2n) = sha256_one_step(t, a2, e2, w2t);
                        let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                        if hw < best_hw { best_hw = hw; best_w2 = w2t; }
                    }
                    msg2[t] = best_w2;
                }

                let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
                a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
                a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
            }

            let dist = collision_dist_r(r, msg1, &msg2);
            dists.push(dist);
        }

        // Fitness: 5th percentile (best 5% of messages)
        dists.sort_unstable();
        let p5_idx = (dists.len() as f64 * 0.05).ceil() as usize;
        let p5_idx = p5_idx.max(1).min(dists.len());
        let tail_avg: f64 = dists[..p5_idx].iter().map(|&d| d as f64).sum::<f64>() / p5_idx as f64;
        // Weight: 70% on minimum, 30% on 5th-percentile average
        let min_dist = dists[0] as f64;
        0.7 * min_dist + 0.3 * tail_avg
    };

    // Initialize population: sparse random patterns
    let mut population: Vec<([u32; 16], f64)> = Vec::with_capacity(pop_size);
    // Seed with known best: single-bit at step 3
    {
        let mut p = [0u32; 16];
        p[3] = 1; // bit 0
        let f = evaluate(&p, &eval_set);
        population.push((p, f));
    }
    {
        let mut p = [0u32; 16];
        p[3] = 2; // bit 1
        let f = evaluate(&p, &eval_set);
        population.push((p, f));
    }
    {
        let mut p = [0u32; 16];
        p[3] = 4; // bit 2
        let f = evaluate(&p, &eval_set);
        population.push((p, f));
    }

    while population.len() < pop_size {
        let mut p = [0u32; 16];
        let n_words = rng.gen_range(1..=4);
        for _ in 0..n_words {
            let wi = rng.gen_range(0..16);
            let n_bits = rng.gen_range(1..=3);
            for _ in 0..n_bits {
                p[wi] ^= 1u32 << rng.gen_range(0..32);
            }
        }
        if p.iter().all(|&w| w == 0) { continue; }
        let f = evaluate(&p, &eval_set);
        population.push((p, f));
    }

    population.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
    let mut gen = 0u64;
    let mut global_best_fitness = population[0].1;
    let mut global_best_pattern = population[0].0;
    eprintln!("  gen 0: best_avg_dist={:.2}, pattern_active={:?}",
        global_best_fitness,
        (0..16).filter(|&i| global_best_pattern[i] != 0).collect::<Vec<_>>());

    while gen < max_gens && start.elapsed() < time_limit {
        gen += 1;
        let elite_n = (pop_size as f64 * elite_frac).ceil() as usize;

        // Selection: tournament
        let mut new_pop: Vec<([u32; 16], f64)> = Vec::with_capacity(pop_size);
        // Keep elite
        for i in 0..elite_n {
            new_pop.push(population[i]);
        }

        while new_pop.len() < pop_size {
            if start.elapsed() > time_limit { break; }
            // Tournament selection (k=3)
            let parent = |rng: &mut StdRng| -> [u32; 16] {
                let mut best_idx = rng.gen_range(0..pop_size);
                for _ in 0..2 {
                    let idx = rng.gen_range(0..pop_size);
                    if population[idx].1 < population[best_idx].1 { best_idx = idx; }
                }
                population[best_idx].0
            };

            let p1 = parent(&mut rng);
            let p2 = parent(&mut rng);

            // Crossover: uniform per-word
            let mut child = [0u32; 16];
            for i in 0..16 {
                child[i] = if rng.gen_bool(0.5) { p1[i] } else { p2[i] };
            }

            // Mutation
            if rng.gen_bool(mutate_rate) {
                let op: u32 = rng.gen_range(0..5);
                match op {
                    0 => { // Flip a random bit
                        let wi = rng.gen_range(0..16);
                        child[wi] ^= 1u32 << rng.gen_range(0..32);
                    }
                    1 => { // Zero a random word
                        let wi = rng.gen_range(0..16);
                        child[wi] = 0;
                    }
                    2 => { // Add a random word
                        let wi = rng.gen_range(0..16);
                        if child[wi] == 0 {
                            child[wi] = 1u32 << rng.gen_range(0..32);
                        }
                    }
                    3 => { // Swap two words
                        let a = rng.gen_range(0..16);
                        let b = rng.gen_range(0..16);
                        child.swap(a, b);
                    }
                    _ => { // Replace a word with random low-hw
                        let wi = rng.gen_range(0..16);
                        child[wi] = (1u32 << rng.gen_range(0..32)) | (1u32 << rng.gen_range(0..32));
                    }
                }
            }

            if child.iter().all(|&w| w == 0) { continue; }
            let f = evaluate(&child, &eval_set);
            new_pop.push((child, f));
        }

        population = new_pop;
        population.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());

        if population[0].1 < global_best_fitness {
            global_best_fitness = population[0].1;
            global_best_pattern = population[0].0;
            let active: Vec<usize> = (0..16).filter(|&i| global_best_pattern[i] != 0).collect();
            eprintln!("  gen {gen}: best_avg_dist={:.2}, active={active:?}",
                global_best_fitness);
        }
        if gen % 50 == 0 {
            let active: Vec<usize> = (0..16).filter(|&i| population[0].0[i] != 0).collect();
            eprintln!("  gen {gen}: best_avg_dist={:.2}, active={active:?}, pop_median={:.2}",
                population[0].1, population[pop_size/2].1);
        }
    }

    // Final evaluation with more messages
    let mut final_eval = Vec::with_capacity(5000);
    for _ in 0..5000 {
        let mut msg = [0u32; 16];
        for w in &mut msg { *w = rng.r#gen(); }
        final_eval.push(msg);
    }
    let final_fitness = evaluate(&global_best_pattern, &final_eval);
    let active: Vec<usize> = (0..16).filter(|&i| global_best_pattern[i] != 0).collect();
    let diffs: Vec<String> = (0..16).filter(|&i| global_best_pattern[i] != 0)
        .map(|i| format!("W[{i}]=0x{:08x}", global_best_pattern[i])).collect();

    // Also compute actual min dist from final eval
    let injection_words: Vec<usize> = (0..16).filter(|&i| global_best_pattern[i] != 0).collect();
    let mut best_trial_dist = u32::MAX;
    for msg1 in final_eval.iter() {
        let w1 = expand(msg1, r);
        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut msg2 = *msg1;
        for &wi in &injection_words { msg2[wi] = msg1[wi] ^ global_best_pattern[wi]; }
        let mut a2 = a1; let mut e2 = e1;
        for t in 0..16.min(r) {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, w1[t]);
            if !injection_words.contains(&t) && (a1 != a2 || e1 != e2) {
                let mut best_w2 = msg1[t]; let mut best_hw = u32::MAX;
                for opt in 0..3 {
                    let w2t = match opt {
                        0 => w1[t],
                        1 => { let (_, e2n) = sha256_one_step(t, a2, e2, w1[t]); w1[t].wrapping_sub(e2n.wrapping_sub(e1n)) }
                        _ => { let (a2n, _) = sha256_one_step(t, a2, e2, w1[t]); w1[t].wrapping_sub(a2n.wrapping_sub(a1n)) }
                    };
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2t);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_hw { best_hw = hw; best_w2 = w2t; }
                }
                msg2[t] = best_w2;
            }
            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }
        let dist = collision_dist_r(r, msg1, &msg2);
        if dist < best_trial_dist { best_trial_dist = dist; }
    }

    eprintln!("\nFinal: fitness={final_fitness:.2}, min_dist={best_trial_dist}, active={active:?}");
    eprintln!("Pattern: {}", diffs.join(", "));

    json!({
        "r": r, "generations": gen,
        "best_fitness": final_fitness,
        "best_min_dist": best_trial_dist,
        "best_fitness_training": global_best_fitness,
        "active_words": active,
        "pattern": global_best_pattern.iter().map(|w| format!("{w:08x}")).collect::<Vec<String>>(),
        "pattern_diffs": diffs,
        "pop_size": pop_size,
        "eval_msgs": eval_msgs,
        "time_s": start.elapsed().as_secs_f64(),
    })
}

/// Branch-and-bound exhaustive correction search.
///
/// Instead of greedy (locally optimal at each step), exhaustively explore
/// ALL 3^K correction strategies (same word / zero-Δe / zero-Δa) at each
/// Additive-difference greedy search.
///
/// Instead of XOR injection (msg2[t] = msg1[t] ^ bit), uses ADDITIVE injection:
/// msg2[inject_step] = msg1[inject_step] + delta (mod 2^32).
///
/// Searches over a family of small additive deltas and uses the same greedy
/// correction framework. The key difference: additive diffs propagate
/// differently through modular addition (the dominant SHA-256 operation) —
/// they can cancel more naturally than XOR diffs.
///
/// Also tries ±(1<<b) which is the signed version of single-bit injection.
fn additive_greedy_search(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut global_best_dist = u32::MAX;
    let mut global_best_config = String::new();

    // Additive deltas to try: ±1, ±(1<<b) for b=0..31, and small values ±2..±8
    let mut deltas: Vec<(u32, String)> = Vec::new();
    for b in 0..32u32 {
        let d = 1u32 << b;
        deltas.push((d, format!("+2^{b}")));
        deltas.push((0u32.wrapping_sub(d), format!("-2^{b}")));
    }
    for d in 2..=8u32 {
        deltas.push((d, format!("+{d}")));
        deltas.push((0u32.wrapping_sub(d), format!("-{d}")));
    }

    // Test injection at each step with each delta
    let inject_steps: Vec<usize> = if r == 19 {
        // All steps 0..15, but prioritize expansion-invisible {4,5,6,7,8,12,13}
        // and the known-good step 3
        vec![3, 4, 5, 6, 7, 8, 12, 13, 0, 1, 2, 9, 10, 11, 14, 15]
    } else {
        (0..16.min(r)).collect()
    };

    let trials_per_config = max_trials / (inject_steps.len() as u64 * deltas.len() as u64).max(1);
    let trials_per_config = trials_per_config.max(500).min(50_000);

    let mut results: Vec<Value> = Vec::new();

    for &inject_step in &inject_steps {
        if start.elapsed() > time_limit { break; }
        for (delta, delta_name) in &deltas {
            if start.elapsed() > time_limit { break; }
            let delta = *delta;
            let mut best_dist = u32::MAX;
            let mut trials_done = 0u64;

            for _ in 0..trials_per_config {
                let mut msg1 = [0u32; 16];
                for w in &mut msg1 { *w = rng.r#gen(); }
                let mut msg2 = msg1;

                let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
                let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
                let mut a2 = a1;
                let mut e2 = e1;

                for t in 0..16.min(r) {
                    let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);

                    if t == inject_step {
                        // ADDITIVE injection
                        msg2[t] = msg1[t].wrapping_add(delta);
                    } else if a1 == a2 && e1 == e2 {
                        msg2[t] = msg1[t];
                    } else {
                        // Greedy correction: same 3 options
                        let mut best_w2 = msg1[t];
                        let mut best_hw = u32::MAX;
                        // Same word
                        {
                            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                            let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                            if hw < best_hw { best_hw = hw; best_w2 = msg1[t]; }
                        }
                        // Zero-Δe
                        {
                            let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                            let de = e2n_unc.wrapping_sub(e1n);
                            let w2 = msg1[t].wrapping_sub(de);
                            let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                            let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                            if hw < best_hw { best_hw = hw; best_w2 = w2; }
                        }
                        // Zero-Δa
                        {
                            let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                            let da = a2n_unc.wrapping_sub(a1n);
                            let w2 = msg1[t].wrapping_sub(da);
                            let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                            let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                            if hw < best_hw { best_hw = hw; best_w2 = w2; }
                        }
                        msg2[t] = best_w2;
                    }

                    let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
                    a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
                    a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
                }

                let dist = collision_dist_r(r, &msg1, &msg2);
                if dist < best_dist { best_dist = dist; }
                trials_done += 1;
                if dist == 0 {
                    return json!({
                        "status": "COLLISION", "r": r,
                        "inject_step": inject_step, "delta": format!("{delta:#010x}"),
                        "delta_name": delta_name,
                        "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                        "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                        "time_s": start.elapsed().as_secs_f64(),
                    });
                }
            }

            if best_dist < global_best_dist {
                global_best_dist = best_dist;
                global_best_config = format!("step={inject_step} delta={delta_name}");
                eprintln!("  NEW BEST: dist={best_dist}, step={inject_step}, delta={delta_name} ({trials_done} trials)");
            }

            results.push(json!({
                "inject_step": inject_step,
                "delta": format!("{delta:#010x}"),
                "delta_name": delta_name.clone(),
                "best_dist": best_dist,
                "trials": trials_done,
            }));
        }
    }

    // Sort by best_dist
    results.sort_by_key(|r| r["best_dist"].as_u64().unwrap_or(u64::MAX));
    let top20: Vec<Value> = results.iter().take(20).cloned().collect();

    json!({
        "r": r,
        "global_best_dist": global_best_dist,
        "global_best_config": global_best_config,
        "total_configs": results.len(),
        "time_s": start.elapsed().as_secs_f64(),
        "top20": top20,
    })
}

/// Expansion-aware greedy correction.
///
/// Like greedy-diff but at critical correction steps (where ΔW[t] feeds into
/// expansion for step 16+), we balance immediate state correction against
/// expansion impact. Specifically for R=19:
///   ΔW[18] = ΔW[11] + σ₀(ΔW[3])
/// So at step 11, we try a range of ΔW[11] values weighted by both
/// state correction quality AND proximity to -σ₀(ΔW[3]).
fn expaware_greedy_search(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut best_dist = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut trials = 0u64;

    let inject_step = std::env::var("INJECT_STEP")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(3usize);
    let inject_bit = std::env::var("INJECT_BIT")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(0u32);

    // Weight for expansion term: 0.0 = pure state correction, 1.0 = pure expansion cancel
    let exp_weight: f64 = std::env::var("EXP_WEIGHT")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(0.5);

    eprintln!("  inject_step={inject_step}, inject_bit={inject_bit}, exp_weight={exp_weight}");

    // For R=19, the critical expansion equation is:
    // ΔW[18] = σ₁(ΔW[16]) + ΔW[11] + σ₀(ΔW[3]) + ΔW[2]
    // With our injection at step 3 only, ΔW[16]=0 and ΔW[2]=0, so:
    // ΔW[18] = ΔW[11] + σ₀(ΔW[3])
    // Target: ΔW[11] = -σ₀(ΔW[3]) (additive inverse)

    while trials < max_trials && start.elapsed() < time_limit {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = msg1;

        // Inject
        msg2[inject_step] = msg1[inject_step] ^ (1u32 << inject_bit);

        // Compute σ₀(ΔW[3]) = σ₀(msg2[3]) - σ₀(msg1[3]) (additive diff)
        let s0_w1_3 = small_sigma0(msg1[inject_step]);
        let s0_w2_3 = small_sigma0(msg2[inject_step]);
        let delta_sigma0 = s0_w2_3.wrapping_sub(s0_w1_3);
        let target_dw11 = 0u32.wrapping_sub(delta_sigma0);

        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut a2 = a1;
        let mut e2 = e1;

        for t in 0..16.min(r) {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);

            if t == inject_step {
                // Already set above
            } else if a1 == a2 && e1 == e2 {
                msg2[t] = msg1[t];
            } else if t == 11 && r == 19 {
                // Expansion-aware correction at step 11
                // Try a range of ΔW[11] values near the target
                let mut candidates: Vec<u32> = Vec::with_capacity(100);
                // Standard greedy options
                candidates.push(msg1[t]); // same word
                // Zero-Δe
                let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                let de = e2n_unc.wrapping_sub(e1n);
                candidates.push(msg1[t].wrapping_sub(de));
                // Zero-Δa
                let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                let da = a2n_unc.wrapping_sub(a1n);
                candidates.push(msg1[t].wrapping_sub(da));
                // Expansion target: ΔW[11] = target_dw11
                candidates.push(msg1[t].wrapping_add(target_dw11));
                // Interpolated: shift zero-Δe towards target
                let w2_ze = msg1[t].wrapping_sub(de);
                let w2_target = msg1[t].wrapping_add(target_dw11);
                // Try midpoint between zero-Δe and target
                let mid = w2_ze.wrapping_add(w2_target) / 2; // approximate midpoint
                candidates.push(mid);
                // Try random bits near target
                for _ in 0..10 {
                    let perturbed = w2_target ^ (1u32 << rng.gen_range(0..32u32));
                    candidates.push(perturbed);
                }

                let mut best_w2 = msg1[t];
                let mut best_score = f64::MAX;
                for &w2_cand in &candidates {
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_cand);
                    let state_hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    let dw11 = w2_cand.wrapping_sub(msg1[t]);
                    let dw18 = dw11.wrapping_add(delta_sigma0);
                    let exp_hw = dw18.count_ones();
                    let score = (1.0 - exp_weight) * state_hw as f64
                        + exp_weight * exp_hw as f64;
                    if score < best_score {
                        best_score = score;
                        best_w2 = w2_cand;
                    }
                }
                msg2[t] = best_w2;
            } else {
                // Standard greedy correction
                let mut best_w2 = msg1[t];
                let mut best_hw = u32::MAX;
                {
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_hw { best_hw = hw; best_w2 = msg1[t]; }
                }
                {
                    let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                    let de = e2n_unc.wrapping_sub(e1n);
                    let w2 = msg1[t].wrapping_sub(de);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_hw { best_hw = hw; best_w2 = w2; }
                }
                {
                    let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                    let da = a2n_unc.wrapping_sub(a1n);
                    let w2 = msg1[t].wrapping_sub(da);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_hw { best_hw = hw; best_w2 = w2; }
                }
                msg2[t] = best_w2;
            }

            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        let dist = collision_dist_r(r, &msg1, &msg2);

        if dist < best_dist {
            best_dist = dist;
            best_msg1 = msg1;
            best_msg2 = msg2;
            if trials < 100 || dist < 10 {
                eprintln!("    trial {trials}: dist={dist}");
            }
            if dist == 0 {
                return json!({
                    "status": "COLLISION", "r": r,
                    "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "time_s": start.elapsed().as_secs_f64(),
                });
            }
        }
        trials += 1;
    }

    // Per-step analysis
    let w1 = expand(&best_msg1, r);
    let w2 = expand(&best_msg2, r);
    let mut step_analysis = Vec::new();
    let mut a1 = [IV[0], IV[1], IV[2], IV[3]]; let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
    let mut a2 = a1; let mut e2 = e1;
    for t in 0..r {
        let (a1n, e1n) = sha256_one_step(t, a1, e1, w1[t]);
        let (a2n, e2n) = sha256_one_step(t, a2, e2, w2[t]);
        step_analysis.push(json!({
            "step": t,
            "dw_hw": (w1[t] ^ w2[t]).count_ones(),
            "da_hw": (a1n ^ a2n).count_ones(),
            "de_hw": (e1n ^ e2n).count_ones(),
        }));
        a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
        a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
    }

    json!({
        "r": r, "best_dist": best_dist, "trials": trials,
        "exp_weight": exp_weight,
        "inject_step": inject_step, "inject_bit": inject_bit,
        "step_analysis": step_analysis,
        "time_s": start.elapsed().as_secs_f64(),
    })
}

/// Targeted expansion cancellation with message filtering.
///
/// For R=19 with bit-0 injection at step 3:
///   ΔW[18] = ΔW[11]_add + σ₀_add_diff(msg1[3])
/// σ₀_add_diff takes only 4 values (each ~25%):
///   0x02004000 (hw=2), 0x01ffc000 (hw=11), 0xfdffc000 (hw=17), 0xfe004000 (hw=8)
/// For the case σ₀_add_diff = 0xfdffc000, cancellation needs ΔW[11] = 0x02004000 (hw=2).
/// This filters messages to that 25% and forces ΔW[11] = target at step 11.
fn targeted_expcancel_search(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut best_dist = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut trials = 0u64;
    let mut filtered_count = 0u64;

    let inject_step = std::env::var("INJECT_STEP")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(3usize);
    let inject_bit = std::env::var("INJECT_BIT")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(0u32);

    eprintln!("  inject_step={inject_step}, inject_bit={inject_bit}");
    eprintln!("  Filtering to 25% of messages where cancellation is cheap (hw=2)");

    while trials < max_trials && start.elapsed() < time_limit {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }

        // Filter: check if σ₀ additive diff for this msg1[inject_step] is cheap
        let m1_inject = msg1[inject_step];
        let m2_inject = m1_inject ^ (1u32 << inject_bit);
        let s0_m1 = small_sigma0(m1_inject);
        let s0_m2 = small_sigma0(m2_inject);
        let sigma0_add_diff = s0_m2.wrapping_sub(s0_m1);
        let target_dw11 = 0u32.wrapping_sub(sigma0_add_diff);
        let target_hw = target_dw11.count_ones();

        // Only proceed if target is cheap (hw ≤ 4)
        if target_hw > 4 {
            filtered_count += 1;
            trials += 1;
            continue;
        }

        let mut msg2 = msg1;
        msg2[inject_step] = m2_inject;

        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut a2 = a1;
        let mut e2 = e1;

        for t in 0..16.min(r) {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);

            if t == inject_step {
                // Already set
            } else if a1 == a2 && e1 == e2 {
                msg2[t] = msg1[t];
            } else if t == 11 && r >= 19 {
                // Force ΔW[11] = target_dw11 (additive) for expansion cancellation
                msg2[t] = msg1[t].wrapping_add(target_dw11);
            } else {
                // Standard greedy 3-way correction
                let mut best_w2 = msg1[t];
                let mut best_hw = u32::MAX;
                {
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_hw { best_hw = hw; best_w2 = msg1[t]; }
                }
                {
                    let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                    let de = e2n_unc.wrapping_sub(e1n);
                    let w2 = msg1[t].wrapping_sub(de);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_hw { best_hw = hw; best_w2 = w2; }
                }
                {
                    let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                    let da = a2n_unc.wrapping_sub(a1n);
                    let w2 = msg1[t].wrapping_sub(da);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_hw { best_hw = hw; best_w2 = w2; }
                }
                msg2[t] = best_w2;
            }

            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        let dist = collision_dist_r(r, &msg1, &msg2);

        if dist < best_dist {
            best_dist = dist;
            best_msg1 = msg1;
            best_msg2 = msg2;
            eprintln!("    trial {trials}: dist={dist} (target_dw11={target_dw11:#010x}, hw={target_hw})");
            if dist == 0 {
                return json!({
                    "status": "COLLISION", "r": r,
                    "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "time_s": start.elapsed().as_secs_f64(),
                    "trials": trials, "filtered": filtered_count,
                });
            }
        }
        trials += 1;
    }

    json!({
        "r": r, "best_dist": best_dist, "trials": trials,
        "filtered": filtered_count,
        "time_s": start.elapsed().as_secs_f64(),
    })
}

/// Multi-word additive differential search with expansion control.
///
/// Instead of single-bit injection + greedy, this jointly optimizes
/// all 16 message differences to minimize collision distance, using
/// random restart + hill climbing over the ΔW vector.
///
/// At each restart: pick a random sparse ΔW pattern, then repeatedly
/// mutate one word's delta, keeping it if the collision distance
/// (averaged over sample messages) improves.
fn multiword_additive_search(
    r: usize,
    max_restarts: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let eval_msgs = std::env::var("EVAL_MSGS")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(500usize);

    // Pre-generate evaluation messages (fixed across restarts for consistency)
    let mut eval_base: Vec<[u32; 16]> = Vec::with_capacity(eval_msgs);
    for _ in 0..eval_msgs {
        let mut msg = [0u32; 16];
        for w in &mut msg { *w = rng.r#gen(); }
        eval_base.push(msg);
    }

    fn eval_delta_vec(delta_w: &[u32; 16], eval_base: &[[u32; 16]], r: usize) -> (f64, u32) {
        let mut total = 0u64;
        let mut best = u32::MAX;
        for msg1 in eval_base.iter() {
            let mut msg2 = *msg1;
            for i in 0..16 { msg2[i] = msg1[i].wrapping_add(delta_w[i]); }
            if msg1 == &msg2 { continue; }
            let dist = collision_dist_r(r, msg1, &msg2);
            total += dist as u64;
            if dist < best { best = dist; }
        }
        let mean = total as f64 / eval_base.len() as f64;
        (mean, best)
    }

    let mut global_best_min = u32::MAX;
    let mut global_best_mean = f64::MAX;
    let mut global_best_delta = [0u32; 16];
    let mut restarts = 0u64;

    while restarts < max_restarts && start.elapsed() < time_limit {
        // Random sparse initialization: 1-4 active words with low-weight diffs
        let mut delta_w = [0u32; 16];
        let n_active = rng.gen_range(1..=4usize);
        for _ in 0..n_active {
            let w = rng.gen_range(0..16usize);
            let n_bits = rng.gen_range(1..=3usize);
            for _ in 0..n_bits {
                let b = rng.gen_range(0..32u32);
                delta_w[w] ^= 1 << b;
            }
            // Randomly negate (make it subtractive)
            if rng.gen_range(0..2u32) == 0 {
                delta_w[w] = 0u32.wrapping_sub(delta_w[w]);
            }
        }
        // Ensure non-trivial
        if delta_w == [0u32; 16] { delta_w[3] = 1; }

        let (mut cur_mean, mut cur_min) = eval_delta_vec(&delta_w, &eval_base, r);

        // Hill climb: mutate one word at a time
        let mut no_improve_count = 0u32;
        while no_improve_count < 100 && start.elapsed() < time_limit {
            let w = rng.gen_range(0..16usize);
            let old = delta_w[w];

            // Pick a mutation
            let mutation = rng.gen_range(0..6u32);
            delta_w[w] = match mutation {
                0 => old ^ (1u32 << rng.gen_range(0..32u32)),  // flip bit
                1 => old.wrapping_add(1u32 << rng.gen_range(0..32u32)),  // add power of 2
                2 => old.wrapping_sub(1u32 << rng.gen_range(0..32u32)),  // sub power of 2
                3 => 0,  // zero this word
                4 => 1u32 << rng.gen_range(0..32u32),  // reset to single bit
                _ => 0u32.wrapping_sub(1u32 << rng.gen_range(0..32u32)),  // reset to neg power
            };

            if delta_w == [0u32; 16] {
                delta_w[w] = old;
                continue;
            }

            let (new_mean, new_min) = eval_delta_vec(&delta_w, &eval_base, r);

            // Accept if min improves, or mean improves with same min
            if new_min < cur_min || (new_min == cur_min && new_mean < cur_mean) {
                cur_mean = new_mean;
                cur_min = new_min;
                no_improve_count = 0;
            } else {
                delta_w[w] = old; // revert
                no_improve_count += 1;
            }
        }

        if cur_min < global_best_min || (cur_min == global_best_min && cur_mean < global_best_mean) {
            global_best_min = cur_min;
            global_best_mean = cur_mean;
            global_best_delta = delta_w;
            let active: Vec<usize> = (0..16).filter(|&i| delta_w[i] != 0).collect();
            eprintln!("  restart {restarts}: min_dist={cur_min}, mean={cur_mean:.1}, active={active:?}");
        }

        restarts += 1;
        if restarts % 50 == 0 {
            eprintln!("  ... {restarts} restarts, best_min={global_best_min}, {:.1}s",
                start.elapsed().as_secs_f64());
        }
    }

    // Final evaluation with more messages
    let mut final_eval: Vec<[u32; 16]> = Vec::with_capacity(5000);
    for _ in 0..5000 {
        let mut msg = [0u32; 16];
        for w in &mut msg { *w = rng.r#gen(); }
        final_eval.push(msg);
    }
    let (final_mean, final_min) = eval_delta_vec(&global_best_delta, &final_eval, r);

    let active: Vec<usize> = (0..16).filter(|&i| global_best_delta[i] != 0).collect();
    let diffs: Vec<String> = (0..16).filter(|&i| global_best_delta[i] != 0)
        .map(|i| format!("W[{i}]=0x{:08x}", global_best_delta[i])).collect();

    eprintln!("\nFinal: min_dist={final_min}, mean={final_mean:.1}, active={active:?}");
    eprintln!("Pattern: {}", diffs.join(", "));

    json!({
        "r": r, "restarts": restarts,
        "best_min_dist": final_min,
        "best_mean_dist": final_mean,
        "best_min_dist_training": global_best_min,
        "best_mean_dist_training": global_best_mean,
        "active_words": active,
        "pattern": global_best_delta.iter().map(|w| format!("{w:08x}")).collect::<Vec<String>>(),
        "pattern_diffs": diffs,
        "eval_msgs": eval_msgs,
        "time_s": start.elapsed().as_secs_f64(),
    })
}

/// correction step. With pruning on intermediate state HW.
///
/// For R=19 with injection at step 3: 12 correction steps (4-15),
/// 3^12 = 531K paths per message. Expansion steps 16-18 are fixed.
fn bnb_correction_search(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let inject_step: usize = std::env::var("INJECT_STEP")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(3);
    let inject_bit: u32 = std::env::var("INJECT_BIT")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(0);
    let prune_hw: u32 = std::env::var("PRUNE_HW")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(20);

    let mut global_best = u32::MAX;
    let mut global_best_msg1 = [0u32; 16];
    let mut global_best_msg2 = [0u32; 16];
    let mut trials = 0u64;
    let mut total_leaves = 0u64;
    let mut pruned_count = 0u64;

    while trials < max_trials && start.elapsed() < time_limit {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }

        // Precompute msg1 expanded schedule and all intermediate states
        let w1 = expand(&msg1, r);
        let mut a1_hist: Vec<[u32; 4]> = Vec::with_capacity(r + 1);
        let mut e1_hist: Vec<[u32; 4]> = Vec::with_capacity(r + 1);
        {
            let mut a = [IV[0], IV[1], IV[2], IV[3]];
            let mut e = [IV[4], IV[5], IV[6], IV[7]];
            a1_hist.push(a); e1_hist.push(e);
            for t in 0..r {
                let (na, ne) = sha256_one_step(t, a, e, w1[t]);
                a = [na, a[0], a[1], a[2]];
                e = [ne, e[0], e[1], e[2]];
                a1_hist.push(a); e1_hist.push(e);
            }
        }

        // Propagate msg2 through steps 0..inject_step (identical) + injection
        let mut msg2_base = msg1;
        msg2_base[inject_step] = msg1[inject_step] ^ (1u32 << inject_bit);
        let (a2_start, e2_start) = {
            let mut a = [IV[0], IV[1], IV[2], IV[3]];
            let mut e = [IV[4], IV[5], IV[6], IV[7]];
            for t in 0..=inject_step {
                let (na, ne) = sha256_one_step(t, a, e, msg2_base[t]);
                a = [na, a[0], a[1], a[2]];
                e = [ne, e[0], e[1], e[2]];
            }
            (a, e)
        };

        let correction_start = inject_step + 1;
        let correction_end = 16.min(r);

        // DFS: stack entries are (step, a2, e2, msg2_partial)
        // For each correction step, 3 options. After step 15 → evaluate.
        let mut best_this = u32::MAX;
        let mut best_msg2_this = msg2_base;

        // Iterative DFS using an explicit stack
        // Stack element: (step, a2, e2, msg2_words_for_correction_range)
        // Store only the correction words to save memory
        let n_corr = correction_end - correction_start;
        struct Frame {
            step: usize,
            a2: [u32; 4],
            e2: [u32; 4],
            corr_words: Vec<u32>, // msg2 values for correction_start..step
            option: u8, // which option to try next (0..3)
        }

        let mut stack: Vec<Frame> = vec![Frame {
            step: correction_start,
            a2: a2_start,
            e2: e2_start,
            corr_words: Vec::new(),
            option: 0,
        }];

        while let Some(frame) = stack.last_mut() {
            if start.elapsed() > time_limit { break; }

            if frame.step == correction_end {
                // All corrections made → evaluate
                let mut msg2 = msg2_base;
                for (i, &w) in frame.corr_words.iter().enumerate() {
                    msg2[correction_start + i] = w;
                }
                // Expand msg2 and propagate steps 16..r
                let w2 = expand(&msg2, r);
                let mut a2 = frame.a2;
                let mut e2 = frame.e2;
                for t in correction_end..r {
                    let (na, ne) = sha256_one_step(t, a2, e2, w2[t]);
                    a2 = [na, a2[0], a2[1], a2[2]];
                    e2 = [ne, e2[0], e2[1], e2[2]];
                }
                // Final dist
                let a1f = a1_hist[r];
                let e1f = e1_hist[r];
                let dist: u32 = (0..4).map(|i| (a2[i] ^ a1f[i]).count_ones() + (e2[i] ^ e1f[i]).count_ones()).sum();
                total_leaves += 1;
                if dist < best_this {
                    best_this = dist;
                    best_msg2_this = msg2;
                }
                stack.pop();
                continue;
            }

            if frame.option >= 3 {
                stack.pop();
                continue;
            }

            let t = frame.step;
            let a2 = frame.a2;
            let e2 = frame.e2;
            let opt = frame.option;
            frame.option += 1;

            let a1_next = a1_hist[t + 1];
            let e1_next = e1_hist[t + 1];
            let (a1n_scalar, e1n_scalar) = (a1_next[0], e1_next[0]);

            let w1t = w1[t];
            let w2t = match opt {
                0 => w1t, // same word
                1 => {
                    // Zero Δe: adjust w to make new_e2 = new_e1
                    let (_, e2n_unc) = sha256_one_step(t, a2, e2, w1t);
                    let de = e2n_unc.wrapping_sub(e1n_scalar);
                    w1t.wrapping_sub(de)
                }
                _ => {
                    // Zero Δa: adjust w to make new_a2 = new_a1
                    let (a2n_unc, _) = sha256_one_step(t, a2, e2, w1t);
                    let da = a2n_unc.wrapping_sub(a1n_scalar);
                    w1t.wrapping_sub(da)
                }
            };

            let (a2n, e2n) = sha256_one_step(t, a2, e2, w2t);
            let new_a2 = [a2n, a2[0], a2[1], a2[2]];
            let new_e2 = [e2n, e2[0], e2[1], e2[2]];

            // Pruning: if state diff already exceeds threshold, skip
            let hw: u32 = (0..4).map(|i| (new_a2[i] ^ a1_hist[t + 1][i]).count_ones()
                + (new_e2[i] ^ e1_hist[t + 1][i]).count_ones()).sum();
            if hw > prune_hw {
                pruned_count += 1;
                continue;
            }

            let mut new_corr = frame.corr_words.clone();
            new_corr.push(w2t);
            stack.push(Frame {
                step: t + 1,
                a2: new_a2,
                e2: new_e2,
                corr_words: new_corr,
                option: 0,
            });
        }

        if best_this < global_best {
            global_best = best_this;
            global_best_msg1 = msg1;
            global_best_msg2 = best_msg2_this;
            eprintln!("  trial {trials}: dist={best_this} (leaves={total_leaves}, pruned={pruned_count})");
        }

        if global_best == 0 {
            return json!({
                "status": "COLLISION",
                "r": r, "trials": trials,
                "time_s": start.elapsed().as_secs_f64(),
                "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                "msg2": global_best_msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
            });
        }
        trials += 1;
    }

    let w1 = expand(&global_best_msg1, r);
    let w2 = expand(&global_best_msg2, r);
    let mut step_diffs = Vec::new();
    {
        let mut a1 = [IV[0], IV[1], IV[2], IV[3]]; let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut a2 = a1; let mut e2 = e1;
        for t in 0..r {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, w1[t]);
            let (a2n, e2n) = sha256_one_step(t, a2, e2, w2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
            let da_hw: u32 = (0..4).map(|i| (a1[i] ^ a2[i]).count_ones()).sum();
            let de_hw: u32 = (0..4).map(|i| (e1[i] ^ e2[i]).count_ones()).sum();
            step_diffs.push(json!({"step": t, "da_hw": da_hw, "de_hw": de_hw, "dw_hw": (w1[t] ^ w2[t]).count_ones()}));
        }
    }

    json!({
        "r": r, "best_dist": global_best, "trials": trials,
        "total_leaves": total_leaves, "pruned": pruned_count,
        "time_s": start.elapsed().as_secs_f64(),
        "inject_step": inject_step, "inject_bit": inject_bit,
        "prune_hw": prune_hw,
        "msg1": global_best_msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "msg2": global_best_msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "step_analysis": step_diffs,
    })
}

///
/// The key configuration: inject ΔW[3] = (1<<b) at step 3, and
/// ΔW[11] = σ₀_xor(1<<b) at step 11. This zeroes W[18] because:
///   ΔW[18] = σ₀(ΔW[3]) ⊕ ΔW[11] ⊕ ΔW[2] = σ₀_xor(b) ⊕ σ₀_xor(b) ⊕ 0 = 0
/// (W[2] unchanged, σ₁(ΔW[16]) = 0 since ΔW[16] = 0)
fn twoword_inject_greedy(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut best_dist = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut trials = 0u64;
    let mut dist_sum = 0u64;
    let mut best_config = (0usize, 0u32, 0usize, 0u32);

    // Build table of injection configurations: (step_a, diff_a, step_b, diff_b)
    // that zero all expansion diffs W[16..r]
    let mut configs: Vec<(usize, u32, usize, u32)> = Vec::new();

    // Config family 1: step 3 bit b + step 11 with σ₀_xor cancellation
    // ΔW[18] = σ₀(ΔW[3]) + ΔW[11] + ΔW[2] (XOR). With ΔW[2]=0:
    // Set ΔW[11] = σ₀_xor(1<<b) to cancel.
    for b in 0..32u32 {
        let d3 = 1u32 << b;
        let s0 = small_sigma0(d3);
        // Verify: neither step 3 nor step 11 affects W[16] or W[17]
        // W[16] = σ₁(W[14]) + W[9] + σ₀(W[1]) + W[0] — no W[3] or W[11]
        // W[17] = σ₁(W[15]) + W[10] + σ₀(W[2]) + W[1] — no W[3] or W[11]
        // ΔW[18] = σ₁(ΔW[16]) + ΔW[11] + σ₀(ΔW[3]) + ΔW[2]
        //        = 0 + s0 + s0 + 0 = 0  ✓
        configs.push((3, d3, 11, s0));
    }

    // Config family 2: other expansion-cancelling pairs
    // step_a in expansion-invisible {4,5,6,7,8,12,13} + step_b in same set
    // Both are expansion-invisible, so ΔW[16..18] = 0 by construction
    for &sa in &[4usize, 5, 6, 7, 8, 12, 13] {
        for &sb in &[4usize, 5, 6, 7, 8, 12, 13] {
            if sa >= sb { continue; }
            // Single-bit injection at both
            for ba in 0..3u32 {
                configs.push((sa, 1u32 << ba, sb, 1u32 << ba));
            }
        }
    }

    // Config family 3: step 0 + step 9 same-bit cancellation
    // W[16] uses W[0] and W[9] directly; same bit cancels them
    // Neither affects W[17] or W[18] directly
    for b in 0..32u32 {
        configs.push((0, 1u32 << b, 9, 1u32 << b));
    }

    // Config family 4: step 1 + step 10 for W[17] cancellation
    // W[17] uses σ₀(W[1]) and W[1] and W[10]
    // Step 1 affects W[16] through σ₀, W[17] through σ₀ + direct
    // Step 10 affects W[17] through direct
    // These are coupled — skip for now, too complex

    eprintln!("Two-word injection configs: {} total", configs.len());

    let configs_per_round = configs.len();

    while trials < max_trials && start.elapsed() < time_limit {
        let cfg_idx = (trials as usize) % configs_per_round;
        let (step_a, diff_a, step_b, diff_b) = configs[cfg_idx];

        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = msg1;

        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut a2 = a1;
        let mut e2 = e1;

        // Determine which words are expansion-visible for R=19:
        // W[16] uses: 14(σ₁), 9(direct), 1(σ₀), 0(direct)
        // W[17] uses: 15(σ₁), 10(direct), 2(σ₀), 1(direct)
        // W[18] uses: W[16](σ₁), 11(direct), 3(σ₀), 2(direct)
        // Expansion-visible: {0,1,2,3,9,10,11,14,15}
        let exp_visible: [bool; 16] = [
            true, true, true, true, false, false, false, false,
            false, true, true, true, false, false, true, true,
        ];

        for t in 0..16.min(r) {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);

            if t == step_a {
                msg2[t] = msg1[t] ^ diff_a;
            } else if t == step_b {
                msg2[t] = msg1[t] ^ diff_b;
            } else if exp_visible[t] {
                // Expansion-visible word: freeze to preserve expansion cancellation
                msg2[t] = msg1[t];
            } else if a1 == a2 && e1 == e2 {
                msg2[t] = msg1[t];
            } else {
                let mut best_w2 = msg1[t];
                let mut best_local_hw = u32::MAX;

                // Option 1: same word
                {
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = msg1[t]; }
                }
                // Option 2: zero Δe
                {
                    let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                    let de = e2n_unc.wrapping_sub(e1n);
                    let w2_ze = msg1[t].wrapping_sub(de);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_ze);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = w2_ze; }
                }
                // Option 3: zero Δa
                {
                    let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                    let da = a2n_unc.wrapping_sub(a1n);
                    let w2_za = msg1[t].wrapping_sub(da);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_za);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = w2_za; }
                }
                // Option 4: random low-weight diff
                {
                    let bit: u32 = rng.gen_range(0..32);
                    let w2_rand = msg1[t] ^ (1u32 << bit);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_rand);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = w2_rand; }
                }
                msg2[t] = best_w2;
            }

            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        let dist = collision_dist_r(r, &msg1, &msg2);
        dist_sum += dist as u64;

        if dist < best_dist {
            best_dist = dist;
            best_msg1 = msg1;
            best_msg2 = msg2;
            best_config = (step_a, diff_a as u32, step_b, diff_b as u32);
            if trials < 200 || dist < 20 {
                eprintln!("    trial {trials}: dist={dist} config=({step_a},{diff_a:#x},{step_b},{diff_b:#x})");
            }
            if dist == 0 {
                return json!({
                    "status": "COLLISION",
                    "r": r, "trials": trials,
                    "time_s": start.elapsed().as_secs_f64(),
                    "inject_a": {"step": step_a, "diff": format!("{diff_a:#010x}")},
                    "inject_b": {"step": step_b, "diff": format!("{diff_b:#010x}")},
                    "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                });
            }
        }
        trials += 1;
    }

    // Analyze best pair
    let w1 = expand(&best_msg1, r);
    let w2 = expand(&best_msg2, r);
    let mut exp_diffs = Vec::new();
    for t in 16..r {
        exp_diffs.push(format!("{:08x}", w1[t] ^ w2[t]));
    }

    json!({
        "status": "BEST",
        "r": r,
        "best_dist": best_dist,
        "mean_dist": if trials > 0 { dist_sum as f64 / trials as f64 } else { 0.0 },
        "trials": trials,
        "time_s": start.elapsed().as_secs_f64(),
        "configs_tested": configs_per_round,
        "best_config": {
            "step_a": best_config.0,
            "diff_a": format!("{:#010x}", best_config.1),
            "step_b": best_config.2,
            "diff_b": format!("{:#010x}", best_config.3),
        },
        "expansion_diffs": exp_diffs,
        "msg1": best_msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "msg2": best_msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
    })
}

/// Simulated annealing on correction words: start from greedy's dist=6,
/// then replace ENTIRE correction words with targeted values (not just bit flips).
/// For the expansion-critical word (step 11), try the exact cancellation value
/// msg2[11] = msg1[11] - δσ₀ that zeroes ΔW[18], then re-correct steps 12-15.
fn anneal_correction_search(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut global_best_dist = u32::MAX;
    let mut global_best_msg1 = [0u32; 16];
    let mut global_best_msg2 = [0u32; 16];
    let mut total_greedy = 0u64;

    let inject_step: usize = std::env::var("INJECT_STEP")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(3);
    let inject_bit: u32 = std::env::var("INJECT_BIT")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(0);
    let sa_iters: usize = std::env::var("SA_ITERS")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(10000);

    let correction_steps: Vec<usize> = (0..16.min(r))
        .filter(|&t| t != inject_step && t > inject_step)
        .collect();

    while total_greedy < max_trials && start.elapsed() < time_limit {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = msg1;

        // Phase 1: greedy
        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut a2 = a1;
        let mut e2 = e1;

        for t in 0..16.min(r) {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);
            if t == inject_step {
                msg2[t] = msg1[t] ^ (1u32 << inject_bit);
            } else if a1 == a2 && e1 == e2 {
                msg2[t] = msg1[t];
            } else {
                let mut bw = msg1[t];
                let mut bh = u32::MAX;
                {
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < bh { bh = hw; bw = msg1[t]; }
                }
                {
                    let (_, e2u) = sha256_one_step(t, a2, e2, msg1[t]);
                    let de = e2u.wrapping_sub(e1n);
                    let w2 = msg1[t].wrapping_sub(de);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < bh { bh = hw; bw = w2; }
                }
                {
                    let (a2u, _) = sha256_one_step(t, a2, e2, msg1[t]);
                    let da = a2u.wrapping_sub(a1n);
                    let w2 = msg1[t].wrapping_sub(da);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < bh { bh = hw; bw = w2; }
                }
                msg2[t] = bw;
            }
            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        let greedy_dist = collision_dist_r(r, &msg1, &msg2);
        total_greedy += 1;

        // Phase 2: simulated annealing on correction words
        let mut current_dist = greedy_dist;
        let mut current_msg2 = msg2;
        let mut best_local = current_dist;
        let mut best_local_msg2 = current_msg2;

        for iter in 0..sa_iters {
            if start.elapsed() >= time_limit { break; }
            let temp = 10.0 * (1.0 - iter as f64 / sa_iters as f64);

            // Pick a random correction step
            let idx = rng.gen_range(0..correction_steps.len());
            let step = correction_steps[idx];

            // Three mutation options with different magnitudes
            let mut trial_msg2 = current_msg2;
            let mutation: u32 = rng.gen_range(0..4);
            match mutation {
                0 => { // flip 1 bit
                    trial_msg2[step] ^= 1u32 << rng.gen_range(0..32u32);
                }
                1 => { // add/sub small value
                    let delta: u32 = 1u32 << rng.gen_range(0..8u32);
                    if rng.r#gen::<bool>() {
                        trial_msg2[step] = trial_msg2[step].wrapping_add(delta);
                    } else {
                        trial_msg2[step] = trial_msg2[step].wrapping_sub(delta);
                    }
                }
                2 => { // random word
                    trial_msg2[step] = rng.r#gen();
                }
                3 => { // targeted: set word to cancel Δe at this step
                    // Recompute state up to this step
                    let w1_full = expand(&msg1, r);
                    let w2_trial = expand(&trial_msg2, r);
                    let mut ta1 = [IV[0], IV[1], IV[2], IV[3]];
                    let mut te1 = [IV[4], IV[5], IV[6], IV[7]];
                    let mut ta2 = ta1; let mut te2 = te1;
                    for s in 0..step {
                        let (a1n, e1n) = sha256_one_step(s, ta1, te1, w1_full[s]);
                        let (a2n, e2n) = sha256_one_step(s, ta2, te2, w2_trial[s]);
                        ta1 = [a1n, ta1[0], ta1[1], ta1[2]]; te1 = [e1n, te1[0], te1[1], te1[2]];
                        ta2 = [a2n, ta2[0], ta2[1], ta2[2]]; te2 = [e2n, te2[0], te2[1], te2[2]];
                    }
                    let (_, e1n) = sha256_one_step(step, ta1, te1, w1_full[step]);
                    let (_, e2u) = sha256_one_step(step, ta2, te2, msg1[step]);
                    let de = e2u.wrapping_sub(e1n);
                    trial_msg2[step] = msg1[step].wrapping_sub(de);
                }
                _ => unreachable!()
            }

            let trial_dist = collision_dist_r(r, &msg1, &trial_msg2);
            let delta = trial_dist as f64 - current_dist as f64;

            if delta < 0.0 || (temp > 0.01 && rng.gen::<f64>() < (-delta / temp).exp()) {
                current_dist = trial_dist;
                current_msg2 = trial_msg2;
                if current_dist < best_local {
                    best_local = current_dist;
                    best_local_msg2 = current_msg2;
                }
            }

            if current_dist == 0 || best_local == 0 { break; }
        }

        if best_local < global_best_dist {
            global_best_dist = best_local;
            global_best_msg1 = msg1;
            global_best_msg2 = best_local_msg2;
            eprintln!("    greedy={greedy_dist} → sa={best_local}  (trial {total_greedy})");
            if best_local == 0 {
                return json!({
                    "status": "COLLISION", "r": r,
                    "total_greedy": total_greedy,
                    "time_s": start.elapsed().as_secs_f64(),
                    "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "msg2": best_local_msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                });
            }
        }
    }

    json!({
        "status": "no_collision",
        "r": r,
        "total_greedy": total_greedy,
        "sa_iters": sa_iters,
        "time_s": start.elapsed().as_secs_f64(),
        "best_dist": global_best_dist,
        "inject_step": inject_step,
        "inject_bit": inject_bit,
    })
}

/// Cascade cancellation greedy: inject at steps 0-3 with σ₀-chain diffs
/// that zero ALL expansion words W[16..18]. Then use greedy correction at
/// expansion-invisible steps 4-8,12,13 to minimize state diff.
fn cascade_greedy_search(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut best_dist = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut trials = 0u64;
    let mut dist_sum = 0u64;

    let inject_bit: u32 = std::env::var("INJECT_BIT")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(0);

    // Expansion-visible steps for R=19 (must have ΔW=0 for cascade to work)
    let visible: [bool; 16] = [
        true, true, true, true, false, false, false, false,
        false, true, true, true, false, false, true, true
    ];
    // Steps 0-3 are injection steps, 4-8,12,13 are correction steps
    // Steps 9,10,11,14,15 are frozen (ΔW=0 required)

    while trials < max_trials && start.elapsed() < time_limit {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = msg1;

        // --- Cascade injection: derive diffs at steps 0-3 ---
        // Step 3: primary injection (1-bit flip)
        let delta3 = 1u32 << inject_bit;
        msg2[3] = msg1[3] ^ delta3;

        // Compute additive σ₀ diff at step 3
        let s0_m1_3 = small_sigma0(msg1[3]);
        let s0_m2_3 = small_sigma0(msg2[3]);
        let ds0_3 = s0_m2_3.wrapping_sub(s0_m1_3); // additive diff of σ₀

        // W[18] = σ₁(W[16]) + W[11] + σ₀(W[3]) + W[2]
        // For ΔW[18]=0: need ΔW[2] = -ds0_3 (and ΔW[11]=0, ΔW[16]=0)
        msg2[2] = msg1[2].wrapping_sub(ds0_3);

        // Compute additive σ₀ diff at step 2
        let s0_m1_2 = small_sigma0(msg1[2]);
        let s0_m2_2 = small_sigma0(msg2[2]);
        let ds0_2 = s0_m2_2.wrapping_sub(s0_m1_2);

        // W[17] = σ₁(W[15]) + W[10] + σ₀(W[2]) + W[1]
        // For ΔW[17]=0: need ΔW[1] = -ds0_2
        msg2[1] = msg1[1].wrapping_sub(ds0_2);

        // Compute additive σ₀ diff at step 1
        let s0_m1_1 = small_sigma0(msg1[1]);
        let s0_m2_1 = small_sigma0(msg2[1]);
        let ds0_1 = s0_m2_1.wrapping_sub(s0_m1_1);

        // W[16] = σ₁(W[14]) + W[9] + σ₀(W[1]) + W[0]
        // For ΔW[16]=0: need ΔW[0] = -ds0_1
        msg2[0] = msg1[0].wrapping_sub(ds0_1);

        // Now run compression with greedy correction at invisible steps
        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut a2 = a1;
        let mut e2 = e1;

        for t in 0..16.min(r) {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);

            if t < 4 {
                // Injection steps: msg2[t] already set by cascade
            } else if visible[t] {
                // Expansion-visible (9,10,11,14,15): must keep ΔW=0
                msg2[t] = msg1[t];
            } else {
                // Invisible correction steps (4,5,6,7,8,12,13)
                let mut best_w2 = msg1[t];
                let mut best_local_hw = u32::MAX;
                // Option 1: same word
                {
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = msg1[t]; }
                }
                // Option 2: zero Δe
                {
                    let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                    let de = e2n_unc.wrapping_sub(e1n);
                    let w2_ze = msg1[t].wrapping_sub(de);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_ze);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = w2_ze; }
                }
                // Option 3: zero Δa
                {
                    let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                    let da = a2n_unc.wrapping_sub(a1n);
                    let w2_za = msg1[t].wrapping_sub(da);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_za);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = w2_za; }
                }
                // Option 4: random 1-bit flip
                {
                    let bit: u32 = rng.gen_range(0..32);
                    let w2_rand = msg1[t] ^ (1u32 << bit);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_rand);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = w2_rand; }
                }
                msg2[t] = best_w2;
            }

            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        let dist = collision_dist_r(r, &msg1, &msg2);
        dist_sum += dist as u64;

        if dist < best_dist {
            best_dist = dist;
            best_msg1 = msg1;
            best_msg2 = msg2;
            if dist < 60 {
                eprintln!("    trial {trials}: dist={dist}");
            }
            if dist == 0 {
                return json!({
                    "status": "COLLISION",
                    "r": r, "trials": trials,
                    "time_s": start.elapsed().as_secs_f64(),
                    "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                });
            }
        }
        trials += 1;
    }

    // Per-step analysis
    let w1 = expand(&best_msg1, r);
    let w2 = expand(&best_msg2, r);
    let mut a1s = [IV[0], IV[1], IV[2], IV[3]];
    let mut e1s = [IV[4], IV[5], IV[6], IV[7]];
    let mut a2s = a1s; let mut e2s = e1s;
    let mut step_diffs = Vec::new();
    let mut exp_diffs = Vec::new();
    for t in 0..r {
        let (a1n, e1n) = sha256_one_step(t, a1s, e1s, w1[t]);
        let (a2n, e2n) = sha256_one_step(t, a2s, e2s, w2[t]);
        step_diffs.push(json!({
            "step": t, "da_hw": (a1n ^ a2n).count_ones(),
            "de_hw": (e1n ^ e2n).count_ones(), "dw_hw": (w1[t] ^ w2[t]).count_ones(),
        }));
        if t >= 16 {
            exp_diffs.push(json!({
                "step": t, "dw_add": w2[t].wrapping_sub(w1[t]),
                "dw_xor_hw": (w1[t] ^ w2[t]).count_ones(),
            }));
        }
        a1s = [a1n, a1s[0], a1s[1], a1s[2]]; e1s = [e1n, e1s[0], e1s[1], e1s[2]];
        a2s = [a2n, a2s[0], a2s[1], a2s[2]]; e2s = [e2n, e2s[0], e2s[1], e2s[2]];
    }

    json!({
        "status": "no_collision",
        "r": r, "trials": trials,
        "time_s": start.elapsed().as_secs_f64(),
        "best_dist": best_dist,
        "mean_dist": dist_sum as f64 / trials.max(1) as f64,
        "inject_bit": inject_bit,
        "step_diffs": step_diffs,
        "expansion_diffs": exp_diffs,
    })
}

/// Parametric greedy: cycle through ALL (step, bit) injection pairs.
/// For each trial, inject 1 bit at a specific (step, bit) and run greedy
/// correction on remaining steps. Tracks the best dist per (step, bit) pair.
fn parametric_greedy_search(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut global_best_dist = u32::MAX;
    let mut global_best_msg1 = [0u32; 16];
    let mut global_best_msg2 = [0u32; 16];
    let mut global_best_step = 0usize;
    let mut global_best_bit = 0u32;
    let mut trials = 0u64;

    // Track best dist per (step, bit) pair
    let mut pair_best: [[u32; 32]; 16] = [[u32::MAX; 32]; 16];

    let n_pairs = 16 * 32; // 512 total pairs
    while trials < max_trials && start.elapsed() < time_limit {
        let pair_idx = (trials as usize) % n_pairs;
        let inject_step = pair_idx / 32;
        let inject_bit = (pair_idx % 32) as u32;

        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = msg1;

        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut a2 = a1;
        let mut e2 = e1;

        for t in 0..16.min(r) {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);

            if t == inject_step {
                msg2[t] = msg1[t] ^ (1u32 << inject_bit);
            } else if a1 == a2 && e1 == e2 {
                msg2[t] = msg1[t];
            } else {
                let mut best_w2 = msg1[t];
                let mut best_local_hw = u32::MAX;
                // Option 1: same word
                {
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = msg1[t]; }
                }
                // Option 2: zero Δe
                {
                    let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                    let de = e2n_unc.wrapping_sub(e1n);
                    let w2_ze = msg1[t].wrapping_sub(de);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_ze);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = w2_ze; }
                }
                // Option 3: zero Δa
                {
                    let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                    let da = a2n_unc.wrapping_sub(a1n);
                    let w2_za = msg1[t].wrapping_sub(da);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_za);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = w2_za; }
                }
                // Option 4: random 1-bit flip
                {
                    let bit: u32 = rng.gen_range(0..32);
                    let w2_rand = msg1[t] ^ (1u32 << bit);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_rand);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_local_hw { best_local_hw = hw; best_w2 = w2_rand; }
                }
                msg2[t] = best_w2;
            }

            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        let dist = collision_dist_r(r, &msg1, &msg2);
        if dist < pair_best[inject_step][inject_bit as usize] {
            pair_best[inject_step][inject_bit as usize] = dist;
        }
        if dist < global_best_dist {
            global_best_dist = dist;
            global_best_msg1 = msg1;
            global_best_msg2 = msg2;
            global_best_step = inject_step;
            global_best_bit = inject_bit;
            if dist < 20 {
                eprintln!("    trial {trials}: step={inject_step} bit={inject_bit} dist={dist}");
            }
            if dist == 0 {
                return json!({
                    "status": "COLLISION",
                    "r": r, "trials": trials,
                    "inject_step": inject_step, "inject_bit": inject_bit,
                    "time_s": start.elapsed().as_secs_f64(),
                    "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                });
            }
        }
        trials += 1;
    }

    // Build heatmap: best dist per (step, bit) pair
    let mut heatmap = Vec::new();
    for s in 0..16 {
        let mut row = Vec::new();
        for b in 0..32 {
            let d = pair_best[s][b];
            row.push(if d == u32::MAX { -1i64 } else { d as i64 });
        }
        heatmap.push(json!({"step": s, "best_dists": row}));
    }

    // Top 10 (step, bit) pairs by dist
    let mut all_pairs: Vec<(usize, u32, u32)> = Vec::new();
    for s in 0..16 {
        for b in 0u32..32 {
            let d = pair_best[s][b as usize];
            if d != u32::MAX { all_pairs.push((s, b, d)); }
        }
    }
    all_pairs.sort_by_key(|&(_, _, d)| d);
    let top10: Vec<_> = all_pairs.iter().take(10)
        .map(|&(s, b, d)| json!({"step": s, "bit": b, "dist": d}))
        .collect();

    json!({
        "status": "no_collision",
        "r": r, "trials": trials,
        "time_s": start.elapsed().as_secs_f64(),
        "best_dist": global_best_dist,
        "best_inject_step": global_best_step,
        "best_inject_bit": global_best_bit,
        "top10_pairs": top10,
        "heatmap": heatmap,
    })
}

fn bmm_collision_search(
    r: usize,
    inject_step: usize,
    inject_bit: u32,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let inject_delta = 1u32 << inject_bit;

    let mut best_dist = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut trials = 0u64;
    let mut dist_sum = 0u64;

    // Correction steps: the step immediately after injection gets an adaptive
    // ΔW that zeros the e-chain diff. Additional correction steps try to
    // absorb the a-chain diff similarly.
    let correction_steps: Vec<usize> = (inject_step + 1..16.min(r)).collect();

    while trials < max_trials && start.elapsed() < time_limit {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = msg1;
        msg2[inject_step] ^= inject_delta;

        // State registers: [t-1, t-2, t-3, t-4]
        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut a2 = a1;
        let mut e2 = e1;

        let mut a1_hist = Vec::with_capacity(r);
        let mut e1_hist = Vec::with_capacity(r);
        let mut a2_hist = Vec::with_capacity(r);
        let mut e2_hist = Vec::with_capacity(r);

        // Phase 1: Steps before injection (identical state)
        for t in 0..inject_step.min(r) {
            let (a_new, e_new) = sha256_one_step(t, a1, e1, msg1[t]);
            a1_hist.push(a_new); e1_hist.push(e_new);
            a2_hist.push(a_new); e2_hist.push(e_new);
            a1 = [a_new, a1[0], a1[1], a1[2]];
            e1 = [e_new, e1[0], e1[1], e1[2]];
            a2 = a1; e2 = e1;
        }

        // Phase 2: Injection step
        if inject_step < r {
            let (a1n, e1n) = sha256_one_step(inject_step, a1, e1, msg1[inject_step]);
            let (a2n, e2n) = sha256_one_step(inject_step, a2, e2, msg2[inject_step]);
            a1_hist.push(a1n); e1_hist.push(e1n);
            a2_hist.push(a2n); e2_hist.push(e2n);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        // Phase 3: Correction steps with ADAPTIVE ΔW
        // Strategy determined by CORRECT env var:
        //   "e" (default): zero Δe at each correction step
        //   "a": zero Δa at each correction step
        //   "ea": alternate: zero Δe first, then Δa
        let correct_mode = std::env::var("CORRECT").unwrap_or_else(|_| "e".to_string());
        for &t in &correction_steps {
            if t >= r { break; }

            // Compute both steps with same W (uncorrected)
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);
            let (a2n_unc, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);

            let zero_e = match correct_mode.as_str() {
                "a" => false,
                "ea" => (t - inject_step) % 2 == 1, // odd offsets zero Δe
                _ => true, // "e" and default
            };

            if zero_e {
                // Zero Δe[t]: W2[t] = W1[t] - (e2_unc - e1)
                let de_unc = e2n_unc.wrapping_sub(e1n);
                msg2[t] = msg1[t].wrapping_sub(de_unc);
            } else {
                // Zero Δa[t]: W2[t] = W1[t] - (a2_unc - a1)
                let da_unc = a2n_unc.wrapping_sub(a1n);
                msg2[t] = msg1[t].wrapping_sub(da_unc);
            }
            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);

            a1_hist.push(a1n); e1_hist.push(e1n);
            a2_hist.push(a2n); e2_hist.push(e2n);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        // Phase 4: Expansion steps (16 to R-1)
        let w1_expanded = expand(&msg1, r);
        let w2_expanded = expand(&msg2, r);

        for t in 16..r {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, w1_expanded[t]);
            let (a2n, e2n) = sha256_one_step(t, a2, e2, w2_expanded[t]);
            a1_hist.push(a1n); e1_hist.push(e1n);
            a2_hist.push(a2n); e2_hist.push(e2n);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        // Collision distance
        let dead = r.saturating_sub(4);
        let mut dist = 0u32;
        for t in dead..r {
            dist += (a1_hist[t] ^ a2_hist[t]).count_ones();
            dist += (e1_hist[t] ^ e2_hist[t]).count_ones();
        }

        dist_sum += dist as u64;
        if dist < best_dist {
            best_dist = dist;
            best_msg1 = msg1;
            best_msg2 = msg2;
            if trials < 100 || dist < 60 {
                eprintln!("    trial {trials}: dist={dist}");
            }
            if dist == 0 {
                return json!({
                    "status": "COLLISION",
                    "r": r, "inject_step": inject_step, "inject_bit": inject_bit,
                    "trials": trials, "time_s": start.elapsed().as_secs_f64(),
                    "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                });
            }
        }
        trials += 1;
    }

    // Analyze the per-step diffs for the best pair
    let w1 = expand(&best_msg1, r);
    let w2 = expand(&best_msg2, r);
    let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
    let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
    let mut a2 = a1;
    let mut e2 = e1;
    let mut step_diffs = Vec::new();
    for t in 0..r {
        let (a1n, e1n) = sha256_one_step(t, a1, e1, w1[t]);
        let (a2n, e2n) = sha256_one_step(t, a2, e2, w2[t]);
        step_diffs.push(json!({
            "step": t,
            "da_xor": format!("{:08x}", a1n ^ a2n),
            "da_hw": (a1n ^ a2n).count_ones(),
            "de_xor": format!("{:08x}", e1n ^ e2n),
            "de_hw": (e1n ^ e2n).count_ones(),
            "dw_hw": (w1[t] ^ w2[t]).count_ones(),
            "da_add": format!("{:08x}", a2n.wrapping_sub(a1n)),
            "de_add": format!("{:08x}", e2n.wrapping_sub(e1n)),
        }));
        a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
        a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
    }

    let mean_dist = dist_sum as f64 / trials.max(1) as f64;
    json!({
        "status": "no_collision",
        "r": r, "inject_step": inject_step, "inject_bit": inject_bit,
        "correction_steps": correction_steps,
        "trials": trials, "time_s": start.elapsed().as_secs_f64(),
        "best_dist": best_dist, "mean_dist": mean_dist,
        "step_diffs": step_diffs,
    })
}

/// Expansion-guided differential search for R=19+.
///
/// Instead of random multi-word injection, designs message diffs to minimize
/// the expansion diff weight at steps 16+, then uses greedy correction for the
/// remaining state damage. This is a step toward designed differential characteristics.
///
/// Strategy: For R=19, the expansion words are W[16..18]. We want ΔW[16]=ΔW[17]=0
/// and ΔW[18] minimal. We inject at step 3 (1-bit XOR, our best single injection)
/// and use the cascade equations to set ΔW[0..2] and/or ΔW[9..11] to cancel expansion.
/// Then greedy-correct the remaining steps.
///
/// The key insight: inject at step 3, then design ΔW[11] to minimize ΔW[18].
/// Instead of exact cancellation (phase2, which costs too much state damage),
/// we try partial cancellation by choosing ΔW[11] from a family of low-weight values.
fn expansion_guided_search(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut best_dist = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut best_dw18_hw = u32::MAX;
    let mut trials = 0u64;

    // Try a grid of ΔW[11] values designed to partially cancel σ₀_add(ΔW[3])
    // We first compute the σ₀ additive diff for bit-0 injection, then search
    // for ΔW[11] values whose sum with it has low XOR weight.

    while trials < max_trials && start.elapsed() < time_limit {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = msg1;

        // Primary injection at step 3 bit 0
        msg2[3] = msg1[3] ^ 1;

        // Compute σ₀ additive diff for this msg1
        let sigma0_add = small_sigma0(msg2[3]).wrapping_sub(small_sigma0(msg1[3]));

        // Choose ΔW[11] to minimize hw(ΔW[18]) = hw(ΔW[11] + sigma0_add)
        // Try: exact cancel, partial cancels with 1-2 bit errors, random low-weight
        let candidates: Vec<u32> = {
            let exact = (0u32).wrapping_sub(sigma0_add); // exact cancel → ΔW18=0
            let mut cands = vec![0u32]; // no injection at step 11
            cands.push(exact); // exact cancellation
            // Partial: flip 1 bit in the exact cancel value
            for bit in 0..32u32 {
                cands.push(exact ^ (1u32 << bit));
            }
            // Also try some small additive perturbations
            for delta in [1u32, 2, 4, 8, 16, 0xFFFFFFFF, 0xFFFFFFFE].iter() {
                cands.push(exact.wrapping_add(*delta));
                cands.push(exact.wrapping_sub(*delta));
            }
            cands
        };

        let mut best_cand_dist = u32::MAX;
        let mut best_cand_msg2 = msg2;

        for &dw11_add in &candidates {
            let mut m2 = msg1;
            m2[3] = msg1[3] ^ 1;
            if dw11_add != 0 {
                m2[11] = msg1[11].wrapping_add(dw11_add);
            }

            // Greedy correct remaining steps
            let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
            let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
            let mut a2 = a1;
            let mut e2 = e1;

            for t in 0..16.min(r) {
                let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);

                if t == 3 || (t == 11 && dw11_add != 0) {
                    // Injection step — msg2 already set
                } else if a1 == a2 && e1 == e2 {
                    m2[t] = msg1[t];
                } else {
                    let mut bw = msg1[t];
                    let mut bhw = u32::MAX;
                    // same word
                    {
                        let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                        let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                        if hw < bhw { bhw = hw; bw = msg1[t]; }
                    }
                    // zero Δe
                    {
                        let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                        let de = e2n_unc.wrapping_sub(e1n);
                        let w2 = msg1[t].wrapping_sub(de);
                        let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                        let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                        if hw < bhw { bhw = hw; bw = w2; }
                    }
                    // zero Δa
                    {
                        let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                        let da = a2n_unc.wrapping_sub(a1n);
                        let w2 = msg1[t].wrapping_sub(da);
                        let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                        let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                        if hw < bhw { bhw = hw; bw = w2; }
                    }
                    m2[t] = bw;
                }

                let (a2n, e2n) = sha256_one_step(t, a2, e2, m2[t]);
                a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
                a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
            }

            let dist = collision_dist_r(r, &msg1, &m2);

            if dist < best_cand_dist {
                best_cand_dist = dist;
                best_cand_msg2 = m2;
            }
        }

        if best_cand_dist < best_dist {
            best_dist = best_cand_dist;
            best_msg1 = msg1;
            best_msg2 = best_cand_msg2;
            // Compute ΔW[18] weight for diagnostics
            let w1 = expand(&msg1, r);
            let w2 = expand(&best_cand_msg2, r);
            best_dw18_hw = (w1[18] ^ w2[18]).count_ones();
            if trials < 200 || best_dist < 10 {
                eprintln!("    trial {trials}: dist={best_dist}, ΔW18_hw={best_dw18_hw}");
            }
            if best_dist == 0 {
                return json!({
                    "status": "COLLISION", "r": r, "trials": trials,
                    "time_s": start.elapsed().as_secs_f64(),
                    "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "msg2": best_cand_msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                });
            }
        }
        trials += 1;
    }

    json!({
        "status": "no_collision", "r": r,
        "best_dist": best_dist, "best_dw18_hw": best_dw18_hw,
        "trials": trials, "time_s": start.elapsed().as_secs_f64(),
        "msg1": best_msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "msg2": best_msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
    })
}

/// Late-inject search: inject at step 3, greedy-correct to clean state, then
/// inject at step 14 to create expansion diffs at W[16] that cascade to W[18].
///
/// The step-14 injection creates both STATE diffs (cost) and EXPANSION diffs
/// (potential benefit). The question: does the expansion benefit through the
/// σ₁(ΔW[14]) → ΔW[16] → σ₁(ΔW[16]) → ΔW[18] path ever outweigh the state cost?
fn late_inject_search(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut best_dist = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut best_desc = String::new();
    let mut trials = 0u64;

    // Additive deltas to try at step 14 (relative to msg1[14])
    let dw14_candidates: Vec<i64> = {
        let mut v: Vec<i64> = vec![0]; // baseline: no step-14 injection
        // 1-bit additive diffs
        for bit in 0..32u32 {
            v.push(1i64 << bit);
            v.push(-((1i64) << bit));
        }
        // Small values
        for d in [1i64, 2, 3, 4, 7, 8, 15, 16, 31, 32, 63, 64, 255, 256] {
            if !v.contains(&d) { v.push(d); }
            if !v.contains(&-d) { v.push(-d); }
        }
        v
    };

    while trials < max_trials && start.elapsed() < time_limit {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }

        // Phase 1: standard greedy inject at step 3 bit 0, correct steps 4-13
        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut msg2_base = msg1;
        msg2_base[3] = msg1[3] ^ 1;

        let mut a2 = a1;
        let mut e2 = e1;
        for t in 0..14.min(r) {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);
            if t == 3 {
                // injection step
            } else if a1 == a2 && e1 == e2 {
                msg2_base[t] = msg1[t];
            } else {
                // 3-way greedy correction
                let mut bw = msg1[t];
                let mut bhw = u32::MAX;
                {
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < bhw { bhw = hw; bw = msg1[t]; }
                }
                {
                    let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                    let de = e2n_unc.wrapping_sub(e1n);
                    let w2 = msg1[t].wrapping_sub(de);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < bhw { bhw = hw; bw = w2; }
                }
                {
                    let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                    let da = a2n_unc.wrapping_sub(a1n);
                    let w2 = msg1[t].wrapping_sub(da);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < bhw { bhw = hw; bw = w2; }
                }
                msg2_base[t] = bw;
            }
            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2_base[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        // Phase 2: try different ΔW[14] injections
        for &dw14 in &dw14_candidates {
            let mut m2 = msg2_base;
            m2[14] = msg1[14].wrapping_add(dw14 as u32);

            // For step 15, also try greedy correction (W[15] is free)
            let (a1_14, e1_14) = sha256_one_step(14, a1, e1, msg1[14]);
            let (a2_14, e2_14) = sha256_one_step(14, a2, e2, m2[14]);

            let a1_s15 = [a1_14, a1[0], a1[1], a1[2]];
            let e1_s15 = [e1_14, e1[0], e1[1], e1[2]];
            let a2_s15 = [a2_14, a2[0], a2[1], a2[2]];
            let e2_s15 = [e2_14, e2[0], e2[1], e2[2]];

            if r > 15 {
                // 3-way greedy at step 15
                let (a1_15, e1_15) = sha256_one_step(15, a1_s15, e1_s15, msg1[15]);
                let mut bw15 = msg1[15];
                let mut bhw15 = u32::MAX;
                if a1_s15 == a2_s15 && e1_s15 == e2_s15 {
                    bw15 = msg1[15];
                } else {
                    {
                        let (a2n, e2n) = sha256_one_step(15, a2_s15, e2_s15, msg1[15]);
                        let hw = (a1_15 ^ a2n).count_ones() + (e1_15 ^ e2n).count_ones();
                        if hw < bhw15 { bhw15 = hw; bw15 = msg1[15]; }
                    }
                    {
                        let (_, e2n_unc) = sha256_one_step(15, a2_s15, e2_s15, msg1[15]);
                        let de = e2n_unc.wrapping_sub(e1_15);
                        let w2 = msg1[15].wrapping_sub(de);
                        let (a2n, e2n) = sha256_one_step(15, a2_s15, e2_s15, w2);
                        let hw = (a1_15 ^ a2n).count_ones() + (e1_15 ^ e2n).count_ones();
                        if hw < bhw15 { bhw15 = hw; bw15 = w2; }
                    }
                    {
                        let (a2n_unc, _) = sha256_one_step(15, a2_s15, e2_s15, msg1[15]);
                        let da = a2n_unc.wrapping_sub(a1_15);
                        let w2 = msg1[15].wrapping_sub(da);
                        let (a2n, e2n) = sha256_one_step(15, a2_s15, e2_s15, w2);
                        let hw = (a1_15 ^ a2n).count_ones() + (e1_15 ^ e2n).count_ones();
                        if hw < bhw15 { bhw15 = hw; bw15 = w2; }
                    }
                }
                m2[15] = bw15;
            }

            let dist = collision_dist_r(r, &msg1, &m2);
            if dist < best_dist {
                best_dist = dist;
                best_msg1 = msg1;
                best_msg2 = m2;
                best_desc = format!("dW14_add={dw14:#x}");
                if trials < 200 || best_dist < 6 {
                    eprintln!("    trial {trials}: dist={best_dist} ({best_desc})");
                }
                if best_dist == 0 {
                    return json!({
                        "status": "COLLISION", "r": r, "trials": trials,
                        "time_s": start.elapsed().as_secs_f64(),
                        "best_desc": best_desc,
                        "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                        "msg2": m2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    });
                }
            }
        }
        trials += 1;
    }

    json!({
        "status": "no_collision", "r": r,
        "best_dist": best_dist, "best_desc": best_desc,
        "trials": trials, "time_s": start.elapsed().as_secs_f64(),
        "msg1": best_msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "msg2": best_msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
    })
}

/// Multi-inject search: randomized multi-word differential with greedy correction.
///
/// For each trial, randomly choose 2-4 injection steps from the first half of the
/// message schedule and inject low-weight diffs. Use greedy correction at the remaining
/// steps. The injection pattern is chosen to balance state correction capacity against
/// expansion cancellation.
fn multi_inject_search(
    r: usize,
    max_trials: u64,
    seed: u64,
    time_limit: Duration,
) -> Value {
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut best_dist = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut best_pattern = String::new();
    let mut trials = 0u64;

    while trials < max_trials && start.elapsed() < time_limit {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = msg1;

        // Randomly choose 2-4 injection steps from {0..min(r,16)-1}
        let n_inject = rng.gen_range(2..=4usize.min(r.min(16)));
        let mut inject_steps: Vec<usize> = Vec::new();
        while inject_steps.len() < n_inject {
            let s = rng.gen_range(0..16.min(r));
            if !inject_steps.contains(&s) {
                inject_steps.push(s);
            }
        }
        inject_steps.sort();

        // For each injection step, choose a random 1-bit or 2-bit XOR diff
        let mut inject_map: Vec<(usize, u32)> = Vec::new();
        for &s in &inject_steps {
            let nbits = rng.gen_range(1..=2u32);
            let mut mask = 0u32;
            for _ in 0..nbits {
                mask |= 1u32 << rng.gen_range(0..32);
            }
            inject_map.push((s, mask));
        }

        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut a2 = a1;
        let mut e2 = e1;

        for t in 0..16.min(r) {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);

            if let Some(&(_, mask)) = inject_map.iter().find(|&&(s, _)| s == t) {
                msg2[t] = msg1[t] ^ mask;
            } else if a1 == a2 && e1 == e2 {
                msg2[t] = msg1[t];
            } else {
                // Greedy 3-way correction
                let mut best_w2 = msg1[t];
                let mut best_hw = u32::MAX;
                // same word
                {
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_hw { best_hw = hw; best_w2 = msg1[t]; }
                }
                // zero Δe
                {
                    let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                    let de = e2n_unc.wrapping_sub(e1n);
                    let w2 = msg1[t].wrapping_sub(de);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_hw { best_hw = hw; best_w2 = w2; }
                }
                // zero Δa
                {
                    let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                    let da = a2n_unc.wrapping_sub(a1n);
                    let w2 = msg1[t].wrapping_sub(da);
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                    let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                    if hw < best_hw { best_hw = hw; best_w2 = w2; }
                }
                msg2[t] = best_w2;
            }

            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        let dist = collision_dist_r(r, &msg1, &msg2);

        if dist < best_dist {
            best_dist = dist;
            best_msg1 = msg1;
            best_msg2 = msg2;
            best_pattern = inject_map.iter()
                .map(|&(s, m)| format!("W[{s}]^{m:#x}"))
                .collect::<Vec<_>>().join(", ");
            if trials < 200 || dist < 20 {
                eprintln!("    trial {trials}: dist={dist} (inject: {best_pattern})");
            }
            if dist == 0 {
                return json!({
                    "status": "COLLISION", "r": r, "trials": trials,
                    "time_s": start.elapsed().as_secs_f64(),
                    "inject_pattern": best_pattern,
                    "msg1": msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                    "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                });
            }
        }
        trials += 1;
    }

    // Per-step analysis of best pair
    let w1 = expand(&best_msg1, r);
    let w2 = expand(&best_msg2, r);
    let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
    let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
    let mut a2 = a1; let mut e2 = e1;
    let mut step_diffs = Vec::new();
    for t in 0..r {
        let (a1n, e1n) = sha256_one_step(t, a1, e1, w1[t]);
        let (a2n, e2n) = sha256_one_step(t, a2, e2, w2[t]);
        let dw_hw = (w1[t] ^ w2[t]).count_ones();
        let da_hw = (a1n ^ a2n).count_ones();
        let de_hw = (e1n ^ e2n).count_ones();
        step_diffs.push(json!({
            "step": t, "dw_hw": dw_hw, "da_hw": da_hw, "de_hw": de_hw,
            "total_hw": da_hw + de_hw
        }));
        a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
        a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
    }

    json!({
        "status": "no_collision", "r": r,
        "best_dist": best_dist, "best_pattern": best_pattern,
        "trials": trials, "time_s": start.elapsed().as_secs_f64(),
        "step_diffs": step_diffs,
        "msg1": best_msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "msg2": best_msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
    })
}

// ───────────────────── CLI ──────────────────────────────────────────────

/// SHA-256 message modification engine for step-reduced collision search.
#[derive(Args, Clone, Debug)]
pub struct Sha2MsgModArgs {
    /// Number of compression steps (default 19).
    #[arg(long, default_value = "19")]
    pub steps: usize,

    /// Search mode: "random" (baseline), "neutral" (neutral-bit search),
    /// "analyze" (analyze an R=18 SAT collision).
    #[arg(long, default_value = "neutral")]
    pub mode: String,

    /// Maximum outer trials.
    #[arg(long, default_value = "10000")]
    pub max_trials: u64,

    /// Maximum inner trials per neutral-bit base message.
    #[arg(long, default_value = "100000")]
    pub max_inner: u64,

    /// Time limit in seconds.
    #[arg(long, default_value = "300")]
    pub time_limit: u64,

    /// RNG seed.
    #[arg(long, default_value = "0")]
    pub seed: u64,

    /// Output JSON file.
    #[arg(long)]
    pub output: Option<PathBuf>,
}

pub fn run_cli(args: &Sha2MsgModArgs) -> Result<Value> {
    let r = args.steps;
    let time_limit = Duration::from_secs(args.time_limit);

    match args.mode.as_str() {
        "random" => {
            eprintln!("R={r} random search: max_trials={}, time_limit={}s, seed={}",
                      args.max_trials, args.time_limit, args.seed);
            match search_collision(r, args.max_trials, args.seed, time_limit)? {
                Some(result) => {
                    let v = result.to_json();
                    eprintln!("COLLISION FOUND in {} trials, {:.1}s",
                              result.trials, result.elapsed.as_secs_f64());
                    if let Some(ref path) = args.output {
                        std::fs::write(path, serde_json::to_string_pretty(&v).unwrap())
                            .map_err(|e| e.to_string())?;
                    }
                    Ok(v)
                }
                None => {
                    eprintln!("No collision found (random baseline).");
                    Ok(json!({"status": "no_collision", "r": r}))
                }
            }
        }
        "neutral" => {
            eprintln!("R={r} neutral-bit search: outer={}, inner={}, time={}s, seed={}",
                      args.max_trials, args.max_inner, args.time_limit, args.seed);

            // First, report neutral-bit statistics for a random message
            let mut rng = StdRng::seed_from_u64(args.seed);
            let mut msg: [u32; 16] = [0; 16];
            for w in &mut msg { *w = rng.r#gen(); }

            for barrier in [4, 8, 12, 15, 16, 17, 18].iter() {
                if *barrier < r {
                    let nb = find_neutral_bits(&msg, r, *barrier);
                    let count = nb.iter().filter(|n| n.barrier_step >= *barrier).count();
                    eprintln!("  Neutral bits at barrier {barrier}: {count}/512");
                }
            }

            match search_with_neutral_bits(r, args.max_trials, args.max_inner, args.seed, time_limit)? {
                Some(result) => {
                    let v = result.to_json();
                    eprintln!("COLLISION FOUND in {} trials, {:.1}s",
                              result.trials, result.elapsed.as_secs_f64());
                    if let Some(ref path) = args.output {
                        std::fs::write(path, serde_json::to_string_pretty(&v).unwrap())
                            .map_err(|e| e.to_string())?;
                    }
                    Ok(v)
                }
                None => {
                    eprintln!("No collision found.");
                    Ok(json!({"status": "timeout", "r": r}))
                }
            }
        }
        "analyze" => {
            eprintln!("Analyzing neutral-bit structure for R={r}...");
            let mut rng = StdRng::seed_from_u64(args.seed);
            let mut msg: [u32; 16] = [0; 16];
            for w in &mut msg { *w = rng.r#gen(); }
            let analysis = analyze_collision(&msg, &msg, r);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&analysis).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(analysis)
        }
        "trail-search" => {
            eprintln!("R={r} differential trail search: seed={}, time={}s",
                      args.seed, args.time_limit);
            let result = search_differential_trail(r, args.seed, time_limit)?;
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "anneal" => {
            eprintln!("R={r} simulated annealing (actual SHA-256)");
            let start = Instant::now();
            let mut rng = StdRng::seed_from_u64(args.seed);
            let mut global_best = u32::MAX;
            let mut restarts = 0u64;

            while start.elapsed() < time_limit {
                restarts += 1;
                let mut msg: [u32; 16] = [0; 16];
                for w in &mut msg { *w = rng.r#gen(); }
                let mut msg2 = msg;
                let n_dw = rng.gen_range(1..=3);
                for _ in 0..n_dw {
                    let wi = rng.gen_range(0..16);
                    msg2[wi] ^= 1u32 << rng.gen_range(0..32);
                }
                if msg == msg2 { continue; }

                let w1 = expand(&msg, r);
                let s1 = compress_words(&w1, r, IV);
                let w2 = expand(&msg2, r);
                let s2 = compress_words(&w2, r, IV);
                let mut cur_dist: u32 = (0..8).map(|i| (s1[i] ^ s2[i]).count_ones()).sum();

                // SA schedule: T starts high, drops geometrically
                let mut temp = 50.0f64;
                let cool = 0.9999;
                let mut sa_steps = 0u64;
                let sa_limit = 200_000u64;

                while sa_steps < sa_limit && start.elapsed() < time_limit {
                    // Random single-bit flip in msg2
                    let wi = rng.gen_range(0..16);
                    let bit = rng.gen_range(0..32u32);
                    msg2[wi] ^= 1 << bit;
                    if msg == msg2 { msg2[wi] ^= 1 << bit; continue; }

                    let w2t = expand(&msg2, r);
                    let s2t = compress_words(&w2t, r, IV);
                    let new_dist: u32 = (0..8).map(|i| (s1[i] ^ s2t[i]).count_ones()).sum();

                    let delta = new_dist as f64 - cur_dist as f64;
                    if delta < 0.0 || rng.gen::<f64>() < (-delta / temp).exp() {
                        cur_dist = new_dist;
                    } else {
                        msg2[wi] ^= 1 << bit; // reject: undo
                    }
                    temp *= cool;
                    sa_steps += 1;

                    if cur_dist < global_best {
                        global_best = cur_dist;
                        eprintln!("  restart {restarts}, step {sa_steps}, T={temp:.2}: dist={cur_dist}");
                    }
                    if cur_dist == 0 {
                        assert_ne!(msg, msg2);
                        eprintln!("COLLISION! restart={restarts}, sa_steps={sa_steps}");
                        return Ok(json!({"r": r, "collision": true, "restarts": restarts}));
                    }
                }
                if restarts % 100 == 0 {
                    eprintln!("  ... {restarts} restarts, global best={global_best}, {:.1}s",
                        start.elapsed().as_secs_f64());
                }
            }
            eprintln!("Done: {restarts} restarts, global best={global_best}");
            Ok(json!({"r": r, "collision": false, "best": global_best, "restarts": restarts}))
        }
        "hill-climb" => {
            eprintln!("R={r} steepest-descent hill-climb (actual SHA-256)");
            let start = Instant::now();
            let mut rng = StdRng::seed_from_u64(args.seed);
            let mut global_best_dist = u32::MAX;
            let mut restarts = 0u64;

            while start.elapsed() < time_limit {
                restarts += 1;
                // Random starting message pair with sparse diff
                let mut msg: [u32; 16] = [0; 16];
                for w in &mut msg { *w = rng.r#gen(); }
                let mut msg2 = msg;
                loop {
                    let n_dw = rng.gen_range(1..=3);
                    for _ in 0..n_dw {
                        let wi = rng.gen_range(0..16);
                        let nb = rng.gen_range(1..=2);
                        for _ in 0..nb {
                            msg2[wi] ^= 1u32 << rng.gen_range(0..32);
                        }
                    }
                    if msg != msg2 { break; }
                }

                // Evaluate initial distance
                let w1 = expand(&msg, r);
                let w2 = expand(&msg2, r);
                let s1 = compress_words(&w1, r, IV);
                let s2 = compress_words(&w2, r, IV);
                let mut best_dist: u32 = (0..8).map(|i| (s1[i] ^ s2[i]).count_ones()).sum();

                // Steepest descent: try flipping each bit in msg2
                let mut improved = true;
                let mut iters = 0u32;
                while improved && start.elapsed() < time_limit {
                    improved = false;
                    iters += 1;
                    let mut best_flip: Option<(usize, u32)> = None;
                    for wi in 0..16 {
                        for bit in 0..32u32 {
                            msg2[wi] ^= 1 << bit;
                            // Skip if msgs become identical
                            if msg == msg2 { msg2[wi] ^= 1 << bit; continue; }
                            let w2t = expand(&msg2, r);
                            let s2t = compress_words(&w2t, r, IV);
                            let d: u32 = (0..8).map(|i| (s1[i] ^ s2t[i]).count_ones()).sum();
                            if d < best_dist {
                                best_dist = d;
                                best_flip = Some((wi, bit));
                                improved = true;
                            }
                            msg2[wi] ^= 1 << bit; // undo
                        }
                    }
                    if let Some((wi, bit)) = best_flip {
                        msg2[wi] ^= 1 << bit;
                        // Reject if messages became identical
                        if msg == msg2 {
                            msg2[wi] ^= 1 << bit; // undo
                            improved = false;
                            continue;
                        }
                    }
                    if best_dist == 0 {
                        // Verify messages are actually different
                        assert_ne!(msg, msg2, "trivial collision");
                        eprintln!("COLLISION FOUND! restart={restarts}, iters={iters}");
                        return Ok(json!({
                            "r": r, "collision": true,
                            "msg1": msg.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                            "msg2": msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
                            "restarts": restarts, "iters": iters,
                        }));
                    }
                }

                if best_dist < global_best_dist {
                    global_best_dist = best_dist;
                    eprintln!("  restart {restarts}: local min dist={best_dist} in {iters} iters");
                }
                if restarts % 50 == 0 {
                    eprintln!("  ... {restarts} restarts, global best dist={global_best_dist}, {:.1}s",
                        start.elapsed().as_secs_f64());
                }
            }
            eprintln!("Done: {restarts} restarts, global best dist={global_best_dist}");
            Ok(json!({
                "r": r, "collision": false,
                "global_best_dist": global_best_dist,
                "restarts": restarts,
            }))
        }
        "eval-trails" => {
            eprintln!("R={r} systematic trail evaluation");
            let start = Instant::now();
            // Evaluate single-bit and multi-bit message diffs
            let invisible: Vec<usize> = match r {
                19 => vec![4, 5, 6, 7, 8, 12, 13],
                18 => vec![3, 4, 5, 6, 7, 8, 11, 12, 13],
                _ => (0..16).collect(),
            };
            eprintln!("  Expansion-invisible words for R={r}: {invisible:?}");

            let mut best_dist = u32::MAX;
            let mut best_conds = u32::MAX;
            let mut results = Vec::new();

            // Phase 1: single-bit diffs in invisible words
            eprintln!("\n  === Phase 1: single-bit diffs ===");
            for &w_idx in &invisible {
                for bit in 0..32 {
                    let mut dw_msg = [0u32; 16];
                    dw_msg[w_idx] = 1u32 << bit;
                    // Expand to full schedule
                    let mut dw_full: Vec<u32> = dw_msg.to_vec();
                    for t in 16..r {
                        let s0 = sigma0_xor(dw_full[t - 15]);
                        let s1 = sigma1_xor(dw_full[t - 2]);
                        dw_full.push(dw_full[t - 16] ^ s0 ^ dw_full[t - 7] ^ s1);
                    }
                    let eval = evaluate_xor_trail(&dw_full, r);
                    if eval.collision_dist < best_dist
                        || (eval.collision_dist == best_dist && eval.total_conditions < best_conds)
                    {
                        best_dist = eval.collision_dist;
                        best_conds = eval.total_conditions;
                        eprintln!(
                            "  W[{w_idx}] bit {bit}: dist={}, conds={}",
                            eval.collision_dist, eval.total_conditions
                        );
                    }
                    results.push(json!({
                        "word": w_idx,
                        "bit": bit,
                        "collision_dist": eval.collision_dist,
                        "total_conditions": eval.total_conditions,
                        "step_conditions": eval.step_conditions,
                    }));
                }
            }

            // Phase 2: two-bit diffs (pairs of invisible words)
            eprintln!("\n  === Phase 2: two-bit diffs (same word) ===");
            let mut rng = StdRng::seed_from_u64(args.seed);
            let mut phase2_trials = 0u64;
            let phase2_limit = 10000u64;
            while phase2_trials < phase2_limit && start.elapsed() < time_limit {
                let w_idx = invisible[rng.gen_range(0..invisible.len())];
                let b1 = rng.gen_range(0..32u32);
                let b2 = rng.gen_range(0..32u32);
                if b1 == b2 { continue; }
                let mut dw_msg = [0u32; 16];
                dw_msg[w_idx] = (1u32 << b1) ^ (1u32 << b2);
                let mut dw_full: Vec<u32> = dw_msg.to_vec();
                for t in 16..r {
                    let s0 = sigma0_xor(dw_full[t - 15]);
                    let s1 = sigma1_xor(dw_full[t - 2]);
                    dw_full.push(dw_full[t - 16] ^ s0 ^ dw_full[t - 7] ^ s1);
                }
                let eval = evaluate_xor_trail(&dw_full, r);
                if eval.collision_dist < best_dist
                    || (eval.collision_dist == best_dist && eval.total_conditions < best_conds)
                {
                    best_dist = eval.collision_dist;
                    best_conds = eval.total_conditions;
                    eprintln!(
                        "  W[{w_idx}] bits {b1},{b2}: dist={}, conds={}",
                        eval.collision_dist, eval.total_conditions
                    );
                }
                phase2_trials += 1;
            }

            // Phase 3: multi-word diffs
            eprintln!("\n  === Phase 3: random multi-word diffs ===");
            let mut phase3_trials = 0u64;
            while start.elapsed() < time_limit {
                let n_words = rng.gen_range(2..=4);
                let mut dw_msg = [0u32; 16];
                for _ in 0..n_words {
                    let w_idx = invisible[rng.gen_range(0..invisible.len())];
                    let n_bits = rng.gen_range(1..=2u32);
                    for _ in 0..n_bits {
                        dw_msg[w_idx] ^= 1u32 << rng.gen_range(0..32);
                    }
                }
                if dw_msg.iter().all(|&w| w == 0) { continue; }

                let mut dw_full: Vec<u32> = dw_msg.to_vec();
                for t in 16..r {
                    let s0 = sigma0_xor(dw_full[t - 15]);
                    let s1 = sigma1_xor(dw_full[t - 2]);
                    dw_full.push(dw_full[t - 16] ^ s0 ^ dw_full[t - 7] ^ s1);
                }
                let eval = evaluate_xor_trail(&dw_full, r);
                if eval.collision_dist < best_dist
                    || (eval.collision_dist == best_dist && eval.total_conditions < best_conds)
                {
                    best_dist = eval.collision_dist;
                    best_conds = eval.total_conditions;
                    let active: Vec<usize> = (0..16).filter(|&i| dw_msg[i] != 0).collect();
                    eprintln!(
                        "  multi-word {active:?}: dist={}, conds={}",
                        eval.collision_dist, eval.total_conditions
                    );
                }
                phase3_trials += 1;
                if phase3_trials % 1000000 == 0 {
                    eprintln!(
                        "  ... {phase3_trials} multi-word trials, best dist={best_dist}, conds={best_conds}"
                    );
                }
            }

            eprintln!("\nBest: dist={best_dist}, conds={best_conds}");

            let result = json!({
                "r": r,
                "best_collision_dist": best_dist,
                "best_conditions": best_conds,
                "invisible_words": invisible,
                "single_bit_results": results.len(),
            });
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(
                    &json!({"summary": result, "details": results})).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "verify-collision" => {
            // Verify a known collision pair and show per-step XOR diffs
            let iv_spec = std::env::var("COLLISION_IV").unwrap_or_default();
            let m1_spec = std::env::var("COLLISION_M1").unwrap_or_default();
            let m2_spec = std::env::var("COLLISION_M2").unwrap_or_default();
            if iv_spec.is_empty() || m1_spec.is_empty() || m2_spec.is_empty() {
                return Err("set COLLISION_IV, COLLISION_M1, COLLISION_M2 as comma-separated hex words".into());
            }
            let parse_words = |s: &str| -> std::result::Result<Vec<u32>, String> {
                s.split(',').map(|w| {
                    let w = w.trim().trim_start_matches("0x");
                    u32::from_str_radix(w, 16).map_err(|e| format!("bad hex: {e}"))
                }).collect()
            };
            let iv_words = parse_words(&iv_spec)?;
            let m1_words = parse_words(&m1_spec)?;
            let m2_words = parse_words(&m2_spec)?;
            if iv_words.len() != 8 { return Err(format!("IV needs 8 words, got {}", iv_words.len())); }
            if m1_words.len() != 16 { return Err(format!("M1 needs 16 words, got {}", m1_words.len())); }
            if m2_words.len() != 16 { return Err(format!("M2 needs 16 words, got {}", m2_words.len())); }
            let iv: [u32; 8] = iv_words.try_into().unwrap();
            let m1: [u32; 16] = m1_words.try_into().unwrap();
            let m2: [u32; 16] = m2_words.try_into().unwrap();

            // Expand and compress step by step
            let w1 = expand(&m1, r);
            let w2 = expand(&m2, r);

            eprintln!("R={r} verify-collision: IV={}", iv.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>().join(","));
            eprintln!("Message XOR diffs:");
            for i in 0..r {
                let xd = w1[i] ^ w2[i];
                if xd != 0 {
                    eprintln!("  W[{i}] XOR diff = {xd:#010x} (hw={})", xd.count_ones());
                }
            }

            let mut first_zero_run = None;

            // Use compress_words for each prefix length
            let mut results = Vec::new();
            for t in 1..=r {
                let s1 = compress_words(&w1, t, iv);
                let s2 = compress_words(&w2, t, iv);
                let mut xor_state = [0u32; 8];
                let mut total_hw = 0u32;
                for i in 0..8 {
                    xor_state[i] = s1[i] ^ s2[i];
                    total_hw += xor_state[i].count_ones();
                }
                let da_hw: u32 = (0..4).map(|i| xor_state[i].count_ones()).sum();
                let de_hw: u32 = (4..8).map(|i| xor_state[i].count_ones()).sum();
                results.push(json!({
                    "step": t,
                    "da_hw": da_hw,
                    "de_hw": de_hw,
                    "total_hw": total_hw,
                    "da_xor": (0..4).map(|i| format!("{:08x}", xor_state[i])).collect::<Vec<_>>(),
                    "de_xor": (4..8).map(|i| format!("{:08x}", xor_state[i])).collect::<Vec<_>>(),
                }));
                if total_hw == 0 && first_zero_run.is_none() {
                    first_zero_run = Some(t);
                }
                eprintln!("  step {t:2}: Δa_hw={da_hw:3}, Δe_hw={de_hw:3}, total={total_hw:3}{}",
                    if total_hw == 0 { " ← ZERO" } else { "" });
            }

            Ok(json!({
                "r": r,
                "first_zero_step": first_zero_run,
                "steps": results,
            }))
        }
        "trail-collision" => {
            // Known trails from the literature:
            // Mendel 27-step: "8:0x01980300,9:0x00503000,11:0x01980100"
            // Mendel 38-step: "1:0x00001ffc,5:0x00ff8000,14:0x3e661ec0,15:0x00000004"
            let diff_spec = std::env::var("TRAIL_DIFF")
                .unwrap_or_else(|_| "8:0x01980300,9:0x00503000,11:0x01980100".to_string());
            let dw = parse_xor_diff_spec(&diff_spec)
                .map_err(|e| format!("bad TRAIL_DIFF: {e}"))?;
            eprintln!("R={r} trail-collision search: diff={diff_spec}");
            eprintln!("  head XOR diffs:");
            for (i, &d) in dw.iter().enumerate() {
                if d != 0 {
                    eprintln!("    W[{i}] = {d:#010x} (hw={})", d.count_ones());
                }
            }
            let result = search_trail_collision(r, &dw, args.max_trials, args.seed, time_limit);
            eprintln!("  best_dist={}, mean={:.1}, trials={}",
                      result["best_dist"], result["mean_dist"].as_f64().unwrap_or(0.0),
                      result["trials"]);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "greedy-mod" => {
            let diff_spec = std::env::var("TRAIL_DIFF")
                .unwrap_or_else(|_| "8:0x80000000".to_string());
            let dw = parse_xor_diff_spec(&diff_spec)
                .map_err(|e| format!("bad TRAIL_DIFF: {e}"))?;
            eprintln!("R={r} greedy message modification: diff={diff_spec}");
            eprintln!("  head XOR diffs:");
            for (i, &d) in dw.iter().enumerate() {
                if d != 0 {
                    eprintln!("    W[{i}] = {d:#010x} (hw={})", d.count_ones());
                }
            }
            let result = greedy_msg_mod_search(r, &dw, args.max_trials, args.seed, time_limit);
            eprintln!("  best_dist={}, trials={}, time={:.1}s",
                      result["best_dist"], result["trials"], result["time_s"].as_f64().unwrap_or(0.0));
            if let Some(steps) = result["best_per_step_dists"].as_array() {
                let dists: Vec<String> = steps.iter().map(|v| format!("{}", v.as_u64().unwrap_or(0))).collect();
                eprintln!("  per-step: [{}]", dists.join(", "));
            }
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "enhanced-mod" => {
            let diff_spec = std::env::var("TRAIL_DIFF")
                .unwrap_or_else(|_| "8:0x80000000".to_string());
            let dw = parse_xor_diff_spec(&diff_spec)
                .map_err(|e| format!("bad TRAIL_DIFF: {e}"))?;
            let cands = std::env::var("CANDIDATES")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(100usize);
            eprintln!("R={r} enhanced message modification: diff={diff_spec}, cands={cands}");
            let result = enhanced_msg_mod_search(r, &dw, args.max_trials, cands, args.seed, time_limit);
            eprintln!("  best_dist={}, trials={}, time={:.1}s",
                      result["best_dist"], result["trials"], result["time_s"].as_f64().unwrap_or(0.0));
            if let Some(steps) = result["best_per_step_dists"].as_array() {
                let dists: Vec<String> = steps.iter().map(|v| format!("{}", v.as_u64().unwrap_or(0))).collect();
                eprintln!("  per-step: [{}]", dists.join(", "));
            }
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "mc-trail" => {
            // Monte Carlo additive trail evaluator for R=19.
            // Systematically searches over additive diff patterns in expansion-invisible words.
            let samples = std::env::var("SAMPLES")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(5000usize);
            eprintln!("R={r} Monte Carlo additive trail search, samples/candidate={samples}");
            let result = mc_additive_trail_search(r, samples, args.seed, time_limit);
            eprintln!("  best dist={}", result["best_mean_dist"]);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "targeted-expcancel" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(10_000_000u64);
            eprintln!("R={r} Targeted expansion cancellation, max {max_trials} trials");
            let result = targeted_expcancel_search(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "expaware-greedy" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(10_000_000u64);
            eprintln!("R={r} Expansion-aware greedy search, max {max_trials} trials");
            let result = expaware_greedy_search(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "multiword-additive" => {
            let max_restarts = std::env::var("RESTARTS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(500u64);
            eprintln!("R={r} Multi-word additive differential search, max {max_restarts} restarts");
            let result = multiword_additive_search(r, max_restarts, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "additive-greedy" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(1_000_000u64);
            eprintln!("R={r} Additive-difference greedy search, max {max_trials} trials");
            let result = additive_greedy_search(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "ga-inject" => {
            let max_gens = std::env::var("GENS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(500u64);
            eprintln!("R={r} Genetic algorithm injection pattern search, max {max_gens} generations");
            let result = genetic_injection_search(r, max_gens, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "bnb-correct" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(100_000u64);
            eprintln!("R={r} Branch-and-bound exhaustive correction, max {max_trials} msgs");
            let result = bnb_correction_search(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "local-collision" => {
            let samples = std::env::var("SAMPLES")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(2000usize);
            eprintln!("R={r} linearized local collision search, samples={samples}");
            let result = local_collision_search(r, samples, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "refined-greedy" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(10_000_000u64);
            eprintln!("R={r} Refined greedy search (greedy + hill-climb), max {max_trials} trials");
            let result = refined_greedy_search(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "constrained-greedy" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(5_000_000u64);
            eprintln!("R={r} Constrained greedy (expansion-invisible only), max {max_trials} trials");
            let result = constrained_greedy_search(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "exp-aware" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(5_000_000u64);
            eprintln!("R={r} Expansion-aware search, max {max_trials} trials");
            let result = expansion_aware_search(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "greedy-diff" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(1_000_000u64);
            eprintln!("R={r} Greedy diff search, max {max_trials} trials");
            let result = greedy_diff_search(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "parametric-greedy" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(5_120_000u64);
            eprintln!("R={r} Parametric greedy search (all 512 step×bit pairs), max {max_trials} trials");
            let result = parametric_greedy_search(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "twoword-inject" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(10_000_000u64);
            eprintln!("R={r} Two-word injection with expansion cancellation, max {max_trials} trials");
            let result = twoword_inject_greedy(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "targeted-cancel" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(100_000_000u64);
            eprintln!("R={r} Targeted expansion cancellation, max {max_trials} trials");
            let result = targeted_cancel_search(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "greedy-anneal" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(100_000u64);
            eprintln!("R={r} Greedy + SA correction refinement, max {max_trials} greedy starts");
            let result = anneal_correction_search(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "hillclimb" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(1_000_000u64);
            eprintln!("R={r} Hill-climbing correction refinement, max {max_trials} greedy starts");
            let result = hillclimb_correction_search(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "exhaustive-inject" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(100_000u64);
            eprintln!("R={r} Exhaustive injection greedy (512 options per msg), max {max_trials} msgs");
            let result = exhaustive_inject_greedy(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "cascade-greedy" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(10_000_000u64);
            eprintln!("R={r} Cascade cancellation greedy (σ₀-chain at steps 0-3), max {max_trials} trials");
            let result = cascade_greedy_search(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "bmm-search" => {
            let inject_step = std::env::var("INJECT_STEP")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(12usize);
            let inject_bit = std::env::var("INJECT_BIT")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(31u32);
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(1_000_000u64);
            eprintln!("R={r} BMM collision search: inject W[{inject_step}] bit {inject_bit}, max {max_trials} trials");
            let result = bmm_collision_search(r, inject_step, inject_bit, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "trail-analyze" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(10_000u64);
            eprintln!("R={r} Differential trail analysis of greedy solutions");
            // Find a good greedy solution first, then analyze its trail
            let mut rng = StdRng::seed_from_u64(args.seed);
            let mut best_dist = u32::MAX;
            let mut best_msg1 = [0u32; 16];
            let mut best_msg2 = [0u32; 16];
            for _ in 0..max_trials {
                let mut msg1 = [0u32; 16];
                for w in &mut msg1 { *w = rng.r#gen(); }
                let mut msg2 = msg1;
                msg2[3] ^= 1;
                // Quick greedy
                let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
                let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
                let mut a2 = a1; let mut e2 = e1;
                for t in 0..16.min(r) {
                    let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);
                    if t != 3 && !(a1 == a2 && e1 == e2) {
                        let mut bw = msg1[t]; let mut bhw = u32::MAX;
                        { let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                          let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                          if hw < bhw { bhw = hw; bw = msg1[t]; } }
                        { let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                          let de = e2n_unc.wrapping_sub(e1n);
                          let w2 = msg1[t].wrapping_sub(de);
                          let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                          let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                          if hw < bhw { bhw = hw; bw = w2; } }
                        { let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                          let da = a2n_unc.wrapping_sub(a1n);
                          let w2 = msg1[t].wrapping_sub(da);
                          let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                          let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                          if hw < bhw { bhw = hw; bw = w2; } }
                        msg2[t] = bw;
                    }
                    let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
                    a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
                    a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
                }
                let dist = collision_dist_r(r, &msg1, &msg2);
                if dist < best_dist { best_dist = dist; best_msg1 = msg1; best_msg2 = msg2; }
                if dist == 0 { break; }
            }
            let result = analyze_greedy_trail(r, &best_msg1, &best_msg2);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "step4-inject" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(1_000_000u64);
            eprintln!("R={r} Step-4 injection search, max {max_trials} trials");
            let result = step4_inject_search(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "cond-expand" => {
            let n_coll = std::env::var("NCOLL")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(10_000u64);
            eprintln!("R={r} Conditional expansion analysis: collecting {n_coll} R=18 collisions");
            let result = conditional_expansion_analysis(n_coll, args.seed);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "additive-trail" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(100_000u64);
            eprintln!("R={r} Additive differential trail analysis, {max_trials} samples");
            let result = additive_trail_analysis(r, max_trials, args.seed);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "late-inject" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(500_000u64);
            eprintln!("R={r} Late-inject search (step 3 + step 14), max {max_trials} trials");
            let result = late_inject_search(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "exp-guided" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(1_000_000u64);
            eprintln!("R={r} Expansion-guided differential search, max {max_trials} trials");
            let result = expansion_guided_search(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "multi-inject" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(10_000_000u64);
            eprintln!("R={r} Multi-inject greedy+SA, max {max_trials} trials");
            let result = multi_inject_search(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "backward" => {
            eprintln!("R={r} backward condition analysis");
            let result = backward_condition_analysis(r);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            // Print summary
            let steps = result["steps"].as_array().unwrap();
            for s in steps {
                let t = s["step"].as_u64().unwrap();
                let ch = if s["ch_free"].as_bool() == Some(true) { "FREE" } else { "COND" };
                let maj = if s["maj_free"].as_bool() == Some(true) { "FREE" } else { "COND" };
                let dw = if s["dw_must_be_zero"].as_bool() == Some(true) {
                    "ΔW=0"
                } else if s["dw_determined"].as_bool() == Some(true) {
                    "ΔW=det"
                } else {
                    "ΔW=?"
                };
                eprintln!("  step {t:2}: Ch={ch}, Maj={maj}, {dw}");
            }
            Ok(result)
        }
        "multiword-trail" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(100_000u64);
            eprintln!("R={r} multi-word differential trail search, max {max_trials} trials");
            let result = multiword_trail_search(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "expcancel-inject" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(100_000u64);
            eprintln!("R={r} expansion-cancel dual injection, max {max_trials} trials");
            let result = expcancel_dual_inject(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "bmm-realize" => {
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(1_000_000u64);
            eprintln!("R={r} basic message modification trail realization, max {max_trials} trials");
            let result = bmm_trail_realize(r, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "fcoll-search" => {
            let max_delta = std::env::var("MAX_DELTA")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(10u32);
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(1_000_000u64);
            eprintln!("R={r} f-collision search: δ=1..{max_delta}, {max_trials} BMM trials per pair");
            let result = fcoll_search(r, max_delta, max_trials, args.seed, time_limit);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "fcoll-pipeline" => {
            let x_base = u32::from_str_radix(
                &std::env::var("FCOLL_X").unwrap_or_else(|_| "6876990f".into())
                    .trim_start_matches("0x"), 16)
                .expect("FCOLL_X must be hex u32");
            let y_base = u32::from_str_radix(
                &std::env::var("FCOLL_Y").unwrap_or_else(|_| "6876e100".into())
                    .trim_start_matches("0x"), 16)
                .expect("FCOLL_Y must be hex u32");
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(100_000_000u64);
            eprintln!("R={r} f-collision pipeline test, {max_trials} trials");
            let result = fcoll_pipeline(r, x_base, y_base, max_trials, args.seed);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "fcoll-dual" => {
            let x_base = u32::from_str_radix(
                &std::env::var("FCOLL_X").unwrap_or_else(|_| "6876990f".into())
                    .trim_start_matches("0x"), 16)
                .expect("FCOLL_X must be hex u32");
            let y_base = u32::from_str_radix(
                &std::env::var("FCOLL_Y").unwrap_or_else(|_| "6876e100".into())
                    .trim_start_matches("0x"), 16)
                .expect("FCOLL_Y must be hex u32");
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(10_000_000u64);
            eprintln!("R={r} DUAL f-collision pipeline test, {max_trials} trials");
            let result = fcoll_dual_pipeline(r, x_base, y_base, max_trials, args.seed);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "fcoll-birthday" => {
            let n_samples = std::env::var("SAMPLES")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(67_108_864u64); // 2^26
            eprintln!("R={r} f-collision birthday search with {n_samples} samples");
            let result = fcoll_birthday(n_samples, args.seed);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        "fcoll-r20" => {
            let x_base = u32::from_str_radix(
                &std::env::var("FCOLL_X").unwrap_or_else(|_| "6876990f".into())
                    .trim_start_matches("0x"), 16)
                .expect("FCOLL_X must be hex u32");
            let y_base = u32::from_str_radix(
                &std::env::var("FCOLL_Y").unwrap_or_else(|_| "6876e100".into())
                    .trim_start_matches("0x"), 16)
                .expect("FCOLL_Y must be hex u32");
            let max_trials = std::env::var("TRIALS")
                .ok().and_then(|s| s.parse().ok()).unwrap_or(10_000_000u64);
            eprintln!("R=20 f-collision pipeline with Δmsg[4]=-δ constraint, {max_trials} trials");
            let result = fcoll_r20(x_base, y_base, max_trials, args.seed);
            if let Some(ref path) = args.output {
                std::fs::write(path, serde_json::to_string_pretty(&result).unwrap())
                    .map_err(|e| e.to_string())?;
            }
            Ok(result)
        }
        other => Err(format!("unknown mode: {other}")),
    }
}

/// Multi-word differential trail search: enumerate small multi-word XOR
/// differences on expansion-invisible words and measure R=19 collision distance.
///
/// Instead of single-word injection + greedy correction, try DESIGNED multi-word
/// patterns. Each pattern specifies which words have nonzero XOR diffs, and uses
/// greedy correction ONLY on the remaining expansion-invisible words.
fn multiword_trail_search(r: usize, max_trials: u64, seed: u64, time_limit: Duration) -> Value {
    let start = std::time::Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);

    // Expansion-invisible words for R=19: words that don't appear in W[16]-W[18]
    let exp_invisible: Vec<usize> = vec![4, 5, 6, 7, 8, 12, 13];
    // Expansion-visible words (excluding injection word 3)
    let exp_visible: Vec<usize> = vec![0, 1, 2, 9, 10, 11, 14, 15];

    // Strategy: try many 1-bit XOR patterns on 1-3 of the exp-invisible words.
    // For each pattern, run the greedy correction on the remaining invisible words.
    // The expansion-visible words are NEVER modified (keep ΔW[16..18] clean).
    //
    // With all diffs on exp-invisible words AND ΔW[3]=1 (the injection):
    // ΔW[16] = σ₁(0) + 0 + σ₀(0) + 0 = 0
    // ΔW[17] = σ₁(0) + 0 + σ₀(0) + 0 = 0
    // ΔW[18] = σ₁(0) + 0 + σ₀(ΔW[3]) + 0 = σ₀(1) = 0x02004000 (XOR)
    // But wait: we still have ΔW[3] in the expansion! σ₀(ΔW[3]) is nonzero.
    //
    // For truly clean expansion, we need ΔW[3] = 0 too. That means no injection
    // at step 3. We inject on ONLY expansion-invisible words.
    //
    // If we inject at step 4 (exp-invisible): ΔW[16..18] = 0.
    // If we inject at steps 4 AND 5: ΔW[16..18] = 0.
    // Key: use multiple exp-invisible injection points + correction on remaining.

    struct Pattern {
        inject_words: Vec<usize>,   // words with ΔW = 1 (1-bit XOR)
        correct_words: Vec<usize>,  // words available for greedy correction
    }

    // Generate candidate patterns: 1, 2, or 3 injection words from exp_invisible
    let mut patterns = Vec::new();
    // Single-word injections
    for &w in &exp_invisible {
        let correct: Vec<usize> = exp_invisible.iter().filter(|&&x| x != w).copied().collect();
        patterns.push(Pattern { inject_words: vec![w], correct_words: correct });
    }
    // Two-word injections (all pairs)
    for i in 0..exp_invisible.len() {
        for j in (i+1)..exp_invisible.len() {
            let w1 = exp_invisible[i];
            let w2 = exp_invisible[j];
            let correct: Vec<usize> = exp_invisible.iter()
                .filter(|&&x| x != w1 && x != w2).copied().collect();
            patterns.push(Pattern { inject_words: vec![w1, w2], correct_words: correct });
        }
    }
    // Three-word injections (all triples)
    for i in 0..exp_invisible.len() {
        for j in (i+1)..exp_invisible.len() {
            for k in (j+1)..exp_invisible.len() {
                let w1 = exp_invisible[i];
                let w2 = exp_invisible[j];
                let w3 = exp_invisible[k];
                let correct: Vec<usize> = exp_invisible.iter()
                    .filter(|&&x| x != w1 && x != w2 && x != w3).copied().collect();
                patterns.push(Pattern { inject_words: vec![w1, w2, w3], correct_words: correct });
            }
        }
    }

    let trials_per_pattern = (max_trials / patterns.len() as u64).max(100);
    eprintln!("{} patterns, {} trials each", patterns.len(), trials_per_pattern);

    let mut results = Vec::new();

    for (pidx, pat) in patterns.iter().enumerate() {
        if start.elapsed() > time_limit { break; }

        let mut best_dist = u32::MAX;
        let mut collision_count = 0u64;
        let mut dist_sum = 0u64;

        for _trial in 0..trials_per_pattern {
            let mut msg1 = [0u32; 16];
            for w in &mut msg1 { *w = rng.r#gen(); }
            let mut msg2 = msg1;

            // Apply injections
            for &w in &pat.inject_words {
                msg2[w] ^= 1;
            }

            // Forward propagation with greedy correction
            let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
            let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
            let mut a2 = a1; let mut e2 = e1;

            for t in 0..16.min(r) {
                let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);

                // Can correct if: not an injection word, state differs, is a correct word
                let can_correct = pat.correct_words.contains(&t) && (a1 != a2 || e1 != e2);
                if can_correct {
                    // 3-way correction: same word, zero-Δe, zero-Δa
                    let mut bw = msg1[t]; let mut bhw = u32::MAX;
                    { let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                      let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                      if hw < bhw { bhw = hw; bw = msg1[t]; } }
                    { let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                      let de = e2n_unc.wrapping_sub(e1n);
                      let w2 = msg1[t].wrapping_sub(de);
                      let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                      let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                      if hw < bhw { bhw = hw; bw = w2; } }
                    { let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                      let da = a2n_unc.wrapping_sub(a1n);
                      let w2 = msg1[t].wrapping_sub(da);
                      let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                      let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                      if hw < bhw { bhw = hw; bw = w2; } }
                    msg2[t] = bw;
                }

                let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
                a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
                a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
            }

            let dist = collision_dist_r(r, &msg1, &msg2);
            if dist < best_dist { best_dist = dist; }
            if dist == 0 { collision_count += 1; }
            dist_sum += dist as u64;
        }

        let mean_dist = dist_sum as f64 / trials_per_pattern as f64;
        let inject_str: Vec<String> = pat.inject_words.iter().map(|w| format!("{w}")).collect();
        let correct_str: Vec<String> = pat.correct_words.iter().map(|w| format!("{w}")).collect();

        if pidx < 10 || best_dist < 10 {
            eprintln!("  pattern {:2}: inject=[{}] correct=[{}] best_dist={} mean={:.1}",
                pidx, inject_str.join(","), correct_str.join(","), best_dist, mean_dist);
        }

        results.push(json!({
            "inject_words": pat.inject_words,
            "correct_words": pat.correct_words,
            "best_dist": best_dist,
            "mean_dist": mean_dist,
            "collisions": collision_count,
            "trials": trials_per_pattern,
        }));
    }

    // Sort by best_dist
    results.sort_by(|a, b| {
        let da = a["best_dist"].as_u64().unwrap();
        let db = b["best_dist"].as_u64().unwrap();
        da.cmp(&db)
    });

    eprintln!("\nTop 10 patterns by best_dist:");
    for (i, r_val) in results.iter().take(10).enumerate() {
        eprintln!("  {}: inject={} correct={} dist={} mean={:.1}",
            i, r_val["inject_words"], r_val["correct_words"],
            r_val["best_dist"], r_val["mean_dist"].as_f64().unwrap());
    }

    json!({
        "mode": "multiword-trail",
        "r": r,
        "expansion_invisible": exp_invisible,
        "n_patterns": patterns.len(),
        "trials_per_pattern": trials_per_pattern,
        "top_patterns": results.iter().take(20).collect::<Vec<_>>(),
        "best_dist_overall": results.first().map(|r| r["best_dist"].clone()).unwrap_or(json!(null)),
    })
}

/// Basic Message Modification trail realization for R=19.
///
/// Instead of greedy per-step correction (which can only control one register),
/// BMM forces BOTH a and e to their target values at each step by computing
/// the exact message word needed.
///
/// Trail design: inject at step 3 (ΔW[3]=1), then use BMM to force state
/// to follow a "zeroing" trail: Δa[t]=0, Δe[t]=0 for all t from 4 onward.
///
/// The challenge: with BMM, the message diffs at steps 4-15 are determined by
/// the trail targets, and these diffs propagate through the expansion at steps
/// 16-18. The expansion diffs may be nonzero, creating state damage at steps
/// 16-18 that BMM can't fix (since W[16+] are expansion words).
///
/// This function measures the actual R=19 collision distance achieved by BMM
/// with different trail strategies, characterizing whether BMM can break the
/// dist=6 barrier of the greedy approach.
fn bmm_trail_realize(r: usize, max_trials: u64, seed: u64, time_limit: Duration) -> Value {
    let start = std::time::Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut best_dist = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut dist_hist = std::collections::HashMap::<u32, u64>::new();
    let mut collision_count = 0u64;

    // Expansion diff statistics
    let mut exp_hw_hist = [0u64; 33]; // hw of expansion XOR diffs

    let strategy = std::env::var("BMM_TARGET").unwrap_or_else(|_| "a".to_string());
    let inject_step: usize = std::env::var("INJECT_STEP")
        .ok().and_then(|s| s.parse().ok()).unwrap_or(3);
    let inject_diff: u32 = std::env::var("INJECT_DIFF")
        .ok().and_then(|s| u32::from_str_radix(s.trim_start_matches("0x"), 16).ok()).unwrap_or(1);
    let bmm_start = inject_step + 1;

    for trial in 0..max_trials {
        if trial % 100_000 == 0 && trial > 0 && start.elapsed() > time_limit { break; }

        // 1. Random message
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = msg1;

        // 2. Injection
        msg2[inject_step] ^= inject_diff;

        // 3. Forward compute msg1's state
        let mut a1_hist = vec![[0u32; 4]; r + 1]; // a[t], a[t-1], a[t-2], a[t-3]
        let mut e1_hist = vec![[0u32; 4]; r + 1];
        a1_hist[0] = [IV[0], IV[1], IV[2], IV[3]];
        e1_hist[0] = [IV[4], IV[5], IV[6], IV[7]];

        for t in 0..r.min(16) {
            let (a1n, e1n) = sha256_one_step(t, a1_hist[t], e1_hist[t], msg1[t]);
            a1_hist[t + 1] = [a1n, a1_hist[t][0], a1_hist[t][1], a1_hist[t][2]];
            e1_hist[t + 1] = [e1n, e1_hist[t][0], e1_hist[t][1], e1_hist[t][2]];
        }

        // 4. BMM for msg2: force state2 to match state1 from inject_step+1 onward
        let mut a2_hist = vec![[0u32; 4]; r + 1];
        let mut e2_hist = vec![[0u32; 4]; r + 1];
        a2_hist[0] = a1_hist[0];
        e2_hist[0] = e1_hist[0];

        // Forward compute msg2 through steps 0..inject_step (inclusive)
        for t in 0..bmm_start.min(r.min(16)) {
            let (a2n, e2n) = sha256_one_step(t, a2_hist[t], e2_hist[t], msg2[t]);
            a2_hist[t + 1] = [a2n, a2_hist[t][0], a2_hist[t][1], a2_hist[t][2]];
            e2_hist[t + 1] = [e2n, e2_hist[t][0], e2_hist[t][1], e2_hist[t][2]];
        }

        // Steps bmm_start-15: BMM with configurable target strategy per step
        // If CONSTRAINED=1, only correct at expansion-invisible steps {4,5,6,7,8,12,13}
        let constrained = std::env::var("CONSTRAINED").ok().map(|s| s == "1").unwrap_or(false);
        let exp_invisible_set: std::collections::HashSet<usize> = [4,5,6,7,8,12,13].iter().copied().collect();

        for t in bmm_start..16.min(r) {
            // If constrained mode and step is expansion-visible, keep msg2[t] = msg1[t]
            if constrained && !exp_invisible_set.contains(&t) {
                // Don't modify msg2[t], just forward compute
                let (a2n, e2n) = sha256_one_step(t, a2_hist[t], e2_hist[t], msg2[t]);
                a2_hist[t + 1] = [a2n, a2_hist[t][0], a2_hist[t][1], a2_hist[t][2]];
                e2_hist[t + 1] = [e2n, e2_hist[t][0], e2_hist[t][1], e2_hist[t][2]];
                continue;
            }

            let target_a1 = a1_hist[t + 1][0]; // a1 output at step t
            let target_e1 = e1_hist[t + 1][0]; // e1 output at step t

            let w2 = match strategy.as_str() {
                "a" => {
                    compute_free_message_word(t, target_a1, a2_hist[t], e2_hist[t])
                }
                "e" => {
                    // Target: e2[t] = e1[t]. e_new = d + T1.
                    // d = a2[t][3] (the 4th a register = a[t-4])
                    // T1 = target_e - d
                    let d2 = a2_hist[t][3]; // a2[t-4]
                    let t1_needed = target_e1.wrapping_sub(d2);
                    // T1 = h + Σ₁(e) + Ch(e,f,g) + K[t] + W[t]
                    // W[t] = T1 - h - Σ₁ - Ch - K[t]
                    let sigma1 = e2_hist[t][0].rotate_right(6) ^ e2_hist[t][0].rotate_right(11) ^ e2_hist[t][0].rotate_right(25);
                    let ch = (e2_hist[t][0] & e2_hist[t][1]) ^ (!e2_hist[t][0] & e2_hist[t][2]);
                    let h_val = e2_hist[t][3];
                    t1_needed
                        .wrapping_sub(h_val)
                        .wrapping_sub(sigma1)
                        .wrapping_sub(ch)
                        .wrapping_sub(K[t])
                }
                "min-hw" | "both" | _ => {
                    // Try both targets and pick the one with smaller total state hw
                    let w_a = compute_free_message_word(t, target_a1, a2_hist[t], e2_hist[t]);
                    let (a_a, e_a) = sha256_one_step(t, a2_hist[t], e2_hist[t], w_a);
                    let hw_a = (a_a ^ target_a1).count_ones() + (e_a ^ target_e1).count_ones();

                    let d2 = a2_hist[t][3];
                    let t1_needed = target_e1.wrapping_sub(d2);
                    let sigma1 = e2_hist[t][0].rotate_right(6) ^ e2_hist[t][0].rotate_right(11) ^ e2_hist[t][0].rotate_right(25);
                    let ch = (e2_hist[t][0] & e2_hist[t][1]) ^ (!e2_hist[t][0] & e2_hist[t][2]);
                    let h_val = e2_hist[t][3];
                    let w_e = t1_needed
                        .wrapping_sub(h_val)
                        .wrapping_sub(sigma1)
                        .wrapping_sub(ch)
                        .wrapping_sub(K[t]);
                    let (a_e, e_e) = sha256_one_step(t, a2_hist[t], e2_hist[t], w_e);
                    let hw_e = (a_e ^ target_a1).count_ones() + (e_e ^ target_e1).count_ones();

                    if hw_a <= hw_e { w_a } else { w_e }
                }
            };

            msg2[t] = w2;
            let (a2n, e2n) = sha256_one_step(t, a2_hist[t], e2_hist[t], w2);
            a2_hist[t + 1] = [a2n, a2_hist[t][0], a2_hist[t][1], a2_hist[t][2]];
            e2_hist[t + 1] = [e2n, e2_hist[t][0], e2_hist[t][1], e2_hist[t][2]];
        }

        // 5. Measure the expansion diffs and R=19 collision distance
        let dist = collision_dist_r(r, &msg1, &msg2);
        *dist_hist.entry(dist).or_insert(0) += 1;

        // Track expansion diffs
        let w1 = expand(&msg1, r.max(19));
        let w2_exp = expand(&msg2, r.max(19));
        for t in 16..19 {
            let hw = (w1[t] ^ w2_exp[t]).count_ones();
            if (hw as usize) < exp_hw_hist.len() {
                exp_hw_hist[hw as usize] += 1;
            }
        }

        if dist < best_dist {
            best_dist = dist;
            best_msg1 = msg1;
            best_msg2 = msg2;
            if trial < 1000 || dist < 6 {
                eprintln!("  trial {trial}: new best dist={dist}");
            }
        }
        if dist == 0 {
            collision_count += 1;
            eprintln!("*** R={r} BMM COLLISION at trial {trial} ***");
        }
    }

    // Verify expansion and state for best solution
    let w1 = expand(&best_msg1, r.max(19));
    let w2_exp = expand(&best_msg2, r.max(19));
    let mut exp_diffs = Vec::new();
    for t in 16..r.max(19) {
        let dw_xor = w1[t] ^ w2_exp[t];
        let dw_add = w2_exp[t].wrapping_sub(w1[t]);
        exp_diffs.push(json!({
            "step": t,
            "dw_xor": format!("{dw_xor:08x}"),
            "dw_add": format!("{dw_add:08x}"),
            "xor_hw": dw_xor.count_ones(),
        }));
    }

    // State diffs per step for best solution
    let st1 = compress_words(&w1, r, IV);
    let st2 = compress_words(&w2_exp, r, IV);
    let mut msg_diffs = Vec::new();
    for t in 0..16 {
        let dm = best_msg1[t] ^ best_msg2[t];
        if dm != 0 {
            msg_diffs.push(json!({"step": t, "dm_xor_hw": dm.count_ones()}));
        }
    }

    // Compute per-step e diffs to see if BMM achieved zero total diff
    let mut a2_check = [IV[0], IV[1], IV[2], IV[3]];
    let mut e2_check = [IV[4], IV[5], IV[6], IV[7]];
    let mut a1_check = a2_check;
    let mut e1_check = e2_check;
    let mut step_diffs = Vec::new();
    for t in 0..r.min(16) {
        let (a1n, e1n) = sha256_one_step(t, a1_check, e1_check, best_msg1[t]);
        let (a2n, e2n) = sha256_one_step(t, a2_check, e2_check, best_msg2[t]);
        let da = a1n ^ a2n;
        let de = e1n ^ e2n;
        if da != 0 || de != 0 || t == 3 {
            step_diffs.push(json!({
                "step": t,
                "da_hw": da.count_ones(),
                "de_hw": de.count_ones(),
            }));
        }
        a1_check = [a1n, a1_check[0], a1_check[1], a1_check[2]];
        e1_check = [e1n, e1_check[0], e1_check[1], e1_check[2]];
        a2_check = [a2n, a2_check[0], a2_check[1], a2_check[2]];
        e2_check = [e2n, e2_check[0], e2_check[1], e2_check[2]];
    }
    // Continue through expansion steps
    for t in 16..r {
        let (a1n, e1n) = sha256_one_step(t, a1_check, e1_check, w1[t]);
        let (a2n, e2n) = sha256_one_step(t, a2_check, e2_check, w2_exp[t]);
        let da = a1n ^ a2n;
        let de = e1n ^ e2n;
        step_diffs.push(json!({
            "step": t,
            "da_hw": da.count_ones(),
            "de_hw": de.count_ones(),
        }));
        a1_check = [a1n, a1_check[0], a1_check[1], a1_check[2]];
        e1_check = [e1n, e1_check[0], e1_check[1], e1_check[2]];
        a2_check = [a2n, a2_check[0], a2_check[1], a2_check[2]];
        e2_check = [e2n, e2_check[0], e2_check[1], e2_check[2]];
    }

    let total = dist_hist.values().sum::<u64>();
    let mut dist_sorted: Vec<(u32, u64)> = dist_hist.into_iter().collect();
    dist_sorted.sort_by_key(|&(d, _)| d);

    let exp_hw_summary: Vec<Value> = exp_hw_hist.iter().enumerate()
        .filter(|(_, &c)| c > 0)
        .map(|(hw, c)| json!({"hw": hw, "count": c}))
        .collect();

    json!({
        "mode": "bmm-realize",
        "r": r,
        "inject_step": inject_step,
        "inject_diff": format!("{inject_diff:#010x}"),
        "strategy": format!("inject ΔW[{inject_step}]={inject_diff:#x}, BMM target={strategy} for t≥{bmm_start}"),
        "best_dist": best_dist,
        "collision_count": collision_count,
        "trials": total,
        "expansion_diffs_best": exp_diffs,
        "step_diffs_best": step_diffs,
        "msg_diff_steps": msg_diffs,
        "expansion_hw_distribution": exp_hw_summary,
        "dist_top10": dist_sorted.iter().take(10)
            .map(|(d, c)| json!({"dist": d, "count": c, "frac": *c as f64 / total as f64}))
            .collect::<Vec<_>>(),
    })
}

/// Expansion-cancel dual injection: inject at step 3 (ΔW[3]=1) and at step 11
/// with ΔW[11] chosen to cancel σ₀(ΔW[3]) in the expansion at step 18.
///
/// ΔW[18]_add = σ₁(ΔW[16])_add + ΔW[11]_add + σ₀(ΔW[3])_add + ΔW[2]_add
///            = 0 + ΔW[11]_add + σ₀_add + 0
///
/// Setting ΔW[11]_add = -σ₀_add makes ΔW[18] = 0.
/// Corrections at steps 4-8 zero the state from the step-3 injection.
/// Corrections at steps 12-13 attempt to zero the state from the step-11 injection.
fn expcancel_dual_inject(r: usize, max_trials: u64, seed: u64, time_limit: Duration) -> Value {
    let start = std::time::Instant::now();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut best_dist = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut dist_hist = std::collections::HashMap::<u32, u64>::new();
    let mut collision_count = 0u64;

    for trial in 0..max_trials {
        if trial % 100_000 == 0 && trial > 0 && start.elapsed() > time_limit { break; }

        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        let mut msg2 = msg1;

        // Phase 1: Inject at step 3 and correct at 4-8
        msg2[3] ^= 1;

        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        let mut a2 = a1; let mut e2 = e1;

        for t in 0..r.min(16) {
            let (a1n, e1n) = sha256_one_step(t, a1, e1, msg1[t]);

            if t >= 4 && t <= 8 && (a1 != a2 || e1 != e2) {
                // Greedy 3-way correction
                let mut bw = msg1[t]; let mut bhw = u32::MAX;
                { let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                  let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                  if hw < bhw { bhw = hw; bw = msg1[t]; } }
                { let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                  let de = e2n_unc.wrapping_sub(e1n);
                  let w2 = msg1[t].wrapping_sub(de);
                  let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                  let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                  if hw < bhw { bhw = hw; bw = w2; } }
                { let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                  let da = a2n_unc.wrapping_sub(a1n);
                  let w2 = msg1[t].wrapping_sub(da);
                  let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                  let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                  if hw < bhw { bhw = hw; bw = w2; } }
                msg2[t] = bw;
            } else if t == 11 {
                // Phase 2: Inject expansion-canceling diff at step 11
                // ΔW[11]_add = msg2[11] - msg1[11] should equal -σ₀_add(msg1[3], 1)
                //            = -(σ₀(msg1[3] ^ 1) - σ₀(msg1[3]))
                let s0_diff_add = small_sigma0(msg1[3] ^ 1).wrapping_sub(small_sigma0(msg1[3]));
                let cancel_diff = (0u32).wrapping_sub(s0_diff_add); // -σ₀_add
                msg2[11] = msg1[11].wrapping_add(cancel_diff);
            } else if (t == 12 || t == 13) && (a1 != a2 || e1 != e2) {
                // Phase 3: Correct at steps 12-13 to fix state from step-11 injection
                let mut bw = msg1[t]; let mut bhw = u32::MAX;
                { let (a2n, e2n) = sha256_one_step(t, a2, e2, msg1[t]);
                  let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                  if hw < bhw { bhw = hw; bw = msg1[t]; } }
                { let (_, e2n_unc) = sha256_one_step(t, a2, e2, msg1[t]);
                  let de = e2n_unc.wrapping_sub(e1n);
                  let w2 = msg1[t].wrapping_sub(de);
                  let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                  let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                  if hw < bhw { bhw = hw; bw = w2; } }
                { let (a2n_unc, _) = sha256_one_step(t, a2, e2, msg1[t]);
                  let da = a2n_unc.wrapping_sub(a1n);
                  let w2 = msg1[t].wrapping_sub(da);
                  let (a2n, e2n) = sha256_one_step(t, a2, e2, w2);
                  let hw = (a1n ^ a2n).count_ones() + (e1n ^ e2n).count_ones();
                  if hw < bhw { bhw = hw; bw = w2; } }
                msg2[t] = bw;
            }

            let (a2n, e2n) = sha256_one_step(t, a2, e2, msg2[t]);
            a1 = [a1n, a1[0], a1[1], a1[2]]; e1 = [e1n, e1[0], e1[1], e1[2]];
            a2 = [a2n, a2[0], a2[1], a2[2]]; e2 = [e2n, e2[0], e2[1], e2[2]];
        }

        let dist = collision_dist_r(r, &msg1, &msg2);
        *dist_hist.entry(dist).or_insert(0) += 1;
        if dist < best_dist {
            best_dist = dist;
            best_msg1 = msg1;
            best_msg2 = msg2;
            if trial < 1000 || dist < 5 {
                eprintln!("  trial {trial}: new best dist={dist}");
            }
        }
        if dist == 0 {
            collision_count += 1;
            eprintln!("*** R={r} COLLISION via expansion-cancel dual injection at trial {trial} ***");
        }
    }

    // Verify expansion diffs for best solution
    let w1 = expand(&best_msg1, r.max(19));
    let w2 = expand(&best_msg2, r.max(19));
    let mut exp_diffs = Vec::new();
    for t in 16..r.max(19) {
        let dw = w1[t] ^ w2[t];
        let dw_add = w2[t].wrapping_sub(w1[t]);
        if dw != 0 || dw_add != 0 {
            exp_diffs.push(json!({
                "step": t,
                "dw_xor": format!("{dw:08x}"),
                "dw_add": format!("{dw_add:08x}"),
                "xor_hw": dw.count_ones(),
            }));
        }
    }

    let total = dist_hist.values().sum::<u64>();
    let mut dist_sorted: Vec<(u32, u64)> = dist_hist.into_iter().collect();
    dist_sorted.sort_by_key(|&(d, _)| d);

    json!({
        "mode": "expcancel-inject",
        "r": r,
        "strategy": "inject ΔW[3]=1, ΔW[11]=-σ₀_add(ΔW[3]), correct at 4-8 and 12-13",
        "best_dist": best_dist,
        "collision_count": collision_count,
        "trials": total,
        "expansion_diffs": exp_diffs,
        "dist_top10": dist_sorted.iter().take(10)
            .map(|(d, c)| json!({"dist": d, "count": c, "frac": *c as f64 / total as f64}))
            .collect::<Vec<_>>(),
        "best_msg1_hex": best_msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "best_msg2_hex": best_msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
    })
}

/// Birthday search for f(x) = σ₀(x) - x collisions with minimum additive diff.
/// Sample N random x, build hash table f(x) → x, find collision pairs, report
/// the ones with smallest |x-y| (additive).
pub fn fcoll_birthday(n_samples: u64, seed: u64) -> Value {
    use std::collections::HashMap;
    let start = std::time::Instant::now();
    eprintln!("=== f-collision birthday: {} samples ===", n_samples);

    let mut rng = StdRng::seed_from_u64(seed);
    let mut table: HashMap<u32, Vec<u32>> = HashMap::with_capacity(n_samples as usize);

    for i in 0..n_samples {
        let x: u32 = rng.r#gen();
        let fv = small_sigma0(x).wrapping_sub(x);
        table.entry(fv).or_insert_with(Vec::new).push(x);
        if i % 10_000_000 == 0 && i > 0 {
            eprint!(".");
        }
    }
    eprintln!("\nTable built in {:.1}s", start.elapsed().as_secs_f64());

    // Deduplicate within each bucket, then find collision pairs
    let mut pairs: Vec<(u32, u32, u32)> = Vec::new(); // (diff, x, y)
    let mut total_collisions = 0u64;

    for (_fv, xs) in table.iter_mut() {
        xs.sort_unstable();
        xs.dedup();
        if xs.len() >= 2 {
            for i in 0..xs.len() {
                for j in (i+1)..xs.len() {
                    let diff = xs[j].wrapping_sub(xs[i]); // sorted, so xs[j] > xs[i]
                    let diff_rev = xs[i].wrapping_sub(xs[j]); // wrap-around
                    let min_diff = diff.min(diff_rev);
                    if min_diff > 0 {
                        pairs.push((min_diff, xs[i], xs[j]));
                        total_collisions += 1;
                    }
                }
            }
        }
    }

    pairs.sort_by_key(|&(d, _, _)| d);
    pairs.truncate(50); // Keep top 50 smallest

    eprintln!("Found {} collision pairs, min diff = {}",
        total_collisions, pairs.first().map_or(0, |p| p.0));

    // For each small-diff pair, verify and report
    let mut pair_results = Vec::new();
    for &(diff, x, y) in pairs.iter().take(20) {
        let fx = small_sigma0(x).wrapping_sub(x);
        let fy = small_sigma0(y).wrapping_sub(y);
        let add_diff = y.wrapping_sub(x);
        let dsig = small_sigma0(y).wrapping_sub(small_sigma0(x));
        pair_results.push(json!({
            "diff": diff,
            "diff_hex": format!("0x{diff:08x}"),
            "x": format!("0x{x:08x}"),
            "y": format!("0x{y:08x}"),
            "xor_hw": (x ^ y).count_ones(),
            "add_diff": format!("0x{add_diff:08x}"),
            "f_match": fx == fy,
            "dsigma0": format!("0x{dsig:08x}"),
            "dsigma0_eq_delta": dsig == add_diff,
        }));
    }

    json!({
        "mode": "fcoll-birthday",
        "n_samples": n_samples,
        "total_collisions": total_collisions,
        "min_diff": pairs.first().map_or(0, |p| p.0),
        "top_pairs": pair_results,
        "elapsed_secs": start.elapsed().as_secs_f64(),
    })
}

/// Direct BMM pipeline test with a known f-collision pair.
/// Takes msg1[3]=x, msg2[3]=y where f(x)=f(y) and runs many random trials.
pub fn fcoll_pipeline(r: usize, x_base: u32, y_base: u32, max_trials: u64, seed: u64) -> Value {
    let start = std::time::Instant::now();
    let delta = y_base.wrapping_sub(x_base);
    let fx = small_sigma0(x_base).wrapping_sub(x_base);
    let fy = small_sigma0(y_base).wrapping_sub(y_base);
    eprintln!("=== f-collision pipeline: x=0x{x_base:08x}, y=0x{y_base:08x}, δ={delta} (0x{delta:08x}) ===");
    eprintln!("  f(x)=0x{fx:08x}, f(y)=0x{fy:08x}, match={}", fx == fy);
    eprintln!("  XOR hw(x,y) = {}", (x_base ^ y_base).count_ones());

    let mut rng = StdRng::seed_from_u64(seed);
    let mut best_dist = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut collision_count = 0u64;
    let mut w16_zero = 0u64;
    let mut w17_zero = 0u64;
    let mut w16_w17_zero = 0u64;
    let mut w18_zero = 0u64;
    let mut all_zero = 0u64;

    // Track XOR hw of e1[7]^e2[7] distribution
    let mut xor_hw_counts = [0u64; 33];
    let mut min_xor_hw = 33u32;

    for trial in 0..max_trials {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        msg1[3] = x_base;

        let mut msg2 = msg1;
        msg2[3] = y_base;

        // Run msg1 trajectory
        let mut a1_hist = vec![[IV[0], IV[1], IV[2], IV[3]]];
        let mut e1_hist = vec![[IV[4], IV[5], IV[6], IV[7]]];
        for t in 0..r.min(16) {
            let (a1n, e1n) = sha256_one_step(t, a1_hist[t], e1_hist[t], msg1[t]);
            a1_hist.push([a1n, a1_hist[t][0], a1_hist[t][1], a1_hist[t][2]]);
            e1_hist.push([e1n, e1_hist[t][0], e1_hist[t][1], e1_hist[t][2]]);
        }

        // Run msg2 trajectory with BMM: target Δa=0 at steps 4..15
        let mut a2_hist = vec![[IV[0], IV[1], IV[2], IV[3]]];
        let mut e2_hist = vec![[IV[4], IV[5], IV[6], IV[7]]];
        for t in 0..r.min(16) {
            let w2 = if t >= 4 {
                compute_free_message_word(t, a1_hist[t + 1][0], a2_hist[t], e2_hist[t])
            } else {
                msg2[t]
            };
            if t >= 4 { msg2[t] = w2; }
            let (a2n, e2n) = sha256_one_step(t, a2_hist[t], e2_hist[t], w2);
            a2_hist.push([a2n, a2_hist[t][0], a2_hist[t][1], a2_hist[t][2]]);
            e2_hist.push([e2n, e2_hist[t][0], e2_hist[t][1], e2_hist[t][2]]);
        }

        // Track XOR hw of e1[7] ^ e2[7]
        if r >= 8 {
            let xhw = (e1_hist[8][0] ^ e2_hist[8][0]).count_ones();
            xor_hw_counts[xhw as usize] += 1;
            if xhw < min_xor_hw { min_xor_hw = xhw; }
        }

        // Expand and run steps 16+
        let w1 = expand(&msg1, r);
        let w2_exp = expand(&msg2, r);
        for t in 16..r {
            let (a1n, e1n) = sha256_one_step(t, a1_hist[t], e1_hist[t], w1[t]);
            a1_hist.push([a1n, a1_hist[t][0], a1_hist[t][1], a1_hist[t][2]]);
            e1_hist.push([e1n, e1_hist[t][0], e1_hist[t][1], e1_hist[t][2]]);

            let (a2n, e2n) = sha256_one_step(t, a2_hist[t], e2_hist[t], w2_exp[t]);
            a2_hist.push([a2n, a2_hist[t][0], a2_hist[t][1], a2_hist[t][2]]);
            e2_hist.push([e2n, e2_hist[t][0], e2_hist[t][1], e2_hist[t][2]]);
        }

        let dw16 = w2_exp[16].wrapping_sub(w1[16]);
        let dw17 = w2_exp[17].wrapping_sub(w1[17]);
        let dw18 = if r >= 19 { w2_exp[18].wrapping_sub(w1[18]) } else { 0 };
        let dw19 = if r >= 20 && w1.len() > 19 { w2_exp[19].wrapping_sub(w1[19]) } else { 0 };

        if dw16 == 0 { w16_zero += 1; }
        if dw17 == 0 { w17_zero += 1; }
        if dw16 == 0 && dw17 == 0 { w16_w17_zero += 1; }
        if dw18 == 0 { w18_zero += 1; }
        if dw16 == 0 && dw17 == 0 && dw18 == 0 { all_zero += 1; }

        // Track ΔW[19] and Δe[15] when first 3 expansion words are zero (R≥20 analysis)
        if r >= 20 && dw16 == 0 && dw17 == 0 && dw18 == 0 {
            let hw19 = dw19.count_ones();
            let de15 = e2_hist[16][0].wrapping_sub(e1_hist[16][0]);
            let hw_de15 = de15.count_ones();
            let da15 = a2_hist[16][0].wrapping_sub(a1_hist[16][0]);
            let target_w19 = (0u32).wrapping_sub(de15); // -Δe[15]
            let gap = dw19.wrapping_sub(target_w19); // ΔW[19] - (-Δe[15])
            let hw_gap = gap.count_ones();
            eprintln!("  [R20-analysis] trial {trial}: ΔW[19]=0x{dw19:08x}(hw={hw19}), Δe[15]=0x{de15:08x}(hw={hw_de15}), Δa[15]=0x{da15:08x}, target=-Δe[15]=0x{target_w19:08x}, gap_hw={hw_gap}");
            if dw19 == target_w19 {
                eprintln!("  *** R=20 COLLISION CONDITION MET: ΔW[19] = -Δe[15] at trial {trial}! ***");
            }
        }

        let dist = collision_dist_r(r, &msg1, &msg2);
        if dist < best_dist {
            best_dist = dist;
            best_msg1 = msg1;
            best_msg2 = msg2;
            if trial < 1000 || dist <= 2 {
                eprintln!("  trial {trial}: dist={dist}, ΔW16=0x{dw16:08x}, ΔW17=0x{dw17:08x}, ΔW18=0x{dw18:08x}");
            }
        }
        if dist == 0 {
            collision_count += 1;
            eprintln!("*** R={r} COLLISION FOUND at trial {trial}! ***");
            eprintln!("  msg1: {:?}", msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>());
            eprintln!("  msg2: {:?}", msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>());
        }

        if trial % 1_000_000 == 0 && trial > 0 {
            eprintln!("  ... {trial}/{max_trials}: best_dist={best_dist}, w16_zero={w16_zero}, w16w17_zero={w16_w17_zero}, all_zero={all_zero}");
        }
    }

    // XOR hw histogram
    let hw_hist: Vec<_> = xor_hw_counts.iter().enumerate()
        .filter(|(_, &c)| c > 0)
        .map(|(hw, &c)| json!({"hw": hw, "count": c, "pct": format!("{:.3}%", 100.0 * c as f64 / max_trials as f64)}))
        .collect();

    json!({
        "mode": "fcoll-pipeline",
        "r": r,
        "delta": delta,
        "delta_hex": format!("0x{delta:08x}"),
        "x_base": format!("0x{x_base:08x}"),
        "y_base": format!("0x{y_base:08x}"),
        "f_match": fx == fy,
        "trials": max_trials,
        "best_dist": best_dist,
        "collision_count": collision_count,
        "P_w16_zero": format!("{w16_zero}/{max_trials} = {:.6}%", 100.0 * w16_zero as f64 / max_trials as f64),
        "P_w17_zero": format!("{w17_zero}/{max_trials} = {:.6}%", 100.0 * w17_zero as f64 / max_trials as f64),
        "P_w16_w17_zero": format!("{w16_w17_zero}/{max_trials} = {:.8}%", 100.0 * w16_w17_zero as f64 / max_trials as f64),
        "P_w18_zero": format!("{w18_zero}/{max_trials} = {:.6}%", 100.0 * w18_zero as f64 / max_trials as f64),
        "P_all_exp_zero": format!("{all_zero}/{max_trials} = {:.8}%", 100.0 * all_zero as f64 / max_trials as f64),
        "xor_hw_hist": hw_hist,
        "min_xor_hw_e7": min_xor_hw,
        "best_msg1": best_msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "best_msg2": best_msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "elapsed_secs": start.elapsed().as_secs_f64(),
    })
}

/// Dual f-collision injection pipeline: inject at BOTH steps 3 and 4 with reversed pairs.
/// msg1[3]=x, msg2[3]=y (δ₁=y-x); msg1[4]=y, msg2[4]=x (δ₂=x-y=-δ₁).
/// BMM starts at step 5. The dual injection makes ΔW[19]=0 automatic when ΔW[17]=0
/// and Δmsg[12]=0, because the σ₀(msg[4]) and msg[3] terms cancel in the expansion.
pub fn fcoll_dual_pipeline(r: usize, x_base: u32, y_base: u32, max_trials: u64, seed: u64) -> Value {
    let start = std::time::Instant::now();
    let delta = y_base.wrapping_sub(x_base);
    let fx = small_sigma0(x_base).wrapping_sub(x_base);
    let fy = small_sigma0(y_base).wrapping_sub(y_base);
    eprintln!("=== DUAL f-collision pipeline: x=0x{x_base:08x}, y=0x{y_base:08x}, δ={delta} (0x{delta:08x}) ===");
    eprintln!("  f(x)=0x{fx:08x}, f(y)=0x{fy:08x}, match={}", fx == fy);
    eprintln!("  Step 3: msg1[3]=x, msg2[3]=y (Δ=+δ)");
    eprintln!("  Step 4: msg1[4]=y, msg2[4]=x (Δ=-δ)");
    eprintln!("  BMM at steps 5..15, free params: msg[0,1,2] (96 bits)");

    let mut rng = StdRng::seed_from_u64(seed);
    let mut best_dist = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut collision_count = 0u64;
    let mut w16_zero = 0u64;
    let mut w17_zero = 0u64;
    let mut w16_w17_zero = 0u64;
    let mut w18_zero = 0u64;
    let mut w19_zero = 0u64;
    let mut all_zero = 0u64;
    let mut all4_zero = 0u64;

    for trial in 0..max_trials {
        let mut msg1 = [0u32; 16];
        for w in &mut msg1 { *w = rng.r#gen(); }
        // Dual injection: step 3 and step 4
        msg1[3] = x_base;
        msg1[4] = y_base; // REVERSED at step 4

        let mut msg2 = msg1;
        msg2[3] = y_base;
        msg2[4] = x_base; // REVERSED at step 4

        // Run msg1 trajectory
        let mut a1_hist = vec![[IV[0], IV[1], IV[2], IV[3]]];
        let mut e1_hist = vec![[IV[4], IV[5], IV[6], IV[7]]];
        for t in 0..r.min(16) {
            let (a1n, e1n) = sha256_one_step(t, a1_hist[t], e1_hist[t], msg1[t]);
            a1_hist.push([a1n, a1_hist[t][0], a1_hist[t][1], a1_hist[t][2]]);
            e1_hist.push([e1n, e1_hist[t][0], e1_hist[t][1], e1_hist[t][2]]);
        }

        // Run msg2 trajectory with BMM: target Δa=0 at steps 5..15 (NOT 4)
        let mut a2_hist = vec![[IV[0], IV[1], IV[2], IV[3]]];
        let mut e2_hist = vec![[IV[4], IV[5], IV[6], IV[7]]];
        for t in 0..r.min(16) {
            let w2 = if t >= 5 {
                // BMM from step 5 onwards
                compute_free_message_word(t, a1_hist[t + 1][0], a2_hist[t], e2_hist[t])
            } else {
                msg2[t]
            };
            if t >= 5 { msg2[t] = w2; }
            let (a2n, e2n) = sha256_one_step(t, a2_hist[t], e2_hist[t], w2);
            a2_hist.push([a2n, a2_hist[t][0], a2_hist[t][1], a2_hist[t][2]]);
            e2_hist.push([e2n, e2_hist[t][0], e2_hist[t][1], e2_hist[t][2]]);
        }

        // Expand and run steps 16+
        let w1 = expand(&msg1, r);
        let w2_exp = expand(&msg2, r);
        for t in 16..r {
            let (a1n, e1n) = sha256_one_step(t, a1_hist[t], e1_hist[t], w1[t]);
            a1_hist.push([a1n, a1_hist[t][0], a1_hist[t][1], a1_hist[t][2]]);
            e1_hist.push([e1n, e1_hist[t][0], e1_hist[t][1], e1_hist[t][2]]);

            let (a2n, e2n) = sha256_one_step(t, a2_hist[t], e2_hist[t], w2_exp[t]);
            a2_hist.push([a2n, a2_hist[t][0], a2_hist[t][1], a2_hist[t][2]]);
            e2_hist.push([e2n, e2_hist[t][0], e2_hist[t][1], e2_hist[t][2]]);
        }

        let dw16 = w2_exp[16].wrapping_sub(w1[16]);
        let dw17 = w2_exp[17].wrapping_sub(w1[17]);
        let dw18 = if r >= 19 { w2_exp[18].wrapping_sub(w1[18]) } else { 0 };
        let dw19 = if r >= 20 && w1.len() > 19 { w2_exp[19].wrapping_sub(w1[19]) } else { 0 };

        if dw16 == 0 { w16_zero += 1; }
        if dw17 == 0 { w17_zero += 1; }
        if dw16 == 0 && dw17 == 0 { w16_w17_zero += 1; }
        if dw18 == 0 { w18_zero += 1; }
        if dw19 == 0 { w19_zero += 1; }
        if dw16 == 0 && dw17 == 0 && dw18 == 0 { all_zero += 1; }
        if dw16 == 0 && dw17 == 0 && dw18 == 0 && dw19 == 0 { all4_zero += 1; }

        // Diagnostics for R=19 hits
        if dw16 == 0 && dw17 == 0 && dw18 == 0 {
            let de15 = e2_hist[16][0].wrapping_sub(e1_hist[16][0]);
            let da15 = a2_hist[16][0].wrapping_sub(a1_hist[16][0]);
            let dm12 = msg2[12].wrapping_sub(msg1[12]);
            let dm11 = msg2[11].wrapping_sub(msg1[11]);
            eprintln!("  [DUAL-hit] trial {trial}: ΔW[19]=0x{dw19:08x}(hw={}), Δe[15]=0x{de15:08x}(hw={}), Δa[15]=0x{da15:08x}, Δmsg[11]=0x{dm11:08x}, Δmsg[12]=0x{dm12:08x}",
                dw19.count_ones(), de15.count_ones());
        }

        let dist = collision_dist_r(r, &msg1, &msg2);
        if dist < best_dist {
            best_dist = dist;
            best_msg1 = msg1;
            best_msg2 = msg2;
            if trial < 1000 || dist <= 2 {
                eprintln!("  trial {trial}: dist={dist}, ΔW16=0x{dw16:08x}, ΔW17=0x{dw17:08x}, ΔW18=0x{dw18:08x}, ΔW19=0x{dw19:08x}");
            }
        }
        if dist == 0 {
            collision_count += 1;
            eprintln!("*** R={r} COLLISION FOUND (DUAL INJECTION) at trial {trial}! ***");
            eprintln!("  msg1: {:?}", msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>());
            eprintln!("  msg2: {:?}", msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>());
        }

        if trial % 1_000_000 == 0 && trial > 0 {
            eprintln!("  ... {trial}/{max_trials}: best_dist={best_dist}, w16w17_zero={w16_w17_zero}, all3_zero={all_zero}, all4_zero={all4_zero}, collisions={collision_count}");
        }
    }

    json!({
        "mode": "fcoll-dual-pipeline",
        "r": r,
        "delta": delta,
        "delta_hex": format!("0x{delta:08x}"),
        "x_base": format!("0x{x_base:08x}"),
        "y_base": format!("0x{y_base:08x}"),
        "f_match": fx == fy,
        "trials": max_trials,
        "best_dist": best_dist,
        "collision_count": collision_count,
        "P_w16_zero": format!("{w16_zero}/{max_trials} = {:.6}%", 100.0 * w16_zero as f64 / max_trials as f64),
        "P_w17_zero": format!("{w17_zero}/{max_trials} = {:.6}%", 100.0 * w17_zero as f64 / max_trials as f64),
        "P_w16_w17_zero": format!("{w16_w17_zero}/{max_trials} = {:.8}%", 100.0 * w16_w17_zero as f64 / max_trials as f64),
        "P_w18_zero": format!("{w18_zero}/{max_trials} = {:.6}%", 100.0 * w18_zero as f64 / max_trials as f64),
        "P_w19_zero": format!("{w19_zero}/{max_trials} = {:.6}%", 100.0 * w19_zero as f64 / max_trials as f64),
        "P_all3_exp_zero": format!("{all_zero}/{max_trials} = {:.8}%", 100.0 * all_zero as f64 / max_trials as f64),
        "P_all4_exp_zero": format!("{all4_zero}/{max_trials} = {:.8}%", 100.0 * all4_zero as f64 / max_trials as f64),
        "best_msg1": best_msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "best_msg2": best_msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "elapsed_secs": start.elapsed().as_secs_f64(),
    })
}

/// f-collision search: find pairs (x, x+δ) where σ₀(x+δ) - σ₀(x) = δ mod 2^32.
/// Such a pair used as (msg1[3], msg2[3]) injection guarantees ΔW[18] = 0
/// when ΔW[16] = 0 in the step-3 injection + BMM pipeline.
///
/// Phase 1: Exhaustive 2^32 search for each δ in 1..max_delta.
/// Phase 2: For each found pair, run BMM pipeline at R=19 and check collision.
pub fn fcoll_search(r: usize, max_delta: u32, max_trials: u64, seed: u64, time_limit: Duration) -> Value {
    let start = std::time::Instant::now();
    eprintln!("=== f-collision search: σ₀(x+δ)-σ₀(x) = δ for δ=1..{max_delta}, R={r} ===");

    // Phase 1: Find f-collision pairs
    let mut fcoll_pairs: Vec<(u32, u32)> = Vec::new(); // (delta, x)

    for delta in 1..=max_delta {
        if start.elapsed() > time_limit { break; }
        let mut found = false;
        for x64 in 0u64..=0xFFFF_FFFFu64 {
            let x = x64 as u32;
            let y = x.wrapping_add(delta);
            let diff = small_sigma0(y).wrapping_sub(small_sigma0(x));
            if diff == delta {
                eprintln!("  δ={delta}: FOUND x=0x{x:08x}, y=0x{y:08x}, f(x)=0x{:08x}",
                    small_sigma0(x).wrapping_sub(x));
                fcoll_pairs.push((delta, x));
                found = true;
                break;
            }
            if x64 % (1 << 28) == 0 && x64 > 0 {
                eprint!(".");
            }
        }
        if !found {
            eprintln!("  δ={delta}: PROVEN no solution in 2^32");
        }
    }

    eprintln!("\nPhase 1 complete: {} f-collision pairs found in {:.1}s",
        fcoll_pairs.len(), start.elapsed().as_secs_f64());

    // Phase 2: For each f-collision pair, run BMM pipeline
    let mut results = Vec::new();
    let mut rng = StdRng::seed_from_u64(seed);

    for &(delta, x_base) in &fcoll_pairs {
        if start.elapsed() > time_limit { break; }
        let y_base = x_base.wrapping_add(delta);

        eprintln!("\n--- Testing δ={delta}, x=0x{x_base:08x}, y=0x{y_base:08x} ---");

        let mut best_dist = u32::MAX;
        let mut best_msg1 = [0u32; 16];
        let mut best_msg2 = [0u32; 16];
        let mut collision_count = 0u64;
        let mut w16_zero = 0u64;
        let mut w17_zero = 0u64;
        let mut w16_w17_zero = 0u64;
        let mut w18_zero = 0u64;
        let mut all_zero = 0u64;
        let trials_per_pair = max_trials;

        for trial in 0..trials_per_pair {
            if trial % 100_000 == 0 && trial > 0 && start.elapsed() > time_limit { break; }

            let mut msg1 = [0u32; 16];
            for w in &mut msg1 { *w = rng.r#gen(); }
            msg1[3] = x_base; // Fix injection word to f-collision base

            let mut msg2 = msg1;
            msg2[3] = y_base; // f-collision partner

            // Run msg1 trajectory
            let mut a1_hist = vec![[IV[0], IV[1], IV[2], IV[3]]];
            let mut e1_hist = vec![[IV[4], IV[5], IV[6], IV[7]]];
            for t in 0..r.min(16) {
                let (a1n, e1n) = sha256_one_step(t, a1_hist[t], e1_hist[t], msg1[t]);
                a1_hist.push([a1n, a1_hist[t][0], a1_hist[t][1], a1_hist[t][2]]);
                e1_hist.push([e1n, e1_hist[t][0], e1_hist[t][1], e1_hist[t][2]]);
            }

            // Run msg2 trajectory with BMM: target Δa=0 at steps 4..15
            let mut a2_hist = vec![[IV[0], IV[1], IV[2], IV[3]]];
            let mut e2_hist = vec![[IV[4], IV[5], IV[6], IV[7]]];
            for t in 0..r.min(16) {
                let w2 = if t >= 4 {
                    // BMM: compute msg2[t] to match a1[t+1]
                    compute_free_message_word(t, a1_hist[t + 1][0], a2_hist[t], e2_hist[t])
                } else {
                    msg2[t]
                };
                if t >= 4 { msg2[t] = w2; }
                let (a2n, e2n) = sha256_one_step(t, a2_hist[t], e2_hist[t], w2);
                a2_hist.push([a2n, a2_hist[t][0], a2_hist[t][1], a2_hist[t][2]]);
                e2_hist.push([e2n, e2_hist[t][0], e2_hist[t][1], e2_hist[t][2]]);
            }

            // Expand and run steps 16+
            let w1 = expand(&msg1, r);
            let w2 = expand(&msg2, r);
            for t in 16..r {
                let (a1n, e1n) = sha256_one_step(t, a1_hist[t], e1_hist[t], w1[t]);
                a1_hist.push([a1n, a1_hist[t][0], a1_hist[t][1], a1_hist[t][2]]);
                e1_hist.push([e1n, e1_hist[t][0], e1_hist[t][1], e1_hist[t][2]]);

                let (a2n, e2n) = sha256_one_step(t, a2_hist[t], e2_hist[t], w2[t]);
                a2_hist.push([a2n, a2_hist[t][0], a2_hist[t][1], a2_hist[t][2]]);
                e2_hist.push([e2n, e2_hist[t][0], e2_hist[t][1], e2_hist[t][2]]);
            }

            // Check expansion diffs
            let dw16 = w2[16].wrapping_sub(w1[16]);
            let dw17 = w2[17].wrapping_sub(w1[17]);
            let dw18 = w2[18].wrapping_sub(w1[18]);

            if dw16 == 0 { w16_zero += 1; }
            if dw17 == 0 { w17_zero += 1; }
            if dw16 == 0 && dw17 == 0 { w16_w17_zero += 1; }
            if dw18 == 0 { w18_zero += 1; }
            if dw16 == 0 && dw17 == 0 && dw18 == 0 { all_zero += 1; }

            let dist = collision_dist_r(r, &msg1, &msg2);
            if dist < best_dist {
                best_dist = dist;
                best_msg1 = msg1;
                best_msg2 = msg2;
                eprintln!("  trial {trial}: dist={dist}, ΔW16=0x{dw16:08x}, ΔW17=0x{dw17:08x}, ΔW18=0x{dw18:08x}");
            }
            if dist == 0 {
                collision_count += 1;
                eprintln!("*** R={r} COLLISION FOUND at trial {trial}! ***");
                eprintln!("  msg1: {:?}", msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>());
                eprintln!("  msg2: {:?}", msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>());
            }
        }

        let total = trials_per_pair.min(w16_zero + w17_zero + w16_w17_zero + 1);
        let _total_actual = (0..trials_per_pair).take_while(|_| true).count() as u64;
        results.push(json!({
            "delta": delta,
            "delta_hex": format!("{delta:#010x}"),
            "x_base": format!("0x{x_base:08x}"),
            "y_base": format!("0x{y_base:08x}"),
            "best_dist": best_dist,
            "collision_count": collision_count,
            "trials": trials_per_pair,
            "P_w16_zero": format!("{}/{} = {:.4}%", w16_zero, trials_per_pair,
                100.0 * w16_zero as f64 / trials_per_pair as f64),
            "P_w17_zero": format!("{}/{} = {:.4}%", w17_zero, trials_per_pair,
                100.0 * w17_zero as f64 / trials_per_pair as f64),
            "P_w16_w17_zero": format!("{}/{} = {:.4}%", w16_w17_zero, trials_per_pair,
                100.0 * w16_w17_zero as f64 / trials_per_pair as f64),
            "P_w18_zero": format!("{}/{} = {:.4}%", w18_zero, trials_per_pair,
                100.0 * w18_zero as f64 / trials_per_pair as f64),
            "P_all_exp_zero": format!("{}/{} = {:.4}%", all_zero, trials_per_pair,
                100.0 * all_zero as f64 / trials_per_pair as f64),
            "best_msg1": best_msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
            "best_msg2": best_msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        }));
    }

    json!({
        "mode": "fcoll-search",
        "r": r,
        "max_delta": max_delta,
        "fcoll_pairs_found": fcoll_pairs.len(),
        "fcoll_pairs": fcoll_pairs.iter().map(|(d, x)| json!({
            "delta": d, "x": format!("0x{x:08x}"),
            "y": format!("0x{:08x}", x.wrapping_add(*d)),
        })).collect::<Vec<_>>(),
        "pipeline_results": results,
        "elapsed_secs": start.elapsed().as_secs_f64(),
    })
}

/// R=20 f-collision pipeline with Δmsg[4]=-δ constraint.
///
/// Phase 1: Find msg1[0..2] where BMM at step 4 gives Δmsg[4] = -δ.
/// Phase 2: Find valid msg1[4] values (σ₀(x+δ)-σ₀(x) = δ solutions).
/// Phase 3: Search msg1[5..15] for ΔW[16]=ΔW[17]=0 (ΔW[18], ΔW[19] are free).
pub fn fcoll_r20(x_base: u32, y_base: u32, max_trials: u64, seed: u64) -> Value {
    let start = std::time::Instant::now();
    let r = 20usize;
    let delta = y_base.wrapping_sub(x_base);
    let neg_delta = 0u32.wrapping_sub(delta);
    eprintln!("=== R=20 f-collision pipeline: x=0x{x_base:08x}, y=0x{y_base:08x}, δ=0x{delta:08x} ===");
    eprintln!("  Target: Δmsg[4] = -δ = 0x{neg_delta:08x}");

    // Phase 1: Find msg1[0..2] where C = Δmsg[4] = -δ
    // C = msg2[4] - msg1[4] depends only on msg1[0..2] and the fixed (x, y, IV)
    // Strategy: fix m1=m2=0, exhaustively sweep m0 through 0..2^32 with rayon
    eprintln!("\n--- Phase 1: Exhaustive sweep m0=0..2^32, m1=m2=0 for Δmsg[4] = -δ ---");

    use rayon::prelude::*;
    use std::sync::atomic::{AtomicU64, AtomicBool, Ordering};

    let found_flag = AtomicBool::new(false);
    let found_m0 = AtomicU64::new(0);

    let compute_c = |m0: u32, m1: u32, m2: u32| -> u32 {
        let test_m4: u32 = 0;
        let mut a1 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e1 = [IV[4], IV[5], IV[6], IV[7]];
        // msg1 steps 0-4
        for t in 0..5usize {
            let w = match t { 0 => m0, 1 => m1, 2 => m2, 3 => x_base, 4 => test_m4, _ => 0 };
            let (an, en) = sha256_one_step(t, a1, e1, w);
            a1 = [an, a1[0], a1[1], a1[2]];
            e1 = [en, e1[0], e1[1], e1[2]];
        }
        let target_a4 = a1[0]; // a[4] is in position 0 after 5 steps
        // msg2 steps 0-3
        let mut a2 = [IV[0], IV[1], IV[2], IV[3]];
        let mut e2 = [IV[4], IV[5], IV[6], IV[7]];
        for t in 0..4usize {
            let w = match t { 0 => m0, 1 => m1, 2 => m2, 3 => y_base, _ => 0 };
            let (an, en) = sha256_one_step(t, a2, e2, w);
            a2 = [an, a2[0], a2[1], a2[2]];
            e2 = [en, e2[0], e2[1], e2[2]];
        }
        let w2_4 = compute_free_message_word(4, target_a4, a2, e2);
        w2_4.wrapping_sub(test_m4)
    };

    let chunk_size = 1u64 << 20; // 1M per chunk
    let n_chunks = (1u64 << 32) / chunk_size;

    (0..n_chunks).into_par_iter().for_each(|chunk_idx| {
        if found_flag.load(Ordering::Relaxed) { return; }
        let base = chunk_idx * chunk_size;
        for i in 0..chunk_size {
            let m0 = (base + i) as u32;
            let c = compute_c(m0, 0, 0);
            if c == neg_delta {
                found_flag.store(true, Ordering::Relaxed);
                found_m0.store(m0 as u64, Ordering::Relaxed);
                eprintln!("  Phase 1 SUCCESS: m0=0x{m0:08x}, m1=0, m2=0, C=-δ ✓");
                return;
            }
        }
    });

    let found_setup: bool;
    let setup_msg: [u32; 3];
    let phase1_trials: u64;

    if found_flag.load(Ordering::Relaxed) {
        let m0 = found_m0.load(Ordering::Relaxed) as u32;
        setup_msg = [m0, 0u32, 0u32];
        found_setup = true;
        phase1_trials = m0 as u64 + 1;
        let c = compute_c(m0, 0, 0);
        eprintln!("  Phase 1 verified: C=0x{c:08x}, -δ=0x{neg_delta:08x}");
    } else {
        // P(no solution in 2^32 for a given m1,m2) ≈ 1/e ≈ 37%.
        // Try more (m1, m2) pairs; each sweep takes ~15s with rayon.
        eprintln!("  No solution with m1=m2=0, trying more (m1,m2) pairs...");
        let mut outer_found = false;
        let mut outer_msg = [0u32; 3];
        let mut outer_trials = 1u64 << 32;

        for m2_try in 1u32..256 {
            let m1_try = 0u32;
            found_flag.store(false, Ordering::Relaxed);
            eprintln!("  Trying m1={m1_try}, m2={m2_try}...");

            (0..n_chunks).into_par_iter().for_each(|chunk_idx| {
                if found_flag.load(Ordering::Relaxed) { return; }
                let base = chunk_idx * chunk_size;
                for i in 0..chunk_size {
                    let m0 = (base + i) as u32;
                    let c = compute_c(m0, m1_try, m2_try);
                    if c == neg_delta {
                        found_flag.store(true, Ordering::Relaxed);
                        found_m0.store(m0 as u64, Ordering::Relaxed);
                        eprintln!("  Phase 1 SUCCESS: m0=0x{m0:08x}, m1=0x{m1_try:08x}, m2=0x{m2_try:08x}, C=-δ ✓");
                        return;
                    }
                }
            });

            outer_trials += 1u64 << 32;

            if found_flag.load(Ordering::Relaxed) {
                let m0 = found_m0.load(Ordering::Relaxed) as u32;
                outer_msg = [m0, m1_try, m2_try];
                outer_found = true;
                let c = compute_c(m0, m1_try, m2_try);
                eprintln!("  Phase 1 verified: C=0x{c:08x}, -δ=0x{neg_delta:08x}");
                break;
            }
            eprintln!("    No solution for m2={m2_try}");
        }

        setup_msg = outer_msg;
        found_setup = outer_found;
        phase1_trials = outer_trials;
    }

    if !found_setup {
        return json!({
            "mode": "fcoll-r20",
            "phase1_trials": phase1_trials,
            "phase1_found": false,
            "error": "No solution found in extended sweep",
        });
    }

    // Phase 2: Find valid msg1[4] values where σ₀(x+δ)-σ₀(x) = δ
    eprintln!("\n--- Phase 2: Finding valid msg1[4] values ---");
    let mut valid_m4: Vec<u32> = Vec::new();
    for x64 in 0u64..=0xFFFF_FFFFu64 {
        let x = x64 as u32;
        let xd = x.wrapping_add(delta);
        if small_sigma0(xd).wrapping_sub(small_sigma0(x)) == delta {
            valid_m4.push(xd); // msg1[4] = x + δ (so msg2[4] = msg1[4]-δ = x)
        }
    }
    eprintln!("  Phase 2: found {} valid msg1[4] values in {:.1}s",
        valid_m4.len(), start.elapsed().as_secs_f64());

    if valid_m4.is_empty() {
        return json!({
            "mode": "fcoll-r20",
            "phase1_trials": phase1_trials,
            "phase1_found": true,
            "phase2_valid_m4": 0,
            "error": "No valid msg1[4] values found",
        });
    }

    // Phase 3: For each valid msg1[4], search msg1[5..15] for R=20 collision
    eprintln!("\n--- Phase 3: R=20 collision search ({} valid msg1[4], {max_trials} trials each) ---",
        valid_m4.len());

    let mut best_dist = u32::MAX;
    let mut best_msg1 = [0u32; 16];
    let mut best_msg2 = [0u32; 16];
    let mut total_collisions = 0u64;
    let mut total_trials = 0u64;
    let mut w16_zero_total = 0u64;
    let mut w17_zero_total = 0u64;
    let mut w16w17_zero_total = 0u64;

    let trials_per_m4 = max_trials / valid_m4.len().max(1) as u64;
    let trials_per_m4 = trials_per_m4.max(1000); // at least 1000 per m4

    // Use up to 32 m4 values (most are equivalent; sample diverse ones)
    let m4_to_test: Vec<u32> = if valid_m4.len() <= 32 {
        valid_m4.clone()
    } else {
        let step = valid_m4.len() / 32;
        (0..32).map(|i| valid_m4[i * step]).collect()
    };

    let mut rng2 = StdRng::seed_from_u64(seed.wrapping_add(1));

    for (m4_idx, &m4_val) in m4_to_test.iter().enumerate() {
        let trials_this = if m4_idx == 0 { max_trials } else { trials_per_m4 };
        eprintln!("  Testing msg1[4]=0x{m4_val:08x} ({} trials)...", trials_this);

        let mut w16_zero = 0u64;
        let mut w17_zero = 0u64;
        let mut w16w17_zero = 0u64;
        let mut collision_count = 0u64;

        for trial in 0..trials_this {
            total_trials += 1;

            let mut msg1 = [0u32; 16];
            msg1[0] = setup_msg[0];
            msg1[1] = setup_msg[1];
            msg1[2] = setup_msg[2];
            msg1[3] = x_base;
            msg1[4] = m4_val;
            for i in 5..16 { msg1[i] = rng2.r#gen(); }

            let mut msg2 = msg1;
            msg2[3] = y_base;

            // Run msg1 trajectory
            let mut a1_hist = vec![[IV[0], IV[1], IV[2], IV[3]]];
            let mut e1_hist = vec![[IV[4], IV[5], IV[6], IV[7]]];
            for t in 0..16 {
                let (a1n, e1n) = sha256_one_step(t, a1_hist[t], e1_hist[t], msg1[t]);
                a1_hist.push([a1n, a1_hist[t][0], a1_hist[t][1], a1_hist[t][2]]);
                e1_hist.push([e1n, e1_hist[t][0], e1_hist[t][1], e1_hist[t][2]]);
            }

            // Run msg2 trajectory with BMM at steps 4-15
            let mut a2_hist = vec![[IV[0], IV[1], IV[2], IV[3]]];
            let mut e2_hist = vec![[IV[4], IV[5], IV[6], IV[7]]];
            for t in 0..16 {
                let w2 = if t >= 4 {
                    compute_free_message_word(t, a1_hist[t + 1][0], a2_hist[t], e2_hist[t])
                } else {
                    msg2[t]
                };
                if t >= 4 { msg2[t] = w2; }
                let (a2n, e2n) = sha256_one_step(t, a2_hist[t], e2_hist[t], w2);
                a2_hist.push([a2n, a2_hist[t][0], a2_hist[t][1], a2_hist[t][2]]);
                e2_hist.push([e2n, e2_hist[t][0], e2_hist[t][1], e2_hist[t][2]]);
            }

            // Verify Δmsg[4] = -δ
            if trial == 0 {
                let dm4 = msg2[4].wrapping_sub(msg1[4]);
                eprintln!("    Verify: Δmsg[4] = 0x{dm4:08x} (expect 0x{neg_delta:08x}): {}",
                    if dm4 == neg_delta { "✓" } else { "MISMATCH!" });
            }

            // Expand and run steps 16-19
            let w1 = expand(&msg1, r);
            let w2_exp = expand(&msg2, r);
            for t in 16..r {
                let (a1n, e1n) = sha256_one_step(t, a1_hist[t], e1_hist[t], w1[t]);
                a1_hist.push([a1n, a1_hist[t][0], a1_hist[t][1], a1_hist[t][2]]);
                e1_hist.push([e1n, e1_hist[t][0], e1_hist[t][1], e1_hist[t][2]]);

                let (a2n, e2n) = sha256_one_step(t, a2_hist[t], e2_hist[t], w2_exp[t]);
                a2_hist.push([a2n, a2_hist[t][0], a2_hist[t][1], a2_hist[t][2]]);
                e2_hist.push([e2n, e2_hist[t][0], e2_hist[t][1], e2_hist[t][2]]);
            }

            let dw16 = w2_exp[16].wrapping_sub(w1[16]);
            let dw17 = w2_exp[17].wrapping_sub(w1[17]);
            let dw18 = w2_exp[18].wrapping_sub(w1[18]);
            let dw19 = w2_exp[19].wrapping_sub(w1[19]);

            if dw16 == 0 { w16_zero += 1; }
            if dw17 == 0 { w17_zero += 1; }
            if dw16 == 0 && dw17 == 0 {
                w16w17_zero += 1;
                // Check ΔW[18] and ΔW[19] freeness
                if trial < 100 || (dw18 != 0 || dw19 != 0) {
                    eprintln!("    [hit] trial {trial}: ΔW[16..19] = [0, 0, 0x{dw18:08x}, 0x{dw19:08x}]");
                }
            }

            let dist = collision_dist_r(r, &msg1, &msg2);
            if dist < best_dist {
                best_dist = dist;
                best_msg1 = msg1;
                best_msg2 = msg2;
                eprintln!("    trial {trial}: NEW best_dist={dist}");
            }
            if dist == 0 {
                collision_count += 1;
                total_collisions += 1;
                eprintln!("*** R=20 COLLISION FOUND at trial {trial} (m4=0x{m4_val:08x})! ***");
                eprintln!("  msg1: {:?}", msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>());
                eprintln!("  msg2: {:?}", msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>());
            }

            if trial > 0 && trial % 1_000_000 == 0 {
                eprintln!("    ... {trial}/{trials_this}: best_dist={best_dist}, w16w17_zero={w16w17_zero}");
            }
        }

        w16_zero_total += w16_zero;
        w17_zero_total += w17_zero;
        w16w17_zero_total += w16w17_zero;

        eprintln!("  m4=0x{m4_val:08x}: {collision_count} collisions, best_dist={best_dist}, w16w17_zero={w16w17_zero}/{trials_this}");

        if total_collisions > 0 && m4_idx > 0 { break; } // found some, can stop early
    }

    json!({
        "mode": "fcoll-r20",
        "r": r,
        "x_base": format!("0x{x_base:08x}"),
        "y_base": format!("0x{y_base:08x}"),
        "delta": format!("0x{delta:08x}"),
        "phase1_trials": phase1_trials,
        "phase1_setup_msg": setup_msg.iter().map(|w| format!("0x{w:08x}")).collect::<Vec<_>>(),
        "phase2_valid_m4_count": valid_m4.len(),
        "phase2_elapsed_secs": start.elapsed().as_secs_f64(),
        "phase3_total_trials": total_trials,
        "phase3_total_collisions": total_collisions,
        "best_dist": best_dist,
        "P_w16_zero": format!("{w16_zero_total}/{total_trials}"),
        "P_w17_zero": format!("{w17_zero_total}/{total_trials}"),
        "P_w16w17_zero": format!("{w16w17_zero_total}/{total_trials}"),
        "best_msg1": best_msg1.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "best_msg2": best_msg2.iter().map(|w| format!("{w:08x}")).collect::<Vec<_>>(),
        "elapsed_secs": start.elapsed().as_secs_f64(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_compute_free_message_word_roundtrip() {
        // For step 0 with standard IV, compute W_0 for a target a_0,
        // then verify the round function produces that a_0.
        let target_a: u32 = 0xdeadbeef;
        let a_prev = [IV[0], IV[1], IV[2], IV[3]];
        let e_prev = [IV[4], IV[5], IV[6], IV[7]];

        let w0 = compute_free_message_word(0, target_a, a_prev, e_prev);

        // Verify: run one step with this W_0
        let state = compress_words(&[w0], 1, IV);
        assert_eq!(state[0], target_a, "BMM roundtrip failed for step 0");
    }

    #[test]
    fn test_step_states_matches_compress() {
        let msg: [u32; 16] = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16];
        let w = expand(&msg, 19);
        let states = step_states(&w, 19);
        let full = compress_words(&w, 19, IV);

        // The final state should match
        assert_eq!(states[18].0, full[0], "a mismatch at final step");
        assert_eq!(states[18].1, full[4], "e mismatch at final step");
    }

    #[test]
    fn test_neutral_bits_exist() {
        let msg: [u32; 16] = [0x12345678; 16];
        let nb = find_neutral_bits(&msg, 19, 4);
        // At barrier 4, there should be many neutral bits (most of W_5..W_15
        // have no effect on steps 0..4)
        let count = nb.iter().filter(|n| n.barrier_step >= 4).count();
        assert!(count > 100, "expected many neutral bits at barrier 4, got {count}");
    }

    #[test]
    fn test_compute_e_from_a() {
        let msg: [u32; 16] = [0x11111111; 16];
        let w = expand(&msg, 1);
        let state = compress_words(&w, 1, IV);
        let a0 = state[0];
        let e0 = state[4];
        let a_prev = [IV[0], IV[1], IV[2], IV[3]];
        let computed_e0 = compute_e_from_a(a0, a_prev);
        assert_eq!(computed_e0, e0, "e computation mismatch");
    }

    #[test]
    fn test_addition_weight_zero_diffs() {
        // No XOR differences → weight 0, probability 1
        assert_eq!(addition_weight(0, 0, 0), 0);
    }

    #[test]
    fn test_addition_weight_nonzero() {
        // (0, 0, 1): γ ≠ α ⊕ β but still possible through carry
        // Weight should be positive (low probability)
        let w = addition_weight(0, 0, 1);
        assert!(w > 0, "xdp+(0,0→1) should have positive weight, got {w}");
    }

    #[test]
    fn test_sigma_xor_linearity() {
        // σ₀ and σ₁ should be GF(2)-linear
        let a = 0xdeadbeefu32;
        let b = 0x12345678u32;
        assert_eq!(
            sigma0_xor(a ^ b),
            sigma0_xor(a) ^ sigma0_xor(b),
            "σ₀ should be GF(2)-linear"
        );
        assert_eq!(
            sigma1_xor(a ^ b),
            sigma1_xor(a) ^ sigma1_xor(b),
            "σ₁ should be GF(2)-linear"
        );
    }

    #[test]
    fn test_expansion_invisible_zero_expansion() {
        // A single-bit difference in an expansion-invisible word
        // should produce zero XOR expansion for R=19
        let invisible_words: Vec<usize> = vec![4, 5, 6, 7, 8, 12, 13];
        for &w_idx in &invisible_words {
            let mut dw = [0u32; 16];
            dw[w_idx] = 1; // single bit
            let mut exp = dw.to_vec();
            for t in 16..19 {
                let s0 = sigma0_xor(exp[t - 15]);
                let s1 = sigma1_xor(exp[t - 2]);
                exp.push(exp[t - 16] ^ s0 ^ exp[t - 7] ^ s1);
            }
            for t in 16..19 {
                assert_eq!(exp[t], 0,
                    "W[{w_idx}] should be expansion-invisible for R=19, but ΔW[{t}] = {:#x}", exp[t]);
            }
        }
    }
}
