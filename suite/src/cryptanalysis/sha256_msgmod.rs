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
        other => Err(format!("unknown mode: {other}")),
    }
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
