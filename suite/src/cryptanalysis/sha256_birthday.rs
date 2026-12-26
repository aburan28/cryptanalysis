//! Birthday collision search for step-reduced SHA-256.
//!
//! For `R`-step compression, the collision condition is that 4 state words
//! (`a[R-4..R]` and `e[R-4..R]`) agree — 128 bits. Birthday bound is `2^64`.
//!
//! For small differences we can do better: a *near-collision* search that
//! matches on fewer bits and then checks whether a full collision exists in
//! the neighbourhood.
//!
//! Strategy: randomize the first N head words, fix the rest, and hash into
//! a table keyed by the collision window. When a table hit occurs, the two
//! messages form a collision.

use std::collections::HashMap;
use std::time::{Duration, Instant};

use rand::Rng;
use rand::rngs::StdRng;
use rand::SeedableRng;

use super::sha256_trail_cnf::{IV, K, expand, compress_words};

/// Truncated state: only the collision-window words, as a hashable key.
#[derive(Debug, Clone, Copy, Hash, PartialEq, Eq)]
struct WindowKey {
    vals: [u32; 8],
}

fn collision_window(w16: &[u32; 16], r: usize) -> WindowKey {
    let w = expand(w16, r);
    let [a, b, c, d, e, f, g, h] = compress_words(&w, r, IV);
    // collision window: last 4 (a,e) pairs = (a[r-1], a[r-2], a[r-3], a[r-4], e[r-1]..e[r-4])
    // But compress_words returns (a,b,c,d,e,f,g,h) = (a[r-1], a[r-2], a[r-3], a[r-4], e[r-1], e[r-2], e[r-3], e[r-4])
    // All 8 words must match for a collision
    WindowKey { vals: [a, b, c, d, e, f, g, h] }
}

/// A partial window for near-collision search (match first `n` words only).
fn partial_window(w16: &[u32; 16], r: usize, n_words: usize) -> u64 {
    let w = expand(w16, r);
    let st = compress_words(&w, r, IV);
    let mut h = 0u64;
    for i in 0..n_words.min(8) {
        h ^= (st[i] as u64).rotate_left((i as u32) * 8);
    }
    h
}

/// Collision on `n_match` truncated bits (hash table bucket).
fn truncated_window(w16: &[u32; 16], r: usize, n_bits: u32) -> u64 {
    let w = expand(w16, r);
    let st = compress_words(&w, r, IV);
    let mask = if n_bits >= 64 { u64::MAX } else { (1u64 << n_bits) - 1 };
    let mut h = 0u64;
    for i in 0..8 {
        h ^= (st[i] as u64).rotate_left((i as u32) * 8);
    }
    h & mask
}

pub struct BirthdayResult {
    pub m1: [u32; 16],
    pub m2: [u32; 16],
    pub trials: u64,
    pub time_s: f64,
    pub collision: bool,
    pub near_collision_bits: u32,
}

/// Full birthday search on the 128-bit collision window.
/// Expected to find a collision after ~2^64 trials — infeasible for full
/// window, but useful for partial (truncated) collisions.
pub fn birthday_search(
    r: usize,
    n_match_bits: u32,
    max_trials: u64,
    timeout: Duration,
    seed: u64,
) -> BirthdayResult {
    let mut rng = StdRng::seed_from_u64(seed);
    let t0 = Instant::now();
    let mut table: HashMap<u64, [u32; 16]> = HashMap::new();

    for trial in 0..max_trials {
        if trial % 100_000 == 0 && t0.elapsed() >= timeout {
            return BirthdayResult {
                m1: [0; 16],
                m2: [0; 16],
                trials: trial,
                time_s: t0.elapsed().as_secs_f64(),
                collision: false,
                near_collision_bits: 0,
            };
        }

        let mut msg = [0u32; 16];
        for w in &mut msg {
            *w = rng.gen();
        }

        let key = truncated_window(&msg, r, n_match_bits);

        if let Some(prev) = table.get(&key) {
            if *prev != msg {
                // Check full collision
                let full1 = collision_window(prev, r);
                let full2 = collision_window(&msg, r);
                let is_full = full1 == full2;
                let matching_bits = if is_full {
                    128
                } else {
                    // Count matching bits
                    let mut mb = 0u32;
                    for i in 0..8 {
                        mb += (!(full1.vals[i] ^ full2.vals[i])).count_ones();
                    }
                    mb
                };

                return BirthdayResult {
                    m1: *prev,
                    m2: msg,
                    trials: trial + 1,
                    time_s: t0.elapsed().as_secs_f64(),
                    collision: is_full,
                    near_collision_bits: matching_bits,
                };
            }
        } else {
            table.insert(key, msg);
        }
    }

    BirthdayResult {
        m1: [0; 16],
        m2: [0; 16],
        trials: max_trials,
        time_s: t0.elapsed().as_secs_f64(),
        collision: false,
        near_collision_bits: 0,
    }
}

/// Multi-round birthday: search for near-collisions at increasing bit widths.
/// At `b` bits, birthday bound is 2^(b/2). For b=32, need ~2^16 = 65K trials.
/// For b=48, need ~2^24 = 16M trials. For b=64, need ~2^32 = 4G trials.
pub fn progressive_birthday(
    r: usize,
    max_bits: u32,
    timeout: Duration,
    seed: u64,
) -> Vec<BirthdayResult> {
    let mut results = Vec::new();
    for bits in [16, 24, 32, 40, 48, 56, 64] {
        if bits > max_bits {
            break;
        }
        let budget = 1u64 << (bits / 2 + 2); // 4x birthday bound
        let remaining = timeout.saturating_sub(Duration::from_secs_f64(
            results.iter().map(|r: &BirthdayResult| r.time_s).sum(),
        ));
        if remaining < Duration::from_secs(1) {
            break;
        }
        let res = birthday_search(r, bits, budget, remaining, seed + bits as u64);
        let found = res.collision || res.near_collision_bits >= bits;
        results.push(res);
        if !found {
            break;
        }
    }
    results
}

/// CLI entry point for birthday search.
pub fn run_birthday(r: usize, bits: u32, timeout_s: f64, seed: u64) -> serde_json::Value {
    let timeout = Duration::from_secs_f64(timeout_s);
    let results = progressive_birthday(r, bits, timeout, seed);

    let entries: Vec<serde_json::Value> = results
        .iter()
        .map(|r| {
            serde_json::json!({
                "trials": r.trials,
                "time_s": r.time_s,
                "collision": r.collision,
                "near_collision_bits": r.near_collision_bits,
            })
        })
        .collect();

    let last = results.last();
    serde_json::json!({
        "method": "birthday",
        "steps": r,
        "target_bits": bits,
        "results": entries,
        "best_near_collision_bits": last.map(|r| r.near_collision_bits).unwrap_or(0),
        "total_trials": results.iter().map(|r| r.trials).sum::<u64>(),
        "total_time_s": results.iter().map(|r| r.time_s).sum::<f64>(),
    })
}
