//! A 25-step SHA-256 semi-free-start collision from one dense-difference
//! local collision placed at step 8 (WP9, round 3b). `[pcc:unverified]`
//!
//! Notation: `A_t`, `E_t` are the values written into registers `a` and `e`
//! by step `t` (so before step `t` the state is `a = A_{t-1}, b = A_{t-2},
//! c = A_{t-3}, d = A_{t-4}, e = E_{t-1}, f = E_{t-2}, g = E_{t-3},
//! h = E_{t-4}`), `d_t = W'_t - W_t` the modular message-word difference and
//! `Delta F(x) = F(x') - F(x)` for a value `x` and its partner `x'`.
//!
//! # Which supports the message schedule allows ([`schedule_reach`])
//!
//! For `t >= 16`,
//! `d_t = Delta sigma1(W_{t-2}) + d_{t-7} + Delta sigma0(W_{t-15}) + d_{t-16}`.
//! `sigma0` and `sigma1` are bijections, so `Delta sigma(W_i) != 0` exactly
//! when `d_i != 0`. If the words that differ are a set `S`, a word
//! `t >= 16` outside `S` whose four inputs contain exactly one member of `S`
//! is forced to differ, and a word in `S` with no input in `S` cannot differ.
//! [`schedule_reach`] returns the first forced `t`, an upper bound for the
//! number of steps; it is a necessary condition only (two or more nonzero
//! inputs must still cancel).
//!
//! A single 9-step local collision at `s` means: the states are equal before
//! step `s` and after step `s + 8`, the message differences are confined to
//! `W_s..W_{s+8}`, and `s + 8` is in `S` (forced, because `Delta E_{s+4} =
//! Delta A_s = delta`), as is `s`. [`single_lc_bound`] checks every start 0
//! to 19 and every subset of the seven inner words: the largest bound is
//! **25** (attained for instance by `S = {8, 9, 11, 16}` and
//! `S = {6, 7, 8, 9, 14}`). An independent review checked a stronger,
//! support-only statement (no test in the crate): the schedule-reach bound is
//! 25 for ANY support of span at most 9, at any start 0 to 39 and any subset,
//! endpoints not required; it does not depend on the state path. So no
//! single local collision of this kind (any `delta`, any register values)
//! gives a semi-free-start collision on 26 or more steps; that is a limit of
//! the family, not of SHA-256.
//!
//! # The 25-step path
//!
//! Start `s = 8`, `S = {8, 9, 11, 16}` (`W_16` differs through the
//! schedule, `W_10, W_12..W_15` do not). The schedule conditions for steps
//! `16..=24` reduce to
//!
//! * `t = 16`: `d_16 = d_9`, and the local collision forces `d_16 = -delta`,
//!   so `d_9 = -delta`;
//! * `t = 18`: `Delta sigma1(W_16) + d_11 = 0` (`W_16' = W_16 - delta`);
//! * `t = 23`: `Delta sigma0(W_8) = delta` (`W_8' = W_8 + delta`);
//! * `t = 24`: `Delta sigma0(W_9) = -delta` (`W_9' = W_9 - delta`);
//! * `t = 25`: `d_25 = d_9 = -delta != 0`, so 25 is the end.
//!
//! The `sigma0` conditions have no solution for `delta = +-2^j`
//! ([`super::semi_free_start::sigma0_diff_solutions`]). `delta = 0x27f42515`
//! is the unique nonzero fixed point of `sigma0` (a 2^32 scan over `delta`
//! with `x = 0` found one nonzero solution; `rank(sigma0 + I) = 31` over
//! GF(2), so the fixed-point space is 1-dimensional and has exactly one
//! nonzero point), so `x = 0` solves `Delta sigma0(x) =
//! delta`; the full scan over `x` for this `delta` finds 434 solutions. We
//! take `W_8 = 0` and `W_9 = delta` (so `W_9' = 0`).
//!
//! **Register differences.** `Delta A_t = delta` for `t = s` only;
//! `Delta E_s = delta`, `Delta E_{s+1} = eps1`, `Delta E_{s+2} = eps2`,
//! `Delta E_{s+3} = eps3`, `Delta E_{s+4} = delta`, all others zero, with
//! `eps1 = -(Delta Sigma0(A_s) + Delta Maj(A_s, A_{s-1}, A_{s-2}))`,
//! `eps2 = -Delta Maj(A_{s+1}, A_s, A_{s-1})`,
//! `eps3 = -Delta Maj(A_{s+2}, A_{s+1}, A_s)`. The corrections are then
//! `d_{s+k} = Delta T1_{s+k} - Delta E_{s+k-4} - Delta Sigma1(E_{s+k-1}) -
//! Delta Ch(E_{s+k-1}, E_{s+k-2}, E_{s+k-3})`. The conditions used:
//!
//! * `A_{s+1} = A_{s-1} = A_{s+2} = alpha` gives `eps2 = eps3 = 0`;
//! * `eps1 = -delta`: `Delta Sigma0(A_s) + Delta_m(A_s) = delta` with
//!   `m = A_{s-1} xor A_{s-2}`, where `Delta_m(x) = (x' & m) - (x & m)`
//!   (`Maj(x, b, c) = (b & c) + (x & (b xor c))`); for a random `A_s` the
//!   mask `m` is determined bit by bit (a signed-digit check);
//! * `E_{s+3} = 0`: `d_{s+4} = -delta - eps1 = 0`;
//! * `E_{s+5} = 0`, `E_{s+6} = -1`: `d_{s+6} = d_{s+7} = 0`;
//! * `d_{s+5} = 0`: `Delta Sigma1(E_{s+4}) - Delta_{E_{s+2}}(E_{s+4}) = delta`,
//!   which fixes `E_{s+2}` on the bits where `E_{s+4}` changes; and
//!   `E_{s+2} = A_{s-2} - Sigma0(alpha)` (from the step relation), met by
//!   sampling `alpha` and the free bits of `m`;
//! * `d_{s+1} = -delta`: `Delta Sigma1(E_s) + Delta Ch(E_s, E_{s-1}, E_{s-2}) = 0`;
//! * `d_{s+2} = 0`: `Delta Sigma1(E_{s+1}) + Delta Ch(E_{s+1}, E_s, E_{s-1}) = 0`;
//!   both solved for the masks `E_{s-1}, E_{s-2}` by signed digits;
//! * `d_{s+3} = -c` with `c = Delta Ch(E_{s+2}, E_{s+1}, E_s)` must equal
//!   `-Delta sigma1(W_16)`: `c` is tested against a bitmap of the image of
//!   `w -> sigma1(w - delta) - sigma1(w)` (2^32 bits, 512 MiB) and `W_16` is
//!   recovered by a scan.
//!
//! The constraints on `W_8` and `W_9` are absorbed by the state before step
//! 8 (`A_{s-4}, E_{s-4}, A_{s-3}, E_{s-3}` take whatever values the chosen
//! `A_s, E_s, A_{s+1}, E_{s+1}` require), `W_16` and `W_17..W_23` are free
//! (no register condition after step `s + 6`), `W_0..W_7` are obtained by
//! running the schedule backwards from `W_8..W_23`, and the chaining value
//! by running the steps backwards. Message 2 is message 1 plus `d_8 =
//! delta`, `d_9 = -delta`, `d_11 = -c`.
//!
//! Phase 4 samples pairs `(E_s, E_{s+1})` until `d_{s+1} = -delta` and
//! `d_{s+2} = 0` are solvable and, for one of 4096 precomputed `E_{s+2}`
//! candidates, `c` lies in the image. (A first version with a single
//! `E_{s+2}` needed 8.3e7 pairs for one seed and over 2.4e9 for another: the
//! image of the `sigma1` difference is small, and which `c` values occur
//! depends on `E_{s+2}`.)
//!
//! # Measured (development host, shared, one run, not a benchmark)
//!
//! [`sfs25_dense_lc`]`(1)`, release, rayon on the shared 4-core host
//! (`construct_25_step_pair`): 96 s in all; 15,127 samples for `eps1`,
//! 2^22 samples of `E_{s+4}`, 2^26 samples of `alpha` for the 4096
//! `E_{s+2}` candidates, bitmap 30.5 s, phase 4 13.6 s (2.17e8 pairs),
//! `W_16` scan 51.4 s; a second run reproduced the same pair (asserted) in
//! 60 s (bitmap 30.0 s, phase 4 6.1 s, scan 24.1 s). Peak memory is the
//! 512 MiB bitmap. The pair is
//! pinned in `pinned_dense_pair_collides_at_25_not_26`: it collides after
//! 25 steps (IR, crate `u32` reference and a standalone SHA-256 with its own
//! constants) and differs after 26 (`d_25 = -delta`). An earlier C
//! prototype of the same construction (scratch, not in the crate) also
//! produced 25-step pairs for seeds 1 and 2.

//! # Path-pinned SAT (direction 3), measured
//!
//! `sat_path_pinned_25` (ignored): the 25-step path given to
//! [`sfs_by_sat_path`](super::semi_free_start::sfs_by_sat_path) with the
//! exact differences `d_8, d_9, d_11` and every register equality, chaining
//! value and words free, seed 1, 1M-conflict budget, one run each: with the
//! nine register values of the pinned pair forced, **Sat** after 212,649
//! conflicts (13.9 s; the pair passed the three-way check, so the solver
//! found its own `W_8, W_9` with the `sigma0` cancellations and `W_16` with
//! the `sigma1` one); without them, `Unknown` after 1M conflicts (101 s).
//! As in round 2, the solver needs the register values.
//!
//! # Beyond 25: a 27-step path that was derived but not constructed
//!
//! The 25 bound assumes a single 9-step local collision. Letting the state
//! difference span ten steps (screened over all spans 8..15 and all supports
//! with the elimination check described in `semi_free_start`; scratch
//! script) gives the support `{4, 12, 13}` with schedule bound **27**. It was
//! chosen by an elimination screen because it has only two schedule
//! conditions; a support-only bound reaches 28 at span 10 (for example
//! `{8, 9, 10, 11, 12, 16, 17}`), so 27 is not the best support-only bound at
//! span 10. The two conditions are `d_13 = -d_4` and `Delta sigma0(W_4) =
//! -d_12` (`W_4` also feeds `W_19` and `W_20`, which are the two schedule
//! conditions, but no register condition after step 13 depends on it, so the
//! second is met by choosing `W_4`
//! from the image of `x -> sigma0(x + delta) - sigma0(x)` and absorbing it in
//! `h`; no `sigma0` fixed point is needed). Requiring all registers equal
//! after step 13 forces `Delta A_t = 0` for `t >= 6` and, from `d_13 = -d_4`,
//! `Delta A_4 = Delta A_5 = delta` (a double perturbation). With `tau5 =
//! Delta T2_5`, `tau6 = Delta T2_6`, `tau7 = Delta Maj(A_6, A_5, A_4)`,
//! `tau8 = Delta Maj(A_7, A_6, A_5)`, the register differences are
//! `Delta E = (delta, delta - tau5, -tau6, -tau7, delta - tau8, delta)` on
//! `E_4..E_9`. The choice `tau5 = delta, tau6 = tau7 = 0, tau8 = -delta`
//! leaves only `E_4 (delta), E_8 (2 delta), E_9 (delta)` and turns
//! `d_5..d_11 = 0` into mask equations of the kind solved above (scratch C
//! implementation). It stopped on the `A` side: for `delta = 0x27f42515`,
//! sampled rates were about `2^-17` for `tau8 = -delta` alone, `2^-15..2^-18`
//! for `tau6 = 0` and `2^-7` for `tau7 = 0` (random `A_5`, one `A_4`), but
//! among `2^20` and `2^24` pairs drawn from lists of `A_4` meeting `tau5`
//! and `A_5` meeting `tau8`, neither `tau6` nor `tau7` held once, so the
//! conditions are strongly dependent and this target choice may be
//! infeasible; for the 33 of 60 random `delta` (weights 1..29) where an
//! `A_4` meeting `tau5` turned up in `2^16` samples, no `A_5` out of `2^18`
//! met `tau6, tau7, tau8` together. SAT with the same register
//! equalities (`sat_path_27_double_perturbation`, 27 steps, and
//! `sat_local_27`, the 14-step local part) returned `Unknown` after 1M
//! conflicts in every run (27 steps: 117 s free `delta`, 105 s pinned; 14
//! steps: pinned/free `delta`, seeds 1 and 2: 106, 138, 133, 131 s). Other `tau`
//! targets (non-zero `Delta E_5..E_7`) were not tried. Recorded in
//! `problems/sha256-sfs-beyond-25-steps.md`.

use super::local_collision::Sha2Params;
use super::semi_free_start::{verify, SfsCollision};
use rayon::prelude::*;
use std::time::Instant;

/// The nonzero fixed point of `sigma0` used as the perturbation.
pub const DELTA: u32 = 0x27f4_2515;

/// Start of the local collision.
pub const START: usize = 8;

const K: [u32; 64] = [
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
];

fn big0(x: u32) -> u32 {
    x.rotate_right(2) ^ x.rotate_right(13) ^ x.rotate_right(22)
}
fn big1(x: u32) -> u32 {
    x.rotate_right(6) ^ x.rotate_right(11) ^ x.rotate_right(25)
}
fn sig0(x: u32) -> u32 {
    x.rotate_right(7) ^ x.rotate_right(18) ^ (x >> 3)
}
fn sig1(x: u32) -> u32 {
    x.rotate_right(17) ^ x.rotate_right(19) ^ (x >> 10)
}
fn ch(x: u32, y: u32, z: u32) -> u32 {
    (x & y) ^ (!x & z)
}
fn maj(x: u32, y: u32, z: u32) -> u32 {
    (x & y) ^ (x & z) ^ (y & z)
}

/// First `t >= 16` at which the schedule forces a difference when exactly
/// the words in `support` differ (see the module docs), or `None` if a
/// support word `>= 16` has no differing input (it cannot differ). The value
/// is an upper bound on the number of steps a pair with this support can
/// collide on, and it is `64` if nothing is forced.
pub fn schedule_reach(support: &[usize]) -> Option<usize> {
    let inside = |i: isize| i >= 0 && support.contains(&(i as usize));
    for t in 16..64usize {
        let ti = t as isize;
        let k = [ti - 2, ti - 7, ti - 15, ti - 16]
            .iter()
            .filter(|&&i| inside(i))
            .count();
        if support.contains(&t) {
            if k == 0 {
                return None;
            }
        } else if k == 1 {
            return Some(t);
        }
    }
    Some(64)
}

/// Exhaustive over single 9-step local collisions: starts `0..20`, every
/// subset of the seven inner words. Returns the largest
/// [`schedule_reach`] that exceeds the last support word, and the supports
/// attaining it.
pub fn single_lc_bound() -> (usize, Vec<Vec<usize>>) {
    let mut best = 0;
    let mut arg = Vec::new();
    for s in 0..20usize {
        for mask in 0u32..128 {
            let mut sup = vec![s];
            sup.extend((0..7).filter(|i| mask >> i & 1 == 1).map(|i| s + 1 + i));
            sup.push(s + 8);
            if let Some(n) = schedule_reach(&sup) {
                if n <= s + 8 {
                    continue;
                }
                if n > best {
                    best = n;
                    arg.clear();
                }
                if n == best {
                    arg.push(sup);
                }
            }
        }
    }
    (best, arg)
}

/// If `r = sum_{i in mask} sgn_i 2^i` for some mask inside the bits where
/// `v` and `v + dl` differ (`sgn_i = +1` where `v + dl` has the bit), that
/// mask (it is unique).
fn digits01(v: u32, dl: u32, mut r: u32) -> Option<u32> {
    let vp = v.wrapping_add(dl);
    let x = v ^ vp;
    let mut m = 0u32;
    for i in 0..32 {
        if r >> i & 1 == 1 {
            if x >> i & 1 == 0 {
                return None;
            }
            m |= 1 << i;
            if vp >> i & 1 == 1 {
                r = r.wrapping_sub(1 << i);
            } else {
                r = r.wrapping_add(1 << i);
            }
        }
    }
    (r == 0).then_some(m)
}

/// Digits `c_i in {-1, 0, 1}` (allowed set per bit: bit 0 = -1, bit 1 = 0,
/// bit 2 = +1) on the bits of `x` with `sum c_i sgn_i 2^i = r`.
fn digits_dfs(vp: u32, x: u32, r: u32, i: usize, allowed: &[u8; 32], c: &mut [i8; 32]) -> bool {
    if i == 32 {
        return r == 0;
    }
    if r >> i & 1 == 0 {
        if x >> i & 1 == 1 && allowed[i] & 2 == 0 {
            return false;
        }
        c[i] = 0;
        return digits_dfs(vp, x, r, i + 1, allowed, c);
    }
    if x >> i & 1 == 0 {
        return false;
    }
    let sg: i64 = if vp >> i & 1 == 1 { 1 } else { -1 };
    for cc in [-1i8, 1] {
        if allowed[i] & (if cc < 0 { 1 } else { 4 }) == 0 {
            continue;
        }
        c[i] = cc;
        let r2 = r.wrapping_sub(((cc as i64 * sg) as u32).wrapping_mul(1 << i));
        if digits_dfs(vp, x, r2, i + 1, allowed, c) {
            return true;
        }
    }
    false
}

fn splitmix(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// Deterministic 32-bit value for `(seed, stream, index)`.
fn rnd(seed: u64, stream: u64, i: u64) -> u32 {
    (splitmix(splitmix(seed ^ stream.wrapping_mul(0x1000_0000_01b3)) ^ i) >> 16) as u32
}

/// Everything the construction chose, for the record.
#[derive(Clone, Debug)]
pub struct DenseLcReport {
    /// The pair (25 steps).
    pub collision: SfsCollision,
    /// `A_s`, `m`, `alpha`, `E_{s-2}, E_{s-1}, E_s, E_{s+1}, E_{s+2}, E_{s+4}`.
    pub registers: [u32; 9],
    /// `c = Delta Ch(E_{s+2}, E_{s+1}, E_s)` (so `d_11 = -c`) and `W_16`.
    pub c_and_w16: (u32, u32),
    /// Trials of the four sampling phases (`eps1`; `E_{s+4}` samples;
    /// `alpha` samples for the 4096 `E_{s+2}` candidates; phase-4 pairs
    /// `(E_s, E_{s+1})`).
    pub trials: [u64; 4],
    /// Wall-clock seconds: total, bitmap, phase 4, `W_16` scan.
    pub seconds: [f64; 4],
}

fn phase4_trial(seed: u64, i: u64) -> Option<[u32; 4]> {
    let dl = DELTA;
    let e0 = rnd(seed, 10, i);
    let e1 = rnd(seed, 11, i);
    let (e0p, e1p) = (e0.wrapping_add(dl), e1.wrapping_sub(dl));
    // d_{s+2} = 0: Delta_z(E_{s+1}) = Delta Sigma1(E_{s+1}) + K, z = E_{s-1}
    let kk = (e1p & e0p).wrapping_sub(e1 & e0);
    let need = big1(e1p).wrapping_sub(big1(e1)).wrapping_add(kk);
    let zz = digits01(e1, dl.wrapping_neg(), need)?;
    let x1 = e1 ^ e1p;
    // d_{s+1} = -delta: Delta Sigma1(E_s) + sum c_i sgn_i 2^i = 0, c_i = y_i - z_i
    let mut allowed = [7u8; 32];
    for (b, a) in allowed.iter_mut().enumerate() {
        if x1 >> b & 1 == 1 {
            *a = if zz >> b & 1 == 1 { 4 | 2 } else { 1 | 2 };
        }
    }
    let x0 = e0 ^ e0p;
    let r = big1(e0p).wrapping_sub(big1(e0)).wrapping_neg();
    let mut c = [0i8; 32];
    if !digits_dfs(e0p, x0, r, 0, &allowed, &mut c) {
        return None;
    }
    let free = rnd(seed, 12, i);
    let free2 = rnd(seed, 13, i);
    let (mut em1, mut em2) = (0u32, 0u32);
    for b in 0..32 {
        let fixed_y = (x1 >> b & 1 == 1).then_some(zz >> b & 1);
        let (y, z) = match (x0 >> b & 1 == 1, c[b]) {
            (true, 1) => (1, 0),
            (true, -1) => (0, 1),
            (true, _) => {
                let y = fixed_y.unwrap_or(free >> b & 1);
                (y, y)
            }
            (false, _) => (fixed_y.unwrap_or(free >> b & 1), free2 >> b & 1),
        };
        em1 |= y << b;
        em2 |= z << b;
    }
    let ok1 = big1(e0p)
        .wrapping_sub(big1(e0))
        .wrapping_add(ch(e0p, em1, em2).wrapping_sub(ch(e0, em1, em2)));
    let ok2 = big1(e1p)
        .wrapping_sub(big1(e1))
        .wrapping_add(ch(e1p, e0p, em1).wrapping_sub(ch(e1, e0, em1)));
    if ok1 != 0 || ok2 != 0 {
        return None;
    }
    Some([e0, e1, em1, em2])
}

/// Build the 25-step pair of the module docs. Deterministic in `seed`.
/// Uses a 512 MiB bitmap (one sequential pass over `2^32`) and a parallel
/// scan over `2^32` for `W_16`.
pub fn sfs25_dense_lc(seed: u64) -> DenseLcReport {
    let t0 = Instant::now();
    let dl = DELTA;
    let s = START;
    let (w8, w9) = (0u32, dl);
    let mut trials = [0u64; 4];
    // eps1 = -delta
    let (a_s, m) = (0u64..)
        .find_map(|i| {
            trials[0] = i + 1;
            let a = rnd(seed, 1, i);
            let r = dl.wrapping_sub(big0(a.wrapping_add(dl)).wrapping_sub(big0(a)));
            digits01(a, dl, r).map(|m| (a, m))
        })
        .unwrap();
    let xa = a_s ^ a_s.wrapping_add(dl);
    // d_{s+5} = 0: among 2^22 samples keep the E_{s+4} whose change set is
    // smallest (fewest bits of E_{s+2} fixed)
    trials[1] = 1 << 22;
    let (e4, zb) = (0u64..1 << 22)
        .into_par_iter()
        .filter_map(|i| {
            let e = rnd(seed, 2, i);
            let r = big1(e.wrapping_add(dl))
                .wrapping_sub(big1(e))
                .wrapping_sub(dl);
            digits01(e, dl, r).map(|z| ((e ^ e.wrapping_add(dl)).count_ones(), i, e, z))
        })
        .min()
        .map(|(_, _, e, z)| (e, z))
        .unwrap();
    let xe4 = e4 ^ e4.wrapping_add(dl);
    // up to N_ES2 candidates (alpha, m, E_{s+2}) with E_{s+2} = zb on xe4
    const N_ES2: usize = 4096;
    let mut cands: Vec<(u32, u32, u32)> = Vec::new();
    for chunk in 0u64.. {
        const CH: u64 = 1 << 24;
        let mut got: Vec<(u64, (u32, u32, u32))> = (chunk * CH..(chunk + 1) * CH)
            .into_par_iter()
            .filter_map(|i| {
                let alpha = rnd(seed, 3, i);
                let mfull = (m & xa) | (rnd(seed, 4, i) & !xa);
                let es2 = (alpha ^ mfull).wrapping_sub(big0(alpha));
                (es2 & xe4 == zb).then_some((i, (alpha, mfull, es2)))
            })
            .collect();
        got.sort_by_key(|x| x.0);
        cands.extend(got.into_iter().map(|x| x.1));
        trials[2] = (chunk + 1) * CH;
        if cands.len() >= N_ES2 {
            cands.truncate(N_ES2);
            break;
        }
    }
    // image of w -> sigma1(w - delta) - sigma1(w)
    let tb = Instant::now();
    let mut bitmap = vec![0u64; 1usize << 26];
    for w in 0..=u32::MAX {
        let c = sig1(w.wrapping_sub(dl)).wrapping_sub(sig1(w));
        bitmap[(c >> 6) as usize] |= 1 << (c & 63);
    }
    let t_bitmap = tb.elapsed().as_secs_f64();
    let tp = Instant::now();
    const CHUNK: u64 = 1 << 22;
    let mut found = None;
    for chunk in 0u64.. {
        let hit = (chunk * CHUNK..(chunk + 1) * CHUNK)
            .into_par_iter()
            .filter_map(|i| {
                let [e0, e1, em1, em2] = phase4_trial(seed, i)?;
                let (e0p, e1p) = (e0.wrapping_add(dl), e1.wrapping_sub(dl));
                cands
                    .iter()
                    .enumerate()
                    .find_map(|(j, &(alpha, mfull, es2))| {
                        let c = ch(es2, e1p, e0p).wrapping_sub(ch(es2, e1, e0));
                        (bitmap[(c >> 6) as usize] >> (c & 63) & 1 == 1).then_some((
                            i,
                            j,
                            [e0, e1, em1, em2, c, alpha, mfull, es2],
                        ))
                    })
            })
            .min_by_key(|x| (x.0, x.1));
        if let Some((i, _, r)) = hit {
            trials[3] = i + 1;
            found = Some(r);
            break;
        }
    }
    drop(bitmap);
    let [e0, e1, em1, em2, cval, alpha, mfull, es2] = found.unwrap();
    let t_phase4 = tp.elapsed().as_secs_f64();
    let tw = Instant::now();
    let w16 = (0u64..1 << 32)
        .into_par_iter()
        .find_first(|&w| {
            let w = w as u32;
            sig1(w.wrapping_sub(dl)).wrapping_sub(sig1(w)) == cval
        })
        .unwrap() as u32;
    let t_w16 = tw.elapsed().as_secs_f64();

    // assemble: arrays indexed by t + 8
    let mut a = [0u32; 32];
    let mut e = [0u32; 32];
    let ix = |t: isize| (t + 8) as usize;
    let si = s as isize;
    a[ix(si)] = a_s;
    a[ix(si - 1)] = alpha;
    a[ix(si - 2)] = alpha ^ mfull;
    a[ix(si + 1)] = alpha;
    e[ix(si - 2)] = em2;
    e[ix(si - 1)] = em1;
    e[ix(si)] = e0;
    e[ix(si + 1)] = e1;
    e[ix(si + 2)] = es2;
    e[ix(si + 3)] = 0;
    e[ix(si + 4)] = e4;
    e[ix(si + 5)] = 0;
    e[ix(si + 6)] = u32::MAX;
    let mut w = [0u32; 64];
    w[s] = w8;
    w[s + 1] = w9;
    // steps s+1 then s: absorb W_{s+1}, W_s into the state before step s
    for t in [si + 1, si] {
        let t2 = big0(a[ix(t - 1)]).wrapping_add(maj(a[ix(t - 1)], a[ix(t - 2)], a[ix(t - 3)]));
        let t1 = a[ix(t)].wrapping_sub(t2);
        a[ix(t - 4)] = e[ix(t)].wrapping_sub(t1);
        e[ix(t - 4)] = t1
            .wrapping_sub(big1(e[ix(t - 1)]))
            .wrapping_sub(ch(e[ix(t - 1)], e[ix(t - 2)], e[ix(t - 3)]))
            .wrapping_sub(K[t as usize])
            .wrapping_sub(w[t as usize]);
    }
    for t in si + 2..=si + 6 {
        let t2 = big0(a[ix(t - 1)]).wrapping_add(maj(a[ix(t - 1)], a[ix(t - 2)], a[ix(t - 3)]));
        let t1 = e[ix(t)].wrapping_sub(a[ix(t - 4)]);
        a[ix(t)] = t1.wrapping_add(t2);
        w[t as usize] = t1
            .wrapping_sub(e[ix(t - 4)])
            .wrapping_sub(big1(e[ix(t - 1)]))
            .wrapping_sub(ch(e[ix(t - 1)], e[ix(t - 2)], e[ix(t - 3)]))
            .wrapping_sub(K[t as usize]);
    }
    assert_eq!(
        a[ix(si + 2)],
        alpha,
        "E_(s+2) consistent with A_(s+2) = alpha"
    );
    w[s + 7] = rnd(seed, 20, 0);
    w[16] = w16;
    for (k, wt) in w.iter_mut().enumerate().take(24).skip(17) {
        *wt = rnd(seed, 21, k as u64);
    }
    for t in (16..24).rev() {
        w[t - 16] = w[t]
            .wrapping_sub(sig1(w[t - 2]))
            .wrapping_sub(w[t - 7])
            .wrapping_sub(sig0(w[t - 15]));
    }
    // run steps 7..0 backwards from the state after step 7
    let mut ab = [0u32; 16];
    let mut eb = [0u32; 16];
    let jx = |t: isize| (t + 4) as usize;
    for k in 4..=7isize {
        ab[jx(k)] = a[ix(k)];
        eb[jx(k)] = e[ix(k)];
    }
    for t in (0..=7isize).rev() {
        let t2 = big0(ab[jx(t - 1)]).wrapping_add(maj(ab[jx(t - 1)], ab[jx(t - 2)], ab[jx(t - 3)]));
        let t1 = ab[jx(t)].wrapping_sub(t2);
        ab[jx(t - 4)] = eb[jx(t)].wrapping_sub(t1);
        eb[jx(t - 4)] = t1
            .wrapping_sub(big1(eb[jx(t - 1)]))
            .wrapping_sub(ch(eb[jx(t - 1)], eb[jx(t - 2)], eb[jx(t - 3)]))
            .wrapping_sub(K[t as usize])
            .wrapping_sub(w[t as usize]);
    }
    let h = [ab[3], ab[2], ab[1], ab[0], eb[3], eb[2], eb[1], eb[0]];
    let mut m2 = w;
    m2[8] = m2[8].wrapping_add(dl);
    m2[9] = m2[9].wrapping_sub(dl);
    m2[11] = m2[11].wrapping_sub(cval);
    let be = |v: &[u32]| v.iter().flat_map(|x| x.to_be_bytes()).collect::<Vec<u8>>();
    let collision = SfsCollision {
        steps: 25,
        chaining: be(&h),
        m1: be(&w[..16]),
        m2: be(&m2[..16]),
        method: "dense-delta local collision at step 8 (sigma0 fixed point)",
    };
    debug_assert!(verify(&Sha2Params::sha256(), &collision));
    DenseLcReport {
        collision,
        registers: [a_s, mfull, alpha, em2, em1, e0, e1, es2, e4],
        c_and_w16: (cval, w16),
        trials,
        seconds: [t0.elapsed().as_secs_f64(), t_bitmap, t_phase4, t_w16],
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::sha256_compress;
    use crate::cryptanalysis::sym_techniques::hash::semi_free_start::tests::sha256_steps_reference;

    /// A third SHA-256, sharing nothing with the crate: round constants and
    /// IV derived here from the cube and square roots of the first primes
    /// (integer roots on `u128`), its own schedule and step function. Checked
    /// against FIPS 180-4 `SHA-256("abc")` in [`standalone_sha256_matches_abc`].
    mod standalone {
        fn primes(n: usize) -> Vec<u128> {
            let mut v = Vec::new();
            let mut p = 2u128;
            while v.len() < n {
                if (2..p)
                    .take_while(|d| d * d <= p)
                    .all(|d| !p.is_multiple_of(d))
                {
                    v.push(p);
                }
                p += 1;
            }
            v
        }
        fn iroot(x: u128, k: u32) -> u128 {
            let (mut lo, mut hi) = (0u128, 1u128 << (128 / k as usize).min(64));
            while lo < hi {
                let mid = (lo + hi).div_ceil(2);
                if mid.checked_pow(k).is_some_and(|v| v <= x) {
                    lo = mid;
                } else {
                    hi = mid - 1;
                }
            }
            lo
        }
        pub fn constants() -> ([u32; 64], [u32; 8]) {
            let ps = primes(64);
            let k = std::array::from_fn(|i| iroot(ps[i] << 96, 3) as u32);
            let iv = std::array::from_fn(|i| iroot(ps[i] << 64, 2) as u32);
            (k, iv)
        }
        /// `n` steps with feed-forward on words.
        pub fn steps(n: usize, h: [u32; 8], blk: [u32; 16]) -> [u32; 8] {
            let (k, _) = constants();
            let r = |x: u32, c: u32| x.rotate_right(c);
            let mut w = blk.to_vec();
            for t in 16..64 {
                let a = w[t - 15];
                let b = w[t - 2];
                let v = (r(b, 17) ^ r(b, 19) ^ (b >> 10))
                    .wrapping_add(w[t - 7])
                    .wrapping_add(r(a, 7) ^ r(a, 18) ^ (a >> 3))
                    .wrapping_add(w[t - 16]);
                w.push(v);
            }
            let mut s = h;
            for t in 0..n {
                let [a, b, c, d, e, f, g, hh] = s;
                let t1 = hh
                    .wrapping_add(r(e, 6) ^ r(e, 11) ^ r(e, 25))
                    .wrapping_add((e & f) | (!e & g))
                    .wrapping_add(k[t])
                    .wrapping_add(w[t]);
                let t2 = (r(a, 2) ^ r(a, 13) ^ r(a, 22)).wrapping_add((a & b) | (a & c) | (b & c));
                s = [t1.wrapping_add(t2), a, b, c, d.wrapping_add(t1), e, f, g];
            }
            std::array::from_fn(|i| s[i].wrapping_add(h[i]))
        }
    }

    fn words<const N: usize>(b: &[u8]) -> [u32; N] {
        std::array::from_fn(|i| u32::from_be_bytes(b[4 * i..4 * i + 4].try_into().unwrap()))
    }

    #[test]
    fn standalone_sha256_matches_abc() {
        let (_, iv) = standalone::constants();
        assert_eq!(iv[0], 0x6a09_e667);
        let mut blk = [0u32; 16];
        blk[0] = 0x6162_6380;
        blk[15] = 24;
        let out = standalone::steps(64, iv, blk);
        let hex: String = out.iter().map(|x| format!("{x:08x}")).collect();
        assert_eq!(
            hex,
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
    }

    /// Found by `sfs25_dense_lc(1)` (and reproduced by the `#[ignore]`d
    /// `construct_25_step_pair`).
    const P25_CHAINING: &str = "9184e9167e7a9804bd6401d0b65b9ce20a19f53a287e8248486297b2021fa380";
    const P25_M1: &str = "43fceea28da65c1f187a6d45d167c61c976616998619e3802f5addf6b62d32df0000000027f42515d6c15b686a697a600f9c745a9a9fcfecd58071ae6b16fef2";
    const P25_M2: &str = "43fceea28da65c1f187a6d45d167c61c976616998619e3802f5addf6b62d32df27f4251500000000d6c15b68c1bb904b0f9c745a9a9fcfecd58071ae6b16fef2";
    /// Registers chosen by that run: `A_s, m, alpha, E_{s-2}, E_{s-1}, E_s,
    /// E_{s+1}, E_{s+2}, E_{s+4}`, and `c`, `W_16`.
    const P25_REGS: [u32; 9] = [
        0xdfc1f799, 0xcdee1d26, 0x42f5a0aa, 0xeeab4f22, 0x6416183d, 0x220aedf1, 0x41fa1477,
        0x4bade700, 0xc621cbcf,
    ];
    const P25_C: u32 = 0xa8adea15;
    const P25_W16: u32 = 0x5c714875;

    fn p25(n: usize) -> SfsCollision {
        SfsCollision {
            steps: n,
            chaining: hex::decode(P25_CHAINING).unwrap(),
            m1: hex::decode(P25_M1).unwrap(),
            m2: hex::decode(P25_M2).unwrap(),
            method: "pinned",
        }
    }

    fn collides_three_ways(c: &SfsCollision) -> bool {
        let p = Sha2Params::sha256();
        let ir = verify(&p, c);
        let r1 = sha256_steps_reference(c.steps, &c.chaining, &c.m1);
        let r2 = sha256_steps_reference(c.steps, &c.chaining, &c.m2);
        assert_eq!(
            r1,
            eval(&sha256_compress::steps(c.steps), &c.m1, &c.chaining)
        );
        let h = words::<8>(&c.chaining);
        let s1 = standalone::steps(c.steps, h, words::<16>(&c.m1));
        let s2 = standalone::steps(c.steps, h, words::<16>(&c.m2));
        let r1w = words::<8>(&r1);
        assert_eq!(s1, r1w, "standalone and crate reference agree");
        assert_eq!(ir, r1 == r2);
        assert_eq!(ir, s1 == s2);
        ir
    }

    #[test]
    fn pinned_dense_pair_collides_at_25_not_26() {
        // the local collision closes after step 16: 17..=25 collide
        for n in 17..=25usize {
            assert!(collides_three_ways(&p25(n)), "n = {n}");
        }
        for n in [9usize, 12, 16, 26, 27, 32] {
            assert!(!collides_three_ways(&p25(n)), "n = {n}");
        }
        let (m1, m2) = (words::<16>(&p25(25).m1), words::<16>(&p25(25).m2));
        let differing: Vec<usize> = (0..16).filter(|&t| m1[t] != m2[t]).collect();
        assert_eq!(differing, vec![8, 9, 11]);
        assert_eq!(m2[8].wrapping_sub(m1[8]), DELTA);
        assert_eq!(m1[9].wrapping_sub(m2[9]), DELTA);
        // expanded words: exactly W_8, W_9, W_11, W_16 differ among W_0..W_24
        let expand = |m: [u32; 16]| {
            let mut w = m.to_vec();
            for t in 16..26 {
                let v = sig1(w[t - 2])
                    .wrapping_add(w[t - 7])
                    .wrapping_add(sig0(w[t - 15]))
                    .wrapping_add(w[t - 16]);
                w.push(v);
            }
            w
        };
        let (x1, x2) = (expand(m1), expand(m2));
        let dw: Vec<usize> = (0..26).filter(|&t| x1[t] != x2[t]).collect();
        assert_eq!(dw, vec![8, 9, 11, 16, 25]);
        assert_eq!(x2[25].wrapping_sub(x1[25]), DELTA.wrapping_neg());
    }

    #[test]
    fn delta_is_the_sigma0_fixed_point() {
        assert_eq!(sig0(DELTA), DELTA);
        assert_eq!(sig0(0u32.wrapping_add(DELTA)).wrapping_sub(sig0(0)), DELTA);
    }

    #[test]
    fn single_local_collision_schedule_bound_is_25() {
        let (best, arg) = single_lc_bound();
        assert_eq!(best, 25);
        assert!(arg.contains(&vec![8, 9, 11, 16]));
        assert!(arg.contains(&vec![6, 7, 8, 9, 14]));
        assert_eq!(schedule_reach(&[8, 9, 11, 16]), Some(25));
        // round-2 support: the bound is 24, the sigma0 condition stops it at 20
        assert_eq!(schedule_reach(&[5, 6, 7, 8, 13]), Some(24));
    }

    /// Exploratory, 27 steps: support `{4, 12, 13}` (schedule bound 27, two
    /// schedule conditions: `d_13 = -d_4` and `d_12 = -Delta sigma0(W_4)`),
    /// state path with `Delta A` only at `A_4, A_5` and `Delta E` only at
    /// `E_4, E_8, E_9` (every other register forced equal), chaining value
    /// and words free. Variant `pinned`: `d_4 = 0x27f42515`, `d_13 = -d_4`;
    /// variant `free`: no difference pinned. Not an assertion. Run manually:
    /// `SAT27_BUDGET=... cargo test -j 2 --release --lib sat_path_27 -- --ignored --nocapture`.
    #[test]
    #[ignore]
    fn sat_path_27_double_perturbation() {
        use crate::cryptanalysis::sym_techniques::hash::semi_free_start::{
            sfs_by_sat_path, PathSatOptions,
        };
        let budget: u64 = std::env::var("SAT27_BUDGET")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(1_000_000);
        for pinned in [false, true] {
            let o = PathSatOptions {
                support: vec![4, 12, 13],
                pinned_diffs: if pinned {
                    vec![(4, DELTA), (13, DELTA.wrapping_neg())]
                } else {
                    vec![]
                },
                a_equal: (1..=27).filter(|t| ![5, 6].contains(t)).collect(),
                e_equal: (1..=27).filter(|t| ![5, 9, 10].contains(t)).collect(),
                reg_values: vec![],
                conflict_budget: budget,
                seed: 1,
            };
            let r = sfs_by_sat_path(27, &o);
            eprintln!(
                "27 steps, pinned = {pinned}: {:?}, {} conflicts, {:.1} s",
                r.status, r.conflicts, r.seconds
            );
            if let Some(c) = &r.collision {
                eprintln!(
                    "H={} M1={} M2={}",
                    hex::encode(&c.chaining),
                    hex::encode(&c.m1),
                    hex::encode(&c.m2)
                );
                assert!(collides_three_ways(c));
            }
        }
    }

    /// Exploratory, the local part of the 27-step path: the same support and
    /// register equalities as `sat_path_27_double_perturbation` but only 14
    /// steps (no schedule word beyond `W_15` is involved, so this is the
    /// state path alone; the two schedule conditions are handled afterwards:
    /// `W_4` only enters step 4 and is absorbed by `h` before it). Prints
    /// the pairs. Not an assertion. Run manually:
    /// `SAT14_BUDGET=... cargo test -j 2 --release --lib sat_local_27 -- --ignored --nocapture`.
    #[test]
    #[ignore]
    fn sat_local_27() {
        use crate::cryptanalysis::sym_techniques::hash::semi_free_start::{
            sfs_by_sat_path, PathSatOptions,
        };
        let budget: u64 = std::env::var("SAT14_BUDGET")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(1_000_000);
        for (pinned, seed) in [(true, 1u64), (false, 1), (true, 2), (false, 2)] {
            let o = PathSatOptions {
                support: vec![4, 12, 13],
                pinned_diffs: if pinned {
                    vec![(4, DELTA), (13, DELTA.wrapping_neg())]
                } else {
                    vec![]
                },
                a_equal: (1..=14).filter(|t| ![5, 6].contains(t)).collect(),
                e_equal: (1..=14).filter(|t| ![5, 9, 10].contains(t)).collect(),
                reg_values: vec![],
                conflict_budget: budget,
                seed,
            };
            let r = sfs_by_sat_path(14, &o);
            eprintln!(
                "14 steps, pinned = {pinned}, seed {seed}: {:?}, {} conflicts, {:.1} s",
                r.status, r.conflicts, r.seconds
            );
            if let Some(c) = &r.collision {
                eprintln!(
                    "H={} M1={} M2={}",
                    hex::encode(&c.chaining),
                    hex::encode(&c.m1),
                    hex::encode(&c.m2)
                );
            }
        }
    }

    /// Heavy: 512 MiB bitmap, two parallel passes over 2^32 and the phase-4
    /// search. Run manually:
    /// `cargo test -j 2 --release --lib construct_25_step_pair -- --ignored --nocapture`.
    #[test]
    #[ignore]
    fn construct_25_step_pair() {
        let r = sfs25_dense_lc(1);
        eprintln!("{r:?}");
        let c = &r.collision;
        eprintln!(
            "H={} M1={} M2={}",
            hex::encode(&c.chaining),
            hex::encode(&c.m1),
            hex::encode(&c.m2)
        );
        assert!(collides_three_ways(c));
        let mut c26 = c.clone();
        c26.steps = 26;
        assert!(!collides_three_ways(&c26));
        // seed 1 reproduces the pinned pair
        assert_eq!(hex::encode(&c.chaining), P25_CHAINING);
        assert_eq!(hex::encode(&c.m1), P25_M1);
        assert_eq!(hex::encode(&c.m2), P25_M2);
        assert_eq!(r.registers, P25_REGS);
        assert_eq!(r.c_and_w16, (P25_C, P25_W16));
    }

    /// The pinned pair follows the derived path: register differences only
    /// at `A_8` and `E_8, E_9, E_12`, with the values of the derivation.
    #[test]
    fn pinned_pair_follows_the_derived_path() {
        let c = p25(25);
        let h = words::<8>(&c.chaining);
        let run = |m: [u32; 16]| {
            let mut w = m.to_vec();
            for t in 16..25 {
                let v = sig1(w[t - 2])
                    .wrapping_add(w[t - 7])
                    .wrapping_add(sig0(w[t - 15]))
                    .wrapping_add(w[t - 16]);
                w.push(v);
            }
            let mut st = h;
            let (mut av, mut ev) = (Vec::new(), Vec::new());
            for (t, wt) in w.iter().enumerate() {
                let [a, b, cc, d, e, f, g, hh] = st;
                let t1 = hh
                    .wrapping_add(big1(e))
                    .wrapping_add(ch(e, f, g))
                    .wrapping_add(K[t])
                    .wrapping_add(*wt);
                let t2 = big0(a).wrapping_add(maj(a, b, cc));
                st = [t1.wrapping_add(t2), a, b, cc, d.wrapping_add(t1), e, f, g];
                av.push(st[0]);
                ev.push(st[4]);
            }
            (av, ev, w)
        };
        let (a1, e1, w1) = run(words::<16>(&c.m1));
        let (a2, e2, _) = run(words::<16>(&c.m2));
        let da: Vec<(usize, u32)> = (0..25)
            .filter(|&t| a1[t] != a2[t])
            .map(|t| (t, a2[t].wrapping_sub(a1[t])))
            .collect();
        let de: Vec<(usize, u32)> = (0..25)
            .filter(|&t| e1[t] != e2[t])
            .map(|t| (t, e2[t].wrapping_sub(e1[t])))
            .collect();
        let nd = DELTA.wrapping_neg();
        assert_eq!(da, vec![(8, DELTA)]);
        assert_eq!(de, vec![(8, DELTA), (9, nd), (12, DELTA)]);
        let [a_s, m, alpha, em2, em1, e0, e_1, es2, e4] = P25_REGS;
        assert_eq!(
            (a1[8], a1[7], a1[6], a1[9], a1[10]),
            (a_s, alpha, alpha ^ m, alpha, alpha)
        );
        assert_eq!(&e1[6..=14], &[em2, em1, e0, e_1, es2, 0, e4, 0, u32::MAX]);
        assert_eq!((w1[8], w1[9], w1[16]), (0, DELTA, P25_W16));
        assert_eq!(
            sig1(P25_W16.wrapping_sub(DELTA)).wrapping_sub(sig1(P25_W16)),
            P25_C
        );
    }

    /// Path-pinned SAT at 25 steps (direction 3): the differential path of
    /// the pinned pair (support `{8, 9, 11}` with the exact differences,
    /// register equalities everywhere except `A_8, E_8, E_9, E_12`) is given
    /// to [`sfs_by_sat_path`](super::super::semi_free_start::sfs_by_sat_path),
    /// once with the nine chosen register values pinned and once without;
    /// chaining value and message words are free, so the solver has to find
    /// `W_8, W_9` with the `sigma0` cancellations and `W_16` with the
    /// `sigma1` one. Not an assertion. Run manually:
    /// `cargo test -j 2 --release --lib sat_path_pinned_25 -- --ignored --nocapture`.
    #[test]
    #[ignore]
    fn sat_path_pinned_25() {
        use crate::cryptanalysis::sym_techniques::hash::semi_free_start::{
            sfs_by_sat_path, PathSatOptions,
        };
        let [a_s, m, alpha, em2, em1, e0, e_1, es2, e4] = P25_REGS;
        let budget: u64 = std::env::var("SAT25_BUDGET")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(2_000_000);
        for pin in [true, false] {
            let mut reg_values = Vec::new();
            if pin {
                // trace index = number of steps done = (our t) + 1
                for (t, v) in [
                    (9, a_s),
                    (8, alpha),
                    (7, alpha ^ m),
                    (10, alpha),
                    (11, alpha),
                ] {
                    reg_values.push((false, t as isize, v));
                }
                for (k, v) in [em2, em1, e0, e_1, es2, 0, e4, 0, u32::MAX]
                    .iter()
                    .enumerate()
                {
                    reg_values.push((true, 7 + k as isize, *v));
                }
            }
            let o = PathSatOptions {
                support: vec![8, 9, 11],
                pinned_diffs: vec![
                    (8, DELTA),
                    (9, DELTA.wrapping_neg()),
                    (11, P25_C.wrapping_neg()),
                ],
                a_equal: (1..=8).chain(10..=25).collect(),
                e_equal: (1..=8).chain([11, 12]).chain(14..=25).collect(),
                reg_values,
                conflict_budget: budget,
                seed: 1,
            };
            let r = sfs_by_sat_path(25, &o);
            eprintln!(
                "pinned values = {pin}: {:?}, {} conflicts, {:.1} s",
                r.status, r.conflicts, r.seconds
            );
            if let Some(c) = &r.collision {
                assert!(collides_three_ways(c));
            }
        }
    }
}
