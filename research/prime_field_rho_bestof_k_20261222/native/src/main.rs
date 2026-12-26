#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::env;
use std::fs::{self, File};
use std::io::{BufWriter, Write};

/// Exact prime-field operation counter.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct OpCounter {
    muls: u64,
    sqrs: u64,
    invs: u64,
}

impl OpCounter {
    fn cost(&self, inv_weight: u64) -> u64 {
        self.muls + self.sqrs + inv_weight * self.invs
    }
}

/// Short Weierstrass curve y^2 = x^3 + ax + b (mod p) of prime order n.
#[derive(Clone, Copy, Debug)]
struct Curve {
    id: &'static str,
    p: u64,
    bits: u32,
    a: u64,
    #[cfg_attr(not(test), allow(dead_code))]
    b: u64,
    n: u64,
    gx: u64,
    gy: u64,
    seed_offset: u64,
}

const CURVES: [Curve; 3] = [
    Curve {
        id: "p65537",
        p: 65537,
        bits: 17,
        a: 2,
        b: 25,
        n: 65371,
        gx: 0,
        gy: 5,
        seed_offset: 1000,
    },
    Curve {
        id: "p262147",
        p: 262147,
        bits: 19,
        a: 1,
        b: 6,
        n: 262111,
        gx: 0,
        gy: 54149,
        seed_offset: 2000,
    },
    Curve {
        id: "p1048583",
        p: 1048583,
        bits: 21,
        a: 2,
        b: 22,
        n: 1048799,
        gx: 0,
        gy: 432772,
        seed_offset: 3000,
    },
];

const BATCH_SIZES: [usize; 7] = [1, 4, 8, 16, 32, 64, 256];
const MASTER_SEED: u64 = 2026122201;
const AA_SEED: u64 = 2026122299;
const SOLVES_PER_CELL: usize = 40;
const DP_BITS: u32 = 4;
const TABLE_SIZE: usize = 32;
const ESCAPE_MULTIPLIER: u64 = 20;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum WalkKind {
    PlainDpRho,
    BestOf2SharedPm,
    BestOf3Rho,
    BestOf4Rho,
}

impl WalkKind {
    const ALL: [WalkKind; 4] = [
        WalkKind::PlainDpRho,
        WalkKind::BestOf2SharedPm,
        WalkKind::BestOf3Rho,
        WalkKind::BestOf4Rho,
    ];

    fn as_str(self) -> &'static str {
        match self {
            WalkKind::PlainDpRho => "plain_dp_rho",
            WalkKind::BestOf2SharedPm => "best_of_2_shared_pm",
            WalkKind::BestOf3Rho => "best_of_3_rho",
            WalkKind::BestOf4Rho => "best_of_4_rho",
        }
    }

    fn from_str(s: &str) -> Option<Self> {
        match s {
            "plain_dp_rho" => Some(WalkKind::PlainDpRho),
            "best_of_2_shared_pm" => Some(WalkKind::BestOf2SharedPm),
            "best_of_3_rho" => Some(WalkKind::BestOf3Rho),
            "best_of_4_rho" => Some(WalkKind::BestOf4Rho),
            _ => None,
        }
    }

    fn k(self) -> usize {
        match self {
            WalkKind::PlainDpRho => 1,
            WalkKind::BestOf2SharedPm => 2,
            WalkKind::BestOf3Rho => 3,
            WalkKind::BestOf4Rho => 4,
        }
    }

    fn denoms_per_step(self) -> usize {
        match self {
            WalkKind::PlainDpRho => 1,
            WalkKind::BestOf2SharedPm => 1,
            WalkKind::BestOf3Rho => 3,
            WalkKind::BestOf4Rho => 2,
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Point {
    Inf,
    Affine(u64, u64),
}

/// Deterministic splitmix64 PRNG / hash mixer.
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e3779b97f4a7c15);
    let mut z = x;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}

#[inline]
fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
}

#[inline]
fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
fn mul_mod_raw(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

#[inline]
fn mul_mod(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.muls += 1;
    mul_mod_raw(a, b, m)
}

#[inline]
fn sqr_mod(a: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.sqrs += 1;
    mul_mod_raw(a, a, m)
}

fn inv_mod_raw(a: u64, m: u64) -> u64 {
    assert!(a != 0, "division by zero mod {}", m);
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "not invertible");
    if t < 0 {
        t += m as i128;
    }
    t as u64
}

fn inv_mod(a: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.invs += 1;
    inv_mod_raw(a, m)
}

/// Montgomery batch inversion: 3(m-1)M + 1I for m > 0 nonzero inputs.
fn batch_inv(vals: &[u64], m: u64, ops: &mut OpCounter, out: &mut Vec<u64>) {
    let len = vals.len();
    out.clear();
    if len == 0 {
        return;
    }
    out.resize(len, 0);
    if len == 1 {
        out[0] = inv_mod(vals[0], m, ops);
        return;
    }
    let mut prefix = Vec::with_capacity(len);
    prefix.push(vals[0]);
    for &v in &vals[1..] {
        let last = *prefix.last().expect("non-empty prefix");
        prefix.push(mul_mod(last, v, m, ops));
    }
    let mut acc = inv_mod(prefix[len - 1], m, ops);
    for i in (1..len).rev() {
        out[i] = mul_mod(acc, prefix[i - 1], m, ops);
        acc = mul_mod(acc, vals[i], m, ops);
    }
    out[0] = acc;
}

impl Curve {
    fn generator(self) -> Point {
        Point::Affine(self.gx, self.gy)
    }

    #[cfg(test)]
    fn is_on_curve(self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mul_mod_raw(y, y, self.p);
                let x2 = mul_mod_raw(x, x, self.p);
                let x3 = mul_mod_raw(x2, x, self.p);
                let ax = mul_mod_raw(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[cfg(test)]
    fn neg_point(self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    fn add_raw(self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = add_mod(mul_mod_raw(3, mul_mod_raw(x1, x1, self.p), self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let lam = mul_mod_raw(num, inv_mod_raw(den, self.p), self.p);
                    let x3 = sub_mod(sub_mod(mul_mod_raw(lam, lam, self.p), x1, self.p), x1, self.p);
                    let y3 = sub_mod(mul_mod_raw(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let lam = mul_mod_raw(
                        sub_mod(y2, y1, self.p),
                        inv_mod_raw(sub_mod(x2, x1, self.p), self.p),
                        self.p,
                    );
                    let x3 = sub_mod(sub_mod(mul_mod_raw(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod_raw(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    fn add_counted(self, p1: Point, p2: Point, ops: &mut OpCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    self.double_counted(p1, ops)
                } else {
                    let inv = inv_mod(sub_mod(x2, x1, self.p), self.p, ops);
                    let lam = mul_mod(sub_mod(y2, y1, self.p), inv, self.p, ops);
                    let l2 = sqr_mod(lam, self.p, ops);
                    let x3 = sub_mod(sub_mod(l2, x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p, ops), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    fn double_counted(self, pt: Point, ops: &mut OpCounter) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x1, y1) => {
                if y1 == 0 {
                    return Point::Inf;
                }
                let x1_sq = sqr_mod(x1, self.p, ops);
                let num = add_mod(add_mod(add_mod(x1_sq, x1_sq, self.p), x1_sq, self.p), self.a, self.p);
                let den = add_mod(y1, y1, self.p);
                let inv = inv_mod(den, self.p, ops);
                let lam = mul_mod(num, inv, self.p, ops);
                let l2 = sqr_mod(lam, self.p, ops);
                let x3 = sub_mod(sub_mod(l2, x1, self.p), x1, self.p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p, ops), y1, self.p);
                Point::Affine(x3, y3)
            }
        }
    }

    fn scalar_mul_raw(self, mut k: u64, mut base: Point) -> Point {
        k %= self.n;
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_raw(acc, base);
            }
            base = self.add_raw(base, base);
            k >>= 1;
        }
        acc
    }

    /// Compute candidate (x_+, lam_+) and (x_-, lam_-) sharing inv = (xp - xr)^(-1).
    /// Costs 2M + 2S for both x-coordinates; winning y costs 1M separately.
    #[inline]
    fn shared_pm_candidates(
        self,
        xp: u64,
        yp: u64,
        xr: u64,
        yr: u64,
        inv_xp_minus_xr: u64,
        ops: &mut OpCounter,
    ) -> ((u64, u64), (u64, u64)) {
        let lp = mul_mod(sub_mod(yp, yr, self.p), inv_xp_minus_xr, self.p, ops);
        let x_plus = sub_mod(sub_mod(sqr_mod(lp, self.p, ops), xp, self.p), xr, self.p);
        let lm = mul_mod(add_mod(yp, yr, self.p), inv_xp_minus_xr, self.p, ops);
        let x_minus = sub_mod(sub_mod(sqr_mod(lm, self.p, ops), xp, self.p), xr, self.p);
        ((x_plus, lp), (x_minus, lm))
    }

    /// Compute single candidate (x, lam) from inv = (xp - xr)^(-1). Costs 1M + 1S.
    #[inline]
    fn single_candidate(
        self,
        xp: u64,
        yp: u64,
        xr: u64,
        yr: u64,
        inv_xp_minus_xr: u64,
        ops: &mut OpCounter,
    ) -> (u64, u64) {
        let lam = mul_mod(sub_mod(yp, yr, self.p), inv_xp_minus_xr, self.p, ops);
        let x_new = sub_mod(sub_mod(sqr_mod(lam, self.p, ops), xp, self.p), xr, self.p);
        (x_new, lam)
    }

    #[inline]
    fn finish_y(self, xp: u64, yp: u64, x_new: u64, lam: u64, ops: &mut OpCounter) -> u64 {
        sub_mod(mul_mod(lam, sub_mod(xp, x_new, self.p), self.p, ops), yp, self.p)
    }
}

#[derive(Clone, Copy, Debug)]
struct StepEntry {
    pt: Point,
    alpha: u64,
    beta: u64,
}

#[derive(Clone, Copy, Debug)]
struct Walker {
    pt: Point,
    a: u64,
    b: u64,
    since_dp: u64,
    prev_x: u64,
}

#[derive(Clone, Copy, Debug)]
struct SolveResult {
    recovered: Option<u64>,
    steps: u64,
    rounds: u64,
    ops: OpCounter,
    dp_hits: u64,
    dp_collisions: u64,
    escapes: u64,
    fallbacks: u64,
}

#[inline]
fn score_x(x: u64, salt: u64) -> u64 {
    splitmix64(x ^ salt)
}

#[derive(Clone, Copy, Debug)]
struct SolveConfig {
    walk: WalkKind,
    batch_w: usize,
    dp_bits: u32,
    table_size: usize,
    escape_multiplier: u64,
    seed: u64,
}

/// Blind cycle-free DP Pollard rho solver (never sees x_secret).
fn solve_rho(curve: Curve, q: Point, cfg: SolveConfig) -> SolveResult {
    let walk = cfg.walk;
    let batch_w = cfg.batch_w;
    let dp_bits = cfg.dp_bits;
    let table_size = cfg.table_size;
    let escape_multiplier = cfg.escape_multiplier;
    let seed = cfg.seed;
    assert!(table_size.is_power_of_two());
    let mask_tbl = table_size - 1;
    let dp_mask = (1u64 << dp_bits) - 1;
    let escape_steps = escape_multiplier * (1u64 << dp_bits);
    let score_salt = splitmix64(seed ^ 0x51a7_c0de_f00d_cafe);
    let g = curve.generator();

    // Precompute deterministic r-adding table (uncounted setup, same for all walks).
    let mut table = Vec::with_capacity(table_size);
    for j in 0..table_size {
        let s1 = splitmix64(seed.wrapping_add((j as u64) * 2 + 1));
        let s2 = splitmix64(seed.wrapping_add((j as u64) * 2 + 2));
        let alpha = (s1 % (curve.n - 1)) + 1;
        let beta = (s2 % (curve.n - 1)) + 1;
        let pt = curve.add_raw(curve.scalar_mul_raw(alpha, g), curve.scalar_mul_raw(beta, q));
        table.push(StepEntry { pt, alpha, beta });
    }

    // Initialize W independent walkers (uncounted setup).
    let mut walkers = Vec::with_capacity(batch_w);
    for w in 0..batch_w {
        let s1 = splitmix64(seed.wrapping_add(10_000 + (w as u64) * 2));
        let s2 = splitmix64(seed.wrapping_add(10_001 + (w as u64) * 2));
        let a = (s1 % (curve.n - 1)) + 1;
        let b = (s2 % (curve.n - 1)) + 1;
        let pt = curve.add_raw(curve.scalar_mul_raw(a, g), curve.scalar_mul_raw(b, q));
        walkers.push(Walker {
            pt,
            a,
            b,
            since_dp: 0,
            prev_x: u64::MAX,
        });
    }

    let mut ops = OpCounter::default();
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new(); // x -> (y, a, b)
    let mut steps: u64 = 0;
    let mut rounds: u64 = 0;
    let mut dp_hits: u64 = 0;
    let mut dp_collisions: u64 = 0;
    let mut escapes: u64 = 0;
    let mut fallbacks: u64 = 0;

    let max_steps = 200u64 * ((curve.n as f64).sqrt() as u64 + 100);
    let denoms_per = walk.denoms_per_step();
    let mut denoms = Vec::with_capacity(batch_w * denoms_per);
    let mut invs = Vec::with_capacity(batch_w * denoms_per);
    // Track which (walker_idx, slot, denom_idx) are queued for batch inversion.
    let mut jobs: Vec<(usize, usize, usize, u64, u64)> = Vec::with_capacity(batch_w * denoms_per);
    // Per-walker fallback flag (already updated in place via counted double/add).
    let mut handled = vec![false; batch_w];
    let mut slot_inv: Vec<[Option<u64>; 3]> = vec![[None; 3]; batch_w];
    let mut slot_tbl: Vec<[usize; 3]> = vec![[0; 3]; batch_w];

    while steps < max_steps {
        rounds += 1;
        denoms.clear();
        jobs.clear();

        for wi in 0..batch_w {
            handled[wi] = false;
            slot_inv[wi] = [None; 3];
            let wk = &mut walkers[wi];
            // Check for stateless 1-step doubling escape to prevent fruitless cycles.
            if wk.since_dp >= escape_steps {
                wk.pt = curve.double_counted(wk.pt, &mut ops);
                wk.a = add_mod(wk.a, wk.a, curve.n);
                wk.b = add_mod(wk.b, wk.b, curve.n);
                wk.since_dp = 0;
                escapes += 1;
                steps += 1;
                handled[wi] = true;
                continue;
            }
            let (xp, _yp) = match wk.pt {
                Point::Inf => {
                    // Jump back to table[0]
                    wk.pt = table[0].pt;
                    wk.a = add_mod(wk.a, table[0].alpha, curve.n);
                    wk.b = add_mod(wk.b, table[0].beta, curve.n);
                    wk.since_dp += 1;
                    fallbacks += 1;
                    steps += 1;
                    handled[wi] = true;
                    continue;
                }
                Point::Affine(x, y) => (x, y),
            };
            let j0 = (splitmix64(xp) as usize) & mask_tbl;
            let t_idx = match walk {
                WalkKind::PlainDpRho | WalkKind::BestOf2SharedPm => [j0, j0, j0],
                WalkKind::BestOf3Rho => [j0, (j0 + 11) & mask_tbl, (j0 + 22) & mask_tbl],
                WalkKind::BestOf4Rho => [j0, (j0 + 17) & mask_tbl, j0],
            };
            slot_tbl[wi] = t_idx;

            // Check if any required table entry has degenerate x_P == x_R or Inf.
            let mut needs_fallback = false;
            for &idx in &t_idx[..denoms_per] {
                match table[idx].pt {
                    Point::Inf => needs_fallback = true,
                    Point::Affine(xr, _) if xr == xp => needs_fallback = true,
                    _ => {}
                }
            }
            if needs_fallback {
                let entry = table[j0];
                wk.pt = curve.add_counted(wk.pt, entry.pt, &mut ops);
                wk.a = add_mod(wk.a, entry.alpha, curve.n);
                wk.b = add_mod(wk.b, entry.beta, curve.n);
                wk.since_dp += 1;
                fallbacks += 1;
                steps += 1;
                handled[wi] = true;
                continue;
            }

            for slot in 0..denoms_per {
                if let Point::Affine(xr, yr) = table[t_idx[slot]].pt {
                    let d = sub_mod(xp, xr, curve.p);
                    debug_assert!(d != 0);
                    let di = denoms.len();
                    denoms.push(d);
                    jobs.push((wi, slot, di, xr, yr));
                }
            }
        }

        // Single Montgomery batch inversion over all nonzero denominators in this round.
        batch_inv(&denoms, curve.p, &mut ops, &mut invs);
        for &(wi, slot, di, _xr, _yr) in &jobs {
            slot_inv[wi][slot] = Some(invs[di]);
        }

        // Evaluate candidates, pick winning image, compute y_win, and check DPs.
        for wi in 0..batch_w {
            if !handled[wi] {
                let wk = &mut walkers[wi];
                let (xp, yp) = match wk.pt {
                    Point::Affine(x, y) => (x, y),
                    Point::Inf => unreachable!("handled above"),
                };
                let (best_x, best_lam, best_alpha, best_beta, best_neg) = match walk {
                    WalkKind::PlainDpRho => {
                        let e = table[slot_tbl[wi][0]];
                        let (xr, yr) = match e.pt {
                            Point::Affine(x, y) => (x, y),
                            Point::Inf => unreachable!(),
                        };
                        let inv = slot_inv[wi][0].expect("inv present");
                        let (x_new, lam) = curve.single_candidate(xp, yp, xr, yr, inv, &mut ops);
                        (x_new, lam, e.alpha, e.beta, false)
                    }
                    WalkKind::BestOf2SharedPm => {
                        let e = table[slot_tbl[wi][0]];
                        let (xr, yr) = match e.pt {
                            Point::Affine(x, y) => (x, y),
                            Point::Inf => unreachable!(),
                        };
                        let inv = slot_inv[wi][0].expect("inv present");
                        let ((x_p, l_p), (x_m, l_m)) =
                            curve.shared_pm_candidates(xp, yp, xr, yr, inv, &mut ops);
                        let p_ok = x_p != wk.prev_x;
                        let m_ok = x_m != wk.prev_x;
                        let sp = score_x(x_p, score_salt);
                        let sm = score_x(x_m, score_salt);
                        if (p_ok && !m_ok) || (p_ok == m_ok && sp <= sm) {
                            (x_p, l_p, e.alpha, e.beta, false)
                        } else {
                            (x_m, l_m, e.alpha, e.beta, true)
                        }
                    }
                    WalkKind::BestOf3Rho => {
                        let mut best_score = u64::MAX;
                        let mut best = (0u64, 0u64, 0u64, 0u64, false);
                        for slot in 0..3 {
                            let e = table[slot_tbl[wi][slot]];
                            let (xr, yr) = match e.pt {
                                Point::Affine(x, y) => (x, y),
                                Point::Inf => unreachable!(),
                            };
                            let inv = slot_inv[wi][slot].expect("inv present");
                            let (x_new, lam) = curve.single_candidate(xp, yp, xr, yr, inv, &mut ops);
                            let sc = score_x(x_new, score_salt);
                            if sc < best_score {
                                best_score = sc;
                                best = (x_new, lam, e.alpha, e.beta, false);
                            }
                        }
                        best
                    }
                    WalkKind::BestOf4Rho => {
                        let mut best_score = u64::MAX;
                        let mut best = (0u64, 0u64, 0u64, 0u64, false);
                        let mut fallback_cand = (0u64, 0u64, 0u64, 0u64, false);
                        let mut found_non_back = false;
                        for slot in 0..2 {
                            let e = table[slot_tbl[wi][slot]];
                            let (xr, yr) = match e.pt {
                                Point::Affine(x, y) => (x, y),
                                Point::Inf => unreachable!(),
                            };
                            let inv = slot_inv[wi][slot].expect("inv present");
                            let ((x_p, l_p), (x_m, l_m)) =
                                curve.shared_pm_candidates(xp, yp, xr, yr, inv, &mut ops);
                            let sp = score_x(x_p, score_salt);
                            fallback_cand = (x_p, l_p, e.alpha, e.beta, false);
                            if x_p != wk.prev_x && sp < best_score {
                                best_score = sp;
                                best = (x_p, l_p, e.alpha, e.beta, false);
                                found_non_back = true;
                            }
                            let sm = score_x(x_m, score_salt);
                            if x_m != wk.prev_x && sm < best_score {
                                best_score = sm;
                                best = (x_m, l_m, e.alpha, e.beta, true);
                                found_non_back = true;
                            }
                        }
                        if found_non_back {
                            best
                        } else {
                            fallback_cand
                        }
                    }
                };
                let best_y = curve.finish_y(xp, yp, best_x, best_lam, &mut ops);
                wk.prev_x = xp;
                wk.pt = Point::Affine(best_x, best_y);
                if best_neg {
                    wk.a = sub_mod(wk.a, best_alpha, curve.n);
                    wk.b = sub_mod(wk.b, best_beta, curve.n);
                } else {
                    wk.a = add_mod(wk.a, best_alpha, curve.n);
                    wk.b = add_mod(wk.b, best_beta, curve.n);
                }
                wk.since_dp += 1;
                steps += 1;
            }

            // Check distinguished point.
            if let Point::Affine(x, y) = walkers[wi].pt {
                if (x & dp_mask) == 0 {
                    dp_hits += 1;
                    let a2 = walkers[wi].a;
                    let b2 = walkers[wi].b;
                    walkers[wi].since_dp = 0;
                    if let Some(&(y1, a1, b1)) = dp_table.get(&x) {
                        dp_collisions += 1;
                        // Same x can be P == Q_dp or P == -Q_dp.
                        let (eff_a2, eff_b2) = if y == y1 {
                            (a2, b2)
                        } else if add_mod(y, y1, curve.p) == 0 {
                            (sub_mod(0, a2, curve.n), sub_mod(0, b2, curve.n))
                        } else {
                            continue;
                        };
                        let db = sub_mod(eff_b2, b1, curve.n);
                        if db != 0 {
                            let da = sub_mod(a1, eff_a2, curve.n);
                            let x_hat = mul_mod_raw(da, inv_mod_raw(db, curve.n), curve.n);
                            if curve.scalar_mul_raw(x_hat, g) == q {
                                return SolveResult {
                                    recovered: Some(x_hat),
                                    steps,
                                    rounds,
                                    ops,
                                    dp_hits,
                                    dp_collisions,
                                    escapes,
                                    fallbacks,
                                };
                            }
                        } else {
                            // Trivial self-collision (fruitless cycle containing a DP):
                            // stateless 1-step doubling escape breaks the cycle immediately.
                            let wk = &mut walkers[wi];
                            wk.pt = curve.double_counted(wk.pt, &mut ops);
                            wk.a = add_mod(wk.a, wk.a, curve.n);
                            wk.b = add_mod(wk.b, wk.b, curve.n);
                            wk.since_dp = 0;
                            escapes += 1;
                            steps += 1;
                        }
                    } else {
                        dp_table.insert(x, (y, a2, b2));
                    }
                }
            }
        }
    }

    SolveResult {
        recovered: None,
        steps,
        rounds,
        ops,
        dp_hits,
        dp_collisions,
        escapes,
        fallbacks,
    }
}

fn secret_for(curve: Curve, base_seed: u64, trial: usize) -> u64 {
    let s = splitmix64(base_seed ^ curve.seed_offset ^ ((trial as u64).wrapping_mul(0x9e3779b9)));
    (s % (curve.n - 2)) + 1
}

fn run_grid(out_path: &str, aa_path: &str) {
    if let Some(parent) = std::path::Path::new(out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    let mut out = BufWriter::new(File::create(out_path).expect("create grid jsonl"));
    let mut total = 0usize;
    let mut ok = 0usize;

    for &curve in &CURVES {
        let g = curve.generator();
        for &w in &BATCH_SIZES {
            for &walk in &WalkKind::ALL {
                for trial in 0..SOLVES_PER_CELL {
                    let x_secret = secret_for(curve, MASTER_SEED, trial);
                    let q = curve.scalar_mul_raw(x_secret, g);
                    let solve_seed = splitmix64(
                        MASTER_SEED
                            ^ curve.seed_offset
                            ^ ((w as u64) << 16)
                            ^ ((trial as u64) << 4)
                            ^ 0x1234_5678,
                    );
                    let res = solve_rho(
                        curve,
                        q,
                        SolveConfig {
                            walk,
                            batch_w: w,
                            dp_bits: DP_BITS,
                            table_size: TABLE_SIZE,
                            escape_multiplier: ESCAPE_MULTIPLIER,
                            seed: solve_seed,
                        },
                    );
                    let matched = res.recovered == Some(x_secret);
                    total += 1;
                    if matched {
                        ok += 1;
                    }
                    writeln!(
                        out,
                        "{{\"curve\":\"{}\",\"p\":{},\"bits\":{},\"n\":{},\"w\":{},\"walk\":\"{}\",\"k\":{},\"denoms_per_step\":{},\"trial\":{},\"matched\":{},\"steps\":{},\"rounds\":{},\"muls\":{},\"sqrs\":{},\"invs\":{},\"cost_w10\":{},\"cost_w30\":{},\"dp_hits\":{},\"dp_collisions\":{},\"escapes\":{},\"fallbacks\":{}}}",
                        curve.id,
                        curve.p,
                        curve.bits,
                        curve.n,
                        w,
                        walk.as_str(),
                        walk.k(),
                        walk.denoms_per_step(),
                        trial,
                        matched,
                        res.steps,
                        res.rounds,
                        res.ops.muls,
                        res.ops.sqrs,
                        res.ops.invs,
                        res.ops.cost(10),
                        res.ops.cost(30),
                        res.dp_hits,
                        res.dp_collisions,
                        res.escapes,
                        res.fallbacks
                    )
                    .expect("write grid row");
                }
            }
        }
    }
    out.flush().expect("flush grid");

    // A/A replicate control: plain_dp_rho arm A vs arm B on identical seeds at W=64.
    let mut aa = BufWriter::new(File::create(aa_path).expect("create aa jsonl"));
    let mut aa_ok = 0usize;
    let mut aa_total = 0usize;
    for &curve in &CURVES {
        let g = curve.generator();
        for arm in ["A", "B"] {
            for trial in 0..SOLVES_PER_CELL {
                let x_secret = secret_for(curve, AA_SEED, trial);
                let q = curve.scalar_mul_raw(x_secret, g);
                let solve_seed = splitmix64(AA_SEED ^ curve.seed_offset ^ ((trial as u64) << 4));
                let res = solve_rho(
                    curve,
                    q,
                    SolveConfig {
                        walk: WalkKind::PlainDpRho,
                        batch_w: 64,
                        dp_bits: DP_BITS,
                        table_size: TABLE_SIZE,
                        escape_multiplier: ESCAPE_MULTIPLIER,
                        seed: solve_seed,
                    },
                );
                let matched = res.recovered == Some(x_secret);
                aa_total += 1;
                if matched {
                    aa_ok += 1;
                }
                writeln!(
                    aa,
                    "{{\"curve\":\"{}\",\"p\":{},\"arm\":\"{}\",\"w\":64,\"trial\":{},\"matched\":{},\"steps\":{},\"muls\":{},\"sqrs\":{},\"invs\":{},\"cost_w10\":{},\"cost_w30\":{}}}",
                    curve.id,
                    curve.p,
                    arm,
                    trial,
                    matched,
                    res.steps,
                    res.ops.muls,
                    res.ops.sqrs,
                    res.ops.invs,
                    res.ops.cost(10),
                    res.ops.cost(30)
                )
                .expect("write aa row");
            }
        }
    }
    aa.flush().expect("flush aa");

    println!(
        "{{\"grid_total\":{},\"grid_ok\":{},\"aa_total\":{},\"aa_ok\":{}}}",
        total, ok, aa_total, aa_ok
    );
    assert_eq!(ok, total, "not all blind grid solves recovered secret");
    assert_eq!(aa_ok, aa_total, "not all A/A solves recovered secret");
}

fn run_single(curve_id: &str, walk_str: &str, w: usize, seed: u64) {
    let curve = CURVES
        .iter()
        .copied()
        .find(|c| c.id == curve_id)
        .expect("unknown curve id");
    let walk = WalkKind::from_str(walk_str).expect("unknown walk kind");
    let g = curve.generator();
    let x_secret = (splitmix64(seed ^ curve.seed_offset ^ 0xdead_beef) % (curve.n - 2)) + 1;
    let q = curve.scalar_mul_raw(x_secret, g);
    let solve_seed = splitmix64(seed ^ curve.seed_offset ^ 0x1357_9bdf);
    let res = solve_rho(
        curve,
        q,
        SolveConfig {
            walk,
            batch_w: w,
            dp_bits: DP_BITS,
            table_size: TABLE_SIZE,
            escape_multiplier: ESCAPE_MULTIPLIER,
            seed: solve_seed,
        },
    );
    let matched = res.recovered == Some(x_secret);
    assert!(matched, "single solve failed to recover secret");
    println!(
        "{{\"curve\":\"{}\",\"walk\":\"{}\",\"w\":{},\"seed\":{},\"matched\":{},\"steps\":{},\"muls\":{},\"sqrs\":{},\"invs\":{},\"cost_w10\":{},\"cost_w30\":{},\"escapes\":{},\"fallbacks\":{}}}",
        curve.id,
        walk.as_str(),
        w,
        seed,
        matched,
        res.steps,
        res.ops.muls,
        res.ops.sqrs,
        res.ops.invs,
        res.ops.cost(10),
        res.ops.cost(30),
        res.escapes,
        res.fallbacks
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.iter().any(|a| a == "--single") {
        let mut curve_id = "p65537".to_string();
        let mut walk_str = "plain_dp_rho".to_string();
        let mut w: usize = 64;
        let mut seed: u64 = 1;
        let mut i = 1;
        while i < args.len() {
            match args[i].as_str() {
                "--curve" => {
                    curve_id = args[i + 1].clone();
                    i += 2;
                }
                "--walk" => {
                    walk_str = args[i + 1].clone();
                    i += 2;
                }
                "--w" => {
                    w = args[i + 1].parse().expect("valid w");
                    i += 2;
                }
                "--seed" => {
                    seed = args[i + 1].parse().expect("valid seed");
                    i += 2;
                }
                _ => i += 1,
            }
        }
        run_single(&curve_id, &walk_str, w, seed);
    } else {
        let mut out_path = "data/grid.jsonl".to_string();
        let mut aa_path = "data/aa.jsonl".to_string();
        let mut i = 1;
        while i < args.len() {
            match args[i].as_str() {
                "--out" => {
                    out_path = args[i + 1].clone();
                    i += 2;
                }
                "--aa-out" => {
                    aa_path = args[i + 1].clone();
                    i += 2;
                }
                _ => i += 1,
            }
        }
        run_grid(&out_path, &aa_path);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn curves_are_on_curve_and_prime_order() {
        for &c in &CURVES {
            let g = c.generator();
            assert!(c.is_on_curve(g), "{} generator not on curve", c.id);
            assert_eq!(c.scalar_mul_raw(c.n, g), Point::Inf, "{} order mismatch", c.id);
            assert_ne!(c.scalar_mul_raw(c.n - 1, g), Point::Inf, "{} order too small", c.id);
        }
    }

    #[test]
    fn shared_denominator_matches_affine_add_and_sub() {
        let c = CURVES[0];
        let g = c.generator();
        let p = c.scalar_mul_raw(1234, g);
        let r = c.scalar_mul_raw(5678, g);
        let (xp, yp) = match p {
            Point::Affine(x, y) => (x, y),
            Point::Inf => unreachable!(),
        };
        let (xr, yr) = match r {
            Point::Affine(x, y) => (x, y),
            Point::Inf => unreachable!(),
        };
        assert_ne!(xp, xr);
        let mut ops = OpCounter::default();
        let inv = inv_mod(sub_mod(xp, xr, c.p), c.p, &mut ops);
        let ((x_plus, l_p), (x_minus, l_m)) = c.shared_pm_candidates(xp, yp, xr, yr, inv, &mut ops);
        let y_plus = c.finish_y(xp, yp, x_plus, l_p, &mut ops);
        let y_minus = c.finish_y(xp, yp, x_minus, l_m, &mut ops);
        assert_eq!(Point::Affine(x_plus, y_plus), c.add_raw(p, r));
        assert_eq!(Point::Affine(x_minus, y_minus), c.add_raw(p, c.neg_point(r)));
        // Exact op count: 1I (inv) + 2M+2S (shared_pm_candidates) + 2M (two finish_y calls)
        assert_eq!(ops, OpCounter { muls: 4, sqrs: 2, invs: 1 });
    }

    #[test]
    fn batch_inv_exact_and_op_count() {
        let p = 65537u64;
        let vals = [3u64, 17, 257, 12345, 65536];
        let mut ops = OpCounter::default();
        let mut out = Vec::new();
        batch_inv(&vals, p, &mut ops, &mut out);
        for (&v, &iv) in vals.iter().zip(out.iter()) {
            assert_eq!(mul_mod_raw(v, iv, p), 1);
        }
        let m = vals.len() as u64;
        assert_eq!(ops.invs, 1);
        assert_eq!(ops.muls, 3 * (m - 1));
        assert_eq!(ops.sqrs, 0);
    }

    #[test]
    fn all_four_walks_recover_blind_secret() {
        let c = CURVES[0];
        let g = c.generator();
        let x_secret = 42424u64;
        let q = c.scalar_mul_raw(x_secret, g);
        for &walk in &WalkKind::ALL {
            for &w in &[1usize, 16] {
                let res = solve_rho(
                    c,
                    q,
                    SolveConfig {
                        walk,
                        batch_w: w,
                        dp_bits: DP_BITS,
                        table_size: TABLE_SIZE,
                        escape_multiplier: ESCAPE_MULTIPLIER,
                        seed: 999,
                    },
                );
                assert_eq!(
                    res.recovered,
                    Some(x_secret),
                    "{:?} W={} failed: steps={} dp_hits={} dp_coll={} escapes={} fallbacks={}",
                    walk,
                    w,
                    res.steps,
                    res.dp_hits,
                    res.dp_collisions,
                    res.escapes,
                    res.fallbacks
                );
                assert!(res.ops.invs > 0);
            }
        }
    }
}
