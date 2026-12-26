#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

pub const BATCH_W: usize = 16;
pub const STEP_R: usize = 32;
pub const DP_BITS: u32 = 5;
pub const DP_MASK: u64 = (1u64 << DP_BITS) - 1;
pub const MAX_STEPS_PER_WALK: u64 = 20 * (1u64 << DP_BITS);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Arm {
    Glv6Only,
    Glv6BestOf2Full,
    Glv6BestOf2CheapX,
    Glv6BestOf2SharedBatch,
}

impl Arm {
    pub const ALL: [Arm; 4] = [
        Arm::Glv6Only,
        Arm::Glv6BestOf2Full,
        Arm::Glv6BestOf2CheapX,
        Arm::Glv6BestOf2SharedBatch,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Arm::Glv6Only => "glv6_only",
            Arm::Glv6BestOf2Full => "glv6_bestof2_full",
            Arm::Glv6BestOf2CheapX => "glv6_bestof2_cheap_x",
            Arm::Glv6BestOf2SharedBatch => "glv6_bestof2_shared_batch",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Point {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl Point {
    pub const INF: Point = Point {
        x: 0,
        y: 0,
        inf: true,
    };

    #[inline]
    pub fn affine(x: u64, y: u64) -> Point {
        Point { x, y, inf: false }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub bits: u32,
    pub p: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
    pub omega: u64,
    pub omega2: u64,
    pub lambda: u64,
    pub lambda2: u64,
}

pub const FROZEN_CURVES: [Curve; 3] = [
    Curve {
        bits: 20,
        p: 786547,
        b: 3,
        n: 787519,
        g: Point {
            x: 1,
            y: 786545,
            inf: false,
        },
        omega: 400157,
        omega2: (400157u64 * 400157u64) % 786547,
        lambda: 665302,
        lambda2: (665302u64 * 665302u64) % 787519,
    },
    Curve {
        bits: 22,
        p: 3145903,
        b: 3,
        n: 3144469,
        g: Point {
            x: 1,
            y: 2,
            inf: false,
        },
        omega: 545872,
        omega2: (545872u64 * 545872u64) % 3145903,
        lambda: 2615634,
        lambda2: (2615634u64 * 2615634u64) % 3144469,
    },
    Curve {
        bits: 24,
        p: 12583003,
        b: 2,
        n: 12586051,
        g: Point {
            x: 2,
            y: 9597535,
            inf: false,
        },
        omega: 2894873,
        omega2: (2894873u64 * 2894873u64) % 12583003,
        lambda: 2943210,
        lambda2: (2943210u64 * 2943210u64) % 12586051,
    },
];

#[derive(Clone, Copy, Debug, Default)]
pub struct Counters {
    pub steps: u64,
    pub muls: u64,
    pub sqrs: u64,
    pub invs: u64,
    pub restarts: u64,
    pub dps_stored: u64,
    pub escapes: u64,
}

impl Counters {
    #[inline]
    pub fn fpm(&self) -> u64 {
        self.muls + self.sqrs
    }
    #[inline]
    pub fn ops10(&self) -> u64 {
        self.fpm() + 10 * self.invs
    }
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.fpm() + 30 * self.invs
    }
}

#[derive(Clone, Copy, Debug)]
pub struct SolveResult {
    pub x_hat: u64,
    pub verified: bool,
    pub counters: Counters,
    pub elapsed_ns: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn range(&mut self, upper: u64) -> u64 {
        self.next_u64() % upper
    }
}

#[inline]
pub fn mix_x(x: u64) -> u64 {
    let mut z = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[inline]
pub fn mix_xy(x: u64, y: u64) -> u64 {
    mix_x(x ^ y.rotate_left(17))
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

#[inline]
pub fn mod_neg(a: u64, m: u64) -> u64 {
    if a == 0 {
        0
    } else {
        m - a
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, m: u64) -> u64 {
    debug_assert!(a != 0);
    mod_pow(a, m - 2, m)
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = mod_mul(pt.y, pt.y, self.p);
        let x2 = mod_mul(pt.x, pt.x, self.p);
        let rhs = mod_add(mod_mul(x2, pt.x, self.p), self.b, self.p);
        lhs == rhs
    }

    pub fn add_raw(&self, p1: Point, p2: Point) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        let p = self.p;
        if p1.x == p2.x {
            if mod_add(p1.y, p2.y, p) == 0 {
                return Point::INF;
            }
            let num = mod_mul(3, mod_mul(p1.x, p1.x, p), p);
            let den = mod_add(p1.y, p1.y, p);
            let lam = mod_mul(num, mod_inv(den, p), p);
            let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), p1.x, p), p2.x, p);
            let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, p), p), p1.y, p);
            return Point::affine(x3, y3);
        }
        let num = mod_sub(p2.y, p1.y, p);
        let den = mod_sub(p2.x, p1.x, p);
        let lam = mod_mul(num, mod_inv(den, p), p);
        let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), p1.x, p), p2.x, p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, p), p), p1.y, p);
        Point::affine(x3, y3)
    }

    pub fn double_counted(&self, pt: Point, c: &mut Counters) -> Point {
        if pt.inf || pt.y == 0 {
            return Point::INF;
        }
        let p = self.p;
        let x2 = mod_mul(pt.x, pt.x, p);
        c.sqrs += 1;
        let num = mod_add(mod_add(x2, x2, p), x2, p);
        let den = mod_add(pt.y, pt.y, p);
        let inv = mod_inv(den, p);
        c.invs += 1;
        let lam = mod_mul(num, inv, p);
        c.muls += 1;
        let lam2 = mod_mul(lam, lam, p);
        c.sqrs += 1;
        let x3 = mod_sub(lam2, mod_add(pt.x, pt.x, p), p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(pt.x, x3, p), p), pt.y, p);
        c.muls += 1;
        Point::affine(x3, y3)
    }

    pub fn add_counted(&self, p1: Point, p2: Point, c: &mut Counters) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        let p = self.p;
        if p1.x == p2.x {
            if mod_add(p1.y, p2.y, p) == 0 {
                return Point::INF;
            }
            return self.double_counted(p1, c);
        }
        let num = mod_sub(p2.y, p1.y, p);
        let den = mod_sub(p2.x, p1.x, p);
        let inv = mod_inv(den, p);
        c.invs += 1;
        let lam = mod_mul(num, inv, p);
        c.muls += 1;
        let lam2 = mod_mul(lam, lam, p);
        c.sqrs += 1;
        let x3 = mod_sub(mod_sub(lam2, p1.x, p), p2.x, p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, p), p), p1.y, p);
        c.muls += 1;
        Point::affine(x3, y3)
    }

    pub fn mul_raw(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::INF;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_raw(acc, base);
            }
            base = self.add_raw(base, base);
            k >>= 1;
        }
        acc
    }

    /// Standard 2-mul GLV-6 x-orbit canonicalization (`x1 = ω*x`, `x2 = ω^2*x`).
    #[inline]
    pub fn canon_x_glv6_2mul(&self, x: u64, c: &mut Counters) -> (u64, u8) {
        let x1 = mod_mul(x, self.omega, self.p);
        let x2 = mod_mul(x, self.omega2, self.p);
        c.muls += 2;
        if x <= x1 && x <= x2 {
            (x, 0)
        } else if x1 <= x2 {
            (x1, 1)
        } else {
            (x2, 2)
        }
    }

    /// Low-cost 1-mul GLV-6 x-orbit canonicalization using `ω^2*x = -(x + ω*x) mod p`.
    #[inline]
    pub fn canon_x_glv6_1mul(&self, x: u64, c: &mut Counters) -> (u64, u8) {
        let x1 = mod_mul(x, self.omega, self.p);
        let x2 = mod_neg(mod_add(x, x1, self.p), self.p);
        c.muls += 1;
        if x <= x1 && x <= x2 {
            (x, 0)
        } else if x1 <= x2 {
            (x1, 1)
        } else {
            (x2, 2)
        }
    }

    #[inline]
    pub fn glv_mult(&self, x_idx: u8, negated: bool) -> u64 {
        let base = match x_idx {
            0 => 1,
            1 => self.lambda,
            _ => self.lambda2,
        };
        if negated {
            mod_neg(base, self.n)
        } else {
            base
        }
    }

    #[inline]
    pub fn canon_glv6(&self, pt: Point, use_1mul: bool, c: &mut Counters) -> (Point, u64) {
        if pt.inf {
            return (pt, 1);
        }
        let (cx, xi) = if use_1mul {
            self.canon_x_glv6_1mul(pt.x, c)
        } else {
            self.canon_x_glv6_2mul(pt.x, c)
        };
        let ny = mod_neg(pt.y, self.p);
        let (cy, neg) = if pt.y <= ny { (pt.y, false) } else { (ny, true) };
        (Point::affine(cx, cy), self.glv_mult(xi, neg))
    }

    #[inline]
    pub fn canon_apply_ab(&self, a: u64, b: u64, mult: u64) -> (u64, u64) {
        if mult == 1 {
            (a, b)
        } else if mult == self.n - 1 {
            (mod_neg(a, self.n), mod_neg(b, self.n))
        } else {
            (mod_mul(a, mult, self.n), mod_mul(b, mult, self.n))
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct Walker {
    pt: Point,
    a: u64,
    b: u64,
    prev_x: u64,
    has_prev: bool,
    seg_steps: u64,
}

#[derive(Clone, Copy, Debug)]
struct StepEntry {
    pt: Point,
    neg_y: u64,
    a: u64,
    b: u64,
}

fn spawn_walker(
    curve: &Curve,
    q: Point,
    use_1mul: bool,
    rng: &mut SplitMix64,
    c: &mut Counters,
) -> Walker {
    loop {
        let a = 1 + rng.range(curve.n - 1);
        let b = 1 + rng.range(curve.n - 1);
        let pt = curve.add_raw(curve.mul_raw(a, curve.g), curve.mul_raw(b, q));
        if pt.inf {
            continue;
        }
        let (cpt, mult) = curve.canon_glv6(pt, use_1mul, c);
        let (ca, cb) = curve.canon_apply_ab(a, b, mult);
        return Walker {
            pt: cpt,
            a: ca,
            b: cb,
            prev_x: 0,
            has_prev: false,
            seg_steps: 0,
        };
    }
}

fn build_step_table(curve: &Curve, q: Point, rng: &mut SplitMix64) -> [StepEntry; STEP_R] {
    let mut table = [StepEntry {
        pt: Point::INF,
        neg_y: 0,
        a: 0,
        b: 0,
    }; STEP_R];
    for slot in &mut table {
        loop {
            let a = 1 + rng.range(curve.n - 1);
            let b = 1 + rng.range(curve.n - 1);
            let pt = curve.add_raw(curve.mul_raw(a, curve.g), curve.mul_raw(b, q));
            if !pt.inf {
                let neg_y = mod_neg(pt.y, curve.p);
                *slot = StepEntry { pt, neg_y, a, b };
                break;
            }
        }
    }
    table
}

#[inline]
fn batch_inv(vals: &[u64; BATCH_W], count: usize, p: u64, out: &mut [u64; BATCH_W], c: &mut Counters) {
    if count == 0 {
        return;
    }
    let mut pref = [0u64; BATCH_W];
    pref[0] = vals[0];
    for i in 1..count {
        pref[i] = mod_mul(pref[i - 1], vals[i], p);
        c.muls += 1;
    }
    let mut acc = mod_inv(pref[count - 1], p);
    c.invs += 1;
    for i in (1..count).rev() {
        out[i] = mod_mul(acc, pref[i - 1], p);
        acc = mod_mul(acc, vals[i], p);
        c.muls += 2;
    }
    out[0] = acc;
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn finalize_winner(
    curve: &Curve,
    w: Walker,
    s: StepEntry,
    pick_plus: bool,
    lam: u64,
    x_raw: u64,
    cx: u64,
    xi: u8,
    c: &mut Counters,
) -> (Point, u64, u64) {
    let p = curve.p;
    let n = curve.n;
    let y_raw = mod_sub(mod_mul(lam, mod_sub(w.pt.x, x_raw, p), p), w.pt.y, p);
    c.muls += 1;
    let ny = mod_neg(y_raw, p);
    let (cy, neg) = if y_raw <= ny { (y_raw, false) } else { (ny, true) };
    let mult = curve.glv_mult(xi, neg);
    let (a_next, b_next) = if pick_plus {
        (mod_add(w.a, s.a, n), mod_add(w.b, s.b, n))
    } else {
        (mod_sub(w.a, s.a, n), mod_sub(w.b, s.b, n))
    };
    let (ca, cb) = curve.canon_apply_ab(a_next, b_next, mult);
    (Point::affine(cx, cy), ca, cb)
}

#[allow(clippy::too_many_arguments)]
fn handle_dp_or_restart(
    curve: &Curve,
    q: Point,
    use_1mul: bool,
    i: usize,
    walkers: &mut [Walker; BATCH_W],
    dp_table: &mut HashMap<(u64, u64), (u64, u64)>,
    rng: &mut SplitMix64,
    c: &mut Counters,
) -> Option<u64> {
    let w = walkers[i];
    if (mix_x(w.pt.x) & DP_MASK) == 0 {
        let key = (w.pt.x, w.pt.y);
        if let Some(&(a1, b1)) = dp_table.get(&key) {
            if b1 == w.b {
                c.restarts += 1;
                walkers[i] = spawn_walker(curve, q, use_1mul, rng, c);
                return None;
            }
            let num = mod_sub(a1, w.a, curve.n);
            let den = mod_sub(w.b, b1, curve.n);
            let x_hat = mod_mul(num, mod_inv(den, curve.n), curve.n);
            return Some(x_hat);
        }
        dp_table.insert(key, (w.a, w.b));
        c.dps_stored += 1;
    }
    if w.seg_steps >= MAX_STEPS_PER_WALK {
        c.restarts += 1;
        walkers[i] = spawn_walker(curve, q, use_1mul, rng, c);
    }
    None
}

pub fn solve_instance(curve: &Curve, q: Point, arm: Arm, walk_seed: u64) -> SolveResult {
    let t0 = Instant::now();
    let mut c = Counters::default();
    let mut rng = SplitMix64::new(walk_seed);
    let steps_table = build_step_table(curve, q, &mut rng);
    let use_1mul = matches!(arm, Arm::Glv6BestOf2SharedBatch);

    let mut walkers = [Walker {
        pt: Point::INF,
        a: 0,
        b: 0,
        prev_x: 0,
        has_prev: false,
        seg_steps: 0,
    }; BATCH_W];
    for w in &mut walkers {
        *w = spawn_walker(curve, q, use_1mul, &mut rng, &mut c);
    }

    let mut dp_table: HashMap<(u64, u64), (u64, u64)> = HashMap::with_capacity(256);
    let p = curve.p;
    let n = curve.n;

    let mut dx_vals = [0u64; BATCH_W];
    let mut dx_invs = [0u64; BATCH_W];
    let mut batch_idx = [0usize; BATCH_W];
    let mut chosen_step = [0usize; BATCH_W];

    let x_hat = 'outer: loop {
        let mut batch_len = 0usize;
        let mut all_valid = true;
        for i in 0..BATCH_W {
            let w = walkers[i];
            let s_idx = (mix_xy(w.pt.x, w.pt.y) & ((STEP_R as u64) - 1)) as usize;
            chosen_step[i] = s_idx;
            let s = steps_table[s_idx];
            let dx = mod_sub(s.pt.x, w.pt.x, p);
            if dx == 0 {
                all_valid = false;
                let next_raw = curve.add_counted(w.pt, s.pt, &mut c);
                c.steps += 1;
                if next_raw.inf {
                    c.restarts += 1;
                    walkers[i] = spawn_walker(curve, q, use_1mul, &mut rng, &mut c);
                    continue;
                }
                let na = mod_add(w.a, s.a, n);
                let nb = mod_add(w.b, s.b, n);
                let (cpt, mult) = curve.canon_glv6(next_raw, use_1mul, &mut c);
                let (ca, cb) = curve.canon_apply_ab(na, nb, mult);
                walkers[i] = Walker {
                    pt: cpt,
                    a: ca,
                    b: cb,
                    prev_x: w.pt.x,
                    has_prev: true,
                    seg_steps: w.seg_steps + 1,
                };
                if let Some(ans) = handle_dp_or_restart(
                    curve,
                    q,
                    use_1mul,
                    i,
                    &mut walkers,
                    &mut dp_table,
                    &mut rng,
                    &mut c,
                ) {
                    break 'outer ans;
                }
            } else {
                dx_vals[batch_len] = dx;
                batch_idx[batch_len] = i;
                batch_len += 1;
            }
        }

        batch_inv(&dx_vals, batch_len, p, &mut dx_invs, &mut c);

        for k in 0..batch_len {
            let i = if all_valid { k } else { batch_idx[k] };
            let w = walkers[i];
            let s = steps_table[chosen_step[i]];
            let inv_dx = dx_invs[k];
            let cur_x = w.pt.x;
            c.steps += 1;

            let (next_pt, na, nb) = match arm {
                Arm::Glv6Only => {
                    let dy = mod_sub(s.pt.y, w.pt.y, p);
                    let lam = mod_mul(dy, inv_dx, p);
                    c.muls += 1;
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), w.pt.x, p), s.pt.x, p);
                    c.sqrs += 1;
                    let (cx, xi) = curve.canon_x_glv6_2mul(x3, &mut c);
                    if cx == cur_x || (w.has_prev && cx == w.prev_x) {
                        c.escapes += 1;
                        let dbl = curve.double_counted(w.pt, &mut c);
                        if dbl.inf {
                            c.restarts += 1;
                            walkers[i] = spawn_walker(curve, q, use_1mul, &mut rng, &mut c);
                            continue;
                        }
                        let (cpt, mult) = curve.canon_glv6(dbl, false, &mut c);
                        let (ca, cb) = curve.canon_apply_ab(
                            mod_add(w.a, w.a, n),
                            mod_add(w.b, w.b, n),
                            mult,
                        );
                        (cpt, ca, cb)
                    } else {
                        finalize_winner(curve, w, s, true, lam, x3, cx, xi, &mut c)
                    }
                }
                Arm::Glv6BestOf2Full => {
                    let dy_plus = mod_sub(s.pt.y, w.pt.y, p);
                    let dy_minus = mod_sub(mod_neg(s.pt.y, p), w.pt.y, p);
                    let lam_plus = mod_mul(dy_plus, inv_dx, p);
                    let lam_minus = mod_mul(dy_minus, inv_dx, p);
                    c.muls += 2;
                    let x_plus =
                        mod_sub(mod_sub(mod_mul(lam_plus, lam_plus, p), w.pt.x, p), s.pt.x, p);
                    let x_minus =
                        mod_sub(mod_sub(mod_mul(lam_minus, lam_minus, p), w.pt.x, p), s.pt.x, p);
                    c.sqrs += 2;

                    let (cx_plus, xi_plus) = curve.canon_x_glv6_2mul(x_plus, &mut c);
                    let (cx_minus, xi_minus) = curve.canon_x_glv6_2mul(x_minus, &mut c);

                    let back_plus = cx_plus == cur_x || (w.has_prev && cx_plus == w.prev_x);
                    let back_minus = cx_minus == cur_x || (w.has_prev && cx_minus == w.prev_x);

                    if back_plus && back_minus {
                        c.escapes += 1;
                        let dbl = curve.double_counted(w.pt, &mut c);
                        if dbl.inf {
                            c.restarts += 1;
                            walkers[i] = spawn_walker(curve, q, use_1mul, &mut rng, &mut c);
                            continue;
                        }
                        let (cpt, mult) = curve.canon_glv6(dbl, false, &mut c);
                        let (ca, cb) = curve.canon_apply_ab(
                            mod_add(w.a, w.a, n),
                            mod_add(w.b, w.b, n),
                            mult,
                        );
                        (cpt, ca, cb)
                    } else {
                        let pick_plus = if back_plus {
                            false
                        } else if back_minus {
                            true
                        } else {
                            mix_x(cx_plus) <= mix_x(cx_minus)
                        };
                        if pick_plus {
                            finalize_winner(curve, w, s, true, lam_plus, x_plus, cx_plus, xi_plus, &mut c)
                        } else {
                            finalize_winner(curve, w, s, false, lam_minus, x_minus, cx_minus, xi_minus, &mut c)
                        }
                    }
                }
                Arm::Glv6BestOf2CheapX | Arm::Glv6BestOf2SharedBatch => {
                    let dy_plus = mod_sub(s.pt.y, w.pt.y, p);
                    let sy_neg = if use_1mul {
                        s.neg_y
                    } else {
                        mod_neg(s.pt.y, p)
                    };
                    let dy_minus = mod_sub(sy_neg, w.pt.y, p);
                    let lam_plus = mod_mul(dy_plus, inv_dx, p);
                    let lam_minus = mod_mul(dy_minus, inv_dx, p);
                    c.muls += 2;
                    let x_plus =
                        mod_sub(mod_sub(mod_mul(lam_plus, lam_plus, p), w.pt.x, p), s.pt.x, p);
                    let x_minus =
                        mod_sub(mod_sub(mod_mul(lam_minus, lam_minus, p), w.pt.x, p), s.pt.x, p);
                    c.sqrs += 2;

                    // Cheap x-coord-only selector: score raw x_+ vs x_- with ZERO omega*x muls on loser.
                    let prefer_plus = mix_x(x_plus) <= mix_x(x_minus);
                    let (first_plus, first_lam, first_x, alt_lam, alt_x) = if prefer_plus {
                        (true, lam_plus, x_plus, lam_minus, x_minus)
                    } else {
                        (false, lam_minus, x_minus, lam_plus, x_plus)
                    };

                    let (cx1, xi1) = if use_1mul {
                        curve.canon_x_glv6_1mul(first_x, &mut c)
                    } else {
                        curve.canon_x_glv6_2mul(first_x, &mut c)
                    };
                    let back1 = cx1 == cur_x || (w.has_prev && cx1 == w.prev_x);

                    if !back1 {
                        finalize_winner(curve, w, s, first_plus, first_lam, first_x, cx1, xi1, &mut c)
                    } else {
                        // Rare backtrack fallback: canonicalize the alternate candidate.
                        let (cx2, xi2) = if use_1mul {
                            curve.canon_x_glv6_1mul(alt_x, &mut c)
                        } else {
                            curve.canon_x_glv6_2mul(alt_x, &mut c)
                        };
                        let back2 = cx2 == cur_x || (w.has_prev && cx2 == w.prev_x);
                        if !back2 {
                            finalize_winner(curve, w, s, !first_plus, alt_lam, alt_x, cx2, xi2, &mut c)
                        } else {
                            c.escapes += 1;
                            let dbl = curve.double_counted(w.pt, &mut c);
                            if dbl.inf {
                                c.restarts += 1;
                                walkers[i] = spawn_walker(curve, q, use_1mul, &mut rng, &mut c);
                                continue;
                            }
                            let (cpt, mult) = curve.canon_glv6(dbl, use_1mul, &mut c);
                            let (ca, cb) = curve.canon_apply_ab(
                                mod_add(w.a, w.a, n),
                                mod_add(w.b, w.b, n),
                                mult,
                            );
                            (cpt, ca, cb)
                        }
                    }
                }
            };

            walkers[i] = Walker {
                pt: next_pt,
                a: na,
                b: nb,
                prev_x: cur_x,
                has_prev: true,
                seg_steps: w.seg_steps + 1,
            };

            if let Some(ans) = handle_dp_or_restart(
                curve,
                q,
                use_1mul,
                i,
                &mut walkers,
                &mut dp_table,
                &mut rng,
                &mut c,
            ) {
                break 'outer ans;
            }
        }
    };

    let elapsed_ns = t0.elapsed().as_nanos() as u64;
    let verified = curve.mul_raw(x_hat, curve.g) == q;
    SolveResult {
        x_hat,
        verified,
        counters: c,
        elapsed_ns,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_frozen_curves_and_1mul_identity() {
        for curve in &FROZEN_CURVES {
            assert!(curve.is_on_curve(curve.g));
            assert!(curve.mul_raw(curve.n, curve.g).inf);
            assert_eq!(
                (mod_mul(curve.omega, curve.omega, curve.p) + curve.omega + 1) % curve.p,
                0
            );
            assert_eq!(
                (mod_mul(curve.lambda, curve.lambda, curve.n) + curve.lambda + 1) % curve.n,
                0
            );
            let psi_g = Point::affine(mod_mul(curve.omega, curve.g.x, curve.p), curve.g.y);
            assert_eq!(curve.mul_raw(curve.lambda, curve.g), psi_g);

            // Check 1-mul GLV-6 identity matches 2-mul GLV-6 on 1,000 samples.
            let mut rng = SplitMix64::new(0xC0FF_EE00 ^ curve.bits as u64);
            let mut c1 = Counters::default();
            let mut c2 = Counters::default();
            for _ in 0..1000 {
                let x = rng.range(curve.p);
                assert_eq!(
                    curve.canon_x_glv6_1mul(x, &mut c1),
                    curve.canon_x_glv6_2mul(x, &mut c2)
                );
            }
            assert_eq!(c1.muls, 1000);
            assert_eq!(c2.muls, 2000);
        }
    }

    #[test]
    fn test_all_arms_solve_exactly() {
        for curve in &FROZEN_CURVES {
            let mut rng = SplitMix64::new(0x1234_5678 ^ (curve.bits as u64));
            for ti in 0..3 {
                let x = 1 + rng.range(curve.n - 1);
                let q = curve.mul_raw(x, curve.g);
                for (ai, &arm) in Arm::ALL.iter().enumerate() {
                    let res = solve_instance(curve, q, arm, 999 + ti * 13 + ai as u64);
                    assert!(res.verified, "bits={} arm={}", curve.bits, arm.name());
                    assert_eq!(res.x_hat, x);
                }
            }
        }
    }
}
