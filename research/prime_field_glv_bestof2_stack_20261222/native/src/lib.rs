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
    PlainNoAut,
    NegOnly,
    Glv6Only,
    BestOf2NoAut,
    Glv6BestOf2,
}

impl Arm {
    pub const ALL: [Arm; 5] = [
        Arm::PlainNoAut,
        Arm::NegOnly,
        Arm::Glv6Only,
        Arm::BestOf2NoAut,
        Arm::Glv6BestOf2,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Arm::PlainNoAut => "rho_plain_no_aut",
            Arm::NegOnly => "rho_neg_only",
            Arm::Glv6Only => "rho_glv6_only",
            Arm::BestOf2NoAut => "rho_bestof2_no_aut",
            Arm::Glv6BestOf2 => "rho_glv6_bestof2",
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

pub const FROZEN_CURVES: [Curve; 4] = [
    Curve {
        bits: 16,
        p: 49279,
        b: 3,
        n: 49033,
        g: Point {
            x: 1,
            y: 2,
            inf: false,
        },
        omega: 43494,
        omega2: (43494u64 * 43494u64) % 49279,
        lambda: 9207,
        lambda2: (9207u64 * 9207u64) % 49033,
    },
    Curve {
        bits: 18,
        p: 196771,
        b: 2,
        n: 197569,
        g: Point {
            x: 3,
            y: 185102,
            inf: false,
        },
        omega: 51599,
        omega2: (51599u64 * 51599u64) % 196771,
        lambda: 111518,
        lambda2: (111518u64 * 111518u64) % 197569,
    },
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

    #[inline]
    pub fn canon_neg(&self, pt: Point) -> (Point, u64) {
        if pt.inf {
            return (pt, 1);
        }
        let ny = mod_neg(pt.y, self.p);
        if pt.y <= ny {
            (pt, 1)
        } else {
            (Point::affine(pt.x, ny), self.n - 1)
        }
    }

    #[inline]
    pub fn canon_x_glv6(&self, x: u64, c: &mut Counters) -> (u64, u8) {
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
    pub fn canon_glv6(&self, pt: Point, c: &mut Counters) -> (Point, u64) {
        if pt.inf {
            return (pt, 1);
        }
        let (cx, xi) = self.canon_x_glv6(pt.x, c);
        let ny = mod_neg(pt.y, self.p);
        let (cy, neg) = if pt.y <= ny { (pt.y, false) } else { (ny, true) };
        (Point::affine(cx, cy), self.glv_mult(xi, neg))
    }

    #[inline]
    pub fn canonicalize_for_arm(&self, arm: Arm, pt: Point, c: &mut Counters) -> (Point, u64) {
        match arm {
            Arm::PlainNoAut | Arm::BestOf2NoAut => (pt, 1),
            Arm::NegOnly => self.canon_neg(pt),
            Arm::Glv6Only | Arm::Glv6BestOf2 => self.canon_glv6(pt, c),
        }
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
    a: u64,
    b: u64,
}

fn spawn_walker(curve: &Curve, q: Point, arm: Arm, rng: &mut SplitMix64, c: &mut Counters) -> Walker {
    loop {
        let a = 1 + rng.range(curve.n - 1);
        let b = 1 + rng.range(curve.n - 1);
        let pt = curve.add_raw(curve.mul_raw(a, curve.g), curve.mul_raw(b, q));
        if pt.inf {
            continue;
        }
        let (cpt, mult) = curve.canonicalize_for_arm(arm, pt, c);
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
        a: 0,
        b: 0,
    }; STEP_R];
    for slot in &mut table {
        loop {
            let a = 1 + rng.range(curve.n - 1);
            let b = 1 + rng.range(curve.n - 1);
            let pt = curve.add_raw(curve.mul_raw(a, curve.g), curve.mul_raw(b, q));
            if !pt.inf {
                *slot = StepEntry { pt, a, b };
                break;
            }
        }
    }
    table
}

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

pub fn solve_instance(curve: &Curve, q: Point, arm: Arm, walk_seed: u64) -> SolveResult {
    let t0 = Instant::now();
    let mut c = Counters::default();
    let mut rng = SplitMix64::new(walk_seed);
    let steps_table = build_step_table(curve, q, &mut rng);

    let mut walkers = [Walker {
        pt: Point::INF,
        a: 0,
        b: 0,
        prev_x: 0,
        has_prev: false,
        seg_steps: 0,
    }; BATCH_W];
    for w in &mut walkers {
        *w = spawn_walker(curve, q, arm, &mut rng, &mut c);
    }

    let mut dp_table: HashMap<(u64, u64), (u64, u64)> = HashMap::with_capacity(256);
    let p = curve.p;
    let n = curve.n;
    let is_bestof2 = matches!(arm, Arm::BestOf2NoAut | Arm::Glv6BestOf2);
    let is_aut = !matches!(arm, Arm::PlainNoAut | Arm::BestOf2NoAut);
    let is_glv6 = matches!(arm, Arm::Glv6Only | Arm::Glv6BestOf2);

    let mut dx_vals = [0u64; BATCH_W];
    let mut dx_invs = [0u64; BATCH_W];
    let mut batch_idx = [0usize; BATCH_W];
    let mut chosen_step = [0usize; BATCH_W];

    let x_hat = 'outer: loop {
        let mut batch_len = 0usize;
        for i in 0..BATCH_W {
            let w = walkers[i];
            let s_idx = (mix_xy(w.pt.x, w.pt.y) & ((STEP_R as u64) - 1)) as usize;
            chosen_step[i] = s_idx;
            let s = steps_table[s_idx];
            let dx = mod_sub(s.pt.x, w.pt.x, p);
            if dx == 0 {
                // Rare collision x_P == x_S: handle directly outside batch inversion.
                let next_raw = curve.add_counted(w.pt, s.pt, &mut c);
                c.steps += 1;
                if next_raw.inf {
                    c.restarts += 1;
                    walkers[i] = spawn_walker(curve, q, arm, &mut rng, &mut c);
                    continue;
                }
                let na = mod_add(w.a, s.a, n);
                let nb = mod_add(w.b, s.b, n);
                let (cpt, mult) = curve.canonicalize_for_arm(arm, next_raw, &mut c);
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
                    arm,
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
            let i = batch_idx[k];
            let w = walkers[i];
            let s = steps_table[chosen_step[i]];
            let inv_dx = dx_invs[k];
            let cur_x = w.pt.x;
            c.steps += 1;

            let (mut next_pt, mut na, mut nb, need_canon) = if is_bestof2 {
                // Shared inversion for (P + S) and (P - S)
                let dy_plus = mod_sub(s.pt.y, w.pt.y, p);
                let dy_minus = mod_sub(mod_neg(s.pt.y, p), w.pt.y, p);
                let lam_plus = mod_mul(dy_plus, inv_dx, p);
                let lam_minus = mod_mul(dy_minus, inv_dx, p);
                c.muls += 2;
                let x_plus = mod_sub(mod_sub(mod_mul(lam_plus, lam_plus, p), w.pt.x, p), s.pt.x, p);
                let x_minus =
                    mod_sub(mod_sub(mod_mul(lam_minus, lam_minus, p), w.pt.x, p), s.pt.x, p);
                c.sqrs += 2;

                let (cx_plus, xi_plus, cx_minus, xi_minus) = if is_glv6 {
                    let (cp, ip) = curve.canon_x_glv6(x_plus, &mut c);
                    let (cm, im) = curve.canon_x_glv6(x_minus, &mut c);
                    (cp, ip, cm, im)
                } else {
                    (x_plus, 0, x_minus, 0)
                };

                let back_plus = cx_plus == cur_x || (w.has_prev && cx_plus == w.prev_x);
                let back_minus = cx_minus == cur_x || (w.has_prev && cx_minus == w.prev_x);

                if back_plus && back_minus {
                    // Both candidates backtrack: stateless doubling escape.
                    c.escapes += 1;
                    let dbl = curve.double_counted(w.pt, &mut c);
                    if dbl.inf {
                        c.restarts += 1;
                        walkers[i] = spawn_walker(curve, q, arm, &mut rng, &mut c);
                        continue;
                    }
                    let (cpt, mult) = curve.canonicalize_for_arm(arm, dbl, &mut c);
                    let (ca, cb) = curve.canon_apply_ab(mod_add(w.a, w.a, n), mod_add(w.b, w.b, n), mult);
                    walkers[i] = Walker {
                        pt: cpt,
                        a: ca,
                        b: cb,
                        prev_x: cur_x,
                        has_prev: true,
                        seg_steps: w.seg_steps + 1,
                    };
                    if let Some(ans) = handle_dp_or_restart(
                        curve,
                        q,
                        arm,
                        i,
                        &mut walkers,
                        &mut dp_table,
                        &mut rng,
                        &mut c,
                    ) {
                        break 'outer ans;
                    }
                    continue;
                }

                // Non-DP-first hash-min selector (strictly independent of DP predicate).
                let pick_plus = if back_plus {
                    false
                } else if back_minus {
                    true
                } else {
                    mix_x(cx_plus) <= mix_x(cx_minus)
                };

                if pick_plus {
                    let y_plus = mod_sub(mod_mul(lam_plus, mod_sub(w.pt.x, x_plus, p), p), w.pt.y, p);
                    c.muls += 1;
                    let a_p = mod_add(w.a, s.a, n);
                    let b_p = mod_add(w.b, s.b, n);
                    if is_glv6 {
                        let ny = mod_neg(y_plus, p);
                        let (cy, neg) = if y_plus <= ny {
                            (y_plus, false)
                        } else {
                            (ny, true)
                        };
                        let mult = curve.glv_mult(xi_plus, neg);
                        let (ca, cb) = curve.canon_apply_ab(a_p, b_p, mult);
                        (Point::affine(cx_plus, cy), ca, cb, false)
                    } else {
                        (Point::affine(x_plus, y_plus), a_p, b_p, false)
                    }
                } else {
                    let y_minus =
                        mod_sub(mod_mul(lam_minus, mod_sub(w.pt.x, x_minus, p), p), w.pt.y, p);
                    c.muls += 1;
                    let a_m = mod_sub(w.a, s.a, n);
                    let b_m = mod_sub(w.b, s.b, n);
                    if is_glv6 {
                        let ny = mod_neg(y_minus, p);
                        let (cy, neg) = if y_minus <= ny {
                            (y_minus, false)
                        } else {
                            (ny, true)
                        };
                        let mult = curve.glv_mult(xi_minus, neg);
                        let (ca, cb) = curve.canon_apply_ab(a_m, b_m, mult);
                        (Point::affine(cx_minus, cy), ca, cb, false)
                    } else {
                        (Point::affine(x_minus, y_minus), a_m, b_m, false)
                    }
                }
            } else {
                // Standard affine r-adding step.
                let dy = mod_sub(s.pt.y, w.pt.y, p);
                let lam = mod_mul(dy, inv_dx, p);
                c.muls += 1;
                let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), w.pt.x, p), s.pt.x, p);
                c.sqrs += 1;
                let y3 = mod_sub(mod_mul(lam, mod_sub(w.pt.x, x3, p), p), w.pt.y, p);
                c.muls += 1;
                let a3 = mod_add(w.a, s.a, n);
                let b3 = mod_add(w.b, s.b, n);
                (Point::affine(x3, y3), a3, b3, is_aut)
            };

            if need_canon {
                let (cpt, mult) = curve.canonicalize_for_arm(arm, next_pt, &mut c);
                let (ca, cb) = curve.canon_apply_ab(na, nb, mult);
                next_pt = cpt;
                na = ca;
                nb = cb;
            }

            // Stateless cycle escape for automorphism-canonicalized r-adding arms.
            if is_aut && !is_bestof2 && (next_pt.x == cur_x || (w.has_prev && next_pt.x == w.prev_x))
            {
                c.escapes += 1;
                let dbl = curve.double_counted(w.pt, &mut c);
                if dbl.inf {
                    c.restarts += 1;
                    walkers[i] = spawn_walker(curve, q, arm, &mut rng, &mut c);
                    continue;
                }
                let (cpt, mult) = curve.canonicalize_for_arm(arm, dbl, &mut c);
                let (ca, cb) =
                    curve.canon_apply_ab(mod_add(w.a, w.a, n), mod_add(w.b, w.b, n), mult);
                next_pt = cpt;
                na = ca;
                nb = cb;
            }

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
                arm,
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

#[allow(clippy::too_many_arguments)]
fn handle_dp_or_restart(
    curve: &Curve,
    q: Point,
    arm: Arm,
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
                walkers[i] = spawn_walker(curve, q, arm, rng, c);
                return None;
            }
            let num = mod_sub(a1, w.a, curve.n);
            let den = mod_sub(w.b, b1, curve.n);
            let x_hat = mod_mul(num, mod_inv(den, curve.n), curve.n);
            return Some(x_hat);
        }
        dp_table.insert(key, (w.a, w.b));
        c.dps_stored += 1;
        walkers[i] = spawn_walker(curve, q, arm, rng, c);
        return None;
    }
    if w.seg_steps >= MAX_STEPS_PER_WALK {
        c.restarts += 1;
        walkers[i] = spawn_walker(curve, q, arm, rng, c);
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_frozen_curves_and_endomorphism() {
        for curve in &FROZEN_CURVES {
            assert!(curve.is_on_curve(curve.g), "bits={}", curve.bits);
            // omega^2 + omega + 1 == 0 mod p
            let w_sum = mod_add(mod_add(curve.omega2, curve.omega, curve.p), 1, curve.p);
            assert_eq!(w_sum, 0, "omega^2+omega+1 != 0 bits={}", curve.bits);
            // lambda^2 + lambda + 1 == 0 mod n
            let l_sum = mod_add(mod_add(curve.lambda2, curve.lambda, curve.n), 1, curve.n);
            assert_eq!(l_sum, 0, "lambda^2+lambda+1 != 0 bits={}", curve.bits);
            // psi(G) == [lambda]G
            let psi_g = Point::affine(mod_mul(curve.omega, curve.g.x, curve.p), curve.g.y);
            assert_eq!(curve.mul_raw(curve.lambda, curve.g), psi_g);
            // [n]G == O
            assert!(curve.mul_raw(curve.n, curve.g).inf);
            // canon_glv6 consistency
            let mut c = Counters::default();
            for k in [1u64, 7, 42, 1234] {
                let pt = curve.mul_raw(k, curve.g);
                let (cpt, mult) = curve.canon_glv6(pt, &mut c);
                assert_eq!(curve.mul_raw(mult, pt), cpt);
                let (cpt2, _) = curve.canon_glv6(cpt, &mut c);
                assert_eq!(cpt, cpt2);
            }
        }
    }

    #[test]
    fn test_all_arms_exact_recovery_16_18() {
        for curve in &FROZEN_CURVES[..2] {
            let mut trng = SplitMix64::new(0xDEAD_BEEF ^ (curve.bits as u64));
            for s in 0..8u64 {
                let x_true = 1 + trng.range(curve.n - 1);
                let q = curve.mul_raw(x_true, curve.g);
                for arm in Arm::ALL {
                    let res = solve_instance(curve, q, arm, 0xCAFE_BABE ^ s);
                    assert!(
                        res.verified && res.x_hat == x_true,
                        "bits={} arm={} x_true={} x_hat={}",
                        curve.bits,
                        arm.name(),
                        x_true,
                        res.x_hat
                    );
                }
            }
        }
    }
}
