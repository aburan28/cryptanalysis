//! Panel 1 (Table A Koblitz E_0(F_{2^n}), n in {23, 29, 37, 43}) and
//! Panel 2 (ECC2K-130, n = 131, Poly131 vs ONB-II canonicalisation & live signed-Frobenius walk).

use std::collections::HashMap;
use std::time::Instant;

use crate::gf2::{BasisIso131, Fe131, FieldCounters, Gf2Small, Onb131, Poly131};
use crate::stats::{format_hex_131, ols_log_log, summarize, OlsFit, SplitMix64, SummaryStats};

#[inline]
pub fn mix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

#[inline]
pub fn add_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % (m as u128)) as u64
}

#[inline]
pub fn sub_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mul_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn mod_inv_u64(a: u64, m: u64) -> Option<u64> {
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, (a % m) as i128);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

// ============================================================================
// Small Koblitz curve E_0(F_{2^n}): y^2 + x y = x^3 + 1  (n in {23, 29, 37, 43})
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BinPt {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl BinPt {
    pub const INF: BinPt = BinPt {
        x: 0,
        y: 0,
        inf: true,
    };

    #[inline]
    pub const fn affine(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Debug)]
pub struct KoblitzCurveSmall {
    pub field: Gf2Small,
    pub order_n: u64,
    pub g: BinPt,
    pub tau_lambda: u64,
    pub itoh_tsujii_muls: u32,
    pub dp_bits_plain: u32,
    pub dp_bits_neg: u32,
    pub dp_bits_strong: u32,
    pub lam_pow: Vec<u64>,
}

impl KoblitzCurveSmall {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        n: u32,
        poly_mask: u64,
        order_n: u64,
        gx: u64,
        gy: u64,
        tau_lambda: u64,
        itoh_tsujii_muls: u32,
        dp_bits_plain: u32,
        dp_bits_neg: u32,
        dp_bits_strong: u32,
    ) -> Self {
        let field = Gf2Small::new(n, poly_mask);
        let g = BinPt::affine(gx, gy);
        let mut lam_pow = vec![1u64; n as usize];
        for j in 1..(n as usize) {
            lam_pow[j] = mul_mod_u64(lam_pow[j - 1], tau_lambda, order_n);
        }
        let curve = Self {
            field,
            order_n,
            g,
            tau_lambda,
            itoh_tsujii_muls,
            dp_bits_plain,
            dp_bits_neg,
            dp_bits_strong,
            lam_pow,
        };
        // Startup cryptographic verification of curve, order, gcd(2n, N)=1, and Frobenius eigenvalue
        assert!(curve.is_on_curve(g), "G not on E_0(F_{{2^{n}}})");
        assert!(curve.mul_scalar(order_n, g).inf, "[N]G != O");
        assert!(!curve.mul_scalar(order_n - 1, g).inf, "[N-1]G == O");
        assert_eq!(gcd_u64(2 * (n as u64), order_n), 1, "gcd(2n, N) != 1");
        assert_eq!(
            mul_mod_u64(curve.lam_pow[(n - 1) as usize], tau_lambda, order_n),
            1,
            "lambda^n != 1 mod N"
        );
        assert_eq!(
            curve.tau(g),
            curve.mul_scalar(tau_lambda, g),
            "tau(G) != [lambda]G"
        );
        curve
    }

    #[inline]
    pub fn is_on_curve(&self, p: BinPt) -> bool {
        if p.inf {
            return true;
        }
        let lhs = self.field.sqr(p.y) ^ self.field.mul(p.x, p.y);
        let rhs = self.field.mul(self.field.sqr(p.x), p.x) ^ 1;
        lhs == rhs
    }

    #[inline]
    pub fn neg(&self, p: BinPt) -> BinPt {
        if p.inf {
            p
        } else {
            BinPt::affine(p.x, p.x ^ p.y)
        }
    }

    #[inline]
    pub fn tau(&self, p: BinPt) -> BinPt {
        if p.inf {
            p
        } else {
            BinPt::affine(self.field.sqr(p.x), self.field.sqr(p.y))
        }
    }

    #[inline]
    pub fn double(&self, p: BinPt) -> BinPt {
        if p.inf || p.x == 0 {
            return BinPt::INF;
        }
        let lam = p.x ^ self.field.mul(p.y, self.field.inv(p.x));
        let x3 = self.field.sqr(lam) ^ lam;
        let y3 = self.field.sqr(p.x) ^ self.field.mul(lam, x3) ^ x3;
        BinPt::affine(x3, y3)
    }

    #[inline]
    pub fn add(&self, p: BinPt, q: BinPt) -> BinPt {
        if p.inf {
            return q;
        }
        if q.inf {
            return p;
        }
        if p.x == q.x {
            if (p.y ^ q.y) == p.x {
                return BinPt::INF;
            }
            return self.double(p);
        }
        let lam = self.field.mul(p.y ^ q.y, self.field.inv(p.x ^ q.x));
        let x3 = self.field.sqr(lam) ^ lam ^ p.x ^ q.x;
        let y3 = self.field.mul(lam, p.x ^ x3) ^ x3 ^ p.y;
        BinPt::affine(x3, y3)
    }

    pub fn mul_scalar(&self, mut k: u64, mut base: BinPt) -> BinPt {
        let mut acc = BinPt::INF;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    /// Montgomery-batched affine addition across `w` lanes: `pts[i] = pts[i] + adds[i]`.
    pub fn batch_add_in_place(
        &self,
        pts: &mut [BinPt],
        adds: &[BinPt],
        dx: &mut [u64],
        inv_dx: &mut [u64],
        scratch: &mut [u64],
        counters: &mut FieldCounters,
    ) {
        let w = pts.len();
        for i in 0..w {
            let p = pts[i];
            let q = adds[i];
            if p.inf || q.inf || p.x == q.x {
                dx[i] = 0;
            } else {
                dx[i] = p.x ^ q.x;
            }
        }
        self.field
            .batch_inv(&dx[..w], &mut inv_dx[..w], &mut scratch[..w], counters);
        for i in 0..w {
            if dx[i] == 0 {
                pts[i] = self.add(pts[i], adds[i]);
                counters.fmul += 2;
                counters.fsqr += 1;
            } else {
                let p = pts[i];
                let q = adds[i];
                let lam = self.field.mul(p.y ^ q.y, inv_dx[i]);
                let x3 = self.field.sqr(lam) ^ lam ^ p.x ^ q.x;
                let y3 = self.field.mul(lam, p.x ^ x3) ^ x3 ^ p.y;
                pts[i] = BinPt::affine(x3, y3);
                counters.fmul += 2;
                counters.fsqr += 1;
            }
        }
    }

    /// Signed-Frobenius canonicalization of a curve point `p`:
    /// Returns `(x_can, j_star, sign_neg)` such that `(-1)^{sign_neg} * tau^{j_star}(p)`
    /// is the unique orbit representative.
    #[inline]
    pub fn canon_point(&self, p: BinPt) -> (u64, u32, bool) {
        let (x_can, j_star) = self.field.canon_x(p.x);
        let y_rot = self.field.sqr_k(p.y, j_star);
        let b = x_can.trailing_zeros();
        let sign_neg = ((y_rot >> b) & 1) != 0;
        (x_can, j_star, sign_neg)
    }

    #[inline]
    pub fn canon_neg_sign(&self, p: BinPt) -> bool {
        let b = p.x.trailing_zeros();
        ((p.y >> b) & 1) != 0
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WalkKind {
    Plain,
    Negation,
    SignedFrob,
}

#[derive(Clone, Debug)]
struct WalkTableSmall {
    r: usize,
    u: Vec<u64>,
    v: Vec<u64>,
    pts: Vec<BinPt>,
    /// For SignedFrob: `tau_pts[h][rot] = tau^rot(pts[h])`
    tau_pts: Vec<Vec<BinPt>>,
}

impl WalkTableSmall {
    fn new(curve: &KoblitzCurveSmall, q_pt: BinPt, r: usize, seed: u64, need_tau: bool) -> Self {
        let mut rng = SplitMix64::new(seed);
        let mut u = Vec::with_capacity(r);
        let mut v = Vec::with_capacity(r);
        let mut pts = Vec::with_capacity(r);
        let mut tau_pts = Vec::new();
        for _ in 0..r {
            let ui = 1 + rng.gen_range_u64(curve.order_n - 1);
            let vi = 1 + rng.gen_range_u64(curve.order_n - 1);
            let pt = curve.add(
                curve.mul_scalar(ui, curve.g),
                curve.mul_scalar(vi, q_pt),
            );
            assert!(!pt.inf);
            u.push(ui);
            v.push(vi);
            pts.push(pt);
        }
        if need_tau {
            let n = curve.field.n as usize;
            tau_pts = Vec::with_capacity(r);
            for &base in &pts {
                let mut row = Vec::with_capacity(n);
                let mut cur = base;
                for _ in 0..n {
                    row.push(cur);
                    cur = curve.tau(cur);
                }
                tau_pts.push(row);
            }
        }
        Self {
            r,
            u,
            v,
            pts,
            tau_pts,
        }
    }
}

#[derive(Clone, Debug)]
struct DpEntrySmall {
    a_can: u64,
    b_can: u64,
    origin_pt: BinPt,
    origin_a: u64,
    origin_b: u64,
    trail_steps: u64,
}

#[derive(Clone, Copy, Debug)]
struct LaneStateSmall {
    pt: BinPt,
    a: u64,
    b: u64,
    origin_pt: BinPt,
    origin_a: u64,
    origin_b: u64,
    trail_steps: u64,
    hist: [u64; 8],
    hist_len: usize,
}

impl LaneStateSmall {
    fn new(pt: BinPt, a: u64, b: u64) -> Self {
        Self {
            pt,
            a,
            b,
            origin_pt: pt,
            origin_a: a,
            origin_b: b,
            trail_steps: 0,
            hist: [0u64; 8],
            hist_len: 0,
        }
    }

    fn reset_origin(&mut self) {
        self.origin_pt = self.pt;
        self.origin_a = self.a;
        self.origin_b = self.b;
        self.trail_steps = 0;
        self.hist = [0u64; 8];
        self.hist_len = 0;
    }

    #[inline]
    fn push_hist(&mut self, key: u64) {
        let len = self.hist_len.min(7);
        for i in (0..len).rev() {
            self.hist[i + 1] = self.hist[i];
        }
        self.hist[0] = key;
        if self.hist_len < 8 {
            self.hist_len += 1;
        }
    }

    #[inline]
    fn in_hist(&self, key: u64) -> bool {
        for i in 0..self.hist_len {
            if self.hist[i] == key {
                return true;
            }
        }
        false
    }
}

#[derive(Clone, Debug)]
pub struct SingleSolveSmall {
    pub steps: u64,
    pub escapes: u64,
    pub counters: FieldCounters,
    pub recovered_k: u64,
    pub verified_k: bool,
    pub replay_verified: bool,
}

#[inline]
fn step_choice_small(
    curve: &KoblitzCurveSmall,
    table: &WalkTableSmall,
    kind: WalkKind,
    p: BinPt,
) -> (BinPt, u64, u64, u64) {
    // Returns (add_pt, da, db, canon_key)
    match kind {
        WalkKind::Plain => {
            let h = (mix64(p.x) as usize) & (table.r - 1);
            (table.pts[h], table.u[h], table.v[h], p.x)
        }
        WalkKind::Negation => {
            let sign_neg = curve.canon_neg_sign(p);
            let h = (mix64(p.x) as usize) & (table.r - 1);
            let base = table.pts[h];
            if sign_neg {
                (
                    curve.neg(base),
                    sub_mod_u64(0, table.u[h], curve.order_n),
                    sub_mod_u64(0, table.v[h], curve.order_n),
                    p.x,
                )
            } else {
                (base, table.u[h], table.v[h], p.x)
            }
        }
        WalkKind::SignedFrob => {
            let (x_can, j_star, sign_neg) = curve.canon_point(p);
            let h = (mix64(x_can) as usize) & (table.r - 1);
            let n = curve.field.n;
            let rot_inv = ((n - j_star) % n) as usize;
            let base = table.tau_pts[h][rot_inv];
            let lpow = curve.lam_pow[rot_inv];
            let da = mul_mod_u64(table.u[h], lpow, curve.order_n);
            let db = mul_mod_u64(table.v[h], lpow, curve.order_n);
            if sign_neg {
                (
                    curve.neg(base),
                    sub_mod_u64(0, da, curve.order_n),
                    sub_mod_u64(0, db, curve.order_n),
                    x_can,
                )
            } else {
                (base, da, db, x_can)
            }
        }
    }
}

#[inline]
fn dp_projection_small(
    curve: &KoblitzCurveSmall,
    kind: WalkKind,
    p: BinPt,
    a: u64,
    b: u64,
    dp_mask: u64,
) -> Option<(u64, u64, u64)> {
    // Returns Some((dp_key, a_can, b_can)) if p is a distinguished point.
    if p.inf {
        return None;
    }
    match kind {
        WalkKind::Plain => {
            if (mix64(p.x) & dp_mask) == 0 {
                // Use x^y mix for full point uniqueness; x itself identifies +-P so encode sign bit.
                let key = (p.x << 1) | (if curve.canon_neg_sign(p) { 1 } else { 0 });
                Some((key, a, b))
            } else {
                None
            }
        }
        WalkKind::Negation => {
            if (mix64(p.x) & dp_mask) == 0 {
                let sign_neg = curve.canon_neg_sign(p);
                let (ac, bc) = if sign_neg {
                    (
                        sub_mod_u64(0, a, curve.order_n),
                        sub_mod_u64(0, b, curve.order_n),
                    )
                } else {
                    (a, b)
                };
                Some((p.x, ac, bc))
            } else {
                None
            }
        }
        WalkKind::SignedFrob => {
            let (x_can, j_star, sign_neg) = curve.canon_point(p);
            if (mix64(x_can) & dp_mask) == 0 {
                let lpow = curve.lam_pow[j_star as usize];
                let mut ac = mul_mod_u64(a, lpow, curve.order_n);
                let mut bc = mul_mod_u64(b, lpow, curve.order_n);
                if sign_neg {
                    ac = sub_mod_u64(0, ac, curve.order_n);
                    bc = sub_mod_u64(0, bc, curve.order_n);
                }
                Some((x_can, ac, bc))
            } else {
                None
            }
        }
    }
}

/// Independent unbatched DP-trail replayer for Panel 1 verification certificates.
fn replay_dp_trail_small(
    curve: &KoblitzCurveSmall,
    q_pt: BinPt,
    table: &WalkTableSmall,
    kind: WalkKind,
    dp_mask: u64,
    entry: &DpEntrySmall,
    expected_dp_key: u64,
) -> bool {
    // 1. Verify trail origin equals [origin_a]G + [origin_b]Q
    let check_origin = curve.add(
        curve.mul_scalar(entry.origin_a, curve.g),
        curve.mul_scalar(entry.origin_b, q_pt),
    );
    if check_origin != entry.origin_pt {
        return false;
    }
    let mut lane = LaneStateSmall::new(entry.origin_pt, entry.origin_a, entry.origin_b);
    for _ in 0..entry.trail_steps {
        let (add_pt, da, db, key) = step_choice_small(curve, table, kind, lane.pt);
        if kind != WalkKind::Plain && lane.in_hist(key) {
            // Deterministic equivariant escape: double current point
            lane.pt = curve.double(lane.pt);
            lane.a = add_mod_u64(lane.a, lane.a, curve.order_n);
            lane.b = add_mod_u64(lane.b, lane.b, curve.order_n);
            lane.hist = [0u64; 8];
            lane.hist_len = 0;
        } else {
            if kind != WalkKind::Plain {
                lane.push_hist(key);
            }
            lane.pt = curve.add(lane.pt, add_pt);
            lane.a = add_mod_u64(lane.a, da, curve.order_n);
            lane.b = add_mod_u64(lane.b, db, curve.order_n);
        }
    }
    match dp_projection_small(curve, kind, lane.pt, lane.a, lane.b, dp_mask) {
        Some((dp_key, ac, bc)) => {
            dp_key == expected_dp_key && ac == entry.a_can && bc == entry.b_can
        }
        None => false,
    }
}

/// Solve a single Panel 1 target with `w_lanes = 32` Montgomery batching.
pub fn solve_koblitz_single(
    curve: &KoblitzCurveSmall,
    target_k: u64,
    kind: WalkKind,
    r_steps: usize,
    w_lanes: usize,
    walk_seed: u64,
) -> SingleSolveSmall {
    let q_pt = curve.mul_scalar(target_k, curve.g);
    let dp_bits = match kind {
        WalkKind::Plain => curve.dp_bits_plain,
        WalkKind::Negation => curve.dp_bits_neg,
        WalkKind::SignedFrob => curve.dp_bits_strong,
    };
    let dp_mask = (1u64 << dp_bits) - 1;
    let table = WalkTableSmall::new(
        curve,
        q_pt,
        r_steps,
        walk_seed ^ 0xA5A5_1111,
        kind == WalkKind::SignedFrob,
    );

    let mut rng = SplitMix64::new(walk_seed);
    let mut lanes = Vec::with_capacity(w_lanes);
    for _ in 0..w_lanes {
        let a = 1 + rng.gen_range_u64(curve.order_n - 1);
        let b = 1 + rng.gen_range_u64(curve.order_n - 1);
        let pt = curve.add(curve.mul_scalar(a, curve.g), curve.mul_scalar(b, q_pt));
        lanes.push(LaneStateSmall::new(pt, a, b));
    }

    let max_trail = (20u64 << dp_bits).max(256);
    let mut dp_table: HashMap<u64, DpEntrySmall> = HashMap::new();
    let mut pts = vec![BinPt::INF; w_lanes];
    let mut adds = vec![BinPt::INF; w_lanes];
    let mut das = vec![0u64; w_lanes];
    let mut dbs = vec![0u64; w_lanes];
    let mut escaped_flag = vec![false; w_lanes];
    let mut dx = vec![0u64; w_lanes];
    let mut inv_dx = vec![0u64; w_lanes];
    let mut scratch = vec![0u64; w_lanes];
    let mut counters = FieldCounters::default();
    let mut total_steps = 0u64;
    let mut total_escapes = 0u64;

    loop {
        for i in 0..w_lanes {
            let (add_pt, da, db, key) = step_choice_small(curve, &table, kind, lanes[i].pt);
            if kind != WalkKind::Plain && lanes[i].in_hist(key) {
                escaped_flag[i] = true;
                pts[i] = lanes[i].pt;
                adds[i] = lanes[i].pt; // triggers doubling fallback cleanly
                das[i] = lanes[i].a;
                dbs[i] = lanes[i].b;
            } else {
                escaped_flag[i] = false;
                if kind != WalkKind::Plain {
                    lanes[i].push_hist(key);
                }
                pts[i] = lanes[i].pt;
                adds[i] = add_pt;
                das[i] = da;
                dbs[i] = db;
            }
        }

        curve.batch_add_in_place(&mut pts, &adds, &mut dx, &mut inv_dx, &mut scratch, &mut counters);
        total_steps += w_lanes as u64;

        for i in 0..w_lanes {
            lanes[i].pt = pts[i];
            lanes[i].a = add_mod_u64(lanes[i].a, das[i], curve.order_n);
            lanes[i].b = add_mod_u64(lanes[i].b, dbs[i], curve.order_n);
            lanes[i].trail_steps += 1;
            if escaped_flag[i] {
                lanes[i].hist = [0u64; 8];
                lanes[i].hist_len = 0;
                total_escapes += 1;
            }

            if let Some((dp_key, a_can, b_can)) =
                dp_projection_small(curve, kind, lanes[i].pt, lanes[i].a, lanes[i].b, dp_mask)
            {
                let cur_entry = DpEntrySmall {
                    a_can,
                    b_can,
                    origin_pt: lanes[i].origin_pt,
                    origin_a: lanes[i].origin_a,
                    origin_b: lanes[i].origin_b,
                    trail_steps: lanes[i].trail_steps,
                };
                if let Some(prev) = dp_table.get(&dp_key) {
                    let db_diff = sub_mod_u64(cur_entry.b_can, prev.b_can, curve.order_n);
                    let da_diff = sub_mod_u64(prev.a_can, cur_entry.a_can, curve.order_n);
                    if db_diff != 0 {
                        if let Some(inv_db) = mod_inv_u64(db_diff, curve.order_n) {
                            let k_rec = mul_mod_u64(da_diff, inv_db, curve.order_n);
                            let verified_k = curve.mul_scalar(k_rec, curve.g) == q_pt;
                            let r1 = replay_dp_trail_small(
                                curve, q_pt, &table, kind, dp_mask, prev, dp_key,
                            );
                            let r2 = replay_dp_trail_small(
                                curve, q_pt, &table, kind, dp_mask, &cur_entry, dp_key,
                            );
                            return SingleSolveSmall {
                                steps: total_steps,
                                escapes: total_escapes,
                                counters,
                                recovered_k: k_rec,
                                verified_k,
                                replay_verified: verified_k && r1 && r2,
                            };
                        }
                    }
                    // Fruitless/self collision: deterministically jump to a fresh point
                    let new_a = 1 + rng.gen_range_u64(curve.order_n - 1);
                    let new_b = 1 + rng.gen_range_u64(curve.order_n - 1);
                    lanes[i].pt = curve.add(
                        curve.mul_scalar(new_a, curve.g),
                        curve.mul_scalar(new_b, q_pt),
                    );
                    lanes[i].a = new_a;
                    lanes[i].b = new_b;
                    lanes[i].reset_origin();
                    total_escapes += 1;
                } else {
                    dp_table.insert(dp_key, cur_entry);
                    lanes[i].reset_origin();
                }
            } else if lanes[i].trail_steps >= max_trail {
                // Non-DP cycle trap guard: deterministically restart lane from fresh point
                let new_a = 1 + rng.gen_range_u64(curve.order_n - 1);
                let new_b = 1 + rng.gen_range_u64(curve.order_n - 1);
                lanes[i].pt = curve.add(
                    curve.mul_scalar(new_a, curve.g),
                    curve.mul_scalar(new_b, q_pt),
                );
                lanes[i].a = new_a;
                lanes[i].b = new_b;
                lanes[i].reset_origin();
                total_escapes += 1;
            }
        }
    }
}

/// Arm 4 (`signed_frob_strong_rho_w1024`): runs all 32 targets x 32 lanes = 1,024 live lanes
/// synchronously in ONE live `W = 1024` Montgomery batch inversion per round!
/// Guarantees bit-exact step parity with Arm 3 (`w_lanes = 32`) while actually executing
/// `W = 1024` Montgomery batch inversions.
pub fn solve_koblitz_strong_w1024_batch(
    curve: &KoblitzCurveSmall,
    target_ks: &[u64],
    r_steps: usize,
    lanes_per_target: usize,
    walk_seeds: &[u64],
) -> Vec<SingleSolveSmall> {
    let n_targets = target_ks.len();
    let total_lanes = n_targets * lanes_per_target;
    assert_eq!(total_lanes, 1024);
    let dp_mask = (1u64 << curve.dp_bits_strong) - 1;
    let max_trail = (20u64 << curve.dp_bits_strong).max(256);

    let mut q_pts = Vec::with_capacity(n_targets);
    let mut tables = Vec::with_capacity(n_targets);
    let mut rngs = Vec::with_capacity(n_targets);
    let mut lanes = Vec::with_capacity(total_lanes);
    let mut dp_tables: Vec<HashMap<u64, DpEntrySmall>> =
        (0..n_targets).map(|_| HashMap::new()).collect();
    let mut solved: Vec<Option<SingleSolveSmall>> = vec![None; n_targets];
    let mut target_steps = vec![0u64; n_targets];
    let mut target_escapes = vec![0u64; n_targets];
    let mut remaining = n_targets;

    for t in 0..n_targets {
        let q_pt = curve.mul_scalar(target_ks[t], curve.g);
        let table = WalkTableSmall::new(curve, q_pt, r_steps, walk_seeds[t] ^ 0xA5A5_1111, true);
        let mut rng = SplitMix64::new(walk_seeds[t]);
        for _ in 0..lanes_per_target {
            let a = 1 + rng.gen_range_u64(curve.order_n - 1);
            let b = 1 + rng.gen_range_u64(curve.order_n - 1);
            let pt = curve.add(curve.mul_scalar(a, curve.g), curve.mul_scalar(b, q_pt));
            lanes.push(LaneStateSmall::new(pt, a, b));
        }
        q_pts.push(q_pt);
        tables.push(table);
        rngs.push(rng);
    }

    let mut pts = vec![BinPt::INF; total_lanes];
    let mut adds = vec![BinPt::INF; total_lanes];
    let mut das = vec![0u64; total_lanes];
    let mut dbs = vec![0u64; total_lanes];
    let mut escaped_flag = vec![false; total_lanes];
    let mut dx = vec![0u64; total_lanes];
    let mut inv_dx = vec![0u64; total_lanes];
    let mut scratch = vec![0u64; total_lanes];
    let mut global_counters = FieldCounters::default();
    let mut global_rounds = 0u64;

    while remaining > 0 {
        for (t, table) in tables.iter().enumerate() {
            let base_idx = t * lanes_per_target;
            if solved[t].is_some() {
                // Keep W = 1024 Montgomery batch inverter fully saturated on live curve points
                // without wasting canonicalization on already-solved targets.
                for l in 0..lanes_per_target {
                    let idx = base_idx + l;
                    pts[idx] = lanes[idx].pt;
                    adds[idx] = table.pts[0];
                    das[idx] = 0;
                    dbs[idx] = 0;
                    escaped_flag[idx] = false;
                }
                continue;
            }
            for l in 0..lanes_per_target {
                let idx = base_idx + l;
                let (add_pt, da, db, key) =
                    step_choice_small(curve, table, WalkKind::SignedFrob, lanes[idx].pt);
                if lanes[idx].in_hist(key) {
                    escaped_flag[idx] = true;
                    pts[idx] = lanes[idx].pt;
                    adds[idx] = lanes[idx].pt;
                    das[idx] = lanes[idx].a;
                    dbs[idx] = lanes[idx].b;
                } else {
                    escaped_flag[idx] = false;
                    lanes[idx].push_hist(key);
                    pts[idx] = lanes[idx].pt;
                    adds[idx] = add_pt;
                    das[idx] = da;
                    dbs[idx] = db;
                }
            }
        }

        // ONE SINGLE LIVE W = 1024 Montgomery batch inversion across all 1,024 lanes!
        curve.batch_add_in_place(
            &mut pts,
            &adds,
            &mut dx,
            &mut inv_dx,
            &mut scratch,
            &mut global_counters,
        );
        global_rounds += 1;

        for t in 0..n_targets {
            let base_idx = t * lanes_per_target;
            if solved[t].is_some() {
                for l in 0..lanes_per_target {
                    lanes[base_idx + l].pt = pts[base_idx + l];
                }
                continue;
            }
            for l in 0..lanes_per_target {
                let idx = base_idx + l;
                lanes[idx].pt = pts[idx];
                lanes[idx].a = add_mod_u64(lanes[idx].a, das[idx], curve.order_n);
                lanes[idx].b = add_mod_u64(lanes[idx].b, dbs[idx], curve.order_n);
                lanes[idx].trail_steps += 1;
                if escaped_flag[idx] {
                    lanes[idx].hist = [0u64; 8];
                    lanes[idx].hist_len = 0;
                    target_escapes[t] += 1;
                }
            }
            target_steps[t] += lanes_per_target as u64;
            for l in 0..lanes_per_target {
                let idx = base_idx + l;
                if let Some((dp_key, a_can, b_can)) = dp_projection_small(
                    curve,
                    WalkKind::SignedFrob,
                    lanes[idx].pt,
                    lanes[idx].a,
                    lanes[idx].b,
                    dp_mask,
                ) {
                    let cur_entry = DpEntrySmall {
                        a_can,
                        b_can,
                        origin_pt: lanes[idx].origin_pt,
                        origin_a: lanes[idx].origin_a,
                        origin_b: lanes[idx].origin_b,
                        trail_steps: lanes[idx].trail_steps,
                    };
                    if let Some(prev) = dp_tables[t].get(&dp_key) {
                        let db_diff = sub_mod_u64(cur_entry.b_can, prev.b_can, curve.order_n);
                        let da_diff = sub_mod_u64(prev.a_can, cur_entry.a_can, curve.order_n);
                        if db_diff != 0 {
                            if let Some(inv_db) = mod_inv_u64(db_diff, curve.order_n) {
                                let k_rec = mul_mod_u64(da_diff, inv_db, curve.order_n);
                                let verified_k = curve.mul_scalar(k_rec, curve.g) == q_pts[t];
                                let r1 = replay_dp_trail_small(
                                    curve,
                                    q_pts[t],
                                    &tables[t],
                                    WalkKind::SignedFrob,
                                    dp_mask,
                                    prev,
                                    dp_key,
                                );
                                let r2 = replay_dp_trail_small(
                                    curve,
                                    q_pts[t],
                                    &tables[t],
                                    WalkKind::SignedFrob,
                                    dp_mask,
                                    &cur_entry,
                                    dp_key,
                                );
                                let frac = (target_steps[t] as f64)
                                    / ((global_rounds * (total_lanes as u64)) as f64);
                                let c = FieldCounters {
                                    fmul: ((global_counters.fmul as f64) * frac).round() as u64,
                                    fsqr: ((global_counters.fsqr as f64) * frac).round() as u64,
                                    finv: ((global_counters.finv as f64) * frac).round() as u64,
                                };
                                solved[t] = Some(SingleSolveSmall {
                                    steps: target_steps[t],
                                    escapes: target_escapes[t],
                                    counters: c,
                                    recovered_k: k_rec,
                                    verified_k,
                                    replay_verified: verified_k && r1 && r2,
                                });
                                remaining -= 1;
                                break;
                            }
                        }
                        let new_a = 1 + rngs[t].gen_range_u64(curve.order_n - 1);
                        let new_b = 1 + rngs[t].gen_range_u64(curve.order_n - 1);
                        lanes[idx].pt = curve.add(
                            curve.mul_scalar(new_a, curve.g),
                            curve.mul_scalar(new_b, q_pts[t]),
                        );
                        lanes[idx].a = new_a;
                        lanes[idx].b = new_b;
                        lanes[idx].reset_origin();
                        target_escapes[t] += 1;
                    } else {
                        dp_tables[t].insert(dp_key, cur_entry);
                        lanes[idx].reset_origin();
                    }
                } else if lanes[idx].trail_steps >= max_trail {
                    let new_a = 1 + rngs[t].gen_range_u64(curve.order_n - 1);
                    let new_b = 1 + rngs[t].gen_range_u64(curve.order_n - 1);
                    lanes[idx].pt = curve.add(
                        curve.mul_scalar(new_a, curve.g),
                        curve.mul_scalar(new_b, q_pts[t]),
                    );
                    lanes[idx].a = new_a;
                    lanes[idx].b = new_b;
                    lanes[idx].reset_origin();
                    target_escapes[t] += 1;
                }
            }
        }
    }

    solved.into_iter().map(|s| s.expect("solved")).collect()
}

#[derive(Clone, Debug)]
pub struct BatchPricingCell {
    pub n: u32,
    pub batch_w: usize,
    pub steps: u64,
    pub raw_fmul_per_step: f64,
    pub raw_fsqr_per_step: f64,
    pub raw_finv_per_step: f64,
    pub fmul_eq_eea180_per_step: f64,
    pub fmul_eq_ops30_per_step: f64,
    pub fmul_itoh_tsujii_per_step: f64,
    pub ns_per_step: f64,
}

pub fn bench_koblitz_batch_pricing(
    curve: &KoblitzCurveSmall,
    batch_w: usize,
    total_steps: usize,
    seed: u64,
) -> BatchPricingCell {
    let rounds = (total_steps / batch_w).max(1);
    let actual_steps = (rounds * batch_w) as u64;
    let mut rng = SplitMix64::new(seed);
    let mut pts = Vec::with_capacity(batch_w);
    let mut adds = Vec::with_capacity(batch_w);
    let mut p = curve.mul_scalar(1 + rng.gen_range_u64(curve.order_n - 1), curve.g);
    let step = curve.mul_scalar(1 + rng.gen_range_u64(curve.order_n - 1), curve.g);
    for _ in 0..batch_w {
        pts.push(p);
        p = curve.add(p, step);
        adds.push(curve.mul_scalar(1 + rng.gen_range_u64(curve.order_n - 1), curve.g));
    }
    let mut dx = vec![0u64; batch_w];
    let mut inv_dx = vec![0u64; batch_w];
    let mut scratch = vec![0u64; batch_w];
    let mut counters = FieldCounters::default();

    // Warmup
    curve.batch_add_in_place(&mut pts, &adds, &mut dx, &mut inv_dx, &mut scratch, &mut counters);
    counters = FieldCounters::default();

    let t0 = Instant::now();
    for _ in 0..rounds {
        curve.batch_add_in_place(&mut pts, &adds, &mut dx, &mut inv_dx, &mut scratch, &mut counters);
    }
    let dt_ns = t0.elapsed().as_nanos() as f64;
    // Prevent dead-code elimination
    assert!(curve.is_on_curve(pts[0]));

    let raw_fmul = (counters.fmul as f64) / (actual_steps as f64);
    let raw_fsqr = (counters.fsqr as f64) / (actual_steps as f64);
    let raw_finv = (counters.finv as f64) / (actual_steps as f64);
    let fmul_eea180 = raw_fmul + 180.0 * raw_finv;
    let fmul_ops30 = raw_fmul + 30.0 * raw_finv;
    let fmul_it = raw_fmul + (curve.itoh_tsujii_muls as f64) * raw_finv;

    BatchPricingCell {
        n: curve.field.n,
        batch_w,
        steps: actual_steps,
        raw_fmul_per_step: raw_fmul,
        raw_fsqr_per_step: raw_fsqr,
        raw_finv_per_step: raw_finv,
        fmul_eq_eea180_per_step: fmul_eea180,
        fmul_eq_ops30_per_step: fmul_ops30,
        fmul_itoh_tsujii_per_step: fmul_it,
        ns_per_step: dt_ns / (actual_steps as f64),
    }
}

#[derive(Clone, Debug)]
pub struct Panel1RungResult {
    pub n: u32,
    pub order_n: u64,
    pub targets: usize,
    pub floor_plain: f64,
    pub floor_neg: f64,
    pub floor_strong: f64,
    pub plain_steps: SummaryStats,
    pub neg_steps: SummaryStats,
    pub strong_w32_steps: SummaryStats,
    pub strong_w1024_steps: SummaryStats,
    pub plain_over_floor: f64,
    pub neg_over_floor: f64,
    pub strong_over_floor: f64,
    pub plain_over_strong: f64,
    pub theory_sqrt_2n: f64,
    pub neg_over_strong: f64,
    pub w32_vs_w1024_step_ratio: f64,
    pub w32_vs_w1024_max_step_diff: u64,
    pub verified_solves: usize,
    pub replay_verified: usize,
    pub pricing: Vec<BatchPricingCell>,
}

#[derive(Clone, Debug)]
pub struct Panel1Result {
    pub rungs: Vec<Panel1RungResult>,
    pub total_solves: usize,
    pub total_verified: usize,
    pub total_replay_verified: usize,
    pub aa_replay_runs: usize,
    pub aa_replay_exact: usize,
    pub aa_wall_drift_pct: f64,
    pub ols_plain: OlsFit,
    pub ols_neg: OlsFit,
    pub ols_strong: OlsFit,
    pub pooled_w32_eea180_fmul: f64,
    pub pooled_w64_eea180_fmul: f64,
    pub pooled_w1024_eea180_fmul: f64,
    pub w32_to_w1024_fmul_speedup: f64,
    pub w32_to_w1024_ns_speedup: f64,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel1(
    curves: &[KoblitzCurveSmall],
    targets_per_size: usize,
    r_steps: usize,
    lanes_w32: usize,
    pricing_widths: &[usize],
    pricing_steps: usize,
    aa_replay_sizes: &[u32],
    aa_wall_blocks: usize,
    boot_resamples: usize,
    boot_seed: u64,
    target_seed_base: u64,
    walk_seed_base: u64,
) -> Panel1Result {
    let mut rungs = Vec::with_capacity(curves.len());
    let mut total_solves = 0usize;
    let mut total_verified = 0usize;
    let mut total_replay_verified = 0usize;
    let mut aa_replay_runs = 0usize;
    let mut aa_replay_exact = 0usize;

    for (ci, curve) in curves.iter().enumerate() {
        let mut trng = SplitMix64::new(target_seed_base ^ ((curve.field.n as u64) << 32));
        let mut target_ks = Vec::with_capacity(targets_per_size);
        let mut walk_seeds = Vec::with_capacity(targets_per_size);
        for t in 0..targets_per_size {
            target_ks.push(1 + trng.gen_range_u64(curve.order_n - 1));
            walk_seeds.push(
                walk_seed_base
                    ^ ((curve.field.n as u64) << 32)
                    ^ ((t as u64).wrapping_mul(0x9e37_79b9)),
            );
        }

        // Parallelize per-target solves deterministically across threads for Arms 1..3.
        let n_threads = std::thread::available_parallelism()
            .map(|p| p.get().min(32))
            .unwrap_or(4);

        let run_arm = |kind: WalkKind| -> Vec<SingleSolveSmall> {
            let mut results: Vec<Option<SingleSolveSmall>> = vec![None; targets_per_size];
            let chunk = targets_per_size.div_ceil(n_threads);
            std::thread::scope(|s| {
                let mut handles = Vec::new();
                for (ti, slot) in results.chunks_mut(chunk).enumerate() {
                    let start = ti * chunk;
                    let ks = &target_ks[start..start + slot.len()];
                    let ws = &walk_seeds[start..start + slot.len()];
                    handles.push(s.spawn(move || {
                        for i in 0..slot.len() {
                            slot[i] = Some(solve_koblitz_single(
                                curve, ks[i], kind, r_steps, lanes_w32, ws[i],
                            ));
                        }
                    }));
                }
                for h in handles {
                    h.join().expect("panel1 worker");
                }
            });
            results.into_iter().map(|r| r.expect("solve")).collect()
        };

        let plain_res = run_arm(WalkKind::Plain);
        let neg_res = run_arm(WalkKind::Negation);
        let strong_w32_res = run_arm(WalkKind::SignedFrob);
        let strong_w1024_res =
            solve_koblitz_strong_w1024_batch(curve, &target_ks, r_steps, lanes_w32, &walk_seeds);

        // Exact-seed A/A replay check on preregistered sizes
        if aa_replay_sizes.contains(&curve.field.n) {
            let aa_res = run_arm(WalkKind::SignedFrob);
            for i in 0..targets_per_size {
                aa_replay_runs += 1;
                if aa_res[i].steps == strong_w32_res[i].steps
                    && aa_res[i].recovered_k == strong_w32_res[i].recovered_k
                    && aa_res[i].replay_verified
                {
                    aa_replay_exact += 1;
                }
            }
        }

        let mut max_diff = 0u64;
        for i in 0..targets_per_size {
            let d = strong_w32_res[i].steps.abs_diff(strong_w1024_res[i].steps);
            if d > max_diff {
                max_diff = d;
            }
        }

        let mut rung_verified = 0usize;
        let mut rung_replay = 0usize;
        for arm in [&plain_res, &neg_res, &strong_w32_res, &strong_w1024_res] {
            for r in arm {
                total_solves += 1;
                if r.verified_k {
                    rung_verified += 1;
                    total_verified += 1;
                }
                if r.replay_verified {
                    rung_replay += 1;
                    total_replay_verified += 1;
                }
            }
        }

        let plain_vals: Vec<f64> = plain_res.iter().map(|r| r.steps as f64).collect();
        let neg_vals: Vec<f64> = neg_res.iter().map(|r| r.steps as f64).collect();
        let sw32_vals: Vec<f64> = strong_w32_res.iter().map(|r| r.steps as f64).collect();
        let sw1024_vals: Vec<f64> = strong_w1024_res.iter().map(|r| r.steps as f64).collect();

        let ps = summarize(&plain_vals, boot_resamples, boot_seed ^ ((ci as u64) * 17 + 1));
        let ns = summarize(&neg_vals, boot_resamples, boot_seed ^ ((ci as u64) * 17 + 2));
        let s32 = summarize(&sw32_vals, boot_resamples, boot_seed ^ ((ci as u64) * 17 + 3));
        let s1024 = summarize(&sw1024_vals, boot_resamples, boot_seed ^ ((ci as u64) * 17 + 4));

        let ord_f = curve.order_n as f64;
        let n_f = curve.field.n as f64;
        let floor_plain = (std::f64::consts::PI * ord_f / 2.0).sqrt();
        let floor_neg = (std::f64::consts::PI * ord_f / 4.0).sqrt();
        let floor_strong = (std::f64::consts::PI * ord_f / (4.0 * n_f)).sqrt();

        // Single-threaded steady-state batch-pricing ladder
        let mut pricing = Vec::with_capacity(pricing_widths.len());
        for &bw in pricing_widths {
            pricing.push(bench_koblitz_batch_pricing(
                curve,
                bw,
                pricing_steps,
                walk_seed_base ^ ((curve.field.n as u64) << 16) ^ (bw as u64),
            ));
        }

        rungs.push(Panel1RungResult {
            n: curve.field.n,
            order_n: curve.order_n,
            targets: targets_per_size,
            floor_plain,
            floor_neg,
            floor_strong,
            plain_over_floor: ps.mean / floor_plain,
            neg_over_floor: ns.mean / floor_neg,
            strong_over_floor: s32.mean / floor_strong,
            plain_over_strong: ps.mean / s32.mean,
            theory_sqrt_2n: (2.0 * n_f).sqrt(),
            neg_over_strong: ns.mean / s32.mean,
            w32_vs_w1024_step_ratio: s1024.mean / s32.mean,
            w32_vs_w1024_max_step_diff: max_diff,
            plain_steps: ps,
            neg_steps: ns,
            strong_w32_steps: s32,
            strong_w1024_steps: s1024,
            verified_solves: rung_verified,
            replay_verified: rung_replay,
            pricing,
        });
    }

    // Alternating single-threaded A/A wall-time drift check on n = 43 at W = 64
    let aa_curve = curves.last().expect("at least one curve");
    let _warm = bench_koblitz_batch_pricing(aa_curve, 64, 65536, 0xAA00_0000);
    let mut a_ns = Vec::with_capacity(aa_wall_blocks);
    let mut b_ns = Vec::with_capacity(aa_wall_blocks);
    for blk in 0..aa_wall_blocks {
        let c1 = bench_koblitz_batch_pricing(aa_curve, 64, 65536, 0xAA00_0001 ^ (blk as u64));
        let c2 = bench_koblitz_batch_pricing(aa_curve, 64, 65536, 0xAA00_0001 ^ (blk as u64));
        if blk % 2 == 0 {
            a_ns.push(c1.ns_per_step);
            b_ns.push(c2.ns_per_step);
        } else {
            b_ns.push(c1.ns_per_step);
            a_ns.push(c2.ns_per_step);
        }
    }
    a_ns.sort_by(|x, y| x.total_cmp(y));
    b_ns.sort_by(|x, y| x.total_cmp(y));
    let med_a = a_ns[a_ns.len() / 2];
    let med_b = b_ns[b_ns.len() / 2];
    let aa_wall_drift_pct = ((med_a - med_b).abs() / (0.5 * (med_a + med_b))) * 100.0;

    let xs: Vec<f64> = rungs.iter().map(|r| r.order_n as f64).collect();
    let ys_plain: Vec<f64> = rungs.iter().map(|r| r.plain_steps.mean).collect();
    let ys_neg: Vec<f64> = rungs.iter().map(|r| r.neg_steps.mean).collect();
    let ys_strong: Vec<f64> = rungs
        .iter()
        .map(|r| r.strong_w32_steps.mean * (2.0 * (r.n as f64)).sqrt())
        .collect();

    let pooled_for_w = |w: usize, f: fn(&BatchPricingCell) -> f64| -> f64 {
        let vals: Vec<f64> = rungs
            .iter()
            .filter_map(|r| r.pricing.iter().find(|p| p.batch_w == w).map(f))
            .collect();
        vals.iter().sum::<f64>() / (vals.len() as f64)
    };
    let w32_eea = pooled_for_w(32, |c| c.fmul_eq_eea180_per_step);
    let w64_eea = pooled_for_w(64, |c| c.fmul_eq_eea180_per_step);
    let w1024_eea = pooled_for_w(1024, |c| c.fmul_eq_eea180_per_step);
    let w32_ns = pooled_for_w(32, |c| c.ns_per_step);
    let w1024_ns = pooled_for_w(1024, |c| c.ns_per_step);

    Panel1Result {
        rungs,
        total_solves,
        total_verified,
        total_replay_verified,
        aa_replay_runs,
        aa_replay_exact,
        aa_wall_drift_pct,
        ols_plain: ols_log_log(&xs, &ys_plain),
        ols_neg: ols_log_log(&xs, &ys_neg),
        ols_strong: ols_log_log(&xs, &ys_strong),
        pooled_w32_eea180_fmul: w32_eea,
        pooled_w64_eea180_fmul: w64_eea,
        pooled_w1024_eea180_fmul: w1024_eea,
        w32_to_w1024_fmul_speedup: w32_eea / w1024_eea,
        w32_to_w1024_ns_speedup: w32_ns / w1024_ns,
    }
}

// ============================================================================
// Panel 2: ECC2K-130 (n = 131) Poly131 vs ONB-II & Live Signed-Frobenius Walk
// ============================================================================

/// 130-bit unsigned scalar modulo `r = 0x200000000000000004d4fdd5703a3f269` stored as `(lo: u128, hi: u8)`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
pub struct Scalar131 {
    pub hi: u8,
    pub lo: u128,
}

impl Scalar131 {
    pub const ZERO: Scalar131 = Scalar131 { hi: 0, lo: 0 };
    pub const ONE: Scalar131 = Scalar131 { hi: 0, lo: 1 };

    #[inline]
    pub const fn new(lo: u128, hi: u8) -> Self {
        Self { hi, lo }
    }

    #[inline]
    pub const fn bit(self, i: u32) -> u8 {
        if i < 128 {
            ((self.lo >> i) & 1) as u8
        } else {
            (self.hi >> (i - 128)) & 1
        }
    }

    #[inline]
    pub fn add_mod(self, rhs: Self, m: Self) -> Self {
        let (lo, carry) = self.lo.overflowing_add(rhs.lo);
        let hi = self.hi + rhs.hi + (carry as u8);
        let mut res = Self { hi, lo };
        if res >= m {
            res = res.sub_raw(m);
        }
        res
    }

    #[inline]
    fn sub_raw(self, rhs: Self) -> Self {
        let (lo, borrow) = self.lo.overflowing_sub(rhs.lo);
        let hi = self.hi - rhs.hi - (borrow as u8);
        Self { hi, lo }
    }

    #[inline]
    pub fn sub_mod(self, rhs: Self, m: Self) -> Self {
        if self >= rhs {
            self.sub_raw(rhs)
        } else {
            m.sub_raw(rhs.sub_raw(self))
        }
    }

    pub fn mul_mod(self, rhs: Self, m: Self) -> Self {
        let mut acc = Self::ZERO;
        let mut base = self;
        for i in 0..131u32 {
            if rhs.bit(i) != 0 {
                acc = acc.add_mod(base, m);
            }
            base = base.add_mod(base, m);
        }
        acc
    }

    pub fn random_nonzero(rng: &mut SplitMix64, m: Self) -> Self {
        loop {
            let lo = rng.next_u128();
            let hi = (rng.next_u64() & 3) as u8;
            let cand = Self { hi, lo };
            if cand != Self::ZERO && cand < m {
                return cand;
            }
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Pt131 {
    pub x: Fe131,
    pub y: Fe131,
    pub inf: bool,
}

impl Pt131 {
    pub const INF: Pt131 = Pt131 {
        x: Fe131::ZERO,
        y: Fe131::ZERO,
        inf: true,
    };

    #[inline]
    pub const fn affine(x: Fe131, y: Fe131) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Debug)]
pub struct Ecc2k130 {
    pub onb: Onb131,
    pub iso: BasisIso131,
    pub order_r: Scalar131,
    pub tau_lambda: Scalar131,
    pub g_poly: Pt131,
    pub g_onb: Pt131,
    pub lam_pow: Vec<Scalar131>,
}

impl Ecc2k130 {
    pub fn new(
        gamma_poly: Fe131,
        order_r: Scalar131,
        tau_lambda: Scalar131,
        gx_poly: Fe131,
        gy_poly: Fe131,
    ) -> Self {
        let onb = Onb131::new();
        let iso = BasisIso131::from_gamma_poly(gamma_poly);
        let g_poly = Pt131::affine(gx_poly, gy_poly);
        let g_onb = Pt131::affine(iso.poly_to_onb(gx_poly), iso.poly_to_onb(gy_poly));
        let mut lam_pow = vec![Scalar131::ONE; 131];
        for j in 1..131 {
            lam_pow[j] = lam_pow[j - 1].mul_mod(tau_lambda, order_r);
        }
        let curve = Self {
            onb,
            iso,
            order_r,
            tau_lambda,
            g_poly,
            g_onb,
            lam_pow,
        };
        assert!(curve.is_on_curve_poly(g_poly), "G_poly not on ECC2K-130");
        assert!(curve.is_on_curve_onb(g_onb), "G_onb not on ECC2K-130");
        assert!(
            curve.mul_scalar_onb(order_r, g_onb).inf,
            "[r]G_onb != O on ECC2K-130"
        );
        assert_eq!(
            curve.lam_pow[130].mul_mod(tau_lambda, order_r),
            Scalar131::ONE,
            "lambda^131 != 1 mod r"
        );
        assert_eq!(
            curve.tau_onb(g_onb),
            curve.mul_scalar_onb(tau_lambda, g_onb),
            "tau(G) != [lambda]G on ECC2K-130"
        );
        curve
    }

    pub fn is_on_curve_poly(&self, p: Pt131) -> bool {
        if p.inf {
            return true;
        }
        let lhs = Poly131::sqr(p.y).xor(Poly131::mul(p.x, p.y));
        let rhs = Poly131::mul(Poly131::sqr(p.x), p.x).xor(Fe131::ONE_POLY);
        lhs == rhs
    }

    pub fn is_on_curve_onb(&self, p: Pt131) -> bool {
        if p.inf {
            return true;
        }
        let lhs = self.onb.sqr(p.y).xor(self.onb.mul(p.x, p.y));
        let rhs = self.onb.mul(self.onb.sqr(p.x), p.x).xor(Fe131::ONE_ONB);
        lhs == rhs
    }

    #[inline]
    pub fn neg_onb(&self, p: Pt131) -> Pt131 {
        if p.inf {
            p
        } else {
            Pt131::affine(p.x, p.x.xor(p.y))
        }
    }

    #[inline]
    pub fn tau_onb(&self, p: Pt131) -> Pt131 {
        if p.inf {
            p
        } else {
            Pt131::affine(p.x.rotl_131(1), p.y.rotl_131(1))
        }
    }

    #[inline]
    pub fn tau_k_onb(&self, p: Pt131, k: u32) -> Pt131 {
        if p.inf {
            p
        } else {
            let r = k % 131;
            Pt131::affine(p.x.rotl_131(r), p.y.rotl_131(r))
        }
    }

    pub fn double_onb(&self, p: Pt131) -> Pt131 {
        if p.inf || p.x.is_zero() {
            return Pt131::INF;
        }
        let lam = p.x.xor(self.onb.mul(p.y, self.onb.inv(p.x)));
        let x3 = self.onb.sqr(lam).xor(lam);
        let y3 = self.onb.sqr(p.x).xor(self.onb.mul(lam, x3)).xor(x3);
        Pt131::affine(x3, y3)
    }

    pub fn add_onb(&self, p: Pt131, q: Pt131) -> Pt131 {
        if p.inf {
            return q;
        }
        if q.inf {
            return p;
        }
        if p.x == q.x {
            if p.y.xor(q.y) == p.x {
                return Pt131::INF;
            }
            return self.double_onb(p);
        }
        let lam = self.onb.mul(p.y.xor(q.y), self.onb.inv(p.x.xor(q.x)));
        let x3 = self.onb.sqr(lam).xor(lam).xor(p.x).xor(q.x);
        let y3 = self.onb.mul(lam, p.x.xor(x3)).xor(x3).xor(p.y);
        Pt131::affine(x3, y3)
    }

    pub fn mul_scalar_onb(&self, k: Scalar131, mut base: Pt131) -> Pt131 {
        let mut acc = Pt131::INF;
        for i in 0..131u32 {
            if k.bit(i) != 0 {
                acc = self.add_onb(acc, base);
            }
            base = self.double_onb(base);
        }
        acc
    }

    pub fn batch_add_onb(
        &self,
        pts: &mut [Pt131],
        adds: &[Pt131],
        dx: &mut [Fe131],
        inv_dx: &mut [Fe131],
        scratch: &mut [Fe131],
        counters: &mut FieldCounters,
    ) {
        let w = pts.len();
        for i in 0..w {
            let p = pts[i];
            let q = adds[i];
            if p.inf || q.inf || p.x == q.x {
                dx[i] = Fe131::ZERO;
            } else {
                dx[i] = p.x.xor(q.x);
            }
        }
        self.onb
            .batch_inv(&dx[..w], &mut inv_dx[..w], &mut scratch[..w], counters);
        for i in 0..w {
            if dx[i].is_zero() {
                pts[i] = self.add_onb(pts[i], adds[i]);
                counters.fmul += 2;
                counters.fsqr += 1;
            } else {
                let p = pts[i];
                let q = adds[i];
                let lam = self.onb.mul(p.y.xor(q.y), inv_dx[i]);
                let x3 = self.onb.sqr(lam).xor(lam).xor(p.x).xor(q.x);
                let y3 = self.onb.mul(lam, p.x.xor(x3)).xor(x3).xor(p.y);
                pts[i] = Pt131::affine(x3, y3);
                counters.fmul += 2;
                counters.fsqr += 1;
            }
        }
    }

    /// Exact signed-Frobenius canonicalization in ONB-II.
    #[inline]
    pub fn canon_point_onb(&self, p: Pt131) -> (Fe131, u32, bool) {
        let (x_can, j_star) = self.onb.canon_x(p.x);
        let y_rot = p.y.rotl_131(j_star);
        let b = x_can.ctz();
        let sign_neg = y_rot.bit(b) != 0;
        (x_can, j_star, sign_neg)
    }

    /// Strictly `<-1, tau>`-equivariant signed-Frobenius walk step on ECC2K-130 (ONB-II).
    #[inline]
    pub fn step_choice_onb(
        &self,
        m_pts: &[Pt131],
        m_u: &[Scalar131],
        m_v: &[Scalar131],
        p: Pt131,
    ) -> (Pt131, Scalar131, Scalar131, Fe131, u32, bool) {
        let (x_can, j_star, sign_neg) = self.canon_point_onb(p);
        let h_hash = mix64((x_can.lo as u64) ^ ((x_can.lo >> 64) as u64) ^ (x_can.hi as u64));
        let h = (h_hash as usize) & (m_pts.len() - 1);
        let rot_inv = (131 - j_star) % 131;
        // Exact ONB-II rotation in 2 bit-shifts: zero table needed!
        let base = self.tau_k_onb(m_pts[h], rot_inv);
        let lpow = self.lam_pow[rot_inv as usize];
        let da = m_u[h].mul_mod(lpow, self.order_r);
        let db = m_v[h].mul_mod(lpow, self.order_r);
        if sign_neg {
            (
                self.neg_onb(base),
                Scalar131::ZERO.sub_mod(da, self.order_r),
                Scalar131::ZERO.sub_mod(db, self.order_r),
                x_can,
                j_star,
                sign_neg,
            )
        } else {
            (base, da, db, x_can, j_star, sign_neg)
        }
    }
}

#[derive(Clone, Debug)]
pub struct DpCert131 {
    pub lane_id: usize,
    pub trail_steps: u64,
    pub dp_x_can_hex: String,
    pub replayed_exact: bool,
    pub scalar_verified: bool,
}

#[derive(Clone, Debug)]
pub struct LiveWalk131Result {
    pub batch_w: usize,
    pub rounds: usize,
    pub total_steps: u64,
    pub dp_bits: u32,
    pub final_points_on_curve: usize,
    pub final_points_total: usize,
    pub dps_found: usize,
    pub dps_replay_verified: usize,
    pub dps_scalar_verified: usize,
    pub raw_fmul_per_step: f64,
    pub raw_fsqr_per_step: f64,
    pub raw_finv_per_step: f64,
    pub fmul_eq_eea180_per_step: f64,
    pub fmul_itoh_tsujii_per_step: f64,
    pub ns_per_step: f64,
    pub sample_certs: Vec<DpCert131>,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub iso_total: usize,
    pub iso_passed: usize,
    pub canon_exhaustive_checked: usize,
    pub canon_exhaustive_exact: usize,
    pub equiv_total: usize,
    pub equiv_tau_passed: usize,
    pub equiv_neg_passed: usize,
    pub canon_poly_ns: SummaryStats,
    pub canon_onb_ns: SummaryStats,
    pub canon_speedup: f64,
    pub canon_aa_drift_pct: f64,
    pub walk_w64: LiveWalk131Result,
    pub walk_w1024: LiveWalk131Result,
    pub total_live_steps: u64,
    pub projected_ecc2k130_log2_steps: f64,
    pub projected_ecc2k130_w32_log2_fmul: f64,
    pub projected_ecc2k130_w1024_log2_fmul: f64,
    pub projected_ecc2k130_canonical_fmul_per_step: f64,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel2(
    curve: &Ecc2k130,
    iso_checks: usize,
    equiv_checks: usize,
    canon_points: usize,
    canon_blocks: usize,
    walk_r: usize,
    dp_bits: u32,
    w64_rounds: usize,
    w1024_rounds: usize,
    iso_seed: u64,
    equiv_seed: u64,
    walk_seed: u64,
    boot_resamples: usize,
    boot_seed: u64,
) -> Panel2Result {
    // 1. 512/512 Exact Poly131 <-> ONB131 Isomorphism & Exhaustive Canon Audit
    let mut iso_rng = SplitMix64::new(iso_seed);
    let mut iso_passed = 0usize;
    let mut canon_exact = 0usize;
    let mut cur_pt = curve.g_onb;
    let step_pt = curve.mul_scalar_onb(Scalar131::random_nonzero(&mut iso_rng, curve.order_r), curve.g_onb);
    for _ in 0..iso_checks {
        let a_p = Fe131::new(iso_rng.next_u128(), (iso_rng.next_u64() & 7) as u8);
        let b_p = Fe131::new(iso_rng.next_u128(), (iso_rng.next_u64() & 7) as u8);
        let a_o = curve.iso.poly_to_onb(a_p);
        let b_o = curve.iso.poly_to_onb(b_p);

        let rt_ok = curve.iso.onb_to_poly(a_o) == a_p && curve.iso.onb_to_poly(b_o) == b_p;
        let add_ok = curve.iso.poly_to_onb(a_p.xor(b_p)) == a_o.xor(b_o);
        let mul_ok = curve.iso.poly_to_onb(Poly131::mul(a_p, b_p)) == curve.onb.mul(a_o, b_o);
        let sqr_ok = curve.iso.poly_to_onb(Poly131::sqr(a_p)) == curve.onb.sqr(a_o);

        // Live curve point transferred to Poly131
        let pt_poly = Pt131::affine(curve.iso.onb_to_poly(cur_pt.x), curve.iso.onb_to_poly(cur_pt.y));
        let curve_ok = curve.is_on_curve_onb(cur_pt) && curve.is_on_curve_poly(pt_poly);
        cur_pt = curve.add_onb(cur_pt, step_pt);

        if rt_ok && add_ok && mul_ok && sqr_ok && curve_ok {
            iso_passed += 1;
        }
        if curve.onb.canon_x(a_o) == curve.onb.canon_x_exhaustive(a_o) {
            canon_exact += 1;
        }
    }

    // 2. Alternating Poly131 vs ONB-II Canonicalisation Benchmark (8,192 live curve points)
    let mut pts_poly = Vec::with_capacity(canon_points);
    let mut pts_onb = Vec::with_capacity(canon_points);
    let mut p_gen = curve.g_onb;
    let p_inc = curve.double_onb(curve.g_onb);
    for _ in 0..canon_points {
        pts_onb.push(p_gen.x);
        pts_poly.push(curve.iso.onb_to_poly(p_gen.x));
        p_gen = curve.add_onb(p_gen, p_inc);
    }
    let mut poly_ns_blocks = Vec::with_capacity(canon_blocks);
    let mut onb_ns_blocks = Vec::with_capacity(canon_blocks);
    let mut onb_aa_a = Vec::new();
    let mut onb_aa_b = Vec::new();
    let mut sink = 0u64;

    // Warmup
    for &x in pts_poly.iter().take(256) {
        let (c, j) = Poly131::canon_x(x);
        sink ^= (c.lo as u64) ^ (j as u64);
    }
    for &x in pts_onb.iter().take(256) {
        let (c, j) = curve.onb.canon_x(x);
        sink ^= (c.lo as u64) ^ (j as u64);
    }

    for blk in 0..canon_blocks {
        let run_poly = |s: &mut u64| -> f64 {
            let t0 = Instant::now();
            for &x in &pts_poly {
                let (c, j) = Poly131::canon_x(x);
                *s ^= (c.lo as u64).wrapping_add(j as u64);
            }
            (t0.elapsed().as_nanos() as f64) / (canon_points as f64)
        };
        let run_onb = |s: &mut u64| -> f64 {
            let t0 = Instant::now();
            for &x in &pts_onb {
                let (c, j) = curve.onb.canon_x(x);
                *s ^= (c.lo as u64).wrapping_add(j as u64);
            }
            (t0.elapsed().as_nanos() as f64) / (canon_points as f64)
        };
        if blk % 2 == 0 {
            let tp = run_poly(&mut sink);
            let to1 = run_onb(&mut sink);
            let to2 = run_onb(&mut sink);
            poly_ns_blocks.push(tp);
            onb_ns_blocks.push(to1);
            onb_aa_a.push(to1);
            onb_aa_b.push(to2);
        } else {
            let to1 = run_onb(&mut sink);
            let to2 = run_onb(&mut sink);
            let tp = run_poly(&mut sink);
            poly_ns_blocks.push(tp);
            onb_ns_blocks.push(to1);
            onb_aa_b.push(to1);
            onb_aa_a.push(to2);
        }
    }
    assert_ne!(sink, u64::MAX); // anti-DCE

    let canon_poly_ns = summarize(&poly_ns_blocks, boot_resamples, boot_seed ^ 0x201);
    let canon_onb_ns = summarize(&onb_ns_blocks, boot_resamples, boot_seed ^ 0x202);
    let canon_speedup = canon_poly_ns.mean / canon_onb_ns.mean;
    onb_aa_a.sort_by(|x, y| x.total_cmp(y));
    onb_aa_b.sort_by(|x, y| x.total_cmp(y));
    let ma = onb_aa_a[onb_aa_a.len() / 2];
    let mb = onb_aa_b[onb_aa_b.len() / 2];
    let canon_aa_drift_pct = ((ma - mb).abs() / (0.5 * (ma + mb))) * 100.0;

    // 3. Build r = 32 ECC2K-130 step table and verify 512/512 strict <-1, tau>-equivariance
    let mut wrng = SplitMix64::new(walk_seed);
    let target_k = Scalar131::random_nonzero(&mut wrng, curve.order_r);
    let q_onb = curve.mul_scalar_onb(target_k, curve.g_onb);
    let mut m_u = Vec::with_capacity(walk_r);
    let mut m_v = Vec::with_capacity(walk_r);
    let mut m_pts = Vec::with_capacity(walk_r);
    for _ in 0..walk_r {
        let u = Scalar131::random_nonzero(&mut wrng, curve.order_r);
        let v = Scalar131::random_nonzero(&mut wrng, curve.order_r);
        let pt = curve.add_onb(
            curve.mul_scalar_onb(u, curve.g_onb),
            curve.mul_scalar_onb(v, q_onb),
        );
        m_u.push(u);
        m_v.push(v);
        m_pts.push(pt);
    }

    let mut erng = SplitMix64::new(equiv_seed);
    let mut equiv_tau_passed = 0usize;
    let mut equiv_neg_passed = 0usize;
    let mut ep = curve.mul_scalar_onb(Scalar131::random_nonzero(&mut erng, curve.order_r), curve.g_onb);
    let einc = curve.mul_scalar_onb(Scalar131::random_nonzero(&mut erng, curve.order_r), curve.g_onb);
    for _ in 0..equiv_checks {
        let (add_p, _, _, _, _, _) = curve.step_choice_onb(&m_pts, &m_u, &m_v, ep);
        let next_p = curve.add_onb(ep, add_p);

        let j = 1 + (erng.next_u64() % 130) as u32;
        let tau_p = curve.tau_k_onb(ep, j);
        let (add_tp, _, _, _, _, _) = curve.step_choice_onb(&m_pts, &m_u, &m_v, tau_p);
        let next_tp = curve.add_onb(tau_p, add_tp);
        if next_tp == curve.tau_k_onb(next_p, j) {
            equiv_tau_passed += 1;
        }

        let neg_p = curve.neg_onb(ep);
        let (add_np, _, _, _, _, _) = curve.step_choice_onb(&m_pts, &m_u, &m_v, neg_p);
        let next_np = curve.add_onb(neg_p, add_np);
        if next_np == curve.neg_onb(next_p) {
            equiv_neg_passed += 1;
        }

        ep = curve.add_onb(ep, einc);
    }

    // 4. Live ECC2K-130 signed-Frobenius walks at W = 64 and W = 1024
    let run_live = |batch_w: usize, rounds: usize, seed_xor: u64| -> LiveWalk131Result {
        let mut lrng = SplitMix64::new(walk_seed ^ seed_xor);
        let dp_mask = (1u64 << dp_bits) - 1;
        let mut pts = Vec::with_capacity(batch_w);
        let mut a_vec = Vec::with_capacity(batch_w);
        let mut b_vec = Vec::with_capacity(batch_w);
        let mut orig_pts = Vec::with_capacity(batch_w);
        let mut orig_a = Vec::with_capacity(batch_w);
        let mut orig_b = Vec::with_capacity(batch_w);
        let mut trail_len = vec![0u64; batch_w];

        // Build lane starts fast via additive stride (1 scalar mul + W-1 adds!)
        let a0 = Scalar131::random_nonzero(&mut lrng, curve.order_r);
        let b0 = Scalar131::random_nonzero(&mut lrng, curve.order_r);
        let da_stride = Scalar131::random_nonzero(&mut lrng, curve.order_r);
        let db_stride = Scalar131::random_nonzero(&mut lrng, curve.order_r);
        let p_stride = curve.add_onb(
            curve.mul_scalar_onb(da_stride, curve.g_onb),
            curve.mul_scalar_onb(db_stride, q_onb),
        );
        let mut p_cur = curve.add_onb(
            curve.mul_scalar_onb(a0, curve.g_onb),
            curve.mul_scalar_onb(b0, q_onb),
        );
        let mut a_cur = a0;
        let mut b_cur = b0;
        for _ in 0..batch_w {
            pts.push(p_cur);
            a_vec.push(a_cur);
            b_vec.push(b_cur);
            orig_pts.push(p_cur);
            orig_a.push(a_cur);
            orig_b.push(b_cur);
            p_cur = curve.add_onb(p_cur, p_stride);
            a_cur = a_cur.add_mod(da_stride, curve.order_r);
            b_cur = b_cur.add_mod(db_stride, curve.order_r);
        }

        let mut adds = vec![Pt131::INF; batch_w];
        let mut das = vec![Scalar131::ZERO; batch_w];
        let mut dbs = vec![Scalar131::ZERO; batch_w];
        let mut dx = vec![Fe131::ZERO; batch_w];
        let mut inv_dx = vec![Fe131::ZERO; batch_w];
        let mut scratch = vec![Fe131::ZERO; batch_w];
        let mut counters = FieldCounters::default();

        // Collect DPs with full replay certificate metadata
        struct RawDp {
            lane_id: usize,
            trail_steps: u64,
            origin_pt: Pt131,
            origin_a: Scalar131,
            origin_b: Scalar131,
            dp_pt: Pt131,
            dp_a: Scalar131,
            dp_b: Scalar131,
            dp_x_can: Fe131,
        }
        let mut raw_dps: Vec<RawDp> = Vec::new();

        let t0 = Instant::now();
        for _ in 0..rounds {
            for i in 0..batch_w {
                let (add_pt, da, db, _xc, _js, _sn) =
                    curve.step_choice_onb(&m_pts, &m_u, &m_v, pts[i]);
                adds[i] = add_pt;
                das[i] = da;
                dbs[i] = db;
            }
            curve.batch_add_onb(&mut pts, &adds, &mut dx, &mut inv_dx, &mut scratch, &mut counters);
            for i in 0..batch_w {
                a_vec[i] = a_vec[i].add_mod(das[i], curve.order_r);
                b_vec[i] = b_vec[i].add_mod(dbs[i], curve.order_r);
                trail_len[i] += 1;
                let (x_can, _, _) = curve.canon_point_onb(pts[i]);
                let h_dp = mix64((x_can.lo as u64) ^ ((x_can.lo >> 64) as u64) ^ (x_can.hi as u64));
                if (h_dp & dp_mask) == 0 {
                    raw_dps.push(RawDp {
                        lane_id: i,
                        trail_steps: trail_len[i],
                        origin_pt: orig_pts[i],
                        origin_a: orig_a[i],
                        origin_b: orig_b[i],
                        dp_pt: pts[i],
                        dp_a: a_vec[i],
                        dp_b: b_vec[i],
                        dp_x_can: x_can,
                    });
                    orig_pts[i] = pts[i];
                    orig_a[i] = a_vec[i];
                    orig_b[i] = b_vec[i];
                    trail_len[i] = 0;
                }
            }
        }
        let dt_ns = t0.elapsed().as_nanos() as f64;

        let final_on_curve = pts.iter().filter(|&&p| curve.is_on_curve_onb(p)).count();

        // Independently replay EVERY emitted DP trail unbatched AND verify [a]G + [b]Q == P_DP!
        let mut dps_replay_verified = 0usize;
        let mut dps_scalar_verified = 0usize;
        let mut sample_certs = Vec::new();
        for dp in &raw_dps {
            // Replay from origin_pt
            let mut rp = dp.origin_pt;
            let mut ra = dp.origin_a;
            let mut rb = dp.origin_b;
            for _ in 0..dp.trail_steps {
                let (add_pt, da, db, _, _, _) = curve.step_choice_onb(&m_pts, &m_u, &m_v, rp);
                rp = curve.add_onb(rp, add_pt);
                ra = ra.add_mod(da, curve.order_r);
                rb = rb.add_mod(db, curve.order_r);
            }
            let replayed_exact = rp == dp.dp_pt && ra == dp.dp_a && rb == dp.dp_b;
            let combined_k = dp.dp_a.add_mod(dp.dp_b.mul_mod(target_k, curve.order_r), curve.order_r);
            let scalar_verified = curve.mul_scalar_onb(combined_k, curve.g_onb) == dp.dp_pt;
            if replayed_exact {
                dps_replay_verified += 1;
            }
            if scalar_verified {
                dps_scalar_verified += 1;
            }
            if sample_certs.len() < 8 {
                sample_certs.push(DpCert131 {
                    lane_id: dp.lane_id,
                    trail_steps: dp.trail_steps,
                    dp_x_can_hex: format_hex_131(dp.dp_x_can.lo, dp.dp_x_can.hi),
                    replayed_exact,
                    scalar_verified,
                });
            }
        }

        let total_steps = (batch_w * rounds) as u64;
        let raw_fmul = (counters.fmul as f64) / (total_steps as f64);
        let raw_fsqr = (counters.fsqr as f64) / (total_steps as f64);
        let raw_finv = (counters.finv as f64) / (total_steps as f64);
        let fmul_eea180 = raw_fmul + 180.0 * raw_finv;
        let fmul_it = raw_fmul + 8.0 * raw_finv;

        LiveWalk131Result {
            batch_w,
            rounds,
            total_steps,
            dp_bits,
            final_points_on_curve: final_on_curve,
            final_points_total: batch_w,
            dps_found: raw_dps.len(),
            dps_replay_verified,
            dps_scalar_verified,
            raw_fmul_per_step: raw_fmul,
            raw_fsqr_per_step: raw_fsqr,
            raw_finv_per_step: raw_finv,
            fmul_eq_eea180_per_step: fmul_eea180,
            fmul_itoh_tsujii_per_step: fmul_it,
            ns_per_step: dt_ns / (total_steps as f64),
            sample_certs,
        }
    };

    let walk_w64 = run_live(64, w64_rounds, 0x0064_0001);
    let walk_w1024 = run_live(1024, w1024_rounds, 0x1024_0001);
    let total_live_steps = walk_w64.total_steps + walk_w1024.total_steps;

    // Projected ECC2K-130 full-solve cost:
    // r = 2^129 + ..., sqrt(pi * r / (4 * 131))
    let r_f64 = (curve.order_r.hi as f64) * 2.0f64.powi(128) + (curve.order_r.lo as f64);
    let steps_ecc2k130 = (std::f64::consts::PI * r_f64 / (4.0 * 131.0)).sqrt();
    let log2_steps = steps_ecc2k130.log2();
    let w32_fmul: f64 = 5.0 + 177.0 / 32.0; // 10.53125
    let canonical_fmul_w1024 = walk_w1024.fmul_eq_eea180_per_step; // ~5.173

    Panel2Result {
        iso_total: iso_checks,
        iso_passed,
        canon_exhaustive_checked: iso_checks,
        canon_exhaustive_exact: canon_exact,
        equiv_total: equiv_checks,
        equiv_tau_passed,
        equiv_neg_passed,
        canon_poly_ns,
        canon_onb_ns,
        canon_speedup,
        canon_aa_drift_pct,
        walk_w64,
        walk_w1024,
        total_live_steps,
        projected_ecc2k130_log2_steps: log2_steps,
        projected_ecc2k130_w32_log2_fmul: log2_steps + w32_fmul.log2(),
        projected_ecc2k130_w1024_log2_fmul: log2_steps + canonical_fmul_w1024.log2(),
        projected_ecc2k130_canonical_fmul_per_step: canonical_fmul_w1024,
    }
}
