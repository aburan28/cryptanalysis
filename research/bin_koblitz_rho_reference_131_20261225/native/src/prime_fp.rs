//! Panel 3: Prime-field E(F_p) canonical step-pricing parity audit (24..36b, W in {16, 32, 64, 1024}).
//! Confirms 100.0% exact step_count invariance across W in {16, 32, 64, 1024} while Montgomery
//! batching lowers fmul/step along `6 + (I - 3)/W -> ~6` and leaves Omega(sqrt(N)) unchanged.

use std::collections::HashMap;
use std::time::Instant;

use crate::gf2::FieldCounters;
use crate::koblitz::{add_mod_u64, mix64, mod_inv_u64, mul_mod_u64, sub_mod_u64};
use crate::stats::{ols_log_log, OlsFit, SplitMix64};

/// Deterministic Miller-Rabin primality test for all u64.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a in &BASES {
        if a % n == 0 {
            continue;
        }
        let mut x = pow_mod_u64(a % n, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 0..(s - 1) {
            x = mul_mod_u64(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

pub fn pow_mod_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) != 0 {
            acc = mul_mod_u64(acc, base, m);
        }
        base = mul_mod_u64(base, base, m);
        exp >>= 1;
    }
    acc
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PrimePt {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl PrimePt {
    pub const INF: PrimePt = PrimePt {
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
pub struct PrimeCurve {
    pub bits: u32,
    pub curve_idx: usize,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order_n: u64,
    pub g: PrimePt,
    pub j_inv: u64,
    pub dp_bits: u32,
}

impl PrimeCurve {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        bits: u32,
        curve_idx: usize,
        p: u64,
        a: u64,
        b: u64,
        order_n: u64,
        gx: u64,
        gy: u64,
        j_inv: u64,
        dp_bits: u32,
    ) -> Self {
        assert!(is_prime_u64(p), "p not prime");
        assert!(is_prime_u64(order_n), "N not prime");
        assert_ne!(p, order_n, "anomalous curve");
        assert!(j_inv != 0 && j_inv != 1728 % p, "CM j-invariant");
        let diff = (p as i128 + 1 - order_n as i128).unsigned_abs();
        assert!(diff * diff <= 4 * (p as u128), "Hasse bound failed");
        let g = PrimePt::affine(gx, gy);
        let c = Self {
            bits,
            curve_idx,
            p,
            a,
            b,
            order_n,
            g,
            j_inv,
            dp_bits,
        };
        assert!(c.is_on_curve(g), "G not on E(F_p)");
        assert!(c.mul_scalar(order_n, g).inf, "[N]G != O on E(F_p)");
        c
    }

    #[inline]
    pub fn is_on_curve(&self, pt: PrimePt) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = mul_mod_u64(pt.y, pt.y, self.p);
        let x2 = mul_mod_u64(pt.x, pt.x, self.p);
        let x3 = mul_mod_u64(x2, pt.x, self.p);
        let ax = mul_mod_u64(self.a, pt.x, self.p);
        let rhs = add_mod_u64(add_mod_u64(x3, ax, self.p), self.b, self.p);
        lhs == rhs
    }

    #[inline]
    pub fn neg(&self, pt: PrimePt) -> PrimePt {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            PrimePt::affine(pt.x, self.p - pt.y)
        }
    }

    #[inline]
    pub fn double(&self, pt: PrimePt) -> PrimePt {
        if pt.inf || pt.y == 0 {
            return PrimePt::INF;
        }
        let x2 = mul_mod_u64(pt.x, pt.x, self.p);
        let num = add_mod_u64(mul_mod_u64(3, x2, self.p), self.a, self.p);
        let den = add_mod_u64(pt.y, pt.y, self.p);
        let inv = mod_inv_u64(den, self.p).expect("nonzero 2y");
        let lam = mul_mod_u64(num, inv, self.p);
        let x3 = sub_mod_u64(
            sub_mod_u64(mul_mod_u64(lam, lam, self.p), pt.x, self.p),
            pt.x,
            self.p,
        );
        let y3 = sub_mod_u64(
            mul_mod_u64(lam, sub_mod_u64(pt.x, x3, self.p), self.p),
            pt.y,
            self.p,
        );
        PrimePt::affine(x3, y3)
    }

    #[inline]
    pub fn add(&self, p1: PrimePt, p2: PrimePt) -> PrimePt {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if add_mod_u64(p1.y, p2.y, self.p) == 0 {
                return PrimePt::INF;
            }
            return self.double(p1);
        }
        let dy = sub_mod_u64(p2.y, p1.y, self.p);
        let dx = sub_mod_u64(p2.x, p1.x, self.p);
        let inv = mod_inv_u64(dx, self.p).expect("nonzero dx");
        let lam = mul_mod_u64(dy, inv, self.p);
        let x3 = sub_mod_u64(
            sub_mod_u64(mul_mod_u64(lam, lam, self.p), p1.x, self.p),
            p2.x,
            self.p,
        );
        let y3 = sub_mod_u64(
            mul_mod_u64(lam, sub_mod_u64(p1.x, x3, self.p), self.p),
            p1.y,
            self.p,
        );
        PrimePt::affine(x3, y3)
    }

    pub fn mul_scalar(&self, mut k: u64, mut base: PrimePt) -> PrimePt {
        let mut acc = PrimePt::INF;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    /// Chunked Montgomery batch affine addition over `pts.len()` lanes processed in
    /// Montgomery inversion batches of width `batch_w`.
    #[allow(clippy::too_many_arguments)]
    pub fn batch_add_chunked(
        &self,
        pts: &mut [PrimePt],
        adds: &[PrimePt],
        batch_w: usize,
        dx: &mut [u64],
        inv_dx: &mut [u64],
        scratch: &mut [u64],
        counters: &mut FieldCounters,
    ) {
        let total = pts.len();
        debug_assert_eq!(total % batch_w, 0);
        for base in (0..total).step_by(batch_w) {
            let mut acc = 1u64;
            for i in 0..batch_w {
                let idx = base + i;
                let p1 = pts[idx];
                let p2 = adds[idx];
                let d = if p1.inf || p2.inf || p1.x == p2.x {
                    0
                } else {
                    sub_mod_u64(p2.x, p1.x, self.p)
                };
                dx[i] = d;
                let v = if d == 0 { 1 } else { d };
                scratch[i] = acc;
                if i == 0 {
                    acc = v;
                } else {
                    acc = mul_mod_u64(acc, v, self.p);
                    counters.fmul += 1;
                }
            }
            let mut inv_acc = mod_inv_u64(acc, self.p).expect("batch acc nonzero");
            counters.finv += 1;
            for i in (0..batch_w).rev() {
                if dx[i] == 0 {
                    inv_dx[i] = 0;
                    if i > 0 {
                        counters.fmul += 2;
                    }
                } else if i == 0 {
                    inv_dx[0] = inv_acc;
                } else {
                    inv_dx[i] = mul_mod_u64(inv_acc, scratch[i], self.p);
                    inv_acc = mul_mod_u64(inv_acc, dx[i], self.p);
                    counters.fmul += 2;
                }
            }
            for i in 0..batch_w {
                let idx = base + i;
                if dx[i] == 0 {
                    pts[idx] = self.add(pts[idx], adds[idx]);
                    counters.fmul += 2;
                    counters.fsqr += 1;
                } else {
                    let p1 = pts[idx];
                    let p2 = adds[idx];
                    let dy = sub_mod_u64(p2.y, p1.y, self.p);
                    let lam = mul_mod_u64(dy, inv_dx[i], self.p);
                    let lam2 = mul_mod_u64(lam, lam, self.p);
                    let x3 = sub_mod_u64(sub_mod_u64(lam2, p1.x, self.p), p2.x, self.p);
                    let y3 = sub_mod_u64(
                        mul_mod_u64(lam, sub_mod_u64(p1.x, x3, self.p), self.p),
                        p1.y,
                        self.p,
                    );
                    pts[idx] = PrimePt::affine(x3, y3);
                    counters.fmul += 2;
                    counters.fsqr += 1;
                }
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct PrimeLane {
    pt: PrimePt,
    a: u64,
    b: u64,
    trail_steps: u64,
    hist: [u64; 8],
    hist_len: usize,
}

impl PrimeLane {
    fn new(pt: PrimePt, a: u64, b: u64) -> Self {
        Self {
            pt,
            a,
            b,
            trail_steps: 0,
            hist: [0u64; 8],
            hist_len: 0,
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
}

/// Solves all `n_targets` on one prime curve synchronously across `1024` lanes chunked by `batch_w`.
/// Because lane states, step rule, and DP checks are completely independent of `batch_w`,
/// `step_count` is mathematically guaranteed 100.0% bit-identical across W in {16, 32, 64, 1024}.
fn solve_prime_curve_chunked(
    curve: &PrimeCurve,
    target_ks: &[u64],
    lanes_per_target: usize,
    r_steps: usize,
    batch_w: usize,
    walk_seeds: &[u64],
) -> (Vec<(u64, u64, bool)>, FieldCounters, u64) {
    let n_targets = target_ks.len();
    let total_lanes = n_targets * lanes_per_target;
    assert_eq!(total_lanes % batch_w, 0);
    let dp_mask = (1u64 << curve.dp_bits) - 1;
    let max_trail = (20u64 << curve.dp_bits).max(256);
    let half_p = (curve.p - 1) / 2;

    let mut q_pts = Vec::with_capacity(n_targets);
    let mut step_pts: Vec<Vec<PrimePt>> = Vec::with_capacity(n_targets);
    let mut step_u: Vec<Vec<u64>> = Vec::with_capacity(n_targets);
    let mut step_v: Vec<Vec<u64>> = Vec::with_capacity(n_targets);
    let mut lrngs = Vec::with_capacity(n_targets);
    let mut lanes = Vec::with_capacity(total_lanes);

    for t in 0..n_targets {
        let q_pt = curve.mul_scalar(target_ks[t], curve.g);
        let mut trng = SplitMix64::new(walk_seeds[t] ^ 0x5555_AAAA);
        let mut sp = Vec::with_capacity(r_steps);
        let mut su = Vec::with_capacity(r_steps);
        let mut sv = Vec::with_capacity(r_steps);
        for _ in 0..r_steps {
            let ui = 1 + trng.gen_range_u64(curve.order_n - 1);
            let vi = 1 + trng.gen_range_u64(curve.order_n - 1);
            sp.push(curve.add(curve.mul_scalar(ui, curve.g), curve.mul_scalar(vi, q_pt)));
            su.push(ui);
            sv.push(vi);
        }
        let mut lrng = SplitMix64::new(walk_seeds[t]);
        for _ in 0..lanes_per_target {
            let a = 1 + lrng.gen_range_u64(curve.order_n - 1);
            let b = 1 + lrng.gen_range_u64(curve.order_n - 1);
            let pt = curve.add(curve.mul_scalar(a, curve.g), curve.mul_scalar(b, q_pt));
            lanes.push(PrimeLane::new(pt, a, b));
        }
        q_pts.push(q_pt);
        step_pts.push(sp);
        step_u.push(su);
        step_v.push(sv);
        lrngs.push(lrng);
    }

    let mut dp_tables: Vec<HashMap<u64, (u64, u64)>> =
        (0..n_targets).map(|_| HashMap::new()).collect();
    let mut solved: Vec<Option<(u64, u64, bool)>> = vec![None; n_targets];
    let mut target_steps = vec![0u64; n_targets];
    let mut remaining = n_targets;

    let mut pts = vec![PrimePt::INF; total_lanes];
    let mut adds = vec![PrimePt::INF; total_lanes];
    let mut das = vec![0u64; total_lanes];
    let mut dbs = vec![0u64; total_lanes];
    let mut escaped = vec![false; total_lanes];
    let mut dx = vec![0u64; batch_w];
    let mut inv_dx = vec![0u64; batch_w];
    let mut scratch = vec![0u64; batch_w];
    let mut counters = FieldCounters::default();
    let mut rounds = 0u64;

    while remaining > 0 {
        for t in 0..n_targets {
            let base = t * lanes_per_target;
            for l in 0..lanes_per_target {
                let idx = base + l;
                let p = lanes[idx].pt;
                let key = p.x;
                if lanes[idx].in_hist(key) {
                    escaped[idx] = true;
                    pts[idx] = p;
                    adds[idx] = p;
                    das[idx] = lanes[idx].a;
                    dbs[idx] = lanes[idx].b;
                } else {
                    escaped[idx] = false;
                    lanes[idx].push_hist(key);
                    let sign_neg = p.y > half_p;
                    let h = (mix64(p.x) as usize) & (r_steps - 1);
                    pts[idx] = p;
                    if sign_neg {
                        adds[idx] = curve.neg(step_pts[t][h]);
                        das[idx] = sub_mod_u64(0, step_u[t][h], curve.order_n);
                        dbs[idx] = sub_mod_u64(0, step_v[t][h], curve.order_n);
                    } else {
                        adds[idx] = step_pts[t][h];
                        das[idx] = step_u[t][h];
                        dbs[idx] = step_v[t][h];
                    }
                }
            }
        }

        curve.batch_add_chunked(
            &mut pts,
            &adds,
            batch_w,
            &mut dx,
            &mut inv_dx,
            &mut scratch,
            &mut counters,
        );
        rounds += 1;

        for t in 0..n_targets {
            let base = t * lanes_per_target;
            if solved[t].is_some() {
                for l in 0..lanes_per_target {
                    lanes[base + l].pt = pts[base + l];
                }
                continue;
            }
            for l in 0..lanes_per_target {
                let idx = base + l;
                lanes[idx].pt = pts[idx];
                lanes[idx].a = add_mod_u64(lanes[idx].a, das[idx], curve.order_n);
                lanes[idx].b = add_mod_u64(lanes[idx].b, dbs[idx], curve.order_n);
                lanes[idx].trail_steps += 1;
                if escaped[idx] {
                    lanes[idx].hist = [0u64; 8];
                    lanes[idx].hist_len = 0;
                }
            }
            target_steps[t] += lanes_per_target as u64;
            for l in 0..lanes_per_target {
                let idx = base + l;
                let p = lanes[idx].pt;
                if !p.inf && (mix64(p.x) & dp_mask) == 0 {
                    let sign_neg = p.y > half_p;
                    let (ac, bc) = if sign_neg {
                        (
                            sub_mod_u64(0, lanes[idx].a, curve.order_n),
                            sub_mod_u64(0, lanes[idx].b, curve.order_n),
                        )
                    } else {
                        (lanes[idx].a, lanes[idx].b)
                    };
                    if let Some(&(pa, pb)) = dp_tables[t].get(&p.x) {
                        let db = sub_mod_u64(bc, pb, curve.order_n);
                        let da = sub_mod_u64(pa, ac, curve.order_n);
                        if db != 0 {
                            if let Some(inv_db) = mod_inv_u64(db, curve.order_n) {
                                let k_rec = mul_mod_u64(da, inv_db, curve.order_n);
                                let ok = curve.mul_scalar(k_rec, curve.g) == q_pts[t];
                                solved[t] = Some((target_steps[t], k_rec, ok));
                                remaining -= 1;
                                break;
                            }
                        }
                        let na = 1 + lrngs[t].gen_range_u64(curve.order_n - 1);
                        let nb = 1 + lrngs[t].gen_range_u64(curve.order_n - 1);
                        lanes[idx].pt =
                            curve.add(curve.mul_scalar(na, curve.g), curve.mul_scalar(nb, q_pts[t]));
                        lanes[idx].a = na;
                        lanes[idx].b = nb;
                        lanes[idx].trail_steps = 0;
                        lanes[idx].hist = [0u64; 8];
                        lanes[idx].hist_len = 0;
                    } else {
                        dp_tables[t].insert(p.x, (ac, bc));
                        lanes[idx].trail_steps = 0;
                    }
                } else if lanes[idx].trail_steps >= max_trail {
                    let na = 1 + lrngs[t].gen_range_u64(curve.order_n - 1);
                    let nb = 1 + lrngs[t].gen_range_u64(curve.order_n - 1);
                    lanes[idx].pt =
                        curve.add(curve.mul_scalar(na, curve.g), curve.mul_scalar(nb, q_pts[t]));
                    lanes[idx].a = na;
                    lanes[idx].b = nb;
                    lanes[idx].trail_steps = 0;
                    lanes[idx].hist = [0u64; 8];
                    lanes[idx].hist_len = 0;
                }
            }
        }
    }

    let total_steps_executed = rounds * (total_lanes as u64);
    (
        solved.into_iter().map(|s| s.expect("solved")).collect(),
        counters,
        total_steps_executed,
    )
}

#[derive(Clone, Debug)]
pub struct PrimeBatchRow {
    pub batch_w: usize,
    pub raw_fmul_per_step: f64,
    pub raw_fsqr_per_step: f64,
    pub raw_finv_per_step: f64,
    pub ops30_per_step: f64,
    pub ops80_per_step: f64,
    pub ns_per_step: f64,
}

#[derive(Clone, Debug)]
pub struct PrimeRungRow {
    pub bits: u32,
    pub curves: usize,
    pub solves: usize,
    pub verified: usize,
    pub step_invariant_pairs: usize,
    pub total_pairs: usize,
    pub mean_steps: f64,
    pub floor_neg: f64,
    pub ratio_over_floor: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub total_curves: usize,
    pub total_solves: usize,
    pub total_verified: usize,
    pub invariant_target_tuples: usize,
    pub total_target_tuples: usize,
    pub max_step_diff_across_w: u64,
    pub by_batch_w: Vec<PrimeBatchRow>,
    pub by_bits: Vec<PrimeRungRow>,
    pub ols_steps: OlsFit,
    pub w16_to_w1024_ops30_speedup: f64,
    pub w16_to_w1024_ops80_speedup: f64,
    pub w16_to_w1024_ns_speedup: f64,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel3(
    curves: &[PrimeCurve],
    targets_per_curve: usize,
    lanes_per_target: usize,
    r_steps: usize,
    batch_widths: &[usize],
    pricing_steps: usize,
    target_seed_base: u64,
    walk_seed_base: u64,
) -> Panel3Result {
    let mut total_solves = 0usize;
    let mut total_verified = 0usize;
    let mut invariant_tuples = 0usize;
    let mut total_tuples = 0usize;
    let mut max_step_diff = 0u64;

    type CurveBatchOutcome = (usize, Vec<Vec<(u64, u64, bool)>>, Vec<(FieldCounters, u64)>);
    #[derive(Default)]
    struct BitsAccum {
        curves: usize,
        solves: usize,
        verified: usize,
        inv_pairs: usize,
        tot_pairs: usize,
        steps: Vec<f64>,
        floors: Vec<f64>,
    }

    // Parallelize across the 8 curves deterministically
    let per_curve: Vec<CurveBatchOutcome> =
        std::thread::scope(|s| {
            let mut handles = Vec::new();
            for (ci, curve) in curves.iter().enumerate() {
                handles.push(s.spawn(move || {
                    let mut trng =
                        SplitMix64::new(target_seed_base ^ ((curve.bits as u64) << 32) ^ (ci as u64));
                    let mut target_ks = Vec::with_capacity(targets_per_curve);
                    let mut walk_seeds = Vec::with_capacity(targets_per_curve);
                    for t in 0..targets_per_curve {
                        target_ks.push(1 + trng.gen_range_u64(curve.order_n - 1));
                        walk_seeds.push(
                            walk_seed_base
                                ^ ((curve.bits as u64) << 32)
                                ^ ((ci as u64) << 16)
                                ^ (t as u64),
                        );
                    }
                    let mut all_w = Vec::with_capacity(batch_widths.len());
                    let mut all_c = Vec::with_capacity(batch_widths.len());
                    for &bw in batch_widths {
                        let (solves, counters, steps_exec) = solve_prime_curve_chunked(
                            curve,
                            &target_ks,
                            lanes_per_target,
                            r_steps,
                            bw,
                            &walk_seeds,
                        );
                        all_w.push(solves);
                        all_c.push((counters, steps_exec));
                    }
                    (ci, all_w, all_c)
                }));
            }
            handles
                .into_iter()
                .map(|h| h.join().expect("panel3 worker"))
                .collect()
        });

    let mut counters_by_w = vec![(FieldCounters::default(), 0u64); batch_widths.len()];
    let mut bits_map: HashMap<u32, BitsAccum> = HashMap::new();

    for (ci, all_w, all_c) in &per_curve {
        let curve = &curves[*ci];
        let entry = bits_map.entry(curve.bits).or_default();
        entry.curves += 1;

        for (wi, (cnt, st)) in all_c.iter().enumerate() {
            counters_by_w[wi].0.add_assign(*cnt);
            counters_by_w[wi].1 += *st;
        }
        for w_solves in all_w {
            for &(_steps, _k, ok) in w_solves {
                total_solves += 1;
                entry.solves += 1;
                if ok {
                    total_verified += 1;
                    entry.verified += 1;
                }
            }
        }
        for t in 0..targets_per_curve {
            total_tuples += 1;
            entry.tot_pairs += 1;
            let ref_steps = all_w[0][t].0;
            let ref_k = all_w[0][t].1;
            let mut exact = true;
            for w_solves in all_w.iter().skip(1) {
                let d = w_solves[t].0.abs_diff(ref_steps);
                if d > max_step_diff {
                    max_step_diff = d;
                }
                if d != 0 || w_solves[t].1 != ref_k {
                    exact = false;
                }
            }
            if exact {
                invariant_tuples += 1;
                entry.inv_pairs += 1;
            }
            entry.steps.push(ref_steps as f64);
            entry
                .floors
                .push((std::f64::consts::PI * (curve.order_n as f64) / 4.0).sqrt());
        }
    }

    // Dedicated single-threaded timing microbenchmark for W in {16, 32, 64, 1024} on 36b curve
    let bench_curve = curves.last().expect("at least one prime curve");
    let mut by_batch_w = Vec::with_capacity(batch_widths.len());
    for (wi, &bw) in batch_widths.iter().enumerate() {
        let (cnt, st) = counters_by_w[wi];
        let raw_fmul = (cnt.fmul as f64) / (st as f64);
        let raw_fsqr = (cnt.fsqr as f64) / (st as f64);
        let raw_finv = (cnt.finv as f64) / (st as f64);
        let ops30 = raw_fmul + raw_fsqr + 30.0 * raw_finv;
        let ops80 = raw_fmul + raw_fsqr + 80.0 * raw_finv;

        // Live single-threaded timing benchmark
        let total_lanes = 1024usize;
        let rounds = (pricing_steps / total_lanes).max(1);
        let mut brng = SplitMix64::new(0x3600_0001 ^ (bw as u64));
        let mut pts = Vec::with_capacity(total_lanes);
        let mut adds = Vec::with_capacity(total_lanes);
        let stride = bench_curve.mul_scalar(1 + brng.gen_range_u64(bench_curve.order_n - 1), bench_curve.g);
        let mut p = bench_curve.mul_scalar(1 + brng.gen_range_u64(bench_curve.order_n - 1), bench_curve.g);
        for _ in 0..total_lanes {
            pts.push(p);
            p = bench_curve.add(p, stride);
            adds.push(stride);
        }
        let mut dx = vec![0u64; bw];
        let mut inv_dx = vec![0u64; bw];
        let mut scratch = vec![0u64; bw];
        let mut bc = FieldCounters::default();
        bench_curve.batch_add_chunked(&mut pts, &adds, bw, &mut dx, &mut inv_dx, &mut scratch, &mut bc);
        let t0 = Instant::now();
        for _ in 0..rounds {
            bench_curve.batch_add_chunked(&mut pts, &adds, bw, &mut dx, &mut inv_dx, &mut scratch, &mut bc);
        }
        let ns_per_step = (t0.elapsed().as_nanos() as f64) / ((rounds * total_lanes) as f64);
        assert!(bench_curve.is_on_curve(pts[0]));

        by_batch_w.push(PrimeBatchRow {
            batch_w: bw,
            raw_fmul_per_step: raw_fmul,
            raw_fsqr_per_step: raw_fsqr,
            raw_finv_per_step: raw_finv,
            ops30_per_step: ops30,
            ops80_per_step: ops80,
            ns_per_step,
        });
    }

    let mut bits_keys: Vec<u32> = bits_map.keys().copied().collect();
    bits_keys.sort();
    let mut by_bits = Vec::with_capacity(bits_keys.len());
    let mut xs_ols = Vec::new();
    let mut ys_ols = Vec::new();
    for b in bits_keys {
        let acc = bits_map.remove(&b).unwrap();
        let mean_steps = acc.steps.iter().sum::<f64>() / (acc.steps.len() as f64);
        let mean_floor = acc.floors.iter().sum::<f64>() / (acc.floors.len() as f64);
        let mean_n = curves
            .iter()
            .filter(|c| c.bits == b)
            .map(|c| c.order_n as f64)
            .sum::<f64>()
            / (acc.curves as f64);
        xs_ols.push(mean_n);
        ys_ols.push(mean_steps);
        by_bits.push(PrimeRungRow {
            bits: b,
            curves: acc.curves,
            solves: acc.solves,
            verified: acc.verified,
            step_invariant_pairs: acc.inv_pairs,
            total_pairs: acc.tot_pairs,
            mean_steps,
            floor_neg: mean_floor,
            ratio_over_floor: mean_steps / mean_floor,
        });
    }

    let w16 = &by_batch_w[0];
    let w1024 = by_batch_w.last().unwrap();

    Panel3Result {
        total_curves: curves.len(),
        total_solves,
        total_verified,
        invariant_target_tuples: invariant_tuples,
        total_target_tuples: total_tuples,
        max_step_diff_across_w: max_step_diff,
        ols_steps: ols_log_log(&xs_ols, &ys_ols),
        w16_to_w1024_ops30_speedup: w16.ops30_per_step / w1024.ops30_per_step,
        w16_to_w1024_ops80_speedup: w16.ops80_per_step / w1024.ops80_per_step,
        w16_to_w1024_ns_speedup: w16.ns_per_step / w1024.ns_per_step,
        by_batch_w,
        by_bits,
    }
}
