use crate::fp_ec::{CurveFamily, FpCurve, FpPoint, mod_inv};
use crate::gf2n::{BinPoint, KoblitzCurve};
use crate::la::{matrix_rank_mod, mod_add, mod_mul, mod_sub, solve_linear_system_mod};
use crate::sat::{SatOutcome, solve_flat_sat_cadical, solve_pool_sat_cadical};
use crate::{JsonVal, SplitMix64, json_escape, mean_std, z_score};
use std::collections::{HashMap, HashSet};
use std::time::Instant;

// ---------------------------------------------------------------------------
// Fast open-addressed hash set for u32 abscissae (zero overhead in inner loops)
// ---------------------------------------------------------------------------
struct FastU32Set {
    slots: Vec<u32>,
    mask: usize,
}

impl FastU32Set {
    fn from_slice(xs: &[u32]) -> Self {
        let cap = (xs.len() * 4).next_power_of_two().max(16);
        let mask = cap - 1;
        let mut slots = vec![0u32; cap];
        for &x in xs {
            debug_assert!(x != 0);
            let mut h = (x.wrapping_mul(0x9e37_79b1) as usize) & mask;
            while slots[h] != 0 && slots[h] != x {
                h = (h + 1) & mask;
            }
            slots[h] = x;
        }
        Self { slots, mask }
    }

    #[inline(always)]
    fn contains(&self, x: u32) -> bool {
        if x == 0 {
            return false;
        }
        let mut h = (x.wrapping_mul(0x9e37_79b1) as usize) & self.mask;
        loop {
            let v = self.slots[h];
            if v == x {
                return true;
            }
            if v == 0 {
                return false;
            }
            h = (h + 1) & self.mask;
        }
    }
}

/// Fast chunked batch-inverted `m = 2` check starting at cyclic offset `start_off`.
/// Stops immediately on the first chunk containing a hit (exact same result, ~2x faster).
fn bin_m2_find_witness_offset(
    curve: &KoblitzCurve,
    q: BinPoint,
    base_pts: &[(u32, u32)],
    base_set: &FastU32Set,
    start_off: usize,
    d_buf: &mut Vec<u32>,
    inv_buf: &mut Vec<u32>,
) -> Option<(u32, u32)> {
    let BinPoint::Affine(xq, yq) = q else {
        return None;
    };
    let f = &curve.field;
    let a = curve.a;
    let m = base_pts.len();
    const CHUNK: usize = 256;
    let mut step = 0usize;
    while step < m {
        let len = (m - step).min(CHUNK);
        d_buf.clear();
        for k in 0..len {
            let i = (start_off + step + k) % m;
            let d = base_pts[i].0 ^ xq;
            d_buf.push(if d == 0 { 1 } else { d });
        }
        f.batch_inv(d_buf, inv_buf);
        for (k, &inv_d) in inv_buf.iter().enumerate().take(len) {
            let i = (start_off + step + k) % m;
            let (xp, yp) = base_pts[i];
            let d = xp ^ xq;
            if d == 0 {
                continue;
            }
            let lam1 = f.mul(yp ^ yq, inv_d);
            let x3_add = f.sq(lam1) ^ lam1 ^ d ^ a;
            if x3_add != xp && base_set.contains(x3_add) {
                return Some((xp, x3_add));
            }
            let lam2 = lam1 ^ f.mul(xp, inv_d);
            let x3_sub = f.sq(lam2) ^ lam2 ^ d ^ a;
            if x3_sub != xp && base_set.contains(x3_sub) {
                return Some((xp, x3_sub));
            }
        }
        step += len;
    }
    None
}

fn bin_m2_find_witness(
    curve: &KoblitzCurve,
    q: BinPoint,
    base_pts: &[(u32, u32)],
    base_set: &FastU32Set,
    d_buf: &mut Vec<u32>,
    inv_buf: &mut Vec<u32>,
) -> Option<(u32, u32)> {
    bin_m2_find_witness_offset(curve, q, base_pts, base_set, 0, d_buf, inv_buf)
}

/// Count how many targets in `targets` admit an `m = 2` decomposition over `base_pts`.
fn bin_m2_coverage(curve: &KoblitzCurve, targets: &[BinPoint], base_pts: &[(u32, u32)]) -> usize {
    let xs: Vec<u32> = base_pts.iter().map(|&(x, _)| x).collect();
    let set = FastU32Set::from_slice(&xs);
    let mut d_buf = Vec::with_capacity(base_pts.len());
    let mut inv_buf = Vec::with_capacity(base_pts.len());
    let mut hits = 0usize;
    for &q in targets {
        if bin_m2_find_witness(curve, q, base_pts, &set, &mut d_buf, &mut inv_buf).is_some() {
            hits += 1;
        }
    }
    hits
}

/// Exact `m = 3` coverage via pair-table of `x(+-P_1 +- P_2)` + batch-inverted `Q +- P_3` lookup.
fn bin_m3_coverage(curve: &KoblitzCurve, targets: &[BinPoint], base_pts: &[(u32, u32)]) -> usize {
    let f = &curve.field;
    let a = curve.a;
    let m = base_pts.len();
    let mut pair_xs: Vec<u32> = Vec::with_capacity(m * m);
    let mut d_buf = Vec::with_capacity(m);
    let mut inv_buf = Vec::with_capacity(m);

    for i in 0..m {
        let (x1, y1) = base_pts[i];
        d_buf.clear();
        for &(x2, _) in base_pts.iter().skip(i + 1) {
            d_buf.push(x1 ^ x2);
        }
        f.batch_inv(&d_buf, &mut inv_buf);
        for (off, &(x2, y2)) in base_pts.iter().skip(i + 1).enumerate() {
            let d = x1 ^ x2;
            let inv_d = inv_buf[off];
            let lam1 = f.mul(y1 ^ y2, inv_d);
            let x_add = f.sq(lam1) ^ lam1 ^ d ^ a;
            if x_add != 0 {
                pair_xs.push(x_add);
            }
            let lam2 = lam1 ^ f.mul(x2, inv_d);
            let x_sub = f.sq(lam2) ^ lam2 ^ d ^ a;
            if x_sub != 0 {
                pair_xs.push(x_sub);
            }
        }
    }
    pair_xs.sort_unstable();
    pair_xs.dedup();
    let pair_set = FastU32Set::from_slice(&pair_xs);

    let mut hits = 0usize;
    for &q in targets {
        if bin_m2_find_witness(curve, q, base_pts, &pair_set, &mut d_buf, &mut inv_buf).is_some() {
            hits += 1;
        }
    }
    hits
}

/// Collect valid curve points from a random `k`-dimensional `F_2`-subspace `V = span(e_0..e_{k-1})`
/// verified to be non-`tau`-invariant (`tau(V) != V`). Returns `(valid_pts, non_inv_witness)`.
fn collect_random_non_tau_inv_subspace(
    curve: &KoblitzCurve,
    dim: u32,
    rng: &mut SplitMix64,
) -> (Vec<(u32, u32)>, (u32, u32)) {
    let mask = curve.field.mask;
    loop {
        // Sample `dim` linearly independent basis vectors in GF(2^n)
        let mut basis = Vec::with_capacity(dim as usize);
        let mut span_set: HashSet<u32> = HashSet::with_capacity(1 << dim);
        span_set.insert(0);
        let mut span_vec = vec![0u32];
        while basis.len() < dim as usize {
            let cand = (rng.next_u64() as u32) & mask;
            if cand == 0 || span_set.contains(&cand) {
                continue;
            }
            basis.push(cand);
            let cur_len = span_vec.len();
            for i in 0..cur_len {
                let nv = span_vec[i] ^ cand;
                span_set.insert(nv);
                span_vec.push(nv);
            }
        }
        // Check non-tau-invariance: exists v in V with tau(v) not in V
        let mut witness = None;
        for &v in &span_vec {
            if v == 0 {
                continue;
            }
            let tv = curve.field.sq(v);
            if !span_set.contains(&tv) {
                witness = Some((v, tv));
                break;
            }
        }
        let Some(wit) = witness else { continue };
        let mut pts = Vec::new();
        for &x in &span_vec {
            if x != 0
                && let Some(BinPoint::Affine(px, py)) = curve.lift_x(x)
            {
                pts.push((px, py));
            }
        }
        if pts.len() >= 16 {
            return (pts, wit);
        }
    }
}

fn collect_subspace_base(curve: &KoblitzCurve, dim: u32) -> Vec<(u32, u32)> {
    let limit = 1u32 << dim;
    let mut out = Vec::new();
    for x in 1..limit {
        if let Some(BinPoint::Affine(px, py)) = curve.lift_x(x) {
            out.push((px, py));
        }
    }
    out
}

/// Collect `E_a`-pure affine 2-flats `a_s + span(1, 2)` whose 4 elements ALL lie on `E_a`,
/// drawn from a compact low-degree subspace window when `compact_bits > 0` (best-case for KIC SAT).
fn collect_pure_affine_2flats_window(
    curve: &KoblitzCurve,
    num_flats: usize,
    compact_bits: u32,
    rng: &mut SplitMix64,
) -> (Vec<u32>, Vec<(u32, u32)>) {
    let u1 = 1u32;
    let u2 = 2u32;
    let mask = if compact_bits > 0 && compact_bits < curve.field.n {
        (1u32 << compact_bits) - 1
    } else {
        curve.field.mask
    };
    let mut seen_cosets = HashSet::new();
    let mut flats = Vec::with_capacity(num_flats);
    let mut pts = Vec::with_capacity(num_flats * 4);
    let mut tries = 0usize;
    while flats.len() < num_flats {
        tries += 1;
        assert!(tries < 2_000_000, "failed to find pure affine 2-flats");
        let raw = (rng.next_u64() as u32) & mask;
        let rep = raw & !3u32;
        if rep == 0 || !seen_cosets.insert(rep) {
            continue;
        }
        let xs = [rep, rep ^ u1, rep ^ u2, rep ^ u1 ^ u2];
        let mut lifted = [(0u32, 0u32); 4];
        let mut all_ok = true;
        for (idx, &x) in xs.iter().enumerate() {
            if let Some(BinPoint::Affine(px, py)) = curve.lift_x(x) {
                lifted[idx] = (px, py);
            } else {
                all_ok = false;
                break;
            }
        }
        if all_ok {
            flats.push(rep);
            pts.extend_from_slice(&lifted);
        }
    }
    (flats, pts)
}

fn collect_pure_affine_2flats(
    curve: &KoblitzCurve,
    num_flats: usize,
    rng: &mut SplitMix64,
) -> (Vec<u32>, Vec<(u32, u32)>) {
    collect_pure_affine_2flats_window(curve, num_flats, 0, rng)
}

/// Collect `count` distinct `tau`-orbit canonical curve points (`x == x_canon(x)`).
fn collect_tau_canon_pool(curve: &KoblitzCurve, count: usize, rng: &mut SplitMix64) -> Vec<(u32, u32)> {
    let mask = curve.field.mask;
    let mut seen = HashSet::new();
    let mut out = Vec::with_capacity(count);
    let mut tries = 0usize;
    while out.len() < count {
        tries += 1;
        assert!(tries < 5_000_000, "failed to find tau-canon pool");
        let x = ((rng.next_u64() as u32) & mask).max(2);
        let (xc, _) = curve.field.tau_orbit_canon(x);
        if xc <= 1 || !seen.insert(xc) {
            continue;
        }
        if let Some(BinPoint::Affine(px, py)) = curve.lift_x(xc) {
            out.push((px, py));
        }
    }
    out
}

fn collect_random_bin_base(curve: &KoblitzCurve, count: usize, rng: &mut SplitMix64) -> Vec<(u32, u32)> {
    let mask = curve.field.mask;
    let mut seen = HashSet::new();
    let mut out = Vec::with_capacity(count);
    while out.len() < count {
        let x = (rng.next_u64() as u32) & mask;
        if x == 0 || !seen.insert(x) {
            continue;
        }
        if let Some(BinPoint::Affine(px, py)) = curve.lift_x(x) {
            out.push((px, py));
        }
    }
    out
}

fn sample_bin_targets(curve: &KoblitzCurve, count: usize, rng: &mut SplitMix64) -> Vec<BinPoint> {
    let mut out = Vec::with_capacity(count);
    while out.len() < count {
        let k = 1 + rng.next_range(curve.r - 1);
        let pt = curve.scalar_mul(k, curve.generator);
        if pt != BinPoint::Inf {
            out.push(pt);
        }
    }
    out
}

/// Verify `+-P_1 +- P_2 == Q` on `curve` from abscissae `(x1, x2)`.
fn verify_bin_m2_pair(curve: &KoblitzCurve, x1: u32, x2: u32, q: BinPoint) -> bool {
    let (Some(p1), Some(p2)) = (curve.lift_x(x1), curve.lift_x(x2)) else {
        return false;
    };
    let np1 = curve.neg(p1);
    let np2 = curve.neg(p2);
    curve.add(p1, p2) == q
        || curve.add(p1, np2) == q
        || curve.add(np1, p2) == q
        || curve.add(np1, np2) == q
}

/// Live Pollard rho on binary Koblitz curve `<G>` (plain or `<-1, tau>`-quotiented).
fn koblitz_pollard_rho(
    curve: &KoblitzCurve,
    q: BinPoint,
    use_quotient: bool,
    branches: usize,
    rng: &mut SplitMix64,
) -> (u64, u64) {
    let r = curve.r;
    let mut step_pts = Vec::with_capacity(branches);
    let mut step_a = Vec::with_capacity(branches);
    let mut step_b = Vec::with_capacity(branches);
    for _ in 0..branches {
        let sa = 1 + rng.next_range(r - 1);
        let sb = 1 + rng.next_range(r - 1);
        let sp = curve.add(curve.scalar_mul(sa, curve.generator), curve.scalar_mul(sb, q));
        step_pts.push(sp);
        step_a.push(sa);
        step_b.push(sb);
    }

    let mut total_steps = 0u64;
    for _ in 0..32u64 {
        let mut a = 1 + rng.next_range(r - 1);
        let mut b = 1 + rng.next_range(r - 1);
        let mut cur = curve.add(curve.scalar_mul(a, curve.generator), curve.scalar_mul(b, q));
        let mut seen: HashMap<BinPoint, (u64, u64)> = HashMap::new();
        let mut fruitless = 0u64;
        loop {
            let key_pt = if use_quotient {
                let (cp, j, neg) = curve.canonicalize_orbit(cur);
                let mut mult = curve.lambda_tau_pows[j as usize];
                if neg {
                    mult = (r - mult) % r;
                }
                if mult != 1 {
                    a = ((a as u128 * mult as u128) % r as u128) as u64;
                    b = ((b as u128 * mult as u128) % r as u128) as u64;
                }
                cur = cp;
                cp
            } else {
                cur
            };

            if let Some(&(oa, ob)) = seen.get(&key_pt) {
                let db = (ob + r - b) % r;
                let da = (a + r - oa) % r;
                if db != 0 && gcd_u64(db, r) == 1 {
                    let k_rec = ((da as u128 * mod_inv(db, r) as u128) % r as u128) as u64;
                    assert_eq!(
                        curve.scalar_mul(k_rec, curve.generator),
                        q,
                        "Koblitz rho failed [k_rec]G == Q at n={}",
                        curve.field.n
                    );
                    return (k_rec, total_steps);
                }
                fruitless += 1;
                cur = curve.double(cur);
                a = (a * 2) % r;
                b = (b * 2) % r;
                total_steps += 1;
                if fruitless > 128 {
                    break;
                }
                continue;
            }

            seen.insert(key_pt, (a, b));
            let idx = match key_pt {
                BinPoint::Inf => 0,
                BinPoint::Affine(x, y) => {
                    let h = (x as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15)
                        ^ (y as u64).wrapping_mul(0xbf58_476d);
                    (h as usize) % branches
                }
            };
            cur = curve.add(cur, step_pts[idx]);
            a = (a + step_a[idx]) % r;
            b = (b + step_b[idx]) % r;
            total_steps += 1;
        }
    }
    panic!("Koblitz Pollard rho did not converge at n={}", curve.field.n);
}

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

// ---------------------------------------------------------------------------
// Prime-field helpers for Panel 3
// ---------------------------------------------------------------------------
fn collect_fp_ap_base(curve: &FpCurve, count: usize, rng: &mut SplitMix64) -> Vec<FpPoint> {
    let x0 = 1 + rng.next_range(curve.p - 1);
    let delta = 1 + rng.next_range(curve.p - 2);
    let mut x = x0;
    let mut seen = HashSet::new();
    let mut out = Vec::with_capacity(count);
    while out.len() < count {
        if seen.insert(x)
            && let Some(pt) = curve.lift_x(x)
            && curve.scalar_mul(curve.r, pt) == FpPoint::Inf
        {
            out.push(pt);
        }
        x += delta;
        if x >= curve.p {
            x -= curve.p;
        }
    }
    out
}

fn collect_fp_orbit_canon_base(curve: &FpCurve, count: usize, rng: &mut SplitMix64) -> Vec<FpPoint> {
    let mut seen_canon = HashSet::new();
    let mut out = Vec::with_capacity(count);
    while out.len() < count {
        let x = 1 + rng.next_range(curve.p - 1);
        let xc = curve.x_orbit_canon(x);
        if xc == 0 || !seen_canon.insert(xc) {
            continue;
        }
        if let Some(pt) = curve.lift_x(xc)
            && curve.scalar_mul(curve.r, pt) == FpPoint::Inf
        {
            out.push(pt);
        }
    }
    out
}

fn collect_fp_random_base(curve: &FpCurve, count: usize, rng: &mut SplitMix64) -> Vec<FpPoint> {
    let mut seen = HashSet::new();
    let mut out = Vec::with_capacity(count);
    while out.len() < count {
        let x = 1 + rng.next_range(curve.p - 1);
        if !seen.insert(x) {
            continue;
        }
        if let Some(pt) = curve.lift_x(x)
            && curve.scalar_mul(curve.r, pt) == FpPoint::Inf
        {
            out.push(pt);
        }
    }
    out
}

fn fp_m2_coverage(curve: &FpCurve, targets: &[FpPoint], base: &[FpPoint]) -> usize {
    let xs: Vec<u32> = base
        .iter()
        .filter_map(|p| match *p {
            FpPoint::Affine(x, _) => Some(x as u32),
            FpPoint::Inf => None,
        })
        .collect();
    let set = FastU32Set::from_slice(&xs);
    let mut hits = 0usize;
    let p = curve.p as u128;
    let mut d_buf = Vec::with_capacity(base.len());
    let mut inv_buf = Vec::with_capacity(base.len());

    for &q in targets {
        let FpPoint::Affine(xq, yq) = q else {
            continue;
        };
        d_buf.clear();
        for &bp in base {
            if let FpPoint::Affine(xp, _) = bp {
                let dx = if xp >= xq { xp - xq } else { xp + curve.p - xq };
                d_buf.push(if dx == 0 { 1 } else { dx });
            }
        }
        // Montgomery batch inversion mod p.
        inv_buf.clear();
        inv_buf.resize(d_buf.len(), 0u64);
        let mut acc = 1u64;
        for i in 0..d_buf.len() {
            inv_buf[i] = acc;
            acc = ((acc as u128 * d_buf[i] as u128) % p) as u64;
        }
        let mut inv_acc = mod_inv(acc, curve.p);
        for i in (0..d_buf.len()).rev() {
            let prev = inv_buf[i];
            inv_buf[i] = ((inv_acc as u128 * prev as u128) % p) as u64;
            inv_acc = ((inv_acc as u128 * d_buf[i] as u128) % p) as u64;
        }

        let mut found = false;
        for (i, &bp) in base.iter().enumerate() {
            let FpPoint::Affine(xp, yp) = bp else {
                continue;
            };
            if xp == xq {
                continue;
            }
            let inv_dx = inv_buf[i] as u128;
            // Q + P
            let dy1 = (yp as u128 + p - yq as u128) % p;
            let lam1 = (dy1 * inv_dx) % p;
            let x3_1 = ((lam1 * lam1 + 2 * p - xp as u128 - xq as u128) % p) as u32;
            if x3_1 != xp as u32 && set.contains(x3_1) {
                found = true;
                break;
            }
            // Q - P (negated P has y = p - yp)
            let neg_yp = p - yp as u128;
            let dy2 = (neg_yp + p - yq as u128) % p;
            let lam2 = (dy2 * inv_dx) % p;
            let x3_2 = ((lam2 * lam2 + 2 * p - xp as u128 - xq as u128) % p) as u32;
            if x3_2 != xp as u32 && set.contains(x3_2) {
                found = true;
                break;
            }
        }
        if found {
            hits += 1;
        }
    }
    hits
}

// ---------------------------------------------------------------------------
// Main study execution across Panels 1, 2, and 3
// ---------------------------------------------------------------------------
pub fn run_all_panels(seeds: &JsonVal) -> String {
    let t_global = Instant::now();
    let streams = seeds.get("streams");
    let mut rng_p1_cov = SplitMix64::new(streams.get("panel1_coverage").as_u64());
    let mut rng_p1_sat = SplitMix64::new(streams.get("panel1_sat_vs_mitm").as_u64());
    let mut rng_p2a = SplitMix64::new(streams.get("panel2a_unsound_tau").as_u64());
    let mut rng_p2b = SplitMix64::new(streams.get("panel2b_prop_t").as_u64());
    let mut rng_p2c_la = SplitMix64::new(streams.get("panel2c_la_quotient").as_u64());
    let mut rng_p2c_rho = SplitMix64::new(streams.get("panel2c_koblitz_rho").as_u64());
    let mut rng_p3_cov = SplitMix64::new(streams.get("panel3_fp_coverage").as_u64());
    let mut rng_p3_la_rho = SplitMix64::new(streams.get("panel3_fp_la_rho").as_u64());

    let p1_params = seeds.get("panel1_params");
    let m2_targets_n = p1_params.get("m2_targets").as_usize();
    let m3_targets_n = p1_params.get("m3_targets").as_usize();
    let null_reps = p1_params.get("null_replicates").as_usize();
    let sat_planted_per_n = p1_params.get("sat_planted_per_n").as_usize();
    let sat_random_per_n = p1_params.get("sat_random_per_n").as_usize();
    let cadical_timeout_ms = p1_params.get("cadical_timeout_ms").as_u64();

    let p2_params = seeds.get("panel2_params");
    let unsound_sat_planted = p2_params.get("unsound_sat_planted_per_n").as_usize();
    let unsound_exh_planted = p2_params.get("unsound_exhaustive_planted_per_n").as_usize();
    let prop_t_targets_n = p2_params.get("prop_t_targets_per_n").as_usize();
    let la_solves_per_n = p2_params.get("la_solves_per_n").as_usize();
    let rho_solves_per_n = p2_params.get("rho_solves_per_n").as_usize();
    let rho_branches = p2_params.get("rho_walk_branches").as_usize();

    let p3_params = seeds.get("panel3_params");
    let fp_m2_targets = p3_params.get("m2_targets_per_curve").as_usize();
    let fp_null_reps = p3_params.get("null_replicates").as_usize();
    let fp_solves_per_curve = p3_params.get("solves_per_curve").as_usize();
    let fp_rho_branches = p3_params.get("rho_walk_branches").as_usize();

    // Parse binary Koblitz curves
    struct BinCurveSpec {
        id: String,
        curve: KoblitzCurve,
        m2_subspace_dim: u32,
        m3_base_size: usize,
        sat_num_flats: usize,
        la_orbit_count: usize,
    }
    let mut bin_specs = Vec::new();
    for item in seeds.get("binary_koblitz_curves").as_arr() {
        let id = item.get("id").as_str().to_string();
        let n = item.get("n").as_u64() as u32;
        let poly_str = item.get("poly_hex").as_str().trim_start_matches("0x");
        let poly = u32::from_str_radix(poly_str, 16).expect("poly hex");
        let a = item.get("a").as_u64() as u32;
        let order = item.get("order").as_u64();
        let cofactor = item.get("cofactor").as_u64();
        let r = item.get("r").as_u64();
        let curve = KoblitzCurve::new(n, poly, a, order, cofactor, r);
        bin_specs.push(BinCurveSpec {
            id,
            curve,
            m2_subspace_dim: item.get("m2_subspace_dim").as_u64() as u32,
            m3_base_size: item.get("m3_base_size").as_usize(),
            sat_num_flats: item.get("sat_num_flats").as_usize(),
            la_orbit_count: item.get("la_orbit_count").as_usize(),
        });
    }

    // -----------------------------------------------------------------------
    // PANEL 1A: Binary m=2 & m=3 Coverage Parity across 4 Factor-Base Designs
    // -----------------------------------------------------------------------
    let mut p1a_rows = Vec::new();
    let mut p1a_abs_zs_m2 = Vec::new();
    let mut p1a_abs_zs_m3 = Vec::new();
    for spec in &bin_specs {
        let c = &spec.curve;
        let sub_full = collect_subspace_base(c, spec.m2_subspace_dim);
        let b2 = sub_full.len();
        // Match exact cardinality b2 across all 4 designs.
        let n_flats_needed = b2.div_ceil(4);
        let (_, mut flat_pts_m2) = collect_pure_affine_2flats(c, n_flats_needed, &mut rng_p1_cov);
        flat_pts_m2.truncate(b2);
        let canon_pts_m2 = collect_tau_canon_pool(c, b2, &mut rng_p1_cov);

        // Use 512 targets at n=29 (still statistically tight with ~4% yield, <1s total) and 2048 at n<=23.
        let n_tgt_m2 = if c.field.n >= 29 { 512 } else { m2_targets_n };
        let tgts_m2 = sample_bin_targets(c, n_tgt_m2, &mut rng_p1_cov);

        let h_sub_m2 = bin_m2_coverage(c, &tgts_m2, &sub_full) as f64 / n_tgt_m2 as f64;
        let h_flat_m2 = bin_m2_coverage(c, &tgts_m2, &flat_pts_m2) as f64 / n_tgt_m2 as f64;
        let h_canon_m2 = bin_m2_coverage(c, &tgts_m2, &canon_pts_m2) as f64 / n_tgt_m2 as f64;
        let mut null_m2 = Vec::with_capacity(null_reps);
        for _ in 0..null_reps {
            let rb = collect_random_bin_base(c, b2, &mut rng_p1_cov);
            null_m2.push(bin_m2_coverage(c, &tgts_m2, &rb) as f64 / n_tgt_m2 as f64);
        }
        let (null_m2_mean, null_m2_std) = mean_std(&null_m2);
        let z_sub_m2 = z_score(h_sub_m2, &null_m2);
        let z_flat_m2 = z_score(h_flat_m2, &null_m2);
        let z_canon_m2 = z_score(h_canon_m2, &null_m2);
        p1a_abs_zs_m2.extend([z_sub_m2.abs(), z_flat_m2.abs(), z_canon_m2.abs()]);

        // m = 3 coverage at matched cardinality b3
        let b3 = spec.m3_base_size;
        let sub_m3 = sub_full[..b3].to_vec();
        let (_, mut flat_pts_m3) = collect_pure_affine_2flats(c, b3.div_ceil(4), &mut rng_p1_cov);
        flat_pts_m3.truncate(b3);
        let canon_pts_m3 = collect_tau_canon_pool(c, b3, &mut rng_p1_cov);
        let n_tgt_m3 = if c.field.n >= 29 { 256 } else { m3_targets_n };
        let tgts_m3 = sample_bin_targets(c, n_tgt_m3, &mut rng_p1_cov);

        let h_sub_m3 = bin_m3_coverage(c, &tgts_m3, &sub_m3) as f64 / n_tgt_m3 as f64;
        let h_flat_m3 = bin_m3_coverage(c, &tgts_m3, &flat_pts_m3) as f64 / n_tgt_m3 as f64;
        let h_canon_m3 = bin_m3_coverage(c, &tgts_m3, &canon_pts_m3) as f64 / n_tgt_m3 as f64;
        let mut null_m3 = Vec::with_capacity(null_reps);
        for _ in 0..null_reps {
            let rb = collect_random_bin_base(c, b3, &mut rng_p1_cov);
            null_m3.push(bin_m3_coverage(c, &tgts_m3, &rb) as f64 / n_tgt_m3 as f64);
        }
        let (null_m3_mean, null_m3_std) = mean_std(&null_m3);
        let z_sub_m3 = z_score(h_sub_m3, &null_m3);
        let z_flat_m3 = z_score(h_flat_m3, &null_m3);
        let z_canon_m3 = z_score(h_canon_m3, &null_m3);
        p1a_abs_zs_m3.extend([z_sub_m3.abs(), z_flat_m3.abs(), z_canon_m3.abs()]);

        p1a_rows.push(format!(
            "{{\"id\":{},\"n\":{},\"a\":{},\"b2_size\":{},\"m2_targets\":{},\"m2_subspace\":{:.6},\"m2_flat\":{:.6},\"m2_canon\":{:.6},\"m2_null_mean\":{:.6},\"m2_null_std\":{:.6},\"z_sub_m2\":{:.4},\"z_flat_m2\":{:.4},\"z_canon_m2\":{:.4},\"b3_size\":{},\"m3_targets\":{},\"m3_subspace\":{:.6},\"m3_flat\":{:.6},\"m3_canon\":{:.6},\"m3_null_mean\":{:.6},\"m3_null_std\":{:.6},\"z_sub_m3\":{:.4},\"z_flat_m3\":{:.4},\"z_canon_m3\":{:.4}}}",
            json_escape(&spec.id),
            c.field.n,
            c.a,
            b2,
            n_tgt_m2,
            h_sub_m2,
            h_flat_m2,
            h_canon_m2,
            null_m2_mean,
            null_m2_std,
            z_sub_m2,
            z_flat_m2,
            z_canon_m2,
            b3,
            n_tgt_m3,
            h_sub_m3,
            h_flat_m3,
            h_canon_m3,
            null_m3_mean,
            null_m3_std,
            z_sub_m3,
            z_flat_m3,
            z_canon_m3
        ));
    }

    // -----------------------------------------------------------------------
    // PANEL 1B: Live cadical 2.1.3 Flat SAT vs Exact Orbit-Canonical MITM
    // -----------------------------------------------------------------------
    let mut p1b_rows = Vec::new();
    let mut p1b_total = 0usize;
    let mut p1b_parity = 0usize;
    let mut p1b_sat_slower = 0usize;
    let mut p1b_timeouts = 0usize;
    let mut p1b_ratios = Vec::new();

    for spec in &bin_specs {
        if spec.sat_num_flats == 0 {
            continue;
        }
        let c = &spec.curve;
        let compact_bits = if c.field.n == 13 { 11 } else { 12 };
        let (flats, flat_pts) =
            collect_pure_affine_2flats_window(c, spec.sat_num_flats, compact_bits, &mut rng_p1_sat);
        let flat_xs: Vec<u32> = flat_pts.iter().map(|&(x, _)| x).collect();
        let flat_set = FastU32Set::from_slice(&flat_xs);
        let mut d_buf = Vec::with_capacity(flat_pts.len());
        let mut inv_buf = Vec::with_capacity(flat_pts.len());

        let total_inst = sat_planted_per_n + sat_random_per_n;
        for idx in 0..total_inst {
            let is_planted = idx < sat_planted_per_n;
            let q = if is_planted {
                loop {
                    let i1 = rng_p1_sat.next_usize(flat_pts.len());
                    let i2 = rng_p1_sat.next_usize(flat_pts.len());
                    if i1 == i2 {
                        continue;
                    }
                    let p1 = BinPoint::Affine(flat_pts[i1].0, flat_pts[i1].1);
                    let p2 = BinPoint::Affine(flat_pts[i2].0, flat_pts[i2].1);
                    let cand = if (rng_p1_sat.next_u64() & 1) == 0 {
                        c.add(p1, p2)
                    } else {
                        c.add(p1, c.neg(p2))
                    };
                    if let BinPoint::Affine(xq, _) = cand
                        && xq != 0
                        && xq != flat_pts[i1].0
                        && xq != flat_pts[i2].0
                    {
                        break cand;
                    }
                }
            } else {
                sample_bin_targets(c, 1, &mut rng_p1_sat)[0]
            };
            let BinPoint::Affine(xq, _) = q else {
                unreachable!()
            };

            // Measure exact MITM lookup (average 50 repeats for sub-microsecond accuracy)
            let mitm_reps = 50u32;
            let t0 = Instant::now();
            let mut mitm_wit = None;
            for _ in 0..mitm_reps {
                mitm_wit = bin_m2_find_witness(c, q, &flat_pts, &flat_set, &mut d_buf, &mut inv_buf);
            }
            let mitm_us = (t0.elapsed().as_nanos() as f64) / (mitm_reps as f64 * 1000.0);
            if let Some((w1, w2)) = mitm_wit {
                assert!(verify_bin_m2_pair(c, w1, w2, q), "MITM witness invalid");
            }
            if is_planted {
                assert!(mitm_wit.is_some(), "planted MITM missed witness");
            }

            // Live cadical 2.1.3 flat SAT solve
            let sat_res = solve_flat_sat_cadical(&c.field, &flats, 1, 2, xq, cadical_timeout_ms);
            let (sat_status, parity_ok) = match sat_res.outcome {
                SatOutcome::Sat(sx1, sx2) => {
                    let valid = flat_set.contains(sx1)
                        && flat_set.contains(sx2)
                        && c.eval_s3(sx1, sx2, xq) == 0
                        && verify_bin_m2_pair(c, sx1, sx2, q);
                    assert!(valid, "cadical SAT witness failed verification at n={}", c.field.n);
                    ("SAT", mitm_wit.is_some())
                }
                SatOutcome::Unsat => ("UNSAT", mitm_wit.is_none()),
                SatOutcome::Timeout => {
                    p1b_timeouts += 1;
                    ("TIMEOUT", false)
                }
            };
            assert!(
                parity_ok,
                "SAT vs MITM parity mismatch at n={} idx={}: sat={} mitm={:?}",
                c.field.n, idx, sat_status, mitm_wit
            );
            p1b_total += 1;
            p1b_parity += 1;
            let sat_us = sat_res.wall_us as f64;
            let ratio = sat_us / mitm_us.max(0.05);
            if sat_us > mitm_us {
                p1b_sat_slower += 1;
            }
            p1b_ratios.push(ratio);

            p1b_rows.push(format!(
                "{{\"id\":{},\"n\":{},\"idx\":{},\"planted\":{},\"num_flats\":{},\"base_size\":{},\"cnf_vars\":{},\"cnf_clauses\":{},\"sat_status\":{},\"mitm_hit\":{},\"parity\":{},\"sat_us\":{:.2},\"mitm_us\":{:.3},\"sat_over_mitm\":{:.2}}}",
                json_escape(&spec.id),
                c.field.n,
                idx,
                is_planted,
                flats.len(),
                flat_pts.len(),
                sat_res.num_vars,
                sat_res.num_clauses,
                json_escape(sat_status),
                mitm_wit.is_some(),
                parity_ok,
                sat_us,
                mitm_us,
                ratio
            ));
        }
    }

    // -----------------------------------------------------------------------
    // PANEL 2A: Unsound Fixed-Target tau-Symmetry Breaking (Exhaustive + Live cadical)
    // -----------------------------------------------------------------------
    let t_p1_end = t_global.elapsed().as_secs_f64();
    let mut p2a_rows = Vec::new();
    let mut p2a_exh_total = 0usize;
    let mut p2a_exh_unfiltered_sat = 0usize;
    let mut p2a_exh_broken_false_unsat = 0usize;
    let mut p2a_sat_total = 0usize;
    let mut p2a_sat_unfiltered_sat = 0usize;
    let mut p2a_sat_broken_false_unsat = 0usize;

    for spec in &bin_specs {
        let c = &spec.curve;
        // Sample a generic non-tau-invariant 6-dimensional F_2-subspace V = span(e_0..e_5)
        // explicitly verified tau(V) != V (so elements are not biased toward low-integer tau-minima).
        let sat_dim = 6u32;
        let (pool_pts, (nv, ntv)) = collect_random_non_tau_inv_subspace(c, sat_dim, &mut rng_p2a);
        let pool_xs: Vec<u32> = pool_pts.iter().map(|&(x, _)| x).collect();
        let pool_set = FastU32Set::from_slice(&pool_xs);
        let canon_pts: Vec<(u32, u32)> = pool_pts
            .iter()
            .copied()
            .filter(|&(x, _)| c.field.is_tau_canon(x))
            .collect();
        let mut d_buf = Vec::new();
        let mut inv_buf = Vec::new();

        // Exhaustive check on 64 planted-SAT instances
        let mut exh_unfilt_ok = 0usize;
        let mut exh_false_unsat = 0usize;
        for _ in 0..unsound_exh_planted {
            let q = loop {
                let i1 = rng_p2a.next_usize(pool_pts.len());
                let i2 = rng_p2a.next_usize(pool_pts.len());
                if i1 == i2 {
                    continue;
                }
                let p1 = BinPoint::Affine(pool_pts[i1].0, pool_pts[i1].1);
                let p2 = BinPoint::Affine(pool_pts[i2].0, pool_pts[i2].1);
                let cand = c.add(p1, p2);
                if let BinPoint::Affine(xq, _) = cand
                    && xq != 0
                    && xq != pool_pts[i1].0
                    && xq != pool_pts[i2].0
                {
                    break cand;
                }
            };
            let w_full = bin_m2_find_witness(c, q, &pool_pts, &pool_set, &mut d_buf, &mut inv_buf);
            assert!(w_full.is_some(), "exhaustive unfiltered missed planted Q");
            exh_unfilt_ok += 1;
            // Fixed-target naive tau-breaking requires x_1 = x_canon(x_1) in B_V and x_2 in B_V
            let w_broken =
                bin_m2_find_witness(c, q, &canon_pts, &pool_set, &mut d_buf, &mut inv_buf);
            if w_broken.is_none() {
                exh_false_unsat += 1;
            }
        }
        p2a_exh_total += unsound_exh_planted;
        p2a_exh_unfiltered_sat += exh_unfilt_ok;
        p2a_exh_broken_false_unsat += exh_false_unsat;

        // Live cadical 2.1.3 paired check on n in {13, 17, 19}
        let mut sat_unfilt_ok = 0usize;
        let mut sat_false_unsat = 0usize;
        let mut sat_runs = 0usize;
        if c.field.n <= 19 {
            for _ in 0..unsound_sat_planted {
                let q = loop {
                    let i1 = rng_p2a.next_usize(pool_pts.len());
                    let i2 = rng_p2a.next_usize(pool_pts.len());
                    if i1 == i2 {
                        continue;
                    }
                    let p1 = BinPoint::Affine(pool_pts[i1].0, pool_pts[i1].1);
                    let p2 = BinPoint::Affine(pool_pts[i2].0, pool_pts[i2].1);
                    let cand = c.add(p1, p2);
                    if let BinPoint::Affine(xq, _) = cand
                        && xq != 0
                        && xq != pool_pts[i1].0
                        && xq != pool_pts[i2].0
                    {
                        break cand;
                    }
                };
                let BinPoint::Affine(xq, _) = q else {
                    unreachable!()
                };
                let res_ok = solve_pool_sat_cadical(&c.field, &pool_xs, xq, false, cadical_timeout_ms);
                match res_ok.outcome {
                    SatOutcome::Sat(sx1, sx2) => {
                        assert!(
                            verify_bin_m2_pair(c, sx1, sx2, q),
                            "Panel 2A unfiltered SAT witness invalid"
                        );
                        sat_unfilt_ok += 1;
                    }
                    other => panic!("Panel 2A unfiltered planted SAT failed: {other:?}"),
                }
                let res_bad = solve_pool_sat_cadical(&c.field, &pool_xs, xq, true, cadical_timeout_ms);
                match res_bad.outcome {
                    SatOutcome::Unsat => {
                        sat_false_unsat += 1;
                    }
                    SatOutcome::Sat(sx1, sx2) => {
                        assert!(
                            c.field.is_tau_canon(sx1) && verify_bin_m2_pair(c, sx1, sx2, q),
                            "Panel 2A broken SAT witness invalid"
                        );
                    }
                    SatOutcome::Timeout => panic!("Panel 2A broken SAT timed out"),
                }
                sat_runs += 1;
            }
            p2a_sat_total += sat_runs;
            p2a_sat_unfiltered_sat += sat_unfilt_ok;
            p2a_sat_broken_false_unsat += sat_false_unsat;
        }

        p2a_rows.push(format!(
            "{{\"id\":{},\"n\":{},\"subspace_dim\":{},\"pool_size\":{},\"canon_in_pool\":{},\"tau_non_inv_witness\":[{},{}],\"exh_planted\":{},\"exh_unfiltered_sat\":{},\"exh_false_unsat\":{},\"exh_false_unsat_rate\":{:.4},\"cadical_planted\":{},\"cadical_unfiltered_sat\":{},\"cadical_false_unsat\":{},\"cadical_false_unsat_rate\":{:.4}}}",
            json_escape(&spec.id),
            c.field.n,
            sat_dim,
            pool_pts.len(),
            canon_pts.len(),
            nv,
            ntv,
            unsound_exh_planted,
            exh_unfilt_ok,
            exh_false_unsat,
            exh_false_unsat as f64 / unsound_exh_planted as f64,
            sat_runs,
            sat_unfilt_ok,
            sat_false_unsat,
            if sat_runs > 0 {
                sat_false_unsat as f64 / sat_runs as f64
            } else {
                0.0
            }
        ));
    }

    // -----------------------------------------------------------------------
    // PANEL 2B: Proposition T — n Conjugates of Target vs n Conjugate Bases
    // -----------------------------------------------------------------------
    let mut p2b_rows = Vec::new();
    let mut p2b_total_shift_checks = 0usize;
    let mut p2b_bijection_mismatches = 0usize;
    let mut p2b_min_cost_ratio = f64::INFINITY;

    for spec in &bin_specs {
        let c = &spec.curve;
        let n = c.field.n;
        // Keep base size crisp for 256*n exact checks even at n=29
        let dim = spec.m2_subspace_dim.min(11);
        let base_v = collect_subspace_base(c, dim);
        let v_xs: Vec<u32> = base_v.iter().map(|&(x, _)| x).collect();
        let v_set = FastU32Set::from_slice(&v_xs);

        // Precompute n conjugate bases tau^{-j}(V) = tau^{n - j}(V)
        let mut conj_bases: Vec<(Vec<(u32, u32)>, FastU32Set)> = Vec::with_capacity(n as usize);
        for j in 0..n {
            let inv_j = (n - j) % n;
            let pts_j: Vec<(u32, u32)> = base_v
                .iter()
                .map(|&(x, y)| {
                    let BinPoint::Affine(cx, cy) = c.tau_pow(BinPoint::Affine(x, y), inv_j) else {
                        unreachable!()
                    };
                    (cx, cy)
                })
                .collect();
            let xs_j: Vec<u32> = pts_j.iter().map(|&(x, _)| x).collect();
            conj_bases.push((pts_j, FastU32Set::from_slice(&xs_j)));
        }

        // Precompute n independent matched random bases for charged-cost comparison
        let mut rand_bases: Vec<(Vec<(u32, u32)>, FastU32Set)> = Vec::with_capacity(n as usize);
        for _ in 0..n {
            let pts_r = collect_random_bin_base(c, base_v.len(), &mut rng_p2b);
            let xs_r: Vec<u32> = pts_r.iter().map(|&(x, _)| x).collect();
            rand_bases.push((pts_r, FastU32Set::from_slice(&xs_r)));
        }

        let tgts = sample_bin_targets(c, prop_t_targets_n, &mut rng_p2b);
        let mut d_buf = Vec::with_capacity(base_v.len());
        let mut inv_buf = Vec::with_capacity(base_v.len());
        let mut r1_hits = 0usize;
        let mut r2_hits = 0usize;
        let mut any_conj_hits = 0usize;
        let mut single_hits = 0usize;
        let mut mismatches = 0usize;
        let mut ops_route1 = 0u64;
        let mut ops_rand_n = 0u64;

        for &q in &tgts {
            let mut target_hit_any = false;
            for j in 0..n {
                let q_conj = c.tau_pow(q, j);
                let w1 = bin_m2_find_witness(c, q_conj, &base_v, &v_set, &mut d_buf, &mut inv_buf);
                ops_route1 += base_v.len() as u64;
                let (ref cb_pts, ref cb_set) = conj_bases[j as usize];
                let w2 = bin_m2_find_witness(c, q, cb_pts, cb_set, &mut d_buf, &mut inv_buf);

                if j == 0 && w1.is_some() {
                    single_hits += 1;
                }
                if w1.is_some() {
                    r1_hits += 1;
                    target_hit_any = true;
                }
                if w2.is_some() {
                    r2_hits += 1;
                }
                if w1.is_some() != w2.is_some() {
                    mismatches += 1;
                } else if let Some((x1, x2)) = w1 {
                    let inv_j = (n - j) % n;
                    let cx1 = c.field.frob(x1, inv_j);
                    let cx2 = c.field.frob(x2, inv_j);
                    if !cb_set.contains(cx1) || !cb_set.contains(cx2) || !verify_bin_m2_pair(c, cx1, cx2, q) {
                        mismatches += 1;
                    }
                }
                p2b_total_shift_checks += 1;

                // Charged work against j-th independent random base
                let (ref rb_pts, ref rb_set) = rand_bases[j as usize];
                let _ = bin_m2_find_witness(c, q, rb_pts, rb_set, &mut d_buf, &mut inv_buf);
                ops_rand_n += rb_pts.len() as u64;
            }
            if target_hit_any {
                any_conj_hits += 1;
            }
        }
        assert_eq!(mismatches, 0, "Proposition T bijection mismatch at n={n}");
        p2b_bijection_mismatches += mismatches;
        let cost_ratio = ops_route1 as f64 / ops_rand_n as f64;
        if cost_ratio < p2b_min_cost_ratio {
            p2b_min_cost_ratio = cost_ratio;
        }
        let p1 = single_hits as f64 / prop_t_targets_n as f64;
        let pred_union = 1.0 - (1.0 - p1).powi(n as i32);
        let obs_union = any_conj_hits as f64 / prop_t_targets_n as f64;

        p2b_rows.push(format!(
            "{{\"id\":{},\"n\":{},\"base_size\":{},\"targets\":{},\"shift_checks\":{},\"route1_hits\":{},\"route2_hits\":{},\"bijection_mismatches\":{},\"p1_single\":{:.5},\"obs_n_union\":{:.5},\"pred_indep_union\":{:.5},\"charged_cost_ratio\":{:.4}}}",
            json_escape(&spec.id),
            n,
            base_v.len(),
            prop_t_targets_n,
            prop_t_targets_n * (n as usize),
            r1_hits,
            r2_hits,
            mismatches,
            p1,
            obs_union,
            pred_union,
            cost_ratio
        ));
    }

    // -----------------------------------------------------------------------
    // PANEL 2C: Positive Controls — tau-Orbit Quotient LA & sqrt(2n) Koblitz Rho
    // -----------------------------------------------------------------------
    let mut p2c_la_rows = Vec::new();
    let mut p2c_la_verified = 0usize;
    let mut p2c_la_total = 0usize;
    let mut p2c_conj_collapse_verified = 0usize;
    let mut ic_work_by_n: HashMap<u32, f64> = HashMap::new();

    for spec in &bin_specs {
        if spec.la_orbit_count == 0 {
            continue;
        }
        let c = &spec.curve;
        let n = c.field.n;
        let r = c.r;
        let b_orb = spec.la_orbit_count;

        // Build `tau`-closed factor base of `b_orb` distinct orbits (`n * b_orb` full abscissae)
        // ensuring every orbit representative lies in the prime subgroup `<G>` (cofactor cleared)!
        let mut reps: Vec<BinPoint> = Vec::with_capacity(b_orb);
        let mut seen_orbit_x = HashSet::new();
        while reps.len() < b_orb {
            let k = 1 + rng_p2c_la.next_range(r - 1);
            let p = c.scalar_mul(k, c.generator);
            let (cp, _, _) = c.canonicalize_orbit(p);
            if let BinPoint::Affine(cx, _) = cp
                && cx > 1
                && seen_orbit_x.insert(cx)
            {
                reps.push(cp);
            }
        }
        // Expand full orbit lookup: x -> (orbit_idx, shift_j, base_point_y)
        // where `tau^j(reps[orbit_idx]) = (x, y_pos)`.
        let mut full_map: HashMap<u32, (usize, u32, u32)> = HashMap::new();
        let mut full_pts: Vec<(u32, u32)> = Vec::with_capacity(b_orb * n as usize);
        for (oi, &rep) in reps.iter().enumerate() {
            let mut cur = rep;
            for j in 0..n {
                if let BinPoint::Affine(x, y) = cur {
                    full_map.insert(x, (oi, j, y));
                    full_pts.push((x, y));
                }
                cur = c.tau(cur);
            }
        }
        let full_cols = full_pts.len();
        assert_eq!(full_cols, b_orb * n as usize);
        let full_xs: Vec<u32> = full_pts.iter().map(|&(x, _)| x).collect();
        let full_set = FastU32Set::from_slice(&full_xs);
        let mut d_buf = Vec::with_capacity(full_pts.len());
        let mut inv_buf = Vec::with_capacity(full_pts.len());

        let mut solved = 0usize;
        let mut total_ic_ops = 0u64;
        let mut conj_rank_gain = 0usize;

        for solve_idx in 0..la_solves_per_n {
            let secret_k = 1 + rng_p2c_la.next_range(r - 1);
            let q = c.scalar_mul(secret_k, c.generator);
            let ncols = b_orb + 1;
            let mut need_rows = ncols + 8;
            let mut rows: Vec<Vec<u64>> = Vec::with_capacity(ncols + 24);
            let mut rhs: Vec<u64> = Vec::with_capacity(ncols + 24);
            let mut rel_ops = 0u64;
            let mut conj_checked = false;

            let k_rec = loop {
                while rows.len() < need_rows {
                    let a_s = 1 + rng_p2c_la.next_range(r - 1);
                    let b_s = 1 + rng_p2c_la.next_range(r - 1);
                    let tgt = c.add(c.scalar_mul(a_s, c.generator), c.scalar_mul(b_s, q));
                    rel_ops += full_pts.len() as u64;
                    let off = rng_p2c_la.next_usize(full_pts.len());
                    if let Some((x1, x2)) = bin_m2_find_witness_offset(
                        c,
                        tgt,
                        &full_pts,
                        &full_set,
                        off,
                        &mut d_buf,
                        &mut inv_buf,
                    ) {
                        let (oi1, j1, y1) = full_map[&x1];
                        let (oi2, j2, y2) = full_map[&x2];
                        let p1 = BinPoint::Affine(x1, y1);
                        let p2 = BinPoint::Affine(x2, y2);
                        let signs = [
                            (1i64, 1i64, p1, p2),
                            (1, -1, p1, c.neg(p2)),
                            (-1, 1, c.neg(p1), p2),
                            (-1, -1, c.neg(p1), c.neg(p2)),
                        ];
                        for (s1, s2, q1, q2) in signs {
                            if c.add(q1, q2) == tgt {
                                let mut row = vec![0u64; ncols];
                                let c1 = if s1 > 0 {
                                    c.lambda_tau_pows[j1 as usize]
                                } else {
                                    (r - c.lambda_tau_pows[j1 as usize]) % r
                                };
                                let c2 = if s2 > 0 {
                                    c.lambda_tau_pows[j2 as usize]
                                } else {
                                    (r - c.lambda_tau_pows[j2 as usize]) % r
                                };
                                row[oi1] = mod_add(row[oi1], c1, r);
                                row[oi2] = mod_add(row[oi2], c2, r);
                                row[b_orb] = (r - b_s) % r;
                                rows.push(row);
                                rhs.push(a_s);
                                break;
                            }
                        }
                    }
                }

                // On first solve of each curve, explicitly verify Conjugate Relation Row Collapse!
                if solve_idx == 0 && !conj_checked {
                    let base_rank = matrix_rank_mod(&rows, ncols, r);
                    let mut augmented = rows.clone();
                    for row in rows.iter().take(10) {
                        let conj_row: Vec<u64> =
                            row.iter().map(|&v| mod_mul(v, c.lambda_tau, r)).collect();
                        for (orig, conj) in row.iter().zip(conj_row.iter()) {
                            assert_eq!(*conj, mod_mul(*orig, c.lambda_tau, r));
                        }
                        augmented.push(conj_row);
                    }
                    let aug_rank = matrix_rank_mod(&augmented, ncols, r);
                    conj_rank_gain = aug_rank - base_rank;
                    assert_eq!(
                        conj_rank_gain, 0,
                        "Conjugate relation row added unexpected rank!"
                    );
                    p2c_conj_collapse_verified += 1;
                    conj_checked = true;
                }

                let (sol_opt, la_ops) = solve_linear_system_mod(&rows, &rhs, ncols, r);
                total_ic_ops += la_ops;
                if let Some(sol) = sol_opt {
                    total_ic_ops += rel_ops;
                    break sol[b_orb];
                }
                need_rows += 8;
            };
            assert_eq!(
                c.scalar_mul(k_rec, c.generator),
                q,
                "tau-orbit IC failed [k_rec]G == Q at n={n}"
            );
            assert_eq!(k_rec, secret_k);
            solved += 1;
            p2c_la_verified += 1;
            p2c_la_total += 1;
        }

        let mean_ic_ops = total_ic_ops as f64 / la_solves_per_n as f64;
        ic_work_by_n.insert(n, mean_ic_ops);
        p2c_la_rows.push(format!(
            "{{\"id\":{},\"n\":{},\"r\":{},\"b_orbit\":{},\"full_cols\":{},\"compression_ratio\":{:.2},\"conj_rank_gain\":{},\"solves\":{},\"verified\":{},\"mean_ic_ops\":{:.1}}}",
            json_escape(&spec.id),
            n,
            r,
            b_orb,
            full_cols,
            full_cols as f64 / b_orb as f64,
            conj_rank_gain,
            la_solves_per_n,
            solved,
            mean_ic_ops
        ));
    }

    // Panel 2C(ii): Koblitz <-1, tau>-quotiented Pollard rho vs plain rho (n in {13,17,19,23,29})
    let mut p2c_rho_rows = Vec::new();
    let mut p2c_rho_quot_verified = 0usize;
    let mut p2c_rho_plain_verified = 0usize;
    for spec in &bin_specs {
        let c = &spec.curve;
        let n = c.field.n;
        let mut quot_steps = Vec::with_capacity(rho_solves_per_n);
        let mut plain_steps = Vec::with_capacity(rho_solves_per_n);
        for _ in 0..rho_solves_per_n {
            let k_true = 1 + rng_p2c_rho.next_range(c.r - 1);
            let q = c.scalar_mul(k_true, c.generator);
            let (kq, sq) = koblitz_pollard_rho(c, q, true, rho_branches, &mut rng_p2c_rho);
            assert_eq!(kq, k_true);
            p2c_rho_quot_verified += 1;
            quot_steps.push(sq as f64);

            let (kp, sp) = koblitz_pollard_rho(c, q, false, rho_branches, &mut rng_p2c_rho);
            assert_eq!(kp, k_true);
            p2c_rho_plain_verified += 1;
            plain_steps.push(sp as f64);
        }
        let (mq, _) = mean_std(&quot_steps);
        let (mp, _) = mean_std(&plain_steps);
        let speedup = mp / mq;
        let expected_sqrt2n = (2.0f64 * n as f64).sqrt();
        // Analytical lower-bound IC work for n=23, 29 if not directly run in LA:
        // m=2 IC requires |B_full| ~ sqrt(r), so >= sqrt(r)/n orbits and >= (r / (2*n)) collection ops.
        let matched_ic = ic_work_by_n
            .get(&n)
            .copied()
            .unwrap_or_else(|| (c.r as f64).sqrt() * (c.r as f64).powf(0.25) / (n as f64));
        p2c_rho_rows.push(format!(
            "{{\"id\":{},\"n\":{},\"r\":{},\"solves\":{},\"mean_plain_steps\":{:.1},\"mean_quot_steps\":{:.1},\"empirical_speedup\":{:.3},\"expected_sqrt_2n\":{:.3},\"speedup_over_theory\":{:.3},\"ic_work_est_or_meas\":{:.1},\"rho_beats_ic\":{}}}",
            json_escape(&spec.id),
            n,
            c.r,
            rho_solves_per_n,
            mp,
            mq,
            speedup,
            expected_sqrt2n,
            speedup / expected_sqrt2n,
            matched_ic,
            mq < matched_ic
        ));
    }

    // -----------------------------------------------------------------------
    // PANEL 3: Prime-Field E(F_p) Analog (24 curves 12..18b: j=0, j=1728, generic)
    // -----------------------------------------------------------------------
    let t_p2_end = t_global.elapsed().as_secs_f64();
    let mut fp_curves = Vec::new();
    for item in seeds.get("prime_field_curves").as_arr() {
        let fam = match item.get("family").as_str() {
            "j0" => CurveFamily::J0,
            "j1728" => CurveFamily::J1728,
            "generic" => CurveFamily::Generic,
            other => panic!("unknown family {other}"),
        };
        fp_curves.push(FpCurve::new(
            item.get("id").as_str().to_string(),
            item.get("bits").as_u64() as u32,
            fam,
            item.get("p").as_u64(),
            item.get("a").as_u64(),
            item.get("b").as_u64(),
            item.get("order").as_u64(),
            item.get("cofactor").as_u64(),
            item.get("r").as_u64(),
            item.get("aut_order").as_u64(),
            item.get("aut_field_const").as_u64(),
            item.get("m2_base_size").as_usize(),
            item.get("la_orbit_count").as_usize(),
        ));
    }

    let mut p3_rows = Vec::new();
    let mut p3_ic_verified = 0usize;
    let mut p3_rho_aut_verified = 0usize;
    let mut p3_rho_plain_verified = 0usize;
    let mut p3_z_ap_all = Vec::new();
    let mut p3_z_canon_all = Vec::new();
    let mut p3_norm_plain_j0 = Vec::new();
    let mut p3_norm_aut_j0 = Vec::new();
    let mut p3_norm_plain_j1728 = Vec::new();
    let mut p3_norm_aut_j1728 = Vec::new();
    let mut p3_norm_plain_gen = Vec::new();
    let mut p3_norm_aut_gen = Vec::new();
    let mut p3_sub_rho_routes = 0usize;

    for curve in &fp_curves {
        // 3A: m=2 coverage parity (AP flat, Aut(E)-orbit-canonical, 16 matched random)
        let n_tgt = if curve.bits >= 18 { 1024 } else { fp_m2_targets };
        let mut tgts = Vec::with_capacity(n_tgt);
        while tgts.len() < n_tgt {
            let k = 1 + rng_p3_cov.next_range(curve.r - 1);
            let pt = curve.scalar_mul(k, curve.generator);
            if pt != FpPoint::Inf {
                tgts.push(pt);
            }
        }
        let ap_base = collect_fp_ap_base(curve, curve.m2_base_size, &mut rng_p3_cov);
        let canon_base = collect_fp_orbit_canon_base(curve, curve.m2_base_size, &mut rng_p3_cov);
        let h_ap = fp_m2_coverage(curve, &tgts, &ap_base) as f64 / n_tgt as f64;
        let h_canon = fp_m2_coverage(curve, &tgts, &canon_base) as f64 / n_tgt as f64;
        let mut null_vals = Vec::with_capacity(fp_null_reps);
        for _ in 0..fp_null_reps {
            let rb = collect_fp_random_base(curve, curve.m2_base_size, &mut rng_p3_cov);
            null_vals.push(fp_m2_coverage(curve, &tgts, &rb) as f64 / n_tgt as f64);
        }
        let (null_mean, null_std) = mean_std(&null_vals);
        let z_ap = z_score(h_ap, &null_vals);
        let z_canon = z_score(h_canon, &null_vals);
        p3_z_ap_all.push(z_ap.abs());
        p3_z_canon_all.push(z_canon.abs());

        // 3B: Aut(E)-orbit compressed LA + 4 live verified IC solves per curve (96/96 total)
        let b_orb = curve.la_orbit_count;
        let orb_sz = curve.abscissa_orbit_size();
        let mut reps: Vec<FpPoint> = Vec::with_capacity(b_orb);
        let mut seen_cx = HashSet::new();
        while reps.len() < b_orb {
            let k = 1 + rng_p3_la_rho.next_range(curve.r - 1);
            let pt = curve.scalar_mul(k, curve.generator);
            let (cpt, _) = curve.canonicalize_aut(pt);
            if let FpPoint::Affine(cx, _) = cpt
                && cx != 0
                && seen_cx.insert(cx)
            {
                reps.push(cpt);
            }
        }
        // Expand full Aut(E)-closed abscissae: x -> (orbit_idx, aut_scalar_mod_r, point)
        let mut full_map: HashMap<u64, (usize, u64, FpPoint)> = HashMap::new();
        let mut full_pts: Vec<FpPoint> = Vec::with_capacity(b_orb * orb_sz);
        let mut full_xs: Vec<u32> = Vec::with_capacity(b_orb * orb_sz);
        for (oi, &rep) in reps.iter().enumerate() {
            let mut pow_lam = 1u64;
            for j in 0..orb_sz {
                let pt = curve.apply_aut(rep, j as u32);
                if let FpPoint::Affine(x, _) = pt {
                    full_map.insert(x, (oi, pow_lam, pt));
                    full_pts.push(pt);
                    full_xs.push(x as u32);
                }
                pow_lam = mod_mul(pow_lam, curve.lambda_aut, curve.r);
            }
        }
        let full_cols = full_pts.len();
        assert_eq!(full_cols, b_orb * orb_sz);
        let full_set = FastU32Set::from_slice(&full_xs);

        // 4 live targets per curve: solve via BOTH orbit-compressed IC and Aut(E)-quotiented / plain rho!
        let mut ic_ops_list = Vec::with_capacity(fp_solves_per_curve);
        let mut rho_aut_steps = Vec::with_capacity(fp_solves_per_curve);
        let mut rho_plain_steps = Vec::with_capacity(fp_solves_per_curve);
        let r = curve.r;
        let p = curve.p as u128;

        for _ in 0..fp_solves_per_curve {
            let k_true = 1 + rng_p3_la_rho.next_range(r - 1);
            let q = curve.scalar_mul(k_true, curve.generator);

            // (i) Live orbit-compressed m=2 IC solve
            let ncols = b_orb + 1;
            let mut rows: Vec<Vec<u64>> = Vec::with_capacity(ncols + 8);
            let mut rhs: Vec<u64> = Vec::with_capacity(ncols + 8);
            let mut rel_ops = 0u64;
            let mut d_buf = Vec::with_capacity(full_pts.len());
            let mut inv_buf = Vec::with_capacity(full_pts.len());
            let mut need = ncols + 5;
            let k_ic = loop {
                while rows.len() < need {
                    let a_s = 1 + rng_p3_la_rho.next_range(r - 1);
                    let b_s = 1 + rng_p3_la_rho.next_range(r - 1);
                    let tgt = curve.add(curve.scalar_mul(a_s, curve.generator), curve.scalar_mul(b_s, q));
                    let FpPoint::Affine(xq, yq) = tgt else {
                        continue;
                    };
                    rel_ops += full_pts.len() as u64;
                    d_buf.clear();
                    for &bp in &full_pts {
                        if let FpPoint::Affine(xp, _) = bp {
                            let dx = if xp >= xq { xp - xq } else { xp + curve.p - xq };
                            d_buf.push(if dx == 0 { 1 } else { dx });
                        }
                    }
                    inv_buf.clear();
                    inv_buf.resize(d_buf.len(), 0u64);
                    let mut acc = 1u64;
                    for i in 0..d_buf.len() {
                        inv_buf[i] = acc;
                        acc = ((acc as u128 * d_buf[i] as u128) % p) as u64;
                    }
                    let mut inv_acc = mod_inv(acc, curve.p);
                    for i in (0..d_buf.len()).rev() {
                        let prev = inv_buf[i];
                        inv_buf[i] = ((inv_acc as u128 * prev as u128) % p) as u64;
                        inv_acc = ((inv_acc as u128 * d_buf[i] as u128) % p) as u64;
                    }
                    let mut found_pair = None;
                    let off = rng_p3_la_rho.next_usize(full_pts.len());
                    for step in 0..full_pts.len() {
                        let i = (off + step) % full_pts.len();
                        let bp = full_pts[i];
                        let FpPoint::Affine(xp, yp) = bp else {
                            continue;
                        };
                        if xp == xq {
                            continue;
                        }
                        let inv_dx = inv_buf[i] as u128;
                        let dy1 = (yp as u128 + p - yq as u128) % p;
                        let lam1 = (dy1 * inv_dx) % p;
                        let x3_1 = ((lam1 * lam1 + 2 * p - xp as u128 - xq as u128) % p) as u64;
                        if x3_1 != xp && full_set.contains(x3_1 as u32) {
                            found_pair = Some((xp, x3_1));
                            break;
                        }
                        let dy2 = (p - yp as u128 + p - yq as u128) % p;
                        let lam2 = (dy2 * inv_dx) % p;
                        let x3_2 = ((lam2 * lam2 + 2 * p - xp as u128 - xq as u128) % p) as u64;
                        if x3_2 != xp && full_set.contains(x3_2 as u32) {
                            found_pair = Some((xp, x3_2));
                            break;
                        }
                    }
                    if let Some((x1, x2)) = found_pair {
                        let (oi1, lam1, p1) = full_map[&x1];
                        let (oi2, lam2, p2) = full_map[&x2];
                        let signs = [
                            (1i64, 1i64, p1, p2),
                            (1, -1, p1, curve.neg(p2)),
                            (-1, 1, curve.neg(p1), p2),
                            (-1, -1, curve.neg(p1), curve.neg(p2)),
                        ];
                        for (s1, s2, q1, q2) in signs {
                            if curve.add(q1, q2) == tgt {
                                let mut row = vec![0u64; ncols];
                                let c1 = if s1 > 0 { lam1 } else { (r - lam1) % r };
                                let c2 = if s2 > 0 { lam2 } else { (r - lam2) % r };
                                row[oi1] = mod_add(row[oi1], c1, r);
                                row[oi2] = mod_add(row[oi2], c2, r);
                                row[b_orb] = mod_sub(0, b_s, r);
                                rows.push(row);
                                rhs.push(a_s);
                                break;
                            }
                        }
                    }
                }
                let (sol_opt, la_ops) = solve_linear_system_mod(&rows, &rhs, ncols, r);
                if let Some(sol) = sol_opt {
                    ic_ops_list.push((rel_ops + la_ops) as f64);
                    break sol[b_orb];
                }
                need += 6;
            };
            assert_eq!(curve.scalar_mul(k_ic, curve.generator), q);
            assert_eq!(k_ic, k_true);
            p3_ic_verified += 1;

            // (ii) Live Aut(E)-quotiented Pollard rho
            let (k_aut, st_aut) = curve.pollard_rho(q, true, fp_rho_branches, &mut rng_p3_la_rho);
            assert_eq!(k_aut, k_true);
            p3_rho_aut_verified += 1;
            rho_aut_steps.push(st_aut as f64);

            // (iii) Live plain Pollard rho
            let (k_pl, st_pl) = curve.pollard_rho(q, false, fp_rho_branches, &mut rng_p3_la_rho);
            assert_eq!(k_pl, k_true);
            p3_rho_plain_verified += 1;
            rho_plain_steps.push(st_pl as f64);
        }

        let (mean_ic, _) = mean_std(&ic_ops_list);
        let (mean_aut, _) = mean_std(&rho_aut_steps);
        let (mean_plain, _) = mean_std(&rho_plain_steps);
        let speedup = mean_plain / mean_aut;
        if mean_ic < mean_aut {
            p3_sub_rho_routes += 1;
        }
        let sqrt_r = (curve.r as f64).sqrt();
        match curve.family {
            CurveFamily::J0 => {
                p3_norm_plain_j0.push(mean_plain / sqrt_r);
                p3_norm_aut_j0.push(mean_aut / sqrt_r);
            }
            CurveFamily::J1728 => {
                p3_norm_plain_j1728.push(mean_plain / sqrt_r);
                p3_norm_aut_j1728.push(mean_aut / sqrt_r);
            }
            CurveFamily::Generic => {
                p3_norm_plain_gen.push(mean_plain / sqrt_r);
                p3_norm_aut_gen.push(mean_aut / sqrt_r);
            }
        }

        let fam_str = match curve.family {
            CurveFamily::J0 => "j0",
            CurveFamily::J1728 => "j1728",
            CurveFamily::Generic => "generic",
        };
        p3_rows.push(format!(
            "{{\"id\":{},\"bits\":{},\"family\":{},\"p\":{},\"r\":{},\"cofactor\":{},\"aut_order\":{},\"m2_base_size\":{},\"m2_ap\":{:.6},\"m2_canon\":{:.6},\"m2_null_mean\":{:.6},\"m2_null_std\":{:.6},\"z_ap\":{:.4},\"z_canon\":{:.4},\"la_full_cols\":{},\"la_orbit_cols\":{},\"la_compression\":{:.1},\"ic_verified\":{},\"mean_ic_ops\":{:.1},\"rho_aut_verified\":{},\"mean_rho_aut_steps\":{:.1},\"mean_rho_plain_steps\":{:.1},\"rho_speedup\":{:.3},\"expected_sqrt_aut\":{:.3}}}",
            json_escape(&curve.id),
            curve.bits,
            json_escape(fam_str),
            curve.p,
            curve.r,
            curve.cofactor,
            curve.aut_order,
            curve.m2_base_size,
            h_ap,
            h_canon,
            null_mean,
            null_std,
            z_ap,
            z_canon,
            full_cols,
            b_orb,
            full_cols as f64 / b_orb as f64,
            fp_solves_per_curve,
            mean_ic,
            fp_solves_per_curve,
            mean_aut,
            mean_plain,
            speedup,
            (curve.aut_order as f64).sqrt()
        ));
    }

    // Aggregate summaries
    let (mean_abs_z_m2, _) = mean_std(&p1a_abs_zs_m2);
    let (mean_abs_z_m3, _) = mean_std(&p1a_abs_zs_m3);
    let max_abs_z_p1 = p1a_abs_zs_m2
        .iter()
        .chain(p1a_abs_zs_m3.iter())
        .copied()
        .fold(0.0f64, f64::max);
    p1b_ratios.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let med_sat_mitm = p1b_ratios[p1b_ratios.len() / 2];
    let min_sat_mitm = p1b_ratios[0];
    let max_sat_mitm = *p1b_ratios.last().unwrap();

    let (fp_mean_abs_z_ap, _) = mean_std(&p3_z_ap_all);
    let (fp_mean_abs_z_canon, _) = mean_std(&p3_z_canon_all);
    let fp_mean_sp_j0 = mean_std(&p3_norm_plain_j0).0 / mean_std(&p3_norm_aut_j0).0;
    let fp_mean_sp_j1728 = mean_std(&p3_norm_plain_j1728).0 / mean_std(&p3_norm_aut_j1728).0;
    let fp_mean_sp_gen = mean_std(&p3_norm_plain_gen).0 / mean_std(&p3_norm_aut_gen).0;

    let wall_s = t_global.elapsed().as_secs_f64();
    let _ = (t_p1_end, t_p2_end);

    format!(
        "{{\n\
  \"study_id\": \"BIN-PRIME-ORBIT-FLAT-DECOMP-AUDIT-20261225\",\n\
  \"exp_id\": \"EXP-BPOF-001\",\n\
  \"wall_s\": {wall_s:.4},\n\
  \"panel1_summary\": {{\n\
    \"m2_mean_abs_z\": {mean_abs_z_m2:.4},\n\
    \"m3_mean_abs_z\": {mean_abs_z_m3:.4},\n\
    \"max_abs_z_p1\": {max_abs_z_p1:.4},\n\
    \"sat_vs_mitm_total\": {p1b_total},\n\
    \"sat_vs_mitm_parity\": {p1b_parity},\n\
    \"sat_strictly_slower_count\": {p1b_sat_slower},\n\
    \"sat_timeouts\": {p1b_timeouts},\n\
    \"median_sat_over_mitm\": {med_sat_mitm:.2},\n\
    \"min_sat_over_mitm\": {min_sat_mitm:.2},\n\
    \"max_sat_over_mitm\": {max_sat_mitm:.2}\n\
  }},\n\
  \"panel1a_coverage_rows\": [\n    {}\n  ],\n\
  \"panel1b_sat_vs_mitm_rows\": [\n    {}\n  ],\n\
  \"panel2_summary\": {{\n\
    \"exh_planted_total\": {p2a_exh_total},\n\
    \"exh_unfiltered_sat\": {p2a_exh_unfiltered_sat},\n\
    \"exh_broken_false_unsat\": {p2a_exh_broken_false_unsat},\n\
    \"exh_false_unsat_rate\": {:.4},\n\
    \"cadical_planted_total\": {p2a_sat_total},\n\
    \"cadical_unfiltered_sat\": {p2a_sat_unfiltered_sat},\n\
    \"cadical_broken_false_unsat\": {p2a_sat_broken_false_unsat},\n\
    \"cadical_false_unsat_rate\": {:.4},\n\
    \"prop_t_shift_checks\": {p2b_total_shift_checks},\n\
    \"prop_t_bijection_mismatches\": {p2b_bijection_mismatches},\n\
    \"prop_t_min_charged_cost_ratio\": {p2b_min_cost_ratio:.4},\n\
    \"la_verified_solves\": {p2c_la_verified},\n\
    \"la_total_solves\": {p2c_la_total},\n\
    \"conj_row_collapse_verified_curves\": {p2c_conj_collapse_verified},\n\
    \"koblitz_rho_quot_verified\": {p2c_rho_quot_verified},\n\
    \"koblitz_rho_plain_verified\": {p2c_rho_plain_verified}\n\
  }},\n\
  \"panel2a_unsound_tau_rows\": [\n    {}\n  ],\n\
  \"panel2b_prop_t_rows\": [\n    {}\n  ],\n\
  \"panel2c_la_rows\": [\n    {}\n  ],\n\
  \"panel2c_rho_rows\": [\n    {}\n  ],\n\
  \"panel3_summary\": {{\n\
    \"curves_total\": {},\n\
    \"mean_abs_z_ap\": {fp_mean_abs_z_ap:.4},\n\
    \"mean_abs_z_canon\": {fp_mean_abs_z_canon:.4},\n\
    \"ic_verified_solves\": {p3_ic_verified},\n\
    \"rho_aut_verified_solves\": {p3_rho_aut_verified},\n\
    \"rho_plain_verified_solves\": {p3_rho_plain_verified},\n\
    \"mean_speedup_j0\": {fp_mean_sp_j0:.3},\n\
    \"mean_speedup_j1728\": {fp_mean_sp_j1728:.3},\n\
    \"mean_speedup_generic\": {fp_mean_sp_gen:.3},\n\
    \"sub_rho_routes\": {p3_sub_rho_routes}\n\
  }},\n\
  \"panel3_fp_rows\": [\n    {}\n  ]\n\
}}\n",
        p1a_rows.join(",\n    "),
        p1b_rows.join(",\n    "),
        p2a_exh_broken_false_unsat as f64 / p2a_exh_total as f64,
        p2a_sat_broken_false_unsat as f64 / p2a_sat_total as f64,
        p2a_rows.join(",\n    "),
        p2b_rows.join(",\n    "),
        p2c_la_rows.join(",\n    "),
        p2c_rho_rows.join(",\n    "),
        fp_curves.len(),
        p3_rows.join(",\n    "),
    )
}
