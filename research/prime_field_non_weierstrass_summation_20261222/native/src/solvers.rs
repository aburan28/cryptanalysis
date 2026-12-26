//! Panel 4: End-to-end cold blind ECDLP solvers across `16, 18, 20, 22` bits (Stream A + A'):
//! 1. `edwards_m5_ic`       — Pure-IC `m = 5` `(3+2)` native Twisted Edwards `y` `S_3^{Ed}` solver
//! 2. `montgomery_m5_ic`    — Pure-IC `m = 5` `(3+2)` native Montgomery `x` `S_3^M` solver
//! 3. `weierstrass_m5_ic`   — Pure-IC `m = 5` `(3+2)` native Weierstrass `x` `S_3^W` solver
//! 4. `edwards_coppersmith_s3` — Pure-IC `m = 5` `(1+2+2)` window solver using `3x3` HG LLL on `S_3^{Ed}`
//! 5. `cyclefree_pollard_rho`  — `W = 16`, `32`-branch Montgomery-batched distinguished-point rho
//!
//! Every walk includes deterministic bounded cycle/trail escape so no loop can ever hang!

#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

use crate::lll::fast_hg_3x3_quad_i128;
use crate::models::{
    batch_inv_fp, fp_mul_c, fp_sqr_c, mod_add, mod_inv, mod_mul, mod_neg, mod_sqrt, mod_sub,
    EdCurve, EdPoint, MontCurve, OpCounters, SplitMix64, WeierCurve,
};

#[derive(Clone, Debug)]
pub struct Relation {
    pub coeffs: Vec<(usize, u64)>,
    pub a: u64,
    pub b: u64,
}

impl Relation {
    pub fn from_signed_indices(indices: &[(usize, i32)], a: u64, b: u64, r: u64) -> Self {
        let mut raw: Vec<(usize, u64)> = indices
            .iter()
            .map(|&(idx, sgn)| {
                let c = if sgn >= 0 {
                    (sgn as u64) % r
                } else {
                    mod_neg((-sgn) as u64, r)
                };
                (idx, c)
            })
            .collect();
        raw.sort_unstable_by_key(|(idx, _)| *idx);
        let mut merged: Vec<(usize, u64)> = Vec::with_capacity(raw.len());
        for (idx, c) in raw {
            if c == 0 {
                continue;
            }
            if let Some(last) = merged.last_mut() {
                if last.0 == idx {
                    last.1 = mod_add(last.1, c, r);
                    if last.1 == 0 {
                        merged.pop();
                    }
                    continue;
                }
            }
            merged.push((idx, c));
        }
        Self {
            coeffs: merged,
            a: a % r,
            b: b % r,
        }
    }

    pub fn combine(
        r1: &Relation,
        s1: u64,
        r2: &Relation,
        s2: u64,
        r: u64,
        counters: &mut OpCounters,
    ) -> Relation {
        let mut out = Vec::with_capacity(r1.coeffs.len() + r2.coeffs.len());
        let mut i = 0usize;
        let mut j = 0usize;
        while i < r1.coeffs.len() && j < r2.coeffs.len() {
            let (i1, c1) = r1.coeffs[i];
            let (i2, c2) = r2.coeffs[j];
            match i1.cmp(&i2) {
                std::cmp::Ordering::Less => {
                    counters.fr_mul += 1;
                    let v = mod_mul(c1, s1, r);
                    if v != 0 {
                        out.push((i1, v));
                    }
                    i += 1;
                }
                std::cmp::Ordering::Greater => {
                    counters.fr_mul += 1;
                    let v = mod_mul(c2, s2, r);
                    if v != 0 {
                        out.push((i2, v));
                    }
                    j += 1;
                }
                std::cmp::Ordering::Equal => {
                    counters.fr_mul += 2;
                    let v = mod_add(mod_mul(c1, s1, r), mod_mul(c2, s2, r), r);
                    if v != 0 {
                        out.push((i1, v));
                    }
                    i += 1;
                    j += 1;
                }
            }
        }
        while i < r1.coeffs.len() {
            let (i1, c1) = r1.coeffs[i];
            counters.fr_mul += 1;
            let v = mod_mul(c1, s1, r);
            if v != 0 {
                out.push((i1, v));
            }
            i += 1;
        }
        while j < r2.coeffs.len() {
            let (i2, c2) = r2.coeffs[j];
            counters.fr_mul += 1;
            let v = mod_mul(c2, s2, r);
            if v != 0 {
                out.push((i2, v));
            }
            j += 1;
        }
        counters.fr_mul += 4;
        let a = mod_add(mod_mul(r1.a, s1, r), mod_mul(r2.a, s2, r), r);
        let b = mod_add(mod_mul(r1.b, s1, r), mod_mul(r2.b, s2, r), r);
        Relation { coeffs: out, a, b }
    }
}

/// Incremental sparse Gaussian echelon over `F_r` solving `sum c_i F_i + a*G + b*Q = O`.
struct SparseEchelon {
    r: u64,
    pivots: HashMap<usize, Relation>,
}

impl SparseEchelon {
    fn new(r: u64) -> Self {
        Self {
            r,
            pivots: HashMap::new(),
        }
    }

    fn insert(&mut self, mut row: Relation, counters: &mut OpCounters) -> Option<u64> {
        let r = self.r;
        loop {
            let Some(&(col, coeff)) = row.coeffs.first() else {
                if row.b != 0 {
                    counters.fr_inv += 1;
                    counters.fr_mul += 1;
                    return Some(mod_mul(mod_neg(row.a, r), mod_inv(row.b, r), r));
                }
                return None;
            };
            if let Some(piv) = self.pivots.get(&col) {
                let neg_c = mod_neg(coeff, r);
                row = Relation::combine(&row, 1, piv, neg_c, r, counters);
                continue;
            }
            counters.fr_inv += 1;
            let inv_c = mod_inv(coeff, r);
            for (_, v) in &mut row.coeffs {
                counters.fr_mul += 1;
                *v = mod_mul(*v, inv_c, r);
            }
            counters.fr_mul += 2;
            row.a = mod_mul(row.a, inv_c, r);
            row.b = mod_mul(row.b, inv_c, r);
            self.pivots.insert(col, row);
            return None;
        }
    }
}

#[derive(Clone, Debug)]
pub struct SingleSolveMetrics {
    pub recovered_x: u64,
    pub verified_all_models: bool,
    pub cold_ops30: u64,
    pub cold_wall_ns: u64,
    pub probes_or_steps: u64,
    pub relations_collected: u64,
    pub fb_plus_t2_entries: usize,
    pub pure_ic_ratio: f64,
}

/// Deterministic algebraic small-`y`-window factor base on `E_{Ed}(F_p)[r]`:
/// scans ascending `y >= 2` and clears cofactor `4` (Wait: to keep points strictly inside the
/// small `y`-coordinate window `[2, 2 + 2*X)` for `edwards_coppersmith_s3`, we test membership in
/// `<G>` via `[r]P == O` directly! Since `#E(F_p) = 4*r` with `gcd(4, r) = 1`, `[r]P == O` iff
/// `P in E(F_p)[r] = <G>` — zero discrete logs leaked, and `y(P)` stays inside `[2, 2 + 2*X)`!!).
pub fn build_small_y_edwards_fb(
    ed: &EdCurve,
    fb_size: usize,
    counters: &mut OpCounters,
) -> (Vec<EdPoint>, u64, i64) {
    let p = ed.p;
    let mut fb = Vec::with_capacity(fb_size);
    let mut y = 2u64;
    while fb.len() < fb_size && y < p - 1 {
        let y2 = fp_sqr_c(y, p, counters);
        let num = mod_sub(1, y2, p);
        let den = if ed.a == 1 {
            mod_sub(1, fp_mul_c(ed.d, y2, p, counters), p)
        } else {
            mod_sub(ed.a, fp_mul_c(ed.d, y2, p, counters), p)
        };
        counters.fp_inv += 1;
        let rhs = fp_mul_c(num, mod_inv(den, p), p, counters);
        // Count Tonelli/p=3mod4 sqrt modular exponentiation (~log2(p) squarings/muls):
        counters.fp_sqr += 64 - p.leading_zeros() as u64;
        if let Some(x) = mod_sqrt(rhs, p) {
            if x != 0 {
                let pt = EdPoint { x, y };
                if ed.scalar_mul_counted(ed.r, pt, counters) == EdPoint::IDENTITY {
                    fb.push(pt);
                }
            }
        }
        y += 1;
    }
    assert_eq!(fb.len(), fb_size, "failed to populate small-y Edwards FB");
    let y_min = fb.first().unwrap().y;
    let y_max = fb.last().unwrap().y;
    let y0 = (y_min + y_max) / 2;
    let x_bound = ((y_max - y_min) / 2 + 2) as i64;
    (fb, y0, x_bound)
}

#[derive(Clone, Copy)]
struct T2EdEntry {
    pt: EdPoint,
    i1: usize,
    s1: i32,
    i2: usize,
    s2: i32,
}

fn build_edwards_t2(ed: &EdCurve, fb: &[EdPoint], c: &mut OpCounters) -> (Vec<T2EdEntry>, HashMap<u64, usize>) {
    let mut entries = Vec::new();
    let mut by_y: HashMap<u64, usize> = HashMap::new();
    for i in 0..fb.len() {
        for j in i..fb.len() {
            let signs: &[(i32, i32)] = if i == j { &[(1, 1)] } else { &[(1, 1), (1, -1)] };
            for &(s1, s2) in signs {
                let p2 = if s2 > 0 { fb[j] } else { ed.neg(fb[j]) };
                let sum = ed.add_counted(fb[i], p2, c);
                if sum != EdPoint::IDENTITY {
                    by_y.entry(sum.y).or_insert_with(|| {
                        let idx = entries.len();
                        entries.push(T2EdEntry {
                            pt: sum,
                            i1: i,
                            s1,
                            i2: j,
                            s2,
                        });
                        c.table_ops += 1;
                        idx
                    });
                }
            }
        }
    }
    (entries, by_y)
}

/// 1. `edwards_m5_ic`: Cold pure-IC `m = 5` `(3+2)` Twisted Edwards `y` solver using native batch-inverted
///    `S_3^{Ed}` root pairs (`y(R' + B_k), y(R' - B_k)`) and exact `S_3^{Ed} == 0` verification.
pub fn solve_edwards_m5_ic(
    ed: &EdCurve,
    g: EdPoint,
    q: EdPoint,
    fb_size: usize,
    seed: u64,
) -> SingleSolveMetrics {
    let t_start = Instant::now();
    let mut counters = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let p = ed.p;
    let r = ed.r;

    let (fb, _, _) = build_small_y_edwards_fb(ed, fb_size, &mut counters);
    let (t2, by_y) = build_edwards_t2(ed, &fb, &mut counters);
    let total_entries = fb.len() + t2.len();
    let pure_ic_ratio = (total_entries as f64) / (r as f64).sqrt();

    // 16-entry native Edwards step table for cycle-escaped random probes R = [a]G + [b]Q:
    let mut steps = Vec::with_capacity(16);
    for _ in 0..16 {
        let u = rng.next_range(r - 1) + 1;
        let v = rng.next_range(r - 1) + 1;
        let pt = ed.add_counted(
            ed.scalar_mul_counted(u, g, &mut counters),
            ed.scalar_mul_counted(v, q, &mut counters),
            &mut counters,
        );
        steps.push((pt, u, v));
    }

    let mut echelon = SparseEchelon::new(r);
    let mut a_cur = rng.next_range(r - 1) + 1;
    let mut b_cur = rng.next_range(r - 1) + 1;
    let mut r_cur = ed.add_counted(
        ed.scalar_mul_counted(a_cur, g, &mut counters),
        ed.scalar_mul_counted(b_cur, q, &mut counters),
        &mut counters,
    );

    let f_len = fb.len();
    let mut dens = vec![0u64; 2 * f_len];
    let mut prefix = vec![0u64; 2 * f_len];
    let mut invs = vec![0u64; 2 * f_len];
    let mut py_buf = vec![0u64; f_len];
    let mut px_buf = vec![0u64; f_len];

    let mut rels = 0u64;
    let max_probes = 200_000u64;
    for probe_idx in 0..max_probes {
        let probes = probe_idx + 1;
        // Advance probe walk with bounded periodic reseed escape every 64 probes:
        if probe_idx > 0 && probe_idx % 64 == 0 {
            a_cur = rng.next_range(r - 1) + 1;
            b_cur = rng.next_range(r - 1) + 1;
            r_cur = ed.add_counted(
                ed.scalar_mul_counted(a_cur, g, &mut counters),
                ed.scalar_mul_counted(b_cur, q, &mut counters),
                &mut counters,
            );
        } else {
            let st_idx = ((r_cur.y.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 32) as usize) & 15;
            let (st_pt, su, sv) = steps[st_idx];
            r_cur = ed.add_counted(r_cur, st_pt, &mut counters);
            a_cur = mod_add(a_cur, su, r);
            b_cur = mod_add(b_cur, sv, r);
        }

        // Test shifts R' = R - U1 across a deterministic stride of T2:
        let stride_offset = (probe_idx as usize) * 7 % t2.len();
        let max_shifts = t2.len().min(24);
        for sh in 0..max_shifts {
            let u1_entry = t2[(stride_offset + sh) % t2.len()];
            let r_prime = ed.add_counted(r_cur, ed.neg(u1_entry.pt), &mut counters);

            // Batch-compute both roots y(R' + B_k) and y(R' - B_k) of S_3^{Ed}(y(R'), y(B_k), Y) == 0!
            for k in 0..f_len {
                let py = fp_mul_c(r_prime.y, fb[k].y, p, &mut counters);
                let px = fp_mul_c(r_prime.x, fb[k].x, p, &mut counters);
                let t = fp_mul_c(ed.d, fp_mul_c(px, py, p, &mut counters), p, &mut counters);
                py_buf[k] = py;
                px_buf[k] = px;
                dens[2 * k] = mod_sub(1, t, p); // for R' + B_k: y = (py - px)/(1 - t)
                dens[2 * k + 1] = mod_add(1, t, p); // for R' - B_k: y = (py + px)/(1 + t)
            }
            batch_inv_fp(&dens, &mut prefix, &mut invs, p, &mut counters);

            for k in 0..f_len {
                let y_plus = fp_mul_c(mod_sub(py_buf[k], px_buf[k], p), invs[2 * k], p, &mut counters);
                let y_minus =
                    fp_mul_c(mod_add(py_buf[k], px_buf[k], p), invs[2 * k + 1], p, &mut counters);
                for (sgn_bk, y_cand) in [(-1i32, y_plus), (1i32, y_minus)] {
                    // R' - sgn_bk * B_k == ± U2  <=>  R = U1 + sgn_bk * B_k ± U2
                    counters.table_ops += 1;
                    if let Some(&u2_idx) = by_y.get(&y_cand) {
                        debug_assert_eq!(ed.eval_s3_ed(r_prime.y, fb[k].y, y_cand), 0);
                        let u2_entry = t2[u2_idx];
                        let bk_term = if sgn_bk > 0 { fb[k] } else { ed.neg(fb[k]) };
                        let lhs = ed.add_counted(r_prime, ed.neg(bk_term), &mut counters);
                        let sgn_u2 = if lhs == u2_entry.pt {
                            1i32
                        } else if lhs == ed.neg(u2_entry.pt) {
                            -1i32
                        } else {
                            continue;
                        };
                        // R = U1 + sgn_bk*B_k + sgn_u2*U2  ==>  sum c_i B_i - a_cur*G - b_cur*Q = O!
                        let rel = Relation::from_signed_indices(
                            &[
                                (u1_entry.i1, u1_entry.s1),
                                (u1_entry.i2, u1_entry.s2),
                                (k, sgn_bk),
                                (u2_entry.i1, sgn_u2 * u2_entry.s1),
                                (u2_entry.i2, sgn_u2 * u2_entry.s2),
                            ],
                            mod_neg(a_cur, r),
                            mod_neg(b_cur, r),
                            r,
                        );
                        rels += 1;
                        if let Some(x_rec) = echelon.insert(rel, &mut counters) {
                            let wall_ns = t_start.elapsed().as_nanos() as u64;
                            let mont = MontCurve::from_edwards(ed);
                            let weier = WeierCurve::from_montgomery(&mont);
                            let ok = ed.scalar_mul_raw(x_rec, g) == q
                                && mont.scalar_mul_raw(x_rec, mont.map_edwards_pt(g))
                                    == mont.map_edwards_pt(q)
                                && weier.scalar_mul_raw(
                                    x_rec,
                                    weier.map_montgomery_pt(mont.map_edwards_pt(g), &mont),
                                ) == weier.map_montgomery_pt(mont.map_edwards_pt(q), &mont);
                            return SingleSolveMetrics {
                                recovered_x: x_rec,
                                verified_all_models: ok,
                                cold_ops30: counters.ops30(),
                                cold_wall_ns: wall_ns,
                                probes_or_steps: probes,
                                relations_collected: rels,
                                fb_plus_t2_entries: total_entries,
                                pure_ic_ratio,
                            };
                        }
                    }
                }
            }
        }
    }
    panic!("solve_edwards_m5_ic hit max_probes safety bound");
}

#[derive(Clone, Copy)]
struct T2AffineEntry {
    pt: (u64, u64),
    i1: usize,
    s1: i32,
    i2: usize,
    s2: i32,
}

/// 2. `montgomery_m5_ic`: Cold pure-IC `m = 5` `(3+2)` native Montgomery `x` (`u`) solver on the
///    exact birational image of `B_{Ed}`.
pub fn solve_montgomery_m5_ic(
    ed: &EdCurve,
    g_ed: EdPoint,
    q_ed: EdPoint,
    fb_size: usize,
    seed: u64,
) -> SingleSolveMetrics {
    let t_start = Instant::now();
    let mut counters = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let mont = MontCurve::from_edwards(ed);
    let p = mont.p;
    let r = mont.r;
    let g = mont.map_edwards_pt(g_ed).unwrap();
    let q = mont.map_edwards_pt(q_ed).unwrap();

    let (fb_ed, _, _) = build_small_y_edwards_fb(ed, fb_size, &mut counters);
    let fb: Vec<(u64, u64)> = fb_ed
        .iter()
        .map(|&pt| {
            counters.fp_inv += 2;
            counters.fp_mul += 3;
            mont.map_edwards_pt(pt).unwrap()
        })
        .collect();

    let mut t2 = Vec::new();
    let mut by_u: HashMap<u64, usize> = HashMap::new();
    for i in 0..fb.len() {
        for j in i..fb.len() {
            let signs: &[(i32, i32)] = if i == j { &[(1, 1)] } else { &[(1, 1), (1, -1)] };
            for &(s1, s2) in signs {
                let p2 = if s2 > 0 {
                    Some(fb[j])
                } else {
                    mont.neg(Some(fb[j]))
                };
                if let Some(sum) = mont.add_counted(Some(fb[i]), p2, &mut counters) {
                    by_u.entry(sum.0).or_insert_with(|| {
                        let idx = t2.len();
                        t2.push(T2AffineEntry {
                            pt: sum,
                            i1: i,
                            s1,
                            i2: j,
                            s2,
                        });
                        counters.table_ops += 1;
                        idx
                    });
                }
            }
        }
    }
    let total_entries = fb.len() + t2.len();
    let pure_ic_ratio = (total_entries as f64) / (r as f64).sqrt();

    let mut steps = Vec::with_capacity(16);
    while steps.len() < 16 {
        let u = rng.next_range(r - 1) + 1;
        let v = rng.next_range(r - 1) + 1;
        let p_u = mont.scalar_mul_raw(u, Some(g));
        let p_v = mont.scalar_mul_raw(v, Some(q));
        counters.fp_mul += 140;
        if let Some(pt) = mont.add_counted(p_u, p_v, &mut counters) {
            steps.push((pt, u, v));
        }
    }

    let mut echelon = SparseEchelon::new(r);
    let mut a_cur = rng.next_range(r - 1) + 1;
    let mut b_cur = rng.next_range(r - 1) + 1;
    let mut r_cur = mont
        .add_counted(
            mont.scalar_mul_raw(a_cur, Some(g)),
            mont.scalar_mul_raw(b_cur, Some(q)),
            &mut counters,
        )
        .unwrap_or(g);

    let f_len = fb.len();
    let mut dens = vec![0u64; f_len];
    let mut prefix = vec![0u64; f_len];
    let mut invs = vec![0u64; f_len];

    let mut probes = 0u64;
    let mut rels = 0u64;
    for probe_idx in 0..200_000u64 {
        if probe_idx > 0 && probe_idx % 64 == 0 {
            a_cur = rng.next_range(r - 1) + 1;
            b_cur = rng.next_range(r - 1) + 1;
            if let Some(np) = mont.add_counted(
                mont.scalar_mul_raw(a_cur, Some(g)),
                mont.scalar_mul_raw(b_cur, Some(q)),
                &mut counters,
            ) {
                r_cur = np;
            } else {
                continue;
            }
        } else {
            let st_idx = ((r_cur.0.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 32) as usize) & 15;
            let (st_pt, su, sv) = steps[st_idx];
            if let Some(np) = mont.add_counted(Some(r_cur), Some(st_pt), &mut counters) {
                r_cur = np;
                a_cur = mod_add(a_cur, su, r);
                b_cur = mod_add(b_cur, sv, r);
            } else {
                a_cur = rng.next_range(r - 1) + 1;
                b_cur = rng.next_range(r - 1) + 1;
                continue;
            }
        }
        probes += 1;

        let stride_offset = (probe_idx as usize) * 7 % t2.len();
        let max_shifts = t2.len().min(24);
        for sh in 0..max_shifts {
            let u1_entry = t2[(stride_offset + sh) % t2.len()];
            let Some(r_prime) =
                mont.add_counted(Some(r_cur), mont.neg(Some(u1_entry.pt)), &mut counters)
            else {
                continue;
            };

            // Shared denominator (u_k - u_{R'}) computes BOTH roots u(R' + B_k) and u(R' - B_k) of S_3^M!
            for k in 0..f_len {
                dens[k] = mod_sub(fb[k].0, r_prime.0, p);
            }
            batch_inv_fp(&dens, &mut prefix, &mut invs, p, &mut counters);

            for k in 0..f_len {
                if dens[k] == 0 {
                    continue;
                }
                let lam_plus =
                    fp_mul_c(mod_sub(fb[k].1, r_prime.1, p), invs[k], p, &mut counters);
                let lam_minus = fp_mul_c(
                    mod_sub(mod_neg(fb[k].1, p), r_prime.1, p),
                    invs[k],
                    p,
                    &mut counters,
                );
                let u_plus = mod_sub(
                    mod_sub(
                        mod_sub(
                            fp_mul_c(mont.b, fp_sqr_c(lam_plus, p, &mut counters), p, &mut counters),
                            mont.a,
                            p,
                        ),
                        r_prime.0,
                        p,
                    ),
                    fb[k].0,
                    p,
                );
                let u_minus = mod_sub(
                    mod_sub(
                        mod_sub(
                            fp_mul_c(
                                mont.b,
                                fp_sqr_c(lam_minus, p, &mut counters),
                                p,
                                &mut counters,
                            ),
                            mont.a,
                            p,
                        ),
                        r_prime.0,
                        p,
                    ),
                    fb[k].0,
                    p,
                );

                for (sgn_bk, u_cand) in [(-1i32, u_plus), (1i32, u_minus)] {
                    counters.table_ops += 1;
                    if let Some(&u2_idx) = by_u.get(&u_cand) {
                        debug_assert_eq!(mont.eval_s3_mont(r_prime.0, fb[k].0, u_cand), 0);
                        let u2_entry = t2[u2_idx];
                        let bk_pt = if sgn_bk > 0 {
                            Some(fb[k])
                        } else {
                            mont.neg(Some(fb[k]))
                        };
                        let Some(lhs) = mont.add_counted(Some(r_prime), mont.neg(bk_pt), &mut counters)
                        else {
                            continue;
                        };
                        let sgn_u2 = if lhs == u2_entry.pt {
                            1i32
                        } else if Some(lhs) == mont.neg(Some(u2_entry.pt)) {
                            -1i32
                        } else {
                            continue;
                        };
                        let rel = Relation::from_signed_indices(
                            &[
                                (u1_entry.i1, u1_entry.s1),
                                (u1_entry.i2, u1_entry.s2),
                                (k, sgn_bk),
                                (u2_entry.i1, sgn_u2 * u2_entry.s1),
                                (u2_entry.i2, sgn_u2 * u2_entry.s2),
                            ],
                            mod_neg(a_cur, r),
                            mod_neg(b_cur, r),
                            r,
                        );
                        rels += 1;
                        if let Some(x_rec) = echelon.insert(rel, &mut counters) {
                            let wall_ns = t_start.elapsed().as_nanos() as u64;
                            let weier = WeierCurve::from_montgomery(&mont);
                            let ok = ed.scalar_mul_raw(x_rec, g_ed) == q_ed
                                && mont.scalar_mul_raw(x_rec, Some(g)) == Some(q)
                                && weier.scalar_mul_raw(x_rec, weier.map_montgomery_pt(Some(g), &mont))
                                    == weier.map_montgomery_pt(Some(q), &mont);
                            return SingleSolveMetrics {
                                recovered_x: x_rec,
                                verified_all_models: ok,
                                cold_ops30: counters.ops30(),
                                cold_wall_ns: wall_ns,
                                probes_or_steps: probes,
                                relations_collected: rels,
                                fb_plus_t2_entries: total_entries,
                                pure_ic_ratio,
                            };
                        }
                    }
                }
            }
        }
    }
    panic!("solve_montgomery_m5_ic hit max_probes safety bound");
}

/// 3. `weierstrass_m5_ic`: Cold pure-IC `m = 5` `(3+2)` native Short Weierstrass `x` solver on
///    the exact birational image of `B_{Ed}`.
pub fn solve_weierstrass_m5_ic(
    ed: &EdCurve,
    g_ed: EdPoint,
    q_ed: EdPoint,
    fb_size: usize,
    seed: u64,
) -> SingleSolveMetrics {
    let t_start = Instant::now();
    let mut counters = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let mont = MontCurve::from_edwards(ed);
    let weier = WeierCurve::from_montgomery(&mont);
    let p = weier.p;
    let r = weier.r;
    let g = weier
        .map_montgomery_pt(mont.map_edwards_pt(g_ed), &mont)
        .unwrap();
    let q = weier
        .map_montgomery_pt(mont.map_edwards_pt(q_ed), &mont)
        .unwrap();

    let (fb_ed, _, _) = build_small_y_edwards_fb(ed, fb_size, &mut counters);
    let fb: Vec<(u64, u64)> = fb_ed
        .iter()
        .map(|&pt| {
            counters.fp_inv += 2;
            counters.fp_mul += 5;
            weier
                .map_montgomery_pt(mont.map_edwards_pt(pt), &mont)
                .unwrap()
        })
        .collect();

    let mut t2 = Vec::new();
    let mut by_x: HashMap<u64, usize> = HashMap::new();
    for i in 0..fb.len() {
        for j in i..fb.len() {
            let signs: &[(i32, i32)] = if i == j { &[(1, 1)] } else { &[(1, 1), (1, -1)] };
            for &(s1, s2) in signs {
                let p2 = if s2 > 0 {
                    Some(fb[j])
                } else {
                    weier.neg(Some(fb[j]))
                };
                if let Some(sum) = weier.add_counted(Some(fb[i]), p2, &mut counters) {
                    by_x.entry(sum.0).or_insert_with(|| {
                        let idx = t2.len();
                        t2.push(T2AffineEntry {
                            pt: sum,
                            i1: i,
                            s1,
                            i2: j,
                            s2,
                        });
                        counters.table_ops += 1;
                        idx
                    });
                }
            }
        }
    }
    let total_entries = fb.len() + t2.len();
    let pure_ic_ratio = (total_entries as f64) / (r as f64).sqrt();

    let mut steps = Vec::with_capacity(16);
    while steps.len() < 16 {
        let u = rng.next_range(r - 1) + 1;
        let v = rng.next_range(r - 1) + 1;
        counters.fp_mul += 140;
        if let Some(pt) = weier.add_counted(
            weier.scalar_mul_raw(u, Some(g)),
            weier.scalar_mul_raw(v, Some(q)),
            &mut counters,
        ) {
            steps.push((pt, u, v));
        }
    }

    let mut echelon = SparseEchelon::new(r);
    let mut a_cur = rng.next_range(r - 1) + 1;
    let mut b_cur = rng.next_range(r - 1) + 1;
    let mut r_cur = weier
        .add_counted(
            weier.scalar_mul_raw(a_cur, Some(g)),
            weier.scalar_mul_raw(b_cur, Some(q)),
            &mut counters,
        )
        .unwrap_or(g);

    let f_len = fb.len();
    let mut dens = vec![0u64; f_len];
    let mut prefix = vec![0u64; f_len];
    let mut invs = vec![0u64; f_len];

    let mut probes = 0u64;
    let mut rels = 0u64;
    for probe_idx in 0..200_000u64 {
        if probe_idx > 0 && probe_idx % 64 == 0 {
            a_cur = rng.next_range(r - 1) + 1;
            b_cur = rng.next_range(r - 1) + 1;
            if let Some(np) = weier.add_counted(
                weier.scalar_mul_raw(a_cur, Some(g)),
                weier.scalar_mul_raw(b_cur, Some(q)),
                &mut counters,
            ) {
                r_cur = np;
            } else {
                continue;
            }
        } else {
            let st_idx = ((r_cur.0.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 32) as usize) & 15;
            let (st_pt, su, sv) = steps[st_idx];
            if let Some(np) = weier.add_counted(Some(r_cur), Some(st_pt), &mut counters) {
                r_cur = np;
                a_cur = mod_add(a_cur, su, r);
                b_cur = mod_add(b_cur, sv, r);
            } else {
                a_cur = rng.next_range(r - 1) + 1;
                b_cur = rng.next_range(r - 1) + 1;
                continue;
            }
        }
        probes += 1;

        let stride_offset = (probe_idx as usize) * 7 % t2.len();
        let max_shifts = t2.len().min(24);
        for sh in 0..max_shifts {
            let u1_entry = t2[(stride_offset + sh) % t2.len()];
            let Some(r_prime) =
                weier.add_counted(Some(r_cur), weier.neg(Some(u1_entry.pt)), &mut counters)
            else {
                continue;
            };

            for k in 0..f_len {
                dens[k] = mod_sub(fb[k].0, r_prime.0, p);
            }
            batch_inv_fp(&dens, &mut prefix, &mut invs, p, &mut counters);

            for k in 0..f_len {
                if dens[k] == 0 {
                    continue;
                }
                let lam_plus =
                    fp_mul_c(mod_sub(fb[k].1, r_prime.1, p), invs[k], p, &mut counters);
                let lam_minus = fp_mul_c(
                    mod_sub(mod_neg(fb[k].1, p), r_prime.1, p),
                    invs[k],
                    p,
                    &mut counters,
                );
                let x_plus = mod_sub(
                    mod_sub(fp_sqr_c(lam_plus, p, &mut counters), r_prime.0, p),
                    fb[k].0,
                    p,
                );
                let x_minus = mod_sub(
                    mod_sub(fp_sqr_c(lam_minus, p, &mut counters), r_prime.0, p),
                    fb[k].0,
                    p,
                );

                for (sgn_bk, x_cand) in [(-1i32, x_plus), (1i32, x_minus)] {
                    counters.table_ops += 1;
                    if let Some(&u2_idx) = by_x.get(&x_cand) {
                        debug_assert_eq!(weier.eval_s3_weier(r_prime.0, fb[k].0, x_cand), 0);
                        let u2_entry = t2[u2_idx];
                        let bk_pt = if sgn_bk > 0 {
                            Some(fb[k])
                        } else {
                            weier.neg(Some(fb[k]))
                        };
                        let Some(lhs) =
                            weier.add_counted(Some(r_prime), weier.neg(bk_pt), &mut counters)
                        else {
                            continue;
                        };
                        let sgn_u2 = if lhs == u2_entry.pt {
                            1i32
                        } else if Some(lhs) == weier.neg(Some(u2_entry.pt)) {
                            -1i32
                        } else {
                            continue;
                        };
                        let rel = Relation::from_signed_indices(
                            &[
                                (u1_entry.i1, u1_entry.s1),
                                (u1_entry.i2, u1_entry.s2),
                                (k, sgn_bk),
                                (u2_entry.i1, sgn_u2 * u2_entry.s1),
                                (u2_entry.i2, sgn_u2 * u2_entry.s2),
                            ],
                            mod_neg(a_cur, r),
                            mod_neg(b_cur, r),
                            r,
                        );
                        rels += 1;
                        if let Some(x_rec) = echelon.insert(rel, &mut counters) {
                            let wall_ns = t_start.elapsed().as_nanos() as u64;
                            let ok = ed.scalar_mul_raw(x_rec, g_ed) == q_ed
                                && mont.scalar_mul_raw(x_rec, mont.map_edwards_pt(g_ed))
                                    == mont.map_edwards_pt(q_ed)
                                && weier.scalar_mul_raw(x_rec, Some(g)) == Some(q);
                            return SingleSolveMetrics {
                                recovered_x: x_rec,
                                verified_all_models: ok,
                                cold_ops30: counters.ops30(),
                                cold_wall_ns: wall_ns,
                                probes_or_steps: probes,
                                relations_collected: rels,
                                fb_plus_t2_entries: total_entries,
                                pure_ic_ratio,
                            };
                        }
                    }
                }
            }
        }
    }
    panic!("solve_weierstrass_m5_ic hit max_probes safety bound");
}

/// 4. `edwards_coppersmith_s3`: Cold pure-IC `m = 5` `(1+2+2)` Twisted Edwards solver on the exact
///    same small-`y`-window factor base `B_{Ed} subset {y_0 + t : |t| < X}`, using exact `3x3`
///    Howgrave-Graham shift-lattice LLL reduction on `S_3^{Ed}(y(R - U_1), y(U_2), y_0 + t) = 0 mod p`!
pub fn solve_edwards_coppersmith_s3(
    ed: &EdCurve,
    g: EdPoint,
    q: EdPoint,
    fb_size: usize,
    seed: u64,
) -> SingleSolveMetrics {
    let t_start = Instant::now();
    let mut counters = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let p = ed.p;
    let r = ed.r;

    let (fb, y0, x_bound) = build_small_y_edwards_fb(ed, fb_size, &mut counters);
    let mut fb_by_y: HashMap<u64, usize> = HashMap::with_capacity(fb.len());
    for (idx, pt) in fb.iter().enumerate() {
        fb_by_y.insert(pt.y, idx);
    }
    let (t2, _) = build_edwards_t2(ed, &fb, &mut counters);
    let total_entries = fb.len() + t2.len();
    let pure_ic_ratio = (total_entries as f64) / (r as f64).sqrt();

    // Precompute y^2 for all T2 entries so constructing S_3^{Ed}(y_{R'}, y_{U2}, y_0 + t) can batch-invert c2!
    let t2_y: Vec<u64> = t2.iter().map(|e| e.pt.y).collect();
    let t2_ys: Vec<u64> = t2_y
        .iter()
        .map(|&yv| fp_sqr_c(yv, p, &mut counters))
        .collect();

    let mut steps = Vec::with_capacity(16);
    for _ in 0..16 {
        let u = rng.next_range(r - 1) + 1;
        let v = rng.next_range(r - 1) + 1;
        let pt = ed.add_counted(
            ed.scalar_mul_counted(u, g, &mut counters),
            ed.scalar_mul_counted(v, q, &mut counters),
            &mut counters,
        );
        steps.push((pt, u, v));
    }

    let mut echelon = SparseEchelon::new(r);
    let mut a_cur = rng.next_range(r - 1) + 1;
    let mut b_cur = rng.next_range(r - 1) + 1;
    let mut r_cur = ed.add_counted(
        ed.scalar_mul_counted(a_cur, g, &mut counters),
        ed.scalar_mul_counted(b_cur, q, &mut counters),
        &mut counters,
    );

    let batch_len = t2.len().min(32);
    let mut c2_buf = vec![0u64; batch_len];
    let mut c1_buf = vec![0u64; batch_len];
    let mut c0_buf = vec![0u64; batch_len];
    let mut prefix = vec![0u64; batch_len];
    let mut inv_c2 = vec![0u64; batch_len];
    let y0_sq = fp_sqr_c(y0, p, &mut counters);
    let two_d_minus_a = mod_mul(2, mod_sub(ed.d, ed.a, p), p);

    let mut lll_calls = 0u64;
    let mut rels = 0u64;
    for probe_idx in 0..300_000u64 {
        if probe_idx > 0 && probe_idx % 64 == 0 {
            a_cur = rng.next_range(r - 1) + 1;
            b_cur = rng.next_range(r - 1) + 1;
            r_cur = ed.add_counted(
                ed.scalar_mul_counted(a_cur, g, &mut counters),
                ed.scalar_mul_counted(b_cur, q, &mut counters),
                &mut counters,
            );
        } else {
            let st_idx = ((r_cur.y.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 32) as usize) & 15;
            let (st_pt, su, sv) = steps[st_idx];
            r_cur = ed.add_counted(r_cur, st_pt, &mut counters);
            a_cur = mod_add(a_cur, su, r);
            b_cur = mod_add(b_cur, sv, r);
        }

        let u1_idx = (probe_idx as usize * 11) % t2.len();
        let u1_entry = t2[u1_idx];
        let r_prime = ed.add_counted(r_cur, ed.neg(u1_entry.pt), &mut counters);
        let y1 = r_prime.y;
        let y1s = fp_sqr_c(y1, p, &mut counters);

        let base_u2 = (probe_idx as usize * 17) % t2.len();
        for j in 0..batch_len {
            let idx2 = (base_u2 + j) % t2.len();
            let y2 = t2_y[idx2];
            let y2s = t2_ys[idx2];
            let y12s = fp_mul_c(y1s, y2s, p, &mut counters);
            let sum_s = mod_add(y1s, y2s, p);
            let dy12 = fp_mul_c(ed.d, y12s, p, &mut counters);
            let dsum = fp_mul_c(ed.d, sum_s, p, &mut counters);
            c2_buf[j] = mod_add(mod_sub(dy12, dsum, p), ed.a, p);
            c1_buf[j] = fp_mul_c(two_d_minus_a, fp_mul_c(y1, y2, p, &mut counters), p, &mut counters);
            c0_buf[j] = mod_sub(sum_s, mod_add(dy12, 1, p), p); // ed.a == 1
        }
        batch_inv_fp(&c2_buf, &mut prefix, &mut inv_c2, p, &mut counters);

        for j in 0..batch_len {
            if c2_buf[j] == 0 {
                continue;
            }
            let idx2 = (base_u2 + j) % t2.len();
            let c2 = c2_buf[j];
            let c1 = c1_buf[j];
            let c0 = c0_buf[j];
            let lin = mod_add(mod_mul(2, fp_mul_c(c2, y0, p, &mut counters), p), c1, p);
            let cst = mod_add(
                fp_mul_c(c2, y0_sq, p, &mut counters),
                mod_add(fp_mul_c(c1, y0, p, &mut counters), c0, p),
                p,
            );
            let u1_mon = fp_mul_c(lin, inv_c2[j], p, &mut counters);
            let u0_mon = fp_mul_c(cst, inv_c2[j], p, &mut counters);

            lll_calls += 1;
            let roots = fast_hg_3x3_quad_i128(p, u1_mon, u0_mon, x_bound, &mut counters);
            for t in roots {
                let y_hit = ((y0 as i64 + t).rem_euclid(p as i64)) as u64;
                counters.table_ops += 1;
                if let Some(&k) = fb_by_y.get(&y_hit) {
                    let u2_entry = t2[idx2];
                    // Check signs of U2 and B_k in R' = sgn_u2 * U2 + sgn_bk * B_k:
                    let mut matched: Option<(i32, i32)> = None;
                    for sgn_u2 in [1i32, -1i32] {
                        let u2_term = if sgn_u2 > 0 {
                            u2_entry.pt
                        } else {
                            ed.neg(u2_entry.pt)
                        };
                        let rem = ed.add_counted(r_prime, ed.neg(u2_term), &mut counters);
                        if rem == fb[k] {
                            matched = Some((sgn_u2, 1));
                            break;
                        } else if rem == ed.neg(fb[k]) {
                            matched = Some((sgn_u2, -1));
                            break;
                        }
                    }
                    if let Some((sgn_u2, sgn_bk)) = matched {
                        let rel = Relation::from_signed_indices(
                            &[
                                (u1_entry.i1, u1_entry.s1),
                                (u1_entry.i2, u1_entry.s2),
                                (u2_entry.i1, sgn_u2 * u2_entry.s1),
                                (u2_entry.i2, sgn_u2 * u2_entry.s2),
                                (k, sgn_bk),
                            ],
                            mod_neg(a_cur, r),
                            mod_neg(b_cur, r),
                            r,
                        );
                        rels += 1;
                        if let Some(x_rec) = echelon.insert(rel, &mut counters) {
                            let wall_ns = t_start.elapsed().as_nanos() as u64;
                            let mont = MontCurve::from_edwards(ed);
                            let weier = WeierCurve::from_montgomery(&mont);
                            let ok = ed.scalar_mul_raw(x_rec, g) == q
                                && mont.scalar_mul_raw(x_rec, mont.map_edwards_pt(g))
                                    == mont.map_edwards_pt(q)
                                && weier.scalar_mul_raw(
                                    x_rec,
                                    weier.map_montgomery_pt(mont.map_edwards_pt(g), &mont),
                                ) == weier.map_montgomery_pt(mont.map_edwards_pt(q), &mont);
                            return SingleSolveMetrics {
                                recovered_x: x_rec,
                                verified_all_models: ok,
                                cold_ops30: counters.ops30(),
                                cold_wall_ns: wall_ns,
                                probes_or_steps: lll_calls,
                                relations_collected: rels,
                                fb_plus_t2_entries: total_entries,
                                pure_ic_ratio,
                            };
                        }
                    }
                }
            }
        }
    }
    panic!("solve_edwards_coppersmith_s3 hit max_probes safety bound");
}

/// 5. `cyclefree_pollard_rho`: `W = 16`, `32`-branch Montgomery-batched distinguished-point Pollard
///    rho on `E_W(F_p)` with explicit bounded `max_trail` + fruitless-cycle reseed escape.
pub fn solve_cyclefree_pollard_rho(
    ed: &EdCurve,
    g_ed: EdPoint,
    q_ed: EdPoint,
    seed: u64,
) -> SingleSolveMetrics {
    const R_STEPS: usize = 32;
    const W: usize = 16;

    let t_start = Instant::now();
    let mut counters = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let mont = MontCurve::from_edwards(ed);
    let weier = WeierCurve::from_montgomery(&mont);
    let p = weier.p;
    let r = weier.r;
    let g = weier
        .map_montgomery_pt(mont.map_edwards_pt(g_ed), &mont)
        .unwrap();
    let q = weier
        .map_montgomery_pt(mont.map_edwards_pt(q_ed), &mont)
        .unwrap();

    let mut step_tab: Vec<(u64, u64, u64, u64)> = Vec::with_capacity(R_STEPS);
    while step_tab.len() < R_STEPS {
        let u = rng.next_range(r - 1) + 1;
        let v = rng.next_range(r - 1) + 1;
        counters.fp_mul += 100;
        if let Some((sx, sy)) = weier.add_counted(
            weier.scalar_mul_raw(u, Some(g)),
            weier.scalar_mul_raw(v, Some(q)),
            &mut counters,
        ) {
            step_tab.push((sx, sy, u, v));
        }
    }

    let spawn = |rng_s: &mut SplitMix64, c: &mut OpCounters| -> (u64, u64, u64, u64) {
        loop {
            let a = rng_s.next_range(r - 1) + 1;
            let b = rng_s.next_range(r - 1) + 1;
            c.fp_mul += 100;
            if let Some((wx, wy)) = weier.add_counted(
                weier.scalar_mul_raw(a, Some(g)),
                weier.scalar_mul_raw(b, Some(q)),
                c,
            ) {
                return (wx, wy, a, b);
            }
        }
    };

    let mut xs = [0u64; W];
    let mut ys = [0u64; W];
    let mut a_s = [0u64; W];
    let mut b_s = [0u64; W];
    let mut trails = [0u64; W];
    for j in 0..W {
        let (wx, wy, wa, wb) = spawn(&mut rng, &mut counters);
        xs[j] = wx;
        ys[j] = wy;
        a_s[j] = wa;
        b_s[j] = wb;
    }

    let dp_mask = (1u64 << ed.dp_bits) - 1;
    let max_trail = 20u64 * (1u64 << ed.dp_bits);
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new();
    let mut chosen = [0usize; W];
    let mut dens = [0u64; W];
    let mut prefix = [0u64; W];
    let mut invs = [0u64; W];
    let mut steps_count = 0u64;

    for _ in 0..500_000u64 {
        for j in 0..W {
            let mut z = xs[j].wrapping_mul(0x9E37_79B9_7F4A_7C15);
            z ^= z >> 30;
            let idx = (z as usize) & (R_STEPS - 1);
            chosen[j] = idx;
            dens[j] = mod_sub(step_tab[idx].0, xs[j], p);
        }
        batch_inv_fp(&dens, &mut prefix, &mut invs, p, &mut counters);

        for j in 0..W {
            steps_count += 1;
            let (stx, sty, stu, stv) = step_tab[chosen[j]];
            if dens[j] == 0 {
                if let Some((nx, ny)) =
                    weier.add_counted(Some((xs[j], ys[j])), Some((stx, sty)), &mut counters)
                {
                    xs[j] = nx;
                    ys[j] = ny;
                    a_s[j] = mod_add(a_s[j], stu, r);
                    b_s[j] = mod_add(b_s[j], stv, r);
                } else {
                    let (nx, ny, na, nb) = spawn(&mut rng, &mut counters);
                    xs[j] = nx;
                    ys[j] = ny;
                    a_s[j] = na;
                    b_s[j] = nb;
                    trails[j] = 0;
                    continue;
                }
            } else {
                let lam = fp_mul_c(mod_sub(sty, ys[j], p), invs[j], p, &mut counters);
                let nx = mod_sub(
                    mod_sub(fp_sqr_c(lam, p, &mut counters), xs[j], p),
                    stx,
                    p,
                );
                let ny = mod_sub(
                    fp_mul_c(lam, mod_sub(xs[j], nx, p), p, &mut counters),
                    ys[j],
                    p,
                );
                xs[j] = nx;
                ys[j] = ny;
                a_s[j] = mod_add(a_s[j], stu, r);
                b_s[j] = mod_add(b_s[j], stv, r);
            }

            trails[j] += 1;
            if (xs[j] & dp_mask) == 0 {
                counters.table_ops += 1;
                if let Some(&(y0, a0, b0)) = dp_table.get(&xs[j]) {
                    let (ae, be) = if ys[j] == y0 {
                        (a_s[j], b_s[j])
                    } else {
                        (mod_neg(a_s[j], r), mod_neg(b_s[j], r))
                    };
                    let db = mod_sub(b0, be, r);
                    if db == 0 {
                        // Fruitless cycle escape: re-randomize walker immediately!
                        let (nx, ny, na, nb) = spawn(&mut rng, &mut counters);
                        xs[j] = nx;
                        ys[j] = ny;
                        a_s[j] = na;
                        b_s[j] = nb;
                        trails[j] = 0;
                    } else {
                        let da = mod_sub(ae, a0, r);
                        counters.fr_inv += 1;
                        counters.fr_mul += 1;
                        let x_rec = mod_mul(da, mod_inv(db, r), r);
                        let wall_ns = t_start.elapsed().as_nanos() as u64;
                        let ok = ed.scalar_mul_raw(x_rec, g_ed) == q_ed
                            && mont.scalar_mul_raw(x_rec, mont.map_edwards_pt(g_ed))
                                == mont.map_edwards_pt(q_ed)
                            && weier.scalar_mul_raw(x_rec, Some(g)) == Some(q);
                        return SingleSolveMetrics {
                            recovered_x: x_rec,
                            verified_all_models: ok,
                            cold_ops30: counters.ops30(),
                            cold_wall_ns: wall_ns,
                            probes_or_steps: steps_count,
                            relations_collected: dp_table.len() as u64,
                            fb_plus_t2_entries: dp_table.len(),
                            pure_ic_ratio: 0.0,
                        };
                    }
                } else {
                    dp_table.insert(xs[j], (ys[j], a_s[j], b_s[j]));
                    trails[j] = 0;
                }
            } else if trails[j] >= max_trail {
                // Bounded DP-free cycle escape!
                let (nx, ny, na, nb) = spawn(&mut rng, &mut counters);
                xs[j] = nx;
                ys[j] = ny;
                a_s[j] = na;
                b_s[j] = nb;
                trails[j] = 0;
            }
        }
    }
    panic!("solve_cyclefree_pollard_rho hit max_rounds safety bound");
}

/// Standard `eval_point(e, g, q)` entrypoint solving blind prime-subgroup ECDLP on `EdCurve`.
#[allow(dead_code)]
pub fn eval_point(e: &EdCurve, g: EdPoint, q: EdPoint) -> u64 {
    solve_edwards_m5_ic(e, g, q, 8, 0x4E57_5355_4D32_3241).recovered_x
}
