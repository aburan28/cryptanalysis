//! Exact and projective-pencil Hough maximal subset agreement censuses:
//! - Exact bivariate linear `A(1)` (`k mod p == c_0 + c_1 x + c_2 y`)
//! - Exact univariate `A_x(1)`, `A_x(2)`, `A_x(3)` (`p <= 1009`), `A_x(4)` (`p == 101`)
//!   and deterministic `(d+1)`-tuple 1D slope Hough voting (`d in {3, 4}`)
//! - Exact implicit bilinear `A_alg(1, 1)` and projective `P^1(F_p)`-pencil 1D Hough
//!   voting for `A_alg(2, 1)`, `A_alg(1, 2)`, and `A_alg(2, 2)`.

use std::sync::atomic::{AtomicUsize, Ordering};

use crate::fp::{FpTables, SplitMix64};

const MAX_P: usize = 2054;
const WORKER_CAP: usize = 64;

#[inline]
fn worker_count(n_tasks: usize) -> usize {
    std::thread::available_parallelism()
        .map(|v| v.get().min(WORKER_CAP))
        .unwrap_or(8)
        .min(n_tasks.max(1))
}

/// Collapse `(x_i, k_i mod p)` into distinct `(x, k)` pairs with multiplicity (`1` or `2`).
/// Because any single-valued polynomial `Y = f(X)` evaluates to one value per `x`, no polynomial
/// graph can contain `(x, k1)` and `(x, k2)` with `k1 != k2`; two points on the same `x`-fiber
/// agree simultaneously with `f(X)` iff `k1 == k2 (mod p)`.
#[derive(Clone, Debug)]
pub struct WeightedPoints {
    pub x: Vec<u16>,
    pub k: Vec<u16>,
    pub mult: Vec<u16>,
}

impl WeightedPoints {
    pub fn from_graph(p: u16, xs: &[u16], logs: &[u32]) -> Self {
        let pu = p as u32;
        let mut triples: Vec<(u16, u16)> = xs
            .iter()
            .zip(logs.iter())
            .map(|(&x, &l)| (x, (l % pu) as u16))
            .collect();
        triples.sort_unstable();
        let mut x = Vec::with_capacity(triples.len());
        let mut k = Vec::with_capacity(triples.len());
        let mut mult = Vec::with_capacity(triples.len());
        for (xi, ki) in triples {
            if let Some(last_idx) = x.len().checked_sub(1) {
                if x[last_idx] == xi && k[last_idx] == ki {
                    mult[last_idx] += 1;
                    continue;
                }
            }
            x.push(xi);
            k.push(ki);
            mult.push(1);
        }
        Self { x, k, mult }
    }
}

/// Check whether `(xs, ys, logs)` consists of negation pairs `(x, y, k)` and `(x, -y, S - k) mod p`
/// at symmetric indices `i` and `m - 1 - i` (always true on `Gamma_E` and pairing-preserving `Gamma_perm`).
/// When true, `(c_0, c_1, c_2) <-> (S - c_0, -c_1, +c_2) mod p` is an exact agreement-preserving bijection,
/// so sweeping `c_1 in 0..=(p / 2)` finds the exact global maximum over all `F_p^3`!
fn is_negation_paired_graph(p: u16, xs: &[u16], ys: &[u16], k_mod: &[u16]) -> bool {
    let m = xs.len();
    if !m.is_multiple_of(2) || m == 0 {
        return false;
    }
    let s0 = (k_mod[0] + k_mod[m - 1]) % p;
    for i in 0..(m / 2) {
        let j = m - 1 - i;
        if xs[i] != xs[j]
            || !(ys[i] + ys[j]).is_multiple_of(p)
            || (k_mod[i] + k_mod[j]) % p != s0
        {
            return false;
        }
    }
    true
}

fn eval_a1_c2_slice(
    p: u16,
    xs: &[u16],
    ys: &[u16],
    k_mod: &[u16],
    c2_start: u16,
    c2_end: u16,
    c1_limit: u16,
) -> (u16, [u16; 3]) {
    let pu = p as usize;
    let m = xs.len();
    let mut best = 0u16;
    let mut best_coeff = [0u16; 3];
    let mut rem = vec![0u16; m];
    let mut hist = [0u16; MAX_P];

    for c2 in c2_start..c2_end {
        for i in 0..m {
            let c2y = (((c2 as u32) * (ys[i] as u32)) % (p as u32)) as u16;
            rem[i] = if k_mod[i] >= c2y {
                k_mod[i] - c2y
            } else {
                k_mod[i] + p - c2y
            };
        }
        for c1 in 0..c1_limit {
            hist[..pu].fill(0);
            for i in 0..m {
                let r = rem[i];
                hist[r as usize] += 1;
                let xi = xs[i];
                rem[i] = if r >= xi { r - xi } else { r + p - xi };
            }
            let row_max = hist[..pu].iter().copied().max().unwrap_or(0);
            if row_max > best {
                best = row_max;
                let c0 = hist[..pu].iter().position(|&v| v == row_max).unwrap_or(0);
                best_coeff = [c0 as u16, c1, c2];
            }
        }
    }
    (best, best_coeff)
}

/// Exact global maximum bivariate linear agreement:
/// `A(1) = max_{(c_0, c_1, c_2) in F_p^3} |{i : logs[i] mod p == c_0 + c_1 xs[i] + c_2 ys[i]}|`.
pub fn exact_bivariate_a1(
    fp: &FpTables,
    xs: &[u16],
    ys: &[u16],
    logs: &[u32],
    use_threads: bool,
) -> (u16, [u16; 3]) {
    let p = fp.p;
    let pu = p as usize;
    assert!(pu < MAX_P);
    let k_mod: Vec<u16> = logs.iter().map(|&l| (l % fp.p_u32) as u16).collect();
    let c1_limit = if is_negation_paired_graph(p, xs, ys, &k_mod) {
        (p / 2) + 1
    } else {
        p
    };

    if !use_threads || p <= 101 {
        return eval_a1_c2_slice(p, xs, ys, &k_mod, 0, p, c1_limit);
    }

    let next_c2 = AtomicUsize::new(0);
    let n_workers = worker_count(pu);
    std::thread::scope(|s| {
        let next_ref = &next_c2;
        let k_ref = &k_mod;
        let mut handles = Vec::with_capacity(n_workers);
        for _ in 0..n_workers {
            handles.push(s.spawn(move || {
                let mut local_best = 0u16;
                let mut local_coeff = [0u16; 3];
                loop {
                    let start = next_ref.fetch_add(8, Ordering::Relaxed);
                    if start >= pu {
                        break;
                    }
                    let end = (start + 8).min(pu);
                    let (cnt, coeff) =
                        eval_a1_c2_slice(p, xs, ys, k_ref, start as u16, end as u16, c1_limit);
                    if cnt > local_best {
                        local_best = cnt;
                        local_coeff = coeff;
                    }
                }
                (local_best, local_coeff)
            }));
        }
        let mut best = 0u16;
        let mut best_coeff = [0u16; 3];
        for h in handles {
            let (cnt, coeff) = h.join().expect("thread join");
            if cnt > best {
                best = cnt;
                best_coeff = coeff;
            }
        }
        (best, best_coeff)
    })
}

/// Batch exact `A(1)` across `[Gamma_E, Gamma_perm_0, ..., Gamma_perm_{R-1}]` using a single
/// 64-worker dynamic work-stealing pool over `(graph_idx, c2_chunk)`.
pub fn exact_bivariate_a1_batch(
    fp: &FpTables,
    xs: &[u16],
    ys: &[u16],
    logs_batch: &[&[u32]],
) -> (Vec<u16>, [u16; 3]) {
    let p = fp.p;
    let pu = p as usize;
    let n_graphs = logs_batch.len();
    let k_mods: Vec<Vec<u16>> = logs_batch
        .iter()
        .map(|&l| l.iter().map(|&v| (v % fp.p_u32) as u16).collect())
        .collect();
    let c1_limits: Vec<u16> = k_mods
        .iter()
        .map(|km| {
            if is_negation_paired_graph(p, xs, ys, km) {
                (p / 2) + 1
            } else {
                p
            }
        })
        .collect();

    let chunk_size = 8usize;
    let chunks_per_graph = pu.div_ceil(chunk_size);
    let total_tasks = n_graphs * chunks_per_graph;
    let next_task = AtomicUsize::new(0);
    let n_workers = worker_count(total_tasks);

    let per_worker: Vec<Vec<(u16, [u16; 3])>> = std::thread::scope(|s| {
        let next_ref = &next_task;
        let k_mods_ref = &k_mods;
        let c1_lim_ref = &c1_limits;
        let mut handles = Vec::with_capacity(n_workers);
        for _ in 0..n_workers {
            handles.push(s.spawn(move || {
                let mut local = vec![(0u16, [0u16; 3]); n_graphs];
                loop {
                    let task = next_ref.fetch_add(1, Ordering::Relaxed);
                    if task >= total_tasks {
                        break;
                    }
                    let g_idx = task / chunks_per_graph;
                    let c_idx = task % chunks_per_graph;
                    let c2_start = (c_idx * chunk_size) as u16;
                    let c2_end = ((c_idx + 1) * chunk_size).min(pu) as u16;
                    let (cnt, coeff) = eval_a1_c2_slice(
                        p,
                        xs,
                        ys,
                        &k_mods_ref[g_idx],
                        c2_start,
                        c2_end,
                        c1_lim_ref[g_idx],
                    );
                    if cnt > local[g_idx].0 {
                        local[g_idx] = (cnt, coeff);
                    }
                }
                local
            }));
        }
        handles.into_iter().map(|h| h.join().expect("a1 batch")).collect()
    });

    let mut bests = vec![0u16; n_graphs];
    let mut ec_witness = [0u16; 3];
    for w_res in per_worker {
        for g_idx in 0..n_graphs {
            if w_res[g_idx].0 > bests[g_idx] {
                bests[g_idx] = w_res[g_idx].0;
                if g_idx == 0 {
                    ec_witness = w_res[0].1;
                }
            }
        }
    }
    (bests, ec_witness)
}

/// Exact `O(n^2)` 2D collinear Hough pair-slope voting for univariate `A_x(1)`:
/// `max_{(c_0, c_1) in F_p^2} |{i : logs[i] mod p == c_0 + c_1 xs[i]}|`.
pub fn exact_univariate_ax1_hough(fp: &FpTables, xs: &[u16], logs: &[u32]) -> u16 {
    let p = fp.p;
    let pu = p as usize;
    let wp = WeightedPoints::from_graph(p, xs, logs);
    let u = wp.x.len();
    if u == 0 {
        return 0;
    }

    // Constant polynomials c_1 = 0
    let mut const_hist = [0u16; MAX_P];
    let mut best = 0u16;
    for i in 0..u {
        const_hist[wp.k[i] as usize] += wp.mult[i];
        best = best.max(const_hist[wp.k[i] as usize]);
    }

    let mut slope_hist = [0u16; MAX_P];
    for a in 0..u {
        if wp.mult[a] as usize + (u - 1 - a) * 2 <= best as usize {
            continue;
        }
        slope_hist[..pu].fill(0);
        let xa = wp.x[a] as usize;
        let ka = wp.k[a];
        let mut local_max = 0u16;
        for b in (a + 1)..u {
            let xb = wp.x[b] as usize;
            if xb == xa {
                continue;
            }
            let dk = if wp.k[b] >= ka {
                wp.k[b] - ka
            } else {
                wp.k[b] + p - ka
            };
            let inv_dx = fp.inv_diff[xb * pu + xa];
            let slope = (((dk as u32) * (inv_dx as u32)) % fp.p_u32) as usize;
            let val = slope_hist[slope] + wp.mult[b];
            slope_hist[slope] = val;
            if val > local_max {
                local_max = val;
            }
        }
        best = best.max(wp.mult[a] + local_max);
    }
    best
}

/// Exact univariate quadratic `A_x(2)` via division-free `(c_2, c_1)` accumulator sweep.
pub fn exact_univariate_ax2(
    fp: &FpTables,
    xs: &[u16],
    logs: &[u32],
    use_threads: bool,
) -> u16 {
    let x_sq: Vec<u16> = xs.iter().map(|&x| fp.mul(x, x)).collect();
    exact_bivariate_a1(fp, xs, &x_sq, logs, use_threads).0
}

/// Batch exact univariate quadratic `A_x(2)` across `[Gamma_E, Gamma_perm_0..R-1]` on 64 workers.
/// Note `(x, x^2, k)` and `(x, x^2, S - k)` does NOT negate `x^2`, so `exact_bivariate_a1_batch`
/// automatically detects `!(x^2 + x^2).is_multiple_of(p)` and sweeps full `c_1 in 0..p` while
/// we exploit `f(X) <-> S - f(X)` to halve `c_2 in 0..=(p/2)` when 2-to-1 fiber sums are constant!
pub fn exact_univariate_ax2_batch(
    fp: &FpTables,
    xs: &[u16],
    logs_batch: &[&[u32]],
) -> Vec<u16> {
    let p = fp.p;
    let pu = p as usize;
    let n_graphs = logs_batch.len();
    let x_sq: Vec<u16> = xs.iter().map(|&x| fp.mul(x, x)).collect();
    let k_mods: Vec<Vec<u16>> = logs_batch
        .iter()
        .map(|&l| l.iter().map(|&v| (v % fp.p_u32) as u16).collect())
        .collect();
    // On any graph where (xs[i], xs[m-1-i]) share x and k_mod[i] + k_mod[m-1-i] == const (mod p),
    // f(X) = c0 + c1 X + c2 X^2 and (const - f(X)) = (const - c0) + (-c1) X + (-c2) X^2 have
    // identical agreement counts, so c2 in 0..=(p/2) with full c1 in 0..p is 100% globally exact!
    let c2_caps: Vec<usize> = k_mods
        .iter()
        .map(|km| {
            let m = xs.len();
            if m.is_multiple_of(2) && m > 0 {
                let s0 = (km[0] + km[m - 1]) % p;
                let paired = (0..(m / 2)).all(|i| {
                    let j = m - 1 - i;
                    xs[i] == xs[j] && (km[i] + km[j]) % p == s0
                });
                if paired { (pu / 2) + 1 } else { pu }
            } else {
                pu
            }
        })
        .collect();

    let chunk_size = 8usize;
    let chunks_per_graph = pu.div_ceil(chunk_size);
    let total_tasks = n_graphs * chunks_per_graph;
    let next_task = AtomicUsize::new(0);
    let n_workers = worker_count(total_tasks);

    let per_worker: Vec<Vec<u16>> = std::thread::scope(|s| {
        let next_ref = &next_task;
        let x_sq_ref = &x_sq;
        let k_mods_ref = &k_mods;
        let c2_caps_ref = &c2_caps;
        let mut handles = Vec::with_capacity(n_workers);
        for _ in 0..n_workers {
            handles.push(s.spawn(move || {
                let mut local = vec![0u16; n_graphs];
                loop {
                    let task = next_ref.fetch_add(1, Ordering::Relaxed);
                    if task >= total_tasks {
                        break;
                    }
                    let g_idx = task / chunks_per_graph;
                    let c_idx = task % chunks_per_graph;
                    let c2_cap = c2_caps_ref[g_idx];
                    let c2_start = c_idx * chunk_size;
                    if c2_start >= c2_cap {
                        continue;
                    }
                    let c2_end = ((c_idx + 1) * chunk_size).min(c2_cap);
                    let (cnt, _) = eval_a1_c2_slice(
                        p,
                        xs,
                        x_sq_ref,
                        &k_mods_ref[g_idx],
                        c2_start as u16,
                        c2_end as u16,
                        p,
                    );
                    if cnt > local[g_idx] {
                        local[g_idx] = cnt;
                    }
                }
                local
            }));
        }
        handles.into_iter().map(|h| h.join().expect("ax2 batch")).collect()
    });

    let mut bests = vec![0u16; n_graphs];
    for w_res in per_worker {
        for g_idx in 0..n_graphs {
            if w_res[g_idx] > bests[g_idx] {
                bests[g_idx] = w_res[g_idx];
            }
        }
    }
    bests
}

/// Exact 3-tuple Lagrange interpolation voting for `A_x(2)` (used for small-`p` unit cross-check).
#[cfg(test)]
pub fn exact_univariate_ax2_tuple_voting(fp: &FpTables, xs: &[u16], logs: &[u32]) -> u16 {
    let p = fp.p;
    let pu = p as usize;
    let wp = WeightedPoints::from_graph(p, xs, logs);
    let u = wp.x.len();
    let mut best = exact_univariate_ax1_hough(fp, xs, logs);

    let mut w = vec![0u16; u];
    let mut slope_hist = [0u16; MAX_P];
    for a in 0..u {
        let xa = wp.x[a] as usize;
        let ka = wp.k[a];
        for b in (a + 1)..u {
            let xb = wp.x[b] as usize;
            if xb == xa {
                continue;
            }
            let inv_ba = fp.inv_diff[xb * pu + xa];
            let slope_ab = fp.mul(fp.sub(wp.k[b], ka), inv_ba);
            for (t, wt_slot) in w.iter_mut().enumerate().take(u).skip(b + 1) {
                let xt = wp.x[t] as usize;
                if xt == xa || xt == xb {
                    continue;
                }
                let l_ab = fp.add(ka, fp.mul(slope_ab, fp.sub(wp.x[t], wp.x[a])));
                let num = fp.sub(wp.k[t], l_ab);
                let inv_den = fp.mul(fp.inv_diff[xt * pu + xa], fp.inv_diff[xt * pu + xb]);
                *wt_slot = fp.mul(num, inv_den);
            }
            slope_hist[..pu].fill(0);
            let mut local_max = 0u16;
            for (t, &wt_val) in w.iter().enumerate().take(u).skip(b + 1) {
                let xt = wp.x[t] as usize;
                if xt == xa || xt == xb {
                    continue;
                }
                let bin = wt_val as usize;
                let val = slope_hist[bin] + wp.mult[t];
                slope_hist[bin] = val;
                if val > local_max {
                    local_max = val;
                }
            }
            best = best.max(wp.mult[a] + wp.mult[b] + local_max);
        }
    }
    best
}

struct TwoToOneFibers {
    fx: Vec<u16>,
    fk0: Vec<u16>,
    fk1: Vec<u16>,
    const_sum: bool,
}

/// Build sorted distinct-`x` 2-point fibers `(x_f, k_pos, k_neg)` when `xs` partitions into
/// `(n - 1) / 2` affine elliptic 2-to-1 `x`-fibers (always true on odd-prime-order `E(F_p)*`).
fn build_two_to_one_fibers(p: u16, xs: &[u16], logs: &[u32]) -> Option<TwoToOneFibers> {
    let m = xs.len();
    if !m.is_multiple_of(2) || m == 0 {
        return None;
    }
    let pu = p as u32;
    let mut pairs: Vec<(u16, u16)> = xs
        .iter()
        .zip(logs.iter())
        .map(|(&x, &l)| (x, (l % pu) as u16))
        .collect();
    pairs.sort_unstable_by_key(|&(x, _)| x);

    let nx = m / 2;
    let mut fx = Vec::with_capacity(nx);
    let mut fk0 = Vec::with_capacity(nx);
    let mut fk1 = Vec::with_capacity(nx);
    let sum0 = (pairs[0].1 + pairs[1].1) % p;
    let mut const_fiber_sum = true;

    for f in 0..nx {
        let (x0, k0) = pairs[2 * f];
        let (x1, k1) = pairs[2 * f + 1];
        if x0 != x1 || (f > 0 && x0 == fx[f - 1]) {
            return None;
        }
        if (k0 + k1) % p != sum0 {
            const_fiber_sum = false;
        }
        fx.push(x0);
        fk0.push(k0);
        fk1.push(k1);
    }
    Some(TwoToOneFibers {
        fx,
        fk0,
        fk1,
        const_sum: const_fiber_sum,
    })
}

/// Batch exact `A_x(3)` across a slice of graphs `logs_batch[0..G]` sharing the same `xs`,
/// flattening `(graph_idx, alpha)` tasks across up to `64` dynamic work-stealing threads and
/// fusing both third-anchor branch signs `(wc0, wc1)` into a single `tau` pass over `1 KiB` `u8`
/// L1 histograms (`saturating_add(1)`, paired with GS list-decoding when any bin reaches `>= 250`).
pub fn exact_univariate_ax3_batch(
    fp: &FpTables,
    xs: &[u16],
    logs_batch: &[&[u32]],
    base_ax2_batch: &[u16],
) -> Vec<u16> {
    let p = fp.p;
    let pu = p as usize;
    let n_graphs = logs_batch.len();
    assert_eq!(n_graphs, base_ax2_batch.len());

    let mut fibers = Vec::with_capacity(n_graphs);
    for &logs in logs_batch {
        if let Some(fib) = build_two_to_one_fibers(p, xs, logs) {
            fibers.push(fib);
        } else {
            // Fallback for non-paired input
            return logs_batch
                .iter()
                .map(|&l| exact_univariate_ax3(fp, xs, l, true))
                .collect();
        }
    }
    let nx = fibers[0].fx.len();
    if nx < 4 || pu > 1024 {
        return logs_batch
            .iter()
            .map(|&l| exact_univariate_ax3(fp, xs, l, true))
            .collect();
    }

    // Shared fiber abscissas & fiber-to-fiber inverse table across all graphs in batch!
    let fx = &fibers[0].fx;
    let mut f_inv = vec![0u16; nx * nx];
    for g in 0..nx {
        let xg = fx[g] as usize;
        for t in (g + 1)..nx {
            let xt = fx[t] as usize;
            f_inv[g * nx + t] = fp.inv_diff[xg * pu + xt];
        }
    }
    let f_mults: Vec<Vec<u16>> = fibers
        .iter()
        .map(|fib| {
            (0..nx)
                .map(|f| if fib.fk0[f] == fib.fk1[f] { 2 } else { 1 })
                .collect()
        })
        .collect();

    let n_anchors = nx - 3;
    let total_tasks = n_graphs * n_anchors;
    let next_task = AtomicUsize::new(0);
    let best_per_graph: Vec<AtomicUsize> = base_ax2_batch
        .iter()
        .map(|&b| AtomicUsize::new(b as usize))
        .collect();
    let n_workers = worker_count(total_tasks);

    std::thread::scope(|s| {
        let next_ref = &next_task;
        let best_ref = &best_per_graph;
        let fibers_ref = &fibers;
        let f_inv_ref = &f_inv;
        let f_mults_ref = &f_mults;

        for _ in 0..n_workers {
            s.spawn(move || {
                let mut w0 = vec![0u16; nx];
                let mut w1 = vec![0u16; nx];
                let mut hist0_u8 = [0u8; 1024];
                let mut hist1_u8 = [0u8; 1024];
                let mut hist0 = [0u16; 1024];
                let mut hist1 = [0u16; 1024];
                let mut touched0 = [0u16; 64];
                let mut touched1 = [0u16; 64];

                loop {
                    let task = next_ref.fetch_add(1, Ordering::Relaxed);
                    if task >= total_tasks {
                        break;
                    }
                    let g_idx = task / n_anchors;
                    let alpha = task % n_anchors;
                    let fib = &fibers_ref[g_idx];
                    let f_mult = &f_mults_ref[g_idx];
                    let mut local_best = best_ref[g_idx].load(Ordering::Relaxed) as u16;

                    let xa = fx[alpha];
                    let ma = f_mult[alpha];
                    let inv_alpha = &f_inv_ref[alpha * nx..(alpha + 1) * nx];
                    let sa_limit = if fib.const_sum { 1usize } else { 2usize };

                    for sa in 0..sa_limit {
                        if sa == 1 && fib.fk1[alpha] == fib.fk0[alpha] {
                            continue;
                        }
                        let ka = if sa == 0 { fib.fk0[alpha] } else { fib.fk1[alpha] };
                        for beta in (alpha + 1)..(nx - 2) {
                            let xb = fx[beta];
                            let mb = f_mult[beta];
                            let inv_ab = fp.inv_diff[(xb as usize) * pu + (xa as usize)];
                            let inv_beta = &f_inv_ref[beta * nx..(beta + 1) * nx];

                            for sb in 0..2 {
                                if sb == 1 && fib.fk1[beta] == fib.fk0[beta] {
                                    continue;
                                }
                                let kb = if sb == 0 { fib.fk0[beta] } else { fib.fk1[beta] };
                                let slope_ab = fp.mul(fp.sub(kb, ka), inv_ab);

                                for tau in (beta + 1)..nx {
                                    let xt = fx[tau];
                                    let l_ab = fp.add(ka, fp.mul(slope_ab, fp.sub(xt, xa)));
                                    let inv_den = fp.mul(inv_alpha[tau], inv_beta[tau]);
                                    w0[tau] = fp.mul(fp.sub(fib.fk0[tau], l_ab), inv_den);
                                    w1[tau] = fp.mul(fp.sub(fib.fk1[tau], l_ab), inv_den);
                                }

                                for gamma in (beta + 1)..(nx - 1) {
                                    let mc = f_mult[gamma];
                                    let rem_fibers = nx - 1 - gamma;
                                    if (ma + mb + mc) as usize + rem_fibers
                                        < local_best as usize
                                    {
                                        break;
                                    }
                                    let inv_gamma = &f_inv_ref[gamma * nx..(gamma + 1) * nx];
                                    let wc0 = w0[gamma];
                                    let wc1 = w1[gamma];
                                    let both_c = fib.fk0[gamma] != fib.fk1[gamma];

                                    let nwc0 = (p - wc0) as u32;
                                    if both_c {
                                        let delta_c = (if wc0 >= wc1 {
                                            wc0 - wc1
                                        } else {
                                            wc0 + p - wc1
                                        }) as usize;
                                        let dc_row = &fp.mul_table[delta_c * pu..(delta_c + 1) * pu];

                                        if rem_fibers <= 24 {
                                            let mut nt = 0usize;
                                            let mut max0 = 0u8;
                                            let mut max1 = 0u8;
                                            for tau in (gamma + 1)..nx {
                                                let inv_u = inv_gamma[tau] as usize;
                                                let inv = inv_u as u32;
                                                let b00 = fp.reduce_prod(((w0[tau] as u32) + nwc0) * inv);
                                                let b01 = fp.reduce_prod(((w1[tau] as u32) + nwc0) * inv);
                                                let sh = dc_row[inv_u];
                                                let s10 = b00 + sh;
                                                let s11 = b01 + sh;
                                                let b10 = if s10 >= p { s10 - p } else { s10 };
                                                let b11 = if s11 >= p { s11 - p } else { s11 };

                                                let v00 = hist0_u8[b00 as usize] + 1;
                                                hist0_u8[b00 as usize] = v00;
                                                max0 = max0.max(v00);
                                                let v01 = hist0_u8[b01 as usize] + 1;
                                                hist0_u8[b01 as usize] = v01;
                                                max0 = max0.max(v01);

                                                let v10 = hist1_u8[b10 as usize] + 1;
                                                hist1_u8[b10 as usize] = v10;
                                                max1 = max1.max(v10);
                                                let v11 = hist1_u8[b11 as usize] + 1;
                                                hist1_u8[b11 as usize] = v11;
                                                max1 = max1.max(v11);

                                                touched0[nt] = b00;
                                                touched0[nt + 1] = b01;
                                                touched1[nt] = b10;
                                                touched1[nt + 1] = b11;
                                                nt += 2;
                                            }
                                            for i in 0..nt {
                                                hist0_u8[touched0[i] as usize] = 0;
                                                hist1_u8[touched1[i] as usize] = 0;
                                            }
                                            let cand = ma + mb + mc + (max0.max(max1) as u16);
                                            if cand > local_best {
                                                local_best = cand;
                                            }
                                        } else if rem_fibers <= 250 {
                                            hist0_u8[..pu].fill(0);
                                            hist1_u8[..pu].fill(0);
                                            for tau in (gamma + 1)..nx {
                                                let inv_u = inv_gamma[tau] as usize;
                                                let inv = inv_u as u32;
                                                let b00 = fp.reduce_prod(((w0[tau] as u32) + nwc0) * inv);
                                                let b01 = fp.reduce_prod(((w1[tau] as u32) + nwc0) * inv);
                                                let sh = dc_row[inv_u];
                                                let s10 = b00 + sh;
                                                let s11 = b01 + sh;
                                                let b10 = if s10 >= p { s10 - p } else { s10 };
                                                let b11 = if s11 >= p { s11 - p } else { s11 };

                                                hist0_u8[b00 as usize] += 1;
                                                hist0_u8[b01 as usize] += 1;
                                                hist1_u8[b10 as usize] += 1;
                                                hist1_u8[b11 as usize] += 1;
                                            }
                                            let m0 = hist0_u8[..pu].iter().copied().max().unwrap_or(0);
                                            let m1 = hist1_u8[..pu].iter().copied().max().unwrap_or(0);
                                            let cand = ma + mb + mc + (m0.max(m1) as u16);
                                            if cand > local_best {
                                                local_best = cand;
                                            }
                                        } else {
                                            hist0[..pu].fill(0);
                                            hist1[..pu].fill(0);
                                            for tau in (gamma + 1)..nx {
                                                let inv_u = inv_gamma[tau] as usize;
                                                let inv = inv_u as u32;
                                                let b00 = fp.reduce_prod(((w0[tau] as u32) + nwc0) * inv);
                                                let b01 = fp.reduce_prod(((w1[tau] as u32) + nwc0) * inv);
                                                let sh = dc_row[inv_u];
                                                let s10 = b00 + sh;
                                                let s11 = b01 + sh;
                                                let b10 = if s10 >= p { s10 - p } else { s10 };
                                                let b11 = if s11 >= p { s11 - p } else { s11 };

                                                hist0[b00 as usize] += 1;
                                                hist0[b01 as usize] += 1;
                                                hist1[b10 as usize] += 1;
                                                hist1[b11 as usize] += 1;
                                            }
                                            let m0 = hist0[..pu].iter().copied().max().unwrap_or(0);
                                            let m1 = hist1[..pu].iter().copied().max().unwrap_or(0);
                                            let cand = ma + mb + mc + m0.max(m1);
                                            if cand > local_best {
                                                local_best = cand;
                                            }
                                        }
                                    } else {
                                        hist0[..pu].fill(0);
                                        for tau in (gamma + 1)..nx {
                                            let inv = inv_gamma[tau] as u32;
                                            let b00 = fp.reduce_prod(((w0[tau] as u32) + nwc0) * inv) as usize;
                                            let b01 = fp.reduce_prod(((w1[tau] as u32) + nwc0) * inv) as usize;
                                            hist0[b00] += 1;
                                            hist0[b01] += 1;
                                        }
                                        let m0 = hist0[..pu].iter().copied().max().unwrap_or(0);
                                        let cand = ma + mb + mc + m0;
                                        if cand > local_best {
                                            local_best = cand;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    best_ref[g_idx].fetch_max(local_best as usize, Ordering::Relaxed);
                }
            });
        }
    });

    best_per_graph
        .into_iter()
        .map(|a| a.into_inner() as u16)
        .collect()
}

/// Exact global maximum `A_x(3)` via fiber-contiguous 3-anchor divided-difference 1D slope Hough
/// voting (`O(C(n, 4))`), exploiting the exact negation-involution bijection `f(X) <-> (n - f(X)) mod p`
/// whenever every 2-to-1 `x`-fiber satisfies `k_0 + k_1 == const (mod p)`.
pub fn exact_univariate_ax3(
    fp: &FpTables,
    xs: &[u16],
    logs: &[u32],
    use_threads: bool,
) -> u16 {
    let p = fp.p;
    let pu = p as usize;
    let base_ax2 = exact_univariate_ax2(fp, xs, logs, false);

    if let Some(TwoToOneFibers {
        fx,
        fk0,
        fk1,
        const_sum,
    }) = build_two_to_one_fibers(p, xs, logs)
    {
        let nx = fx.len();
        if nx < 4 {
            return base_ax2;
        }
        // Precompute fiber-to-fiber inverse differences `f_inv[g * nx + t] = -(X_t - X_g)^{-1} mod p`
        let mut f_inv = vec![0u16; nx * nx];
        for g in 0..nx {
            let xg = fx[g] as usize;
            for t in (g + 1)..nx {
                let xt = fx[t] as usize;
                f_inv[g * nx + t] = fp.inv_diff[xg * pu + xt];
            }
        }
        let f_mult: Vec<u16> = (0..nx)
            .map(|f| if fk0[f] == fk1[f] { 2 } else { 1 })
            .collect();
        // When `k0 + k1 == const (mod p)` on every fiber, `f(X) <-> const - f(X)` bijects agreements
        // on branch 0 and branch 1 of the first anchor fiber `alpha`, so `sa = 0` suffices!
        let sa_limit = if const_sum { 1usize } else { 2usize };

        let eval_fiber_alpha = |alpha: usize| -> u16 {
            let mut local_best = base_ax2;
            let xa = fx[alpha];
            let ma = f_mult[alpha];
            let inv_alpha = &f_inv[alpha * nx..(alpha + 1) * nx];
            let mut w0 = vec![0u16; nx];
            let mut w1 = vec![0u16; nx];
            let mut hist = [0u16; MAX_P];
            let mut touched = vec![0usize; 2 * nx];

            for sa in 0..sa_limit {
                let ka = if sa == 0 { fk0[alpha] } else { fk1[alpha] };
                if sa == 1 && fk1[alpha] == fk0[alpha] {
                    continue;
                }
                for beta in (alpha + 1)..(nx - 2) {
                    let xb = fx[beta];
                    let mb = f_mult[beta];
                    let inv_ab = fp.inv_diff[(xb as usize) * pu + (xa as usize)];
                    let inv_beta = &f_inv[beta * nx..(beta + 1) * nx];

                    for sb in 0..2 {
                        if sb == 1 && fk1[beta] == fk0[beta] {
                            continue;
                        }
                        let kb = if sb == 0 { fk0[beta] } else { fk1[beta] };
                        let slope_ab = fp.mul(fp.sub(kb, ka), inv_ab);

                        for tau in (beta + 1)..nx {
                            let xt = fx[tau];
                            let l_ab = fp.add(ka, fp.mul(slope_ab, fp.sub(xt, xa)));
                            let inv_den = fp.mul(inv_alpha[tau], inv_beta[tau]);
                            w0[tau] = fp.mul(fp.sub(fk0[tau], l_ab), inv_den);
                            w1[tau] = fp.mul(fp.sub(fk1[tau], l_ab), inv_den);
                        }

                        for gamma in (beta + 1)..(nx - 1) {
                            let mc = f_mult[gamma];
                            let rem_fibers = nx - 1 - gamma;
                            if (ma + mb + mc) as usize + rem_fibers * 2 <= local_best as usize {
                                break;
                            }
                            let inv_gamma = &f_inv[gamma * nx..(gamma + 1) * nx];
                            let wc_pair = [w0[gamma], w1[gamma]];
                            let sc_limit = if fk0[gamma] == fk1[gamma] { 1 } else { 2 };
                            let use_sparse = rem_fibers * 4 < pu;

                            for &wc in &wc_pair[..sc_limit] {
                                let mut max_bin = 0u16;
                                if use_sparse {
                                    let mut nt = 0usize;
                                    for tau in (gamma + 1)..nx {
                                        let inv = inv_gamma[tau] as u32;
                                        let wt0 = w0[tau];
                                        let wt1 = w1[tau];
                                        let dw0 = if wt0 >= wc { wt0 - wc } else { wt0 + p - wc };
                                        let dw1 = if wt1 >= wc { wt1 - wc } else { wt1 + p - wc };
                                        let b0 = fp.reduce_prod((dw0 as u32) * inv) as usize;
                                        let b1 = fp.reduce_prod((dw1 as u32) * inv) as usize;
                                        let v0 = hist[b0] + 1;
                                        hist[b0] = v0;
                                        if v0 > max_bin {
                                            max_bin = v0;
                                        }
                                        let v1 = hist[b1] + 1;
                                        hist[b1] = v1;
                                        if v1 > max_bin {
                                            max_bin = v1;
                                        }
                                        touched[nt] = b0;
                                        touched[nt + 1] = b1;
                                        nt += 2;
                                    }
                                    for &b in &touched[..nt] {
                                        hist[b] = 0;
                                    }
                                } else {
                                    hist[..pu].fill(0);
                                    for tau in (gamma + 1)..nx {
                                        let inv = inv_gamma[tau] as u32;
                                        let wt0 = w0[tau];
                                        let wt1 = w1[tau];
                                        let dw0 = if wt0 >= wc { wt0 - wc } else { wt0 + p - wc };
                                        let dw1 = if wt1 >= wc { wt1 - wc } else { wt1 + p - wc };
                                        let b0 = fp.reduce_prod((dw0 as u32) * inv) as usize;
                                        let b1 = fp.reduce_prod((dw1 as u32) * inv) as usize;
                                        hist[b0] += 1;
                                        hist[b1] += 1;
                                    }
                                    max_bin = hist[..pu].iter().copied().max().unwrap_or(0);
                                }
                                let cand = ma + mb + mc + max_bin;
                                if cand > local_best {
                                    local_best = cand;
                                }
                            }
                        }
                    }
                }
            }
            local_best
        };

        let n_anchors = nx - 3;
        if !use_threads || nx <= 64 {
            let mut best = base_ax2;
            for alpha in 0..n_anchors {
                best = best.max(eval_fiber_alpha(alpha));
            }
            return best;
        }

        let next_alpha = AtomicUsize::new(0);
        let n_workers = worker_count(n_anchors);

        return std::thread::scope(|s| {
            let next_ref = &next_alpha;
            let mut handles = Vec::with_capacity(n_workers);
            for _ in 0..n_workers {
                handles.push(s.spawn(move || {
                    let mut best_t = base_ax2;
                    loop {
                        let alpha = next_ref.fetch_add(1, Ordering::Relaxed);
                        if alpha >= n_anchors {
                            break;
                        }
                        best_t = best_t.max(eval_fiber_alpha(alpha));
                    }
                    best_t
                }));
            }
            let mut best = base_ax2;
            for h in handles {
                best = best.max(h.join().expect("thread join"));
            }
            best
        });
    }

    // Fallback for non-paired arbitrary point sets
    let wp = WeightedPoints::from_graph(p, xs, logs);
    let u = wp.x.len();
    if u < 4 {
        return base_ax2;
    }
    let mut best = base_ax2;
    for a in 0..(u - 3) {
        for b in (a + 1)..(u - 2) {
            if wp.x[b] == wp.x[a] {
                continue;
            }
            for c in (b + 1)..(u - 1) {
                if wp.x[c] == wp.x[a] || wp.x[c] == wp.x[b] {
                    continue;
                }
                best = best.max(eval_newton_1d_pencil(fp, &wp, &[a, b, c]));
            }
        }
    }
    best
}

/// Helper: evaluate maximum agreement over a 1D Newton pencil passing through `d` distinct-`x`
/// anchor points `(ax[0..d], ak[0..d])`:
/// `f_c(X) = N_{d-1}(X) + c * prod_{j=0}^{d-1} (X - ax[j])` (`c in F_p`).
fn eval_newton_1d_pencil(
    fp: &FpTables,
    wp: &WeightedPoints,
    anchors_idx: &[usize],
) -> u16 {
    let d = anchors_idx.len();
    let pu = fp.p as usize;

    // Divided differences table `dd[j]` for anchors `0..d`
    let mut ax = [0u16; 6];
    let mut dd = [0u16; 6];
    let mut anchor_mult_sum = 0u16;
    for (j, &idx) in anchors_idx.iter().enumerate() {
        ax[j] = wp.x[idx];
        dd[j] = wp.k[idx];
        anchor_mult_sum += wp.mult[idx];
    }
    for step in 1..d {
        for j in (step..d).rev() {
            let num = fp.sub(dd[j], dd[j - 1]);
            let inv_dx = fp.inv_diff[(ax[j] as usize) * pu + (ax[j - step] as usize)];
            dd[j] = fp.mul(num, inv_dx);
        }
    }

    let mut hist = [0u16; MAX_P];
    let mut max_bin = 0u16;
    for i in 0..wp.x.len() {
        let xi = wp.x[i];
        let mut is_anchor_x = false;
        for &axj in &ax[..d] {
            if xi == axj {
                is_anchor_x = true;
                break;
            }
        }
        if is_anchor_x {
            continue;
        }
        let mut base = dd[d - 1];
        for j in (0..(d - 1)).rev() {
            base = fp.add(dd[j], fp.mul(base, fp.sub(xi, ax[j])));
        }
        let mut prod = 1u16;
        for &axj in &ax[..d] {
            prod = fp.mul(prod, fp.sub(xi, axj));
        }
        let c = fp.mul(fp.sub(wp.k[i], base), fp.inv[prod as usize]) as usize;
        let val = hist[c] + wp.mult[i];
        hist[c] = val;
        if val > max_bin {
            max_bin = val;
        }
    }
    anchor_mult_sum + max_bin
}

/// Exact global maximum `A_x(4)` at small primes (`p == 101`) via fiber-contiguous 4-anchor
/// divided-difference 1D slope Hough voting (`O(C(n, 5))`).
pub fn exact_univariate_ax4_small(fp: &FpTables, xs: &[u16], logs: &[u32]) -> u16 {
    let p = fp.p;
    let pu = p as usize;
    let base_ax3 = exact_univariate_ax3(fp, xs, logs, false);

    if let Some(TwoToOneFibers {
        fx,
        fk0,
        fk1,
        const_sum,
    }) = build_two_to_one_fibers(p, xs, logs)
    {
        let nx = fx.len();
        if nx < 5 {
            return base_ax3;
        }
        let mut f_inv = vec![0u16; nx * nx];
        for g in 0..nx {
            let xg = fx[g] as usize;
            for t in (g + 1)..nx {
                let xt = fx[t] as usize;
                f_inv[g * nx + t] = fp.inv_diff[xg * pu + xt];
            }
        }
        let f_mult: Vec<u16> = (0..nx)
            .map(|f| if fk0[f] == fk1[f] { 2 } else { 1 })
            .collect();
        let sa_limit = if const_sum { 1usize } else { 2usize };

        let eval_alpha = |alpha: usize| -> u16 {
            let mut local_best = base_ax3;
            let xa = fx[alpha];
            let ma = f_mult[alpha];
            let inv_alpha = &f_inv[alpha * nx..(alpha + 1) * nx];
            let mut w2_0 = vec![0u16; nx];
            let mut w2_1 = vec![0u16; nx];
            let mut w3_0 = vec![0u16; nx];
            let mut w3_1 = vec![0u16; nx];
            let mut hist = [0u16; MAX_P];

            for sa in 0..sa_limit {
                if sa == 1 && fk1[alpha] == fk0[alpha] {
                    continue;
                }
                let ka = if sa == 0 { fk0[alpha] } else { fk1[alpha] };
                for beta in (alpha + 1)..(nx - 3) {
                    let xb = fx[beta];
                    let mb = f_mult[beta];
                    let inv_ab = fp.inv_diff[(xb as usize) * pu + (xa as usize)];
                    let inv_beta = &f_inv[beta * nx..(beta + 1) * nx];

                    for sb in 0..2 {
                        if sb == 1 && fk1[beta] == fk0[beta] {
                            continue;
                        }
                        let kb = if sb == 0 { fk0[beta] } else { fk1[beta] };
                        let slope_ab = fp.mul(fp.sub(kb, ka), inv_ab);
                        for tau in (beta + 1)..nx {
                            let xt = fx[tau];
                            let l_ab = fp.add(ka, fp.mul(slope_ab, fp.sub(xt, xa)));
                            let inv_den = fp.mul(inv_alpha[tau], inv_beta[tau]);
                            w2_0[tau] = fp.mul(fp.sub(fk0[tau], l_ab), inv_den);
                            w2_1[tau] = fp.mul(fp.sub(fk1[tau], l_ab), inv_den);
                        }

                        for gamma in (beta + 1)..(nx - 2) {
                            let mc = f_mult[gamma];
                            let inv_gamma = &f_inv[gamma * nx..(gamma + 1) * nx];
                            let sc_limit = if fk0[gamma] == fk1[gamma] { 1 } else { 2 };
                            let wc_pair = [w2_0[gamma], w2_1[gamma]];

                            for &wc in &wc_pair[..sc_limit] {
                                for tau in (gamma + 1)..nx {
                                    // -(w2[tau] - wc) * inv_gamma[tau] = (w2[tau] - wc) / (xt - xc)
                                    let neg_inv = inv_gamma[tau];
                                    let inv_tc = fp.neg(neg_inv);
                                    w3_0[tau] = fp.mul(fp.sub(w2_0[tau], wc), inv_tc);
                                    w3_1[tau] = fp.mul(fp.sub(w2_1[tau], wc), inv_tc);
                                }

                                for delta in (gamma + 1)..(nx - 1) {
                                    let md = f_mult[delta];
                                    if (ma + mb + mc + md) as usize + (nx - 1 - delta) * 2
                                        <= local_best as usize
                                    {
                                        break;
                                    }
                                    let inv_delta = &f_inv[delta * nx..(delta + 1) * nx];
                                    let sd_limit = if fk0[delta] == fk1[delta] { 1 } else { 2 };
                                    let wd_pair = [w3_0[delta], w3_1[delta]];

                                    for &wd in &wd_pair[..sd_limit] {
                                        hist[..pu].fill(0);
                                        for tau in (delta + 1)..nx {
                                            let inv = inv_delta[tau] as u32;
                                            let v0 = w3_0[tau];
                                            let v1 = w3_1[tau];
                                            let d0 = if v0 >= wd { v0 - wd } else { v0 + p - wd };
                                            let d1 = if v1 >= wd { v1 - wd } else { v1 + p - wd };
                                            let b0 = fp.reduce_prod((d0 as u32) * inv) as usize;
                                            let b1 = fp.reduce_prod((d1 as u32) * inv) as usize;
                                            hist[b0] += 1;
                                            hist[b1] += 1;
                                        }
                                        let max_bin = hist[..pu].iter().copied().max().unwrap_or(0);
                                        let cand = ma + mb + mc + md + max_bin;
                                        if cand > local_best {
                                            local_best = cand;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            local_best
        };

        let n_anchors = nx - 4;
        let next_alpha = AtomicUsize::new(0);
        let n_workers = worker_count(n_anchors);

        return std::thread::scope(|s| {
            let next_ref = &next_alpha;
            let mut handles = Vec::with_capacity(n_workers);
            for _ in 0..n_workers {
                handles.push(s.spawn(move || {
                    let mut best_t = base_ax3;
                    loop {
                        let alpha = next_ref.fetch_add(1, Ordering::Relaxed);
                        if alpha >= n_anchors {
                            break;
                        }
                        best_t = best_t.max(eval_alpha(alpha));
                    }
                    best_t
                }));
            }
            let mut best = base_ax3;
            for h in handles {
                best = best.max(h.join().expect("thread join"));
            }
            best
        });
    }

    let wp = WeightedPoints::from_graph(p, xs, logs);
    let u = wp.x.len();
    if u < 5 {
        return base_ax3;
    }
    let mut best = base_ax3;
    for a in 0..(u - 4) {
        for b in (a + 1)..(u - 3) {
            if wp.x[b] == wp.x[a] {
                continue;
            }
            for c in (b + 1)..(u - 2) {
                if wp.x[c] == wp.x[a] || wp.x[c] == wp.x[b] {
                    continue;
                }
                for d in (c + 1)..(u - 1) {
                    if wp.x[d] == wp.x[a] || wp.x[d] == wp.x[b] || wp.x[d] == wp.x[c] {
                        continue;
                    }
                    best = best.max(eval_newton_1d_pencil(fp, &wp, &[a, b, c, d]));
                }
            }
        }
    }
    best
}

/// Deterministic `num_samples` `d`-anchor 1D Newton-pencil Hough voting for `A_x(d)` (`d in {3, 4}`).
pub fn sampled_newton_pencil_ax_d(
    fp: &FpTables,
    xs: &[u16],
    logs: &[u32],
    d: usize,
    num_samples: usize,
    seed: u64,
    lower_deg_bound: u16,
) -> u16 {
    let wp = WeightedPoints::from_graph(fp.p, xs, logs);
    let u = wp.x.len();
    if u <= d {
        return lower_deg_bound;
    }
    let mut rng = SplitMix64::new(seed);
    let mut best = lower_deg_bound;
    let mut anchors = [0usize; 6];

    for _ in 0..num_samples {
        let mut got = 0usize;
        let mut tries = 0usize;
        while got < d && tries < 64 {
            tries += 1;
            let cand = rng.gen_range(u);
            let cx = wp.x[cand];
            if anchors[..got].iter().all(|&prev| wp.x[prev] != cx) {
                anchors[got] = cand;
                got += 1;
            }
        }
        if got == d {
            best = best.max(eval_newton_1d_pencil(fp, &wp, &anchors[..d]));
        }
    }
    best
}

/// Batch exact `A_alg(1, 1)` across `[Gamma_E, Gamma_perm_0..R-1]` on 64 workers.
pub fn exact_implicit_a_alg_11_batch(
    fp: &FpTables,
    xs: &[u16],
    logs_batch: &[&[u32]],
    ax1_bounds: &[u16],
) -> Vec<u16> {
    let p = fp.p;
    let pu = p as usize;
    let m = xs.len();
    let n_graphs = logs_batch.len();
    let k_mods: Vec<Vec<u16>> = logs_batch
        .iter()
        .map(|&l| l.iter().map(|&v| (v % fp.p_u32) as u16).collect())
        .collect();

    let chunk_size = 8usize;
    let chunks_per_graph = pu.div_ceil(chunk_size);
    let total_tasks = n_graphs * chunks_per_graph;
    let next_task = AtomicUsize::new(0);
    let n_workers = worker_count(total_tasks);

    let per_worker: Vec<Vec<u16>> = std::thread::scope(|s| {
        let next_ref = &next_task;
        let k_mods_ref = &k_mods;
        let mut handles = Vec::with_capacity(n_workers);
        for _ in 0..n_workers {
            handles.push(s.spawn(move || {
                let mut local = ax1_bounds.to_vec();
                let mut kc = vec![0u16; m];
                let mut prod = vec![0u16; m];
                let mut hist = [0u16; MAX_P];

                loop {
                    let task = next_ref.fetch_add(1, Ordering::Relaxed);
                    if task >= total_tasks {
                        break;
                    }
                    let g_idx = task / chunks_per_graph;
                    let c_idx = task % chunks_per_graph;
                    let c10_start = (c_idx * chunk_size) as u16;
                    let c10_end = ((c_idx + 1) * chunk_size).min(pu) as u16;
                    let k_mod = &k_mods_ref[g_idx];
                    let mut best = local[g_idx];

                    for c10 in c10_start..c10_end {
                        for i in 0..m {
                            let kci = fp.add(k_mod[i], c10);
                            kc[i] = kci;
                            prod[i] = fp.mul(xs[i], kci);
                        }
                        for c01 in 0..p {
                            let forbidden_x = fp.neg(c01);
                            hist[..pu].fill(0);
                            for i in 0..m {
                                let val_p = prod[i];
                                if xs[i] != forbidden_x {
                                    hist[val_p as usize] += 1;
                                }
                                let next_p = val_p + kc[i];
                                prod[i] = if next_p >= p { next_p - p } else { next_p };
                            }
                            let row_max = hist[..pu].iter().copied().max().unwrap_or(0);
                            if row_max > best {
                                best = row_max;
                            }
                        }
                    }
                    local[g_idx] = best;
                }
                local
            }));
        }
        handles.into_iter().map(|h| h.join().expect("alg11 batch")).collect()
    });

    let mut bests = ax1_bounds.to_vec();
    for w_res in per_worker {
        for g_idx in 0..n_graphs {
            if w_res[g_idx] > bests[g_idx] {
                bests[g_idx] = w_res[g_idx];
            }
        }
    }
    bests
}

/// Exact global maximum implicit bilinear / Möbius curve agreement `A_alg(1, 1)`:
#[cfg(test)]
pub fn exact_implicit_a_alg_11(fp: &FpTables, xs: &[u16], logs: &[u32]) -> u16 {
    let p = fp.p;
    let pu = p as usize;
    let m = xs.len();
    let k_mod: Vec<u16> = logs.iter().map(|&l| (l % fp.p_u32) as u16).collect();

    // Case c_11 == 0 (and c_01 != 0): reduces to explicit affine lines K == a + b X -> A_x(1).
    let mut best = exact_univariate_ax1_hough(fp, xs, logs);

    // Case c_11 == 1: (X + c_01)(K + c_10) == delta (mod p), invertible iff X + c_01 != 0 (mod p).
    let mut kc = vec![0u16; m];
    let mut prod = vec![0u16; m];
    let mut hist = [0u16; MAX_P];

    for c10 in 0..p {
        for i in 0..m {
            let kci = fp.add(k_mod[i], c10);
            kc[i] = kci;
            prod[i] = fp.mul(xs[i], kci);
        }
        for c01 in 0..p {
            let forbidden_x = fp.neg(c01);
            hist[..pu].fill(0);
            let mut local_max = 0u16;
            for i in 0..m {
                let val_p = prod[i];
                if xs[i] != forbidden_x {
                    let bin = val_p as usize;
                    let cnt = hist[bin] + 1;
                    hist[bin] = cnt;
                    if cnt > local_max {
                        local_max = cnt;
                    }
                }
                let next_p = val_p + kc[i];
                prod[i] = if next_p >= p { next_p - p } else { next_p };
            }
            if local_max > best {
                best = local_max;
            }
        }
    }
    best
}

#[derive(Clone, Copy, Debug)]
pub enum ImplicitBidegree {
    Bideg21,
    Bideg12,
    Bideg22,
}

impl ImplicitBidegree {
    pub const fn num_monomials(self) -> usize {
        match self {
            Self::Bideg21 | Self::Bideg12 => 6,
            Self::Bideg22 => 9,
        }
    }

    pub fn eval_monomials(self, fp: &FpTables, x: u16, k: u16, out: &mut [u16]) {
        let x2 = fp.mul(x, x);
        let k2 = fp.mul(k, k);
        let xk = fp.mul(x, k);
        match self {
            Self::Bideg21 => {
                // [1, x, x^2, k, x*k, x^2*k]
                out[0] = 1;
                out[1] = x;
                out[2] = x2;
                out[3] = k;
                out[4] = xk;
                out[5] = fp.mul(x2, k);
            }
            Self::Bideg12 => {
                // [1, x, k, x*k, k^2, x*k^2]
                out[0] = 1;
                out[1] = x;
                out[2] = k;
                out[3] = xk;
                out[4] = k2;
                out[5] = fp.mul(x, k2);
            }
            Self::Bideg22 => {
                // [1, x, x^2, k, x*k, x^2*k, k^2, x*k^2, x^2*k^2]
                out[0] = 1;
                out[1] = x;
                out[2] = x2;
                out[3] = k;
                out[4] = xk;
                out[5] = fp.mul(x2, k);
                out[6] = k2;
                out[7] = fp.mul(x, k2);
                out[8] = fp.mul(x2, k2);
            }
        }
    }

    /// True iff `Q(x, Y)` has positive `Y`-degree at `x` (so `x` determines `<= d_k` candidate logs).
    pub fn is_k_invertible_at_x(self, fp: &FpTables, q: &[u16], x: u16) -> bool {
        let x2 = fp.mul(x, x);
        match self {
            Self::Bideg21 => {
                let c1 = fp.add(q[3], fp.add(fp.mul(q[4], x), fp.mul(q[5], x2)));
                c1 != 0
            }
            Self::Bideg12 => {
                let c1 = fp.add(q[2], fp.mul(q[3], x));
                let c2 = fp.add(q[4], fp.mul(q[5], x));
                c1 != 0 || c2 != 0
            }
            Self::Bideg22 => {
                let c1 = fp.add(q[3], fp.add(fp.mul(q[4], x), fp.mul(q[5], x2)));
                let c2 = fp.add(q[6], fp.add(fp.mul(q[7], x), fp.mul(q[8], x2)));
                c1 != 0 || c2 != 0
            }
        }
    }
}

/// Small RREF over `F_p` for `(ncols - 2) x ncols` (`4 x 6` or `7 x 9`) anchor systems.
/// When rank equals `ncols - 2`, extracts two linearly independent right-nullspace basis vectors.
fn nullspace_2d_small(
    fp: &FpTables,
    rows: &[[u16; 9]],
    nrows: usize,
    ncols: usize,
) -> Option<([u16; 9], [u16; 9])> {
    let mut mat = [[0u16; 9]; 9];
    for (dst, src) in mat.iter_mut().zip(rows.iter()).take(nrows) {
        dst[..ncols].copy_from_slice(&src[..ncols]);
    }

    let mut piv_cols = [usize::MAX; 9];
    let mut free_cols = [0usize; 9];
    let mut n_piv = 0usize;
    let mut n_free = 0usize;

    for col in 0..ncols {
        let mut sel = None;
        for (r, row_r) in mat.iter().enumerate().take(nrows).skip(n_piv) {
            if row_r[col] != 0 {
                sel = Some(r);
                break;
            }
        }
        if let Some(piv_r) = sel {
            mat.swap(n_piv, piv_r);
            let inv_p = fp.inv[mat[n_piv][col] as usize];
            for val in &mut mat[n_piv][col..ncols] {
                *val = fp.mul(*val, inv_p);
            }
            let piv_row_copy = mat[n_piv];
            for (r, row_r) in mat.iter_mut().enumerate().take(nrows) {
                if r != n_piv && row_r[col] != 0 {
                    let factor = row_r[col];
                    for (dst, &src) in row_r[col..ncols].iter_mut().zip(&piv_row_copy[col..ncols]) {
                        *dst = fp.sub(*dst, fp.mul(factor, src));
                    }
                }
            }
            piv_cols[n_piv] = col;
            n_piv += 1;
        } else {
            free_cols[n_free] = col;
            n_free += 1;
        }
    }

    if n_piv + 2 != ncols || n_free != 2 {
        return None;
    }

    let mut basis = [[0u16; 9]; 2];
    for (b_idx, &fcol) in free_cols[..2].iter().enumerate() {
        basis[b_idx][fcol] = 1;
        for r in 0..n_piv {
            let pcol = piv_cols[r];
            basis[b_idx][pcol] = fp.neg(mat[r][fcol]);
        }
    }
    Some((basis[0], basis[1]))
}

/// Projective `P^1(F_p)`-pencil 1D Hough voting for implicit bivariate curves `Q(X, K) == 0 (mod p)`.
pub fn projective_pencil_a_alg(
    fp: &FpTables,
    bideg: ImplicitBidegree,
    xs: &[u16],
    logs: &[u32],
    num_pencils: usize,
    seed: u64,
    lower_bound: u16,
) -> u16 {
    let p = fp.p;
    let pu = p as usize;
    let m = xs.len();
    let ncols = bideg.num_monomials();
    let n_anchors = ncols - 2;
    if m <= n_anchors {
        return lower_bound;
    }

    // Precompute monomial row for every graph point
    let mut pt_mons = vec![[0u16; 9]; m];
    for (i, row) in pt_mons.iter_mut().enumerate() {
        let ki = (logs[i] % fp.p_u32) as u16;
        bideg.eval_monomials(fp, xs[i], ki, &mut row[..ncols]);
    }

    let mut rng = SplitMix64::new(seed);
    let mut best = lower_bound;
    let mut chosen = [0usize; 9];
    let mut anchor_rows = [[0u16; 9]; 9];
    let mut hist = [0u16; MAX_P + 1]; // bins 0..p for [1 : beta], bin p for [0 : 1]

    for _ in 0..num_pencils {
        let mut got = 0usize;
        let mut tries = 0usize;
        while got < n_anchors && tries < 64 {
            tries += 1;
            let idx = rng.gen_range(m);
            if !chosen[..got].contains(&idx) {
                chosen[got] = idx;
                anchor_rows[got] = pt_mons[idx];
                got += 1;
            }
        }
        if got < n_anchors {
            continue;
        }
        let Some((q1, q2)) = nullspace_2d_small(fp, &anchor_rows, n_anchors, ncols) else {
            continue;
        };

        hist[..=pu].fill(0);
        let mut base_both_zero = 0u16;
        let mut best_bin = 0usize;
        let mut best_bin_cnt = 0u16;

        for row in &pt_mons {
            let mut u1 = 0u32;
            let mut u2 = 0u32;
            for c in 0..ncols {
                u1 += (q1[c] as u32) * (row[c] as u32);
                u2 += (q2[c] as u32) * (row[c] as u32);
            }
            let u1m = (u1 % fp.p_u32) as u16;
            let u2m = (u2 % fp.p_u32) as u16;
            if u1m == 0 && u2m == 0 {
                base_both_zero += 1;
            } else if u2m == 0 {
                // q = 0 * q1 + 1 * q2 -> bin pu
                let cnt = hist[pu] + 1;
                hist[pu] = cnt;
                if cnt > best_bin_cnt {
                    best_bin_cnt = cnt;
                    best_bin = pu;
                }
            } else {
                // u1 + beta * u2 == 0 -> beta = -u1 * inv(u2) mod p
                let beta = fp.mul(fp.neg(u1m), fp.inv[u2m as usize]) as usize;
                let cnt = hist[beta] + 1;
                hist[beta] = cnt;
                if cnt > best_bin_cnt {
                    best_bin_cnt = cnt;
                    best_bin = beta;
                }
            }
        }

        if base_both_zero + best_bin_cnt <= best {
            continue;
        }

        // Reconstruct candidate Q and count exact K-invertible incidences
        let mut q = [0u16; 9];
        if best_bin == pu {
            q[..ncols].copy_from_slice(&q2[..ncols]);
        } else {
            let beta = best_bin as u16;
            for c in 0..ncols {
                q[c] = fp.add(q1[c], fp.mul(beta, q2[c]));
            }
        }

        // Verify Q has deg_K >= 1 globally and count invertible fiber incidences
        let has_k_term = q[2..ncols].iter().enumerate().any(|(offset, &v)| {
            let idx = offset + 2;
            match bideg {
                ImplicitBidegree::Bideg21 => idx >= 3 && v != 0,
                ImplicitBidegree::Bideg12 => idx >= 2 && v != 0,
                ImplicitBidegree::Bideg22 => idx >= 3 && v != 0,
            }
        });
        if !has_k_term {
            continue;
        }

        let mut inv_count = 0u16;
        for (i, row) in pt_mons.iter().enumerate() {
            let mut acc = 0u32;
            for c in 0..ncols {
                acc += (q[c] as u32) * (row[c] as u32);
            }
            if acc.is_multiple_of(fp.p_u32) && bideg.is_k_invertible_at_x(fp, &q[..ncols], xs[i]) {
                inv_count += 1;
            }
        }
        if inv_count > best {
            best = inv_count;
        }
    }
    best
}
