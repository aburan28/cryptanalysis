//! Panel 1A: Positive Control — Polynomial-Time Baker–Norine Chip-Firing
//! Jacobian `Jac(G) = Pic^0(G) = Z^{|V|-1} / L_0(G)` DLP via exact Bareiss-Jordan
//! adjugate elimination, Dhar's burning algorithm for canonical q-reduced divisors,
//! and live Pollard rho baseline on smaller Jacobians.

use std::collections::HashMap;
use std::time::Instant;

use crate::bigint::BigInt;
use crate::ecc::SplitMix64;

#[derive(Clone, Debug)]
pub struct MultiGraph {
    pub name: String,
    pub family: String,
    pub n: usize,
    /// Symmetric non-negative edge multiplicity matrix (`w[i][i] == 0`).
    pub w: Vec<Vec<u32>>,
}

impl MultiGraph {
    pub fn new(name: impl Into<String>, family: impl Into<String>, n: usize) -> Self {
        Self {
            name: name.into(),
            family: family.into(),
            n,
            w: vec![vec![0; n]; n],
        }
    }

    pub fn add_edge(&mut self, u: usize, v: usize, mult: u32) {
        assert!(u < self.n && v < self.n && u != v);
        self.w[u][v] += mult;
        self.w[v][u] += mult;
    }

    pub fn edge_count(&self) -> usize {
        let mut s = 0usize;
        for i in 0..self.n {
            for j in (i + 1)..self.n {
                s += self.w[i][j] as usize;
            }
        }
        s
    }

    pub fn degree(&self, u: usize) -> u32 {
        self.w[u].iter().sum()
    }

    /// Plain or multi-edge cycle C_n^(mult).
    pub fn cycle(n: usize, mult: u32) -> Self {
        let name = if mult == 1 {
            format!("C_{n}")
        } else {
            format!("C_{n}^({mult})")
        };
        let fam = if mult == 1 {
            "plain_cycle"
        } else {
            "multi_cycle"
        };
        let mut g = Self::new(name, fam, n);
        for i in 0..n {
            g.add_edge(i, (i + 1) % n, mult);
        }
        g
    }

    /// Wheel graph W_k with |V| = k + 1 (hub vertex k, rim 0..k-1).
    pub fn wheel(k: usize) -> Self {
        let mut g = Self::new(format!("W_{k}"), "wheel", k + 1);
        for i in 0..k {
            g.add_edge(i, (i + 1) % k, 1);
            g.add_edge(i, k, 1);
        }
        g
    }

    /// Mobius ladder M_k with |V| = 2k (cycle of length 2k + k antipodal rungs).
    pub fn mobius_ladder(k: usize) -> Self {
        let n = 2 * k;
        let mut g = Self::new(format!("M_{k}"), "mobius_ladder", n);
        for i in 0..n {
            g.add_edge(i, (i + 1) % n, 1);
        }
        for i in 0..k {
            g.add_edge(i, i + k, 1);
        }
        g
    }

    /// Generalized theta graph Theta(lengths) with two poles (0, 1) joined by
    /// internally disjoint paths of lengths a_1, ..., a_m (simple when all a_i >= 2).
    pub fn theta(lengths: &[usize]) -> Self {
        let internal: usize = lengths.iter().map(|&l| l - 1).sum();
        let n = 2 + internal;
        let lbl = lengths
            .iter()
            .map(|l| l.to_string())
            .collect::<Vec<_>>()
            .join(",");
        let mut g = Self::new(format!("Theta({lbl})"), "banana_theta", n);
        let mut next_v = 2usize;
        for &len in lengths {
            if len == 1 {
                g.add_edge(0, 1, 1);
            } else {
                let mut prev = 0usize;
                for _ in 0..(len - 1) {
                    let cur = next_v;
                    next_v += 1;
                    g.add_edge(prev, cur, 1);
                    prev = cur;
                }
                g.add_edge(prev, 1, 1);
            }
        }
        g
    }

    /// Subdivided asymmetric banana-chain multigraph: n-cycle with coprime rim multiplicities
    /// derived from `w` plus rungs and an asymmetry chord so `Jac(G)` is cyclic / near-cyclic
    /// with large cyclic order `~ 2^{38..43}`.
    pub fn banana_chain(n: usize, w: u32) -> Self {
        let mut g = Self::new(format!("BananaChain({n},{w})"), "banana_theta", n);
        let rim_off: [u32; 5] = [11, 14, 17, 13, 19];
        for i in 0..n {
            g.add_edge(i, (i + 1) % n, w + rim_off[i % rim_off.len()]);
        }
        for i in 0..(n / 2) {
            g.add_edge(i, i + n / 2, w + 7 + (i as u32 % 4) * 2);
        }
        g.add_edge(0, 3 % n, 5);
        g.add_edge(1, 4 % n, 3);
        g
    }

    /// Simple 4-regular circulant graph C_n(1, 2).
    pub fn circulant_12(n: usize) -> Self {
        let mut g = Self::new(format!("Circulant_{n}(1,2)"), "banana_theta", n);
        for i in 0..n {
            g.add_edge(i, (i + 1) % n, 1);
            g.add_edge(i, (i + 2) % n, 1);
        }
        g
    }

    /// Full Laplacian matrix action `(L * phi)[i] = sum_j w[i][j] * (phi[i] - phi[j])`.
    pub fn apply_laplacian_big(&self, phi: &[BigInt]) -> Vec<BigInt> {
        assert_eq!(phi.len(), self.n);
        let mut out = vec![BigInt::zero(); self.n];
        for i in 0..self.n {
            let mut acc = BigInt::zero();
            for j in 0..self.n {
                let wij = self.w[i][j];
                if wij > 0 {
                    acc = acc.add(&phi[i].sub(&phi[j]).mul_u32(wij));
                }
            }
            out[i] = acc;
        }
        out
    }

    /// Reduced Laplacian matrix `L_0` (deleting sink row/col `q = n - 1`).
    pub fn reduced_laplacian(&self) -> Vec<Vec<BigInt>> {
        let m = self.n - 1;
        let mut mat = vec![vec![BigInt::zero(); m]; m];
        for i in 0..m {
            let mut deg = 0i64;
            for j in 0..self.n {
                let wij = self.w[i][j] as i64;
                deg += wij;
                if j < m && i != j && wij > 0 {
                    mat[i][j] = BigInt::from_i64(-wij);
                }
            }
            mat[i][i] = BigInt::from_i64(deg);
        }
        mat
    }

    /// Dhar's burning algorithm to reduce a degree-0 divisor `d` (with `d[v] >= 0` for all `v < q`)
    /// to its unique canonical `q`-reduced representative (`q = n - 1`).
    pub fn dhar_reduce_q(&self, mut d: Vec<i64>) -> Vec<i64> {
        let q = self.n - 1;
        assert_eq!(d.len(), self.n);
        debug_assert_eq!(d.iter().sum::<i64>(), 0);

        // Ensure non-negative chips outside sink q by lending from q if needed
        let mut min_non_q = d[..q].iter().copied().min().unwrap_or(0);
        while min_non_q < 0 {
            for v in 0..q {
                if d[v] < 0 {
                    let need = (-d[v] + self.degree(v) as i64 - 1) / self.degree(v) as i64;
                    // Reverse-fire v: v borrows from neighbors (equivalent to firing all V\{v})
                    d[v] += need * self.degree(v) as i64;
                    for u in 0..self.n {
                        if self.w[v][u] > 0 {
                            d[u] -= need * self.w[v][u] as i64;
                        }
                    }
                }
            }
            min_non_q = d[..q].iter().copied().min().unwrap_or(0);
        }

        // First do greedy individual vertex firings for speed while chips exceed degree
        let mut changed = true;
        while changed {
            changed = false;
            for v in 0..q {
                let deg = self.degree(v) as i64;
                if deg > 0 && d[v] >= deg {
                    let times = d[v] / deg;
                    d[v] -= times * deg;
                    for u in 0..self.n {
                        if self.w[v][u] > 0 {
                            d[u] += times * self.w[v][u] as i64;
                        }
                    }
                    changed = true;
                }
            }
        }

        // Dhar's burning test + simultaneous unburned-set firing
        let mut burned = vec![false; self.n];
        let mut out_edges = vec![0i64; self.n];
        loop {
            burned.fill(false);
            burned[q] = true;
            let mut burn_count = 1usize;
            loop {
                let mut newly_burned = false;
                for v in 0..q {
                    if !burned[v] {
                        let mut edges_to_burned = 0i64;
                        for u in 0..self.n {
                            if burned[u] && self.w[v][u] > 0 {
                                edges_to_burned += self.w[v][u] as i64;
                            }
                        }
                        if edges_to_burned > d[v] {
                            burned[v] = true;
                            burn_count += 1;
                            newly_burned = true;
                        }
                    }
                }
                if !newly_burned {
                    break;
                }
            }
            if burn_count == self.n {
                break;
            }
            // Compute step = min_{v unburned, out_edges(v) > 0} floor(d[v] / out_edges(v))
            let mut step = i64::MAX;
            for v in 0..q {
                if !burned[v] {
                    let mut oe = 0i64;
                    for u in 0..self.n {
                        if burned[u] && self.w[v][u] > 0 {
                            oe += self.w[v][u] as i64;
                        }
                    }
                    out_edges[v] = oe;
                    if oe > 0 {
                        step = step.min(d[v] / oe);
                    }
                }
            }
            debug_assert!(step >= 1);
            // Fire the unburned set `step` times simultaneously
            for v in 0..q {
                if !burned[v] {
                    for u in 0..self.n {
                        if burned[u] && self.w[v][u] > 0 {
                            let flow = step * self.w[v][u] as i64;
                            d[v] -= flow;
                            d[u] += flow;
                        }
                    }
                }
            }
        }
        debug_assert_eq!(d.iter().sum::<i64>(), 0);
        debug_assert!(d[..q].iter().all(|&c| c >= 0));
        d
    }

    pub fn div_add_reduced(&self, a: &[i64], b: &[i64]) -> Vec<i64> {
        let sum: Vec<i64> = a.iter().zip(b.iter()).map(|(x, y)| x + y).collect();
        self.dhar_reduce_q(sum)
    }

    /// Binary double-and-add scalar multiplication in `Pic^0(G)` returning the unique
    /// canonical q-reduced divisor representing `[k * d1]`.
    pub fn jac_mul_reduced(&self, d1: &[i64], mut k: u64) -> Vec<i64> {
        let mut acc = vec![0i64; self.n];
        let mut base = self.dhar_reduce_q(d1.to_vec());
        while k > 0 {
            if k & 1 == 1 {
                acc = self.div_add_reduced(&acc, &base);
            }
            k >>= 1;
            if k > 0 {
                base = self.div_add_reduced(&base, &base);
            }
        }
        acc
    }
}

/// Exact fraction-free Bareiss-Jordan elimination on `m x m` integer matrix `A`
/// with multiple right-hand-side columns `rhs_cols` (`k` columns, each of length `m`).
/// Returns `(det_abs, adj_times_rhs)` where for each column `c`,
/// `A * adj_times_rhs[c] == det_abs * rhs_cols[c]` (choosing positive `det_abs = |det(A)|`).
pub fn bareiss_jordan_solve(
    mat: &[Vec<BigInt>],
    rhs_cols: &[Vec<BigInt>],
) -> (BigInt, Vec<Vec<BigInt>>, u64) {
    let m = mat.len();
    let num_rhs = rhs_cols.len();
    let mut aug = vec![vec![BigInt::zero(); m + num_rhs]; m];
    for i in 0..m {
        for j in 0..m {
            aug[i][j] = mat[i][j].clone();
        }
        for c in 0..num_rhs {
            aug[i][m + c] = rhs_cols[c][i].clone();
        }
    }

    let mut sign: i8 = 1;
    let mut prev_piv = BigInt::one();
    let mut ops = 0u64;

    for k in 0..m {
        let mut piv_row = k;
        while piv_row < m && aug[piv_row][k].is_zero() {
            piv_row += 1;
        }
        assert!(piv_row < m, "singular reduced Laplacian matrix");
        if piv_row != k {
            aug.swap(k, piv_row);
            sign = -sign;
        }
        let piv = aug[k][k].clone();
        for i in 0..m {
            if i == k {
                continue;
            }
            let aik = aug[i][k].clone();
            for j in (k + 1)..(m + num_rhs) {
                let num = piv.mul(&aug[i][j]).sub(&aik.mul(&aug[k][j]));
                aug[i][j] = num.div_exact(&prev_piv);
                ops += 1;
            }
            aug[i][k] = BigInt::zero();
        }
        prev_piv = piv;
    }

    let mut det = aug[m - 1][m - 1].clone();
    if sign < 0 {
        det = det.neg();
    }
    let flip = det.is_neg();
    let det_abs = det.abs();

    let mut out = vec![vec![BigInt::zero(); m]; num_rhs];
    for c in 0..num_rhs {
        for i in 0..m {
            let mut v = aug[i][m + c].clone();
            if sign < 0 {
                v = v.neg();
            }
            if flip {
                v = v.neg();
            }
            out[c][i] = v;
        }
    }
    (det_abs, out, ops)
}

/// Exact order of divisor `[d1]` given `a1 = adj(L_0) * d1` and `kappa = det(L_0)`.
pub fn divisor_order(kappa: &BigInt, a1: &[BigInt]) -> BigInt {
    let mut g = kappa.clone();
    for v in a1 {
        g = BigInt::gcd(&g, v);
        if g == BigInt::one() {
            break;
        }
    }
    kappa.div_exact(&g)
}

/// Solve exact simultaneous congruences `k * a1[i] == a2[i] (mod kappa)` for all `i`,
/// returning `Some((k_rec, order))` with `0 <= k_rec < order`.
pub fn solve_crt_congruences(
    kappa: &BigInt,
    a1: &[BigInt],
    a2: &[BigInt],
) -> Option<(BigInt, BigInt)> {
    let mut rem = BigInt::zero();
    let mut modulus = BigInt::one();

    for (c1, c2) in a1.iter().zip(a2.iter()) {
        // (rem + t * modulus) * c1 == c2 (mod kappa)
        // t * (modulus * c1) == (c2 - rem * c1) (mod kappa)
        let lhs = modulus.mul(c1).rem_euclid(kappa);
        let rhs = c2.sub(&rem.mul(c1)).rem_euclid(kappa);
        let (g, x, _) = BigInt::extended_gcd(&lhs, kappa);
        let (rhs_div, r_chk) = rhs.div_rem(&g);
        if !r_chk.is_zero() {
            return None;
        }
        let step_mod = kappa.div_exact(&g);
        let t = x.mul(&rhs_div).rem_euclid(&step_mod);
        rem = rem.add(&modulus.mul(&t));
        modulus = modulus.mul(&step_mod);
        rem = rem.rem_euclid(&modulus);
    }
    Some((rem, modulus))
}

#[derive(Clone, Debug)]
pub struct ChipFiringInstanceResult {
    pub graph_name: String,
    pub family: String,
    pub num_vertices: usize,
    pub num_edges: usize,
    pub genus: usize,
    pub kappa_dec: String,
    pub kappa_bits: f64,
    pub generator_order_dec: String,
    pub generator_order_bits: f64,
    pub target_idx: usize,
    pub secret_k: u64,
    pub recovered_k: u64,
    pub exact_match: bool,
    pub laplacian_cert_verified: bool,
    pub dhar_replay_verified: bool,
    pub poly_ops: u64,
    pub poly_us: f64,
    pub dhar_add_us: f64,
    pub expected_rho_ops: f64,
    pub expected_rho_us: f64,
    pub live_rho_ops: Option<u64>,
    pub live_rho_verified: Option<bool>,
    pub speedup_vs_expected_rho: f64,
    pub speedup_wall_vs_expected_rho: f64,
}

/// Live Pollard rho baseline on `Jac(G)` using canonical q-reduced divisors (for small orders <= 2^20).
fn jac_pollard_rho_live(
    g: &MultiGraph,
    d1: &[i64],
    d2: &[i64],
    order: u64,
    rng: &mut SplitMix64,
) -> (u64, bool) {
    let hash_div = |d: &[i64], salt: u64| -> usize {
        let mut h = 0xcbf2_9ce4_8422_2325u64 ^ salt;
        for &c in d {
            h ^= c as u64;
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
        (h as usize) & 15
    };

    let mut total_ops = 0u64;
    for restart in 0..32u64 {
        let mut r_pts = Vec::with_capacity(16);
        let mut r_a = Vec::with_capacity(16);
        let mut r_b = Vec::with_capacity(16);
        for _ in 0..16 {
            let a = 1 + rng.gen_range(order - 1);
            let b = 1 + rng.gen_range(order - 1);
            let pt = g.div_add_reduced(&g.jac_mul_reduced(d1, a), &g.jac_mul_reduced(d2, b));
            r_pts.push(pt);
            r_a.push(a);
            r_b.push(b);
        }
        let salt = restart.wrapping_mul(0x9e37_79b9_7f4a_7c15);
        let mut seen: HashMap<Vec<i64>, (u64, u64)> = HashMap::new();
        let mut a = rng.gen_range(order);
        let mut b = rng.gen_range(order);
        let mut cur = g.div_add_reduced(&g.jac_mul_reduced(d1, a), &g.jac_mul_reduced(d2, b));
        let max_steps = ((order as f64).sqrt() * 20.0) as u64 + 200;
        for _ in 0..max_steps {
            if let Some(&(a0, b0)) = seen.get(&cur) {
                let da = (a + order - a0) % order;
                let db = (b0 + order - b) % order;
                if db != 0 {
                    let (gg, inv_x, _) =
                        BigInt::extended_gcd(&BigInt::from_u64(db), &BigInt::from_u64(order));
                    if let Some(g_u64) = gg.to_u64() {
                        if da.is_multiple_of(g_u64) {
                            let step_m = order / g_u64;
                            let inv = inv_x.rem_euclid(&BigInt::from_u64(step_m)).to_u64().unwrap();
                            let base_k = ((da / g_u64) as u128 * inv as u128 % step_m as u128) as u64;
                            for t in 0..g_u64 {
                                let cand = base_k + t * step_m;
                                if g.jac_mul_reduced(d1, cand) == d2 {
                                    return (total_ops, true);
                                }
                            }
                        }
                    }
                }
                break;
            }
            seen.insert(cur.clone(), (a, b));
            let idx = hash_div(&cur, salt);
            cur = g.div_add_reduced(&cur, &r_pts[idx]);
            a = (a + r_a[idx]) % order;
            b = (b + r_b[idx]) % order;
            total_ops += 1;
        }
    }
    (total_ops, false)
}

pub fn run_panel1a(
    stream_targets: u64,
    stream_rho: u64,
    live_rho_max_bits: u32,
) -> Vec<ChipFiringInstanceResult> {
    let mut rng_t = SplitMix64::new(stream_targets);
    let mut rng_r = SplitMix64::new(stream_rho);

    let mut specs: Vec<(MultiGraph, usize)> = Vec::new();
    for n in [16usize, 24, 32] {
        specs.push((MultiGraph::cycle(n, 1), 2));
    }
    for (n, w) in [(10usize, 2u32), (12, 3), (15, 4), (18, 5)] {
        specs.push((MultiGraph::cycle(n, w), 4));
    }
    for k in [8usize, 14, 22, 31] {
        specs.push((MultiGraph::wheel(k), 4));
    }
    for k in [6usize, 9, 12, 16] {
        specs.push((MultiGraph::mobius_ladder(k), 4));
    }
    specs.push((MultiGraph::theta(&[3, 4, 5, 5, 5]), 4));
    specs.push((MultiGraph::theta(&[5, 5, 5, 6, 6, 6]), 4));
    specs.push((MultiGraph::banana_chain(10, 3), 4));
    specs.push((MultiGraph::circulant_12(31), 4));

    let mut results = Vec::new();

    for (g, n_targets) in specs {
        let l0 = g.reduced_laplacian();
        let m = g.n - 1;

        // Pick a high-order generator divisor D_1 (try single-vertex and two-vertex effective divisors)
        let mut best_d1 = vec![0i64; g.n];
        let mut best_ord = BigInt::zero();
        let cand_divs: Vec<Vec<i64>> = {
            let mut cs = Vec::new();
            for v in 0..m.min(6) {
                let mut d = vec![0i64; g.n];
                d[v] = 1;
                d[m] = -1;
                cs.push(d);
            }
            if m >= 3 {
                let mut d = vec![0i64; g.n];
                d[0] = 1;
                d[1] = 1;
                d[m] = -2;
                cs.push(d);
                let mut d2 = vec![0i64; g.n];
                d2[0] = 1;
                d2[2] = 1;
                d2[m] = -2;
                cs.push(d2);
            }
            cs
        };
        let rhs_cands: Vec<Vec<BigInt>> = cand_divs
            .iter()
            .map(|d| d[..m].iter().map(|&x| BigInt::from_i64(x)).collect())
            .collect();
        let (kappa, adj_cands, _) = bareiss_jordan_solve(&l0, &rhs_cands);
        for (idx, a1) in adj_cands.iter().enumerate() {
            let ord = divisor_order(&kappa, a1);
            if ord > best_ord {
                best_ord = ord;
                best_d1 = cand_divs[idx].clone();
            }
        }
        let d1_red = g.dhar_reduce_q(best_d1);
        let ord_u64 = best_ord.to_u64().expect("order fits in u64");
        assert!(ord_u64 >= 4);
        let genus = g.edge_count() - g.n + 1;

        // Calibrate exact wall microseconds per Dhar-reduced group addition on realistic
        // full-weight random q-reduced divisors (matching actual Pollard rho steps).
        let cal_step = g.jac_mul_reduced(&d1_red, (ord_u64 / 3).max(2));
        let mut cal_cur = g.jac_mul_reduced(&d1_red, (ord_u64 / 5).max(1));
        let t_cal = Instant::now();
        let cal_iters = 64usize;
        for _ in 0..cal_iters {
            cal_cur = g.div_add_reduced(&cal_cur, &cal_step);
        }
        let dhar_add_us = (t_cal.elapsed().as_secs_f64() * 1e6 / (cal_iters as f64)).max(0.05);
        std::hint::black_box(&cal_cur);

        for t_idx in 0..n_targets {
            let secret_k = 1 + rng_t.gen_range(ord_u64 - 1);
            let d2_red = g.jac_mul_reduced(&d1_red, secret_k);

            // Timed O(|V|^3) polynomial-time exact Laplacian adjugate + CRT solver
            let t0 = Instant::now();
            let col1: Vec<BigInt> = d1_red[..m].iter().map(|&x| BigInt::from_i64(x)).collect();
            let col2: Vec<BigInt> = d2_red[..m].iter().map(|&x| BigInt::from_i64(x)).collect();
            let (kap2, adj_cols, poly_ops) = bareiss_jordan_solve(&l0, &[col1, col2]);
            assert_eq!(kap2, kappa);
            let (k_big, ord_big) =
                solve_crt_congruences(&kap2, &adj_cols[0], &adj_cols[1]).expect("CRT must solve");
            assert_eq!(ord_big, best_ord);
            let recovered_k = k_big.to_u64().expect("recovered k fits in u64");

            // Extract exact integer firing vector phi = (a2 - k * a1) / kappa
            let mut phi_full = vec![BigInt::zero(); g.n];
            for i in 0..m {
                let num = adj_cols[1][i].sub(&k_big.mul(&adj_cols[0][i]));
                phi_full[i] = num.div_exact(&kap2);
            }
            let poly_us = t0.elapsed().as_secs_f64() * 1e6;

            // Independently verify L(G) * phi == D_2 - k_rec * D_1 on ALL |V| vertices (including sink!)
            let l_phi = g.apply_laplacian_big(&phi_full);
            let mut cert_ok = true;
            for i in 0..g.n {
                let diff = BigInt::from_i64(d2_red[i])
                    .sub(&k_big.mul(&BigInt::from_i64(d1_red[i])));
                if l_phi[i] != diff {
                    cert_ok = false;
                }
            }
            let dhar_ok = g.jac_mul_reduced(&d1_red, recovered_k) == d2_red;
            let exact_match = recovered_k == secret_k;
            assert!(
                exact_match && cert_ok && dhar_ok,
                "Panel 1A verification failed on {}",
                g.name
            );

            // Live Pollard rho on small orders <= 2^live_rho_max_bits
            let (live_rho_ops, live_rho_verified) =
                if ord_u64 <= (1u64 << live_rho_max_bits) && t_idx == 0 {
                    let (ops, ok) = jac_pollard_rho_live(&g, &d1_red, &d2_red, ord_u64, &mut rng_r);
                    assert!(ok, "live rho failed on {}", g.name);
                    (Some(ops), Some(ok))
                } else {
                    (None, None)
                };

            let expected_rho_ops = (std::f64::consts::PI * (ord_u64 as f64) / 2.0).sqrt();
            let expected_rho_us = expected_rho_ops * dhar_add_us;
            let speedup = expected_rho_ops / (poly_ops.max(1) as f64);
            let speedup_wall = expected_rho_us / poly_us.max(1.0);

            results.push(ChipFiringInstanceResult {
                graph_name: g.name.clone(),
                family: g.family.clone(),
                num_vertices: g.n,
                num_edges: g.edge_count(),
                genus,
                kappa_dec: kappa.to_dec_string(),
                kappa_bits: kappa.log2_abs(),
                generator_order_dec: best_ord.to_dec_string(),
                generator_order_bits: best_ord.log2_abs(),
                target_idx: t_idx,
                secret_k,
                recovered_k,
                exact_match,
                laplacian_cert_verified: cert_ok,
                dhar_replay_verified: dhar_ok,
                poly_ops,
                poly_us,
                dhar_add_us,
                expected_rho_ops,
                expected_rho_us,
                live_rho_ops,
                live_rho_verified,
                speedup_vs_expected_rho: speedup,
                speedup_wall_vs_expected_rho: speedup_wall,
            });
        }
    }

    results
}
