#![forbid(unsafe_code)]

use crate::ec::SplitMix64;
use std::f64::consts::PI;

/// Undirected sparse graph (possibly with self-loops if explicitly added).
#[derive(Clone, Debug)]
pub struct Graph {
    pub n: usize,
    pub adj: Vec<Vec<usize>>,
}

impl Graph {
    pub fn new(n: usize) -> Self {
        Self {
            n,
            adj: vec![Vec::new(); n],
        }
    }

    pub fn add_undirected_edge(&mut self, u: usize, v: usize) {
        if u == v {
            self.adj[u].push(u);
        } else {
            self.adj[u].push(v);
            self.adj[v].push(u);
        }
    }

    pub fn degrees(&self) -> Vec<usize> {
        self.adj.iter().map(Vec::len).collect()
    }

    pub fn avg_degree(&self) -> f64 {
        let sum: usize = self.adj.iter().map(Vec::len).sum();
        (sum as f64) / (self.n as f64)
    }

    /// Normalized adjacency matvec: y = D^{-1/2} A D^{-1/2} x.
    pub fn matvec_norm(&self, inv_sqrt_deg: &[f64], x: &[f64], out: &mut [f64]) {
        for i in 0..self.n {
            let si = inv_sqrt_deg[i];
            if si == 0.0 {
                out[i] = 0.0;
                continue;
            }
            let mut acc = 0.0;
            for &j in &self.adj[i] {
                acc += x[j] * inv_sqrt_deg[j];
            }
            out[i] = acc * si;
        }
    }

    /// Apply monotone lazy-walk power ((I + A_norm)/2)^pow to x.
    /// Since ((1 + lambda)/2)^pow is strictly increasing on [-1, 1], eigenvectors are preserved
    /// and top spectral gaps are amplified with zero interior-spectrum aliasing.
    pub fn matvec_lazy_power(&self, inv_sqrt_deg: &[f64], pow: usize, x: &[f64], out: &mut [f64]) {
        if pow <= 1 {
            self.matvec_norm(inv_sqrt_deg, x, out);
            return;
        }
        let n = self.n;
        let mut curr = x.to_vec();
        let mut next = vec![0.0; n];
        for _ in 0..pow {
            self.matvec_norm(inv_sqrt_deg, &curr, &mut next);
            for i in 0..n {
                next[i] = 0.5 * (curr[i] + next[i]);
            }
            std::mem::swap(&mut curr, &mut next);
        }
        out.copy_from_slice(&curr);
    }
}

#[inline]
pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

#[inline]
pub fn norm2(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

/// Classical cyclic Jacobi eigensolver for small symmetric m x m matrices.
/// Returns (eigenvalues_desc, eigenvectors_cols) where eigenvectors_cols[k] is k-th eigenvector.
pub fn jacobi_symmetric_eigen(mut a: Vec<Vec<f64>>) -> (Vec<f64>, Vec<Vec<f64>>) {
    let m = a.len();
    let mut v = vec![vec![0.0; m]; m];
    for (i, row) in v.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    let max_sweeps = 80;
    for _ in 0..max_sweeps {
        let mut max_off = 0.0f64;
        for (p, row) in a.iter().enumerate() {
            for &val in row.iter().skip(p + 1) {
                let apq = val.abs();
                if apq > max_off {
                    max_off = apq;
                }
            }
        }
        if max_off < 1e-14 {
            break;
        }
        for p in 0..m {
            for q in (p + 1)..m {
                let apq = a[p][q];
                if apq.abs() < 1e-15 {
                    continue;
                }
                let diff = a[q][q] - a[p][p];
                let t = if apq.abs() < 1e-30 * diff.abs() {
                    apq / diff
                } else {
                    let phi = diff / (2.0 * apq);
                    let denom = phi.abs() + (1.0 + phi * phi).sqrt();
                    if phi >= 0.0 {
                        1.0 / denom
                    } else {
                        -1.0 / denom
                    }
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                let tau = s / (1.0 + c);

                a[p][p] -= t * apq;
                a[q][q] += t * apq;
                a[p][q] = 0.0;
                a[q][p] = 0.0;

                for (r, row) in a.iter_mut().enumerate() {
                    if r != p && r != q {
                        let arp = row[p];
                        let arq = row[q];
                        let nrp = arp - s * (arq + tau * arp);
                        let nrq = arq + s * (arp - tau * arq);
                        row[p] = nrp;
                        row[q] = nrq;
                    }
                }
                let col_p: Vec<f64> = a.iter().map(|row| row[p]).collect();
                let col_q: Vec<f64> = a.iter().map(|row| row[q]).collect();
                for (r, &val) in col_p.iter().enumerate() {
                    if r != p && r != q {
                        a[p][r] = val;
                    }
                }
                for (r, &val) in col_q.iter().enumerate() {
                    if r != p && r != q {
                        a[q][r] = val;
                    }
                }
                for vr in v.iter_mut() {
                    let vp = vr[p];
                    let vq = vr[q];
                    vr[p] = vp - s * (vq + tau * vp);
                    vr[q] = vq + s * (vp - tau * vq);
                }
            }
        }
    }

    let mut pairs: Vec<(f64, usize)> = (0..m).map(|i| (a[i][i], i)).collect();
    pairs.sort_by(|x, y| y.0.total_cmp(&x.0));
    let vals: Vec<f64> = pairs.iter().map(|&(val, _)| val).collect();
    let vecs: Vec<Vec<f64>> = pairs
        .iter()
        .map(|&(_, col)| (0..m).map(|row| v[row][col]).collect())
        .collect();
    (vals, vecs)
}

#[derive(Clone, Debug)]
pub struct LanczosResult {
    pub lambda2: f64,
    pub lambda3: f64,
    pub lambda_star: f64,
    pub v2: Vec<f64>,
    pub v3: Vec<f64>,
}

fn orthogonalize_against(v: &mut [f64], basis: &[Vec<f64>]) {
    // Twice-repeated classical Gram-Schmidt (Kahan-Parlett)
    for _ in 0..2 {
        for b in basis {
            let coeff = dot(v, b);
            for (vi, &bi) in v.iter_mut().zip(b.iter()) {
                *vi -= coeff * bi;
            }
        }
    }
}

/// Deflated symmetric Lanczos on normalized adjacency A_norm (orthogonal to u0 = D^{1/2} 1 / ||D^{1/2} 1||).
/// Optional `lazy_pow` (> 1) applies ((I + A_norm)/2)^lazy_pow to amplify tiny top spectral gaps monotonically.
pub fn deflated_lanczos(
    g: &Graph,
    steps: usize,
    lazy_pow: usize,
    extra_deflate: &[Vec<f64>],
    seed: u64,
) -> LanczosResult {
    let n = g.n;
    let degs = g.degrees();
    let mut inv_sqrt_deg = vec![0.0; n];
    let mut u0 = vec![0.0; n];
    let mut vol = 0.0;
    for i in 0..n {
        if degs[i] > 0 {
            let d = degs[i] as f64;
            inv_sqrt_deg[i] = 1.0 / d.sqrt();
            u0[i] = d.sqrt();
            vol += d;
        }
    }
    let norm_u0 = vol.sqrt().max(1e-30);
    for x in &mut u0 {
        *x /= norm_u0;
    }

    let mut deflate_basis = Vec::with_capacity(1 + extra_deflate.len());
    deflate_basis.push(u0);
    for vec in extra_deflate {
        deflate_basis.push(vec.clone());
    }

    let m_max = steps.min(n.saturating_sub(deflate_basis.len())).max(2);
    let mut rng = SplitMix64::new(seed);
    let mut q = vec![0.0; n];
    for x in &mut q {
        *x = rng.next_f64() - 0.5;
    }
    orthogonalize_against(&mut q, &deflate_basis);
    let nrm = norm2(&q);
    if nrm > 0.0 {
        for x in &mut q {
            *x /= nrm;
        }
    }

    let mut basis: Vec<Vec<f64>> = Vec::with_capacity(m_max);
    let mut alphas = Vec::with_capacity(m_max);
    let mut betas = Vec::with_capacity(m_max);
    let mut w = vec![0.0; n];

    for j in 0..m_max {
        basis.push(q.clone());
        g.matvec_lazy_power(&inv_sqrt_deg, lazy_pow, &basis[j], &mut w);
        orthogonalize_against(&mut w, &deflate_basis);
        if j > 0 {
            let b_prev = betas[j - 1];
            for (wi, &qi_prev) in w.iter_mut().zip(basis[j - 1].iter()) {
                *wi -= b_prev * qi_prev;
            }
        }
        let alpha = dot(&basis[j], &w);
        alphas.push(alpha);
        for (wi, &qi) in w.iter_mut().zip(basis[j].iter()) {
            *wi -= alpha * qi;
        }
        // Full reorthogonalization against deflate_basis and Krylov basis
        orthogonalize_against(&mut w, &deflate_basis);
        orthogonalize_against(&mut w, &basis);
        let beta = norm2(&w);
        if beta < 1e-13 {
            break;
        }
        betas.push(beta);
        q = w.iter().map(|&x| x / beta).collect();
    }

    let m = alphas.len();
    let mut t_mat = vec![vec![0.0; m]; m];
    for i in 0..m {
        t_mat[i][i] = alphas[i];
        if i + 1 < m {
            t_mat[i][i + 1] = betas[i];
            t_mat[i + 1][i] = betas[i];
        }
    }
    let (eigvals, eigvecs) = jacobi_symmetric_eigen(t_mat);

    let reconstruct = |col: &[f64]| -> Vec<f64> {
        let mut y = vec![0.0; n];
        for (j, &c) in col.iter().enumerate() {
            for (yi, &bj) in y.iter_mut().zip(basis[j].iter()) {
                *yi += c * bj;
            }
        }
        orthogonalize_against(&mut y, &deflate_basis);
        let yn = norm2(&y).max(1e-30);
        for yi in &mut y {
            *yi /= yn;
        }
        y
    };

    let v2 = reconstruct(&eigvecs[0]);
    let v3 = if eigvecs.len() > 1 {
        reconstruct(&eigvecs[1])
    } else {
        vec![0.0; n]
    };

    // Always evaluate exact Rayleigh quotients on A_norm (even if lazy-power filter was used)
    let mut av2 = vec![0.0; n];
    g.matvec_norm(&inv_sqrt_deg, &v2, &mut av2);
    let lambda2 = dot(&v2, &av2);

    let mut av3 = vec![0.0; n];
    g.matvec_norm(&inv_sqrt_deg, &v3, &mut av3);
    let lambda3 = dot(&v3, &av3);

    // Nontrivial spectral radius max |lambda_i| (when lazy_pow == 1, eigvals are direct Ritz values of A_norm)
    let lambda_star = if lazy_pow <= 1 {
        eigvals
            .iter()
            .map(|x| x.abs())
            .fold(0.0f64, f64::max)
            .max(lambda2.abs())
    } else {
        lambda2.abs().max(lambda3.abs())
    };

    LanczosResult {
        lambda2,
        lambda3,
        lambda_star,
        v2,
        v3,
    }
}

/// Cheeger sweep conductance h(G) along Fiedler vector v2 (normalized by D^{-1/2} v2).
pub fn cheeger_sweep(g: &Graph, v2: &[f64]) -> f64 {
    let n = g.n;
    let degs = g.degrees();
    let total_vol: usize = degs.iter().sum();
    if total_vol == 0 || n < 2 {
        return 1.0;
    }
    let mut order: Vec<(f64, usize)> = (0..n)
        .map(|i| {
            let f = if degs[i] > 0 {
                v2[i] / (degs[i] as f64).sqrt()
            } else {
                0.0
            };
            (f, i)
        })
        .collect();
    order.sort_by(|a, b| a.0.total_cmp(&b.0));

    let sweep = |seq: &[(f64, usize)]| -> f64 {
        let mut in_s = vec![false; n];
        let mut vol_s: usize = 0;
        let mut cut: usize = 0;
        let mut best = 1.0f64;
        for &(_, u) in seq.iter().take(n - 1) {
            in_s[u] = true;
            vol_s += degs[u];
            for &v in &g.adj[u] {
                if v == u {
                    continue;
                }
                if in_s[v] {
                    cut = cut.saturating_sub(1);
                } else {
                    cut += 1;
                }
            }
            let min_vol = vol_s.min(total_vol - vol_s);
            if min_vol > 0 {
                let cond = (cut as f64) / (min_vol as f64);
                if cond < best {
                    best = cond;
                }
            }
        }
        best
    };

    let h_fwd = sweep(&order);
    order.reverse();
    let h_rev = sweep(&order);
    h_fwd.min(h_rev)
}

#[derive(Clone, Debug)]
pub struct CayleySpectrum {
    pub lambda2: f64,
    pub lambda_star: f64,
    pub spectral_gap: f64,
    pub t_mix_quarter: usize,
}

/// Exact normalized spectrum of symmetric Abelian Cayley graph Cay(Z/NZ, +-S)
/// with shifts S = {s_1, ..., s_r} (degree d = 2r) and exact lazy TV mixing time t_mix(1/4).
pub fn exact_abelian_cayley_spectrum(n: usize, shifts: &[usize], compute_tmix: bool) -> CayleySpectrum {
    let r = shifts.len();
    assert!(r > 0 && n > 1);
    let inv_r = 1.0 / (r as f64);
    let two_pi_over_n = 2.0 * PI / (n as f64);
    let mut lambda2 = f64::NEG_INFINITY;
    let mut lambda_star = 0.0f64;
    for j in 1..n {
        let mut acc = 0.0;
        for &s in shifts {
            let js = ((j as u64) * (s as u64)) % (n as u64);
            acc += (two_pi_over_n * (js as f64)).cos();
        }
        let lam = acc * inv_r;
        if lam > lambda2 {
            lambda2 = lam;
        }
        if lam.abs() > lambda_star {
            lambda_star = lam.abs();
        }
    }

    let mut t_mix = 0usize;
    if compute_tmix {
        // Exact evolution of lazy walk P_lazy = 0.5*I + 0.5*(1/(2r)) * sum_{s in +-S} T_s
        let mut p = vec![0.0f64; n];
        let mut next = vec![0.0f64; n];
        p[0] = 1.0;
        let inv_n = 1.0 / (n as f64);
        let step_w = 0.25 / (r as f64);
        let max_t = (20 * n).max(500);
        for t in 1..=max_t {
            for x in 0..n {
                let mut val = 0.5 * p[x];
                for &s in shifts {
                    let a = if x >= s { x - s } else { x + n - s };
                    let b = if x + s < n { x + s } else { x + s - n };
                    val += step_w * (p[a] + p[b]);
                }
                next[x] = val;
            }
            std::mem::swap(&mut p, &mut next);
            let mut l1 = 0.0;
            for &px in &p {
                l1 += (px - inv_n).abs();
            }
            let tv = 0.5 * l1;
            if tv <= 0.25 {
                t_mix = t;
                break;
            }
            if t == max_t {
                t_mix = max_t;
            }
        }
    }

    CayleySpectrum {
        lambda2,
        lambda_star,
        spectral_gap: 1.0 - lambda2,
        t_mix_quarter: t_mix,
    }
}

/// Exact Pearson correlation |corr(x, y)|.
pub fn abs_pearson(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len() as f64;
    if n < 2.0 {
        return 0.0;
    }
    let mx = x.iter().sum::<f64>() / n;
    let my = y.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut vx = 0.0;
    let mut vy = 0.0;
    for (&xi, &yi) in x.iter().zip(y.iter()) {
        let dx = xi - mx;
        let dy = yi - my;
        num += dx * dy;
        vx += dx * dx;
        vy += dy * dy;
    }
    let denom = (vx * vy).sqrt();
    if denom < 1e-30 {
        0.0
    } else {
        (num / denom).abs()
    }
}

/// Circular correlation between angles theta_i and phi_i:
/// max_{s in {+1,-1}} |(1/N) sum_i exp(i * (theta_i - s * phi_i))|.
/// Equals 1.0000 iff theta_i = +- phi_i + const (mod 2 pi) for all i.
pub fn abs_circular_corr(theta: &[f64], phi: &[f64]) -> f64 {
    let n = theta.len() as f64;
    let mut best = 0.0f64;
    for sign in [1.0f64, -1.0f64] {
        let mut re = 0.0;
        let mut im = 0.0;
        for (&t, &p) in theta.iter().zip(phi.iter()) {
            let d = t - sign * p;
            re += d.cos();
            im += d.sin();
        }
        let mag = (re * re + im * im).sqrt() / n;
        if mag > best {
            best = mag;
        }
    }
    best
}

/// Exact ROC-AUC via average-rank Mann-Whitney U statistic.
pub fn roc_auc(scores: &[f64], positives: &[bool]) -> f64 {
    let n = scores.len();
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(positives.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut n_pos = 0usize;
    let mut n_neg = 0usize;
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0;
    while i < n {
        let mut j = i + 1;
        while j < n && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        for &(_, is_pos) in &pairs[i..j] {
            if is_pos {
                n_pos += 1;
                rank_sum_pos += avg_rank;
            } else {
                n_neg += 1;
            }
        }
        i = j;
    }
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    let u = rank_sum_pos - (n_pos * (n_pos + 1)) as f64 / 2.0;
    u / ((n_pos * n_neg) as f64)
}

/// Best accuracy across all permutations of c labels (for c in {2, 3}).
pub fn best_label_perm_accuracy(pred: &[usize], truth: &[usize], c: usize) -> f64 {
    let perms: Vec<Vec<usize>> = if c == 2 {
        vec![vec![0, 1], vec![1, 0]]
    } else {
        vec![
            vec![0, 1, 2],
            vec![0, 2, 1],
            vec![1, 0, 2],
            vec![1, 2, 0],
            vec![2, 0, 1],
            vec![2, 1, 0],
        ]
    };
    let mut best = 0usize;
    for p in perms {
        let mut hits = 0usize;
        for (&pr, &tr) in pred.iter().zip(truth.iter()) {
            if p[pr] == tr {
                hits += 1;
            }
        }
        if hits > best {
            best = hits;
        }
    }
    (best as f64) / (truth.len() as f64)
}

/// Deterministic farthest-point k-means in 2D (v2, v3) for c-way spectral clustering.
pub fn cluster_2d(v2: &[f64], v3: &[f64], c: usize) -> Vec<usize> {
    let n = v2.len();
    let mut centers = Vec::with_capacity(c);
    // Pick first center as point with largest radius
    let mut first = 0usize;
    let mut max_r = -1.0f64;
    for i in 0..n {
        let r = v2[i] * v2[i] + v3[i] * v3[i];
        if r > max_r {
            max_r = r;
            first = i;
        }
    }
    centers.push((v2[first], v3[first]));
    while centers.len() < c {
        let mut best_i = 0usize;
        let mut best_d = -1.0f64;
        for i in 0..n {
            let mut min_d = f64::INFINITY;
            for &(cx, cy) in &centers {
                let d = (v2[i] - cx).powi(2) + (v3[i] - cy).powi(2);
                if d < min_d {
                    min_d = d;
                }
            }
            if min_d > best_d {
                best_d = min_d;
                best_i = i;
            }
        }
        centers.push((v2[best_i], v3[best_i]));
    }

    let mut assign = vec![0usize; n];
    for _ in 0..30 {
        let mut changed = false;
        for i in 0..n {
            let mut best_k = 0usize;
            let mut best_d = f64::INFINITY;
            for (k, &(cx, cy)) in centers.iter().enumerate() {
                let d = (v2[i] - cx).powi(2) + (v3[i] - cy).powi(2);
                if d < best_d {
                    best_d = d;
                    best_k = k;
                }
            }
            if assign[i] != best_k {
                assign[i] = best_k;
                changed = true;
            }
        }
        if !changed {
            break;
        }
        let mut sum_x = vec![0.0; c];
        let mut sum_y = vec![0.0; c];
        let mut cnt = vec![0usize; c];
        for i in 0..n {
            let k = assign[i];
            sum_x[k] += v2[i];
            sum_y[k] += v3[i];
            cnt[k] += 1;
        }
        for k in 0..c {
            if cnt[k] > 0 {
                centers[k] = (sum_x[k] / (cnt[k] as f64), sum_y[k] / (cnt[k] as f64));
            }
        }
    }
    assign
}

/// Ordinary least squares slope of y = a + b * x.
pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    if den < 1e-30 {
        0.0
    } else {
        num / den
    }
}
