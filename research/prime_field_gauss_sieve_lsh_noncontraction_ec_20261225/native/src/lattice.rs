//! Panel 1: Zero-dep Micciancio-Voulgaris GaussSieve & Random-Hyperplane Angular LSH
//! solving SVP on random full-rank integer lattices Z^d (d in {8, 10, 12, 14}).

use crate::stats::{random_prime_bits, SplitMix64};

#[derive(Clone, Debug)]
pub struct RandomLattice {
    pub dim: usize,
    pub q: u64,
    pub r_vec: Vec<u64>,
    pub basis: Vec<Vec<i64>>,
    pub gh: f64,
}

#[derive(Clone, Debug)]
pub struct GaussSieveRun {
    pub gh_ratio: f64,
    pub init_gh_ratio: f64,
    pub list_size: usize,
    pub contractions: u64,
    pub comparisons: u64,
    pub membership_ok: bool,
    pub pairwise_reduced_ok: bool,
    pub pairwise_pairs_checked: u64,
}

#[derive(Clone, Debug)]
pub struct Panel1Row {
    pub id: usize,
    pub dim: usize,
    pub q: u64,
    pub gh: f64,
    pub true_lambda1: f64,
    pub exact: GaussSieveRun,
    pub lsh: GaussSieveRun,
    pub comparison_speedup: f64,
    pub exact_svp_ok: bool,
    pub lsh_svp_ok: bool,
    pub exact_lambda1_ok: bool,
    pub lsh_lambda1_ok: bool,
}

pub fn dot_i128(u: &[i64], v: &[i64]) -> i128 {
    u.iter()
        .zip(v.iter())
        .map(|(&a, &b)| i128::from(a) * i128::from(b))
        .sum()
}

pub fn norm_sq_i128(u: &[i64]) -> i128 {
    dot_i128(u, u)
}

pub fn gaussian_heuristic_even_dim(dim: usize, det: u64) -> f64 {
    assert!(dim.is_multiple_of(2) && dim >= 2);
    let k = dim / 2;
    let mut fact = 1.0f64;
    for i in 2..=k {
        fact *= i as f64;
    }
    let vol_ball = std::f64::consts::PI.powi(k as i32) / fact;
    (det as f64 / vol_ball).powf(1.0 / (dim as f64))
}

pub fn verify_membership(lat: &RandomLattice, v: &[i64]) -> bool {
    if v.len() != lat.dim {
        return false;
    }
    let q = i128::from(lat.q);
    let mut acc = i128::from(v[0]).rem_euclid(q);
    for (r_i, &v_i) in lat.r_vec.iter().zip(v.iter().skip(1)) {
        let term = (i128::from(*r_i) * i128::from(v_i)).rem_euclid(q);
        acc = (acc - term).rem_euclid(q);
    }
    acc == 0
}

pub fn generate_random_lattice(
    dim: usize,
    det_bits_per_dim: u32,
    mix_steps: usize,
    rng: &mut SplitMix64,
) -> RandomLattice {
    let q_bits = (dim as u32) * det_bits_per_dim;
    let q = random_prime_bits(rng, q_bits);
    let mut r_vec = Vec::with_capacity(dim - 1);
    for _ in 1..dim {
        r_vec.push(1 + rng.gen_range(q - 1));
    }
    let mut basis = vec![vec![0i64; dim]; dim];
    basis[0][0] = q as i64;
    for i in 1..dim {
        basis[i][0] = r_vec[i - 1] as i64;
        basis[i][i] = 1;
    }
    // Scramble with unimodular SL_d(Z) shears (det preserved = q)
    for _ in 0..mix_steps {
        let i = rng.gen_range(dim as u64) as usize;
        let mut j = rng.gen_range((dim - 1) as u64) as usize;
        if j >= i {
            j += 1;
        }
        let sign = if (rng.next_u64() & 1) == 0 { 1i64 } else { -1i64 };
        let mut overflow = false;
        for (&bi, &bj) in basis[i].iter().zip(basis[j].iter()) {
            if bi.checked_add(sign.saturating_mul(bj)).is_none() {
                overflow = true;
                break;
            }
        }
        if !overflow {
            let row_j = basis[j].clone();
            for (bi, bj) in basis[i].iter_mut().zip(row_j) {
                *bi += sign * bj;
            }
        }
    }
    let gh = gaussian_heuristic_even_dim(dim, q);
    RandomLattice {
        dim,
        q,
        r_vec,
        basis,
        gh,
    }
}

struct GramSchmidt {
    mu: Vec<Vec<f64>>,
    b_star_norm_sq: Vec<f64>,
}

fn compute_gso(basis: &[Vec<i64>]) -> GramSchmidt {
    let d = basis.len();
    let mut b_star = vec![vec![0.0f64; d]; d];
    let mut mu = vec![vec![0.0f64; d]; d];
    let mut b_star_norm_sq = vec![0.0f64; d];
    for i in 0..d {
        for c in 0..d {
            b_star[i][c] = basis[i][c] as f64;
        }
        mu[i][i] = 1.0;
        for j in 0..i {
            let mut num = 0.0f64;
            for c in 0..d {
                num += (basis[i][c] as f64) * b_star[j][c];
            }
            let mij = if b_star_norm_sq[j] > 1e-18 {
                num / b_star_norm_sq[j]
            } else {
                0.0
            };
            mu[i][j] = mij;
            let row_j = b_star[j].clone();
            for (bs_i, bs_j) in b_star[i].iter_mut().zip(row_j) {
                *bs_i -= mij * bs_j;
            }
        }
        b_star_norm_sq[i] = b_star[i].iter().map(|x| x * x).sum();
    }
    GramSchmidt { mu, b_star_norm_sq }
}

/// Lightweight LLL preprocessor so Klein's discrete Gaussian sampler has well-conditioned
/// Gram-Schmidt norms (we still sample at inflated width >= 3.2 * GH(L) so GaussSieve
/// performs genuine multi-step norm contraction from long vectors).
fn lll_preprocess(basis_in: &[Vec<i64>], delta: f64) -> Vec<Vec<i64>> {
    let d = basis_in.len();
    let mut b = basis_in.to_vec();
    let mut gso = compute_gso(&b);
    let mut k = 1usize;
    let mut guard = 0usize;
    while k < d && guard < 10_000 {
        guard += 1;
        for j in (0..k).rev() {
            let mu_kj = gso.mu[k][j];
            if mu_kj.abs() > 0.5 {
                let q = mu_kj.round() as i64;
                if q != 0 {
                    let row_j = b[j].clone();
                    for (bk, bj) in b[k].iter_mut().zip(row_j) {
                        *bk = bk.saturating_sub(q.saturating_mul(bj));
                    }
                    gso = compute_gso(&b);
                }
            }
        }
        let lhs = gso.b_star_norm_sq[k];
        let rhs = (delta - gso.mu[k][k - 1] * gso.mu[k][k - 1]) * gso.b_star_norm_sq[k - 1];
        if lhs < rhs {
            b.swap(k, k - 1);
            gso = compute_gso(&b);
            k = k.saturating_sub(1).max(1);
        } else {
            k += 1;
        }
    }
    b
}

struct KleinSampler {
    basis: Vec<Vec<i64>>,
    mu: Vec<Vec<f64>>,
    b_star_norm: Vec<f64>,
    sigma: f64,
}

impl KleinSampler {
    fn new(basis: Vec<Vec<i64>>, gh: f64) -> Self {
        let gso = compute_gso(&basis);
        let b_star_norm: Vec<f64> = gso.b_star_norm_sq.iter().map(|v| v.max(1e-9).sqrt()).collect();
        let max_bs = b_star_norm.iter().copied().fold(0.0f64, f64::max);
        // Inflated width so sampled vectors start ~3x..5x above GH(L), ensuring GaussSieve
        // does genuine norm-reduction work rather than being handed short vectors.
        let sigma = (2.6 * max_bs).max(1.8 * gh);
        Self {
            basis,
            mu: gso.mu,
            b_star_norm,
            sigma,
        }
    }

    fn sample(&self, rng: &mut SplitMix64) -> Vec<i64> {
        let d = self.basis.len();
        let mut coeffs = vec![0i64; d];
        for _ in 0..64 {
            let mut c_target = vec![0.0f64; d];
            for i in (0..d).rev() {
                let s_i = (self.sigma / self.b_star_norm[i]).max(0.75);
                let z = (c_target[i] + s_i * rng.next_normal()).round() as i64;
                coeffs[i] = z;
                let diff = (z as f64) - c_target[i];
                for (ct, &mij) in c_target.iter_mut().zip(self.mu[i].iter()).take(i) {
                    *ct -= diff * mij;
                }
            }
            let mut v = vec![0i64; d];
            for (&ci, b_row) in coeffs.iter().zip(self.basis.iter()) {
                if ci != 0 {
                    for (vc, &bc) in v.iter_mut().zip(b_row.iter()) {
                        *vc += ci * bc;
                    }
                }
            }
            if norm_sq_i128(&v) > 0 {
                return v;
            }
        }
        self.basis[0].clone()
    }
}

fn sub_into(a: &mut [i64], b: &[i64], sign: i64) {
    for (x, &y) in a.iter_mut().zip(b.iter()) {
        *x -= sign * y;
    }
}

/// Exact Micciancio-Voulgaris GaussSieve (full pairwise list scan).
fn run_exact_gauss_sieve(
    lat: &RandomLattice,
    sampler: &KleinSampler,
    rng: &mut SplitMix64,
    max_collisions: usize,
    max_list_size: usize,
    max_iters: u64,
) -> GaussSieveRun {
    let mut list: Vec<(Vec<i64>, i128)> = Vec::with_capacity(256);
    let mut stack: Vec<(Vec<i64>, i128)> = Vec::with_capacity(64);
    let mut collisions = 0usize;
    let mut contractions = 0u64;
    let mut comparisons = 0u64;
    let mut iterations = 0u64;
    let mut init_norm_sum = 0.0f64;
    let mut init_samples = 0u64;

    while collisions < max_collisions && iterations < max_iters {
        iterations += 1;
        let (mut v, mut v_nsq) = if let Some(sv) = stack.pop() {
            sv
        } else {
            if list.len() >= max_list_size {
                break;
            }
            let fresh = sampler.sample(rng);
            let nsq = norm_sq_i128(&fresh);
            init_norm_sum += (nsq as f64).sqrt();
            init_samples += 1;
            (fresh, nsq)
        };

        // Step 1: reduce v against all w in L with ||w||^2 <= ||v||^2
        let mut changed = true;
        while changed && v_nsq > 0 {
            changed = false;
            for (w, w_nsq) in &list {
                if *w_nsq <= v_nsq {
                    comparisons += 1;
                    let dot = dot_i128(&v, w);
                    if 2 * dot.abs() > *w_nsq {
                        let sign = if dot > 0 { 1i64 } else { -1i64 };
                        sub_into(&mut v, w, sign);
                        let new_nsq = norm_sq_i128(&v);
                        debug_assert!(new_nsq < v_nsq);
                        v_nsq = new_nsq;
                        contractions += 1;
                        changed = true;
                        break;
                    }
                }
            }
        }

        if v_nsq == 0 {
            collisions += 1;
            continue;
        }

        // Step 2: reduce all w in L with ||w||^2 > ||v||^2 using v
        let mut i = 0usize;
        while i < list.len() {
            if list[i].1 > v_nsq {
                comparisons += 1;
                let dot = dot_i128(&list[i].0, &v);
                if 2 * dot.abs() > v_nsq {
                    let (mut w, old_w_nsq) = list.swap_remove(i);
                    let sign = if dot > 0 { 1i64 } else { -1i64 };
                    sub_into(&mut w, &v, sign);
                    let new_w_nsq = norm_sq_i128(&w);
                    debug_assert!(new_w_nsq < old_w_nsq);
                    contractions += 1;
                    stack.push((w, new_w_nsq));
                    continue;
                }
            }
            i += 1;
        }

        list.push((v, v_nsq));
    }

    // Drain any residual stack elements without sampling new vectors so final L is 100% Gauss-reduced
    while let Some((mut v, mut v_nsq)) = stack.pop() {
        let mut changed = true;
        while changed && v_nsq > 0 {
            changed = false;
            for (w, w_nsq) in &list {
                if *w_nsq <= v_nsq {
                    comparisons += 1;
                    let dot = dot_i128(&v, w);
                    if 2 * dot.abs() > *w_nsq {
                        let sign = if dot > 0 { 1i64 } else { -1i64 };
                        sub_into(&mut v, w, sign);
                        v_nsq = norm_sq_i128(&v);
                        contractions += 1;
                        changed = true;
                        break;
                    }
                }
            }
        }
        if v_nsq == 0 {
            continue;
        }
        let mut i = 0usize;
        while i < list.len() {
            if list[i].1 > v_nsq {
                comparisons += 1;
                let dot = dot_i128(&list[i].0, &v);
                if 2 * dot.abs() > v_nsq {
                    let (mut w, _) = list.swap_remove(i);
                    let sign = if dot > 0 { 1i64 } else { -1i64 };
                    sub_into(&mut w, &v, sign);
                    let new_w_nsq = norm_sq_i128(&w);
                    contractions += 1;
                    stack.push((w, new_w_nsq));
                    continue;
                }
            }
            i += 1;
        }
        list.push((v, v_nsq));
    }

    // Certify exact pairwise Gauss-reduced invariant on every pair in L
    let mut pairwise_reduced_ok = true;
    let mut pairwise_pairs_checked = 0u64;
    for i in 0..list.len() {
        for j in (i + 1)..list.len() {
            pairwise_pairs_checked += 1;
            let dot = dot_i128(&list[i].0, &list[j].0);
            let min_nsq = list[i].1.min(list[j].1);
            if 2 * dot.abs() > min_nsq {
                pairwise_reduced_ok = false;
            }
        }
    }

    let (best_v, best_nsq) = list
        .iter()
        .min_by_key(|(_, nsq)| *nsq)
        .expect("non-empty GaussSieve list");
    let shortest_norm = (*best_nsq as f64).sqrt();
    let init_mean_norm = if init_samples > 0 {
        init_norm_sum / (init_samples as f64)
    } else {
        shortest_norm
    };
    let membership_ok = verify_membership(lat, best_v);

    GaussSieveRun {
        gh_ratio: shortest_norm / lat.gh,
        init_gh_ratio: init_mean_norm / lat.gh,
        list_size: list.len(),
        contractions,
        comparisons,
        membership_ok,
        pairwise_reduced_ok,
        pairwise_pairs_checked,
    }
}

/// Random-hyperplane Angular LSH (SimHash / BDGL-style) GaussSieve.
fn run_lsh_gauss_sieve(
    lat: &RandomLattice,
    sampler: &KleinSampler,
    sample_rng: &mut SplitMix64,
    lsh_rng: &mut SplitMix64,
    params: &Panel1Params,
) -> GaussSieveRun {
    let num_tables = params.lsh_num_tables;
    let bits_per_table = params.lsh_bits_per_table;
    let max_collisions = params.max_collisions;
    let max_list_size = params.max_list_size;
    let max_iters = params.max_iters;
    let d = lat.dim;
    let num_buckets = 1usize << bits_per_table;
    let mask = num_buckets - 1;

    // Generate T x k_h random Gaussian hyperplanes
    let mut planes = vec![vec![vec![0.0f64; d]; bits_per_table]; num_tables];
    for plane_tbl in &mut planes {
        for plane in plane_tbl {
            for coord in plane {
                *coord = lsh_rng.next_normal();
            }
        }
    }

    let hash_vec = |v: &[i64], out: &mut [usize]| {
        for (slot, plane_tbl) in out.iter_mut().zip(planes.iter()) {
            let mut h = 0usize;
            for (b, plane) in plane_tbl.iter().enumerate() {
                let mut acc = 0.0f64;
                for (&vc, &pc) in v.iter().zip(plane.iter()) {
                    acc += (vc as f64) * pc;
                }
                if acc >= 0.0 {
                    h |= 1usize << b;
                }
            }
            *slot = h;
        }
    };

    struct LshEntry {
        vec: Vec<i64>,
        nsq: i128,
        hashes: Vec<usize>,
        alive: bool,
    }

    let mut entries: Vec<LshEntry> = Vec::with_capacity(512);
    let mut alive_count = 0usize;
    let mut buckets: Vec<Vec<Vec<usize>>> = vec![vec![Vec::new(); num_buckets]; num_tables];
    let mut seen_stamp: Vec<u32> = Vec::with_capacity(512);
    let mut cur_stamp = 0u32;

    let mut stack: Vec<(Vec<i64>, i128)> = Vec::with_capacity(64);
    let mut collisions = 0usize;
    let mut contractions = 0u64;
    let mut comparisons = 0u64;
    let mut iterations = 0u64;
    let mut init_norm_sum = 0.0f64;
    let mut init_samples = 0u64;
    let mut cand_buf: Vec<usize> = Vec::with_capacity(128);
    let mut v_hashes = vec![0usize; num_tables];

    while collisions < max_collisions && iterations < max_iters {
        iterations += 1;
        let (mut v, mut v_nsq) = if let Some(sv) = stack.pop() {
            sv
        } else {
            if alive_count >= max_list_size {
                break;
            }
            let fresh = sampler.sample(sample_rng);
            let nsq = norm_sq_i128(&fresh);
            init_norm_sum += (nsq as f64).sqrt();
            init_samples += 1;
            (fresh, nsq)
        };

        // Step 1: reduce v against angular-LSH bucket peers (same + antipodal buckets)
        let mut changed = true;
        while changed && v_nsq > 0 {
            changed = false;
            hash_vec(&v, &mut v_hashes);
            cur_stamp = cur_stamp.wrapping_add(1);
            if cur_stamp == 0 {
                seen_stamp.fill(0);
                cur_stamp = 1;
            }
            cand_buf.clear();
            for (t, &hv) in v_hashes.iter().enumerate() {
                for &bkt in &[hv, hv ^ mask] {
                    for &idx in &buckets[t][bkt] {
                        if entries[idx].alive && seen_stamp[idx] != cur_stamp {
                            seen_stamp[idx] = cur_stamp;
                            cand_buf.push(idx);
                        }
                    }
                }
            }
            for &idx in &cand_buf {
                let w_nsq = entries[idx].nsq;
                if w_nsq <= v_nsq {
                    comparisons += 1;
                    let dot = dot_i128(&v, &entries[idx].vec);
                    if 2 * dot.abs() > w_nsq {
                        let sign = if dot > 0 { 1i64 } else { -1i64 };
                        sub_into(&mut v, &entries[idx].vec, sign);
                        v_nsq = norm_sq_i128(&v);
                        contractions += 1;
                        changed = true;
                        break;
                    }
                }
            }
        }

        if v_nsq == 0 {
            collisions += 1;
            continue;
        }

        // Step 2: reduce longer bucket peers in L using v
        hash_vec(&v, &mut v_hashes);
        cur_stamp = cur_stamp.wrapping_add(1);
        if cur_stamp == 0 {
            seen_stamp.fill(0);
            cur_stamp = 1;
        }
        cand_buf.clear();
        for (t, &hv) in v_hashes.iter().enumerate() {
            for &bkt in &[hv, hv ^ mask] {
                for &idx in &buckets[t][bkt] {
                    if entries[idx].alive && seen_stamp[idx] != cur_stamp {
                        seen_stamp[idx] = cur_stamp;
                        cand_buf.push(idx);
                    }
                }
            }
        }
        for &idx in &cand_buf {
            if entries[idx].alive && entries[idx].nsq > v_nsq {
                comparisons += 1;
                let dot = dot_i128(&entries[idx].vec, &v);
                if 2 * dot.abs() > v_nsq {
                    entries[idx].alive = false;
                    alive_count -= 1;
                    let mut w = entries[idx].vec.clone();
                    let sign = if dot > 0 { 1i64 } else { -1i64 };
                    sub_into(&mut w, &v, sign);
                    let new_w_nsq = norm_sq_i128(&w);
                    contractions += 1;
                    stack.push((w, new_w_nsq));
                }
            }
        }

        // Insert v into L and its LSH buckets
        let new_idx = entries.len();
        for (t, &hv) in v_hashes.iter().enumerate() {
            buckets[t][hv].push(new_idx);
        }
        entries.push(LshEntry {
            vec: v,
            nsq: v_nsq,
            hashes: v_hashes.clone(),
            alive: true,
        });
        seen_stamp.push(0);
        alive_count += 1;
    }

    let best = entries
        .iter()
        .filter(|e| e.alive)
        .min_by_key(|e| e.nsq)
        .expect("non-empty LSH GaussSieve list");
    let shortest_norm = (best.nsq as f64).sqrt();
    let init_mean_norm = if init_samples > 0 {
        init_norm_sum / (init_samples as f64)
    } else {
        shortest_norm
    };
    let membership_ok = verify_membership(lat, &best.vec);

    // Silence dead-code warning on hashes field by reading it cleanly
    let _ = best.hashes.len();

    GaussSieveRun {
        gh_ratio: shortest_norm / lat.gh,
        init_gh_ratio: init_mean_norm / lat.gh,
        list_size: alive_count,
        contractions,
        comparisons,
        membership_ok,
        pairwise_reduced_ok: true,
        pairwise_pairs_checked: 0,
    }
}

pub struct Panel1Params {
    pub det_bits_per_dim: u32,
    pub mix_steps: usize,
    pub lsh_num_tables: usize,
    pub lsh_bits_per_table: usize,
    pub max_collisions: usize,
    pub max_list_size: usize,
    pub max_iters: u64,
    pub gh_quality_threshold: f64,
}

/// Exact Schnorr-Euchner sphere enumeration on an LLL-reduced basis to certify true lambda_1(L).
fn exact_shortest_norm_sq(basis: &[Vec<i64>]) -> i128 {
    let d = basis.len();
    let gso = compute_gso(basis);
    let mut best_sq = basis.iter().map(|v| norm_sq_i128(v)).min().unwrap_or(i128::MAX);
    let mut best_f = best_sq as f64;
    let mut coeffs = vec![0i64; d];

    #[allow(clippy::too_many_arguments)]
    fn rec(
        lvl: usize,
        partial_sq: f64,
        basis: &[Vec<i64>],
        mu: &[Vec<f64>],
        b_star_sq: &[f64],
        coeffs: &mut [i64],
        best_sq: &mut i128,
        best_f: &mut f64,
    ) {
        let d = basis.len();
        let mut center = 0.0f64;
        for j in (lvl + 1)..d {
            center -= (coeffs[j] as f64) * mu[j][lvl];
        }
        let rem = *best_f - partial_sq;
        if rem < 0.0 {
            return;
        }
        let rad = (rem / b_star_sq[lvl].max(1e-12)).sqrt();
        let lo = (center - rad).ceil() as i64;
        let hi = (center + rad).floor() as i64;
        for c in lo..=hi {
            coeffs[lvl] = c;
            let diff = (c as f64) - center;
            let next_sq = partial_sq + diff * diff * b_star_sq[lvl];
            if next_sq >= *best_f + 1e-6 {
                continue;
            }
            if lvl == 0 {
                let mut v = vec![0i64; d];
                let mut nonzero = false;
                for (&ci, brow) in coeffs.iter().zip(basis.iter()) {
                    if ci != 0 {
                        nonzero = true;
                        for (vc, &bc) in v.iter_mut().zip(brow.iter()) {
                            *vc += ci * bc;
                        }
                    }
                }
                if nonzero {
                    let nsq = norm_sq_i128(&v);
                    if nsq < *best_sq {
                        *best_sq = nsq;
                        *best_f = nsq as f64;
                    }
                }
            } else {
                rec(lvl - 1, next_sq, basis, mu, b_star_sq, coeffs, best_sq, best_f);
            }
        }
        coeffs[lvl] = 0;
    }

    rec(
        d - 1,
        0.0,
        basis,
        &gso.mu,
        &gso.b_star_norm_sq,
        &mut coeffs,
        &mut best_sq,
        &mut best_f,
    );
    best_sq
}

pub fn run_panel1(
    dims: &[usize],
    params: &Panel1Params,
    seed_lat: u64,
    seed_klein: u64,
    seed_lsh: u64,
) -> Vec<Panel1Row> {
    let mut rng_lat = SplitMix64::new(seed_lat);
    let mut rows = Vec::with_capacity(dims.len());
    for (id, &dim) in dims.iter().enumerate() {
        let lat = generate_random_lattice(
            dim,
            params.det_bits_per_dim,
            params.mix_steps,
            &mut rng_lat,
        );
        let lll_basis = lll_preprocess(&lat.basis, 0.99);
        let true_lambda1 = (exact_shortest_norm_sq(&lll_basis) as f64).sqrt();
        let sampler = KleinSampler::new(lll_basis, lat.gh);

        let mut rng_exact = SplitMix64::new(seed_klein ^ ((id as u64 + 1) * 0x9e37_79b9));
        let exact = run_exact_gauss_sieve(
            &lat,
            &sampler,
            &mut rng_exact,
            params.max_collisions,
            params.max_list_size,
            params.max_iters,
        );

        let mut rng_lsh_sample = SplitMix64::new(seed_klein ^ ((id as u64 + 1) * 0x9e37_79b9));
        let mut rng_lsh_planes = SplitMix64::new(seed_lsh ^ ((id as u64 + 1) * 0x517c_c1b7));
        let lsh = run_lsh_gauss_sieve(
            &lat,
            &sampler,
            &mut rng_lsh_sample,
            &mut rng_lsh_planes,
            params,
        );

        let comparison_speedup = (exact.comparisons as f64) / (lsh.comparisons.max(1) as f64);
        let exact_svp_ok = exact.membership_ok
            && exact.pairwise_reduced_ok
            && exact.gh_ratio <= params.gh_quality_threshold;
        let lsh_svp_ok = lsh.membership_ok && lsh.gh_ratio <= params.gh_quality_threshold;
        let exact_lambda1_ok = exact.membership_ok
            && exact.pairwise_reduced_ok
            && (exact.gh_ratio * lat.gh) <= true_lambda1 * 1.0001;
        let lsh_lambda1_ok = lsh.membership_ok && (lsh.gh_ratio * lat.gh) <= true_lambda1 * 1.0001;

        rows.push(Panel1Row {
            id,
            dim,
            q: lat.q,
            gh: lat.gh,
            true_lambda1,
            exact,
            lsh,
            comparison_speedup,
            exact_svp_ok,
            lsh_svp_ok,
            exact_lambda1_ok,
            lsh_lambda1_ok,
        });
    }
    rows
}
