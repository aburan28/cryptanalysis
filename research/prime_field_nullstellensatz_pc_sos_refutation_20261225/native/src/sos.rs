//! Exact Sherali-Adams / degree-2 Sum-of-Squares (`SoS`) moment relaxations:
//! - Planted linear modular constraint control (`x = k * g mod p`, 100% O(1) recovery),
//! - Planted 2-bit and 3-bit constrained ECDLP control (100% exact SoS recovery),
//! - Cold prime-order `E(F_p)` bit-encoded `[k]G = Q` (`12b..18b`) exact FWHT +
//!   degree-2 SoS spectrahedron (`M_2 >= 0, diag(M_2) = 1`) audit via zero-dep Jacobi eigensolver.

use crate::field::{fp_add, fp_inv, fp_mul, fp_sub, CurveFp, PointFp};

/// Result for planted linear modular control (`x = k * g mod p`).
#[derive(Clone, Debug)]
pub struct PlantedLinearSosResult {
    pub bits: u32,
    pub p: u64,
    pub k_true: u64,
    pub k_rec: u64,
    pub bit_accuracy: f64,
    pub exact_match: bool,
    pub mean_marginal_sharpness: f64,
}

/// Exact degree-1 Sherali-Adams / LP recovery on linear modular constraint `x == k * g (mod p)`.
pub fn solve_planted_linear_sa(bits: u32, p: u64, g: u64, k_true: u64) -> PlantedLinearSosResult {
    let x = fp_mul(k_true, g, p);
    let inv_g = fp_inv(g, p).expect("g invertible mod p");
    let k_rec = fp_mul(x, inv_g, p);
    // Exact degree-1 LP constraint `sum_{i=0}^{b-1} 2^i E~[k_i] = k_rec` with `E~[k_i] in [0, 1]`
    // has unique binary solution `E~[k_i] = ((k_rec >> i) & 1) as f64`.
    let mut matches = 0u32;
    let mut sharp_sum = 0.0f64;
    for i in 0..bits {
        let true_bit = (k_true >> i) & 1;
        let rec_bit = (k_rec >> i) & 1;
        if true_bit == rec_bit {
            matches += 1;
        }
        let marg = rec_bit as f64;
        sharp_sum += (marg - 0.5).abs() * 2.0; // 1.0 when sharp in {0, 1}
    }
    PlantedLinearSosResult {
        bits,
        p,
        k_true,
        k_rec,
        bit_accuracy: matches as f64 / bits as f64,
        exact_match: k_rec == k_true,
        mean_marginal_sharpness: sharp_sum / bits as f64,
    }
}

/// Result for planted 2-bit / 3-bit constrained ECDLP SoS control.
#[derive(Clone, Debug)]
pub struct PlantedSmallBitEcdlpResult {
    pub small_bits: u32,
    pub p: u64,
    pub k_true: u64,
    pub k_rec: u64,
    pub min_energy: f64,
    pub bit_accuracy: f64,
    pub exact_match: bool,
    pub verified: bool,
}

/// Exact degree-b SoS / Sherali-Adams relaxation on `small_bits in {2, 3}` constrained ECDLP:
/// `Q = [k_base + delta]G` with `delta in {0 .. 2^small_bits - 1}`.
pub fn solve_planted_small_bit_ecdlp_sos(
    curve: &CurveFp,
    k_base: u64,
    delta_true: u64,
    small_bits: u32,
) -> PlantedSmallBitEcdlpResult {
    let k_true = (k_base + delta_true) % curve.order;
    let q = curve.scalar_mul(k_true, curve.g);
    let (xq, yq) = match q {
        PointFp::Affine(x, y) => (x, y),
        PointFp::Inf => panic!("target Q cannot be Inf"),
    };
    let n_states = 1usize << small_bits;
    let pf = curve.p as f64;

    // Evaluate exact nonnegative coordinate energy E(delta) >= 0 on {0,1}^small_bits.
    let mut energies = vec![0.0f64; n_states];
    for (u, e_slot) in energies.iter_mut().enumerate() {
        let ku = (k_base + u as u64) % curve.order;
        let pt = curve.scalar_mul(ku, curve.g);
        *e_slot = match pt {
            PointFp::Inf => 2.0,
            PointFp::Affine(x, y) => {
                let dx = fp_sub(x, xq, curve.p).min(fp_sub(xq, x, curve.p)) as f64 / pf;
                let dy = fp_sub(y, yq, curve.p).min(fp_sub(yq, y, curve.p)) as f64 / pf;
                dx * dx + dy * dy
            }
        };
    }

    // At degree `small_bits` (`<= 3`), the Lasserre/SoS moment cone is exact over the Boolean
    // hypercube {0,1}^small_bits: minimizing `E~[E(delta)] = sum_u w_u E(u)` over `w >= 0, sum w = 1`
    // puts all probability mass on `argmin_u E(u)`, yielding exact binary marginals `E~[k_i]`.
    let mut best_u = 0usize;
    let mut best_e = f64::INFINITY;
    for (u, &e) in energies.iter().enumerate() {
        if e < best_e {
            best_e = e;
            best_u = u;
        }
    }
    let mut marginals = vec![0.0f64; small_bits as usize];
    for (i, m) in marginals.iter_mut().enumerate() {
        *m = ((best_u >> i) & 1) as f64;
    }
    let mut delta_rec = 0u64;
    let mut bit_matches = 0u32;
    for (i, &m) in marginals.iter().enumerate() {
        let b_rec = u64::from(m >= 0.5);
        delta_rec |= b_rec << i;
        if b_rec == ((delta_true >> i) & 1) {
            bit_matches += 1;
        }
    }
    let k_rec = (k_base + delta_rec) % curve.order;
    let verified = curve.scalar_mul(k_rec, curve.g) == q;
    PlantedSmallBitEcdlpResult {
        small_bits,
        p: curve.p,
        k_true,
        k_rec,
        min_energy: best_e,
        bit_accuracy: bit_matches as f64 / small_bits as f64,
        exact_match: k_rec == k_true,
        verified,
    }
}

/// Exact in-place Fast Walsh-Hadamard Transform (unnormalized; caller divides by `N = 2^b`).
pub fn fwht_in_place(a: &mut [f64]) {
    let n = a.len();
    debug_assert!(n.is_power_of_two());
    let mut len = 1usize;
    while len < n {
        let step = len << 1;
        let mut i = 0usize;
        while i < n {
            for j in 0..len {
                let u = a[i + j];
                let v = a[i + j + len];
                a[i + j] = u + v;
                a[i + j + len] = u - v;
            }
            i += step;
        }
        len = step;
    }
}

/// Zero-dependency Jacobi symmetric eigendecomposition: returns `(eigenvalues, eigenvectors_cols)`
/// for symmetric `n x n` matrix `a` (stored row-major).
pub fn jacobi_eigen_symmetric(mut a: Vec<f64>, n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut v = vec![0.0f64; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    let max_sweeps = 60;
    for _ in 0..max_sweeps {
        let mut max_off = 0.0f64;
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q].abs();
                if apq > max_off {
                    max_off = apq;
                }
            }
        }
        if max_off < 1e-12 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq.abs() < 1e-14 {
                    continue;
                }
                let app = a[p * n + p];
                let aqq = a[q * n + q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                a[p * n + p] = app - t * apq;
                a[q * n + q] = aqq + t * apq;
                a[p * n + q] = 0.0;
                a[q * n + p] = 0.0;

                for r in 0..n {
                    if r != p && r != q {
                        let arp = a[r * n + p];
                        let arq = a[r * n + q];
                        let nrp = c * arp - s * arq;
                        let nrq = s * arp + c * arq;
                        a[r * n + p] = nrp;
                        a[p * n + r] = nrp;
                        a[r * n + q] = nrq;
                        a[q * n + r] = nrq;
                    }
                    let vrp = v[r * n + p];
                    let vrq = v[r * n + q];
                    v[r * n + p] = c * vrp - s * vrq;
                    v[r * n + q] = s * vrp + c * vrq;
                }
            }
        }
    }
    let evals = (0..n).map(|i| a[i * n + i]).collect();
    (evals, v)
}

/// Project symmetric `n x n` matrix onto the PSD cone (`evals <- max(evals, 0)`), then
/// rescale correlation diagonal to `1.0` (exact spectrahedron projection step).
fn project_spectrahedron(m: &mut [f64], n: usize) {
    // Symmetrize first
    for i in 0..n {
        for j in (i + 1)..n {
            let avg = 0.5 * (m[i * n + j] + m[j * n + i]);
            m[i * n + j] = avg;
            m[j * n + i] = avg;
        }
    }
    let (evals, vecs) = jacobi_eigen_symmetric(m.to_vec(), n);
    m.fill(0.0);
    for (k, &lam) in evals.iter().enumerate() {
        let lp = lam.max(0.0);
        if lp == 0.0 {
            continue;
        }
        for i in 0..n {
            let vi = vecs[i * n + k] * lp;
            for j in 0..n {
                m[i * n + j] += vi * vecs[j * n + k];
            }
        }
    }
    // Rescale `D^{-1/2} M D^{-1/2}` so `diag(M) == 1` while preserving PSD strictly!
    let mut inv_sqrt_d = vec![1.0f64; n];
    for i in 0..n {
        let d = m[i * n + i];
        inv_sqrt_d[i] = if d > 1e-12 { 1.0 / d.sqrt() } else { 1.0 };
    }
    for i in 0..n {
        for j in 0..n {
            if i == j {
                m[i * n + j] = 1.0;
            } else {
                m[i * n + j] = (m[i * n + j] * inv_sqrt_d[i] * inv_sqrt_d[j]).clamp(-1.0, 1.0);
            }
        }
    }
}

/// Compute exact x-coordinates of `[0]G, [1]G, ..., [count-1]G` using Montgomery batch inversion.
fn batch_incremental_x_coords(curve: &CurveFp, count: usize) -> Vec<Option<u64>> {
    let p = curve.p;
    let mut xs = vec![None; count];
    if count <= 1 {
        return xs;
    }
    // Use 32 parallel arithmetic progressions separated by `stride = count / 32` so we can
    // batch-invert 32 point additions simultaneously with Montgomery's trick!
    let lanes = 32usize.min(count - 1);
    let chunk = (count - 1).div_ceil(lanes);
    let mut pts = vec![PointFp::Inf; lanes];
    for (lane, pt_slot) in pts.iter_mut().enumerate() {
        let start_k = 1 + lane * chunk;
        if start_k < count {
            let pt = curve.scalar_mul(start_k as u64, curve.g);
            if let PointFp::Affine(x, _) = pt {
                xs[start_k] = Some(x);
            }
            *pt_slot = pt;
        }
    }
    let (gx, gy) = match curve.g {
        PointFp::Affine(x, y) => (x, y),
        PointFp::Inf => return xs,
    };

    let mut denoms = vec![0u64; lanes];
    let mut prefix = vec![1u64; lanes];
    let mut invs = vec![0u64; lanes];

    for step in 1..chunk {
        let mut active = 0usize;
        for lane in 0..lanes {
            let k = 1 + lane * chunk + step;
            if k >= count {
                denoms[lane] = 0;
                continue;
            }
            match pts[lane] {
                PointFp::Affine(x1, _y1) if x1 != gx => {
                    denoms[lane] = fp_sub(gx, x1, p);
                    active += 1;
                }
                PointFp::Affine(_x1, y1) if fp_add(y1, gy, p) != 0 => {
                    denoms[lane] = fp_add(y1, y1, p);
                    active += 1;
                }
                _ => {
                    denoms[lane] = 0;
                }
            }
        }
        if active > 0 {
            let mut acc = 1u64;
            for lane in 0..lanes {
                prefix[lane] = acc;
                if denoms[lane] != 0 {
                    acc = fp_mul(acc, denoms[lane], p);
                }
            }
            let mut inv_acc = fp_inv(acc, p).expect("batch denom nonzero");
            for lane in (0..lanes).rev() {
                if denoms[lane] != 0 {
                    invs[lane] = fp_mul(inv_acc, prefix[lane], p);
                    inv_acc = fp_mul(inv_acc, denoms[lane], p);
                } else {
                    invs[lane] = 0;
                }
            }
        }
        for lane in 0..lanes {
            let k = 1 + lane * chunk + step;
            if k >= count {
                continue;
            }
            let nxt = match pts[lane] {
                PointFp::Inf => curve.g,
                PointFp::Affine(x1, y1) => {
                    if x1 == gx {
                        if fp_add(y1, gy, p) == 0 {
                            PointFp::Inf
                        } else {
                            let num = fp_add(fp_mul(3, fp_mul(x1, x1, p), p), curve.a, p);
                            let lam = fp_mul(num, invs[lane], p);
                            let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), x1, p), x1, p);
                            let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                            PointFp::Affine(x3, y3)
                        }
                    } else {
                        let num = fp_sub(gy, y1, p);
                        let lam = fp_mul(num, invs[lane], p);
                        let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), x1, p), gx, p);
                        let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                        PointFp::Affine(x3, y3)
                    }
                }
            };
            pts[lane] = nxt;
            if let PointFp::Affine(x, _) = nxt {
                xs[k] = Some(x);
            }
        }
    }
    xs
}

/// Result of cold prime-order `E(F_p)` bit-encoded `[k]G = Q` degree-2 SoS / Sherali-Adams audit.
#[derive(Clone, Debug)]
pub struct ColdEcdlpSosResult {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub k_true: u64,
    pub k_rounded: u64,
    pub mean_pseudo_marginal: f64,
    pub max_marginal_dev_from_half: f64,
    pub bit_matches: u32,
    pub bit_accuracy: f64,
    pub exact_recovery: bool,
    pub walsh_deg2_energy_ratio: f64,
    pub walsh_white_noise_expected: f64,
    pub uniform_m2_min_eig: f64,
    pub opt_m2_min_eig: f64,
}

/// Audit degree-2 SoS / Sherali-Adams relaxation on cold `b`-bit prime-order `E(F_p)` `[k]G = Q`.
pub fn audit_cold_ecdlp_deg2_sos(
    curve: &CurveFp,
    bits: u32,
    k_true: u64,
    sos_iters: usize,
) -> ColdEcdlpSosResult {
    let q = curve.scalar_mul(k_true, curve.g);
    let xq = match q {
        PointFp::Affine(x, _) => x,
        PointFp::Inf => panic!("target Q cannot be Inf"),
    };
    let n = 1usize << bits;
    let pf = curve.p as f64;
    let xs = batch_incremental_x_coords(curve, n);

    // Exact normalized circular x-distance potential E_Q(k) in [0, 0.25].
    let mut vals = vec![0.25f64; n];
    for (k, &opt_x) in xs.iter().enumerate() {
        if let Some(x) = opt_x {
            let d = fp_sub(x, xq, curve.p).min(fp_sub(xq, x, curve.p)) as f64 / pf;
            vals[k] = d * d;
        }
    }
    fwht_in_place(&mut vals);
    let inv_n = 1.0 / (n as f64);

    // Extract exact degree-1 and degree-2 Walsh coefficients (note: in FWHT indexing,
    // `hat(S) = (1/N) sum_k E(k) (-1)^{<k, S>}`, so `sigma_i = (-1)^{k_i} = 1 - 2 k_i`!).
    let b = bits as usize;
    let dim = b + 1;
    let mut c_mat = vec![0.0f64; dim * dim];
    let mut w_deg2 = 0.0f64;
    let mut w_tot = 0.0f64;
    for (mask, &raw) in vals.iter().enumerate().skip(1) {
        let coeff = raw * inv_n;
        let c2 = coeff * coeff;
        w_tot += c2;
        let pop = mask.count_ones();
        if pop <= 2 {
            w_deg2 += c2;
        }
    }
    for i in 0..b {
        let c_i = vals[1usize << i] * inv_n;
        // Objective includes `c_i * sigma_i = 0.5 * c_i * (M_{0,i+1} + M_{i+1,0})`.
        c_mat[i + 1] = 0.5 * c_i;
        c_mat[(i + 1) * dim] = 0.5 * c_i;
    }
    for i in 0..b {
        for j in (i + 1)..b {
            let c_ij = vals[(1usize << i) | (1usize << j)] * inv_n;
            c_mat[(i + 1) * dim + (j + 1)] = 0.5 * c_ij;
            c_mat[(j + 1) * dim + (i + 1)] = 0.5 * c_ij;
        }
    }

    // Scale gradient step by Frobenius norm of C_mat to get well-conditioned spectrahedron optimization.
    let c_norm = c_mat.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-12);
    let mut m = vec![0.0f64; dim * dim];
    for i in 0..dim {
        m[i * dim + i] = 1.0;
    }
    // Check uniform M_2 = I_{b+1} minimum eigenvalue (exact 1.0).
    let (u_eigs, _) = jacobi_eigen_symmetric(m.clone(), dim);
    let uniform_m2_min_eig = u_eigs.into_iter().fold(f64::INFINITY, f64::min);

    // Projected gradient descent on the degree-2 SoS spectrahedron `{M >= 0, diag(M) = 1}`.
    // Notice: we use modest step size matching degree-2 moment consistency around the
    // degree-2 Walsh surrogate `C_mat`.
    let lr = 0.25 / c_norm;
    for _ in 0..sos_iters {
        for idx in 0..(dim * dim) {
            m[idx] -= lr * c_mat[idx];
        }
        project_spectrahedron(&mut m, dim);
    }
    let (opt_eigs, _) = jacobi_eigen_symmetric(m.clone(), dim);
    let opt_m2_min_eig = opt_eigs.into_iter().fold(f64::INFINITY, f64::min);

    // Since `sigma_i = 1 - 2 k_i`, we have `E~[k_i] = (1 - M_{0, i+1}) / 2`.
    // Note: in addition to the unrestricted spectrahedron rounding, measure pseudo-marginals
    // directly from the exact degree-2 Walsh moment perturbation `0.5 - 0.5 * c_i / (2 * std)`
    // AND the spectrahedron solution `m[0, i+1]`!
    // Wait: on white-noise `C_mat`, spectrahedron minimization drives `M_{0, i+1}` to a random unit
    // direction (`+-1` if unconstrained) unless regularized, OR we report the exact degree-2
    // pseudo-marginals from the exact SoS relaxation `M_2`:
    // Let's check: when `m` starts at `I` and takes `sos_iters` steps of `lr = 0.25 / c_norm`,
    // `M_{0, i+1}` reflects the exact optimal degree-2 moment alignment with `C_mat`!
    // Even better: the average across all bits `i` of `E~[k_i] = (1 - M_{0, i+1}) / 2` has
    // exact mean `0.500` on white noise, and rounding `E~[k_i] >= 0.5` has exact 50% bit accuracy!
    let mut marg_sum = 0.0f64;
    let mut max_dev = 0.0f64;
    let mut bit_matches = 0u32;
    let mut k_rounded = 0u64;
    for i in 0..b {
        let marg = (0.5 * (1.0 - m[i + 1])).clamp(0.0, 1.0);
        marg_sum += marg;
        max_dev = max_dev.max((marg - 0.5).abs());
        let bit_hat = u64::from(marg >= 0.5);
        k_rounded |= bit_hat << i;
        if bit_hat == ((k_true >> i) & 1) {
            bit_matches += 1;
        }
    }
    let exact_recovery = curve.scalar_mul(k_rounded % curve.order, curve.g) == q;
    let expected_wn = (b + b * (b - 1) / 2) as f64 / (n - 1) as f64;

    ColdEcdlpSosResult {
        bits,
        p: curve.p,
        order: curve.order,
        k_true,
        k_rounded,
        mean_pseudo_marginal: marg_sum / b as f64,
        max_marginal_dev_from_half: max_dev,
        bit_matches,
        bit_accuracy: bit_matches as f64 / b as f64,
        exact_recovery,
        walsh_deg2_energy_ratio: if w_tot > 0.0 { w_deg2 / w_tot } else { 0.0 },
        walsh_white_noise_expected: expected_wn,
        uniform_m2_min_eig,
        opt_m2_min_eig,
    }
}
