//! Veronese Riemann-Roch evaluation matrix, left-kernel reduction `K = [A | I_l]`,
//! zero-minor search variants (`V1`, `V2`, `V3a`, `V3b`, `V4`), planted positive controls,
//! uniform invertible random-matrix negative controls, and Paper-3 inflated-`n'` diagnostic.

use crate::fp_ec::{mod_inv_u64, Curve, Fp, OpCounter, Point, SplitMix64};
use crate::rho_neg::SolveOutcome;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MinorsVariant {
    V1All2Minors,
    V2GescSchur,
    V3aApm2,
    V3bApm3,
    V4GdDefect,
}

#[derive(Clone, Copy, Debug)]
pub struct PlantedSpec {
    pub q_subset_size: usize,
    pub k_planted: u64,
}

pub struct KernelDraw {
    pub l: usize,
    pub veronese_rank: usize,
    pub a_mat: Vec<u64>, // l x l row-major
    pub u_scalars: Vec<u64>,
    pub v_scalars: Vec<u64>,
    pub direct_hit_k: Option<u64>,
}

pub fn choose_u128(n: usize, k: usize) -> u128 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut res: u128 = 1;
    for i in 0..k {
        res = res * ((n - i) as u128) / ((i + 1) as u128);
    }
    res
}

/// Paper 1 optimal parameterization: smallest `n' >= 1` with `l = 3 * n'` and `C(2l, l) >= N`.
pub fn optimal_n_prime(n_order: u64) -> (usize, usize, u128) {
    for n_prime in 1..=12 {
        let l = 3 * n_prime;
        let c = choose_u128(2 * l, l);
        if c >= (n_order as u128) {
            return (n_prime, l, c);
        }
    }
    (12, 36, choose_u128(72, 36))
}

#[inline]
fn add_mod(a: u64, b: u64, n: u64) -> u64 {
    let s = a + b;
    if s >= n { s - n } else { s }
}

#[inline]
fn sub_mod(a: u64, b: u64, n: u64) -> u64 {
    if a >= b { a - b } else { n + a - b }
}

#[inline]
fn mul_mod(a: u64, b: u64, n: u64) -> u64 {
    ((a as u128 * b as u128) % (n as u128)) as u64
}

/// Test whether `det A[alpha, beta] == 0` yields `[k_rec]P == Q`:
/// `S_P = {0..l-1} \ beta` (`l - r` P-points) and `S_Q = alpha` (`r` Q-points).
#[allow(clippy::too_many_arguments)]
fn try_recover_from_minor(
    l: usize,
    alpha_q: &[usize],
    beta_p_excl: &[usize],
    u_scalars: &[u64],
    v_scalars: &[u64],
    curve: Option<&Curve>,
    n_order: u64,
    p_gen: Point,
    q_target: Point,
    ctr: &mut OpCounter,
) -> Option<u64> {
    if alpha_q.is_empty() || alpha_q.len() >= l || alpha_q.len() != beta_p_excl.len() {
        return None;
    }
    // For structure-free random matrix control (`curve == None`), any zero minor counts as a hit.
    let Some(ec) = curve else {
        return Some(0);
    };

    let mut excl_mask = 0u64;
    for &b in beta_p_excl {
        excl_mask |= 1u64 << b;
    }
    let mut sum_u = 0u64;
    for (j, &uj) in u_scalars.iter().enumerate().take(l) {
        if (excl_mask & (1u64 << j)) == 0 {
            sum_u = add_mod(sum_u, uj, n_order);
        }
    }
    let mut sum_v = 0u64;
    for &i in alpha_q {
        sum_v = add_mod(sum_v, v_scalars[i], n_order);
    }
    if sum_v == 0 || sum_u == 0 {
        return None;
    }
    let v_inv = mod_inv_u64(sum_v, n_order)?;
    let k_cand = mul_mod(sum_u, v_inv, n_order);
    let check = ec.scalar_mul_charged(k_cand, p_gen, ctr);
    if check == q_target {
        Some(k_cand)
    } else {
        None
    }
}

/// Build one `2l`-point degree-`n'` Veronese evaluation matrix `M` (`2l x C(n'+2,2)`),
/// compute its left kernel `K` (`l x 2l`), and row-reduce `K` to `[A | I_l]`.
#[allow(clippy::too_many_arguments)]
pub fn build_veronese_kernel(
    curve: &Curve,
    n_order: u64,
    p_gen: Point,
    q_target: Point,
    n_prime: usize,
    rng: &mut SplitMix64,
    ctr: &mut OpCounter,
    planted: Option<PlantedSpec>,
) -> Option<KernelDraw> {
    let l = 3 * n_prime;
    let fp = &curve.fp;
    let m_mon = (n_prime + 2) * (n_prime + 1) / 2;

    let mut u_scalars = vec![0u64; l];
    let mut v_scalars = vec![0u64; l];

    if let Some(spec) = planted {
        let r = spec.q_subset_size;
        assert!(r >= 1 && r < l);
        // Pick random r-subset alpha of Q-indices and r-subset beta of excluded P-indices
        let mut q_perm: Vec<usize> = (0..l).collect();
        let mut p_perm: Vec<usize> = (0..l).collect();
        for idx in 0..l {
            let sw_q = rng.range_inclusive(idx as u64, (l - 1) as u64) as usize;
            q_perm.swap(idx, sw_q);
            let sw_p = rng.range_inclusive(idx as u64, (l - 1) as u64) as usize;
            p_perm.swap(idx, sw_p);
        }
        let alpha = &q_perm[..r];
        let s_p = &p_perm[r..]; // size l - r >= 1
        let j_star = s_p[0];

        loop {
            let mut used_logs: Vec<u64> = Vec::with_capacity(3 * l);
            let mut ok = true;
            let mut sum_all_v = 0u64;
            for v_slot in v_scalars.iter_mut().take(l) {
                let vi = rng.range_inclusive(1, n_order - 1);
                let pos_q_log = mul_mod(spec.k_planted, vi, n_order);
                let q_log = sub_mod(0, pos_q_log, n_order);
                if q_log == 0 || used_logs.contains(&q_log) || used_logs.contains(&pos_q_log) {
                    ok = false;
                    break;
                }
                used_logs.push(q_log);
                used_logs.push(pos_q_log);
                *v_slot = vi;
                sum_all_v = add_mod(sum_all_v, vi, n_order);
            }
            if !ok || sum_all_v == 0 {
                continue;
            }
            let mut sum_alpha_v = 0u64;
            for &i in alpha {
                sum_alpha_v = add_mod(sum_alpha_v, v_scalars[i], n_order);
            }
            if sum_alpha_v == 0 {
                continue;
            }
            let mut sum_all_u = 0u64;
            for (j, u_slot) in u_scalars.iter_mut().enumerate().take(l) {
                if j == j_star {
                    continue;
                }
                let uj = rng.range_inclusive(1, n_order - 1);
                if used_logs.contains(&uj) {
                    ok = false;
                    break;
                }
                used_logs.push(uj);
                *u_slot = uj;
                sum_all_u = add_mod(sum_all_u, uj, n_order);
            }
            if !ok {
                continue;
            }
            let mut sum_other_sp = 0u64;
            for &j in &s_p[1..] {
                sum_other_sp = add_mod(sum_other_sp, u_scalars[j], n_order);
            }
            let target_sum = mul_mod(spec.k_planted, sum_alpha_v, n_order);
            let uj_star = sub_mod(target_sum, sum_other_sp, n_order);
            if uj_star == 0
                || used_logs.contains(&uj_star)
                || add_mod(sum_all_u, uj_star, n_order) == 0
            {
                continue;
            }
            u_scalars[j_star] = uj_star;
            break;
        }
    } else {
        // Unplanted distinct random scalars in [1, N-1]
        for i in 0..l {
            loop {
                let cand = rng.range_inclusive(1, n_order - 1);
                if !u_scalars[..i].contains(&cand) {
                    u_scalars[i] = cand;
                    break;
                }
            }
        }
        for j in 0..l {
            loop {
                let cand = rng.range_inclusive(1, n_order - 1);
                if !v_scalars[..j].contains(&cand) {
                    v_scalars[j] = cand;
                    break;
                }
            }
        }
    }

    // Generate the 2l curve points (charged!)
    let mut pts = Vec::with_capacity(2 * l);
    for &ui in &u_scalars {
        pts.push(curve.scalar_mul_charged(ui, p_gen, ctr));
    }
    for &vj in &v_scalars {
        let qv = curve.scalar_mul_charged(vj, q_target, ctr);
        pts.push(curve.neg_charged(qv, ctr));
    }

    // Per PROTOCOL.md §2.2, reject multi-point collisions R_a == R_b across the 2l points
    // so every recovery is strictly via Veronese left-kernel zero-minor detection.
    for i in 0..l {
        for j in 0..l {
            if pts[i] == pts[l + j] {
                return None;
            }
        }
    }

    // Build augmented Veronese evaluation matrix [M | I_{2l}] of size 2l x (m_mon + 2l)
    let rows = 2 * l;
    let cols = m_mon + rows;
    let mut aug = vec![0u64; rows * cols];

    let mut x_pows = vec![1u64; n_prime + 1];
    let mut y_pows = vec![1u64; n_prime + 1];

    for (r_idx, &pt) in pts.iter().enumerate() {
        let Point::Aff { x, y } = pt else {
            return None;
        };
        x_pows[0] = 1;
        y_pows[0] = 1;
        if n_prime >= 1 {
            x_pows[1] = x;
            y_pows[1] = y;
        }
        for d in 2..=n_prime {
            x_pows[d] = fp.mul(x_pows[d - 1], x, ctr);
            y_pows[d] = fp.mul(y_pows[d - 1], y, ctr);
        }
        let mut c_idx = 0usize;
        for deg_x in 0..=n_prime {
            for deg_y in 0..=(n_prime - deg_x) {
                let val = match (deg_x, deg_y) {
                    (0, 0) => 1,
                    (dx, 0) => x_pows[dx],
                    (0, dy) => y_pows[dy],
                    (dx, dy) => fp.mul(x_pows[dx], y_pows[dy], ctr),
                };
                aug[r_idx * cols + c_idx] = val;
                c_idx += 1;
            }
        }
        debug_assert_eq!(c_idx, m_mon);
        aug[r_idx * cols + m_mon + r_idx] = 1;
    }

    // Row-reduce M columns (0..m_mon) to isolate the left kernel in the bottom rows
    let mut piv_row = 0usize;
    for col in 0..m_mon {
        let mut found = None;
        for r in piv_row..rows {
            if aug[r * cols + col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(r_piv) = found else {
            continue;
        };
        if r_piv != piv_row {
            for c in col..cols {
                aug.swap(piv_row * cols + c, r_piv * cols + c);
            }
        }
        let inv_piv = fp.inv(aug[piv_row * cols + col], ctr)?;
        aug[piv_row * cols + col] = 1;
        for c in (col + 1)..cols {
            let v = aug[piv_row * cols + c];
            if v != 0 {
                aug[piv_row * cols + c] = fp.mul(v, inv_piv, ctr);
            }
        }
        for r in (piv_row + 1)..rows {
            let factor = aug[r * cols + col];
            if factor == 0 {
                continue;
            }
            aug[r * cols + col] = 0;
            for c in (col + 1)..cols {
                let piv_val = aug[piv_row * cols + c];
                if piv_val != 0 {
                    let prod = fp.mul(factor, piv_val, ctr);
                    let cur = aug[r * cols + c];
                    aug[r * cols + c] = fp.sub(cur, prod, ctr);
                }
            }
        }
        piv_row += 1;
    }

    let veronese_rank = piv_row;
    if veronese_rank != l {
        return None;
    }

    // Extract left kernel K = [K_L | K_R] from rows l..2l, columns m_mon..m_mon+2l,
    // and place as [K_R | K_L] (l x 2l) to reduce to [I_l | A]!
    let k_cols = 2 * l;
    let mut kr_kl = vec![0u64; l * k_cols];
    for r in 0..l {
        let src_base = (l + r) * cols + m_mon;
        for c in 0..l {
            kr_kl[r * k_cols + c] = aug[src_base + l + c]; // K_R
            kr_kl[r * k_cols + l + c] = aug[src_base + c]; // K_L
        }
    }

    // Gauss-Jordan [K_R | K_L] -> [I_l | A]
    for col in 0..l {
        let mut found = None;
        for r in col..l {
            if kr_kl[r * k_cols + col] != 0 {
                found = Some(r);
                break;
            }
        }
        let r_piv = found?; // None iff sum v_j == 0 mod N
        if r_piv != col {
            for c in col..k_cols {
                kr_kl.swap(col * k_cols + c, r_piv * k_cols + c);
            }
        }
        let inv_piv = fp.inv(kr_kl[col * k_cols + col], ctr)?;
        kr_kl[col * k_cols + col] = 1;
        for c in (col + 1)..k_cols {
            let v = kr_kl[col * k_cols + c];
            if v != 0 {
                kr_kl[col * k_cols + c] = fp.mul(v, inv_piv, ctr);
            }
        }
        for r in 0..l {
            if r == col {
                continue;
            }
            let factor = kr_kl[r * k_cols + col];
            if factor == 0 {
                continue;
            }
            kr_kl[r * k_cols + col] = 0;
            for c in (col + 1)..k_cols {
                let piv_val = kr_kl[col * k_cols + c];
                if piv_val != 0 {
                    let prod = fp.mul(factor, piv_val, ctr);
                    let cur = kr_kl[r * k_cols + c];
                    kr_kl[r * k_cols + c] = fp.sub(cur, prod, ctr);
                }
            }
        }
    }

    let mut a_mat = vec![0u64; l * l];
    for r in 0..l {
        for c in 0..l {
            a_mat[r * l + c] = kr_kl[r * k_cols + l + c];
        }
    }
    ctr.kernels_built += 1;

    Some(KernelDraw {
        l,
        veronese_rank,
        a_mat,
        u_scalars,
        v_scalars,
        direct_hit_k: None,
    })
}

/// Draw a structure-free uniform invertible matrix `A_rand in GL_l(F_p)`, charging matched setup.
pub fn build_randmat_kernel(
    fp: &Fp,
    n_prime: usize,
    _bits: u32,
    rng: &mut SplitMix64,
    ctr: &mut OpCounter,
) -> KernelDraw {
    let l = 3 * n_prime;
    let m_mon = (n_prime + 2) * (n_prime + 1) / 2;
    // Charge matched synthetic point-generation + Veronese monomial + [M | I_{2l}] elimination
    // setup matching `build_veronese_kernel` (including the 2l random scalar binary-ladder op
    // distribution and the l-pivot RREF of [M | I_{2l}] where K_R is already I_l w.h.p. 1 - O(1/p)).
    let mut dbls = 0u64;
    let mut adds = 0u64;
    for _ in 0..(2 * l) {
        let s = rng.range_inclusive(1, fp.p - 1);
        dbls += (64 - s.leading_zeros()).saturating_sub(1) as u64;
        adds += s.count_ones().saturating_sub(1) as u64;
    }
    let mon_muls = (2 * l as u64)
        * (2 * n_prime.saturating_sub(1) + (n_prime * n_prime.saturating_sub(1)) / 2) as u64;
    ctr.curve_ops += dbls + adds;
    ctr.muls += 2 * (dbls + adds) + mon_muls;
    ctr.sqrs += 2 * dbls + adds;
    ctr.invs += dbls + adds;

    // Charge matched l-pivot elimination of [M | I_{2l}] + trivial diagonal scaling of [I_l | K_L]
    ctr.invs += (2 * l) as u64;
    let mut m_elim_muls = (l * l) as u64;
    for k in 0..l {
        let rem_rows = (2 * l - 1 - k) as u64;
        let active_cols = m_mon as u64;
        m_elim_muls += active_cols + rem_rows * active_cols;
    }
    ctr.muls += m_elim_muls;

    // Sample uniform invertible A_rand in GL_l(F_p)
    let mut a_mat = vec![0u64; l * l];
    loop {
        for x in &mut a_mat {
            *x = rng.range_inclusive(0, fp.p - 1);
        }
        let mut tmp_ctr = OpCounter::default();
        if invert_matrix_charged(&a_mat, l, fp, &mut tmp_ctr).is_some() {
            ctr.kernels_built += 1;
            return KernelDraw {
                l,
                veronese_rank: l,
                a_mat,
                u_scalars: vec![1; l],
                v_scalars: vec![1; l],
                direct_hit_k: None,
            };
        }
    }
}

pub fn invert_matrix_charged(
    a_mat: &[u64],
    l: usize,
    fp: &Fp,
    ctr: &mut OpCounter,
) -> Option<Vec<u64>> {
    let w = 2 * l;
    let mut aug = vec![0u64; l * w];
    for r in 0..l {
        for c in 0..l {
            aug[r * w + c] = a_mat[r * l + c];
        }
        aug[r * w + l + r] = 1;
    }
    for col in 0..l {
        let mut found = None;
        for r in col..l {
            if aug[r * w + col] != 0 {
                found = Some(r);
                break;
            }
        }
        let r_piv = found?;
        if r_piv != col {
            for c in col..w {
                aug.swap(col * w + c, r_piv * w + c);
            }
        }
        let inv_piv = fp.inv(aug[col * w + col], ctr)?;
        aug[col * w + col] = 1;
        for c in (col + 1)..w {
            let v = aug[col * w + c];
            if v != 0 {
                aug[col * w + c] = fp.mul(v, inv_piv, ctr);
            }
        }
        for r in 0..l {
            if r == col {
                continue;
            }
            let factor = aug[r * w + col];
            if factor == 0 {
                continue;
            }
            aug[r * w + col] = 0;
            for c in (col + 1)..w {
                let piv_val = aug[col * w + c];
                if piv_val != 0 {
                    let prod = fp.mul(factor, piv_val, ctr);
                    let cur = aug[r * w + c];
                    aug[r * w + c] = fp.sub(cur, prod, ctr);
                }
            }
        }
    }
    let mut inv = vec![0u64; l * l];
    for r in 0..l {
        for c in 0..l {
            inv[r * l + c] = aug[r * w + l + c];
        }
    }
    Some(inv)
}

#[inline]
fn det2_is_zero(a00: u64, a01: u64, a10: u64, a11: u64, fp: &Fp, ctr: &mut OpCounter) -> bool {
    ctr.det_checks += 1;
    let p1 = fp.mul(a00, a11, ctr);
    let p2 = fp.mul(a01, a10, ctr);
    fp.sub(p1, p2, ctr) == 0
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn det3_is_zero(
    a00: u64,
    a01: u64,
    a02: u64,
    a10: u64,
    a11: u64,
    a12: u64,
    a20: u64,
    a21: u64,
    a22: u64,
    fp: &Fp,
    ctr: &mut OpCounter,
) -> bool {
    ctr.det_checks += 1;
    let m0 = fp.sub(fp.mul(a11, a22, ctr), fp.mul(a12, a21, ctr), ctr);
    let m1 = fp.sub(fp.mul(a10, a22, ctr), fp.mul(a12, a20, ctr), ctr);
    let m2 = fp.sub(fp.mul(a10, a21, ctr), fp.mul(a11, a20, ctr), ctr);
    let t0 = fp.mul(a00, m0, ctr);
    let t1 = fp.mul(a01, m1, ctr);
    let t2 = fp.mul(a02, m2, ctr);
    fp.add(fp.sub(t0, t1, ctr), t2, ctr) == 0
}

/// `V1`: Scan all `1x1` and `2x2` minors of `A`.
#[allow(clippy::too_many_arguments)]
pub fn search_v1_on_kernel(
    kd: &KernelDraw,
    fp: &Fp,
    curve: Option<&Curve>,
    n_order: u64,
    p_gen: Point,
    q_target: Point,
    ctr: &mut OpCounter,
    fm_cap: u64,
) -> Option<u64> {
    if let Some(k_hit) = kd.direct_hit_k {
        return Some(k_hit);
    }
    let l = kd.l;
    let a = &kd.a_mat;
    for i in 0..l {
        for j in 0..l {
            ctr.det_checks += 1;
            if a[i * l + j] == 0 {
                if let Some(k_rec) = try_recover_from_minor(
                    l,
                    &[i],
                    &[j],
                    &kd.u_scalars,
                    &kd.v_scalars,
                    curve,
                    n_order,
                    p_gen,
                    q_target,
                    ctr,
                ) {
                    return Some(k_rec);
                }
            }
        }
    }
    for i1 in 0..l {
        if ctr.fm() >= fm_cap {
            return None;
        }
        for i2 in (i1 + 1)..l {
            for j1 in 0..l {
                let a00 = a[i1 * l + j1];
                let a10 = a[i2 * l + j1];
                for j2 in (j1 + 1)..l {
                    if det2_is_zero(a00, a[i1 * l + j2], a10, a[i2 * l + j2], fp, ctr) {
                        if let Some(k_rec) = try_recover_from_minor(
                            l,
                            &[i1, i2],
                            &[j1, j2],
                            &kd.u_scalars,
                            &kd.v_scalars,
                            curve,
                            n_order,
                            p_gen,
                            q_target,
                            ctr,
                        ) {
                            return Some(k_rec);
                        }
                    }
                }
            }
        }
    }
    None
}

/// `V2`: GESC successive Schur complements `k' = 0 .. floor(l/2)`.
#[allow(clippy::too_many_arguments)]
pub fn search_v2_on_kernel(
    kd: &KernelDraw,
    fp: &Fp,
    curve: Option<&Curve>,
    n_order: u64,
    p_gen: Point,
    q_target: Point,
    ctr: &mut OpCounter,
    fm_cap: u64,
) -> Option<u64> {
    if let Some(k_rec) =
        search_v1_on_kernel(kd, fp, curve, n_order, p_gen, q_target, ctr, fm_cap)
    {
        return Some(k_rec);
    }
    let l = kd.l;
    let mut h = kd.a_mat.clone();
    let max_k = l / 2;
    let mut prefix: Vec<usize> = Vec::with_capacity(max_k + 2);

    for piv in 0..max_k {
        if ctr.fm() >= fm_cap {
            return None;
        }
        let piv_val = h[piv * l + piv];
        if piv_val == 0 {
            let mut alpha = prefix.clone();
            alpha.push(piv);
            if let Some(k_rec) = try_recover_from_minor(
                l,
                &alpha,
                &alpha,
                &kd.u_scalars,
                &kd.v_scalars,
                curve,
                n_order,
                p_gen,
                q_target,
                ctr,
            ) {
                return Some(k_rec);
            }
            break;
        }
        let Some(inv_piv) = fp.inv(piv_val, ctr) else {
            break;
        };
        ctr.schur_steps += 1;
        prefix.push(piv);
        let start = piv + 1;
        for c in start..l {
            h[piv * l + c] = fp.mul(h[piv * l + c], inv_piv, ctr);
        }
        for r in start..l {
            let factor = h[r * l + piv];
            if factor == 0 {
                continue;
            }
            for c in start..l {
                let prod = fp.mul(factor, h[piv * l + c], ctr);
                h[r * l + c] = fp.sub(h[r * l + c], prod, ctr);
            }
        }

        // Check 1x1 entries of H^(k')
        for r in start..l {
            for c in start..l {
                ctr.det_checks += 1;
                if h[r * l + c] == 0 {
                    let mut alpha = prefix.clone();
                    alpha.push(r);
                    let mut beta = prefix.clone();
                    beta.push(c);
                    if let Some(k_rec) = try_recover_from_minor(
                        l,
                        &alpha,
                        &beta,
                        &kd.u_scalars,
                        &kd.v_scalars,
                        curve,
                        n_order,
                        p_gen,
                        q_target,
                        ctr,
                    ) {
                        return Some(k_rec);
                    }
                }
            }
        }

        // Check 2x2 minors of H^(k')
        for i1 in start..l {
            if ctr.fm() >= fm_cap {
                return None;
            }
            for i2 in (i1 + 1)..l {
                for j1 in start..l {
                    let h00 = h[i1 * l + j1];
                    let h10 = h[i2 * l + j1];
                    for j2 in (j1 + 1)..l {
                        if det2_is_zero(h00, h[i1 * l + j2], h10, h[i2 * l + j2], fp, ctr) {
                            let mut alpha = prefix.clone();
                            alpha.push(i1);
                            alpha.push(i2);
                            let mut beta = prefix.clone();
                            beta.push(j1);
                            beta.push(j2);
                            if let Some(k_rec) = try_recover_from_minor(
                                l,
                                &alpha,
                                &beta,
                                &kd.u_scalars,
                                &kd.v_scalars,
                                curve,
                                n_order,
                                p_gen,
                                q_target,
                                ctr,
                            ) {
                                return Some(k_rec);
                            }
                        }
                    }
                }
            }
        }
    }
    None
}

fn complement_indices(l: usize, excl: &[usize]) -> Vec<usize> {
    let mut mask = 0u64;
    for &e in excl {
        mask |= 1u64 << e;
    }
    let mut out = Vec::with_capacity(l - excl.len());
    for idx in 0..l {
        if (mask & (1u64 << idx)) == 0 {
            out.push(idx);
        }
    }
    out
}

/// `V3a` (`APM-2`): direct `<=2` minors of `A`, Jacobi `(l-1)x(l-1)` and `(l-2)x(l-2)` minors
/// via `A^{-1}`, plus all shifted contiguous principal blocks `[s..e]` with 2 deviations (`O(l^5)`).
#[allow(clippy::too_many_arguments)]
pub fn search_v3a_apm2_on_kernel(
    kd: &KernelDraw,
    fp: &Fp,
    curve: Option<&Curve>,
    n_order: u64,
    p_gen: Point,
    q_target: Point,
    ctr: &mut OpCounter,
    fm_cap: u64,
    inv_cache: &mut Option<Vec<u64>>,
) -> Option<u64> {
    if let Some(k_rec) =
        search_v1_on_kernel(kd, fp, curve, n_order, p_gen, q_target, ctr, fm_cap)
    {
        return Some(k_rec);
    }
    if ctr.fm() >= fm_cap {
        return None;
    }
    let l = kd.l;

    // Jacobi complementary (l-1)x(l-1) and (l-2)x(l-2) minors via B = A^{-1}
    if let Some(b_inv) = invert_matrix_charged(&kd.a_mat, l, fp, ctr) {
        for j in 0..l {
            for i in 0..l {
                ctr.det_checks += 1;
                if b_inv[j * l + i] == 0 {
                    let alpha = complement_indices(l, &[i]);
                    let beta = complement_indices(l, &[j]);
                    if let Some(k_rec) = try_recover_from_minor(
                        l,
                        &alpha,
                        &beta,
                        &kd.u_scalars,
                        &kd.v_scalars,
                        curve,
                        n_order,
                        p_gen,
                        q_target,
                        ctr,
                    ) {
                        return Some(k_rec);
                    }
                }
            }
        }
        for j1 in 0..l {
            if ctr.fm() >= fm_cap {
                return None;
            }
            for j2 in (j1 + 1)..l {
                for i1 in 0..l {
                    let b00 = b_inv[j1 * l + i1];
                    let b10 = b_inv[j2 * l + i1];
                    for i2 in (i1 + 1)..l {
                        if det2_is_zero(b00, b_inv[j1 * l + i2], b10, b_inv[j2 * l + i2], fp, ctr)
                        {
                            let alpha = complement_indices(l, &[i1, i2]);
                            let beta = complement_indices(l, &[j1, j2]);
                            if let Some(k_rec) = try_recover_from_minor(
                                l,
                                &alpha,
                                &beta,
                                &kd.u_scalars,
                                &kd.v_scalars,
                                curve,
                                n_order,
                                p_gen,
                                q_target,
                                ctr,
                            ) {
                                return Some(k_rec);
                            }
                        }
                    }
                }
            }
        }
        *inv_cache = Some(b_inv);
    }

    // All shifted contiguous principal blocks [s..=e] of length 1..=l-3 with <=2 deviations
    for s in 0..(l.saturating_sub(2)) {
        if ctr.fm() >= fm_cap {
            return None;
        }
        let mut w = kd.a_mat.clone();
        let mut block: Vec<usize> = Vec::with_capacity(l);
        for e in s..l {
            let block_len = e - s + 1;
            if block_len > l.saturating_sub(3) {
                break; // lengths l-2, l-1 already exhaustively tested by A^{-1}!
            }
            let piv_val = w[e * l + e];
            if piv_val == 0 {
                let mut alpha = block.clone();
                alpha.push(e);
                if let Some(k_rec) = try_recover_from_minor(
                    l,
                    &alpha,
                    &alpha,
                    &kd.u_scalars,
                    &kd.v_scalars,
                    curve,
                    n_order,
                    p_gen,
                    q_target,
                    ctr,
                ) {
                    return Some(k_rec);
                }
                break;
            }
            let Some(inv_piv) = fp.inv(piv_val, ctr) else {
                break;
            };
            ctr.schur_steps += 1;
            block.push(e);

            let rem: Vec<usize> = (0..s).chain((e + 1)..l).collect();
            for &c in &rem {
                w[e * l + c] = fp.mul(w[e * l + c], inv_piv, ctr);
            }
            for &r in &rem {
                let factor = w[r * l + e];
                if factor == 0 {
                    continue;
                }
                for &c in &rem {
                    let prod = fp.mul(factor, w[e * l + c], ctr);
                    w[r * l + c] = fp.sub(w[r * l + c], prod, ctr);
                }
            }

            // 1-deviation and 2-deviation minors outside [s..=e]
            for &r in &rem {
                for &c in &rem {
                    ctr.det_checks += 1;
                    if w[r * l + c] == 0 {
                        let mut alpha = block.clone();
                        alpha.push(r);
                        let mut beta = block.clone();
                        beta.push(c);
                        if let Some(k_rec) = try_recover_from_minor(
                            l,
                            &alpha,
                            &beta,
                            &kd.u_scalars,
                            &kd.v_scalars,
                            curve,
                            n_order,
                            p_gen,
                            q_target,
                            ctr,
                        ) {
                            return Some(k_rec);
                        }
                    }
                }
            }

            let m_rem = rem.len();
            for a1 in 0..m_rem {
                if ctr.fm() >= fm_cap {
                    return None;
                }
                let i1 = rem[a1];
                for a2 in (a1 + 1)..m_rem {
                    let i2 = rem[a2];
                    for b1 in 0..m_rem {
                        let j1 = rem[b1];
                        let w00 = w[i1 * l + j1];
                        let w10 = w[i2 * l + j1];
                        for &j2 in rem.iter().skip(b1 + 1) {
                            if det2_is_zero(w00, w[i1 * l + j2], w10, w[i2 * l + j2], fp, ctr) {
                                let mut alpha = block.clone();
                                alpha.push(i1);
                                alpha.push(i2);
                                let mut beta = block.clone();
                                beta.push(j1);
                                beta.push(j2);
                                if let Some(k_rec) = try_recover_from_minor(
                                    l,
                                    &alpha,
                                    &beta,
                                    &kd.u_scalars,
                                    &kd.v_scalars,
                                    curve,
                                    n_order,
                                    p_gen,
                                    q_target,
                                    ctr,
                                ) {
                                    return Some(k_rec);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    None
}

#[allow(clippy::too_many_arguments)]
fn scan_3x3_submatrix_minors(
    mat: &[u64],
    l: usize,
    active: &[usize],
    base_block: &[usize],
    complementary_mode: bool,
    kd: &KernelDraw,
    fp: &Fp,
    curve: Option<&Curve>,
    n_order: u64,
    p_gen: Point,
    q_target: Point,
    ctr: &mut OpCounter,
    fm_cap: u64,
) -> Option<u64> {
    let m = active.len();
    if m < 3 {
        return None;
    }
    for r0 in 0..(m - 2) {
        if ctr.fm() >= fm_cap {
            return None;
        }
        let i0 = active[r0];
        for r1 in (r0 + 1)..(m - 1) {
            if ctr.fm() >= fm_cap {
                return None;
            }
            let i1 = active[r1];
            for r2 in (r1 + 1)..m {
                if ctr.fm() >= fm_cap {
                    return None;
                }
                let i2 = active[r2];
                for c0 in 0..(m - 2) {
                    let j0 = active[c0];
                    let a00 = mat[i0 * l + j0];
                    let a10 = mat[i1 * l + j0];
                    let a20 = mat[i2 * l + j0];
                    for c1 in (c0 + 1)..(m - 1) {
                        let j1 = active[c1];
                        let a01 = mat[i0 * l + j1];
                        let a11 = mat[i1 * l + j1];
                        let a21 = mat[i2 * l + j1];
                        for &j2 in active.iter().skip(c1 + 1) {
                            if det3_is_zero(
                                a00,
                                a01,
                                mat[i0 * l + j2],
                                a10,
                                a11,
                                mat[i1 * l + j2],
                                a20,
                                a21,
                                mat[i2 * l + j2],
                                fp,
                                ctr,
                            ) {
                                let (alpha, beta) = if complementary_mode {
                                    // B = A^{-1}: row indices (i0,i1,i2) of B = excluded cols beta^c of A;
                                    // col indices (j0,j1,j2) of B = excluded rows alpha^c of A!
                                    (
                                        complement_indices(l, &[j0, j1, j2]),
                                        complement_indices(l, &[i0, i1, i2]),
                                    )
                                } else {
                                    let mut al = base_block.to_vec();
                                    al.extend_from_slice(&[i0, i1, i2]);
                                    let mut be = base_block.to_vec();
                                    be.extend_from_slice(&[j0, j1, j2]);
                                    (al, be)
                                };
                                if let Some(k_rec) = try_recover_from_minor(
                                    l,
                                    &alpha,
                                    &beta,
                                    &kd.u_scalars,
                                    &kd.v_scalars,
                                    curve,
                                    n_order,
                                    p_gen,
                                    q_target,
                                    ctr,
                                ) {
                                    return Some(k_rec);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    None
}

/// `V3b` (`APM-3`): `APM-2` + direct `3x3` minors of `A` + Jacobi `(l-3)x(l-3)` minors via
/// `3x3` minors of `A^{-1}` + prefix `[0..c)` and rightward-shifted suffix `[l-c..l)` contiguous
/// principal blocks with 3 deviations (`O(l^7)`).
#[allow(clippy::too_many_arguments)]
pub fn search_v3b_apm3_on_kernel(
    kd: &KernelDraw,
    fp: &Fp,
    curve: Option<&Curve>,
    n_order: u64,
    p_gen: Point,
    q_target: Point,
    ctr: &mut OpCounter,
    fm_cap: u64,
) -> Option<u64> {
    let mut inv_cache = None;
    if let Some(k_rec) = search_v3a_apm2_on_kernel(
        kd,
        fp,
        curve,
        n_order,
        p_gen,
        q_target,
        ctr,
        fm_cap,
        &mut inv_cache,
    ) {
        return Some(k_rec);
    }
    if ctr.fm() >= fm_cap {
        return None;
    }
    let l = kd.l;
    let all_idx: Vec<usize> = (0..l).collect();

    // Direct 3x3 minors of A
    if let Some(k_rec) = scan_3x3_submatrix_minors(
        &kd.a_mat, l, &all_idx, &[], false, kd, fp, curve, n_order, p_gen, q_target, ctr, fm_cap,
    ) {
        return Some(k_rec);
    }
    if ctr.fm() >= fm_cap {
        return None;
    }

    // Jacobi complementary (l-3)x(l-3) minors of A via 3x3 minors of A^{-1}
    if let Some(ref b_inv) = inv_cache {
        if let Some(k_rec) = scan_3x3_submatrix_minors(
            b_inv, l, &all_idx, &[], true, kd, fp, curve, n_order, p_gen, q_target, ctr, fm_cap,
        ) {
            return Some(k_rec);
        }
    }
    if ctr.fm() >= fm_cap || l <= 6 {
        return None;
    }

    // Prefix contiguous principal blocks [0..=piv] (length 1..=l-4) + 3 deviations
    {
        let mut w = kd.a_mat.clone();
        let mut block = Vec::with_capacity(l);
        for piv in 0..(l - 4) {
            if ctr.fm() >= fm_cap {
                return None;
            }
            let piv_val = w[piv * l + piv];
            if piv_val == 0 {
                break;
            }
            let Some(inv_piv) = fp.inv(piv_val, ctr) else {
                break;
            };
            ctr.schur_steps += 1;
            block.push(piv);
            let rem: Vec<usize> = ((piv + 1)..l).collect();
            for &c in &rem {
                w[piv * l + c] = fp.mul(w[piv * l + c], inv_piv, ctr);
            }
            for &r in &rem {
                let factor = w[r * l + piv];
                if factor == 0 {
                    continue;
                }
                for &c in &rem {
                    let prod = fp.mul(factor, w[piv * l + c], ctr);
                    w[r * l + c] = fp.sub(w[r * l + c], prod, ctr);
                }
            }
            if let Some(k_rec) = scan_3x3_submatrix_minors(
                &w, l, &rem, &block, false, kd, fp, curve, n_order, p_gen, q_target, ctr, fm_cap,
            ) {
                return Some(k_rec);
            }
        }
    }

    // Rightward-shifted suffix contiguous principal blocks [piv..l) (Paper 3 Table 5.1c drift!)
    {
        let mut w = kd.a_mat.clone();
        let mut block = Vec::with_capacity(l);
        for step in 0..(l - 4) {
            if ctr.fm() >= fm_cap {
                return None;
            }
            let piv = l - 1 - step;
            let piv_val = w[piv * l + piv];
            if piv_val == 0 {
                break;
            }
            let Some(inv_piv) = fp.inv(piv_val, ctr) else {
                break;
            };
            ctr.schur_steps += 1;
            block.push(piv);
            let rem: Vec<usize> = (0..piv).collect();
            for &c in &rem {
                w[piv * l + c] = fp.mul(w[piv * l + c], inv_piv, ctr);
            }
            for &r in &rem {
                let factor = w[r * l + piv];
                if factor == 0 {
                    continue;
                }
                for &c in &rem {
                    let prod = fp.mul(factor, w[piv * l + c], ctr);
                    w[r * l + c] = fp.sub(w[r * l + c], prod, ctr);
                }
            }
            if let Some(k_rec) = scan_3x3_submatrix_minors(
                &w, l, &rem, &block, false, kd, fp, curve, n_order, p_gen, q_target, ctr, fm_cap,
            ) {
                return Some(k_rec);
            }
        }
    }
    None
}

/// Generate all `k`-element combinations of `0..n`.
fn combinations(n: usize, k: usize) -> Vec<Vec<usize>> {
    if k == 0 {
        return vec![vec![]];
    }
    if k > n {
        return vec![];
    }
    let mut res = Vec::new();
    let mut cur: Vec<usize> = (0..k).collect();
    loop {
        res.push(cur.clone());
        let mut idx = k;
        while idx > 0 {
            idx -= 1;
            if cur[idx] < n - k + idx {
                cur[idx] += 1;
                for j in (idx + 1)..k {
                    cur[j] = cur[j - 1] + 1;
                }
                break;
            }
            if idx == 0 {
                return res;
            }
        }
    }
}

/// `V4`: Paper 4 recursion-once halving + defect-`d` (`d in {2, 3}`) signature hashing.
#[allow(clippy::too_many_arguments)]
pub fn search_v4_gd_defect_on_kernel(
    kd: &KernelDraw,
    fp: &Fp,
    curve: Option<&Curve>,
    n_order: u64,
    p_gen: Point,
    q_target: Point,
    ctr: &mut OpCounter,
    fm_cap: u64,
) -> Option<u64> {
    if let Some(k_hit) = kd.direct_hit_k {
        return Some(k_hit);
    }
    let l = kd.l;
    let l1 = l / 2;
    let l2 = l - l1; // ceil(l/2) >= 5 for l >= 9

    // Test two complementary recursion-once mate column sets C_0 of size l2 per kernel
    let mate_sets: [Vec<usize>; 2] = [(l1..l).collect(), (0..l2).collect()];

    for c0 in &mate_sets {
        if ctr.fm() >= fm_cap {
            return None;
        }
        // Build M_0 = (A[:, C_0])^T of size l2 x l
        let mut m0 = vec![0u64; l2 * l];
        for (r, &col_a) in c0.iter().enumerate() {
            for row_a in 0..l {
                m0[r * l + row_a] = kd.a_mat[row_a * l + col_a];
            }
        }
        let mut col_perm: Vec<usize> = (0..l).collect();

        // Row-reduce M_0 so columns l1..l become I_{l2}: K' = [A' | I_{l2}]
        let mut full_rank = true;
        for piv_row in 0..l2 {
            let target_col = l1 + piv_row;
            let mut found: Option<(usize, usize)> = None;
            // Search target_col first, then non-pivot columns 0..l1 and (target_col+1)..l
            for &cand_col in std::iter::once(&target_col)
                .chain((0..l1).collect::<Vec<_>>().iter())
                .chain(((target_col + 1)..l).collect::<Vec<_>>().iter())
            {
                for r in piv_row..l2 {
                    if m0[r * l + cand_col] != 0 {
                        found = Some((r, cand_col));
                        break;
                    }
                }
                if found.is_some() {
                    break;
                }
            }
            let Some((r_piv, c_piv)) = found else {
                full_rank = false;
                break;
            };
            if r_piv != piv_row {
                for c in 0..l {
                    m0.swap(piv_row * l + c, r_piv * l + c);
                }
            }
            if c_piv != target_col {
                for r in 0..l2 {
                    m0.swap(r * l + target_col, r * l + c_piv);
                }
                col_perm.swap(target_col, c_piv);
            }
            let Some(inv_piv) = fp.inv(m0[piv_row * l + target_col], ctr) else {
                full_rank = false;
                break;
            };
            m0[piv_row * l + target_col] = 1;
            for c in 0..l {
                if c == target_col || (c >= l1 && c < target_col) {
                    continue;
                }
                let v = m0[piv_row * l + c];
                if v != 0 {
                    m0[piv_row * l + c] = fp.mul(v, inv_piv, ctr);
                }
            }
            for r in 0..l2 {
                if r == piv_row {
                    continue;
                }
                let factor = m0[r * l + target_col];
                if factor == 0 {
                    continue;
                }
                m0[r * l + target_col] = 0;
                for c in 0..l {
                    if c >= l1 && c <= target_col {
                        continue;
                    }
                    let piv_val = m0[piv_row * l + c];
                    if piv_val != 0 {
                        let prod = fp.mul(factor, piv_val, ctr);
                        m0[r * l + c] = fp.sub(m0[r * l + c], prod, ctr);
                    }
                }
            }
        }

        if !full_rank {
            let alpha: Vec<usize> = col_perm[..l2].to_vec();
            if let Some(k_rec) = try_recover_from_minor(
                l,
                &alpha,
                c0,
                &kd.u_scalars,
                &kd.v_scalars,
                curve,
                n_order,
                p_gen,
                q_target,
                ctr,
            ) {
                return Some(k_rec);
            }
            continue;
        }

        // Run defect d = 2 and d = 3 over subsets b subset {0..l2} of size l2 - d
        for &d in &[2usize, 3usize] {
            if l2 <= d {
                continue;
            }
            let b_size = l2 - d;
            let b_subsets = combinations(l2, b_size);
            let w_aug = b_size + l2;

            for b in &b_subsets {
                if ctr.fm() >= fm_cap {
                    return None;
                }
                // Compute left kernel T (d x l2) of K'[:, b] (l2 x b_size)
                let mut aug = vec![0u64; l2 * w_aug];
                for r in 0..l2 {
                    for (cb, &col_k) in b.iter().enumerate() {
                        aug[r * w_aug + cb] = m0[r * l + col_k];
                    }
                    aug[r * w_aug + b_size + r] = 1;
                }
                let mut piv_r = 0usize;
                for cb in 0..b_size {
                    let mut found = None;
                    for r in piv_r..l2 {
                        if aug[r * w_aug + cb] != 0 {
                            found = Some(r);
                            break;
                        }
                    }
                    let Some(r_piv) = found else {
                        continue;
                    };
                    if r_piv != piv_r {
                        for c in cb..w_aug {
                            aug.swap(piv_r * w_aug + c, r_piv * w_aug + c);
                        }
                    }
                    let Some(inv_p) = fp.inv(aug[piv_r * w_aug + cb], ctr) else {
                        continue;
                    };
                    aug[piv_r * w_aug + cb] = 1;
                    for c in (cb + 1)..w_aug {
                        let v = aug[piv_r * w_aug + c];
                        if v != 0 {
                            aug[piv_r * w_aug + c] = fp.mul(v, inv_p, ctr);
                        }
                    }
                    for r in (piv_r + 1)..l2 {
                        let factor = aug[r * w_aug + cb];
                        if factor == 0 {
                            continue;
                        }
                        aug[r * w_aug + cb] = 0;
                        for c in (cb + 1)..w_aug {
                            let pv = aug[piv_r * w_aug + c];
                            if pv != 0 {
                                let prod = fp.mul(factor, pv, ctr);
                                aug[r * w_aug + c] = fp.sub(aug[r * w_aug + c], prod, ctr);
                            }
                        }
                    }
                    piv_r += 1;
                }

                let mut b_mask = 0u64;
                for &col_k in b {
                    b_mask |= 1u64 << col_k;
                }
                let rem_cols: Vec<usize> =
                    (0..l).filter(|&q| (b_mask & (1u64 << q)) == 0).collect();

                if piv_r < b_size {
                    let mut q_cols = b.clone();
                    q_cols.extend_from_slice(&rem_cols[..d]);
                    let alpha: Vec<usize> = q_cols.iter().map(|&q| col_perm[q]).collect();
                    if let Some(k_rec) = try_recover_from_minor(
                        l,
                        &alpha,
                        c0,
                        &kd.u_scalars,
                        &kd.v_scalars,
                        curve,
                        n_order,
                        p_gen,
                        q_target,
                        ctr,
                    ) {
                        return Some(k_rec);
                    }
                    continue;
                }

                // T is d x l2 in bottom d rows, columns b_size..b_size+l2
                let mut t_mat = vec![0u64; d * l2];
                for tr in 0..d {
                    for tc in 0..l2 {
                        t_mat[tr * l2 + tc] = aug[(b_size + tr) * w_aug + b_size + tc];
                    }
                }

                // Build signature matrix sig of size m_s x d (m_s = l1 + d)
                // Sparse identity columns q >= l1 are FREE extractions (Paper 4 sec 4.1)!
                let m_s = rem_cols.len();
                let mut sig = vec![0u64; m_s * d];
                for (sr, &q) in rem_cols.iter().enumerate() {
                    if q >= l1 {
                        let id_row = q - l1;
                        for tc in 0..d {
                            sig[sr * d + tc] = t_mat[tc * l2 + id_row];
                        }
                    } else {
                        for tc in 0..d {
                            let mut acc = 0u64;
                            for u in 0..l2 {
                                let tv = t_mat[tc * l2 + u];
                                let kv = m0[u * l + q];
                                if tv != 0 && kv != 0 {
                                    let prod = fp.mul(tv, kv, ctr);
                                    acc = fp.add(acc, prod, ctr);
                                }
                            }
                            sig[sr * d + tc] = acc;
                        }
                    }
                }

                if d == 2 {
                    let mut seen: Vec<(u8, u64, usize)> = Vec::with_capacity(m_s);
                    for sr in 0..m_s {
                        let s0 = sig[sr * 2];
                        let s1 = sig[sr * 2 + 1];
                        if s0 == 0 && s1 == 0 {
                            let other = if sr == 0 { 1 } else { 0 };
                            let mut q_cols = b.clone();
                            q_cols.push(rem_cols[sr]);
                            q_cols.push(rem_cols[other]);
                            let alpha: Vec<usize> = q_cols.iter().map(|&q| col_perm[q]).collect();
                            if let Some(k_rec) = try_recover_from_minor(
                                l,
                                &alpha,
                                c0,
                                &kd.u_scalars,
                                &kd.v_scalars,
                                curve,
                                n_order,
                                p_gen,
                                q_target,
                                ctr,
                            ) {
                                return Some(k_rec);
                            }
                            continue;
                        }
                        let (tag, val) = if s0 != 0 {
                            let inv0 = fp.inv(s0, ctr).unwrap();
                            (1u8, fp.mul(s1, inv0, ctr))
                        } else {
                            (0u8, 1u64)
                        };
                        ctr.signature_hashes += 1;
                        for &(ptag, pval, psr) in &seen {
                            if ptag == tag && pval == val {
                                let mut q_cols = b.clone();
                                q_cols.push(rem_cols[psr]);
                                q_cols.push(rem_cols[sr]);
                                let alpha: Vec<usize> =
                                    q_cols.iter().map(|&q| col_perm[q]).collect();
                                if let Some(k_rec) = try_recover_from_minor(
                                    l,
                                    &alpha,
                                    c0,
                                    &kd.u_scalars,
                                    &kd.v_scalars,
                                    curve,
                                    n_order,
                                    p_gen,
                                    q_target,
                                    ctr,
                                ) {
                                    return Some(k_rec);
                                }
                            }
                        }
                        seen.push((tag, val, sr));
                    }
                } else {
                    // d == 3: 256-slot open-addressed hash table of normalized 3D cross products
                    const HT_CAP: usize = 256;
                    const HT_MASK: usize = HT_CAP - 1;
                    let mut ht_used = [false; HT_CAP];
                    let mut ht_tag = [0u8; HT_CAP];
                    let mut ht_v1 = [0u64; HT_CAP];
                    let mut ht_v2 = [0u64; HT_CAP];
                    let mut ht_r1 = [0usize; HT_CAP];
                    let mut ht_r2 = [0usize; HT_CAP];

                    for r1 in 0..m_s {
                        let a0 = sig[r1 * 3];
                        let a1 = sig[r1 * 3 + 1];
                        let a2 = sig[r1 * 3 + 2];
                        for r2 in (r1 + 1)..m_s {
                            let b0 = sig[r2 * 3];
                            let b1 = sig[r2 * 3 + 1];
                            let b2 = sig[r2 * 3 + 2];
                            let w0 = fp.sub(fp.mul(a1, b2, ctr), fp.mul(a2, b1, ctr), ctr);
                            let w1 = fp.sub(fp.mul(a2, b0, ctr), fp.mul(a0, b2, ctr), ctr);
                            let w2 = fp.sub(fp.mul(a0, b1, ctr), fp.mul(a1, b0, ctr), ctr);

                            if w0 == 0 && w1 == 0 && w2 == 0 {
                                let r3 = (0..m_s).find(|&x| x != r1 && x != r2).unwrap();
                                let mut q_cols = b.clone();
                                q_cols.extend_from_slice(&[
                                    rem_cols[r1],
                                    rem_cols[r2],
                                    rem_cols[r3],
                                ]);
                                let alpha: Vec<usize> =
                                    q_cols.iter().map(|&q| col_perm[q]).collect();
                                if let Some(k_rec) = try_recover_from_minor(
                                    l,
                                    &alpha,
                                    c0,
                                    &kd.u_scalars,
                                    &kd.v_scalars,
                                    curve,
                                    n_order,
                                    p_gen,
                                    q_target,
                                    ctr,
                                ) {
                                    return Some(k_rec);
                                }
                                continue;
                            }

                            let (tag, nv1, nv2) = if w0 != 0 {
                                let inv = fp.inv(w0, ctr).unwrap();
                                (1u8, fp.mul(w1, inv, ctr), fp.mul(w2, inv, ctr))
                            } else if w1 != 0 {
                                let inv = fp.inv(w1, ctr).unwrap();
                                (2u8, fp.mul(w2, inv, ctr), 0u64)
                            } else {
                                (3u8, 0u64, 0u64)
                            };
                            ctr.signature_hashes += 1;

                            let hval = (tag as u64)
                                .wrapping_mul(0x9E37_79B9_7F4A_7C15)
                                ^ nv1.wrapping_mul(0xBF58_476D_1CE4_E5B9)
                                ^ nv2.wrapping_mul(0x94D0_49BB_1331_11EB);
                            let mut slot = (hval as usize) & HT_MASK;
                            for _ in 0..HT_CAP {
                                if !ht_used[slot] {
                                    ht_used[slot] = true;
                                    ht_tag[slot] = tag;
                                    ht_v1[slot] = nv1;
                                    ht_v2[slot] = nv2;
                                    ht_r1[slot] = r1;
                                    ht_r2[slot] = r2;
                                    break;
                                } else if ht_tag[slot] == tag
                                    && ht_v1[slot] == nv1
                                    && ht_v2[slot] == nv2
                                {
                                    let p1 = ht_r1[slot];
                                    let p2 = ht_r2[slot];
                                    let r3 = if p1 != r1 && p1 != r2 { p1 } else { p2 };
                                    if r3 != r1 && r3 != r2 {
                                        let mut q_cols = b.clone();
                                        q_cols.extend_from_slice(&[
                                            rem_cols[r1],
                                            rem_cols[r2],
                                            rem_cols[r3],
                                        ]);
                                        let alpha: Vec<usize> =
                                            q_cols.iter().map(|&q| col_perm[q]).collect();
                                        if let Some(k_rec) = try_recover_from_minor(
                                            l,
                                            &alpha,
                                            c0,
                                            &kd.u_scalars,
                                            &kd.v_scalars,
                                            curve,
                                            n_order,
                                            p_gen,
                                            q_target,
                                            ctr,
                                        ) {
                                            return Some(k_rec);
                                        }
                                    }
                                    break;
                                }
                                slot = (slot + 1) & HT_MASK;
                            }
                        }
                    }
                }
            }
        }
    }
    None
}

/// Execute a Las Vegas zero-minor search variant on `(curve, N, P, Q)` up to `fm_cap`.
#[allow(clippy::too_many_arguments)]
pub fn solve_minors_variant_with_n_prime(
    variant: MinorsVariant,
    curve: &Curve,
    n_order: u64,
    p_gen: Point,
    q_target: Point,
    n_prime: usize,
    rng: &mut SplitMix64,
    fm_cap: u64,
) -> (SolveOutcome, usize) {
    let mut ctr = OpCounter::default();
    let mut last_rank = 3 * n_prime;

    while ctr.fm() < fm_cap {
        let Some(kd) = build_veronese_kernel(
            curve, n_order, p_gen, q_target, n_prime, rng, &mut ctr, None,
        ) else {
            continue;
        };
        last_rank = kd.veronese_rank;
        if ctr.fm() >= fm_cap {
            break;
        }
        let hit = match variant {
            MinorsVariant::V1All2Minors => search_v1_on_kernel(
                &kd,
                &curve.fp,
                Some(curve),
                n_order,
                p_gen,
                q_target,
                &mut ctr,
                fm_cap,
            ),
            MinorsVariant::V2GescSchur => search_v2_on_kernel(
                &kd,
                &curve.fp,
                Some(curve),
                n_order,
                p_gen,
                q_target,
                &mut ctr,
                fm_cap,
            ),
            MinorsVariant::V3aApm2 => {
                let mut cache = None;
                search_v3a_apm2_on_kernel(
                    &kd,
                    &curve.fp,
                    Some(curve),
                    n_order,
                    p_gen,
                    q_target,
                    &mut ctr,
                    fm_cap,
                    &mut cache,
                )
            }
            MinorsVariant::V3bApm3 => search_v3b_apm3_on_kernel(
                &kd,
                &curve.fp,
                Some(curve),
                n_order,
                p_gen,
                q_target,
                &mut ctr,
                fm_cap,
            ),
            MinorsVariant::V4GdDefect => search_v4_gd_defect_on_kernel(
                &kd,
                &curve.fp,
                Some(curve),
                n_order,
                p_gen,
                q_target,
                &mut ctr,
                fm_cap,
            ),
        };
        if let Some(k_rec) = hit {
            let ext_ok = curve.scalar_mul_raw(k_rec, p_gen) == q_target;
            return (
                SolveOutcome {
                    solved: true,
                    verified: ext_ok,
                    censored: false,
                    recovered_k: Some(k_rec),
                    ops: ctr,
                },
                last_rank,
            );
        }
    }

    (
        SolveOutcome {
            solved: false,
            verified: false,
            censored: true,
            recovered_k: None,
            ops: ctr,
        },
        last_rank,
    )
}

/// Structure-free `GL_l(F_p)` random-matrix race (`C-structure` time-to-first-zero-minor).
pub fn solve_randmat_variant(
    variant: MinorsVariant,
    fp: &Fp,
    bits: u32,
    n_prime: usize,
    rng: &mut SplitMix64,
    fm_cap: u64,
) -> SolveOutcome {
    let mut ctr = OpCounter::default();
    while ctr.fm() < fm_cap {
        let kd = build_randmat_kernel(fp, n_prime, bits, rng, &mut ctr);
        if ctr.fm() >= fm_cap {
            break;
        }
        let hit = match variant {
            MinorsVariant::V1All2Minors => {
                search_v1_on_kernel(&kd, fp, None, fp.p, Point::Inf, Point::Inf, &mut ctr, fm_cap)
            }
            MinorsVariant::V3aApm2 => {
                let mut cache = None;
                search_v3a_apm2_on_kernel(
                    &kd,
                    fp,
                    None,
                    fp.p,
                    Point::Inf,
                    Point::Inf,
                    &mut ctr,
                    fm_cap,
                    &mut cache,
                )
            }
            _ => None,
        };
        if hit.is_some() {
            return SolveOutcome {
                solved: true,
                verified: true,
                censored: false,
                recovered_k: Some(0),
                ops: ctr,
            };
        }
    }
    SolveOutcome {
        solved: false,
        verified: false,
        censored: true,
        recovered_k: None,
        ops: ctr,
    }
}

/// Count exact `<=2`-minor zero hits in one `l x l` matrix `A` (`l^2` `1x1` + `C(l,2)^2` `2x2` minors).
pub fn count_2minor_hits(a_mat: &[u64], l: usize, fp: &Fp) -> (u64, u64) {
    let mut total_tested = 0u64;
    let mut zero_hits = 0u64;
    for i in 0..l {
        for j in 0..l {
            total_tested += 1;
            if a_mat[i * l + j] == 0 {
                zero_hits += 1;
            }
        }
    }
    for i1 in 0..l {
        for i2 in (i1 + 1)..l {
            for j1 in 0..l {
                let a00 = a_mat[i1 * l + j1];
                let a10 = a_mat[i2 * l + j1];
                for j2 in (j1 + 1)..l {
                    total_tested += 1;
                    let p1 = fp.mul_raw(a00, a_mat[i2 * l + j2]);
                    let p2 = fp.mul_raw(a_mat[i1 * l + j2], a10);
                    if p1 == p2 {
                        zero_hits += 1;
                    }
                }
            }
        }
    }
    (zero_hits, total_tested)
}

#[derive(Clone, Copy, Debug)]
pub struct PlantedControlCheck {
    pub rank_eq_l: bool,
    pub dev2_direct_ok: bool,
    pub dev2_jacobi_inv_ok: bool,
    pub dev3_direct_ok: bool,
    pub dev3_jacobi_inv_ok: bool,
    pub all_one_kernel_no_direct_shortcut: bool,
}

/// Verify `100%` 1-kernel zero-minor detection & `[k]P == Q` recovery for 2-dev and 3-dev
/// planted relations (both direct `d x d` minor and complementary `(l-d)x(l-d)` minor via `A^{-1}`).
pub fn verify_planted_positive_controls(
    curve: &Curve,
    n_order: u64,
    p_gen: Point,
    q_target: Point,
    k_planted: u64,
    n_prime: usize,
    rng: &mut SplitMix64,
) -> PlantedControlCheck {
    let l = 3 * n_prime;
    let mut ctr = OpCounter::default();
    let cap = u64::MAX / 4;

    // 1. Direct 2-dev (`r = 2`, caught by V1 & V3a in 1 kernel)
    let kd2_dir = build_veronese_kernel(
        curve,
        n_order,
        p_gen,
        q_target,
        n_prime,
        rng,
        &mut ctr,
        Some(PlantedSpec {
            q_subset_size: 2,
            k_planted,
        }),
    )
    .expect("planted 2-dev direct kernel");
    let rank_ok_1 = kd2_dir.veronese_rank == l;
    let k2_dir = search_v1_on_kernel(
        &kd2_dir,
        &curve.fp,
        Some(curve),
        n_order,
        p_gen,
        q_target,
        &mut ctr,
        cap,
    );
    let dev2_direct_ok =
        k2_dir.is_some_and(|k| curve.scalar_mul_raw(k, p_gen) == q_target && k == k_planted);

    // 2. Complementary 2-dev (`r = l - 2`, `(l-2)x(l-2)` minor of A caught via `2x2` minor of `A^{-1}`!)
    let kd2_inv = build_veronese_kernel(
        curve,
        n_order,
        p_gen,
        q_target,
        n_prime,
        rng,
        &mut ctr,
        Some(PlantedSpec {
            q_subset_size: l - 2,
            k_planted,
        }),
    )
    .expect("planted 2-dev complementary kernel");
    let rank_ok_2 = kd2_inv.veronese_rank == l;
    let mut cache2 = None;
    let k2_inv = search_v3a_apm2_on_kernel(
        &kd2_inv,
        &curve.fp,
        Some(curve),
        n_order,
        p_gen,
        q_target,
        &mut ctr,
        cap,
        &mut cache2,
    );
    let dev2_jacobi_inv_ok =
        k2_inv.is_some_and(|k| curve.scalar_mul_raw(k, p_gen) == q_target && k == k_planted);

    // 3. Direct 3-dev (`r = 3`, `3x3` minor of A caught by V3b in 1 kernel)
    let kd3_dir = build_veronese_kernel(
        curve,
        n_order,
        p_gen,
        q_target,
        n_prime,
        rng,
        &mut ctr,
        Some(PlantedSpec {
            q_subset_size: 3,
            k_planted,
        }),
    )
    .expect("planted 3-dev direct kernel");
    let rank_ok_3 = kd3_dir.veronese_rank == l;
    let k3_dir = search_v3b_apm3_on_kernel(
        &kd3_dir,
        &curve.fp,
        Some(curve),
        n_order,
        p_gen,
        q_target,
        &mut ctr,
        cap,
    );
    let dev3_direct_ok =
        k3_dir.is_some_and(|k| curve.scalar_mul_raw(k, p_gen) == q_target && k == k_planted);

    // 4. Complementary 3-dev (`r = l - 3`, `(l-3)x(l-3)` minor of A caught via `3x3` minor of `A^{-1}`!)
    let kd3_inv = build_veronese_kernel(
        curve,
        n_order,
        p_gen,
        q_target,
        n_prime,
        rng,
        &mut ctr,
        Some(PlantedSpec {
            q_subset_size: l - 3,
            k_planted,
        }),
    )
    .expect("planted 3-dev complementary kernel");
    let rank_ok_4 = kd3_inv.veronese_rank == l;
    let k3_inv = search_v3b_apm3_on_kernel(
        &kd3_inv,
        &curve.fp,
        Some(curve),
        n_order,
        p_gen,
        q_target,
        &mut ctr,
        cap,
    );
    let dev3_jacobi_inv_ok =
        k3_inv.is_some_and(|k| curve.scalar_mul_raw(k, p_gen) == q_target && k == k_planted);

    let no_shortcut = kd2_dir.direct_hit_k.is_none()
        && kd2_inv.direct_hit_k.is_none()
        && kd3_dir.direct_hit_k.is_none()
        && kd3_inv.direct_hit_k.is_none()
        && ctr.kernels_built == 4;

    PlantedControlCheck {
        rank_eq_l: rank_ok_1 && rank_ok_2 && rank_ok_3 && rank_ok_4,
        dev2_direct_ok,
        dev2_jacobi_inv_ok,
        dev3_direct_ok,
        dev3_jacobi_inv_ok,
        all_one_kernel_no_direct_shortcut: no_shortcut,
    }
}
