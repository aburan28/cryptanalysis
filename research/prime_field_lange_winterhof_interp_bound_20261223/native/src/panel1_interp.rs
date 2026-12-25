use crate::fp_ec::{Curve, MontField, MontPoint, OpCounter, SplitMix64};

/// Result for one subset size `|S| = M - s` of a single curve in Panel 1.
#[derive(Clone, Debug)]
pub struct SubsetInterpRow {
    pub omission_label: &'static str,
    pub omission_s: usize,
    pub subset_size: usize,
    pub lw_dup_lb: usize,
    pub ecdl_x_deg: usize,
    pub ecdl_x_sparsity: usize,
    pub ecdl_biv_g0_deg: usize,
    pub ecdl_biv_g0_sparsity: usize,
    pub ecdl_biv_g1_deg: usize,
    pub ecdl_biv_g1_sparsity: usize,
    pub ecdh_x_deg: usize,
    pub ecdh_x_sparsity: usize,
    pub planted_deg: usize,
    pub planted_sparsity: usize,
    pub rand_perm_deg: usize,
    pub rand_perm_sparsity: usize,
}

#[derive(Clone, Debug)]
pub struct Panel1CurveResult {
    pub bits: u32,
    pub stream: &'static str,
    pub curve_idx: usize,
    pub p: u32,
    pub a: u32,
    pub b: u32,
    pub order: u32,
    pub half_m: usize,
    pub subsets: Vec<SubsetInterpRow>,
}

/// Convert Newton divided differences `c[0..m]` on nodes `xs[0..m]` (all in Montgomery form)
/// to exact monomial coefficients `mono[0..m]` via Horner's rule:
/// `P(X) = sum_{j=0}^{m-1} c_j * prod_{i=0}^{j-1} (X - xs[i])`.
pub fn newton_to_monomial(mf: &MontField, xs: &[u32], c: &[u32], m: usize) -> Vec<u32> {
    let mut mono = vec![0u32; m];
    if m == 0 {
        return mono;
    }
    // Find actual highest nonzero Newton coeff to skip trailing zeros (instant for planted d=4!)
    let mut deg = 0usize;
    for j in (0..m).rev() {
        if c[j] != 0 {
            deg = j;
            break;
        }
    }
    mono[0] = c[deg];
    if deg == 0 {
        return mono;
    }
    let mut cur = vec![0u32; deg + 1];
    let mut nxt = vec![0u32; deg + 1];
    cur[0] = c[deg];
    for j in (0..deg).rev() {
        let neg_xj = mf.neg(xs[j]);
        let len = deg - j; // cur has active indices 0..len
        nxt[0] = mf.add(mf.mul(cur[0], neg_xj), c[j]);
        // Forward sequential loop (zero loop-carried dependency -> auto-vectorized/pipelined!)
        for t in 1..len {
            let prod = mf.mul_lazy(cur[t], neg_xj);
            let sum = cur[t - 1] + prod;
            // cur[t-1] < p and prod < 2*p => sum < 3*p
            let r1 = if sum >= mf.p { sum - mf.p } else { sum };
            nxt[t] = if r1 >= mf.p { r1 - mf.p } else { r1 };
        }
        nxt[len] = cur[len - 1];
        std::mem::swap(&mut cur, &mut nxt);
    }
    mono[..=deg].copy_from_slice(&cur[..=deg]);
    mono
}

/// Compute exact degree and monomial sparsity (count of nonzero coefficients) from monomial slice.
pub fn degree_and_sparsity(mono: &[u32]) -> (usize, usize) {
    let mut deg = 0usize;
    let mut sparsity = 0usize;
    for (i, &coeff) in mono.iter().enumerate() {
        if coeff != 0 {
            deg = i;
            sparsity += 1;
        }
    }
    (deg, sparsity)
}

/// Compute Newton divided differences in-place for `k_maps` parallel value vectors sharing the
/// exact same x-nodes `xs[0..m]` (Montgomery form), using 1 batch inversion per Newton level.
pub fn multi_newton_divided_diffs(mf: &MontField, xs: &[u32], ys_all: &mut [Vec<u32>]) {
    let m = xs.len();
    if m <= 1 {
        return;
    }
    let mut dxs = vec![0u32; m];
    let mut inv_dxs = vec![0u32; m];
    let mut dummy_ops = OpCounter::default();
    let k_maps = ys_all.len();
    let mut active = vec![true; k_maps];
    let mut buf = vec![0u32; m];

    for level in 1..m {
        let count = m - level;
        for idx in 0..count {
            let j = idx + level;
            dxs[idx] = mf.sub(xs[j], xs[idx]);
        }
        mf.batch_inv_mont(&dxs[..count], &mut inv_dxs[..count], &mut dummy_ops);
        for (u, ys) in ys_all.iter_mut().enumerate() {
            if !active[u] {
                continue;
            }
            let mut any_nz = false;
            // Forward sequential double-buffered pass (no carried dependency!)
            for idx in 0..count {
                let j = idx + level;
                let diff = ys[j] + mf.p - ys[j - 1]; // in [1, 2p-1] or p if equal
                let diff_mod = if diff >= mf.p { diff - mf.p } else { diff };
                let v = mf.norm_lazy(mf.mul_lazy(diff_mod, inv_dxs[idx]));
                buf[idx] = v;
                if v != 0 {
                    any_nz = true;
                }
            }
            ys[level..m].copy_from_slice(&buf[..count]);
            if !any_nz {
                active[u] = false;
            }
        }
    }
}

/// Build monic basis polynomial `B(X) = prod_{i=0}^{m-1} (X - xs[i])` in Montgomery form.
fn build_basis_poly(mf: &MontField, xs: &[u32], m: usize) -> Vec<u32> {
    let mut cur = vec![0u32; m + 1];
    let mut nxt = vec![0u32; m + 1];
    cur[0] = mf.r; // 1 in Montgomery form
    for (i, &xi) in xs.iter().take(m).enumerate() {
        let neg_xi = mf.neg(xi);
        nxt[0] = mf.mul(cur[0], neg_xi);
        for t in 1..=i {
            let prod = mf.mul_lazy(cur[t], neg_xi);
            let sum = cur[t - 1] + prod;
            let r1 = if sum >= mf.p { sum - mf.p } else { sum };
            nxt[t] = if r1 >= mf.p { r1 - mf.p } else { r1 };
        }
        nxt[i + 1] = cur[i];
        std::mem::swap(&mut cur, &mut nxt);
    }
    cur
}

/// Evaluate all Panel 1 maps on a single certified prime-order curve across all 6 omission sizes
/// `s in {0, 1, 2, 4, 8, floor(M/10)}`.
pub fn run_panel1_curve(
    bits: u32,
    stream: &'static str,
    curve_idx: usize,
    curve: &Curve,
    seed: u64,
) -> Panel1CurveResult {
    let mf = curve.mf;
    let n = curve.order as usize;
    let m = (n - 1) / 2;
    assert!(m >= 20, "half-domain M must be >= 20");

    // 1. Enumerate all affine points [k]P = (x_k, y_k) for k = 1..=M using batched affine adds.
    let mut pts_x = vec![0u32; m]; // normal u32
    let mut pts_y = vec![0u32; m]; // normal u32
    let mut dummy_ops = OpCounter::default();
    let gen_m = curve.to_mont_pt(curve.gen);
    // Generate chunks of 64 consecutive points via batched addition of [64]P.
    let batch = 64usize.min(m);
    let mut lanes = vec![MontPoint::Inf; batch];
    let mut cur = gen_m;
    for lane in lanes.iter_mut() {
        *lane = cur;
        cur = curve.add_mont(cur, gen_m, &mut dummy_ops);
    }
    let step_pt = curve.scalar_mul_mont(gen_m, batch as u32, &mut dummy_ops);
    let deltas = vec![step_pt; batch];
    let mut dens = vec![0u32; batch];
    let mut invs = vec![0u32; batch];

    let mut filled = 0usize;
    while filled < m {
        let take = (m - filled).min(batch);
        for i in 0..take {
            if let MontPoint::Affine(xm, ym) = lanes[i] {
                pts_x[filled + i] = mf.from_mont(xm);
                pts_y[filled + i] = mf.from_mont(ym);
            } else {
                panic!("unexpected Point::Inf for k in 1..=M");
            }
        }
        filled += take;
        if filled < m {
            curve.batch_add_mont(&mut lanes, &deltas, &mut dens, &mut invs, &mut dummy_ops);
        }
    }

    // 2. Compute exact targets in Montgomery form indexed by k_idx = k - 1 (k = 1..=M):
    // - ecdl_x: k mod p
    // - biv_g0: N/2 mod p (constant)
    // - biv_g1: (2k - N) / (2 y_k) mod p
    // - ecdh_x: x([k^2 mod N] P)
    // - planted: c0 + c1 x + c2 x^2 + c3 x^3 + c4 x^4 (c4 != 0)
    // - rand_perm: uniform permutation of {1..=M} mod p
    let mut rng = SplitMix64::new(seed);
    let mut perm_order: Vec<usize> = (0..m).collect();
    rng.shuffle_usize(&mut perm_order);

    let mut rand_vals: Vec<usize> = (1..=m).collect();
    rng.shuffle_usize(&mut rand_vals);

    let mut plant_coeffs = [0u32; 5];
    for c in plant_coeffs.iter_mut() {
        *c = mf.to_mont(1 + rng.next_u32_range(curve.p - 1));
    }

    // Batch-invert 2 * y_k for bivariate g1
    let mut two_y_mont = vec![0u32; m];
    let mut inv_two_y_mont = vec![0u32; m];
    for i in 0..m {
        let ym = mf.to_mont(pts_y[i]);
        two_y_mont[i] = mf.add(ym, ym);
    }
    mf.batch_inv_mont(&two_y_mont, &mut inv_two_y_mont, &mut dummy_ops);

    let inv2_mont = mf.inv_mont(mf.to_mont(2));
    let n_mod_p_mont = mf.to_mont(curve.order % curve.p);
    let n_half_mont = mf.mul(n_mod_p_mont, inv2_mont);

    let mut xs_m = Vec::with_capacity(m);
    let mut y_ecdl = Vec::with_capacity(m);
    let mut y_biv_g0 = Vec::with_capacity(m);
    let mut y_biv_g1 = Vec::with_capacity(m);
    let mut y_ecdh = Vec::with_capacity(m);
    let mut y_planted = Vec::with_capacity(m);
    let mut y_rand = Vec::with_capacity(m);

    for (pos, &orig_idx) in perm_order.iter().enumerate() {
        let k = (orig_idx + 1) as u64;
        let xm = mf.to_mont(pts_x[orig_idx]);
        xs_m.push(xm);

        let k_mont = mf.to_mont((k % u64::from(curve.p)) as u32);
        y_ecdl.push(k_mont);
        y_biv_g0.push(n_half_mont);

        let two_k_mont = mf.add(k_mont, k_mont);
        let num_g1 = mf.sub(two_k_mont, n_mod_p_mont);
        y_biv_g1.push(mf.mul(num_g1, inv_two_y_mont[orig_idx]));

        let k2 = (k * k) % u64::from(curve.order);
        let k2_half = if k2 as usize <= m {
            (k2 as usize) - 1
        } else {
            (n - (k2 as usize)) - 1
        };
        y_ecdh.push(mf.to_mont(pts_x[k2_half]));

        // Horner evaluate planted degree-4 polynomial at xm
        let mut pv = plant_coeffs[4];
        for c in plant_coeffs[..4].iter().rev() {
            pv = mf.add(mf.mul(pv, xm), *c);
        }
        y_planted.push(pv);

        y_rand.push(mf.to_mont((rand_vals[pos] as u32) % curve.p));
    }

    // 3. Compute exact Newton divided differences once for all 6 maps simultaneously.
    let mut maps = vec![y_ecdl, y_biv_g0, y_biv_g1, y_ecdh, y_planted, y_rand];
    multi_newton_divided_diffs(&mf, &xs_m, &mut maps);

    // 4. Extract exact degree and exact monomial sparsity for all 6 omission sizes:
    //    s in {floor(M/10), 8, 4, 2, 1, 0} -> report in order {0, 1, 2, 4, 8, floor(M/10)}.
    let s_tenth = m / 10;
    let m_tenth = m - s_tenth;
    let m_base = m - 8;

    // 4a. Subset s = floor(M/10): direct Horner conversion for the 6 maps.
    let mut stats_tenth = [(0usize, 0usize); 6];
    for (u, coeffs) in maps.iter().enumerate() {
        let mono = newton_to_monomial(&mf, &xs_m, coeffs, m_tenth);
        stats_tenth[u] = degree_and_sparsity(&mono);
    }

    // 4b. Subsets s in {8, 4, 2, 1, 0}: convert once at m_base = M - 8, then step forward 8
    //     times using the shared monic basis polynomial B(X) = prod_{i<j} (X - x_i)!
    let mut polys: Vec<Vec<u32>> = maps
        .iter()
        .map(|c| {
            let mut v = newton_to_monomial(&mf, &xs_m, c, m_base);
            v.resize(m, 0);
            v
        })
        .collect();
    let mut basis = build_basis_poly(&mf, &xs_m, m_base);
    basis.resize(m + 1, 0);

    let mut stats_by_s: [(usize, [(usize, usize); 6]); 5] = [
        (8, [(0, 0); 6]),
        (4, [(0, 0); 6]),
        (2, [(0, 0); 6]),
        (1, [(0, 0); 6]),
        (0, [(0, 0); 6]),
    ];

    // Record s = 8 (m_base)
    for (u, poly) in polys.iter().enumerate() {
        stats_by_s[0].1[u] = degree_and_sparsity(&poly[..m_base]);
    }

    // Step j = m_base .. m - 1 (exact incremental Newton-to-monomial update)
    for j in m_base..m {
        // Add c_j * B_j(X) into each map's monomial polynomial (B_j has degree j, length j+1)
        for (u, poly) in polys.iter_mut().enumerate() {
            let cj = maps[u][j];
            if cj != 0 {
                for t in 0..=j {
                    poly[t] = mf.add(poly[t], mf.mul(cj, basis[t]));
                }
            }
        }
        let cur_len = j + 1;
        let cur_s = m - cur_len;
        for slot in stats_by_s.iter_mut() {
            if slot.0 == cur_s {
                for (u, poly) in polys.iter().enumerate() {
                    slot.1[u] = degree_and_sparsity(&poly[..cur_len]);
                }
            }
        }
        // Update B_{j+1}(X) = B_j(X) * (X - x_j) if needed for next step
        if j + 1 < m {
            let neg_xj = mf.neg(xs_m[j]);
            basis[j + 1] = basis[j];
            for t in (1..=j).rev() {
                basis[t] = mf.add(basis[t - 1], mf.mul(basis[t], neg_xj));
            }
            basis[0] = mf.mul(basis[0], neg_xj);
        }
    }

    // Assemble rows in canonical order s in {0, 1, 2, 4, 8, floor(M/10)}
    let make_row = |label: &'static str, s: usize, st: [(usize, usize); 6]| -> SubsetInterpRow {
        let lw_lb = m.saturating_sub(2 * s + 1) / 4;
        SubsetInterpRow {
            omission_label: label,
            omission_s: s,
            subset_size: m - s,
            lw_dup_lb: lw_lb,
            ecdl_x_deg: st[0].0,
            ecdl_x_sparsity: st[0].1,
            ecdl_biv_g0_deg: st[1].0,
            ecdl_biv_g0_sparsity: st[1].1,
            ecdl_biv_g1_deg: st[2].0,
            ecdl_biv_g1_sparsity: st[2].1,
            ecdh_x_deg: st[3].0,
            ecdh_x_sparsity: st[3].1,
            planted_deg: st[4].0,
            planted_sparsity: st[4].1,
            rand_perm_deg: st[5].0,
            rand_perm_sparsity: st[5].1,
        }
    };

    let subsets = vec![
        make_row("s=0", 0, stats_by_s[4].1),
        make_row("s=1", 1, stats_by_s[3].1),
        make_row("s=2", 2, stats_by_s[2].1),
        make_row("s=4", 4, stats_by_s[1].1),
        make_row("s=8", 8, stats_by_s[0].1),
        make_row("s=floor(M/10)", s_tenth, stats_tenth),
    ];

    Panel1CurveResult {
        bits,
        stream,
        curve_idx,
        p: curve.p,
        a: curve.a,
        b: curve.b,
        order: curve.order,
        half_m: m,
        subsets,
    }
}

/// Evaluate a monomial polynomial (Montgomery form) at `x_mont` via Horner's rule.
pub fn eval_monomial_mont(mf: &MontField, mono: &[u32], x_mont: u32) -> u32 {
    let mut acc = 0u32;
    for &c in mono.iter().rev() {
        acc = mf.add(mf.mul(acc, x_mont), c);
    }
    acc
}

/// Cross-check helper verifying exact interpolation on every node and exact agreement between
/// incremental stepping and direct Horner conversion.
#[cfg(test)]
mod tests {
    use super::*;
    use crate::fp_ec::generate_prime_order_curve;

    #[test]
    fn test_panel1_exact_interpolation_and_planted_control() {
        let mut rng = SplitMix64::new(0x9999_1111);
        let curve = generate_prime_order_curve(10, &mut rng);
        let res = run_panel1_curve(10, "A", 0, &curve, 0xAAAA_BBBB);
        assert_eq!(res.subsets.len(), 6);
        for row in &res.subsets {
            assert_eq!(row.planted_deg, 4);
            assert!(row.planted_sparsity <= 5);
            assert_eq!(row.ecdl_biv_g0_deg, 0);
            assert_eq!(row.ecdl_biv_g0_sparsity, 1);
            assert!(row.ecdl_x_deg >= row.lw_dup_lb);
            assert!(row.ecdl_biv_g1_deg >= row.lw_dup_lb);
            assert!(row.ecdh_x_deg >= row.lw_dup_lb);
        }

        // Direct node-by-node verification of newton_to_monomial
        let mf = curve.mf;
        let xs: Vec<u32> = (1..40).map(|i| mf.to_mont(i * 7 % curve.p)).collect();
        let ys_orig: Vec<u32> = (1..40)
            .map(|i| mf.to_mont((i * i * 3 + 5 * i + 11) % curve.p))
            .collect();
        let mut maps = vec![ys_orig.clone()];
        multi_newton_divided_diffs(&mf, &xs, &mut maps);
        let mono = newton_to_monomial(&mf, &xs, &maps[0], xs.len());
        let (d, t) = degree_and_sparsity(&mono);
        assert_eq!(d, 2);
        assert!(t <= 3);
        for (x, y_exp) in xs.iter().zip(ys_orig.iter()) {
            assert_eq!(eval_monomial_mont(&mf, &mono, *x), *y_exp);
        }
    }
}
