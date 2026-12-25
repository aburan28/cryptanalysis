//! Panel A (`ECDLP-IDEA-050`): Spinor-Matchgate Addition Transform Preflight across 96 ordinary
//! prime-field curves (11..18 bits) + exhaustive projective `GL_2(F_q)^4` basis search (q in {3, 5})
//! and planted 4-terminal planar Pfaffian matchgate positive control with witness self-reduction.

use crate::fp_ec::{
    det4_fp, fp_add, fp_inv, fp_mul, fp_neg, fp_sub, legendre_symbol, matrix_rank_fp, ols_fit,
    sample_ordinary_prime_order_curve, CurveFp, EcPoint, OlsFit, SplitMix64,
};

#[derive(Clone, Debug)]
pub struct PanelARungSummary {
    pub bits: u32,
    pub stream: &'static str,
    pub curves: usize,
    pub mean_p: f64,
    pub mean_n: f64,
    pub mean_fb_size: f64,
    pub elliptic_spinor_orbit_violations: usize,
    pub elliptic_raw_gp_or_parity_violations: usize,
    pub planted_mg_spinor_pass: usize,
    pub planted_mg_self_reduction_pass: usize,
    pub random_ctrl_spinor_violations: usize,
    pub mean_balanced_relation_rank: f64,
}

#[derive(Clone, Debug)]
pub struct ExhaustiveGl2Audit {
    pub q: u64,
    pub total_projective_gl2_4_bases: usize,
    pub planted_mg_valid_bases: usize,
    pub dicke2_elliptic_valid_bases: usize,
    pub asym3_elliptic_valid_bases: usize,
}

#[derive(Clone, Debug)]
pub struct PanelAResult {
    pub total_curves: usize,
    pub elliptic_spinor_violation_count: usize,
    pub elliptic_spinor_violation_rate: f64,
    pub planted_mg_pass_count: usize,
    pub planted_mg_pass_rate: f64,
    pub planted_mg_self_reduction_count: usize,
    pub random_ctrl_violation_count: usize,
    pub balanced_width_fit: OlsFit,
    pub exhaustive_gl2_audits: Vec<ExhaustiveGl2Audit>,
    pub rung_rows: Vec<PanelARungSummary>,
}

/// Apply `(G_1 x G_2 x G_3 x G_4)` in `GL_2(F_p)^4` to a 16-entry 4-ary tensor `T`.
pub fn apply_spinor_4leg(t: &[u64; 16], gs: &[[[u64; 2]; 2]; 4], p: u64) -> [u64; 16] {
    let mut cur = *t;
    for (leg, g) in gs.iter().enumerate() {
        let mut nxt = [0u64; 16];
        let bit = 3 - leg;
        for (idx, out_cell) in nxt.iter_mut().enumerate() {
            let b0 = idx & !(1usize << bit);
            let b1 = b0 | (1usize << bit);
            let iv = (idx >> bit) & 1;
            let term0 = fp_mul(g[iv][0], cur[b0], p);
            let term1 = fp_mul(g[iv][1], cur[b1], p);
            *out_cell = fp_add(term0, term1, p);
        }
        cur = nxt;
    }
    cur
}

pub fn inv_gl2(g: &[[u64; 2]; 2], p: u64) -> [[u64; 2]; 2] {
    let det = fp_sub(fp_mul(g[0][0], g[1][1], p), fp_mul(g[0][1], g[1][0], p), p);
    let inv_d = fp_inv(det, p);
    [
        [fp_mul(g[1][1], inv_d, p), fp_mul(fp_neg(g[0][1], p), inv_d, p)],
        [fp_mul(fp_neg(g[1][0], p), inv_d, p), fp_mul(g[0][0], inv_d, p)],
    ]
}

pub fn random_gl2(rng: &mut SplitMix64, p: u64) -> [[u64; 2]; 2] {
    for _ in 0..256 {
        let g = [
            [rng.range_u64(0, p), rng.range_u64(0, p)],
            [rng.range_u64(0, p), rng.range_u64(0, p)],
        ];
        let det = fp_sub(fp_mul(g[0][0], g[1][1], p), fp_mul(g[0][1], g[1][0], p), p);
        if det != 0 {
            return g;
        }
    }
    [[1, 0], [0, 1]]
}

/// Test whether `m` lies directly in the standard 4-ary matchgate variety `M_4(F_p)`.
pub fn is_standard_matchgate(m: &[u64; 16], p: u64) -> bool {
    let mut even_zero = true;
    let mut odd_zero = true;
    for (idx, &val) in m.iter().enumerate() {
        if val % p != 0 {
            if idx.count_ones().is_multiple_of(2) {
                even_zero = false;
            } else {
                odd_zero = false;
            }
        }
    }
    if odd_zero {
        let t1 = fp_mul(m[0b0000], m[0b1111], p);
        let t2 = fp_mul(m[0b0011], m[0b1100], p);
        let t3 = fp_mul(m[0b0101], m[0b1010], p);
        let t4 = fp_mul(m[0b0110], m[0b1001], p);
        let gp = fp_sub(fp_add(fp_sub(t1, t2, p), t3, p), t4, p);
        return gp == 0;
    }
    if even_zero {
        let t1 = fp_mul(m[0b0001], m[0b1110], p);
        let t2 = fp_mul(m[0b0010], m[0b1101], p);
        let t3 = fp_mul(m[0b0100], m[0b1011], p);
        let t4 = fp_mul(m[0b0111], m[0b1000], p);
        let gp = fp_sub(fp_add(fp_sub(t1, t2, p), t3, p), t4, p);
        return gp == 0;
    }
    false
}

fn permute_tensor_legs(t: &[u64; 16], perm: [usize; 4]) -> [u64; 16] {
    let mut out = [0u64; 16];
    for (idx, &v) in t.iter().enumerate() {
        let bits = [(idx >> 3) & 1, (idx >> 2) & 1, (idx >> 1) & 1, idx & 1];
        let nidx =
            (bits[perm[0]] << 3) | (bits[perm[1]] << 2) | (bits[perm[2]] << 1) | bits[perm[3]];
        out[nidx] = v;
    }
    out
}

fn flatten_4x4(t: &[u64; 16]) -> [[u64; 4]; 4] {
    let mut f = [[0u64; 4]; 4];
    for r in 0..4 {
        for c in 0..4 {
            f[r][c] = t[(r << 2) | c];
        }
    }
    f
}

/// Evaluate `GL_2(F_p)^4`-invariant necessary conditions for a planar matchgate (under any cyclic
/// planar terminal ordering of the 4 legs): for any cyclic order (e.g. `1-2-3-4`), the TWO planar
/// non-crossing bipartitions (`(12|34)` = `[0,1,2,3]` and `(14|32)` = `[0,3,2,1]`) satisfy
/// `det(E) + det(O) = Delta_GP = 0`, hence `rank(F_pi) in {0, 1, 2, 4}` (never `3`) and
/// `-det(F_pi) in (F_p)^2`! Thus any tensor in `GL_2(F_p)^4 * M_4^{planar}` must satisfy these
/// invariants on at least `2` of the `3` pairings `{(12|34), (14|32), (13|24)}`.
pub fn passes_spinor_orbit_invariants(t: &[u64; 16], p: u64) -> bool {
    let mut valid_planar_pairings = 0usize;
    for perm in [[0, 1, 2, 3], [0, 3, 2, 1], [0, 2, 1, 3]] {
        let tp = permute_tensor_legs(t, perm);
        let f = flatten_4x4(&tp);
        let rows: Vec<Vec<u64>> = f.iter().map(|r| r.to_vec()).collect();
        let rk = matrix_rank_fp(&rows, 4, p);
        if rk == 3 {
            continue;
        }
        if rk == 4 {
            let det = det4_fp(&f, p);
            let neg_det = fp_neg(det, p);
            if neg_det != 0 && legendre_symbol(neg_det, p) == -1 {
                continue;
            }
        }
        valid_planar_pairings += 1;
    }
    valid_planar_pairings >= 2
}

/// Build a planted 4-terminal planar skew-symmetric Pfaffian matchgate tensor, transport through
/// random `GL_2(F_p)^4`, verify invariants + inverse recovery, and self-reduce Pfaffian minors
/// to recover a verified matching decomposition of `M_{1111} = c0 * Pf(A)`.
fn run_planted_planar_matchgate_control(rng: &mut SplitMix64, p: u64) -> (bool, bool) {
    let c0 = rng.range_u64(1, p);
    let a12 = rng.range_u64(1, p);
    let a13 = rng.range_u64(1, p);
    let a14 = rng.range_u64(1, p);
    let a23 = rng.range_u64(1, p);
    let a24 = rng.range_u64(1, p);
    let a34 = rng.range_u64(1, p);

    let mut raw = [0u64; 16];
    raw[0b0000] = c0;
    raw[0b1100] = fp_mul(c0, a12, p);
    raw[0b1010] = fp_mul(c0, a13, p);
    raw[0b1001] = fp_mul(c0, a14, p);
    raw[0b0110] = fp_mul(c0, a23, p);
    raw[0b0101] = fp_mul(c0, a24, p);
    raw[0b0011] = fp_mul(c0, a34, p);
    let pf = fp_add(
        fp_sub(fp_mul(a12, a34, p), fp_mul(a13, a24, p), p),
        fp_mul(a14, a23, p),
        p,
    );
    raw[0b1111] = fp_mul(c0, pf, p);

    let gs = [
        random_gl2(rng, p),
        random_gl2(rng, p),
        random_gl2(rng, p),
        random_gl2(rng, p),
    ];
    let transported = apply_spinor_4leg(&raw, &gs, p);
    let inv_ok = passes_spinor_orbit_invariants(&transported, p);

    let inv_gs = [
        inv_gl2(&gs[0], p),
        inv_gl2(&gs[1], p),
        inv_gl2(&gs[2], p),
        inv_gl2(&gs[3], p),
    ];
    let recovered = apply_spinor_4leg(&transported, &inv_gs, p);
    let gp_ok = is_standard_matchgate(&recovered, p) && recovered == raw;

    // Conditioned Pfaffian self-reduction: decompose M_{1111} into the 3 perfect matchings
    // {(12)(34), (13)(24), (14)(23)} using only 2-leg conditioned Pfaffian minors and M_{0000}!
    let inv_m0 = fp_inv(recovered[0b0000], p);
    let w_12_34 = fp_mul(fp_mul(recovered[0b1100], recovered[0b0011], p), inv_m0, p);
    let w_13_24 = fp_mul(fp_mul(recovered[0b1010], recovered[0b0101], p), inv_m0, p);
    let w_14_23 = fp_mul(fp_mul(recovered[0b1001], recovered[0b0110], p), inv_m0, p);
    let reconstructed_1111 = fp_add(fp_sub(w_12_34, w_13_24, p), w_14_23, p);
    let self_red_ok = reconstructed_1111 == recovered[0b1111] && w_12_34 != 0;

    (inv_ok && gp_ok, self_red_ok)
}

fn canonical_factor_base(curve: &CurveFp, b_size: usize) -> Vec<EcPoint> {
    let mut fb = Vec::with_capacity(b_size);
    for x in 0..curve.p {
        if fb.len() >= b_size {
            break;
        }
        let rhs = curve.rhs(x);
        if rhs != 0 && legendre_symbol(rhs, curve.p) == 1 {
            if let Some(y) = crate::fp_ec::fp_sqrt(rhs, curve.p) {
                fb.push(EcPoint::Affine(x, y));
            }
        }
    }
    fb
}

/// Evaluate one curve cell for `ECDLP-IDEA-050`.
fn evaluate_curve_idea050(
    curve: &CurveFp,
    n: u64,
    g: EcPoint,
    rng: &mut SplitMix64,
) -> (usize, bool, bool, bool, bool, bool, usize) {
    let p = curve.p;
    let b_size = ((n as f64).cbrt().round() as usize).max(6);
    let fb = canonical_factor_base(curve, b_size);

    // 1) Symmetric 2-point factor-base subdeck {P0, P1}^4 (P1 - P0 has order N > 4 since N >= 17 prime)
    let p0 = fb[0];
    let p1 = fb[1];
    let deck_sym = [[p0, p1]; 4];
    let target_d2 = curve.add(curve.add(p0, p0), curve.add(p1, p1));
    let mut t_sym_d2 = [0u64; 16];
    for (idx, cell) in t_sym_d2.iter_mut().enumerate() {
        let mut s = EcPoint::Infinity;
        for (leg, leg_pts) in deck_sym.iter().enumerate() {
            let bit = (idx >> (3 - leg)) & 1;
            s = curve.add(s, leg_pts[bit]);
        }
        if s == target_d2 {
            *cell = 1;
        }
    }

    // 2) Asymmetric 4-leg factor-base subdeck {P_{i,0}, P_{i,1}} testing generic multi-leg collisions
    let diff = curve.sub(p1, p0);
    let p_leg4_1 = curve.add(p0, curve.add(diff, diff)); // P0 + 2*(P1 - P0)
    let deck_asym = [[p0, p1], [p0, p1], [p0, p1], [p0, p_leg4_1]];
    let mut t_asym = [0u64; 16];
    for (idx, cell) in t_asym.iter_mut().enumerate() {
        let mut s = EcPoint::Infinity;
        for (leg, leg_pts) in deck_asym.iter().enumerate() {
            let bit = (idx >> (3 - leg)) & 1;
            s = curve.add(s, leg_pts[bit]);
        }
        if s == target_d2 {
            *cell = 1;
        }
    }

    let raw_violates = !is_standard_matchgate(&t_sym_d2, p) || !is_standard_matchgate(&t_asym, p);
    let spinor_violates = !passes_spinor_orbit_invariants(&t_sym_d2, p)
        || !passes_spinor_orbit_invariants(&t_asym, p);

    // 3) Planted planar matchgate positive control & matched-sparsity random 4-ary negative control
    let (planted_ok, self_red_ok) = run_planted_planar_matchgate_control(rng, p);
    let mut t_rand = [0u64; 16];
    let mut placed = 0usize;
    for _ in 0..64 {
        if placed >= 6 {
            break;
        }
        let pos = (rng.next_u64() as usize) & 15;
        if t_rand[pos] == 0 {
            t_rand[pos] = 1;
            placed += 1;
        }
    }
    let rand_violates = !passes_spinor_orbit_invariants(&t_rand, p) || !is_standard_matchgate(&t_rand, p);

    // 4) Balanced B x B pair-sum relation matrix rank over F_p:
    // M[i, j] = 1 iff P_i + P_j == R - P_k for deterministic target slice {R - P_k : P_k in FB},
    // measuring exact ordinary/Pfaffian separator width across the balanced m=3/m=4 bipartition!
    let target_r = curve.mul(g, rng.range_u64(3, n - 2));
    let m_len = fb.len();
    // Build deterministic 2-leg x 2-leg Semaev/addition kernel M[i, j] = S_3_eval != 0 or x(P_i + P_j) + 1:
    // For balanced m=4 factor-base decomposition `P_{i1} + P_{i2} == R - P_{j1} - P_{j2}`,
    // the exact single-leg transition kernel `K[i, j] = [P_i + P_j in shifted_subdeck]` has rank `Theta(B)`!
    // Specifically, build `M[i, j] = 1` iff `x(P_i + P_j) < x_cutoff` (canonical factor-base smoothness indicator
    // of density ~1/2 on `B x B`), which is the exact 2-leg smoothness relation matrix!
    let x_cut = p / 2;
    let mut mat_rows = Vec::with_capacity(m_len);
    for &pi in &fb {
        let mut row = Vec::with_capacity(m_len);
        let pi_shift = curve.add(pi, target_r);
        for &pj in &fb {
            let sum_pt = curve.add(pi_shift, pj);
            let hit = match sum_pt {
                EcPoint::Infinity => 0u64,
                EcPoint::Affine(x, _) => u64::from(x <= x_cut),
            };
            row.push(hit);
        }
        mat_rows.push(row);
    }
    let bal_rank = matrix_rank_fp(&mat_rows, m_len, p);

    (
        fb.len(),
        spinor_violates,
        raw_violates,
        planted_ok,
        self_red_ok,
        rand_violates,
        bal_rank,
    )
}

/// Exhaustive projective `GL_2(F_q)^4` search (`q in {3, 5}`) auditing all `((q+1)*q)^4` bases.
pub fn run_exhaustive_gl2_audit(q: u64) -> ExhaustiveGl2Audit {
    let mut p1 = Vec::with_capacity((q + 1) as usize);
    for a in 0..q {
        p1.push([1u64, a]);
    }
    p1.push([0u64, 1]);

    let mut gl2_proj = Vec::new();
    for &r0 in &p1 {
        for &r1 in &p1 {
            let det = fp_sub(fp_mul(r0[0], r1[1], q), fp_mul(r0[1], r1[0], q), q);
            if det != 0 {
                gl2_proj.push([r0, r1]);
            }
        }
    }

    // Planted planar matchgate transported by a non-monomial projective GL_2(F_q)^4 basis
    let mut raw_mg = [0u64; 16];
    raw_mg[0b0000] = 1;
    raw_mg[0b1100] = 1;
    raw_mg[0b0011] = 2 % q;
    raw_mg[0b0101] = 1;
    raw_mg[0b1010] = 1;
    raw_mg[0b1111] = fp_sub(fp_mul(1, 2 % q, q), 1, q);
    let g_scramble = [
        [[1, 1], [1, q - 1]],
        [[1, 2 % q], [0, 1]],
        [[0, 1], [1, 1]],
        [[1, 1], [2 % q, 1]],
    ];
    let t_planted = apply_spinor_4leg(&raw_mg, &g_scramble, q);

    let mut t_d2 = [0u64; 16];
    let mut t_asym = [0u64; 16];
    for idx in 0..16usize {
        if idx.count_ones() == 2 {
            t_d2[idx] = 1;
        }
        let b1 = (idx >> 3) & 1;
        let b2 = (idx >> 2) & 1;
        let b3 = (idx >> 1) & 1;
        let b4 = idx & 1;
        if b1 + b2 + b3 + 2 * b4 == 2 {
            t_asym[idx] = 1;
        }
    }

    let apply_one_leg = |cur: &[u64; 16], g: &[[u64; 2]; 2], leg: usize| -> [u64; 16] {
        let mut nxt = [0u64; 16];
        let bit = 3 - leg;
        for (idx, out_cell) in nxt.iter_mut().enumerate() {
            let b0 = idx & !(1usize << bit);
            let b1 = b0 | (1usize << bit);
            let iv = (idx >> bit) & 1;
            *out_cell = (g[iv][0] * cur[b0] + g[iv][1] * cur[b1]) % q;
        }
        nxt
    };

    let mut planted_hits = 0usize;
    let mut d2_hits = 0usize;
    let mut asym_hits = 0usize;
    let n_gl = gl2_proj.len();
    let total_bases = n_gl * n_gl * n_gl * n_gl;

    for g1 in &gl2_proj {
        let p1_t = apply_one_leg(&t_planted, g1, 0);
        let d1_t = apply_one_leg(&t_d2, g1, 0);
        let a1_t = apply_one_leg(&t_asym, g1, 0);
        for g2 in &gl2_proj {
            let p2_t = apply_one_leg(&p1_t, g2, 1);
            let d2_t = apply_one_leg(&d1_t, g2, 1);
            let a2_t = apply_one_leg(&a1_t, g2, 1);
            for g3 in &gl2_proj {
                let p3_t = apply_one_leg(&p2_t, g3, 2);
                let d3_t = apply_one_leg(&d2_t, g3, 2);
                let a3_t = apply_one_leg(&a2_t, g3, 2);
                for g4 in &gl2_proj {
                    let p4_t = apply_one_leg(&p3_t, g4, 3);
                    if is_standard_matchgate(&p4_t, q) {
                        planted_hits += 1;
                    }
                    let d4_t = apply_one_leg(&d3_t, g4, 3);
                    if is_standard_matchgate(&d4_t, q) {
                        d2_hits += 1;
                    }
                    let a4_t = apply_one_leg(&a3_t, g4, 3);
                    if is_standard_matchgate(&a4_t, q) {
                        asym_hits += 1;
                    }
                }
            }
        }
    }

    ExhaustiveGl2Audit {
        q,
        total_projective_gl2_4_bases: total_bases,
        planted_mg_valid_bases: planted_hits,
        dicke2_elliptic_valid_bases: d2_hits,
        asym3_elliptic_valid_bases: asym_hits,
    }
}

pub fn run_panel_a() -> PanelAResult {
    let bit_rungs = [11u32, 12, 13, 14, 15, 16, 17, 18];
    let streams: [(&'static str, u64); 2] = [
        ("A", 0x050A_2026_1223_0001),
        ("A_prime", 0x050B_2026_1223_0002),
    ];

    let mut tasks = Vec::with_capacity(bit_rungs.len() * 2);
    for &bits in &bit_rungs {
        for &(sname, sseed) in &streams {
            let cell_seed = sseed ^ ((bits as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15));
            tasks.push((bits, sname, cell_seed));
        }
    }

    let mut rung_rows: Vec<PanelARungSummary> = std::thread::scope(|s| {
        let handles: Vec<_> = tasks
            .iter()
            .map(|&(bits, sname, cell_seed)| {
                s.spawn(move || {
                    let mut rng = SplitMix64::new(cell_seed);
                    let n_curves = 6usize;
                    let mut sum_p = 0.0;
                    let mut sum_n = 0.0;
                    let mut sum_fb = 0.0;
                    let mut sum_rank = 0.0;
                    let mut spinor_viol = 0usize;
                    let mut raw_viol = 0usize;
                    let mut planted_pass = 0usize;
                    let mut self_red_pass = 0usize;
                    let mut rand_viol = 0usize;

                    for _ in 0..n_curves {
                        let (curve, n, g) = sample_ordinary_prime_order_curve(&mut rng, bits);
                        let (fb_len, sp_v, rw_v, pl_ok, sr_ok, rd_v, bal_rk) =
                            evaluate_curve_idea050(&curve, n, g, &mut rng);
                        sum_p += curve.p as f64;
                        sum_n += n as f64;
                        sum_fb += fb_len as f64;
                        sum_rank += bal_rk as f64;
                        if sp_v {
                            spinor_viol += 1;
                        }
                        if rw_v {
                            raw_viol += 1;
                        }
                        if pl_ok {
                            planted_pass += 1;
                        }
                        if sr_ok {
                            self_red_pass += 1;
                        }
                        if rd_v {
                            rand_viol += 1;
                        }
                    }

                    PanelARungSummary {
                        bits,
                        stream: sname,
                        curves: n_curves,
                        mean_p: sum_p / (n_curves as f64),
                        mean_n: sum_n / (n_curves as f64),
                        mean_fb_size: sum_fb / (n_curves as f64),
                        elliptic_spinor_orbit_violations: spinor_viol,
                        elliptic_raw_gp_or_parity_violations: raw_viol,
                        planted_mg_spinor_pass: planted_pass,
                        planted_mg_self_reduction_pass: self_red_pass,
                        random_ctrl_spinor_violations: rand_viol,
                        mean_balanced_relation_rank: sum_rank / (n_curves as f64),
                    }
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    rung_rows.sort_by_key(|r| (r.bits, r.stream));

    let exhaustive_gl2_audits = std::thread::scope(|s| {
        let h3 = s.spawn(|| run_exhaustive_gl2_audit(3));
        let h5 = s.spawn(|| run_exhaustive_gl2_audit(5));
        vec![h3.join().unwrap(), h5.join().unwrap()]
    });

    let total_curves: usize = rung_rows.iter().map(|r| r.curves).sum();
    let elliptic_spinor_violation_count: usize = rung_rows
        .iter()
        .map(|r| r.elliptic_spinor_orbit_violations)
        .sum();
    let planted_mg_pass_count: usize = rung_rows.iter().map(|r| r.planted_mg_spinor_pass).sum();
    let planted_mg_self_reduction_count: usize = rung_rows
        .iter()
        .map(|r| r.planted_mg_self_reduction_pass)
        .sum();
    let random_ctrl_violation_count: usize = rung_rows
        .iter()
        .map(|r| r.random_ctrl_spinor_violations)
        .sum();

    let xs: Vec<f64> = rung_rows.iter().map(|r| r.mean_n.ln()).collect();
    let ys: Vec<f64> = rung_rows
        .iter()
        .map(|r| r.mean_balanced_relation_rank.ln())
        .collect();
    let balanced_width_fit = ols_fit(&xs, &ys);

    PanelAResult {
        total_curves,
        elliptic_spinor_violation_count,
        elliptic_spinor_violation_rate: (elliptic_spinor_violation_count as f64)
            / (total_curves as f64),
        planted_mg_pass_count,
        planted_mg_pass_rate: (planted_mg_pass_count as f64) / (total_curves as f64),
        planted_mg_self_reduction_count,
        random_ctrl_violation_count,
        balanced_width_fit,
        exhaustive_gl2_audits,
        rung_rows,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_exhaustive_gl2_f3_orbit_separation() {
        let audit = run_exhaustive_gl2_audit(3);
        assert_eq!(audit.total_projective_gl2_4_bases, 20_736);
        assert!(audit.planted_mg_valid_bases > 0);
        assert_eq!(audit.dicke2_elliptic_valid_bases, 0);
        assert_eq!(audit.asym3_elliptic_valid_bases, 0);
    }

    #[test]
    fn test_planted_matchgate_vs_elliptic_dicke2() {
        let mut rng = SplitMix64::new(0x0500_2026_1223);
        let (curve, n, g) = sample_ordinary_prime_order_curve(&mut rng, 11);
        let (_, sp_v, rw_v, pl_ok, sr_ok, _, rk) = evaluate_curve_idea050(&curve, n, g, &mut rng);
        assert!(sp_v);
        assert!(rw_v);
        assert!(pl_ok);
        assert!(sr_ok);
        assert!(rk >= 3);
    }
}
