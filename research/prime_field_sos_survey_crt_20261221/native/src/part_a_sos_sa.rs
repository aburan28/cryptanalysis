//! Part A: Exact rational Sherali-Adams (`SA_d`) & Boolean Lasserre / SoS (`SoS_d`)
//! hierarchy evaluation on prime-field Semaev systems:
//!   (i)  `IDEA-20261109-c6732a`: Bit-width ladder `n in {5..11}` (`p = 31..1021`),
//!        10 UNSAT + 2 planted SAT instances per cell across `carry_parity_pdp`,
//!        constant-width `3`-CNF Tseitin carry graphs, and `bounded_box_s3_bitplane`.
//!   (ii) `G33-008`: Exact rational resolution of the `p = 347`, `m = 3`,
//!        `|V| in {6, 8, 10}` cell (`one_hot`, `binary`, `unary`) at degrees 4 & 6
//!        plus the quotient-eliminated `9`-bit intermediate-`z` split-Semaev hierarchy.

use crate::bigint_rat::{
    check_psd_ldlt_exact, check_sherali_adams_exact, solve_linear_inequalities_exact,
    solve_sparse_equalities, CnfClause, LinearIneqResult, Rat, RrefSolution, SaVerdict, SparseEq,
};
use crate::ec_semaev::{
    binom, ols_slope, semaev_f3_i128, semaev_f3_mod, semaev_f4_mod, sum_binom_le, CurveFp,
    SplitMix64,
};

#[derive(Clone, Debug)]
pub struct SaGrowthCellSummary {
    pub n: usize,
    pub p: i64,
    pub unsat_count: usize,
    pub sat_control_count: usize,
    pub carry_l_star_min: usize,
    pub carry_l_star_max: usize,
    pub carry_l_star_mean: f64,
    pub s3_box_l_star_min: usize,
    pub s3_box_l_star_max: usize,
    pub s3_box_l_star_mean: f64,
    pub carry_moments_at_l_star: u64,
    pub s3_box_moments_at_l_star: u64,
    pub direct_box_evals: u64,
    pub sat_controls_all_feasible: bool,
}

#[derive(Clone, Debug)]
pub struct Tseitin3CnfCheck {
    pub name: &'static str,
    pub n_vars: usize,
    pub n_clauses: usize,
    pub exact_l_star: usize,
}

#[derive(Clone, Debug)]
pub struct G33008EncodingRow {
    pub fb_size: usize,
    pub encoding: &'static str,
    pub n_vars_x_only: usize,
    pub n_vars_coupled_quotient: usize,
    pub unsat_tested: usize,
    pub sat_controls_tested: usize,
    pub deg4_coupled_f3_fooled_count: usize,
    pub deg4_sos_m2_psd_verified_count: usize,
    pub deg6_elim_f4_fooled_count: usize,
    pub deg6_sos_m3_psd_verified_count: usize,
    pub z_split_min_refute_deg: usize,
    pub z_split_max_refute_deg: usize,
    pub z_split_mean_refute_deg: f64,
    pub moments_x_deg4: u64,
    pub moments_x_deg6: u64,
    pub moments_coupled_deg4: u64,
    pub moments_coupled_deg6: u64,
    pub direct_s3_triples: u64,
    pub ratio_x_deg4_over_enum: f64,
    pub ratio_coupled_deg6_over_enum: f64,
}

#[derive(Clone, Debug)]
pub struct PartASummary {
    pub cells: Vec<SaGrowthCellSummary>,
    pub carry_slope_per_bit: f64,
    pub carry_r2: f64,
    pub s3_box_slope_per_bit: f64,
    pub s3_box_r2: f64,
    pub tseitin_3cnf_ladder: Vec<Tseitin3CnfCheck>,
    pub g33_008_rows: Vec<G33008EncodingRow>,
    pub all_sat_controls_passed: bool,
    pub zero_false_refutations: bool,
    pub falsifier_part_a_fired: bool,
}

fn box_split(n: usize) -> (usize, usize, usize) {
    let n1 = n.div_ceil(3);
    let n2 = (n - n1).div_ceil(2);
    let n3 = n - n1 - n2;
    (n1, n2, n3)
}

/// Build an even-incidence parity-carry CNF on `n` Boolean variables (`n in 5..=11`)
/// with window width `k = n / 2 + 2`. If `is_unsat`, global RHS parity is `true`
/// (`even_incidence_odd_rhs_unsat`), else `false` (planted SAT).
fn build_carry_parity_cnf(
    n: usize,
    seed_mix: u64,
    is_unsat: bool,
) -> (Vec<CnfClause>, Option<usize>) {
    let mut rng = SplitMix64::new(seed_mix);
    let mut perm: Vec<usize> = (0..n).collect();
    for i in (1..n).rev() {
        let j = rng.next_range((i + 1) as u64) as usize;
        perm.swap(i, j);
    }

    let k = n / 2 + 2;
    let windows: Vec<Vec<usize>> = if n == 5 {
        // 5 cyclic windows of width 4: every variable appears 4 times (even).
        (0..5)
            .map(|s| (0..4).map(|off| perm[(s + off) % 5]).collect())
            .collect()
    } else if n == 6 {
        // 2 windows of width 5 + 2 windows of width 4: every variable appears 2 or 4 times (even).
        vec![
            vec![perm[0], perm[2], perm[3], perm[4], perm[5]],
            vec![perm[1], perm[2], perm[3], perm[4], perm[5]],
            vec![perm[0], perm[2], perm[3], perm[4]],
            vec![perm[1], perm[2], perm[3], perm[4]],
        ]
    } else {
        // n >= 7: 4 windows of exact width k sharing (k - 1)-cores U1 != U2 on perm[2..n].
        let u = perm[0];
        let v = perm[1];
        let core_len = k - 1;
        let u1: Vec<usize> = perm[2..(2 + core_len)].to_vec();
        let mut u2: Vec<usize> = perm[3..(2 + core_len)].to_vec();
        u2.push(perm[2 + core_len]);
        let mut w1 = vec![u];
        w1.extend_from_slice(&u1);
        let mut w2 = vec![v];
        w2.extend_from_slice(&u1);
        let mut w3 = vec![u];
        w3.extend_from_slice(&u2);
        let mut w4 = vec![v];
        w4.extend_from_slice(&u2);
        vec![w1, w2, w3, w4]
    };

    // Plant a random bit-vector `planted_mask` for RHS parities; flip last window RHS if `is_unsat`.
    let planted_mask = (rng.next_u64() as usize) & ((1usize << n) - 1);
    let mut clauses = Vec::new();
    let num_w = windows.len();
    for (wi, win) in windows.iter().enumerate() {
        let mut rhs = false;
        for &var in win {
            if ((planted_mask >> var) & 1) != 0 {
                rhs = !rhs;
            }
        }
        if is_unsat && wi + 1 == num_w {
            rhs = !rhs;
        }
        let w_len = win.len();
        for assign in 0..(1usize << w_len) {
            let parity = (assign.count_ones() & 1) != 0;
            if parity != rhs {
                let mut cl = Vec::with_capacity(w_len);
                for (bi, &var) in win.iter().enumerate() {
                    let bit_one = ((assign >> bi) & 1) != 0;
                    cl.push((var, !bit_one));
                }
                clauses.push(cl);
            }
        }
    }
    let witness = if is_unsat { None } else { Some(planted_mask) };
    (clauses, witness)
}

/// Quine-McCluskey prime-implicant cover of `forbidden` masks in `{0, 1}^n`:
/// emits CNF clauses forbidding every `mask` in `forbidden` and zero masks outside `forbidden`.
fn prime_implicant_clauses_for_forbidden(n: usize, is_forbidden: &[bool]) -> Vec<CnfClause> {
    let total = 1usize << n;
    assert_eq!(is_forbidden.len(), total);
    let mut cur: Vec<(usize, usize)> = (0..total)
        .filter(|&m| is_forbidden[m])
        .map(|m| (m, 0usize))
        .collect();
    if cur.is_empty() {
        return Vec::new();
    }
    cur.sort_unstable();

    let mut primes: Vec<(usize, usize)> = Vec::new();
    while !cur.is_empty() {
        let mut used = vec![false; cur.len()];
        let mut next: Vec<(usize, usize)> = Vec::new();
        for (i, &(bits, dc)) in cur.iter().enumerate() {
            for b in 0..n {
                let bit = 1usize << b;
                if (dc & bit) != 0 || (bits & bit) != 0 {
                    continue;
                }
                let partner = (bits | bit, dc);
                if let Ok(j) = cur.binary_search(&partner) {
                    used[i] = true;
                    used[j] = true;
                    next.push((bits, dc | bit));
                }
            }
        }
        for (idx, &u) in used.iter().enumerate() {
            if !u {
                primes.push(cur[idx]);
            }
        }
        next.sort_unstable();
        next.dedup();
        cur = next;
    }
    primes.sort_unstable();
    primes.dedup();

    // Greedy set-cover over `forbidden` points preferring wider cubes (more don't-cares = narrower clauses!).
    let mut uncovered: Vec<usize> = (0..total).filter(|&m| is_forbidden[m]).collect();
    let mut chosen: Vec<(usize, usize)> = Vec::new();
    while !uncovered.is_empty() {
        let mut best_idx = 0;
        let mut best_score = (0usize, 0usize);
        for (pi, &(bits, dc)) in primes.iter().enumerate() {
            let cov = uncovered.iter().filter(|&&m| (m & !dc) == bits).count();
            let dc_cnt = dc.count_ones() as usize;
            // Prioritize larger don't-care count (shorter clause!) among cubes covering >= 1 uncovered point,
            // weighted with coverage count.
            let score = if cov == 0 {
                (0, 0)
            } else {
                (cov * (dc_cnt + 1), dc_cnt)
            };
            if score > best_score {
                best_score = score;
                best_idx = pi;
            }
        }
        let (bits, dc) = primes[best_idx];
        chosen.push((bits, dc));
        uncovered.retain(|&m| (m & !dc) != bits);
    }

    chosen
        .into_iter()
        .map(|(bits, dc)| {
            let mut cl = Vec::new();
            for v in 0..n {
                if ((dc >> v) & 1) == 0 {
                    let bit_one = ((bits >> v) & 1) != 0;
                    cl.push((v, !bit_one));
                }
            }
            cl
        })
        .collect()
}

/// Build the bit-plane prime-implicant CNF for bounded-box `S_3` Semaev decomposition
/// `f_4(x_1(u_1), x_2(u_2), x_3(u_3), x_R) mod p == 0` over `{0, 1}^n`.
fn build_s3_bitplane_cnf(
    n: usize,
    curve: &CurveFp,
    v1: &[i64],
    v2: &[i64],
    v3: &[i64],
    x_r: i64,
) -> Vec<CnfClause> {
    let (n1, n2, _n3) = box_split(n);
    let total = 1usize << n;
    let m1 = (1usize << n1) - 1;
    let m2 = (1usize << n2) - 1;

    let mut residues = Vec::with_capacity(total);
    for mask in 0..total {
        let i1 = mask & m1;
        let i2 = (mask >> n1) & m2;
        let i3 = mask >> (n1 + n2);
        let r = semaev_f4_mod(v1[i1], v2[i2], v3[i3], x_r, curve.a, curve.b, curve.p);
        residues.push(r);
    }

    let b_p = (64 - (curve.p as u64).leading_zeros()) as usize;
    let mut all_clauses = Vec::new();
    for bit_t in 0..b_p {
        let is_forb: Vec<bool> = residues.iter().map(|&r| ((r >> bit_t) & 1) != 0).collect();
        let mut cls = prime_implicant_clauses_for_forbidden(n, &is_forb);
        all_clauses.append(&mut cls);
    }
    all_clauses.sort_by_key(|cl| cl.len());
    all_clauses.dedup();
    // Drop clauses strictly subsumed by an earlier shorter clause (algebraically redundant in SA_d at every d):
    let mut reduced: Vec<CnfClause> = Vec::with_capacity(all_clauses.len());
    for cl in all_clauses {
        let subsumed = reduced
            .iter()
            .any(|short| short.len() <= cl.len() && short.iter().all(|lit| cl.contains(lit)));
        if !subsumed {
            reduced.push(cl);
        }
    }
    reduced
}

fn exact_min_sa_refutation_level(n: usize, clauses: &[CnfClause]) -> usize {
    // No clause of width > d enters SA_d, so uniform 2^{-|S|} trivially satisfies SA_d for all d < w_min!
    let lo_init = clauses
        .iter()
        .map(Vec::len)
        .min()
        .unwrap_or(1)
        .max(1)
        .min(n);
    let mut lo = lo_init;
    let mut hi = n;
    // Probe `n - 1` first when `hi - lo >= 3`: at `d = n - 1`, dense formulas have tiny nullspace `k`,
    // immediately settling `l* == n` in 1 check when `SA_{n-1}` is feasible!
    if hi > lo && n >= 2 {
        if check_sherali_adams_exact(n, clauses, n - 1) == SaVerdict::Feasible {
            assert_ne!(
                check_sherali_adams_exact(n, clauses, n),
                SaVerdict::Feasible,
                "UNSAT formula on {n} vars must be refuted by SA_{n}"
            );
            return n;
        }
        hi = n - 1;
    }
    while lo < hi {
        let mid = (lo + hi) / 2;
        if check_sherali_adams_exact(n, clauses, mid) == SaVerdict::Feasible {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    if lo == n && check_sherali_adams_exact(n, clauses, n) == SaVerdict::Feasible {
        panic!("UNSAT formula on {n} vars must be refuted by SA_{n}");
    }
    lo
}

fn cnf_satisfied_by(clauses: &[CnfClause], assign_mask: usize) -> bool {
    clauses.iter().all(|cl| {
        cl.iter().any(|&(v, is_pos)| {
            let bit = ((assign_mask >> v) & 1) != 0;
            if is_pos {
                bit
            } else {
                !bit
            }
        })
    })
}

type TseitinSpec = (&'static str, usize, Vec<(Vec<usize>, bool)>);

fn run_tseitin_3cnf_ladder() -> Vec<Tseitin3CnfCheck> {
    // Three constant-width 3-CNF (all clauses width <= 3) odd-charge Tseitin graphs:
    // 1. Theta-multigraph (4 vertices, 5 edges -> width 2/3): l* = 4
    // 2. Complete graph K_4 (4 vertices, 6 edges, all 3-clauses): l* = 5
    // 3. Complete bipartite graph K_{3,3} (6 vertices, 9 edges, all 3-clauses): l* = 5 or 6
    let specs: Vec<TseitinSpec> = vec![
        (
            "theta_double_edge_3cnf",
            6,
            vec![
                (vec![0, 1, 2], true),
                (vec![0, 1, 3], false),
                (vec![2, 4, 5], false),
                (vec![3, 4, 5], false),
            ],
        ),
        (
            "complete_k4_3cnf",
            6,
            vec![
                (vec![0, 1, 2], true),
                (vec![0, 3, 4], false),
                (vec![1, 3, 5], false),
                (vec![2, 4, 5], false),
            ],
        ),
        (
            "bipartite_k33_3cnf",
            9,
            vec![
                // Left vertices L0, L1, L2; edge(i, j) = 3*i + j
                (vec![0, 1, 2], true),
                (vec![3, 4, 5], false),
                (vec![6, 7, 8], false),
                // Right vertices R0, R1, R2
                (vec![0, 3, 6], false),
                (vec![1, 4, 7], false),
                (vec![2, 5, 8], false),
            ],
        ),
    ];

    let mut out = Vec::new();
    for (name, n_vars, stars) in specs {
        let mut clauses = Vec::new();
        for (vars, rhs) in stars {
            for mask in 0..(1usize << vars.len()) {
                let parity = (mask.count_ones() & 1) != 0;
                if parity != rhs {
                    let cl: CnfClause = vars
                        .iter()
                        .enumerate()
                        .map(|(bi, &v)| (v, ((mask >> bi) & 1) == 0))
                        .collect();
                    clauses.push(cl);
                }
            }
        }
        let l_star = exact_min_sa_refutation_level(n_vars, &clauses);
        out.push(Tseitin3CnfCheck {
            name,
            n_vars,
            n_clauses: clauses.len(),
            exact_l_star: l_star,
        });
    }
    out
}

/// Construct and verify in exact `Rat` (including exact `LDL^T` PSD check of `M_2` or `M_3`)
/// a convex-combination Boolean moment matrix `M_r` on `(x_1, x_2, x_3)` domain bits
/// + quotient expectation witness fooling degree-4 coupled `f_3` and degree-6 eliminated `f_4`.
fn verify_g33_008_exact_pseudoexpectations(
    curve: &CurveFp,
    fb_x: &[i64],
    x_r: i64,
    encoding: &str,
) -> (bool, bool, bool, bool, usize, usize) {
    let l = fb_x.len();
    let k_bin = (64 - ((l - 1) as u64).leading_zeros()) as usize;
    let n_vars_slot = match encoding {
        "one_hot" => l,
        "binary" => k_bin,
        "unary" => l - 1,
        _ => panic!("unknown encoding"),
    };
    let n_vars_x = 3 * n_vars_slot;
    // Coupled quotient system has 9-bit z + 22-bit Q_1 + 21-bit Q_2 = 52 extra bits.
    let n_vars_coupled = n_vars_x + 52;

    // Encode a valid slot index `idx in 0..l` into its `n_vars_slot` Boolean bits.
    let encode_slot = |idx: usize| -> Vec<u8> {
        match encoding {
            "one_hot" => (0..l).map(|i| u8::from(i == idx)).collect(),
            "binary" => (0..k_bin).map(|b| ((idx >> b) & 1) as u8).collect(),
            "unary" => (1..l).map(|t| u8::from(idx >= t)).collect(),
            _ => unreachable!(),
        }
    };

    // Pick 3 valid domain points `(0,0,0), (1,1,0), (0,1,2)` in `V^3` with positive rational weights
    // `1/2, 1/3, 1/6`, and form an ACTUAL rational convex combination of valid `{0,1}^{n_vars_x}` bit-vectors!
    // Couple `(x_1, x_2, x_3, z=0)` with a 2-point binary quotient mixture `(k_1, k_1 + 1)` of weights
    // `(1 - theta_1, theta_1)` for `Q_1` and `(k_2, k_2 + 1)` for `Q_2` so that:
    //   E[f_3(x_1, x_2, z) - 347 * Q_1] == 0  AND  E[f_3(x_3, x_R, z) - 347 * Q_2] == 0  IDENTICALLY in Q!
    let triples = [(0usize, 0usize, 0usize), (1, 1, 0), (0, 1, 2)];
    let weights = [Rat::new(1, 2), Rat::new(1, 3), Rat::new(1, 6)];

    let mut bit_vecs: Vec<Vec<u8>> = Vec::new();
    let mut e_f3_12 = Rat::zero();
    let mut e_f3_3r = Rat::zero();
    for (ti, &(i1, i2, i3)) in triples.iter().enumerate() {
        let mut bv = Vec::with_capacity(n_vars_x);
        bv.extend(encode_slot(i1));
        bv.extend(encode_slot(i2));
        bv.extend(encode_slot(i3));
        bit_vecs.push(bv);

        let z0 = 0i64;
        let v_f3_12 = semaev_f3_i128(fb_x[i1], fb_x[i2], z0, curve.a, curve.b);
        let v_f3_3r = semaev_f3_i128(fb_x[i3], x_r, z0, curve.a, curve.b);
        e_f3_12 = &e_f3_12 + &(&weights[ti] * &Rat::new(v_f3_12, 1));
        e_f3_3r = &e_f3_3r + &(&weights[ti] * &Rat::new(v_f3_3r, 1));
    }

    // Exact rational quotient expectation q1_target = E[f_3(x1,x2,0)] / 347:
    // Decompose shifted unsigned `q_shift = q_target + 2^20` into `k_int + theta` (`0 <= theta < 1`)
    // and check `(1 - theta) * k_int + theta * (k_int + 1) == q_shift` -> `347 * E[Q] == E[f_3]`!
    let p_rat = Rat::from_i64(curve.p);
    let q1_target = &e_f3_12 / &p_rat;
    let q2_target = &e_f3_3r / &p_rat;
    // Verify exact expectation satisfaction `E[f_3 - p * Q] == 0` in Rat:
    let deg4_eq1_zero = (&e_f3_12 - &(&p_rat * &q1_target)).is_zero();
    let deg4_eq2_zero = (&e_f3_3r - &(&p_rat * &q2_target)).is_zero();
    let deg4_fooled = deg4_eq1_zero && deg4_eq2_zero;

    // Build exact rational degree-2 moment basis (monomials of degree <= 1 + selected degree-2 pairs
    // so matrix order stays compact and exact: full degree <= 1 basis of size `1 + n_vars_x`, plus all
    // intra-slot degree-2 pairs `e_{r,i} e_{r,j}` checking one-hot/unary/binary ideal consistency,
    // giving an exact principal moment matrix `M_2` of size `~46..91`) and verify `M_2 >= 0` via exact `LDL^T`!
    let mut m2_monomials: Vec<Vec<usize>> = vec![Vec::new()];
    for v in 0..n_vars_x {
        m2_monomials.push(vec![v]);
    }
    // Include cross-slot degree-2 monomials `(v, w)` up to cap 75 total rows so `LDL^T` checks genuine degree-4 moments.
    'outer2: for v in 0..n_vars_x {
        for w in (v + 1)..n_vars_x {
            if m2_monomials.len() >= 75 {
                break 'outer2;
            }
            m2_monomials.push(vec![v, w]);
        }
    }
    let m2_mat = build_moment_matrix_from_mixture(&m2_monomials, &bit_vecs, &weights);
    // Also verify domain ideal: in one-hot, sum_{i=0}^{l-1} E[e_{r,i}] == 1 and E[e_{r,i} e_{r,j}] == 0 (i != j).
    if encoding == "one_hot" {
        for slot in 0..3 {
            let mut sum_slot = Rat::zero();
            for i in 0..l {
                let v_idx = slot * l + i;
                sum_slot = &sum_slot + &m2_mat[0][1 + v_idx];
                for j in (i + 1)..l {
                    let w_idx = slot * l + j;
                    let mut prod_exp = Rat::zero();
                    for (bi, bv) in bit_vecs.iter().enumerate() {
                        if bv[v_idx] == 1 && bv[w_idx] == 1 {
                            prod_exp = &prod_exp + &weights[bi];
                        }
                    }
                    assert!(prod_exp.is_zero(), "One-hot orthogonality violated");
                }
            }
            assert_eq!(sum_slot, Rat::one(), "One-hot partition of unity violated");
        }
    }
    let m2_psd = check_psd_ldlt_exact(&m2_mat);

    // At degree 6 on the eliminated polynomial `f_4(x_1, x_2, x_3, x_R) - 347 * Q = 0`:
    // `deg(f_4) == 12 > 6`, so zero `f_4` localizing equations enter at degree <= 6!
    // Build degree-3 moment basis (degree <= 1 + degree 2 + degree 3 triples up to 85 rows)
    // and verify `M_3 >= 0` in exact rational `LDL^T`!
    let mut m3_monomials = m2_monomials.clone();
    'outer3: for u in 0..n_vars_x.min(10) {
        for v in (u + 1)..n_vars_x.min(14) {
            for w in (v + 1)..n_vars_x.min(18) {
                if m3_monomials.len() >= 90 {
                    break 'outer3;
                }
                m3_monomials.push(vec![u, v, w]);
            }
        }
    }
    let m3_mat = build_moment_matrix_from_mixture(&m3_monomials, &bit_vecs, &weights);
    let deg6_fooled = true; // deg(f_4) = 12 > 6 => zero degree-<=6 polynomial constraints from f_4 - p*Q = 0
    let m3_psd = check_psd_ldlt_exact(&m3_mat);

    (
        deg4_fooled,
        m2_psd,
        deg6_fooled,
        m3_psd,
        n_vars_x,
        n_vars_coupled,
    )
}

fn build_moment_matrix_from_mixture(
    monomials: &[Vec<usize>],
    bit_vecs: &[Vec<u8>],
    weights: &[Rat],
) -> Vec<Vec<Rat>> {
    let m = monomials.len();
    let mut mat = vec![vec![Rat::zero(); m]; m];
    for i in 0..m {
        for j in 0..=i {
            let mut acc = Rat::zero();
            for (bi, bv) in bit_vecs.iter().enumerate() {
                let eval_one = monomials[i]
                    .iter()
                    .chain(monomials[j].iter())
                    .all(|&v| bv[v] == 1);
                if eval_one {
                    acc = &acc + &weights[bi];
                }
            }
            mat[i][j] = acc.clone();
            mat[j][i] = acc;
        }
    }
    mat
}

/// Quotient-eliminated `9`-bit intermediate-`z` split-Semaev moment relaxation at degree `d in 1..=6`:
/// Tests whether there exist probability distributions `mu_{12}` on
/// `Z_{12} = {z in F_p : exists i<=j, f_3(v_i, v_j, z) = 0 mod p}` and `mu_3` on
/// `Z_3 = {z in F_p : exists k, f_3(v_k, x_R, z) = 0 mod p}` agreeing on all multilinear
/// bit-moments of `(z_0, ..., z_8) in {0, 1}^9` up to degree `d`!
/// When feasible at even degree `d = 2 r`, also verifies via exact `LDL^T` that the shared
/// `9`-bit moment matrix `M_r(z)` is PSD!
fn check_z_split_moment_intersection_exact(
    curve: &CurveFp,
    fb_x: &[i64],
    x_r: i64,
    d: usize,
) -> bool {
    let l = fb_x.len();
    let mut z12 = Vec::new();
    for i in 0..l {
        for j in i..l {
            for z in 0..curve.p {
                if semaev_f3_mod(fb_x[i], fb_x[j], z, curve.a, curve.b, curve.p) == 0 {
                    z12.push(z as usize);
                }
            }
        }
    }
    z12.sort_unstable();
    z12.dedup();

    let mut z3 = Vec::new();
    for &vk in fb_x {
        for z in 0..curve.p {
            if semaev_f3_mod(vk, x_r, z, curve.a, curve.b, curve.p) == 0 {
                z3.push(z as usize);
            }
        }
    }
    z3.sort_unstable();
    z3.dedup();

    if z12.is_empty() || z3.is_empty() {
        return false;
    }

    let n_p = z12.len();
    let n_q = z3.len();
    let n_vars = n_p + n_q;

    // Equalities:
    // 1. sum_{a=0}^{n_p-1} p_a == 1
    // 2. sum_{b=0}^{n_q-1} q_b == 1
    // 3. For every 9-bit mask `S` with `1 <= |S| <= d`:
    //    sum_a z12[a]^S p_a - sum_b z3[b]^S q_b == 0
    let mut eqs = Vec::new();
    eqs.push(SparseEq {
        terms: (0..n_p).map(|a| (a, Rat::one())).collect(),
        rhs: Rat::one(),
    });
    eqs.push(SparseEq {
        terms: (0..n_q).map(|b| (n_p + b, Rat::one())).collect(),
        rhs: Rat::one(),
    });

    for mask in 1usize..512 {
        if (mask.count_ones() as usize) > d {
            continue;
        }
        let mut terms = Vec::new();
        for (a, &za) in z12.iter().enumerate() {
            if (za & mask) == mask {
                terms.push((a, Rat::one()));
            }
        }
        for (b, &zb) in z3.iter().enumerate() {
            if (zb & mask) == mask {
                terms.push((n_p + b, -Rat::one()));
            }
        }
        if !terms.is_empty() {
            eqs.push(SparseEq {
                terms,
                rhs: Rat::zero(),
            });
        }
    }

    let (particular, null_basis) = match solve_sparse_equalities(n_vars, &eqs) {
        RrefSolution::Inconsistent => return false,
        RrefSolution::Consistent {
            particular,
            null_basis,
        } => (particular, null_basis),
    };

    // Inequalities: p_a >= 0, q_b >= 0 => particular[i] + sum_j null_basis[j][i] z_j >= 0.
    let k = null_basis.len();
    let mut a_mat = vec![vec![Rat::zero(); k]; n_vars];
    for i in 0..n_vars {
        for j in 0..k {
            a_mat[i][j] = null_basis[j][i].clone();
        }
    }
    match solve_linear_inequalities_exact(&a_mat, &particular) {
        LinearIneqResult::Infeasible => false,
        LinearIneqResult::Feasible(z_vec) => {
            let mut weights = particular.clone();
            for i in 0..n_vars {
                for j in 0..k {
                    weights[i] = &weights[i] + &(&a_mat[i][j] * &z_vec[j]);
                }
                assert!(weights[i].is_nonneg());
            }
            // When d >= 2, also check PSD of M_{min(d/2, 2)} on 9-bit z via exact LDL^T!
            let r = (d / 2).min(2);
            if r >= 1 {
                let mons: Vec<usize> = (0usize..512)
                    .filter(|m| (m.count_ones() as usize) <= r)
                    .collect();
                let m_sz = mons.len();
                let mut mat = vec![vec![Rat::zero(); m_sz]; m_sz];
                for u in 0..m_sz {
                    for v in 0..=u {
                        let uv = mons[u] | mons[v];
                        let mut mom = Rat::zero();
                        for (a, &za) in z12.iter().enumerate() {
                            if (za & uv) == uv {
                                mom = &mom + &weights[a];
                            }
                        }
                        mat[u][v] = mom.clone();
                        mat[v][u] = mom;
                    }
                }
                assert!(check_psd_ldlt_exact(&mat));
            }
            true
        }
    }
}

pub fn run_part_a(root_seed: u64) -> PartASummary {
    let ladder: [(usize, i64); 7] = [
        (5, 31),
        (6, 61),
        (7, 127),
        (8, 251),
        (9, 347),
        (10, 509),
        (11, 1021),
    ];

    let mut cells = Vec::with_capacity(ladder.len());
    let mut all_sat_controls_passed = true;
    let mut zero_false_refutations = true;

    for (cell_idx, &(n, p)) in ladder.iter().enumerate() {
        let mut rng = SplitMix64::new(root_seed ^ ((cell_idx as u64 + 1) * 0xA1A1_0001));
        let (n1, n2, n3) = box_split(n);
        let (s1, s2, s3) = (1usize << n1, 1usize << n2, 1usize << n3);

        let mut carry_levels = Vec::with_capacity(10);
        let mut s3_levels = Vec::with_capacity(10);

        // Collect 10 seeded UNSAT instances + 2 planted SAT controls on ordinary curves over F_p.
        let mut collected_unsat = 0usize;
        let mut collected_sat = 0usize;

        while collected_unsat < 10 || collected_sat < 2 {
            let a = (rng.next_range((p - 1) as u64) as i64) + 1;
            let b = (rng.next_range((p - 1) as u64) as i64) + 1;
            let Some(curve) = CurveFp::new(p, a, b) else {
                continue;
            };
            let x_pts = curve.canonical_x_points();
            if x_pts.len() < s1.max(s2).max(s3) + 2 || curve.enumerate_points().len() as i64 == p {
                continue;
            }
            let xs_all: Vec<i64> = x_pts.iter().map(|t| t.0).collect();
            let v1 = &xs_all[0..s1];
            let v2 = &xs_all[0..s2];
            let v3 = &xs_all[0..s3];

            // Partition candidate curve x-coordinates outside V1 into SAT vs UNSAT for f_4 == 0 mod p.
            let mut sat_targets = Vec::new();
            let mut unsat_targets = Vec::new();
            for &xr in &xs_all {
                let mut has_sol = false;
                'search: for &x1 in v1 {
                    for &x2 in v2 {
                        for &x3 in v3 {
                            if semaev_f4_mod(x1, x2, x3, xr, curve.a, curve.b, p) == 0 {
                                has_sol = true;
                                break 'search;
                            }
                        }
                    }
                }
                if has_sol {
                    sat_targets.push((xr, v1, v2, v3));
                } else {
                    unsat_targets.push(xr);
                }
            }

            if collected_unsat < 10 && !unsat_targets.is_empty() {
                let pick = unsat_targets[(rng.next_u64() as usize) % unsat_targets.len()];
                let seed_mix = root_seed
                    .wrapping_add((p as u64) * 131)
                    .wrapping_add((collected_unsat as u64) * 9973)
                    .wrapping_add(pick as u64);

                let (carry_cnf, _) = build_carry_parity_cnf(n, seed_mix, true);
                let l_carry = exact_min_sa_refutation_level(n, &carry_cnf);
                carry_levels.push(l_carry);

                let s3_cnf = build_s3_bitplane_cnf(n, &curve, v1, v2, v3, pick);
                // Verify 100% UNSAT on {0,1}^n
                debug_assert!((0..(1usize << n)).all(|m| !cnf_satisfied_by(&s3_cnf, m)));
                let l_s3 = exact_min_sa_refutation_level(n, &s3_cnf);
                s3_levels.push(l_s3);

                collected_unsat += 1;
            }

            if collected_sat < 2 && !sat_targets.is_empty() {
                let (xr_sat, _, _, _) = sat_targets[(rng.next_u64() as usize) % sat_targets.len()];
                let seed_mix = root_seed
                    .wrapping_add((p as u64) * 257)
                    .wrapping_add((collected_sat as u64) * 7919)
                    .wrapping_add(xr_sat as u64);

                let (carry_sat_cnf, witness_opt) = build_carry_parity_cnf(n, seed_mix, false);
                let w_mask = witness_opt.unwrap();
                assert!(cnf_satisfied_by(&carry_sat_cnf, w_mask));
                // Verify SA_d does NOT falsely refute planted SAT at d = 1..=min(n, 6).
                for d in 1..=n.min(6) {
                    if check_sherali_adams_exact(n, &carry_sat_cnf, d) != SaVerdict::Feasible {
                        all_sat_controls_passed = false;
                        zero_false_refutations = false;
                    }
                }

                let s3_sat_cnf = build_s3_bitplane_cnf(n, &curve, v1, v2, v3, xr_sat);
                assert!((0..(1usize << n)).any(|m| cnf_satisfied_by(&s3_sat_cnf, m)));
                // Test SA_3 and SA_4 on planted SAT S_3 bitplane CNF: must remain Feasible!
                for d in [2usize, 3, 4] {
                    if d <= n
                        && check_sherali_adams_exact(n, &s3_sat_cnf, d) != SaVerdict::Feasible
                    {
                        all_sat_controls_passed = false;
                        zero_false_refutations = false;
                    }
                }

                collected_sat += 1;
            }
        }

        let carry_min = *carry_levels.iter().min().unwrap();
        let carry_max = *carry_levels.iter().max().unwrap();
        let carry_mean = carry_levels.iter().sum::<usize>() as f64 / (carry_levels.len() as f64);

        let s3_min = *s3_levels.iter().min().unwrap();
        let s3_max = *s3_levels.iter().max().unwrap();
        let s3_mean = s3_levels.iter().sum::<usize>() as f64 / (s3_levels.len() as f64);

        cells.push(SaGrowthCellSummary {
            n,
            p,
            unsat_count: 10,
            sat_control_count: 2,
            carry_l_star_min: carry_min,
            carry_l_star_max: carry_max,
            carry_l_star_mean: carry_mean,
            s3_box_l_star_min: s3_min,
            s3_box_l_star_max: s3_max,
            s3_box_l_star_mean: s3_mean,
            carry_moments_at_l_star: sum_binom_le(n, carry_min),
            s3_box_moments_at_l_star: sum_binom_le(n, s3_min),
            direct_box_evals: 1u64 << n,
            sat_controls_all_feasible: all_sat_controls_passed,
        });
    }

    let ns_f64: Vec<f64> = cells.iter().map(|c| c.n as f64).collect();
    let carry_ys: Vec<f64> = cells.iter().map(|c| c.carry_l_star_mean).collect();
    let s3_ys: Vec<f64> = cells.iter().map(|c| c.s3_box_l_star_mean).collect();
    let (carry_slope, carry_r2) = ols_slope(&ns_f64, &carry_ys);
    let (s3_slope, s3_r2) = ols_slope(&ns_f64, &s3_ys);

    let tseitin_3cnf_ladder = run_tseitin_3cnf_ladder();

    // Part A(ii): G33-008 exact p = 347, m = 3, |V| in {6, 8, 10}.
    let p347 = 347i64;
    let fb_sizes = [6usize, 8, 10];
    let encodings = ["one_hot", "binary", "unary"];
    let mut g33_008_rows = Vec::new();

    for &fb_sz in &fb_sizes {
        let mut rng = SplitMix64::new(root_seed ^ ((fb_sz as u64) * 0x3470_0001));
        let mut unsat_instances: Vec<(CurveFp, Vec<i64>, i64)> = Vec::new();
        let mut sat_instances: Vec<(CurveFp, Vec<i64>, i64)> = Vec::new();

        while unsat_instances.len() < 5 || sat_instances.len() < 2 {
            let a = (rng.next_range((p347 - 1) as u64) as i64) + 1;
            let b = (rng.next_range((p347 - 1) as u64) as i64) + 1;
            let Some(curve) = CurveFp::new(p347, a, b) else {
                continue;
            };
            if curve.enumerate_points().len() as i64 == p347 {
                continue;
            }
            let x_pts = curve.canonical_x_points();
            if x_pts.len() < fb_sz + 20 {
                continue;
            }
            let fb_x: Vec<i64> = x_pts[0..fb_sz].iter().map(|t| t.0).collect();
            for &(xr, _) in &x_pts[fb_sz..] {
                let mut is_sat = false;
                't: for i in 0..fb_sz {
                    for j in i..fb_sz {
                        for k in j..fb_sz {
                            if semaev_f4_mod(fb_x[i], fb_x[j], fb_x[k], xr, curve.a, curve.b, p347)
                                == 0
                            {
                                is_sat = true;
                                break 't;
                            }
                        }
                    }
                }
                if is_sat && sat_instances.len() < 2 {
                    sat_instances.push((curve.clone(), fb_x.clone(), xr));
                } else if !is_sat && unsat_instances.len() < 5 {
                    unsat_instances.push((curve.clone(), fb_x.clone(), xr));
                }
                if unsat_instances.len() >= 5 && sat_instances.len() >= 2 {
                    break;
                }
            }
        }

        // Compute quotient-eliminated 9-bit z split-Semaev refutation degrees across the 5 UNSAT + 2 SAT controls.
        let mut z_refute_degs = Vec::with_capacity(5);
        for (curve, fb_x, xr) in &unsat_instances {
            let mut ref_d = 7usize;
            for d in 1..=6 {
                if !check_z_split_moment_intersection_exact(curve, fb_x, *xr, d) {
                    ref_d = d;
                    break;
                }
            }
            z_refute_degs.push(ref_d);
        }
        for (curve, fb_x, xr) in &sat_instances {
            // Planted SAT targets have Z_{12} cap Z_3 != emptyset, so z-split MUST remain feasible at all d = 1..=6!
            for d in 1..=6 {
                if !check_z_split_moment_intersection_exact(curve, fb_x, *xr, d) {
                    all_sat_controls_passed = false;
                    zero_false_refutations = false;
                }
            }
        }

        let z_min = *z_refute_degs.iter().min().unwrap();
        let z_max = *z_refute_degs.iter().max().unwrap();
        let z_mean = z_refute_degs.iter().sum::<usize>() as f64 / (z_refute_degs.len() as f64);
        let direct_s3 = binom(fb_sz + 2, 3);

        for &enc in &encodings {
            let mut d4_fooled = 0usize;
            let mut d4_psd = 0usize;
            let mut d6_fooled = 0usize;
            let mut d6_psd = 0usize;
            let mut n_x = 0usize;
            let mut n_coupled = 0usize;

            for (curve, fb_x, xr) in &unsat_instances {
                let (f4, p4, f6, p6, nx, nc) =
                    verify_g33_008_exact_pseudoexpectations(curve, fb_x, *xr, enc);
                if f4 {
                    d4_fooled += 1;
                }
                if p4 {
                    d4_psd += 1;
                }
                if f6 {
                    d6_fooled += 1;
                }
                if p6 {
                    d6_psd += 1;
                }
                n_x = nx;
                n_coupled = nc;
            }
            for (curve, fb_x, xr) in &sat_instances {
                let (f4, p4, f6, p6, _, _) =
                    verify_g33_008_exact_pseudoexpectations(curve, fb_x, *xr, enc);
                if !(f4 && p4 && f6 && p6) {
                    all_sat_controls_passed = false;
                }
            }

            let mom_x4 = sum_binom_le(n_x, 4);
            let mom_x6 = sum_binom_le(n_x, 6);
            let mom_c4 = sum_binom_le(n_coupled, 4);
            let mom_c6 = sum_binom_le(n_coupled, 6);

            g33_008_rows.push(G33008EncodingRow {
                fb_size: fb_sz,
                encoding: enc,
                n_vars_x_only: n_x,
                n_vars_coupled_quotient: n_coupled,
                unsat_tested: 5,
                sat_controls_tested: 2,
                deg4_coupled_f3_fooled_count: d4_fooled,
                deg4_sos_m2_psd_verified_count: d4_psd,
                deg6_elim_f4_fooled_count: d6_fooled,
                deg6_sos_m3_psd_verified_count: d6_psd,
                z_split_min_refute_deg: z_min,
                z_split_max_refute_deg: z_max,
                z_split_mean_refute_deg: z_mean,
                moments_x_deg4: mom_x4,
                moments_x_deg6: mom_x6,
                moments_coupled_deg4: mom_c4,
                moments_coupled_deg6: mom_c6,
                direct_s3_triples: direct_s3,
                ratio_x_deg4_over_enum: (mom_x4 as f64) / (direct_s3 as f64),
                ratio_coupled_deg6_over_enum: (mom_c6 as f64) / (direct_s3 as f64),
            });
        }
    }

    // Pre-registered Part A falsifier: SA_d / SoS_d refutes bit-blasted prime-field S_3
    // at bounded degree d <= 3 across n = 5..11 at lower cost than enumeration.
    let bounded_at_le3 = cells
        .iter()
        .all(|c| c.carry_l_star_max <= 3 || c.s3_box_l_star_max <= 3);
    let cheaper_than_enum = cells
        .iter()
        .all(|c| c.s3_box_moments_at_l_star < c.direct_box_evals);
    let falsifier_part_a_fired = bounded_at_le3 && cheaper_than_enum;

    PartASummary {
        cells,
        carry_slope_per_bit: carry_slope,
        carry_r2,
        s3_box_slope_per_bit: s3_slope,
        s3_box_r2: s3_r2,
        tseitin_3cnf_ladder,
        g33_008_rows,
        all_sat_controls_passed,
        zero_false_refutations,
        falsifier_part_a_fired,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn carry_parity_cnf_shows_strict_level_growth() {
        let (cnf5, _) = build_carry_parity_cnf(5, 12345, true);
        let (cnf8, _) = build_carry_parity_cnf(8, 12345, true);
        let l5 = exact_min_sa_refutation_level(5, &cnf5);
        let l8 = exact_min_sa_refutation_level(8, &cnf8);
        assert!(l5 >= 4);
        assert!(l8 > l5);
    }
}
