//! Four matched relation-witness and blind ECDLP solver arms + planted positive rank control:
//! (a) `unfolded_naive_prym_witness` (+ `odd_cubic_pencil_census`),
//! (b) `symmetry_broken_attached_prym` (blind `(G, Q)` input),
//! (c) `native_s3_pure_ic` (blind `(G, Q)` input),
//! (d) `cyclefree_pollard_rho` (blind `(G, Q)` input, `0` 2-cycles).

use std::collections::HashSet;

use crate::curves::{AtomFactorBase, BiellipticCoverG2, EcPoint};
use crate::field::{canonicalize_row_mod_r, Fp, IncrementalModRank, OpMetrics, Rng64};
use crate::mumford::{
    cantor_compose_reduce_poly, compose_anti_invariant_prym, reduce_shift_plus_pullback_proj,
    AntiInvPrymDiv, BalancedDiv2, ProjReducedQuad,
};

#[derive(Clone, Debug)]
pub struct NaiveScalingCheckpoint {
    pub attempts: u64,
    pub accepted_witnesses: u64,
    pub distinct_equations: usize,
    pub duplication_ratio: f64,
    pub rank: usize,
    pub rank_over_b: f64,
    pub nullity: usize,
    pub identifiable_atoms: usize,
}

#[derive(Clone, Debug)]
pub struct UnfoldedNaiveResult {
    pub attempts: u64,
    pub accepted_witnesses: u64,
    pub distinct_equations: usize,
    pub duplication_ratio: f64,
    pub rank_max: usize,
    pub b_atoms: usize,
    pub rank_over_b: f64,
    pub nullity: usize,
    pub identifiable_atoms: usize,
    pub parity_violations: u64,
    pub log_consistency_violations: u64,
    pub ops: OpMetrics,
    pub checkpoints: Vec<NaiveScalingCheckpoint>,
    /// Auxiliary 2-orbit odd-cubic `V(X) = v_3 X^3 + v_1 X` static 3-orbit support census.
    pub cubic_pencil_attempts: u64,
    pub cubic_pencil_accepted: u64,
    pub cubic_pencil_distinct: usize,
    pub cubic_pencil_duplication_ratio: f64,
    pub cubic_pencil_rank: usize,
}

#[derive(Clone, Debug)]
pub struct AttachedSolverResult {
    pub arm_name: &'static str,
    pub k_folded: usize,
    pub trials: u64,
    pub raw_relations: u64,
    pub distinct_equations: usize,
    pub indep_relations: usize,
    pub rank_atoms: usize,
    pub rank_homog: usize,
    pub identifiable_atoms: usize,
    pub recovered_scalar: u64,
    pub verified_target_on_curve: bool,
    pub verified_all_folded_atom_logs: bool,
    pub ops: OpMetrics,
    pub charged_fp_muls_per_indep_rel: f64,
    pub raw_muls_per_indep_rel: f64,
}

#[derive(Clone, Debug)]
pub struct PollardRhoResult {
    pub steps: u64,
    pub restarts: u64,
    pub two_cycle_bounces: u64,
    pub recovered_scalar: u64,
    pub verified_target_on_curve: bool,
    pub ops: OpMetrics,
}

#[derive(Clone, Debug)]
pub struct PlantedPositiveControlResult {
    pub b_atoms: usize,
    pub planted_rows: usize,
    pub rank: usize,
    pub nullity: usize,
    pub identifiable_atoms: usize,
    pub passed: bool,
}

/// Computes exact ground-truth discrete logs `z_i = log_G(A_i) in [0..r-1]` for diagnostic
/// verification ONLY (never passed into blind solver arms!).
pub fn compute_ground_truth_folded_logs(
    cover: &BiellipticCoverG2,
    fb: &AtomFactorBase,
) -> Vec<u64> {
    let r = cover.r;
    let mut table = std::collections::HashMap::with_capacity(r as usize);
    let mut cur: EcPoint = None;
    let mut m = OpMetrics::default();
    for scalar in 0..r {
        if let Some(pt) = cur {
            table.insert(pt, scalar);
        }
        cur = cover.e2.ec_add(cur, Some(cover.gen_e2), &mut m);
    }
    fb.folded_e2_atoms
        .iter()
        .map(|pt| *table.get(pt).expect("A_i must lie in <G>"))
        .collect()
}

/// Arm (a): `unfolded_naive_prym_witness` — Naive anti-invariant Prym kernel witness search
/// (`W = (1 - iota_1^*)(D_0) in ker(phi_{1*}) subset Jac(C)(F_p)`) over `|B| = 2k` unfolded
/// lift atoms `F_C` WITHOUT target attachment or orbit folding.
pub fn run_unfolded_naive_prym_witness(
    cover: &BiellipticCoverG2,
    fb: &AtomFactorBase,
    true_folded_logs: &[u64],
    attempts: u64,
    checkpoint_targets: &[u64],
    cubic_pencil_attempts: u64,
    seed: u64,
) -> UnfoldedNaiveResult {
    let fp = &cover.fp;
    let r = cover.r;
    let fr = Fp::new_mod_only(r);
    let b_atoms = fb.b_atoms;
    let k_folded = fb.k_folded;
    let mut ops = fb.build_ops;
    let mut rng = Rng64::new(seed);

    // Precompute anti-invariant balanced degree-2 Mumford generators `(X^2 - x^2, (y / x) X)`
    // for each of the `|B| = 2k` unfolded lift atoms `P_c = (x_c, y_c)`:
    let mut atom_prym_divs: Vec<(u64, u64)> = Vec::with_capacity(b_atoms);
    for &(x, y) in &fb.unfolded_atoms {
        let div = BalancedDiv2::from_anti_invariant_point(fp, x, y, &mut ops);
        let s = fp.neg(div.b0, &mut ops);
        atom_prym_divs.push((s, div.c1));
    }

    let mut distinct_set: HashSet<Vec<u64>> = HashSet::new();
    let mut rref = IncrementalModRank::new(b_atoms, r);
    let mut accepted = 0u64;
    let mut parity_violations = 0u64;
    let mut log_violations = 0u64;
    let mut checkpoints = Vec::with_capacity(checkpoint_targets.len());
    let mut next_cp_idx = 0usize;

    for att in 1..=attempts {
        let c1 = rng.next_usize(b_atoms);
        let c2 = rng.next_usize(b_atoms);
        let c3 = rng.next_usize(b_atoms);
        let s1_pos = (rng.next_u64() & 1) == 0;
        let s2_pos = (rng.next_u64() & 1) == 0;
        let s3_pos = (rng.next_u64() & 1) == 0;

        let mk_div = |col: usize, pos: bool, m: &mut OpMetrics| -> AntiInvPrymDiv {
            let (s, k_slope) = atom_prym_divs[col];
            let k_signed = if pos {
                k_slope
            } else {
                fp.neg(k_slope, m)
            };
            AntiInvPrymDiv::Finite(s, k_signed)
        };

        let w1 = mk_div(c1, s1_pos, &mut ops);
        let w2 = mk_div(c2, s2_pos, &mut ops);
        let w3 = mk_div(c3, s3_pos, &mut ops);

        let w12 = compose_anti_invariant_prym(cover, w1, w2, &mut ops);
        let d_red = compose_anti_invariant_prym(cover, w12, w3, &mut ops);

        if let AntiInvPrymDiv::Finite(s_out, k_out) = d_red {
            if let Some(&orbit_out) = fb.x_sq_to_orbit.get(&s_out) {
                let (x_pos, y_pos) = fb.unfolded_atoms[2 * orbit_out];
                let y_at_xpos = fp.mul(k_out, x_pos, &mut ops);
                debug_assert!(y_at_xpos == y_pos || y_at_xpos == fp.neg(y_pos, &mut ops));

                let mut coeff = vec![0i64; b_atoms];
                for &(col, pos) in &[(c1, s1_pos), (c2, s2_pos), (c3, s3_pos)] {
                    let sgn = if pos { 1i64 } else { -1i64 };
                    let pair_i = col / 2;
                    if (col & 1) == 0 {
                        // (1 - iota_1^*)(P_i^+) = [P_i^+] - [P_i^-]
                        coeff[2 * pair_i] += sgn;
                        coeff[2 * pair_i + 1] -= sgn;
                    } else {
                        // (1 - iota_1^*)(P_i^-) = [P_i^-] - [P_i^+]
                        coeff[2 * pair_i] -= sgn;
                        coeff[2 * pair_i + 1] += sgn;
                    }
                }
                // Subtract D_red = +([P_out^+] - [P_out^-]) if y_at_xpos == y_pos, else opposite:
                if y_at_xpos == y_pos {
                    coeff[2 * orbit_out] -= 1;
                    coeff[2 * orbit_out + 1] += 1;
                } else {
                    coeff[2 * orbit_out] += 1;
                    coeff[2 * orbit_out + 1] -= 1;
                }

                let row: Vec<u64> = coeff.iter().map(|&c| fr.norm(c as i128)).collect();
                if let Some(canon_row) = canonicalize_row_mod_r(&row, r) {
                    accepted += 1;
                    // Algebraic parity check: row[2i] + row[2i+1] == 0 (mod r) for all i = 0..k-1
                    for i in 0..k_folded {
                        if !(row[2 * i] + row[2 * i + 1]).is_multiple_of(r) {
                            parity_violations += 1;
                        }
                    }
                    // Ground-truth discrete-log check on E_2: sum_i (row[2i] - row[2i+1]) * z_i == 0 (mod r)
                    let mut dot: u128 = 0;
                    for (i, &zi) in true_folded_logs.iter().enumerate() {
                        let diff = if row[2 * i] >= row[2 * i + 1] {
                            row[2 * i] - row[2 * i + 1]
                        } else {
                            r - (row[2 * i + 1] - row[2 * i])
                        };
                        dot = (dot + diff as u128 * zi as u128) % (r as u128);
                    }
                    if dot != 0 {
                        log_violations += 1;
                    }

                    if distinct_set.insert(canon_row.clone()) {
                        rref.insert(&canon_row);
                    }
                }
            }
        }

        while next_cp_idx < checkpoint_targets.len() && att == checkpoint_targets[next_cp_idx] {
            let distinct = distinct_set.len();
            let dup = if distinct > 0 {
                accepted as f64 / distinct as f64
            } else {
                0.0
            };
            checkpoints.push(NaiveScalingCheckpoint {
                attempts: att,
                accepted_witnesses: accepted,
                distinct_equations: distinct,
                duplication_ratio: dup,
                rank: rref.rank,
                rank_over_b: rref.rank as f64 / b_atoms as f64,
                nullity: rref.nullity(),
                identifiable_atoms: rref.identifiable_atoms_count(b_atoms, None),
            });
            next_cp_idx += 1;
        }
    }

    // Auxiliary static 2-orbit odd-cubic `V(X) = v_3 X^3 + v_1 X` pencil census:
    let (cp_acc, cp_dist, cp_rank) =
        run_odd_cubic_pencil_census(cover, fb, cubic_pencil_attempts, seed ^ 0xA5A5_5A5A_F0F0_0F0F);
    let cp_dup = if cp_dist > 0 {
        cp_acc as f64 / cp_dist as f64
    } else {
        0.0
    };

    let distinct = distinct_set.len();
    let duplication_ratio = if distinct > 0 {
        accepted as f64 / distinct as f64
    } else {
        0.0
    };
    UnfoldedNaiveResult {
        attempts,
        accepted_witnesses: accepted,
        distinct_equations: distinct,
        duplication_ratio,
        rank_max: rref.rank,
        b_atoms,
        rank_over_b: rref.rank as f64 / b_atoms as f64,
        nullity: rref.nullity(),
        identifiable_atoms: rref.identifiable_atoms_count(b_atoms, None),
        parity_violations,
        log_consistency_violations: log_violations,
        ops,
        checkpoints,
        cubic_pencil_attempts,
        cubic_pencil_accepted: cp_acc,
        cubic_pencil_distinct: cp_dist,
        cubic_pencil_duplication_ratio: cp_dup,
        cubic_pencil_rank: cp_rank,
    }
}

/// Static `2`-orbit odd-cubic `V(X) = v_3 X^3 + v_1 X` Prym pencil census (`div(Y - V(X)) in ker(phi_1)`):
/// anchors `V(X)` at one random `F_C` atom `(x_1, +-y_1)` with random cubic slope `v_3 in F_p`
/// and tests whether the residual quadratic in `U = X^2` splits over `F_C`.
fn run_odd_cubic_pencil_census(
    cover: &BiellipticCoverG2,
    fb: &AtomFactorBase,
    attempts: u64,
    seed: u64,
) -> (u64, usize, usize) {
    let fp = &cover.fp;
    let r = cover.r;
    let fr = Fp::new_mod_only(r);
    let b_atoms = fb.b_atoms;
    let mut m = OpMetrics::default();
    let mut rng = Rng64::new(seed);

    let inv_x_table: Vec<u64> = fb
        .unfolded_atoms
        .iter()
        .map(|&(x, _)| fp.inv(x, &mut m).unwrap())
        .collect();

    let mut accepted = 0u64;
    let mut distinct_set: HashSet<Vec<u64>> = HashSet::new();
    let mut rref = IncrementalModRank::new(b_atoms, r);

    for _ in 0..attempts {
        let c1 = rng.next_usize(b_atoms);
        let y_flip = (rng.next_u64() & 1) == 1;
        let (x1, y1_base) = fb.unfolded_atoms[c1];
        let y1 = if y_flip {
            fp.neg(y1_base, &mut m)
        } else {
            y1_base
        };
        let v3 = rng.next_u64() % fp.p;
        let x1_sq = fp.sqr(x1, &mut m);
        let x1_cub = fp.mul(x1_sq, x1, &mut m);
        let v1 = fp.mul(fp.sub(y1, fp.mul(v3, x1_cub, &mut m), &mut m), inv_x_table[c1], &mut m);

        // F_3(U) - U (v_3 U + v_1)^2 = (a_6 - v_3^2) U^3 + (a_4 - 2 v_3 v_1) U^2 + (a_2 - v_1^2) U + a_0
        // Divide by (U - x_1^2): q_2 U^2 + q_1 U + q_0 = 0
        let q2 = fp.sub(cover.a6, fp.sqr(v3, &mut m), &mut m);
        if q2 == 0 {
            continue;
        }
        let c_u2 = fp.sub(
            cover.a4,
            fp.mul(fp.add(v3, v3, &mut m), v1, &mut m),
            &mut m,
        );
        let q1 = fp.add(c_u2, fp.mul(q2, x1_sq, &mut m), &mut m);
        let inv_x1_sq = fp.sqr(inv_x_table[c1], &mut m);
        let q0 = fp.neg(fp.mul(cover.a0, inv_x1_sq, &mut m), &mut m);

        let four_q2_q0 = fp.mul(fp.mul(4, q2, &mut m), q0, &mut m);
        let disc = fp.sub(fp.sqr(q1, &mut m), four_q2_q0, &mut m);
        if disc == 0 {
            continue;
        }
        let Some(sq) = fp.sqrt_if_qr(disc, &mut m) else {
            continue;
        };
        let Some(inv_2q2) = fp.inv(fp.add(q2, q2, &mut m), &mut m) else {
            continue;
        };
        let u_a = fp.mul(fp.sub(sq, q1, &mut m), inv_2q2, &mut m);
        let u_b = fp.mul(fp.sub(fp.neg(q1, &mut m), sq, &mut m), inv_2q2, &mut m);
        let (Some(&orb_a), Some(&orb_b)) = (fb.x_sq_to_orbit.get(&u_a), fb.x_sq_to_orbit.get(&u_b))
        else {
            continue;
        };

        let mut coeff = vec![0i64; b_atoms];
        // Evaluating Y = V(X) = v_3 X^3 + v_1 X at +x_orb determines whether (+x_orb, +y_orb) or (+x_orb, -y_orb) lies on Y - V(X) = 0:
        for orb in [c1 / 2, orb_a, orb_b] {
            let (xo, yo) = fb.unfolded_atoms[2 * orb];
            let xo2 = fp.sqr(xo, &mut m);
            let vo = fp.mul(xo, fp.add(fp.mul(v3, xo2, &mut m), v1, &mut m), &mut m);
            if vo == yo {
                coeff[2 * orb] += 1;
                coeff[2 * orb + 1] -= 1;
            } else {
                coeff[2 * orb] -= 1;
                coeff[2 * orb + 1] += 1;
            }
        }
        let row: Vec<u64> = coeff.iter().map(|&c| fr.norm(c as i128)).collect();
        if let Some(canon) = canonicalize_row_mod_r(&row, r) {
            accepted += 1;
            if distinct_set.insert(canon.clone()) {
                rref.insert(&canon);
            }
        }
    }
    (accepted, distinct_set.len(), rref.rank)
}

/// Ergodic `0`-unknown `E_1(F_p)` coset-shift stepper producing fresh `phi_1^*(S_1)`
/// (and odd-coset `phi_1^*(S_1) + D_odd` when `2 | #E_1`) balanced degree-2 Mumford shifts
/// uniformly across ALL of `E_1(F_p)` (never trapped in a small static subset of `E_1`).
struct E1CosetShiftWalk {
    cur_s1: EcPoint,
    jumps: [(u64, u64); 8],
    odd_pool: Vec<BalancedDiv2>,
    odd_cursor: usize,
    rng: Rng64,
}

impl E1CosetShiftWalk {
    fn new(cover: &BiellipticCoverG2, seed: u64, m: &mut OpMetrics) -> Self {
        let fp = &cover.fp;
        let mut rng = Rng64::new(seed);
        // Find deterministic seed points on `E_1(F_p)` for the 8-branch ergodic walk:
        let mut seed_pts = Vec::with_capacity(16);
        for u1 in 1..fp.p {
            let rhs = cover.e1.eval_rhs(u1, m);
            if rhs == 0 {
                continue;
            }
            if let Some(v1) = fp.sqrt_if_qr(rhs, m) {
                seed_pts.push((u1, v1));
                if seed_pts.len() >= 16 {
                    break;
                }
            }
        }
        assert!(!seed_pts.is_empty(), "E_1(F_p) must have affine points");
        let mut jumps = [seed_pts[0]; 8];
        for (idx, slot) in jumps.iter_mut().enumerate() {
            let mut acc: EcPoint = Some(seed_pts[idx % seed_pts.len()]);
            let mult = (rng.next_u64() % 19) + 3;
            acc = cover.e1.ec_mul(mult, acc, m);
            *slot = acc.unwrap_or(seed_pts[(idx + 1) % seed_pts.len()]);
        }

        let mut odd_pool = Vec::new();
        if let Some((x_w, y_0)) = cover.odd_coset_witness {
            let d_odd = BalancedDiv2::from_odd_coset_witness(fp, x_w, y_0, m);
            let mut cur: EcPoint = Some(jumps[0]);
            for step in 0..48 {
                cur = cover.e1.ec_add(cur, Some(jumps[step % 8]), m);
                if let Some(pt) = cur {
                    let (s1, y1) = cover.phi1_pullback_params(pt, m);
                    if s1 != 0 && y1 != 0 {
                        let ev = BalancedDiv2::from_phi1_pullback(fp, s1, y1, m);
                        if let Some(od) = cantor_compose_reduce_poly(cover, &ev, &d_odd, m) {
                            odd_pool.push(od);
                        }
                    }
                }
            }
        }

        Self {
            cur_s1: Some(seed_pts[0]),
            jumps,
            odd_pool,
            odd_cursor: 0,
            rng,
        }
    }

    #[inline]
    fn next_batch(&mut self, cover: &BiellipticCoverG2, batch_len: usize, out: &mut Vec<BalancedDiv2>, m: &mut OpMetrics) {
        out.clear();
        let fp = &cover.fp;
        while out.len() < batch_len {
            let j = self.rng.next_usize(8);
            self.cur_s1 = cover.e1.ec_add(self.cur_s1, Some(self.jumps[j]), m);
            if self.cur_s1.is_none() {
                self.cur_s1 = Some(self.jumps[0]);
            }
            if let Some(pt) = self.cur_s1 {
                let (s1, y1) = cover.phi1_pullback_params(pt, m);
                if s1 != 0 && y1 != 0 {
                    out.push(BalancedDiv2::from_phi1_pullback(fp, s1, y1, m));
                    if !self.odd_pool.is_empty() && (out.len() & 3) == 0 && out.len() < batch_len {
                        out.push(self.odd_pool[self.odd_cursor % self.odd_pool.len()]);
                        self.odd_cursor = self.odd_cursor.wrapping_add(1);
                    }
                }
            }
        }
    }
}

/// Exposes `E1CosetShiftWalk` sample shifts for projective-vs-polynomial Cantor unit cross-checks.
pub fn test_shifts_helper(cover: &BiellipticCoverG2, target_count: usize) -> Vec<BalancedDiv2> {
    let mut m = OpMetrics::default();
    let mut sw = E1CosetShiftWalk::new(cover, 20261221777, &mut m);
    let mut out = Vec::with_capacity(target_count);
    sw.next_batch(cover, target_count, &mut out, &mut m);
    out
}

/// Deterministic blind target random-walk stepper producing `R_j = [a_j] G + [b_j] Q in <G>`.
struct BlindLinearWalk {
    r: u64,
    g_pt: (u64, u64),
    q_pt: (u64, u64),
    cur_pt: EcPoint,
    cur_a: u64,
    cur_b: u64,
    jump_pts: [(u64, u64); 8],
    jump_a: [u64; 8],
    jump_b: [u64; 8],
    rng: Rng64,
}

impl BlindLinearWalk {
    fn new(
        e2: &crate::curves::ShortWeierstrassCurve,
        r: u64,
        g_pt: (u64, u64),
        q_pt: (u64, u64),
        seed: u64,
        m: &mut OpMetrics,
    ) -> Self {
        let mut rng = Rng64::new(seed);
        let mut jump_pts = [g_pt; 8];
        let mut jump_a = [0u64; 8];
        let mut jump_b = [0u64; 8];
        for idx in 0..8 {
            loop {
                let a = (rng.next_u64() % (r - 1)) + 1;
                let b = (rng.next_u64() % (r - 1)) + 1;
                let ag = e2.ec_mul(a, Some(g_pt), m);
                let bq = e2.ec_mul(b, Some(q_pt), m);
                if let Some(pt) = e2.ec_add(ag, bq, m) {
                    jump_pts[idx] = pt;
                    jump_a[idx] = a;
                    jump_b[idx] = b;
                    break;
                }
            }
        }
        let a0 = (rng.next_u64() % (r - 1)) + 1;
        let b0 = (rng.next_u64() % (r - 1)) + 1;
        let init_ag = e2.ec_mul(a0, Some(g_pt), m);
        let init_bq = e2.ec_mul(b0, Some(q_pt), m);
        let cur_pt = e2.ec_add(init_ag, init_bq, m);
        Self {
            r,
            g_pt,
            q_pt,
            cur_pt,
            cur_a: a0,
            cur_b: b0,
            jump_pts,
            jump_a,
            jump_b,
            rng,
        }
    }

    #[inline]
    fn next_target(
        &mut self,
        e2: &crate::curves::ShortWeierstrassCurve,
        m: &mut OpMetrics,
    ) -> ((u64, u64), u64, u64) {
        loop {
            let j = self.rng.next_usize(8);
            self.cur_pt = e2.ec_add(self.cur_pt, Some(self.jump_pts[j]), m);
            self.cur_a = (self.cur_a + self.jump_a[j]) % self.r;
            self.cur_b = (self.cur_b + self.jump_b[j]) % self.r;
            if self.cur_pt.is_none() {
                self.cur_pt = Some(self.g_pt);
                self.cur_a = (self.cur_a + 1) % self.r;
                let _ = self.q_pt;
            }
            if let Some(pt) = self.cur_pt {
                if self.cur_b != 0 {
                    return (pt, self.cur_a, self.cur_b);
                }
            }
        }
    }
}

/// Arm (b): `symmetry_broken_attached_prym` — Blind target-`Q` attached Prym balanced Mumford
/// decomposition (`D_shift + phi_2^*([a_j]G + [b_j]Q)` reduced in `Jac(C)(F_p)`) over the canonical
/// `V_4`/`iota_1`-folded atom basis (`k = |B|/2` columns + `(G, Q)`).
pub fn run_symmetry_broken_attached_prym(
    cover: &BiellipticCoverG2,
    fb: &AtomFactorBase,
    g_pt: (u64, u64),
    q_pt: (u64, u64),
    walk_seed: u64,
) -> AttachedSolverResult {
    assert!(cover.e2.is_on_curve(Some(g_pt)));
    assert!(cover.e2.is_on_curve(Some(q_pt)));

    let fp = &cover.fp;
    let r = cover.r;
    let fr = Fp::new_mod_only(r);
    let k = fb.k_folded;
    let ncols = k + 2;
    let col_g = k;
    let col_q = k + 1;

    let mut ops = cover.setup_ops;
    ops.merge(&fb.build_ops);

    let mut shift_walk = E1CosetShiftWalk::new(cover, walk_seed ^ 0x1357_9BDF_2468_ACE0, &mut ops);
    let mut shifts: Vec<BalancedDiv2> = Vec::with_capacity(32);
    let mut walk = BlindLinearWalk::new(&cover.e2, r, g_pt, q_pt, walk_seed, &mut ops);
    let mut rref = IncrementalModRank::new(ncols, r);
    let mut distinct_set: HashSet<Vec<u64>> = HashSet::new();

    let mut trials = 0u64;
    let mut raw_relations = 0u64;
    let mut qr_quads: Vec<(ProjReducedQuad, u64, u64)> = Vec::with_capacity(32);
    let mut two_u2_buf: Vec<u64> = Vec::with_capacity(32);
    let mut inv_two_u2_buf: Vec<u64> = Vec::with_capacity(32);

    let (x_rec, atom_logs) = loop {
        let (r_pt, a_j, b_j) = walk.next_target(&cover.e2, &mut ops);
        let Some((s2, k3)) = cover.phi2_pullback_params(r_pt, &mut ops) else {
            continue;
        };
        let k3_sq = fp.sqr(k3, &mut ops);
        shift_walk.next_batch(cover, 32, &mut shifts, &mut ops);

        qr_quads.clear();
        two_u2_buf.clear();

        for shift in &shifts {
            let Some(quad) =
                reduce_shift_plus_pullback_proj(cover, shift, s2, k3, k3_sq, &mut ops)
            else {
                continue;
            };
            trials += 1;
            let four_u2 = fp.add(
                fp.add(quad.u2, quad.u2, &mut ops),
                fp.add(quad.u2, quad.u2, &mut ops),
                &mut ops,
            );
            let disc = fp.sub(
                fp.sqr(quad.u1, &mut ops),
                fp.mul(four_u2, quad.u0, &mut ops),
                &mut ops,
            );
            if disc == 0 {
                continue;
            }
            let Some(sq) = fp.sqrt_if_qr(disc, &mut ops) else {
                continue;
            };
            let two_u2 = fp.add(quad.u2, quad.u2, &mut ops);
            qr_quads.push((quad, sq, two_u2));
            two_u2_buf.push(two_u2);
        }

        if qr_quads.is_empty() {
            continue;
        }
        fp.batch_inv(&two_u2_buf, &mut inv_two_u2_buf, &mut ops);

        let mut solved = None;
        for (idx, &(quad, sq, _)) in qr_quads.iter().enumerate() {
            let inv_2u2 = inv_two_u2_buf[idx];
            let xa = fp.mul(fp.sub(sq, quad.u1, &mut ops), inv_2u2, &mut ops);
            let xb = fp.mul(
                fp.sub(fp.neg(quad.u1, &mut ops), sq, &mut ops),
                inv_2u2,
                &mut ops,
            );
            if xa == xb {
                continue;
            }
            let (Some(&ea), Some(&eb)) = (fb.x_cover_map.get(&xa), fb.x_cover_map.get(&xb)) else {
                continue;
            };
            let inv_denom = fp.inv(quad.denom, &mut ops).unwrap();
            let ya = quad.eval_minus_v(fp, inv_denom, xa, &mut ops);
            let yb = quad.eval_minus_v(fp, inv_denom, xb, &mut ops);

            let mut row = vec![0u64; ncols];
            for (yr, ent) in [(ya, ea), (yb, eb)] {
                let y_match: i128 = if yr == ent.y_pos { 1 } else { -1 };
                let sgn = fr.norm(y_match * (ent.sign_at_ypos as i128));
                row[ent.folded_col] = (row[ent.folded_col] + sgn) % r;
            }
            row[col_g] = fr.norm(-2 * (a_j as i128));
            row[col_q] = fr.norm(-2 * (b_j as i128));

            raw_relations += 1;
            if let Some(canon) = canonicalize_row_mod_r(&row, r) {
                if distinct_set.insert(canon) {
                    rref.insert(&row);
                    assert!(
                        rref.rank <= k + 1,
                        "Inconsistent Prym relation pushed rank to {} > {} at p={} (family={})",
                        rref.rank,
                        k + 1,
                        fp.p,
                        cover.family.as_str()
                    );
                    if rref.atom_pivot_count(k) == k {
                        if let Some(sol) = rref.try_extract_attached_solution(k) {
                            solved = Some(sol);
                            break;
                        }
                    }
                }
            }
        }
        if let Some(sol) = solved {
            break sol;
        }
        assert!(
            trials <= 500_000 || fp.p > 1009,
            "Prym trials exceeded 500k at p={} family={} (rank={}, atom_pivots={}/{}, raw_rels={})",
            fp.p,
            cover.family.as_str(),
            rref.rank,
            rref.atom_pivot_count(k),
            k,
            raw_relations
        );
    };

    // On-curve blind verification of `[x_rec] G == Q` and all `k` folded atom logs `[z_i] G == A_i`:
    let mut verify_ops = OpMetrics::default();
    let verified_target = cover.e2.ec_mul(x_rec, Some(g_pt), &mut verify_ops) == Some(q_pt);
    let verified_atoms = atom_logs.iter().enumerate().all(|(i, &zi)| {
        cover.e2.ec_mul(zi, Some(g_pt), &mut verify_ops) == Some(fb.folded_e2_atoms[i])
    });

    let indep = rref.rank;
    AttachedSolverResult {
        arm_name: "symmetry_broken_attached_prym",
        k_folded: k,
        trials,
        raw_relations,
        distinct_equations: distinct_set.len(),
        indep_relations: indep,
        rank_atoms: rref.atom_pivot_count(k),
        rank_homog: rref.rank,
        identifiable_atoms: rref.identifiable_atoms_count(k, Some(col_g)),
        recovered_scalar: x_rec,
        verified_target_on_curve: verified_target,
        verified_all_folded_atom_logs: verified_atoms,
        ops,
        charged_fp_muls_per_indep_rel: ops.charged_fp_muls() as f64 / indep as f64,
        raw_muls_per_indep_rel: ops.raw_muls() as f64 / indep as f64,
    }
}

/// Arm (c): `native_s3_pure_ic` — Matched native genus-1 Semaev `S_3` Pure-IC directly on `E_2(F_p)`
/// over the exact same folded image factor base `phi_2(F_C) = {A_0, ..., A_{k-1}}` (`k = |B|/2`),
/// exact same blind `(G, Q)` challenges, Montgomery batch-inverted secants, and identical RREF stopping rule.
pub fn run_native_s3_pure_ic(
    cover: &BiellipticCoverG2,
    fb: &AtomFactorBase,
    g_pt: (u64, u64),
    q_pt: (u64, u64),
    walk_seed: u64,
) -> AttachedSolverResult {
    assert!(cover.e2.is_on_curve(Some(g_pt)));
    assert!(cover.e2.is_on_curve(Some(q_pt)));

    let fp = &cover.fp;
    let r = cover.r;
    let fr = Fp::new_mod_only(r);
    let k = fb.k_folded;
    let ncols = k + 2;
    let col_g = k;
    let col_q = k + 1;

    // Charge only native E_2 factor-base validation (`k` points on E_2), not genus-2 cover setup:
    let mut ops = OpMetrics::default();
    for &(ax, ay) in &fb.folded_e2_atoms {
        let _ = cover.e2.eval_rhs(ax, &mut ops);
        let _ = fp.sqr(ay, &mut ops);
    }

    let mut walk = BlindLinearWalk::new(&cover.e2, r, g_pt, q_pt, walk_seed, &mut ops);
    let mut rref = IncrementalModRank::new(ncols, r);
    let mut distinct_set: HashSet<Vec<u64>> = HashSet::new();

    let mut trials = 0u64;
    let mut raw_relations = 0u64;
    let mut dx_buf = vec![0u64; k];
    let mut inv_dx_buf = Vec::with_capacity(k);

    let (x_rec, atom_logs) = loop {
        let ((xr, yr), a_j, b_j) = walk.next_target(&cover.e2, &mut ops);

        for (i1, &(x1, _)) in fb.folded_e2_atoms.iter().enumerate() {
            dx_buf[i1] = fp.sub(x1, xr, &mut ops);
        }
        fp.batch_inv(&dx_buf, &mut inv_dx_buf, &mut ops);

        let mut solved = None;
        for (i1, &(x1, y1)) in fb.folded_e2_atoms.iter().enumerate() {
            let inv_dx = inv_dx_buf[i1];
            if inv_dx == 0 {
                continue;
            }
            let sum_x = fp.add(xr, x1, &mut ops);
            let neg_y1 = fp.neg(y1, &mut ops);

            // Evaluate both branches of Semaev `S_3(x_1, X_2, x_R) = 0`:
            // Branch +1: R_j + A_{i_1} = (x_3, y_3)
            // Branch -1: R_j - A_{i_1} = (x'_3, y'_3)
            for (s1_sign, y1_branch) in [(1i128, y1), (-1i128, neg_y1)] {
                trials += 1;
                let dy = fp.sub(y1_branch, yr, &mut ops);
                let lam = fp.mul(dy, inv_dx, &mut ops);
                let x3 = fp.sub(fp.sqr(lam, &mut ops), sum_x, &mut ops);
                if let Some(&(i2, y2_can)) = fb.e2_x_map.get(&x3) {
                    let y3 = fp.sub(fp.mul(lam, fp.sub(xr, x3, &mut ops), &mut ops), yr, &mut ops);
                    let s2_sign: i128 = if y3 == y2_can { 1 } else { -1 };
                    // R_j + s1_sign * A_{i_1} = s2_sign * A_{i_2}
                    // => s1_sign * z_{i_1} - s2_sign * z_{i_2} + a_j * 1 + b_j * x_secret === 0 (mod r)
                    let mut row = vec![0u64; ncols];
                    row[i1] = (row[i1] + fr.norm(s1_sign)) % r;
                    row[i2] = (row[i2] + fr.norm(-s2_sign)) % r;
                    row[col_g] = a_j % r;
                    row[col_q] = b_j % r;

                    raw_relations += 1;
                    if let Some(canon) = canonicalize_row_mod_r(&row, r) {
                        if distinct_set.insert(canon) {
                            rref.insert(&row);
                            assert!(
                                rref.rank <= k + 1,
                                "Inconsistent S3 relation pushed rank to {} > {} at p={}",
                                rref.rank,
                                k + 1,
                                fp.p
                            );
                            if rref.atom_pivot_count(k) == k {
                                if let Some(sol) = rref.try_extract_attached_solution(k) {
                                    solved = Some(sol);
                                    break;
                                }
                            }
                        }
                    }
                }
            }
            if solved.is_some() {
                break;
            }
        }
        if let Some(sol) = solved {
            break sol;
        }
    };

    let mut verify_ops = OpMetrics::default();
    let verified_target = cover.e2.ec_mul(x_rec, Some(g_pt), &mut verify_ops) == Some(q_pt);
    let verified_atoms = atom_logs.iter().enumerate().all(|(i, &zi)| {
        cover.e2.ec_mul(zi, Some(g_pt), &mut verify_ops) == Some(fb.folded_e2_atoms[i])
    });

    let indep = rref.rank;
    AttachedSolverResult {
        arm_name: "native_s3_pure_ic",
        k_folded: k,
        trials,
        raw_relations,
        distinct_equations: distinct_set.len(),
        indep_relations: indep,
        rank_atoms: rref.atom_pivot_count(k),
        rank_homog: rref.rank,
        identifiable_atoms: rref.identifiable_atoms_count(k, Some(col_g)),
        recovered_scalar: x_rec,
        verified_target_on_curve: verified_target,
        verified_all_folded_atom_logs: verified_atoms,
        ops,
        charged_fp_muls_per_indep_rel: ops.charged_fp_muls() as f64 / indep as f64,
        raw_muls_per_indep_rel: ops.raw_muls() as f64 / indep as f64,
    }
}

/// Arm (d): `cyclefree_pollard_rho` — Stateless cycle-free 16-branch distinct-abscissa linear step
/// + doubling-escape Pollard `rho` on `(E_2, G, Q)` using Brent's cycle finder (`0` 2-cycles).
pub fn run_cyclefree_pollard_rho(
    cover: &BiellipticCoverG2,
    g_pt: (u64, u64),
    q_pt: (u64, u64),
    seed: u64,
) -> PollardRhoResult {
    let e2 = &cover.e2;
    let r = cover.r;
    let fr = Fp::new_mod_only(r);
    let mut ops = OpMetrics::default();
    let mut rng = Rng64::new(seed);

    // Build 16 step multipliers `M_b = [u_b] G + [v_b] Q` with 16 pairwise distinct x-coordinates
    // so `M_a + M_b != O_{E_2}` for ALL `a, b in 0..15` (eliminating all additive 2-cycles!).
    let mut step_pts = [(0u64, 0u64); 16];
    let mut step_u = [0u64; 16];
    let mut step_v = [0u64; 16];
    let mut used_x = Vec::with_capacity(16);
    let mut idx = 0usize;
    while idx < 16 {
        let u = (rng.next_u64() % (r - 1)) + 1;
        let v = (rng.next_u64() % (r - 1)) + 1;
        let ug = e2.ec_mul(u, Some(g_pt), &mut ops);
        let vq = e2.ec_mul(v, Some(q_pt), &mut ops);
        if let Some(pt) = e2.ec_add(ug, vq, &mut ops) {
            if !used_x.contains(&pt.0) {
                used_x.push(pt.0);
                step_pts[idx] = pt;
                step_u[idx] = u;
                step_v[idx] = v;
                idx += 1;
            }
        }
    }

    // Pure stateless transition `F(X, a, b)` with doubling branch (`x % 17 == 16`)
    // and stateless 2-step lookahead doubling-escape if `F_raw(F_raw(X)) == X`:
    let raw_step = |pt: EcPoint, a: u64, b: u64, m: &mut OpMetrics| -> (EcPoint, u64, u64) {
        let Some((x, _)) = pt else {
            return (Some(g_pt), (a + 1) % r, b);
        };
        let bucket = (x % 17) as usize;
        if bucket == 16 {
            (e2.ec_double(pt, m), (2 * a) % r, (2 * b) % r)
        } else {
            (
                e2.ec_add(pt, Some(step_pts[bucket]), m),
                (a + step_u[bucket]) % r,
                (b + step_v[bucket]) % r,
            )
        }
    };

    let stateless_step = |pt: EcPoint, a: u64, b: u64, m: &mut OpMetrics| -> (EcPoint, u64, u64) {
        let (n1, a1, b1) = raw_step(pt, a, b, m);
        if n1 == pt {
            return (e2.ec_double(n1, m), (2 * a1) % r, (2 * b1) % r);
        }
        // Check only the rare `add -> double` or `double -> add` 2-cycle candidate when one side is bucket 16:
        let b_cur = pt.map(|(x, _)| (x % 17) as usize).unwrap_or(0);
        let b_nxt = n1.map(|(x, _)| (x % 17) as usize).unwrap_or(0);
        if b_cur == 16 || b_nxt == 16 {
            let mut scratch = OpMetrics::default();
            let (n2, _, _) = raw_step(n1, a1, b1, &mut scratch);
            if n2 == pt {
                m.merge(&scratch);
                return (e2.ec_double(n1, m), (2 * a1) % r, (2 * b1) % r);
            }
        }
        (n1, a1, b1)
    };

    let mut total_steps = 0u64;
    let mut restarts = 0u64;
    let mut two_cycle_bounces = 0u64;

    let x_rec = loop {
        let a0 = (rng.next_u64() % (r - 1)) + 1;
        let b0 = (rng.next_u64() % (r - 1)) + 1;
        let start_pt = e2.ec_add(
            e2.ec_mul(a0, Some(g_pt), &mut ops),
            e2.ec_mul(b0, Some(q_pt), &mut ops),
            &mut ops,
        );

        let mut tortoise_pt = start_pt;
        let mut tortoise_a = a0;
        let mut tortoise_b = b0;

        let (mut hare_pt, mut hare_a, mut hare_b) =
            stateless_step(start_pt, a0, b0, &mut ops);
        total_steps += 1;

        let mut prev2_pt: EcPoint = start_pt;
        let mut prev1_pt: EcPoint = hare_pt;

        let mut power = 1u64;
        let mut lam = 1u64;

        while tortoise_pt != hare_pt {
            if power == lam {
                tortoise_pt = hare_pt;
                tortoise_a = hare_a;
                tortoise_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let (nh_pt, nh_a, nh_b) = stateless_step(hare_pt, hare_a, hare_b, &mut ops);
            total_steps += 1;
            lam += 1;
            if nh_pt == prev2_pt {
                two_cycle_bounces += 1;
            }
            prev2_pt = prev1_pt;
            prev1_pt = nh_pt;
            hare_pt = nh_pt;
            hare_a = nh_a;
            hare_b = nh_b;
            assert!(
                total_steps <= 500_000,
                "Rho steps exceeded 500k at p={} (restarts={})",
                e2.fp.p,
                restarts
            );
        }

        // Collision: [tortoise_a] G + [tortoise_b] Q == [hare_a] G + [hare_b] Q
        let db = if tortoise_b >= hare_b {
            tortoise_b - hare_b
        } else {
            r - (hare_b - tortoise_b)
        };
        if db == 0 {
            restarts += 1;
            continue;
        }
        let da = if hare_a >= tortoise_a {
            hare_a - tortoise_a
        } else {
            r - (tortoise_a - hare_a)
        };
        let mut m_inv = OpMetrics::default();
        let inv_db = fr.inv(db, &mut m_inv).unwrap();
        ops.merge(&m_inv);
        break (da as u128 * inv_db as u128 % (r as u128)) as u64;
    };

    let mut verify_ops = OpMetrics::default();
    let verified = e2.ec_mul(x_rec, Some(g_pt), &mut verify_ops) == Some(q_pt);

    PollardRhoResult {
        steps: total_steps,
        restarts,
        two_cycle_bounces,
        recovered_scalar: x_rec,
        verified_target_on_curve: verified,
        ops,
    }
}

/// Positive rank-full control: plants `3 * |B|` generic `4`-sparse homogeneous relations
/// orthogonal to a single random secret log vector `z in (Z/rZ)^{|B|}` WITHOUT involution-pair
/// anti-invariance, confirming `IncrementalModRank` reaches exact full homogeneous rank `|B| - 1`
/// (`nullity == 1`, `identifiable_atoms == |B|`).
pub fn run_planted_positive_rank_control(b_atoms: usize, r: u64, seed: u64) -> PlantedPositiveControlResult {
    let mut rng = Rng64::new(seed);
    let fr = Fp::new_mod_only(r);
    let mut z_secret = Vec::with_capacity(b_atoms);
    for _ in 0..b_atoms {
        z_secret.push((rng.next_u64() % (r - 1)) + 1);
    }
    let mut rref = IncrementalModRank::new(b_atoms, r);
    let planted_rows = 3 * b_atoms;
    let mut m = OpMetrics::default();

    for _ in 0..planted_rows {
        let mut row = vec![0u64; b_atoms];
        let c0 = rng.next_usize(b_atoms);
        let mut c1 = rng.next_usize(b_atoms);
        while c1 == c0 {
            c1 = rng.next_usize(b_atoms);
        }
        let mut c2 = rng.next_usize(b_atoms);
        while c2 == c0 || c2 == c1 {
            c2 = rng.next_usize(b_atoms);
        }
        let w1 = (rng.next_u64() % (r - 1)) + 1;
        let w2 = (rng.next_u64() % (r - 1)) + 1;
        let sum_12 = ((w1 as u128 * z_secret[c1] as u128 + w2 as u128 * z_secret[c2] as u128)
            % (r as u128)) as u64;
        let inv_z0 = fr.inv(z_secret[c0], &mut m).unwrap();
        let w0 = fr.norm(-(sum_12 as i128) * (inv_z0 as i128));
        row[c0] = w0;
        row[c1] = w1;
        row[c2] = w2;
        rref.insert(&row);
    }
    let id_atoms = rref.identifiable_atoms_count(b_atoms, None);
    let passed = rref.rank == b_atoms - 1 && rref.nullity() == 1 && id_atoms == b_atoms;
    PlantedPositiveControlResult {
        b_atoms,
        planted_rows,
        rank: rref.rank,
        nullity: rref.nullity(),
        identifiable_atoms: id_atoms,
        passed,
    }
}
