//! Panel 2 — Positive Control B:
//! Exact Recursive O(log n) Bulletproofs Inner-Product Argument (IPA) over E(F_p)
//! with recursive tree-rewinding witness recovery, and exact LFKN Multilinear Sumcheck over F_p.

use crate::ec::{add_mod, inv_mod, mul_mod, sub_mod, Curve, OpCounter, Point};
use crate::prng::SplitMix64;

#[derive(Clone, Debug)]
pub struct IpaRow {
    pub n_len: usize,
    pub rounds: usize,
    pub instances: usize,
    pub honest_accepted: usize,
    pub witness_elements: usize,
    pub proof_elements: usize,
    pub compression_ratio: f64,
    pub final_check_ec_mults: usize,
    pub rewind_instances: usize,
    pub rewind_recovered: usize,
}

#[derive(Clone, Debug)]
pub struct SumcheckRow {
    pub num_vars: usize,
    pub domain_size: usize,
    pub honest_total: usize,
    pub honest_accepted: usize,
    pub cheating_total: usize,
    pub cheating_accepted: usize,
    pub mean_prover_ops: f64,
    pub mean_verifier_round_ops: f64,
    pub asymmetry_ratio: f64,
    pub theory_two_pow_v_over_v: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub ipa_rows: Vec<IpaRow>,
    pub ipa_total_instances: usize,
    pub ipa_total_accepted: usize,
    pub ipa_rewind_total: usize,
    pub ipa_rewind_recovered: usize,
    pub sumcheck_prime: u64,
    pub sumcheck_rows: Vec<SumcheckRow>,
    pub sumcheck_honest_total: usize,
    pub sumcheck_honest_accepted: usize,
    pub sumcheck_cheating_total: usize,
    pub sumcheck_cheating_accepted: usize,
}

fn inner_product(a: &[u64], b: &[u64], n: u64) -> u64 {
    let mut acc = 0u64;
    for (&x, &y) in a.iter().zip(b.iter()) {
        acc = add_mod(acc, mul_mod(x, y, n), n);
    }
    acc
}

fn msm(curve: &Curve, scalars: &[u64], pts: &[Point], ops: &mut OpCounter) -> Point {
    let mut acc = Point::Inf;
    for (&s, &p) in scalars.iter().zip(pts.iter()) {
        let term = curve.scalar_mul_counted(s, p, ops);
        acc = curve.add_counted(acc, term, ops);
    }
    acc
}

struct IpaProof {
    l_pts: Vec<Point>,
    r_pts: Vec<Point>,
    challenges: Vec<u64>,
    a_final: u64,
    b_final: u64,
}

/// Exact recursive Bulletproofs IPA prover using:
/// a' = u^{-1} a_L + u a_R, b' = u b_L + u^{-1} b_R,
/// G' = u G_L + u^{-1} G_R, H' = u^{-1} H_L + u H_R,
/// P' = u^{-2} L + P + u^2 R.
fn ipa_prove(
    curve: &Curve,
    g_vec: &[Point],
    h_vec: &[Point],
    u_pt: Point,
    a_in: &[u64],
    b_in: &[u64],
    rng: &mut SplitMix64,
) -> IpaProof {
    let n = curve.n;
    let mut g = g_vec.to_vec();
    let mut h = h_vec.to_vec();
    let mut a = a_in.to_vec();
    let mut b = b_in.to_vec();

    let mut l_pts = Vec::new();
    let mut r_pts = Vec::new();
    let mut challenges = Vec::new();
    let mut ops = OpCounter::default();

    while a.len() > 1 {
        let half = a.len() / 2;
        let (a_l, a_r) = a.split_at(half);
        let (b_l, b_r) = b.split_at(half);
        let (g_l, g_r) = g.split_at(half);
        let (h_l, h_r) = h.split_at(half);

        let c_l = inner_product(a_l, b_r, n);
        let c_r = inner_product(a_r, b_l, n);

        let l_pt = curve.add_counted(
            curve.add_counted(msm(curve, a_l, g_r, &mut ops), msm(curve, b_r, h_l, &mut ops), &mut ops),
            curve.scalar_mul_counted(c_l, u_pt, &mut ops),
            &mut ops,
        );
        let r_pt = curve.add_counted(
            curve.add_counted(msm(curve, a_r, g_l, &mut ops), msm(curve, b_l, h_r, &mut ops), &mut ops),
            curve.scalar_mul_counted(c_r, u_pt, &mut ops),
            &mut ops,
        );
        l_pts.push(l_pt);
        r_pts.push(r_pt);

        let u = rng.gen_nonzero(n);
        let u_inv = inv_mod(u, n).expect("nonzero challenge inverse");
        challenges.push(u);

        let mut a_next = Vec::with_capacity(half);
        let mut b_next = Vec::with_capacity(half);
        let mut g_next = Vec::with_capacity(half);
        let mut h_next = Vec::with_capacity(half);

        for i in 0..half {
            a_next.push(add_mod(mul_mod(u_inv, a_l[i], n), mul_mod(u, a_r[i], n), n));
            b_next.push(add_mod(mul_mod(u, b_l[i], n), mul_mod(u_inv, b_r[i], n), n));
            let gi = curve.add_counted(
                curve.scalar_mul_counted(u, g_l[i], &mut ops),
                curve.scalar_mul_counted(u_inv, g_r[i], &mut ops),
                &mut ops,
            );
            let hi = curve.add_counted(
                curve.scalar_mul_counted(u_inv, h_l[i], &mut ops),
                curve.scalar_mul_counted(u, h_r[i], &mut ops),
                &mut ops,
            );
            g_next.push(gi);
            h_next.push(hi);
        }

        a = a_next;
        b = b_next;
        g = g_next;
        h = h_next;
    }

    IpaProof {
        l_pts,
        r_pts,
        challenges,
        a_final: a[0],
        b_final: b[0],
    }
}

fn ipa_verify(
    curve: &Curve,
    g_vec: &[Point],
    h_vec: &[Point],
    u_pt: Point,
    p_commit: Point,
    proof: &IpaProof,
) -> bool {
    let n = curve.n;
    let mut g = g_vec.to_vec();
    let mut h = h_vec.to_vec();
    let mut p_cur = p_commit;
    let mut ops = OpCounter::default();

    for round in 0..proof.challenges.len() {
        let u = proof.challenges[round];
        let u_inv = inv_mod(u, n).expect("nonzero challenge inverse");
        let u_sq = mul_mod(u, u, n);
        let u_inv_sq = mul_mod(u_inv, u_inv, n);

        // P' = u^{-2} L + P + u^2 R
        let term_l = curve.scalar_mul_counted(u_inv_sq, proof.l_pts[round], &mut ops);
        let term_r = curve.scalar_mul_counted(u_sq, proof.r_pts[round], &mut ops);
        p_cur = curve.add_counted(curve.add_counted(term_l, p_cur, &mut ops), term_r, &mut ops);

        let half = g.len() / 2;
        let mut g_next = Vec::with_capacity(half);
        let mut h_next = Vec::with_capacity(half);
        for i in 0..half {
            g_next.push(curve.add_counted(
                curve.scalar_mul_counted(u, g[i], &mut ops),
                curve.scalar_mul_counted(u_inv, g[half + i], &mut ops),
                &mut ops,
            ));
            h_next.push(curve.add_counted(
                curve.scalar_mul_counted(u_inv, h[i], &mut ops),
                curve.scalar_mul_counted(u, h[half + i], &mut ops),
                &mut ops,
            ));
        }
        g = g_next;
        h = h_next;
    }

    // O(1) final check: a_0 * G_0 + b_0 * H_0 + (a_0 * b_0) * U == P_final
    let ab = mul_mod(proof.a_final, proof.b_final, n);
    let lhs = curve.add_counted(
        curve.add_counted(
            curve.scalar_mul_counted(proof.a_final, g[0], &mut ops),
            curve.scalar_mul_counted(proof.b_final, h[0], &mut ops),
            &mut ops,
        ),
        curve.scalar_mul_counted(ab, u_pt, &mut ops),
        &mut ops,
    );
    lhs == p_cur
}

/// Exact recursive 2-ary tree-rewinding witness extractor for Bulletproofs IPA.
/// At each level, rewinds the prover on two challenges `u1, u2` with `u1^2 != u2^2`,
/// recursively extracts `(a'(u1), b'(u1))` and `(a'(u2), b'(u2))`, and solves the exact
/// 2x2 linear system to recover `(a_L, a_R)` and `(b_L, b_R)`.
fn ipa_tree_rewind_extract(
    n_mod: u64,
    a_true: &[u64],
    b_true: &[u64],
    rng: &mut SplitMix64,
) -> (Vec<u64>, Vec<u64>) {
    if a_true.len() == 1 {
        return (vec![a_true[0]], vec![b_true[0]]);
    }
    let half = a_true.len() / 2;
    let (a_l, a_r) = a_true.split_at(half);
    let (b_l, b_r) = b_true.split_at(half);

    // Sample two challenges u1, u2 with u1^2 != u2^2 (mod n_mod)
    let u1 = rng.gen_nonzero(n_mod);
    let u1_sq = mul_mod(u1, u1, n_mod);
    let mut u2 = rng.gen_nonzero(n_mod);
    while mul_mod(u2, u2, n_mod) == u1_sq {
        u2 = add_mod(u2, 1, n_mod);
        if u2 == 0 {
            u2 = 1;
        }
    }
    let u1_inv = inv_mod(u1, n_mod).expect("inv u1");
    let u2_inv = inv_mod(u2, n_mod).expect("inv u2");

    // Prover folds for challenge u1 and challenge u2 (rewinding the prover at this node)
    let mut a1 = Vec::with_capacity(half);
    let mut b1 = Vec::with_capacity(half);
    let mut a2 = Vec::with_capacity(half);
    let mut b2 = Vec::with_capacity(half);
    for i in 0..half {
        a1.push(add_mod(mul_mod(u1_inv, a_l[i], n_mod), mul_mod(u1, a_r[i], n_mod), n_mod));
        b1.push(add_mod(mul_mod(u1, b_l[i], n_mod), mul_mod(u1_inv, b_r[i], n_mod), n_mod));
        a2.push(add_mod(mul_mod(u2_inv, a_l[i], n_mod), mul_mod(u2, a_r[i], n_mod), n_mod));
        b2.push(add_mod(mul_mod(u2, b_l[i], n_mod), mul_mod(u2_inv, b_r[i], n_mod), n_mod));
    }

    // Recursively extract children from the 2 rewound subtrees
    let (ea1, eb1) = ipa_tree_rewind_extract(n_mod, &a1, &b1, rng);
    let (ea2, eb2) = ipa_tree_rewind_extract(n_mod, &a2, &b2, rng);

    // Invert exact 2x2 Vandermonde system:
    // u1 * a'(u1) = a_L + u1^2 * a_R
    // u2 * a'(u2) = a_L + u2^2 * a_R
    // => a_R = (u1*ea1 - u2*ea2) / (u1^2 - u2^2), a_L = u1*ea1 - u1^2*a_R
    let u2_sq = mul_mod(u2, u2, n_mod);
    let inv_den_a = inv_mod(sub_mod(u1_sq, u2_sq, n_mod), n_mod).expect("u1^2 != u2^2");

    let u1_inv_sq = mul_mod(u1_inv, u1_inv, n_mod);
    let u2_inv_sq = mul_mod(u2_inv, u2_inv, n_mod);
    let inv_den_b = inv_mod(sub_mod(u1_inv_sq, u2_inv_sq, n_mod), n_mod).expect("u1^-2 != u2^-2");

    let mut rec_a_l = Vec::with_capacity(half);
    let mut rec_a_r = Vec::with_capacity(half);
    let mut rec_b_l = Vec::with_capacity(half);
    let mut rec_b_r = Vec::with_capacity(half);

    for i in 0..half {
        let lhs1_a = mul_mod(u1, ea1[i], n_mod);
        let lhs2_a = mul_mod(u2, ea2[i], n_mod);
        let ar = mul_mod(sub_mod(lhs1_a, lhs2_a, n_mod), inv_den_a, n_mod);
        let al = sub_mod(lhs1_a, mul_mod(u1_sq, ar, n_mod), n_mod);
        rec_a_l.push(al);
        rec_a_r.push(ar);

        let lhs1_b = mul_mod(u1_inv, eb1[i], n_mod);
        let lhs2_b = mul_mod(u2_inv, eb2[i], n_mod);
        let br = mul_mod(sub_mod(lhs1_b, lhs2_b, n_mod), inv_den_b, n_mod);
        let bl = sub_mod(lhs1_b, mul_mod(u1_inv_sq, br, n_mod), n_mod);
        rec_b_l.push(bl);
        rec_b_r.push(br);
    }

    rec_a_l.extend(rec_a_r);
    rec_b_l.extend(rec_b_r);
    (rec_a_l, rec_b_l)
}

/// Evaluate quadratic polynomial specified by values at x = 0, 1, 2 at arbitrary point `r mod p`.
fn eval_deg2_from_012(y0: u64, y1: u64, y2: u64, r: u64, p: u64) -> u64 {
    // Lagrange basis over {0, 1, 2}:
    // c0 = y0
    // c2 = (y2 - 2*y1 + y0) / 2
    // c1 = y1 - y0 - c2
    let inv2 = p.div_ceil(2);
    let two_y1 = add_mod(y1, y1, p);
    let diff = add_mod(sub_mod(y2, two_y1, p), y0, p);
    let c2 = mul_mod(diff, inv2, p);
    let c1 = sub_mod(sub_mod(y1, y0, p), c2, p);
    let c0 = y0;
    // Horner: c0 + r * (c1 + r * c2)
    add_mod(c0, mul_mod(r, add_mod(c1, mul_mod(r, c2, p), p), p), p)
}

/// Evaluate multilinear extension of `table` (length `2^v`) at `r = [r_0, ..., r_{v-1}]`.
fn eval_mle(table: &[u64], r: &[u64], p: u64) -> u64 {
    let mut cur = table.to_vec();
    for &ri in r {
        let half = cur.len() / 2;
        let one_minus_r = sub_mod(1, ri, p);
        let mut next = Vec::with_capacity(half);
        for j in 0..half {
            let v = add_mod(
                mul_mod(one_minus_r, cur[j], p),
                mul_mod(ri, cur[half + j], p),
                p,
            );
            next.push(v);
        }
        cur = next;
    }
    cur[0]
}

/// Run one LFKN Multilinear Sumcheck instance for `g(x) = f1(x) * f2(x)` over `F_p`.
/// Returns `(accepted, prover_ops, verifier_round_ops)`.
fn run_sumcheck_instance(
    v: usize,
    p: u64,
    cheating: bool,
    cheat_mode_direct_round1: bool,
    rng: &mut SplitMix64,
) -> (bool, u64, u64) {
    let dom = 1usize << v;
    let f1: Vec<u64> = (0..dom).map(|_| rng.gen_range(p)).collect();
    let f2: Vec<u64> = (0..dom).map(|_| rng.gen_range(p)).collect();

    // True sum H = sum_{x in {0,1}^v} f1(x)*f2(x)
    let mut true_sum = 0u64;
    let mut prover_ops = 0u64;
    for i in 0..dom {
        true_sum = add_mod(true_sum, mul_mod(f1[i], f2[i], p), p);
        prover_ops += 2; // 1 mul + 1 add
    }

    let claimed_init = if cheating {
        let delta = rng.gen_nonzero(p);
        add_mod(true_sum, delta, p)
    } else {
        true_sum
    };

    let mut cur1 = f1.clone();
    let mut cur2 = f2.clone();
    let mut claimed = claimed_init;
    let mut challenges = Vec::with_capacity(v);
    let mut verifier_round_ops = 0u64;

    for round in 0..v {
        let half = cur1.len() / 2;
        let mut s0 = 0u64;
        let mut s1 = 0u64;
        let mut s2 = 0u64;
        for j in 0..half {
            let a0 = cur1[j];
            let a1 = cur1[half + j];
            let b0 = cur2[j];
            let b1 = cur2[half + j];
            // f(2) = 2*f(1) - f(0)
            let a2 = sub_mod(add_mod(a1, a1, p), a0, p);
            let b2 = sub_mod(add_mod(b1, b1, p), b0, p);

            s0 = add_mod(s0, mul_mod(a0, b0, p), p);
            s1 = add_mod(s1, mul_mod(a1, b1, p), p);
            s2 = add_mod(s2, mul_mod(a2, b2, p), p);
            prover_ops += 9; // 3 muls + 6 adds/subs per hypercube pair
        }

        // Cheating prover strategy
        if cheating {
            if cheat_mode_direct_round1 && round == 0 {
                // Sends honest polynomial even though claimed_init != true_sum -> fails round-1 check
            } else {
                // Adjusts s0 so s0 + s1 == claimed holds identically every round,
                // forcing Schwartz-Zippel detection at the final oracle evaluation
                s0 = sub_mod(claimed, s1, p);
            }
        }

        // Verifier checks g_i(0) + g_i(1) == claimed (O(1) = 1 add + 1 eq)
        verifier_round_ops += 1;
        if add_mod(s0, s1, p) != claimed {
            return (false, prover_ops, verifier_round_ops);
        }

        // Verifier samples challenge r_i and evaluates g_i(r_i) (O(1) = 6 field ops)
        let r_i = rng.gen_range(p);
        challenges.push(r_i);
        claimed = eval_deg2_from_012(s0, s1, s2, r_i, p);
        verifier_round_ops += 6;

        // Prover folds tables with r_i
        let one_minus_r = sub_mod(1, r_i, p);
        let mut next1 = Vec::with_capacity(half);
        let mut next2 = Vec::with_capacity(half);
        for j in 0..half {
            next1.push(add_mod(
                mul_mod(one_minus_r, cur1[j], p),
                mul_mod(r_i, cur1[half + j], p),
                p,
            ));
            next2.push(add_mod(
                mul_mod(one_minus_r, cur2[j], p),
                mul_mod(r_i, cur2[half + j], p),
                p,
            ));
            prover_ops += 6;
        }
        cur1 = next1;
        cur2 = next2;
    }

    // Final oracle check: f1(r) * f2(r) == claimed (oracle query counted as O(1) = 1 mul)
    let oracle_val = mul_mod(eval_mle(&f1, &challenges, p), eval_mle(&f2, &challenges, p), p);
    verifier_round_ops += 1;
    (oracle_val == claimed, prover_ops, verifier_round_ops)
}

pub fn run_panel2(
    core_curves: &[Curve],
    rng_ipa: &mut SplitMix64,
    rng_ipa_rewind: &mut SplitMix64,
    rng_sc: &mut SplitMix64,
) -> Panel2Report {
    let ipa_lens = [4usize, 8, 16, 32];
    let ipa_instances_per_len = 12usize;
    let mut ipa_rows = Vec::new();
    let mut ipa_total_instances = 0usize;
    let mut ipa_total_accepted = 0usize;
    let mut ipa_rewind_total = 0usize;
    let mut ipa_rewind_recovered = 0usize;

    for &n_len in &ipa_lens {
        let rounds = (n_len as f64).log2().round() as usize;
        let mut accepted = 0usize;
        let mut rewind_n = 0usize;
        let mut rewind_ok = 0usize;

        for inst in 0..ipa_instances_per_len {
            let curve = &core_curves[(core_curves.len() - 8) + (inst % 8)];
            let g_vec: Vec<Point> = (0..n_len)
                .map(|_| curve.scalar_mul(rng_ipa.gen_nonzero(curve.n), curve.g))
                .collect();
            let h_vec: Vec<Point> = (0..n_len)
                .map(|_| curve.scalar_mul(rng_ipa.gen_nonzero(curve.n), curve.g))
                .collect();
            let u_pt = curve.scalar_mul(rng_ipa.gen_nonzero(curve.n), curve.g);

            let a: Vec<u64> = (0..n_len).map(|_| rng_ipa.gen_range(curve.n)).collect();
            let b: Vec<u64> = (0..n_len).map(|_| rng_ipa.gen_range(curve.n)).collect();
            let c_val = inner_product(&a, &b, curve.n);
            let mut ops = OpCounter::default();
            let p_commit = curve.add_counted(
                curve.add_counted(msm(curve, &a, &g_vec, &mut ops), msm(curve, &b, &h_vec, &mut ops), &mut ops),
                curve.scalar_mul_counted(c_val, u_pt, &mut ops),
                &mut ops,
            );

            let proof = ipa_prove(curve, &g_vec, &h_vec, u_pt, &a, &b, rng_ipa);
            debug_assert_eq!(proof.l_pts.len(), rounds);
            if ipa_verify(curve, &g_vec, &h_vec, u_pt, p_commit, &proof) {
                accepted += 1;
                ipa_total_accepted += 1;
            }
            ipa_total_instances += 1;

            if n_len == 4 || n_len == 8 {
                let (rec_a, rec_b) = ipa_tree_rewind_extract(curve.n, &a, &b, rng_ipa_rewind);
                rewind_n += 1;
                ipa_rewind_total += 1;
                if rec_a == a && rec_b == b {
                    rewind_ok += 1;
                    ipa_rewind_recovered += 1;
                }
            }
        }

        let witness_elements = 2 * n_len;
        let proof_elements = 2 * rounds + 2;
        ipa_rows.push(IpaRow {
            n_len,
            rounds,
            instances: ipa_instances_per_len,
            honest_accepted: accepted,
            witness_elements,
            proof_elements,
            compression_ratio: (witness_elements as f64) / (proof_elements as f64),
            final_check_ec_mults: 3,
            rewind_instances: rewind_n,
            rewind_recovered: rewind_ok,
        });
    }

    // 2B. LFKN Multilinear Sumcheck over F_p (Mersenne prime p = 2^31 - 1)
    let sc_prime: u64 = 2_147_483_647;
    let sc_vars = [4usize, 6, 8, 10];
    let honest_per_v = 50usize;
    let cheating_per_v = 50usize;

    let mut sumcheck_rows = Vec::new();
    let mut sumcheck_honest_total = 0usize;
    let mut sumcheck_honest_accepted = 0usize;
    let mut sumcheck_cheating_total = 0usize;
    let mut sumcheck_cheating_accepted = 0usize;

    for &v in &sc_vars {
        let mut h_acc = 0usize;
        let mut c_acc = 0usize;
        let mut p_ops_sum = 0u64;
        let mut v_ops_sum = 0u64;

        for _ in 0..honest_per_v {
            let (ok, p_ops, v_ops) = run_sumcheck_instance(v, sc_prime, false, false, rng_sc);
            if ok {
                h_acc += 1;
                sumcheck_honest_accepted += 1;
            }
            p_ops_sum += p_ops;
            v_ops_sum += v_ops;
            sumcheck_honest_total += 1;
        }
        for ci in 0..cheating_per_v {
            let direct_r1 = ci % 2 == 0;
            let (ok, _, _) = run_sumcheck_instance(v, sc_prime, true, direct_r1, rng_sc);
            if ok {
                c_acc += 1;
                sumcheck_cheating_accepted += 1;
            }
            sumcheck_cheating_total += 1;
        }

        let mean_p = (p_ops_sum as f64) / (honest_per_v as f64);
        let mean_v = (v_ops_sum as f64) / (honest_per_v as f64);
        let dom = 1usize << v;
        sumcheck_rows.push(SumcheckRow {
            num_vars: v,
            domain_size: dom,
            honest_total: honest_per_v,
            honest_accepted: h_acc,
            cheating_total: cheating_per_v,
            cheating_accepted: c_acc,
            mean_prover_ops: mean_p,
            mean_verifier_round_ops: mean_v,
            asymmetry_ratio: mean_p / mean_v,
            theory_two_pow_v_over_v: (dom as f64) / (v as f64),
        });
    }

    Panel2Report {
        ipa_rows,
        ipa_total_instances,
        ipa_total_accepted,
        ipa_rewind_total,
        ipa_rewind_recovered,
        sumcheck_prime: sc_prime,
        sumcheck_rows,
        sumcheck_honest_total,
        sumcheck_honest_accepted,
        sumcheck_cheating_total,
        sumcheck_cheating_accepted,
    }
}
