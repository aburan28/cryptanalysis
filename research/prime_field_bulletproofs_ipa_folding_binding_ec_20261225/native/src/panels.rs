use crate::ec::{
    generate_prime_order_curve, generate_small_prime_curves, mitm_multiscalar_relation, mod_add,
    mod_inv, mod_mul, mod_neg, mod_sub, pollard_rho_w16_neg, Curve, Point,
};
use crate::ipa::{
    bootle_groth_fork_extract, forge_trapdoor_witness, inner_product_mod, ipa_prove,
    ipa_prove_with_domain, ipa_verify, ipa_verify_with_domain, pedersen_commit, IpaBasis,
};
use crate::prng::{SeedsManifest, SplitMix64};
use crate::stats::{mi_miller_madow_bits, ols_fit, roc_auc_with_se, OlsFit};

#[derive(Clone, Debug)]
pub struct Panel1ByN {
    pub n: usize,
    pub total: usize,
    pub honest_verified: usize,
    pub proof_points: usize,
    pub tamper_a0_rejected: usize,
    pub tamper_lj_rejected: usize,
    pub tamper_c_rejected: usize,
}

#[derive(Clone, Debug)]
pub struct Panel1Result {
    pub num_curves: usize,
    pub total_instances: usize,
    pub honest_verified: usize,
    pub exact_compression_count: usize,
    pub tamper_a0_rejected: usize,
    pub tamper_lj_rejected: usize,
    pub tamper_c_rejected: usize,
    pub by_n: Vec<Panel1ByN>,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub num_curves: usize,
    pub total_trials: usize,
    pub collision_verified: usize,
    pub forged_ipa_accepted: usize,
    pub fork_relation_extracted: usize,
    pub mean_forge_scalar_ops: f64,
}

#[derive(Clone, Debug)]
pub struct FeatureLeakRow {
    pub name: String,
    pub pooled_auc: f64,
    pub mi_bc_bits: f64,
    pub max_abs_curve_z: f64,
    pub leaking_curves: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3AResult {
    pub num_curves: usize,
    pub n: usize,
    pub probes_per_curve: usize,
    pub total_probes: usize,
    pub sub_rho_relations_found: usize,
    pub full_box_relations_found: usize,
    pub full_box_expected_random: f64,
    pub full_box_poisson_z: f64,
    pub cold_forged_ipa_curves: usize,
    pub cold_forged_ipa_total: usize,
    pub leaking_curves_total: usize,
    pub mean_pooled_auc: f64,
    pub max_abs_auc_dev: f64,
    pub max_mi_bc_bits: f64,
    pub max_abs_curve_z: f64,
    pub control_trapdoor_auc: f64,
    pub control_trapdoor_mi_bc: f64,
    pub features: Vec<FeatureLeakRow>,
}

#[derive(Clone, Debug)]
pub struct Panel3BResult {
    pub num_curves: usize,
    pub p_min: u64,
    pub p_max: u64,
    pub total_trials: usize,
    pub relation_verified: usize,
    pub ecdlp_recovered: usize,
    pub converse_relation_verified: usize,
    pub degenerate_reembeds: usize,
    pub mean_mitm_ops: f64,
}

#[derive(Clone, Debug)]
pub struct Panel4BitRow {
    pub bits: u32,
    pub curves: usize,
    pub rho_mean_ops: f64,
    pub rho_mean_norm_s: f64,
    pub mitm_mean_ops: f64,
    pub mitm_mean_norm_s: f64,
    pub mitm_mean_ram_bytes: f64,
}

#[derive(Clone, Debug)]
pub struct Panel4Result {
    pub num_curves: usize,
    pub rho_targets_total: usize,
    pub rho_verified: usize,
    pub rho_ram_bytes: usize,
    pub rho_mean_norm_s: f64,
    pub rho_ols: OlsFit,
    pub cold_ipa_solved_curves: usize,
    pub cold_ipa_forged_curves: usize,
    pub mitm_curves_total: usize,
    pub mitm_relations_verified: usize,
    pub mitm_ecdlp_verified: usize,
    pub mitm_mean_norm_s: f64,
    pub mitm_max_ram_bytes: usize,
    pub mitm_ols: OlsFit,
    pub trapdoor_forged_total: usize,
    pub trapdoor_forged_accepted: usize,
    pub by_bits: Vec<Panel4BitRow>,
}

#[derive(Clone, Debug)]
pub struct AllPanelsResult {
    pub study_id: String,
    pub experiment_id: String,
    pub master_seed: u64,
    pub panel1: Panel1Result,
    pub panel2: Panel2Result,
    pub panel3a: Panel3AResult,
    pub panel3b: Panel3BResult,
    pub panel4: Panel4Result,
}

pub fn build_panel1_curves(seeds: &SeedsManifest) -> Vec<Curve> {
    let mut rng = SplitMix64::new(seeds.stream("panel1_curves"));
    seeds
        .panel1_curve_bit_schedule
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng))
        .collect()
}

pub fn build_cold_curves(seeds: &SeedsManifest) -> Vec<Curve> {
    let mut rng = SplitMix64::new(seeds.stream("panel3a_cold_curves"));
    seeds
        .cold_curve_bit_schedule
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng))
        .collect()
}

/// Panel 1: Positive Control A — Complete Live Recursive Bulletproofs IPA Prover & Verifier.
pub fn run_panel1(seeds: &SeedsManifest, curves: &[Curve]) -> Panel1Result {
    let mut rng = SplitMix64::new(seeds.stream("panel1_ipa_trials"));
    let ns = [4usize, 8, 16, 32];
    let mut by_n = Vec::with_capacity(ns.len());

    let mut honest_verified = 0usize;
    let mut exact_compression_count = 0usize;
    let mut tamper_a0_rejected = 0usize;
    let mut tamper_lj_rejected = 0usize;
    let mut tamper_c_rejected = 0usize;

    for &n in &ns {
        let expected_pts = 2 * (n.trailing_zeros() as usize);
        let mut n_honest = 0usize;
        let mut n_ta0 = 0usize;
        let mut n_tlj = 0usize;
        let mut n_tc = 0usize;

        for (ci, curve) in curves.iter().enumerate() {
            let ord = curve.order;
            let raw_pts = curve.nums_basis(0x1100_0000 + (n as u64) * 100 + ci as u64, 2 * n + 1);
            let basis = IpaBasis {
                g: raw_pts[..n].to_vec(),
                h: raw_pts[n..2 * n].to_vec(),
                u: raw_pts[2 * n],
            };

            let a: Vec<u64> = (0..n).map(|_| rng.gen_nonzero_mod(ord)).collect();
            let b: Vec<u64> = (0..n).map(|_| rng.gen_nonzero_mod(ord)).collect();
            let c = inner_product_mod(&a, &b, ord);

            let (commit_c, proof, _) = ipa_prove(curve, &basis, &a, &b, c);
            let ok = ipa_verify(curve, &basis, commit_c, c, &proof);
            if ok {
                n_honest += 1;
                honest_verified += 1;
            }
            if proof.l_vec.len() + proof.r_vec.len() == expected_pts {
                exact_compression_count += 1;
            }

            // Tamper 1: a0' != a0
            let mut p_a0 = proof.clone();
            p_a0.a0 = mod_add(p_a0.a0, 1, ord);
            if !ipa_verify(curve, &basis, commit_c, c, &p_a0) {
                n_ta0 += 1;
                tamper_a0_rejected += 1;
            }

            // Tamper 2: L_0' != L_0
            let mut p_lj = proof.clone();
            p_lj.l_vec[0] = curve.add(p_lj.l_vec[0], curve.generator);
            if !ipa_verify(curve, &basis, commit_c, c, &p_lj) {
                n_tlj += 1;
                tamper_lj_rejected += 1;
            }

            // Tamper 3: claimed inner product c' != <a, b>
            let c_fake = mod_add(c, 1 + rng.gen_range(ord - 2), ord);
            if !ipa_verify(curve, &basis, commit_c, c_fake, &proof) {
                n_tc += 1;
                tamper_c_rejected += 1;
            }
        }

        by_n.push(Panel1ByN {
            n,
            total: curves.len(),
            honest_verified: n_honest,
            proof_points: expected_pts,
            tamper_a0_rejected: n_ta0,
            tamper_lj_rejected: n_tlj,
            tamper_c_rejected: n_tc,
        });
    }

    Panel1Result {
        num_curves: curves.len(),
        total_instances: curves.len() * ns.len(),
        honest_verified,
        exact_compression_count,
        tamper_a0_rejected,
        tamper_lj_rejected,
        tamper_c_rejected,
        by_n,
    }
}

fn sample_distinct_square_challenges(order: u64, rng: &mut SplitMix64) -> [u64; 3] {
    let mut xs = [0u64; 3];
    let mut sqs = [0u64; 3];
    for idx in 0..3 {
        loop {
            let x = rng.gen_nonzero_mod(order);
            let sq = mod_mul(x, x, order);
            if !(0..idx).any(|prev| sqs[prev] == sq) {
                xs[idx] = x;
                sqs[idx] = sq;
                break;
            }
        }
    }
    xs
}

/// Panel 2: Positive Control B — Trapdoor dlog Knowledge -> Instant O(n) IPA Forgery
/// & Live Bootle-Groth Recursive Forking Relation Extractor (`24` curves x `10` trials = `240`).
pub fn run_panel2(seeds: &SeedsManifest, curves: &[Curve]) -> Panel2Result {
    let mut rng = SplitMix64::new(seeds.stream("panel2_trapdoor_trials"));
    let mut fork_rng = SplitMix64::new(seeds.stream("panel2_forking_challenges"));

    const N: usize = 4;
    const TRIALS_PER_CURVE: usize = 10;

    let mut collision_verified = 0usize;
    let mut forged_ipa_accepted = 0usize;
    let mut fork_relation_extracted = 0usize;
    let mut total_forge_ops = 0u64;

    for curve in curves {
        let ord = curve.order;
        for _ in 0..TRIALS_PER_CURVE {
            // Trapdoor basis: G_i = [w_i] G, H_i = [v_i] G, U = [u_dl] G
            let w: Vec<u64> = (0..N).map(|_| rng.gen_nonzero_mod(ord)).collect();
            let v: Vec<u64> = (0..N).map(|_| rng.gen_nonzero_mod(ord)).collect();
            let u_dl = rng.gen_nonzero_mod(ord);

            let basis = IpaBasis {
                g: w.iter().map(|&wi| curve.mul(curve.generator, wi)).collect(),
                h: v.iter().map(|&vi| curve.mul(curve.generator, vi)).collect(),
                u: curve.mul(curve.generator, u_dl),
            };

            let a: Vec<u64> = (0..N).map(|_| rng.gen_nonzero_mod(ord)).collect();
            let mut b: Vec<u64> = (0..N).map(|_| rng.gen_nonzero_mod(ord)).collect();
            // Ensure b is not proportional to w so a 2x2 non-singular pair exists
            if mod_sub(mod_mul(w[0], b[1], ord), mod_mul(w[1], b[0], ord), ord) == 0 {
                b[1] = mod_add(b[1], 1, ord);
                if b[1] == 0 {
                    b[1] = 2;
                }
            }

            let c_true = inner_product_mod(&a, &b, ord);
            let c_fake = mod_add(c_true, 1 + rng.gen_range(ord - 2), ord);
            let commit_c = pedersen_commit(curve, &basis, &a, &b);

            // Instant O(n) trapdoor collision + false-c witness
            let a_fake = forge_trapdoor_witness(ord, &w, &a, &b, c_fake)
                .expect("trapdoor forgery always succeeds for non-proportional (w, b)");
            total_forge_ops += (2 * N + 6) as u64;

            let commit_fake = pedersen_commit(curve, &basis, &a_fake, &b);
            let c_check = inner_product_mod(&a_fake, &b, ord);
            if a_fake != a && commit_fake == commit_c && c_check == c_fake && c_fake != c_true {
                collision_verified += 1;
            }

            // Produce valid IPA proof for FALSE inner product c_fake on the SAME commitment C
            // (verified under BOTH independent Fiat-Shamir challenge domains 0 and 1!)
            let (commit_p0, proof_fake0, _) = ipa_prove_with_domain(curve, &basis, &a_fake, &b, c_fake, 0);
            let (commit_p1, proof_fake1, _) = ipa_prove_with_domain(curve, &basis, &a_fake, &b, c_fake, 1);
            if commit_p0 == commit_c
                && commit_p1 == commit_c
                && ipa_verify_with_domain(curve, &basis, commit_c, c_fake, &proof_fake0, 0)
                && ipa_verify_with_domain(curve, &basis, commit_c, c_fake, &proof_fake1, 1)
            {
                forged_ipa_accepted += 1;
            }

            // Live Bootle-Groth 3-branch recursive Vandermonde forking extractor (k = 2 -> 9 leaves/prover)
            let xs_rounds = [
                sample_distinct_square_challenges(ord, &mut fork_rng),
                sample_distinct_square_challenges(ord, &mut fork_rng),
            ];
            let (a_ext1, _b_ext1) = bootle_groth_fork_extract(ord, &a, &b, &xs_rounds, 0);
            let (a_ext2, _b_ext2) = bootle_groth_fork_extract(ord, &a_fake, &b, &xs_rounds, 0);

            let delta: Vec<u64> = a_ext1
                .iter()
                .zip(a_ext2.iter())
                .map(|(&x, &y)| mod_sub(x, y, ord))
                .collect();
            let nontrivial = delta.iter().any(|&d| d != 0);
            if nontrivial && curve.msm(&delta, &basis.g).is_inf() {
                fork_relation_extracted += 1;
            }
        }
    }

    let total_trials = curves.len() * TRIALS_PER_CURVE;
    Panel2Result {
        num_curves: curves.len(),
        total_trials,
        collision_verified,
        forged_ipa_accepted,
        fork_relation_extracted,
        mean_forge_scalar_ops: total_forge_ops as f64 / total_trials as f64,
    }
}

/// Panel 3A: Cold Prime-Order E(F_p) NUMS Basis Multi-Scalar Relation & Transcript Zero-Leakage Wall.
/// `28` cold curves (`4`/bitwidth `12..18b`), `n = 8`, `1,000` probes/curve = `28,000` probes.
pub fn run_panel3a(seeds: &SeedsManifest, curves: &[Curve]) -> Panel3AResult {
    let mut box_rng = SplitMix64::new(seeds.stream("panel3a_box_probes"));
    let mut tr_rng = SplitMix64::new(seeds.stream("panel3a_transcript_probes"));
    let mut ctrl_rng = SplitMix64::new(seeds.stream("panel3a_trapdoor_leak_control"));

    const N: usize = 8;
    const PROBES_PER_CURVE: usize = 1000;
    const MI_BINS: usize = 8;

    let mut sub_rho_relations_found = 0usize;
    let mut full_box_relations_found = 0usize;
    let mut full_box_expected_random = 0.0f64;
    let mut cold_forged_ipa_curves = 0usize;
    let mut cold_forged_ipa_total = 0usize;

    let feature_names = ["x_L0", "x_R0", "chal_x0", "a0_final", "x_G_final"];
    let mut pooled_scores: [Vec<f64>; 5] = [
        Vec::with_capacity(curves.len() * PROBES_PER_CURVE),
        Vec::with_capacity(curves.len() * PROBES_PER_CURVE),
        Vec::with_capacity(curves.len() * PROBES_PER_CURVE),
        Vec::with_capacity(curves.len() * PROBES_PER_CURVE),
        Vec::with_capacity(curves.len() * PROBES_PER_CURVE),
    ];
    let mut pooled_labels: Vec<u8> = Vec::with_capacity(curves.len() * PROBES_PER_CURVE);
    let mut max_abs_z_per_feat = [0.0f64; 5];
    let mut leaking_curves_per_feat = [0usize; 5];
    let mut curve_any_leak = vec![false; curves.len()];

    for (ci, curve) in curves.iter().enumerate() {
        let ord = curve.order;
        let p_f = curve.p as f64;
        let ord_f = ord as f64;
        let raw_pts = curve.nums_basis(0x3a00_0000 + ci as u64, 2 * N + 1);
        let nums_g = raw_pts[..N].to_vec();
        let nums_h = raw_pts[N..2 * N].to_vec();
        let nums_u = raw_pts[2 * N];

        // 1. Bounded-box small-coefficient multi-scalar relation search (1,000 vectors/curve)
        // Sub-rho budget: floor(sqrt(N)/4) probes; full scan: 1,000 probes/curve.
        let sub_rho_budget = (((ord as f64).sqrt() / 4.0).floor() as usize).clamp(8, PROBES_PER_CURVE);
        let mut curve_sub_hit = false;

        // Precompute signed multiples [-3..3] of each NUMS generator G_i for fast exact evaluation
        let mut signed_tbl: Vec<[Point; 7]> = Vec::with_capacity(N);
        for &gi in &nums_g {
            let g2 = curve.add(gi, gi);
            let g3 = curve.add(g2, gi);
            signed_tbl.push([
                curve.neg(g3),
                curve.neg(g2),
                curve.neg(gi),
                Point::Inf,
                gi,
                g2,
                g3,
            ]);
        }

        for probe_idx in 0..PROBES_PER_CURVE {
            let mut acc = Point::Inf;
            let mut any_nz = false;
            if probe_idx < 256 {
                // Structured low-weight vectors (weight 2 or 3, coeffs in {-2,-1,1,2})
                let i1 = (box_rng.gen_range(N as u64)) as usize;
                let mut i2 = (box_rng.gen_range((N - 1) as u64)) as usize;
                if i2 >= i1 {
                    i2 += 1;
                }
                let c1 = [1usize, 2, 4, 5][box_rng.gen_range(4) as usize];
                let c2 = [1usize, 2, 4, 5][box_rng.gen_range(4) as usize];
                acc = curve.add(signed_tbl[i1][c1], signed_tbl[i2][c2]);
                if probe_idx >= 128 {
                    let mut i3 = (box_rng.gen_range((N - 2) as u64)) as usize;
                    for &used in &[i1.min(i2), i1.max(i2)] {
                        if i3 >= used {
                            i3 += 1;
                        }
                    }
                    let c3 = [2usize, 4][box_rng.gen_range(2) as usize];
                    acc = curve.add(acc, signed_tbl[i3][c3]);
                }
                any_nz = true;
            } else {
                // Random bounded-box vectors in {-3..3}^8 \ {0}
                for tbl in &signed_tbl {
                    let c = box_rng.gen_range(7) as usize;
                    if c != 3 {
                        any_nz = true;
                        acc = curve.add(acc, tbl[c]);
                    }
                }
                if !any_nz {
                    acc = signed_tbl[0][4];
                    any_nz = true;
                }
            }

            if any_nz && acc.is_inf() {
                full_box_relations_found += 1;
                if probe_idx < sub_rho_budget {
                    curve_sub_hit = true;
                }
            }
        }
        if curve_sub_hit {
            sub_rho_relations_found += 1;
        }
        full_box_expected_random += (PROBES_PER_CURVE as f64) / ord_f;

        // 2. Cold IPA folding transcripts (1,000/curve): LSB(w_1) zero-leakage & cold forgery wall
        let mut curve_scores: [Vec<f64>; 5] = [
            Vec::with_capacity(PROBES_PER_CURVE),
            Vec::with_capacity(PROBES_PER_CURVE),
            Vec::with_capacity(PROBES_PER_CURVE),
            Vec::with_capacity(PROBES_PER_CURVE),
            Vec::with_capacity(PROBES_PER_CURVE),
        ];
        let mut curve_labels: Vec<u8> = Vec::with_capacity(PROBES_PER_CURVE);
        let mut curve_forged = false;

        let mut basis = IpaBasis {
            g: nums_g.clone(),
            h: nums_h.clone(),
            u: nums_u,
        };

        for _ in 0..PROBES_PER_CURVE {
            // Hidden random w_1 -> G_1 = [w_1] G (probe only sees public transcript!)
            let w1 = tr_rng.gen_nonzero_mod(ord);
            let label = (w1 & 1) as u8;
            basis.g[1] = curve.mul(curve.generator, w1);

            let a: Vec<u64> = (0..N).map(|_| tr_rng.gen_nonzero_mod(ord)).collect();
            let b: Vec<u64> = (0..N).map(|_| tr_rng.gen_nonzero_mod(ord)).collect();
            let c_true = inner_product_mod(&a, &b, ord);

            let (commit_c, mut proof, obs) = ipa_prove(curve, &basis, &a, &b, c_true);

            // Attempt cold forgery for false inner product c_fake without trapdoor (perturbing a0;
            // checked against 2 independent verifier domains just like Panel 2's trapdoor forger,
            // eliminating 1/N single-hash accidental guesses on 12-bit groups).
            let c_fake = mod_add(c_true, 1 + tr_rng.gen_range(ord - 2), ord);
            proof.a0 = mod_add(proof.a0, tr_rng.gen_nonzero_mod(ord), ord);
            if ipa_verify_with_domain(curve, &basis, commit_c, c_fake, &proof, 0)
                && ipa_verify_with_domain(curve, &basis, commit_c, c_fake, &proof, 1)
            {
                cold_forged_ipa_total += 1;
                curve_forged = true;
            }

            let feats = [
                obs.x_l0 as f64 / p_f,
                obs.x_r0 as f64 / p_f,
                obs.chal_x0 as f64 / ord_f,
                obs.a0 as f64 / ord_f,
                obs.x_g_final as f64 / p_f,
            ];
            for fi in 0..5 {
                curve_scores[fi].push(feats[fi]);
                pooled_scores[fi].push(feats[fi]);
            }
            curve_labels.push(label);
            pooled_labels.push(label);
        }

        if curve_forged {
            cold_forged_ipa_curves += 1;
        }

        for fi in 0..5 {
            let (auc_c, se_c) = roc_auc_with_se(&curve_scores[fi], &curve_labels);
            let z_abs = ((auc_c - 0.5) / se_c).abs();
            if z_abs > max_abs_z_per_feat[fi] {
                max_abs_z_per_feat[fi] = z_abs;
            }
            if z_abs >= 3.5 {
                leaking_curves_per_feat[fi] += 1;
                curve_any_leak[ci] = true;
            }
        }
    }

    // Calibrated positive-control leak detector (oracle knows LSB(w_1) directly -> AUC = 1.0)
    let mut ctrl_scores = Vec::with_capacity(4000);
    let mut ctrl_labels = Vec::with_capacity(4000);
    for _ in 0..4000 {
        let w = ctrl_rng.next_u64();
        let bit = (w & 1) as u8;
        let noise = (ctrl_rng.next_u64() as f64) / (u64::MAX as f64) * 0.1;
        ctrl_scores.push(if bit == 1 { 0.85 + noise } else { 0.05 + noise });
        ctrl_labels.push(bit);
    }
    let (control_trapdoor_auc, _) = roc_auc_with_se(&ctrl_scores, &ctrl_labels);
    let control_trapdoor_mi_bc = mi_miller_madow_bits(&ctrl_scores, &ctrl_labels, MI_BINS);

    let mut features = Vec::with_capacity(5);
    let mut auc_sum = 0.0f64;
    let mut max_abs_auc_dev = 0.0f64;
    let mut max_mi_bc_bits = 0.0f64;
    let mut max_abs_curve_z = 0.0f64;

    for fi in 0..5 {
        let (auc, _) = roc_auc_with_se(&pooled_scores[fi], &pooled_labels);
        let mi = mi_miller_madow_bits(&pooled_scores[fi], &pooled_labels, MI_BINS);
        auc_sum += auc;
        max_abs_auc_dev = max_abs_auc_dev.max((auc - 0.5).abs());
        max_mi_bc_bits = max_mi_bc_bits.max(mi);
        max_abs_curve_z = max_abs_curve_z.max(max_abs_z_per_feat[fi]);
        features.push(FeatureLeakRow {
            name: feature_names[fi].to_string(),
            pooled_auc: auc,
            mi_bc_bits: mi,
            max_abs_curve_z: max_abs_z_per_feat[fi],
            leaking_curves: leaking_curves_per_feat[fi],
        });
    }

    let full_box_poisson_z = if full_box_expected_random > 0.0 {
        (full_box_relations_found as f64 - full_box_expected_random) / full_box_expected_random.sqrt()
    } else {
        0.0
    };

    Panel3AResult {
        num_curves: curves.len(),
        n: N,
        probes_per_curve: PROBES_PER_CURVE,
        total_probes: curves.len() * PROBES_PER_CURVE,
        sub_rho_relations_found,
        full_box_relations_found,
        full_box_expected_random,
        full_box_poisson_z,
        cold_forged_ipa_curves,
        cold_forged_ipa_total,
        leaking_curves_total: curve_any_leak.iter().filter(|&&x| x).count(),
        mean_pooled_auc: auc_sum / 5.0,
        max_abs_auc_dev,
        max_mi_bc_bits,
        max_abs_curve_z,
        control_trapdoor_auc,
        control_trapdoor_mi_bc,
        features,
    }
}

/// Panel 3B: Exact Tight Equivalence `Multi-Scalar DL-Relation <=> Single-Target ECDLP`
/// (`16` curves `p in [101, 443]`, `10` trials/curve = `160` trials).
pub fn run_panel3b(seeds: &SeedsManifest) -> Panel3BResult {
    let mut curve_rng = SplitMix64::new(seeds.stream("panel3b_small_curves"));
    let mut emb_rng = SplitMix64::new(seeds.stream("panel3b_embeddings"));

    const NUM_CURVES: usize = 16;
    const TRIALS_PER_CURVE: usize = 10;
    const P_MIN: u64 = 101;
    const P_MAX: u64 = 443;

    let curves = generate_small_prime_curves(NUM_CURVES, P_MIN, P_MAX, &mut curve_rng);
    let mut relation_verified = 0usize;
    let mut ecdlp_recovered = 0usize;
    let mut converse_relation_verified = 0usize;
    let mut degenerate_reembeds = 0usize;
    let mut total_mitm_ops = 0u64;

    for curve in &curves {
        let ord = curve.order;
        let g = curve.generator;
        for _ in 0..TRIALS_PER_CURVE {
            // Single ECDLP target (G, Q = [k] G)
            let k_true = emb_rng.gen_nonzero_mod(ord);
            let q = curve.mul(g, k_true);

            // Re-embed if degenerate denominator sum delta_i * beta_i == 0 mod N (prob 1/N)
            loop {
                let mut alpha = [0u64; 4];
                let mut beta = [0u64; 4];
                let mut gens = [Point::Inf; 4];
                for i in 0..4 {
                    loop {
                        let ai = emb_rng.gen_nonzero_mod(ord);
                        let bi = emb_rng.gen_nonzero_mod(ord);
                        let gi = curve.add(curve.mul(g, ai), curve.mul(q, bi));
                        if !gi.is_inf() {
                            alpha[i] = ai;
                            beta[i] = bi;
                            gens[i] = gi;
                            break;
                        }
                    }
                }

                // Group-only MITM relation finder: ZERO knowledge of k_true!
                let rel = mitm_multiscalar_relation(curve, &gens, &mut emb_rng);
                total_mitm_ops += rel.group_ops;

                let mut num_alpha = 0u64;
                let mut den_beta = 0u64;
                for i in 0..4 {
                    num_alpha = mod_add(num_alpha, mod_mul(rel.delta[i], alpha[i], ord), ord);
                    den_beta = mod_add(den_beta, mod_mul(rel.delta[i], beta[i], ord), ord);
                }

                if den_beta == 0 {
                    degenerate_reembeds += 1;
                    continue;
                }

                if rel.verified {
                    relation_verified += 1;
                }

                let den_inv = mod_inv(den_beta, ord).expect("nonzero denominator mod prime order");
                let k_rec = mod_mul(mod_neg(num_alpha, ord), den_inv, ord);
                if k_rec == k_true && curve.mul(g, k_rec) == q {
                    ecdlp_recovered += 1;
                }

                // Converse direction (ECDLP -> DL-Relation): using k_rec, compute w_i = alpha_i + beta_i * k_rec
                // and emit explicit non-trivial relation delta' = [w_1, -w_0, 0, 0]
                let w0 = mod_add(alpha[0], mod_mul(beta[0], k_rec, ord), ord);
                let w1 = mod_add(alpha[1], mod_mul(beta[1], k_rec, ord), ord);
                let conv_delta = [w1, mod_neg(w0, ord), 0, 0];
                if (conv_delta[0] != 0 || conv_delta[1] != 0) && curve.msm(&conv_delta, &gens).is_inf() {
                    converse_relation_verified += 1;
                }
                break;
            }
        }
    }

    let total_trials = NUM_CURVES * TRIALS_PER_CURVE;
    Panel3BResult {
        num_curves: NUM_CURVES,
        p_min: P_MIN,
        p_max: P_MAX,
        total_trials,
        relation_verified,
        ecdlp_recovered,
        converse_relation_verified,
        degenerate_reembeds,
        mean_mitm_ops: total_mitm_ops as f64 / total_trials as f64,
    }
}

/// Panel 4: E2E Head-to-Head Benchmark across `28` cold curves (`12b..18b`).
pub fn run_panel4(
    seeds: &SeedsManifest,
    cold_curves: &[Curve],
    panel2: &Panel2Result,
    panel3a: &Panel3AResult,
) -> Panel4Result {
    let mut target_rng = SplitMix64::new(seeds.stream("panel4_rho_targets"));
    let mut walk_rng = SplitMix64::new(seeds.stream("panel4_rho_walks"));
    let mut mitm_rng = SplitMix64::new(seeds.stream("panel4_mitm_search"));

    const TARGETS_PER_CURVE: usize = 4;

    let mut rho_verified = 0usize;
    let mut rho_ram_bytes = 0usize;
    let mut rho_log_n = Vec::new();
    let mut rho_log_ops = Vec::new();
    let mut rho_norm_s_all = Vec::new();

    let mut mitm_relations_verified = 0usize;
    let mut mitm_ecdlp_verified = 0usize;
    let mut mitm_max_ram_bytes = 0usize;
    let mut mitm_log_n = Vec::new();
    let mut mitm_log_ops = Vec::new();
    let mut mitm_norm_s_all = Vec::new();

    struct BitBucket {
        bits: u32,
        curves: usize,
        rho_ops: Vec<f64>,
        rho_norm_s: Vec<f64>,
        mitm_ops: Vec<f64>,
        mitm_norm_s: Vec<f64>,
        mitm_ram: Vec<f64>,
    }

    // Per-bitwidth accumulators for b in 12..=18
    let mut bit_buckets: Vec<BitBucket> = (12u32..=18u32)
        .map(|b| BitBucket {
            bits: b,
            curves: 0,
            rho_ops: Vec::new(),
            rho_norm_s: Vec::new(),
            mitm_ops: Vec::new(),
            mitm_norm_s: Vec::new(),
            mitm_ram: Vec::new(),
        })
        .collect();

    for curve in cold_curves {
        let ord = curve.order;
        let sqrt_n = (ord as f64).sqrt();
        let b_idx = (curve.bits - 12) as usize;
        bit_buckets[b_idx].curves += 1;

        // Arm 1: Live W=16 negation Pollard rho (4 targets/curve = 112 targets)
        for _ in 0..TARGETS_PER_CURVE {
            let k_true = target_rng.gen_nonzero_mod(ord);
            let q = curve.mul(curve.generator, k_true);
            let res = pollard_rho_w16_neg(curve, q, &mut walk_rng);
            if res.verified && res.k == k_true {
                rho_verified += 1;
            }
            rho_ram_bytes = res.ram_bytes;
            let s = res.group_ops as f64 / sqrt_n;
            rho_norm_s_all.push(s);
            rho_log_n.push((ord as f64).log2());
            rho_log_ops.push((res.group_ops.max(1) as f64).log2());
            bit_buckets[b_idx].rho_ops.push(res.group_ops as f64);
            bit_buckets[b_idx].rho_norm_s.push(s);
        }

        // Arm 3: Live group-only MITM multi-scalar collision search on embedded n=4 basis
        let k_mitm = target_rng.gen_nonzero_mod(ord);
        let q_mitm = curve.mul(curve.generator, k_mitm);
        loop {
            let mut alpha = [0u64; 4];
            let mut beta = [0u64; 4];
            let mut gens = [Point::Inf; 4];
            for i in 0..4 {
                loop {
                    let ai = mitm_rng.gen_nonzero_mod(ord);
                    let bi = mitm_rng.gen_nonzero_mod(ord);
                    let gi = curve.add(curve.mul(curve.generator, ai), curve.mul(q_mitm, bi));
                    if !gi.is_inf() {
                        alpha[i] = ai;
                        beta[i] = bi;
                        gens[i] = gi;
                        break;
                    }
                }
            }
            let rel = mitm_multiscalar_relation(curve, &gens, &mut mitm_rng);
            let mut num_a = 0u64;
            let mut den_b = 0u64;
            for i in 0..4 {
                num_a = mod_add(num_a, mod_mul(rel.delta[i], alpha[i], ord), ord);
                den_b = mod_add(den_b, mod_mul(rel.delta[i], beta[i], ord), ord);
            }
            if den_b == 0 {
                continue;
            }
            if rel.verified {
                mitm_relations_verified += 1;
            }
            let k_rec = mod_mul(mod_neg(num_a, ord), mod_inv(den_b, ord).unwrap(), ord);
            if k_rec == k_mitm && curve.mul(curve.generator, k_rec) == q_mitm {
                mitm_ecdlp_verified += 1;
            }
            mitm_max_ram_bytes = mitm_max_ram_bytes.max(rel.ram_bytes);
            let s = rel.group_ops as f64 / sqrt_n;
            mitm_norm_s_all.push(s);
            mitm_log_n.push((ord as f64).log2());
            mitm_log_ops.push((rel.group_ops.max(1) as f64).log2());
            bit_buckets[b_idx].mitm_ops.push(rel.group_ops as f64);
            bit_buckets[b_idx].mitm_norm_s.push(s);
            bit_buckets[b_idx].mitm_ram.push(rel.ram_bytes as f64);
            break;
        }
    }

    let rho_ols = ols_fit(&rho_log_n, &rho_log_ops);
    let mitm_ols = ols_fit(&mitm_log_n, &mitm_log_ops);
    let rho_mean_norm_s = rho_norm_s_all.iter().sum::<f64>() / rho_norm_s_all.len() as f64;
    let mitm_mean_norm_s = mitm_norm_s_all.iter().sum::<f64>() / mitm_norm_s_all.len() as f64;

    let by_bits = bit_buckets
        .into_iter()
        .map(|bk| Panel4BitRow {
            bits: bk.bits,
            curves: bk.curves,
            rho_mean_ops: bk.rho_ops.iter().sum::<f64>() / bk.rho_ops.len().max(1) as f64,
            rho_mean_norm_s: bk.rho_norm_s.iter().sum::<f64>() / bk.rho_norm_s.len().max(1) as f64,
            mitm_mean_ops: bk.mitm_ops.iter().sum::<f64>() / bk.mitm_ops.len().max(1) as f64,
            mitm_mean_norm_s: bk.mitm_norm_s.iter().sum::<f64>() / bk.mitm_norm_s.len().max(1) as f64,
            mitm_mean_ram_bytes: bk.mitm_ram.iter().sum::<f64>() / bk.mitm_ram.len().max(1) as f64,
        })
        .collect();

    Panel4Result {
        num_curves: cold_curves.len(),
        rho_targets_total: cold_curves.len() * TARGETS_PER_CURVE,
        rho_verified,
        rho_ram_bytes,
        rho_mean_norm_s,
        rho_ols,
        cold_ipa_solved_curves: panel3a.sub_rho_relations_found,
        cold_ipa_forged_curves: panel3a.cold_forged_ipa_curves,
        mitm_curves_total: cold_curves.len(),
        mitm_relations_verified,
        mitm_ecdlp_verified,
        mitm_mean_norm_s,
        mitm_max_ram_bytes,
        mitm_ols,
        trapdoor_forged_total: panel2.total_trials,
        trapdoor_forged_accepted: panel2.forged_ipa_accepted,
        by_bits,
    }
}

pub fn run_all_panels(seeds: &SeedsManifest) -> AllPanelsResult {
    let p1_curves = build_panel1_curves(seeds);
    let cold_curves = build_cold_curves(seeds);

    let panel1 = run_panel1(seeds, &p1_curves);
    let panel2 = run_panel2(seeds, &p1_curves);
    let panel3a = run_panel3a(seeds, &cold_curves);
    let panel3b = run_panel3b(seeds);
    let panel4 = run_panel4(seeds, &cold_curves, &panel2, &panel3a);

    AllPanelsResult {
        study_id: seeds.study_id.clone(),
        experiment_id: seeds.experiment_id.clone(),
        master_seed: seeds.master_seed,
        panel1,
        panel2,
        panel3a,
        panel3b,
        panel4,
    }
}

pub fn serialize_results_json(res: &AllPanelsResult) -> String {
    let mut s = String::with_capacity(16384);
    s.push_str("{\n");
    s.push_str(&format!("  \"study_id\": \"{}\",\n", res.study_id));
    s.push_str(&format!("  \"experiment_id\": \"{}\",\n", res.experiment_id));
    s.push_str(&format!("  \"master_seed\": {},\n", res.master_seed));

    // Panel 1
    let p1 = &res.panel1;
    s.push_str("  \"panel1_summary\": {\n");
    s.push_str(&format!("    \"num_curves\": {},\n", p1.num_curves));
    s.push_str(&format!("    \"total_instances\": {},\n", p1.total_instances));
    s.push_str(&format!("    \"honest_verified\": {},\n", p1.honest_verified));
    s.push_str(&format!(
        "    \"exact_compression_count\": {},\n",
        p1.exact_compression_count
    ));
    s.push_str(&format!("    \"tamper_a0_rejected\": {},\n", p1.tamper_a0_rejected));
    s.push_str(&format!("    \"tamper_lj_rejected\": {},\n", p1.tamper_lj_rejected));
    s.push_str(&format!("    \"tamper_c_rejected\": {}\n", p1.tamper_c_rejected));
    s.push_str("  },\n");

    s.push_str("  \"panel1_by_n\": [\n");
    for (i, row) in p1.by_n.iter().enumerate() {
        let comma = if i + 1 < p1.by_n.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"n\": {}, \"total\": {}, \"honest_verified\": {}, \"proof_points\": {}, \"tamper_a0_rejected\": {}, \"tamper_lj_rejected\": {}, \"tamper_c_rejected\": {}}}{}\n",
            row.n, row.total, row.honest_verified, row.proof_points, row.tamper_a0_rejected, row.tamper_lj_rejected, row.tamper_c_rejected, comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 2
    let p2 = &res.panel2;
    s.push_str("  \"panel2_summary\": {\n");
    s.push_str(&format!("    \"num_curves\": {},\n", p2.num_curves));
    s.push_str(&format!("    \"total_trials\": {},\n", p2.total_trials));
    s.push_str(&format!("    \"collision_verified\": {},\n", p2.collision_verified));
    s.push_str(&format!(
        "    \"forged_ipa_accepted\": {},\n",
        p2.forged_ipa_accepted
    ));
    s.push_str(&format!(
        "    \"fork_relation_extracted\": {},\n",
        p2.fork_relation_extracted
    ));
    s.push_str(&format!(
        "    \"mean_forge_scalar_ops\": {:.4}\n",
        p2.mean_forge_scalar_ops
    ));
    s.push_str("  },\n");

    // Panel 3A
    let p3a = &res.panel3a;
    s.push_str("  \"panel3a_summary\": {\n");
    s.push_str(&format!("    \"num_curves\": {},\n", p3a.num_curves));
    s.push_str(&format!("    \"n\": {},\n", p3a.n));
    s.push_str(&format!("    \"probes_per_curve\": {},\n", p3a.probes_per_curve));
    s.push_str(&format!("    \"total_probes\": {},\n", p3a.total_probes));
    s.push_str(&format!(
        "    \"sub_rho_relations_found\": {},\n",
        p3a.sub_rho_relations_found
    ));
    s.push_str(&format!(
        "    \"full_box_relations_found\": {},\n",
        p3a.full_box_relations_found
    ));
    s.push_str(&format!(
        "    \"full_box_expected_random\": {:.6},\n",
        p3a.full_box_expected_random
    ));
    s.push_str(&format!(
        "    \"full_box_poisson_z\": {:.6},\n",
        p3a.full_box_poisson_z
    ));
    s.push_str(&format!(
        "    \"cold_forged_ipa_curves\": {},\n",
        p3a.cold_forged_ipa_curves
    ));
    s.push_str(&format!(
        "    \"cold_forged_ipa_total\": {},\n",
        p3a.cold_forged_ipa_total
    ));
    s.push_str(&format!(
        "    \"leaking_curves_total\": {},\n",
        p3a.leaking_curves_total
    ));
    s.push_str(&format!("    \"mean_pooled_auc\": {:.6},\n", p3a.mean_pooled_auc));
    s.push_str(&format!("    \"max_abs_auc_dev\": {:.6},\n", p3a.max_abs_auc_dev));
    s.push_str(&format!("    \"max_mi_bc_bits\": {:.6},\n", p3a.max_mi_bc_bits));
    s.push_str(&format!("    \"max_abs_curve_z\": {:.6},\n", p3a.max_abs_curve_z));
    s.push_str(&format!(
        "    \"control_trapdoor_auc\": {:.6},\n",
        p3a.control_trapdoor_auc
    ));
    s.push_str(&format!(
        "    \"control_trapdoor_mi_bc\": {:.6}\n",
        p3a.control_trapdoor_mi_bc
    ));
    s.push_str("  },\n");

    s.push_str("  \"panel3a_features\": [\n");
    for (i, f) in p3a.features.iter().enumerate() {
        let comma = if i + 1 < p3a.features.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"name\": \"{}\", \"pooled_auc\": {:.6}, \"mi_bc_bits\": {:.6}, \"max_abs_curve_z\": {:.6}, \"leaking_curves\": {}}}{}\n",
            f.name, f.pooled_auc, f.mi_bc_bits, f.max_abs_curve_z, f.leaking_curves, comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 3B
    let p3b = &res.panel3b;
    s.push_str("  \"panel3b_summary\": {\n");
    s.push_str(&format!("    \"num_curves\": {},\n", p3b.num_curves));
    s.push_str(&format!("    \"p_min\": {},\n", p3b.p_min));
    s.push_str(&format!("    \"p_max\": {},\n", p3b.p_max));
    s.push_str(&format!("    \"total_trials\": {},\n", p3b.total_trials));
    s.push_str(&format!("    \"relation_verified\": {},\n", p3b.relation_verified));
    s.push_str(&format!("    \"ecdlp_recovered\": {},\n", p3b.ecdlp_recovered));
    s.push_str(&format!(
        "    \"converse_relation_verified\": {},\n",
        p3b.converse_relation_verified
    ));
    s.push_str(&format!(
        "    \"degenerate_reembeds\": {},\n",
        p3b.degenerate_reembeds
    ));
    s.push_str(&format!("    \"mean_mitm_ops\": {:.4}\n", p3b.mean_mitm_ops));
    s.push_str("  },\n");

    // Panel 4
    let p4 = &res.panel4;
    s.push_str("  \"panel4_summary\": {\n");
    s.push_str(&format!("    \"num_curves\": {},\n", p4.num_curves));
    s.push_str(&format!("    \"rho_targets_total\": {},\n", p4.rho_targets_total));
    s.push_str(&format!("    \"rho_verified\": {},\n", p4.rho_verified));
    s.push_str(&format!("    \"rho_ram_bytes\": {},\n", p4.rho_ram_bytes));
    s.push_str(&format!("    \"rho_mean_norm_s\": {:.6},\n", p4.rho_mean_norm_s));
    s.push_str(&format!("    \"rho_ols_slope\": {:.6},\n", p4.rho_ols.slope));
    s.push_str(&format!("    \"rho_ols_se\": {:.6},\n", p4.rho_ols.slope_se));
    s.push_str(&format!("    \"rho_ols_r2\": {:.6},\n", p4.rho_ols.r2));
    s.push_str(&format!(
        "    \"cold_ipa_solved_curves\": {},\n",
        p4.cold_ipa_solved_curves
    ));
    s.push_str(&format!(
        "    \"cold_ipa_forged_curves\": {},\n",
        p4.cold_ipa_forged_curves
    ));
    s.push_str(&format!("    \"mitm_curves_total\": {},\n", p4.mitm_curves_total));
    s.push_str(&format!(
        "    \"mitm_relations_verified\": {},\n",
        p4.mitm_relations_verified
    ));
    s.push_str(&format!(
        "    \"mitm_ecdlp_verified\": {},\n",
        p4.mitm_ecdlp_verified
    ));
    s.push_str(&format!("    \"mitm_mean_norm_s\": {:.6},\n", p4.mitm_mean_norm_s));
    s.push_str(&format!("    \"mitm_max_ram_bytes\": {},\n", p4.mitm_max_ram_bytes));
    s.push_str(&format!("    \"mitm_ols_slope\": {:.6},\n", p4.mitm_ols.slope));
    s.push_str(&format!("    \"mitm_ols_se\": {:.6},\n", p4.mitm_ols.slope_se));
    s.push_str(&format!("    \"mitm_ols_r2\": {:.6},\n", p4.mitm_ols.r2));
    s.push_str(&format!(
        "    \"trapdoor_forged_total\": {},\n",
        p4.trapdoor_forged_total
    ));
    s.push_str(&format!(
        "    \"trapdoor_forged_accepted\": {}\n",
        p4.trapdoor_forged_accepted
    ));
    s.push_str("  },\n");

    s.push_str("  \"panel4_by_bits\": [\n");
    for (i, row) in p4.by_bits.iter().enumerate() {
        let comma = if i + 1 < p4.by_bits.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"bits\": {}, \"curves\": {}, \"rho_mean_ops\": {:.4}, \"rho_mean_norm_s\": {:.6}, \"mitm_mean_ops\": {:.4}, \"mitm_mean_norm_s\": {:.6}, \"mitm_mean_ram_bytes\": {:.2}}}{}\n",
            row.bits, row.curves, row.rho_mean_ops, row.rho_mean_norm_s, row.mitm_mean_ops, row.mitm_mean_norm_s, row.mitm_mean_ram_bytes, comma
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}
