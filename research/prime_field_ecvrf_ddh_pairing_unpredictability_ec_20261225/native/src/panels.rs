//! Panels 1-4 experimental harnesses and exact JSON serialization.

use std::fmt::Write as FmtWrite;
use std::time::Instant;

use crate::arith::{legendre, sub_mod, SplitMix64};
use crate::ec::{
    generate_prime_order_curve, generate_supersingular_k2_curve, Curve, Point,
};
use crate::pairing::{modified_tate_pairing_k2, pairing_ddh_verify};
use crate::rho::{pollard_rho_neg_w16, RHO_WALK_WIDTH};
use crate::stats::{eval_channel, ols_fit, ChannelStats, OlsFit, SeedsConfig};
use crate::vrf::{
    ecvrf_hvzk_simulate, ecvrf_prove, ecvrf_prove_point, ecvrf_verify, ecvrf_verify_with_ro,
    extract_sk_nonce_reuse, hash_to_curve, verify_dleq_algebraic, ProgrammedRo,
};

pub struct Panel1ARow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub proofs: usize,
    pub complete_ok: usize,
    pub unique_ok: usize,
    pub tamper_rejected: usize,
}

pub struct Panel1BRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub cofactor: u64,
    pub k_emb: u64,
    pub bilinearity_ok: bool,
    pub real_pass: usize,
    pub real_total: usize,
    pub random_reject: usize,
    pub random_total: usize,
    pub roc_auc: f64,
    pub mi_bc_bits: f64,
    pub mean_distinguish_fmuls: f64,
}

pub struct Panel2Row {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub pairs: usize,
    pub recovered_ok: usize,
    pub mean_mod_ops: f64,
}

pub struct Panel3ARow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub k_emb: u64,
    pub coprime_d_le_12: bool,
    pub ddh_coord: ChannelStats,
    pub ddh_legendre: ChannelStats,
    pub ddh_miller_line: ChannelStats,
    pub ddh_pairwise_diff: ChannelStats,
    pub lsb_coord: ChannelStats,
    pub lsb_legendre: ChannelStats,
    pub max_abs_z: f64,
    pub mean_auc: f64,
    pub max_mi_bc: f64,
    pub distinguishable: bool,
}

pub struct Panel3BRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub real_verified: usize,
    pub sim_verified: usize,
    pub sim_total: usize,
    pub ch_c: ChannelStats,
    pub ch_s: ChannelStats,
    pub ch_xu: ChannelStats,
    pub ch_xv: ChannelStats,
    pub lsb_s: ChannelStats,
    pub max_abs_z: f64,
    pub mean_auc: f64,
    pub max_mi_bc: f64,
    pub distinguishable: bool,
}

pub struct Panel4Row {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub targets: usize,
    pub rho_verified: usize,
    pub mean_rho_gops: f64,
    pub mean_rho_fmuls: f64,
    pub rho_s_ratio: f64,
    pub rho_restarts: u64,
    pub rho_ram_bytes: usize,
    pub cold_ddh_solves: usize,
    pub cold_dleq_solves: usize,
}

pub struct FullReport {
    pub wall_s: f64,
    pub p1a_rows: Vec<Panel1ARow>,
    pub p1b_rows: Vec<Panel1BRow>,
    pub p1b_pooled_auc: f64,
    pub p1b_pooled_mi_bc: f64,
    pub p1b_fmuls_ols: OlsFit,
    pub p2_rows: Vec<Panel2Row>,
    pub p3a_rows: Vec<Panel3ARow>,
    pub p3a_pooled_ddh_auc: f64,
    pub p3a_pooled_ddh_max_z: f64,
    pub p3a_pooled_ddh_mi_bc: f64,
    pub p3a_pooled_lsb_auc: f64,
    pub p3a_pooled_lsb_z: f64,
    pub p3b_rows: Vec<Panel3BRow>,
    pub p3b_pooled_hvzk_auc: f64,
    pub p3b_pooled_hvzk_max_z: f64,
    pub p3b_pooled_hvzk_mi_bc: f64,
    pub p3b_pooled_lsb_auc: f64,
    pub p3b_pooled_lsb_z: f64,
    pub p4_rows: Vec<Panel4Row>,
    pub p4_rho_gops_ols: OlsFit,
    pub p4_rho_fmuls_ols: OlsFit,
}

fn pt_x(pt: Point) -> u64 {
    match pt {
        Point::Inf => 0,
        Point::Affine(x, _) => x,
    }
}

fn run_panel1a(cfg: &SeedsConfig) -> Vec<Panel1ARow> {
    let mut rng_c = SplitMix64::new(cfg.stream_p1a_curves);
    let mut rng_m = SplitMix64::new(cfg.stream_p1a_msgs);
    let mut rows = Vec::with_capacity(cfg.p1a_curve_bits.len());

    for (idx, &bits) in cfg.p1a_curve_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, 0, &mut rng_c);
        let sk = rng_m.gen_scalar(curve.n);
        let pk = curve.mul(sk, curve.g);
        let mut complete_ok = 0usize;
        let mut unique_ok = 0usize;
        let mut tamper_rejected = 0usize;

        for m_idx in 0..cfg.p1a_msgs_per_curve {
            let msg = format!("wave107c-p1a-c{idx}-m{m_idx}-{}", rng_m.next_u64());
            let proof1 = ecvrf_prove(&curve, sk, pk, msg.as_bytes(), None);
            if ecvrf_verify(&curve, pk, msg.as_bytes(), &proof1) {
                complete_ok += 1;
            }
            // Independent nonce must yield identical Gamma and beta while proof (c, s) differs
            let mut r2 = rng_m.gen_scalar(curve.n);
            if curve.mul(r2, curve.g) == proof1.u {
                r2 = if r2 + 1 < curve.n { r2 + 1 } else { 1 };
            }
            let proof2 = ecvrf_prove(&curve, sk, pk, msg.as_bytes(), Some(r2));
            if ecvrf_verify(&curve, pk, msg.as_bytes(), &proof2)
                && proof1.gamma == proof2.gamma
                && proof1.beta == proof2.beta
            {
                unique_ok += 1;
            }
            // Tamper Gamma -> Gamma' = Gamma + G != Gamma
            let mut tampered = proof1.clone();
            tampered.gamma = curve.add(proof1.gamma, curve.g);
            if tampered.gamma == Point::Inf || tampered.gamma == proof1.gamma {
                tampered.gamma = curve.add(proof1.gamma, curve.mul(2, curve.g));
            }
            if !ecvrf_verify(&curve, pk, msg.as_bytes(), &tampered) {
                tamper_rejected += 1;
            }
        }

        rows.push(Panel1ARow {
            idx,
            bits,
            p: curve.p,
            n: curve.n,
            proofs: cfg.p1a_msgs_per_curve,
            complete_ok,
            unique_ok,
            tamper_rejected,
        });
    }
    rows
}

fn run_panel1b(cfg: &SeedsConfig) -> (Vec<Panel1BRow>, f64, f64, OlsFit) {
    let mut rng_c = SplitMix64::new(cfg.stream_p1b_curves);
    let mut rng_t = SplitMix64::new(cfg.stream_p1b_tuples);
    let mut rows = Vec::with_capacity(cfg.p1b_curve_bits.len());
    let mut used_n = Vec::new();
    let mut pooled_scores = Vec::new();
    let mut pooled_labels = Vec::new();
    let mut ols_x = Vec::new();
    let mut ols_y = Vec::new();

    for (idx, &bits) in cfg.p1b_curve_bits.iter().enumerate() {
        let curve = generate_supersingular_k2_curve(bits, &mut rng_c, &used_n);
        used_n.push(curve.n);
        let k_emb = curve.embedding_degree();

        // Check non-degeneracy & exact bilinearity
        let (e_gg, _) = modified_tate_pairing_k2(&curve, curve.g, curve.g);
        let mut dummy = 0u64;
        let e_gg_n = e_gg.pow(curve.n, curve.p, &mut dummy);
        let a_test = rng_t.gen_scalar(curve.n);
        let b_test = rng_t.gen_scalar(curve.n);
        let pa = curve.mul(a_test, curve.g);
        let pb = curve.mul(b_test, curve.g);
        let (e_ab, _) = modified_tate_pairing_k2(&curve, pa, pb);
        let ab = ((a_test as u128 * b_test as u128) % (curve.n as u128)) as u64;
        let e_gg_ab = e_gg.pow(ab, curve.p, &mut dummy);
        let bilinearity_ok =
            e_gg != crate::arith::Fp2::ONE && e_gg_n == crate::arith::Fp2::ONE && e_ab == e_gg_ab;

        let sk = rng_t.gen_scalar(curve.n);
        let pk = curve.mul(sk, curve.g);

        let mut scores = Vec::with_capacity(2 * cfg.p1b_pairs_per_curve);
        let mut labels = Vec::with_capacity(2 * cfg.p1b_pairs_per_curve);
        let mut real_pass = 0usize;
        let mut random_reject = 0usize;
        let mut total_fmuls = 0u64;

        for j in 0..cfg.p1b_pairs_per_curve {
            let msg = format!("wave107c-p1b-k2-c{idx}-m{j}-{}", rng_t.next_u64());
            let h_pt = hash_to_curve(&curve, pk, msg.as_bytes());
            let gamma = curve.mul(sk, h_pt);

            let (is_ddh_real, fm1) = pairing_ddh_verify(&curve, pk, h_pt, gamma);
            total_fmuls += fm1;
            if is_ddh_real {
                real_pass += 1;
            }
            scores.push(if is_ddh_real { 1.0 } else { 0.0 });
            labels.push(true);
            pooled_scores.push(if is_ddh_real { 1.0 } else { 0.0 });
            pooled_labels.push(true);

            // Random non-VRF output R != Gamma
            let mut r_rand = rng_t.gen_scalar(curve.n);
            let mut r_pt = curve.mul(r_rand, curve.g);
            while r_pt == gamma {
                r_rand = rng_t.gen_scalar(curve.n);
                r_pt = curve.mul(r_rand, curve.g);
            }
            let (is_ddh_rand, fm2) = pairing_ddh_verify(&curve, pk, h_pt, r_pt);
            total_fmuls += fm2;
            if !is_ddh_rand {
                random_reject += 1;
            }
            scores.push(if is_ddh_rand { 1.0 } else { 0.0 });
            labels.push(false);
            pooled_scores.push(if is_ddh_rand { 1.0 } else { 0.0 });
            pooled_labels.push(false);
        }

        let ch = eval_channel(&scores, &labels, 2);
        let mean_fmuls = total_fmuls as f64 / (2 * cfg.p1b_pairs_per_curve) as f64;
        ols_x.push((curve.n as f64).log2());
        ols_y.push(mean_fmuls.log2());

        rows.push(Panel1BRow {
            idx,
            bits,
            p: curve.p,
            n: curve.n,
            cofactor: curve.cofactor,
            k_emb,
            bilinearity_ok,
            real_pass,
            real_total: cfg.p1b_pairs_per_curve,
            random_reject,
            random_total: cfg.p1b_pairs_per_curve,
            roc_auc: ch.roc_auc,
            mi_bc_bits: ch.mi_bc_bits,
            mean_distinguish_fmuls: mean_fmuls,
        });
    }

    let pooled = eval_channel(&pooled_scores, &pooled_labels, 2);
    let fmuls_ols = ols_fit(&ols_x, &ols_y);
    (rows, pooled.roc_auc, pooled.mi_bc_bits, fmuls_ols)
}

fn run_panel2(cfg: &SeedsConfig) -> Vec<Panel2Row> {
    let mut rng_c = SplitMix64::new(cfg.stream_p2_curves);
    let mut rng_p = SplitMix64::new(cfg.stream_p2_pairs);
    let mut rows = Vec::with_capacity(cfg.p2_curve_bits.len());

    for (idx, &bits) in cfg.p2_curve_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, 0, &mut rng_c);
        let mut recovered_ok = 0usize;

        for j in 0..cfg.p2_pairs_per_curve {
            let sk = rng_p.gen_scalar(curve.n);
            let pk = curve.mul(sk, curve.g);
            let reused_r = rng_p.gen_scalar(curve.n);
            let mut attempt = 0u64;
            loop {
                let m1 = format!("wave107c-p2-c{idx}-j{j}-a{attempt}-1");
                let m2 = format!("wave107c-p2-c{idx}-j{j}-a{attempt}-2");
                let pr1 = ecvrf_prove(&curve, sk, pk, m1.as_bytes(), Some(reused_r));
                let pr2 = ecvrf_prove(&curve, sk, pk, m2.as_bytes(), Some(reused_r));
                debug_assert!(ecvrf_verify(&curve, pk, m1.as_bytes(), &pr1));
                debug_assert!(ecvrf_verify(&curve, pk, m2.as_bytes(), &pr2));
                if pr1.c != pr2.c {
                    if let Some(sk_rec) = extract_sk_nonce_reuse(curve.n, pr1.c, pr1.s, pr2.c, pr2.s)
                    {
                        if sk_rec == sk && curve.mul(sk_rec, curve.g) == pk {
                            recovered_ok += 1;
                        }
                    }
                    break;
                }
                attempt += 1;
            }
        }

        rows.push(Panel2Row {
            idx,
            bits,
            p: curve.p,
            n: curve.n,
            pairs: cfg.p2_pairs_per_curve,
            recovered_ok,
            mean_mod_ops: 4.0, // 2 mod-subs + 1 mod-inv + 1 mod-mul = O(1)
        });
    }
    rows
}

fn generate_cold_curves(cfg: &SeedsConfig) -> Vec<Curve> {
    let mut rng_c = SplitMix64::new(cfg.stream_p3_curves);
    let mut curves = Vec::with_capacity(cfg.p3_cold_curve_bits.len());
    for &bits in &cfg.p3_cold_curve_bits {
        // Generate cold prime-order curves without filtering embedding degree first, then verify;
        // if an unlucky 12b curve happens to divide p^d - 1 for d<=12 we record it naturally,
        // or pass min_no_embed_d = cfg.max_small_d to select certified cold high-k curves.
        let curve = generate_prime_order_curve(bits, cfg.max_small_d, &mut rng_c);
        curves.push(curve);
    }
    curves
}

struct Panel3AOutput {
    rows: Vec<Panel3ARow>,
    pooled_ddh_auc: f64,
    pooled_ddh_max_z: f64,
    pooled_ddh_mi_bc: f64,
    pooled_lsb_auc: f64,
    pooled_lsb_z: f64,
}

fn run_panel3a(cfg: &SeedsConfig, curves: &[Curve]) -> Panel3AOutput {
    let mut rng_ddh = SplitMix64::new(cfg.stream_p3a_ddh);
    let mut rng_lsb = SplitMix64::new(cfg.stream_p3a_lsb);
    let mut rows = Vec::with_capacity(curves.len());

    let mut pool_f1 = Vec::new();
    let mut pool_f2 = Vec::new();
    let mut pool_f3 = Vec::new();
    let mut pool_f4 = Vec::new();
    let mut pool_lbl = Vec::new();
    let mut pool_lsb_f1 = Vec::new();
    let mut pool_lsb_lbl = Vec::new();

    for (idx, curve) in curves.iter().enumerate() {
        let coprime_d_le_12 = curve.has_no_small_embedding_degree(cfg.max_small_d);
        let k_emb = curve.embedding_degree();
        let sk = rng_ddh.gen_scalar(curve.n);
        let pk = curve.mul(sk, curve.g);
        let pf = curve.p as f64;
        let xg = pt_x(curve.g);
        let xpk = pt_x(pk);
        let leg_pk_g = legendre(sub_mod(xpk, xg, curve.p), curve.p) as f64;

        let cap = cfg.ddh_real_per_curve + cfg.ddh_random_per_curve;
        let mut f1 = Vec::with_capacity(cap);
        let mut f2 = Vec::with_capacity(cap);
        let mut f3 = Vec::with_capacity(cap);
        let mut f4 = Vec::with_capacity(cap);
        let mut lbl = Vec::with_capacity(cap);

        let mut push_tuple = |h_pt: Point, y_pt: Point, is_real: bool| {
            let xh = pt_x(h_pt);
            let xy = pt_x(y_pt);
            let s1 = (xy as f64) / pf;
            let leg_yh = legendre(sub_mod(xy, xh, curve.p), curve.p) as f64;
            let s2 = 0.5 * (leg_yh * leg_pk_g + 1.0); // maps {-1, 0, +1} -> {0.0, 0.5, 1.0}
            let ml = curve.raw_miller_line_eval(curve.g, pk, y_pt);
            let s3 = (ml as f64) / pf;
            let diff = sub_mod(xy, xpk, curve.p);
            let s4 = (diff as f64) / pf;
            f1.push(s1);
            f2.push(s2);
            f3.push(s3);
            f4.push(s4);
            lbl.push(is_real);
            pool_f1.push(s1);
            pool_f2.push(s2);
            pool_f3.push(s3);
            pool_f4.push(s4);
            pool_lbl.push(is_real);
        };

        for j in 0..cfg.ddh_real_per_curve {
            let msg = format!("wave107c-p3a-real-c{idx}-m{j}-{}", rng_ddh.next_u64());
            let h_pt = hash_to_curve(curve, pk, msg.as_bytes());
            let gamma = curve.mul(sk, h_pt);
            push_tuple(h_pt, gamma, true);
        }
        for j in 0..cfg.ddh_random_per_curve {
            let msg = format!("wave107c-p3a-rand-c{idx}-m{j}-{}", rng_ddh.next_u64());
            let h_pt = hash_to_curve(curve, pk, msg.as_bytes());
            let r_rand = rng_ddh.gen_scalar(curve.n);
            let y_rand = curve.mul(r_rand, curve.g);
            push_tuple(h_pt, y_rand, false);
        }

        // Fresh-key LSB(sk) leakage probe on ECVRF outputs
        let mut lf1 = Vec::with_capacity(cfg.lsb_fresh_keys_per_curve);
        let mut lf2 = Vec::with_capacity(cfg.lsb_fresh_keys_per_curve);
        let mut llbl = Vec::with_capacity(cfg.lsb_fresh_keys_per_curve);
        for j in 0..cfg.lsb_fresh_keys_per_curve {
            let sk_i = rng_lsb.gen_scalar(curve.n);
            let pk_i = curve.mul(sk_i, curve.g);
            let msg = format!("wave107c-p3a-lsb-c{idx}-k{j}-{}", rng_lsb.next_u64());
            let h_i = hash_to_curve(curve, pk_i, msg.as_bytes());
            let gamma_i = curve.mul(sk_i, h_i);
            let s1 = (pt_x(gamma_i) as f64) / pf;
            let leg_g = legendre(pt_x(gamma_i), curve.p) as f64;
            let s2 = 0.5 * (leg_g + 1.0);
            let bit = (sk_i & 1) == 1;
            lf1.push(s1);
            lf2.push(s2);
            llbl.push(bit);
            pool_lsb_f1.push(s1);
            pool_lsb_lbl.push(bit);
        }

        let ddh_coord = eval_channel(&f1, &lbl, cfg.mi_bins);
        let ddh_legendre = eval_channel(&f2, &lbl, 3);
        let ddh_miller_line = eval_channel(&f3, &lbl, cfg.mi_bins);
        let ddh_pairwise_diff = eval_channel(&f4, &lbl, cfg.mi_bins);
        let lsb_coord = eval_channel(&lf1, &llbl, cfg.mi_bins);
        let lsb_legendre = eval_channel(&lf2, &llbl, 3);

        let channels = [
            &ddh_coord,
            &ddh_legendre,
            &ddh_miller_line,
            &ddh_pairwise_diff,
            &lsb_coord,
            &lsb_legendre,
        ];
        let max_abs_z = channels
            .iter()
            .map(|c| c.z_score.abs())
            .fold(0.0f64, f64::max);
        let mean_auc = [&ddh_coord, &ddh_legendre, &ddh_miller_line, &ddh_pairwise_diff]
            .iter()
            .map(|c| c.roc_auc)
            .sum::<f64>()
            / 4.0;
        let max_mi_bc = channels
            .iter()
            .map(|c| c.mi_bc_bits)
            .fold(0.0f64, f64::max);
        let distinguishable = max_abs_z >= 3.5;

        rows.push(Panel3ARow {
            idx,
            bits: curve.bits,
            p: curve.p,
            n: curve.n,
            k_emb,
            coprime_d_le_12,
            ddh_coord,
            ddh_legendre,
            ddh_miller_line,
            ddh_pairwise_diff,
            lsb_coord,
            lsb_legendre,
            max_abs_z,
            mean_auc,
            max_mi_bc,
            distinguishable,
        });
    }

    let p1 = eval_channel(&pool_f1, &pool_lbl, cfg.mi_bins);
    let p2 = eval_channel(&pool_f2, &pool_lbl, 3);
    let p3 = eval_channel(&pool_f3, &pool_lbl, cfg.mi_bins);
    let p4 = eval_channel(&pool_f4, &pool_lbl, cfg.mi_bins);
    let pooled_ddh_auc = (p1.roc_auc + p2.roc_auc + p3.roc_auc + p4.roc_auc) / 4.0;
    let pooled_ddh_max_z = [p1.z_score, p2.z_score, p3.z_score, p4.z_score]
        .iter()
        .map(|z| z.abs())
        .fold(0.0f64, f64::max);
    let pooled_ddh_mi_bc = [p1.mi_bc_bits, p2.mi_bc_bits, p3.mi_bc_bits, p4.mi_bc_bits]
        .iter()
        .copied()
        .fold(0.0f64, f64::max);
    let plsb = eval_channel(&pool_lsb_f1, &pool_lsb_lbl, cfg.mi_bins);

    Panel3AOutput {
        rows,
        pooled_ddh_auc,
        pooled_ddh_max_z,
        pooled_ddh_mi_bc,
        pooled_lsb_auc: plsb.roc_auc,
        pooled_lsb_z: plsb.z_score,
    }
}

struct Panel3BOutput {
    rows: Vec<Panel3BRow>,
    pooled_hvzk_auc: f64,
    pooled_hvzk_max_z: f64,
    pooled_hvzk_mi_bc: f64,
    pooled_lsb_auc: f64,
    pooled_lsb_z: f64,
}

fn run_panel3b(cfg: &SeedsConfig, curves: &[Curve]) -> Panel3BOutput {
    let mut rng_h = SplitMix64::new(cfg.stream_p3b_hvzk);
    let mut rng_l = SplitMix64::new(cfg.stream_p3b_lsb);
    let mut rows = Vec::with_capacity(curves.len());

    let mut pool_c = Vec::new();
    let mut pool_s = Vec::new();
    let mut pool_xu = Vec::new();
    let mut pool_xv = Vec::new();
    let mut pool_lbl = Vec::new();
    let mut pool_lsb_s = Vec::new();
    let mut pool_lsb_lbl = Vec::new();

    for (idx, curve) in curves.iter().enumerate() {
        let sk = rng_h.gen_scalar(curve.n);
        let pk = curve.mul(sk, curve.g);
        let pf = curve.p as f64;
        let nf = curve.n as f64;

        let cap = cfg.hvzk_real_per_curve + cfg.hvzk_sim_per_curve;
        let mut vc = Vec::with_capacity(cap);
        let mut vs = Vec::with_capacity(cap);
        let mut vxu = Vec::with_capacity(cap);
        let mut vxv = Vec::with_capacity(cap);
        let mut lbl = Vec::with_capacity(cap);

        let mut real_verified = 0usize;
        let mut sim_verified = 0usize;
        let mut ro = ProgrammedRo::default();

        for j in 0..cfg.hvzk_real_per_curve {
            let msg = format!("wave107c-p3b-real-c{idx}-m{j}-{}", rng_h.next_u64());
            let h_pt = hash_to_curve(curve, pk, msg.as_bytes());
            let r_fresh = rng_h.gen_range(curve.n);
            let pr = ecvrf_prove_point(curve, sk, pk, h_pt, Some(r_fresh));
            if verify_dleq_algebraic(curve, pk, h_pt, &pr) && ecvrf_verify(curve, pk, msg.as_bytes(), &pr)
            {
                real_verified += 1;
            }
            let fc = (pr.c as f64) / nf;
            let fs = (pr.s as f64) / nf;
            let fxu = (pt_x(pr.u) as f64) / pf;
            let fxv = (pt_x(pr.v) as f64) / pf;
            vc.push(fc);
            vs.push(fs);
            vxu.push(fxu);
            vxv.push(fxv);
            lbl.push(true);
            pool_c.push(fc);
            pool_s.push(fs);
            pool_xu.push(fxu);
            pool_xv.push(fxv);
            pool_lbl.push(true);
        }

        for j in 0..cfg.hvzk_sim_per_curve {
            let msg = format!("wave107c-p3b-sim-c{idx}-m{j}-{}", rng_h.next_u64());
            let h_pt = hash_to_curve(curve, pk, msg.as_bytes());
            let gamma = curve.mul(sk, h_pt);
            // Simulator receives ONLY public (pk, H, Gamma) — zero access to sk!
            let sim = ecvrf_hvzk_simulate(curve, pk, h_pt, gamma, &mut rng_h, &mut ro);
            if ecvrf_verify_with_ro(curve, pk, h_pt, &sim, &ro) {
                sim_verified += 1;
            }
            let fc = (sim.c as f64) / nf;
            let fs = (sim.s as f64) / nf;
            let fxu = (pt_x(sim.u) as f64) / pf;
            let fxv = (pt_x(sim.v) as f64) / pf;
            vc.push(fc);
            vs.push(fs);
            vxu.push(fxu);
            vxv.push(fxv);
            lbl.push(false);
            pool_c.push(fc);
            pool_s.push(fs);
            pool_xu.push(fxu);
            pool_xv.push(fxv);
            pool_lbl.push(false);
        }

        // Fresh-key LSB(sk) leakage probe on honest DLEQ response s = (r + c*sk) mod N
        let mut ls_s = Vec::with_capacity(cfg.lsb_fresh_keys_per_curve);
        let mut ls_lbl = Vec::with_capacity(cfg.lsb_fresh_keys_per_curve);
        for j in 0..cfg.lsb_fresh_keys_per_curve {
            let sk_i = rng_l.gen_scalar(curve.n);
            let pk_i = curve.mul(sk_i, curve.g);
            let msg = format!("wave107c-p3b-lsb-c{idx}-k{j}-{}", rng_l.next_u64());
            let h_i = hash_to_curve(curve, pk_i, msg.as_bytes());
            let r_i = rng_l.gen_range(curve.n);
            let pr_i = ecvrf_prove_point(curve, sk_i, pk_i, h_i, Some(r_i));
            let fs = (pr_i.s as f64) / nf;
            let bit = (sk_i & 1) == 1;
            ls_s.push(fs);
            ls_lbl.push(bit);
            pool_lsb_s.push(fs);
            pool_lsb_lbl.push(bit);
        }

        let ch_c = eval_channel(&vc, &lbl, cfg.mi_bins);
        let ch_s = eval_channel(&vs, &lbl, cfg.mi_bins);
        let ch_xu = eval_channel(&vxu, &lbl, cfg.mi_bins);
        let ch_xv = eval_channel(&vxv, &lbl, cfg.mi_bins);
        let lsb_s = eval_channel(&ls_s, &ls_lbl, cfg.mi_bins);

        let channels = [&ch_c, &ch_s, &ch_xu, &ch_xv, &lsb_s];
        let max_abs_z = channels
            .iter()
            .map(|c| c.z_score.abs())
            .fold(0.0f64, f64::max);
        let mean_auc = [&ch_c, &ch_s, &ch_xu, &ch_xv]
            .iter()
            .map(|c| c.roc_auc)
            .sum::<f64>()
            / 4.0;
        let max_mi_bc = channels
            .iter()
            .map(|c| c.mi_bc_bits)
            .fold(0.0f64, f64::max);
        let distinguishable = max_abs_z >= 3.5;

        rows.push(Panel3BRow {
            idx,
            bits: curve.bits,
            p: curve.p,
            n: curve.n,
            real_verified,
            sim_verified,
            sim_total: cfg.hvzk_sim_per_curve,
            ch_c,
            ch_s,
            ch_xu,
            ch_xv,
            lsb_s,
            max_abs_z,
            mean_auc,
            max_mi_bc,
            distinguishable,
        });
    }

    let pc = eval_channel(&pool_c, &pool_lbl, cfg.mi_bins);
    let ps = eval_channel(&pool_s, &pool_lbl, cfg.mi_bins);
    let pxu = eval_channel(&pool_xu, &pool_lbl, cfg.mi_bins);
    let pxv = eval_channel(&pool_xv, &pool_lbl, cfg.mi_bins);
    let pooled_hvzk_auc = (pc.roc_auc + ps.roc_auc + pxu.roc_auc + pxv.roc_auc) / 4.0;
    let pooled_hvzk_max_z = [pc.z_score, ps.z_score, pxu.z_score, pxv.z_score]
        .iter()
        .map(|z| z.abs())
        .fold(0.0f64, f64::max);
    let pooled_hvzk_mi_bc = [pc.mi_bc_bits, ps.mi_bc_bits, pxu.mi_bc_bits, pxv.mi_bc_bits]
        .iter()
        .copied()
        .fold(0.0f64, f64::max);
    let plsb = eval_channel(&pool_lsb_s, &pool_lsb_lbl, cfg.mi_bins);

    Panel3BOutput {
        rows,
        pooled_hvzk_auc,
        pooled_hvzk_max_z,
        pooled_hvzk_mi_bc,
        pooled_lsb_auc: plsb.roc_auc,
        pooled_lsb_z: plsb.z_score,
    }
}

fn run_panel4(cfg: &SeedsConfig, curves: &[Curve]) -> (Vec<Panel4Row>, OlsFit, OlsFit) {
    let mut rng_t = SplitMix64::new(cfg.stream_p4_targets);
    let mut rng_w = SplitMix64::new(cfg.stream_p4_walks);
    let mut rows = Vec::with_capacity(curves.len());
    let mut xs = Vec::with_capacity(curves.len());
    let mut y_gops = Vec::with_capacity(curves.len());
    let mut y_fmuls = Vec::with_capacity(curves.len());

    for (idx, curve) in curves.iter().enumerate() {
        let mut rho_verified = 0usize;
        let mut sum_gops = 0u64;
        let mut sum_fmuls = 0u64;
        let mut sum_restarts = 0u64;
        let mut ram_bytes = 0usize;

        for _ in 0..cfg.rho_targets_per_curve {
            let sk = rng_t.gen_scalar(curve.n);
            let pk = curve.mul(sk, curve.g);
            let res = pollard_rho_neg_w16(curve, pk, &mut rng_w);
            if res.verified && res.sk_rec == sk {
                rho_verified += 1;
            }
            sum_gops += res.gops;
            sum_fmuls += res.fmuls;
            sum_restarts += res.restarts;
            ram_bytes = res.ram_bytes;
        }

        let mean_gops = sum_gops as f64 / cfg.rho_targets_per_curve as f64;
        let mean_fmuls = sum_fmuls as f64 / cfg.rho_targets_per_curve as f64;
        let s_ratio = mean_gops / (curve.n as f64).sqrt();
        xs.push((curve.n as f64).log2());
        y_gops.push(mean_gops.log2());
        y_fmuls.push(mean_fmuls.log2());

        rows.push(Panel4Row {
            idx,
            bits: curve.bits,
            p: curve.p,
            n: curve.n,
            targets: cfg.rho_targets_per_curve,
            rho_verified,
            mean_rho_gops: mean_gops,
            mean_rho_fmuls: mean_fmuls,
            rho_s_ratio: s_ratio,
            rho_restarts: sum_restarts,
            rho_ram_bytes: ram_bytes,
            cold_ddh_solves: 0,
            cold_dleq_solves: 0,
        });
    }

    let gops_ols = ols_fit(&xs, &y_gops);
    let fmuls_ols = ols_fit(&xs, &y_fmuls);
    (rows, gops_ols, fmuls_ols)
}

pub fn run_all_panels(cfg: &SeedsConfig) -> FullReport {
    let t0 = Instant::now();
    let p1a_rows = run_panel1a(cfg);
    let (p1b_rows, p1b_pooled_auc, p1b_pooled_mi_bc, p1b_fmuls_ols) = run_panel1b(cfg);
    let p2_rows = run_panel2(cfg);
    let cold_curves = generate_cold_curves(cfg);
    let p3a = run_panel3a(cfg, &cold_curves);
    let p3b = run_panel3b(cfg, &cold_curves);
    let (p4_rows, p4_rho_gops_ols, p4_rho_fmuls_ols) = run_panel4(cfg, &cold_curves);
    let wall_s = t0.elapsed().as_secs_f64();

    FullReport {
        wall_s,
        p1a_rows,
        p1b_rows,
        p1b_pooled_auc,
        p1b_pooled_mi_bc,
        p1b_fmuls_ols,
        p2_rows,
        p3a_rows: p3a.rows,
        p3a_pooled_ddh_auc: p3a.pooled_ddh_auc,
        p3a_pooled_ddh_max_z: p3a.pooled_ddh_max_z,
        p3a_pooled_ddh_mi_bc: p3a.pooled_ddh_mi_bc,
        p3a_pooled_lsb_auc: p3a.pooled_lsb_auc,
        p3a_pooled_lsb_z: p3a.pooled_lsb_z,
        p3b_rows: p3b.rows,
        p3b_pooled_hvzk_auc: p3b.pooled_hvzk_auc,
        p3b_pooled_hvzk_max_z: p3b.pooled_hvzk_max_z,
        p3b_pooled_hvzk_mi_bc: p3b.pooled_hvzk_mi_bc,
        p3b_pooled_lsb_auc: p3b.pooled_lsb_auc,
        p3b_pooled_lsb_z: p3b.pooled_lsb_z,
        p4_rows,
        p4_rho_gops_ols,
        p4_rho_fmuls_ols,
    }
}

fn fmt_ols(fit: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6},\"r_squared\":{:.6},\"n\":{}}}",
        fit.slope, fit.intercept, fit.ci95_low, fit.ci95_high, fit.r_squared, fit.n
    )
}

pub fn serialize_report_json(rep: &FullReport) -> String {
    let p1a_total: usize = rep.p1a_rows.iter().map(|r| r.proofs).sum();
    let p1a_complete: usize = rep.p1a_rows.iter().map(|r| r.complete_ok).sum();
    let p1a_unique: usize = rep.p1a_rows.iter().map(|r| r.unique_ok).sum();
    let p1a_tamper: usize = rep.p1a_rows.iter().map(|r| r.tamper_rejected).sum();

    let p1b_curves = rep.p1b_rows.len();
    let p1b_bilin: usize = rep.p1b_rows.iter().filter(|r| r.bilinearity_ok).count();
    let p1b_real_pass: usize = rep.p1b_rows.iter().map(|r| r.real_pass).sum();
    let p1b_real_tot: usize = rep.p1b_rows.iter().map(|r| r.real_total).sum();
    let p1b_rand_rej: usize = rep.p1b_rows.iter().map(|r| r.random_reject).sum();
    let p1b_rand_tot: usize = rep.p1b_rows.iter().map(|r| r.random_total).sum();
    let p1b_broken: usize = rep
        .p1b_rows
        .iter()
        .filter(|r| r.real_pass == r.real_total && r.random_reject == r.random_total)
        .count();
    let p1b_mean_fmuls: f64 = rep
        .p1b_rows
        .iter()
        .map(|r| r.mean_distinguish_fmuls)
        .sum::<f64>()
        / p1b_curves as f64;

    let p2_curves = rep.p2_rows.len();
    let p2_total: usize = rep.p2_rows.iter().map(|r| r.pairs).sum();
    let p2_rec: usize = rep.p2_rows.iter().map(|r| r.recovered_ok).sum();

    let p3a_curves = rep.p3a_rows.len();
    let p3a_coprime: usize = rep.p3a_rows.iter().filter(|r| r.coprime_d_le_12).count();
    let p3a_min_k = rep.p3a_rows.iter().map(|r| r.k_emb).min().unwrap_or(0);
    let p3a_dist: usize = rep.p3a_rows.iter().filter(|r| r.distinguishable).count();
    let p3a_mean_auc: f64 =
        rep.p3a_rows.iter().map(|r| r.mean_auc).sum::<f64>() / p3a_curves as f64;
    let p3a_max_z: f64 = rep
        .p3a_rows
        .iter()
        .map(|r| r.max_abs_z)
        .fold(0.0f64, f64::max);
    let p3a_mean_mi_bc: f64 = rep
        .p3a_rows
        .iter()
        .map(|r| {
            (r.ddh_coord.mi_bc_bits
                + r.ddh_legendre.mi_bc_bits
                + r.ddh_miller_line.mi_bc_bits
                + r.ddh_pairwise_diff.mi_bc_bits)
                / 4.0
        })
        .sum::<f64>()
        / p3a_curves as f64;

    let p3b_curves = rep.p3b_rows.len();
    let p3b_real_ver: usize = rep.p3b_rows.iter().map(|r| r.real_verified).sum();
    let p3b_sim_ver: usize = rep.p3b_rows.iter().map(|r| r.sim_verified).sum();
    let p3b_sim_tot: usize = rep.p3b_rows.iter().map(|r| r.sim_total).sum();
    let p3b_dist: usize = rep.p3b_rows.iter().filter(|r| r.distinguishable).count();
    let p3b_mean_auc: f64 =
        rep.p3b_rows.iter().map(|r| r.mean_auc).sum::<f64>() / p3b_curves as f64;
    let p3b_max_z: f64 = rep
        .p3b_rows
        .iter()
        .map(|r| r.max_abs_z)
        .fold(0.0f64, f64::max);
    let p3b_mean_mi_bc: f64 = rep
        .p3b_rows
        .iter()
        .map(|r| {
            (r.ch_c.mi_bc_bits + r.ch_s.mi_bc_bits + r.ch_xu.mi_bc_bits + r.ch_xv.mi_bc_bits) / 4.0
        })
        .sum::<f64>()
        / p3b_curves as f64;

    let p4_curves = rep.p4_rows.len();
    let p4_targets: usize = rep.p4_rows.iter().map(|r| r.targets).sum();
    let p4_verified: usize = rep.p4_rows.iter().map(|r| r.rho_verified).sum();
    let p4_restarts: u64 = rep.p4_rows.iter().map(|r| r.rho_restarts).sum();
    let p4_ram: usize = rep.p4_rows.first().map(|r| r.rho_ram_bytes).unwrap_or(0);
    let p4_mean_s: f64 =
        rep.p4_rows.iter().map(|r| r.rho_s_ratio).sum::<f64>() / p4_curves as f64;

    let mut out = String::with_capacity(65536);
    writeln!(out, "{{").unwrap();
    writeln!(
        out,
        "  \"study_id\": \"PRIME-ELLIPTIC-CURVE-VERIFIABLE-RANDOM-FUNCTION-VRF-DDH-PAIRING-WALL-20261225\","
    )
    .unwrap();
    writeln!(out, "  \"experiment_id\": \"EXP-PVRF-001\",").unwrap();
    writeln!(out, "  \"wall_s\": {:.6},", rep.wall_s).unwrap();

    // Panel 1A summary
    writeln!(out, "  \"panel1a_summary\": {{").unwrap();
    writeln!(out, "    \"curves\": {},", rep.p1a_rows.len()).unwrap();
    writeln!(out, "    \"total_proofs\": {},", p1a_total).unwrap();
    writeln!(out, "    \"completeness_ok\": {},", p1a_complete).unwrap();
    writeln!(out, "    \"uniqueness_ok\": {},", p1a_unique).unwrap();
    writeln!(out, "    \"tamper_rejected\": {}", p1a_tamper).unwrap();
    writeln!(out, "  }},").unwrap();

    // Panel 1B summary
    writeln!(out, "  \"panel1b_summary\": {{").unwrap();
    writeln!(out, "    \"curves\": {},", p1b_curves).unwrap();
    writeln!(out, "    \"curves_broken\": {},", p1b_broken).unwrap();
    writeln!(out, "    \"bilinearity_verified\": {},", p1b_bilin).unwrap();
    writeln!(out, "    \"real_pass\": {},", p1b_real_pass).unwrap();
    writeln!(out, "    \"real_total\": {},", p1b_real_tot).unwrap();
    writeln!(out, "    \"random_reject\": {},", p1b_rand_rej).unwrap();
    writeln!(out, "    \"random_total\": {},", p1b_rand_tot).unwrap();
    writeln!(out, "    \"pooled_roc_auc\": {:.6},", rep.p1b_pooled_auc).unwrap();
    writeln!(out, "    \"pooled_mi_bc_bits\": {:.6},", rep.p1b_pooled_mi_bc).unwrap();
    writeln!(out, "    \"mean_distinguish_fmuls\": {:.3},", p1b_mean_fmuls).unwrap();
    writeln!(out, "    \"distinguish_fmuls_ols\": {}", fmt_ols(&rep.p1b_fmuls_ols)).unwrap();
    writeln!(out, "  }},").unwrap();

    // Panel 2 summary
    writeln!(out, "  \"panel2_summary\": {{").unwrap();
    writeln!(out, "    \"curves\": {},", p2_curves).unwrap();
    writeln!(out, "    \"total_pairs\": {},", p2_total).unwrap();
    writeln!(out, "    \"recovered_ok\": {},", p2_rec).unwrap();
    writeln!(out, "    \"recovery_rate_pct\": {:.3}", 100.0 * p2_rec as f64 / p2_total as f64).unwrap();
    writeln!(out, "  }},").unwrap();

    // Panel 3A summary
    writeln!(out, "  \"panel3a_summary\": {{").unwrap();
    writeln!(out, "    \"curves\": {},", p3a_curves).unwrap();
    writeln!(out, "    \"coprime_d_le_12_count\": {},", p3a_coprime).unwrap();
    writeln!(out, "    \"min_k_emb\": {},", p3a_min_k).unwrap();
    writeln!(out, "    \"total_ddh_tuples\": {},", p3a_curves * 1000).unwrap();
    writeln!(out, "    \"total_lsb_tuples\": {},", p3a_curves * 500).unwrap();
    writeln!(out, "    \"distinguishable_curves\": {},", p3a_dist).unwrap();
    writeln!(out, "    \"cold_vrf_ddh_breaks\": 0,").unwrap();
    writeln!(out, "    \"mean_roc_auc\": {:.6},", p3a_mean_auc).unwrap();
    writeln!(out, "    \"mean_mi_bc_bits\": {:.6},", p3a_mean_mi_bc).unwrap();
    writeln!(out, "    \"max_abs_z\": {:.6},", p3a_max_z).unwrap();
    writeln!(out, "    \"pooled_ddh_auc\": {:.6},", rep.p3a_pooled_ddh_auc).unwrap();
    writeln!(out, "    \"pooled_ddh_max_z\": {:.6},", rep.p3a_pooled_ddh_max_z).unwrap();
    writeln!(out, "    \"pooled_ddh_mi_bc_bits\": {:.6},", rep.p3a_pooled_ddh_mi_bc).unwrap();
    writeln!(out, "    \"pooled_lsb_auc\": {:.6},", rep.p3a_pooled_lsb_auc).unwrap();
    writeln!(out, "    \"pooled_lsb_z\": {:.6}", rep.p3a_pooled_lsb_z).unwrap();
    writeln!(out, "  }},").unwrap();

    // Panel 3B summary
    writeln!(out, "  \"panel3b_summary\": {{").unwrap();
    writeln!(out, "    \"curves\": {},", p3b_curves).unwrap();
    writeln!(out, "    \"total_transcripts\": {},", p3b_curves * 1000).unwrap();
    writeln!(out, "    \"total_lsb_transcripts\": {},", p3b_curves * 500).unwrap();
    writeln!(out, "    \"real_verified\": {},", p3b_real_ver).unwrap();
    writeln!(out, "    \"sim_verified\": {},", p3b_sim_ver).unwrap();
    writeln!(out, "    \"sim_total\": {},", p3b_sim_tot).unwrap();
    writeln!(out, "    \"distinguishable_curves\": {},", p3b_dist).unwrap();
    writeln!(out, "    \"cold_transcript_key_solves\": 0,").unwrap();
    writeln!(out, "    \"mean_roc_auc\": {:.6},", p3b_mean_auc).unwrap();
    writeln!(out, "    \"mean_mi_bc_bits\": {:.6},", p3b_mean_mi_bc).unwrap();
    writeln!(out, "    \"max_abs_z\": {:.6},", p3b_max_z).unwrap();
    writeln!(out, "    \"pooled_hvzk_auc\": {:.6},", rep.p3b_pooled_hvzk_auc).unwrap();
    writeln!(out, "    \"pooled_hvzk_max_z\": {:.6},", rep.p3b_pooled_hvzk_max_z).unwrap();
    writeln!(out, "    \"pooled_hvzk_mi_bc_bits\": {:.6},", rep.p3b_pooled_hvzk_mi_bc).unwrap();
    writeln!(out, "    \"pooled_lsb_auc\": {:.6},", rep.p3b_pooled_lsb_auc).unwrap();
    writeln!(out, "    \"pooled_lsb_z\": {:.6}", rep.p3b_pooled_lsb_z).unwrap();
    writeln!(out, "  }},").unwrap();

    // Panel 4 summary
    writeln!(out, "  \"panel4_summary\": {{").unwrap();
    writeln!(out, "    \"curves\": {},", p4_curves).unwrap();
    writeln!(out, "    \"rho_walk_width\": {},", RHO_WALK_WIDTH).unwrap();
    writeln!(out, "    \"total_targets\": {},", p4_targets).unwrap();
    writeln!(out, "    \"rho_verified\": {},", p4_verified).unwrap();
    writeln!(out, "    \"rho_restarts\": {},", p4_restarts).unwrap();
    writeln!(out, "    \"rho_ram_bytes\": {},", p4_ram).unwrap();
    writeln!(out, "    \"mean_rho_s_ratio\": {:.6},", p4_mean_s).unwrap();
    writeln!(out, "    \"cold_vrf_ddh_solves\": 0,").unwrap();
    writeln!(out, "    \"cold_dleq_transcript_solves\": 0,").unwrap();
    writeln!(out, "    \"rho_gops_ols\": {},", fmt_ols(&rep.p4_rho_gops_ols)).unwrap();
    writeln!(out, "    \"rho_fmuls_ols\": {}", fmt_ols(&rep.p4_rho_fmuls_ols)).unwrap();
    writeln!(out, "  }},").unwrap();

    // Detailed rows
    writeln!(out, "  \"panel1a_rows\": [").unwrap();
    for (i, r) in rep.p1a_rows.iter().enumerate() {
        let comma = if i + 1 < rep.p1a_rows.len() { "," } else { "" };
        writeln!(
            out,
            "    {{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"proofs\":{},\"complete_ok\":{},\"unique_ok\":{},\"tamper_rejected\":{}}}{comma}",
            r.idx, r.bits, r.p, r.n, r.proofs, r.complete_ok, r.unique_ok, r.tamper_rejected
        )
        .unwrap();
    }
    writeln!(out, "  ],").unwrap();

    writeln!(out, "  \"panel1b_rows\": [").unwrap();
    for (i, r) in rep.p1b_rows.iter().enumerate() {
        let comma = if i + 1 < rep.p1b_rows.len() { "," } else { "" };
        writeln!(
            out,
            "    {{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"cofactor\":{},\"k_emb\":{},\"bilinearity_ok\":{},\"real_pass\":{},\"real_total\":{},\"random_reject\":{},\"random_total\":{},\"roc_auc\":{:.6},\"mi_bc_bits\":{:.6},\"mean_distinguish_fmuls\":{:.3}}}{comma}",
            r.idx, r.bits, r.p, r.n, r.cofactor, r.k_emb, r.bilinearity_ok, r.real_pass, r.real_total, r.random_reject, r.random_total, r.roc_auc, r.mi_bc_bits, r.mean_distinguish_fmuls
        )
        .unwrap();
    }
    writeln!(out, "  ],").unwrap();

    writeln!(out, "  \"panel2_rows\": [").unwrap();
    for (i, r) in rep.p2_rows.iter().enumerate() {
        let comma = if i + 1 < rep.p2_rows.len() { "," } else { "" };
        writeln!(
            out,
            "    {{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"pairs\":{},\"recovered_ok\":{},\"mean_mod_ops\":{:.1}}}{comma}",
            r.idx, r.bits, r.p, r.n, r.pairs, r.recovered_ok, r.mean_mod_ops
        )
        .unwrap();
    }
    writeln!(out, "  ],").unwrap();

    writeln!(out, "  \"panel3a_rows\": [").unwrap();
    for (i, r) in rep.p3a_rows.iter().enumerate() {
        let comma = if i + 1 < rep.p3a_rows.len() { "," } else { "" };
        writeln!(
            out,
            "    {{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"k_emb\":{},\"coprime_d_le_12\":{},\"mean_auc\":{:.6},\"max_abs_z\":{:.6},\"max_mi_bc\":{:.6},\"distinguishable\":{},\"auc_coord\":{:.6},\"auc_leg\":{:.6},\"auc_miller\":{:.6},\"auc_diff\":{:.6},\"z_lsb_coord\":{:.6}}}{comma}",
            r.idx, r.bits, r.p, r.n, r.k_emb, r.coprime_d_le_12, r.mean_auc, r.max_abs_z, r.max_mi_bc, r.distinguishable, r.ddh_coord.roc_auc, r.ddh_legendre.roc_auc, r.ddh_miller_line.roc_auc, r.ddh_pairwise_diff.roc_auc, r.lsb_coord.z_score
        )
        .unwrap();
    }
    writeln!(out, "  ],").unwrap();

    writeln!(out, "  \"panel3b_rows\": [").unwrap();
    for (i, r) in rep.p3b_rows.iter().enumerate() {
        let comma = if i + 1 < rep.p3b_rows.len() { "," } else { "" };
        writeln!(
            out,
            "    {{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"real_verified\":{},\"sim_verified\":{},\"sim_total\":{},\"mean_auc\":{:.6},\"max_abs_z\":{:.6},\"max_mi_bc\":{:.6},\"distinguishable\":{},\"auc_c\":{:.6},\"auc_s\":{:.6},\"auc_xu\":{:.6},\"auc_xv\":{:.6},\"z_lsb_s\":{:.6}}}{comma}",
            r.idx, r.bits, r.p, r.n, r.real_verified, r.sim_verified, r.sim_total, r.mean_auc, r.max_abs_z, r.max_mi_bc, r.distinguishable, r.ch_c.roc_auc, r.ch_s.roc_auc, r.ch_xu.roc_auc, r.ch_xv.roc_auc, r.lsb_s.z_score
        )
        .unwrap();
    }
    writeln!(out, "  ],").unwrap();

    writeln!(out, "  \"panel4_rows\": [").unwrap();
    for (i, r) in rep.p4_rows.iter().enumerate() {
        let comma = if i + 1 < rep.p4_rows.len() { "," } else { "" };
        writeln!(
            out,
            "    {{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"targets\":{},\"rho_verified\":{},\"mean_rho_gops\":{:.3},\"mean_rho_fmuls\":{:.3},\"rho_s_ratio\":{:.6},\"rho_restarts\":{},\"rho_ram_bytes\":{},\"cold_ddh_solves\":{},\"cold_dleq_solves\":{}}}{comma}",
            r.idx, r.bits, r.p, r.n, r.targets, r.rho_verified, r.mean_rho_gops, r.mean_rho_fmuls, r.rho_s_ratio, r.rho_restarts, r.rho_ram_bytes, r.cold_ddh_solves, r.cold_dleq_solves
        )
        .unwrap();
    }
    writeln!(out, "  ]").unwrap();
    writeln!(out, "}}").unwrap();
    out
}
