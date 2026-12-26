#![forbid(unsafe_code)]

mod ec;
mod ipa;
mod panels;
mod prng;
mod stats;

use prng::SeedsManifest;
use std::env;
use std::fs;
use std::path::Path;

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;

    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args.get(i).cloned();
            }
            "--out" => {
                i += 1;
                out_path = args.get(i).cloned();
            }
            other => {
                eprintln!("unknown argument: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }

    let seeds_file = seeds_path.unwrap_or_else(|| {
        "research/prime_field_bulletproofs_ipa_folding_binding_ec_20261225/SEEDS.json".to_string()
    });
    let out_file = out_path.unwrap_or_else(|| {
        "benchmarks/20261225-prime-bulletproofs-ipa-folding-binding-ec/results.json".to_string()
    });

    let src = fs::read_to_string(&seeds_file)
        .unwrap_or_else(|e| panic!("failed to read seeds file {seeds_file}: {e}"));
    let seeds = SeedsManifest::parse(&src).unwrap_or_else(|e| panic!("invalid SEEDS.json: {e}"));

    let results = panels::run_all_panels(&seeds);
    let json = panels::serialize_results_json(&results);

    if let Some(parent) = Path::new(&out_file).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
    }
    fs::write(&out_file, &json)
        .unwrap_or_else(|e| panic!("failed to write results to {out_file}: {e}"));

    println!(
        "Wave 107D ({}) complete: P1 {}/{} honest & {}/{}/{} tamper-rej | P2 {}/{} forged & {}/{} extracted | P3A sub_rho={}/{} cold_forged={}/{} leak_curves={}/{} mean_AUC={:.4} max_MI={:.6}b max_|Z|={:.3} | P3B {}/{} tight ECDLP | P4 rho {}/{} (OLS {:.4}, {} B) vs MITM {}/{} (OLS {:.4}, max {} B)",
        results.experiment_id,
        results.panel1.honest_verified,
        results.panel1.total_instances,
        results.panel1.tamper_a0_rejected,
        results.panel1.tamper_lj_rejected,
        results.panel1.tamper_c_rejected,
        results.panel2.forged_ipa_accepted,
        results.panel2.total_trials,
        results.panel2.fork_relation_extracted,
        results.panel2.total_trials,
        results.panel3a.sub_rho_relations_found,
        results.panel3a.num_curves,
        results.panel3a.cold_forged_ipa_curves,
        results.panel3a.num_curves,
        results.panel3a.leaking_curves_total,
        results.panel3a.num_curves,
        results.panel3a.mean_pooled_auc,
        results.panel3a.max_mi_bc_bits,
        results.panel3a.max_abs_curve_z,
        results.panel3b.ecdlp_recovered,
        results.panel3b.total_trials,
        results.panel4.rho_verified,
        results.panel4.rho_targets_total,
        results.panel4.rho_ols.slope,
        results.panel4.rho_ram_bytes,
        results.panel4.mitm_ecdlp_verified,
        results.panel4.mitm_curves_total,
        results.panel4.mitm_ols.slope,
        results.panel4.mitm_max_ram_bytes,
    );
}

#[cfg(test)]
mod tests {
    use super::ec::{
        generate_prime_order_curve, mitm_multiscalar_relation, mod_add, mod_inv, mod_mul, mod_neg,
        mod_sub, pollard_rho_w16_neg, Point,
    };
    use super::ipa::{
        bootle_groth_fork_extract, forge_trapdoor_witness, inner_product_mod, ipa_prove,
        ipa_verify, pedersen_commit, vandermonde_weights, IpaBasis,
    };
    use super::prng::SplitMix64;

    #[test]
    fn test_curve_group_and_jac_parity() {
        let mut rng = SplitMix64::new(42);
        let c = generate_prime_order_curve(13, &mut rng);
        assert!(c.is_on_curve(c.generator));
        assert!(c.mul(c.generator, c.order).is_inf());
        let p5 = c.mul(c.generator, 5);
        let p7 = c.mul(c.generator, 7);
        let p12 = c.mul(c.generator, 12);
        assert_eq!(c.add(p5, p7), p12);
    }

    #[test]
    fn test_ipa_completeness_and_tamper_rejection() {
        let mut rng = SplitMix64::new(1074);
        let c = generate_prime_order_curve(14, &mut rng);
        let ord = c.order;
        for &n in &[4usize, 8, 16] {
            let pts = c.nums_basis(999 + n as u64, 2 * n + 1);
            let basis = IpaBasis {
                g: pts[..n].to_vec(),
                h: pts[n..2 * n].to_vec(),
                u: pts[2 * n],
            };
            let a: Vec<u64> = (0..n).map(|_| rng.gen_nonzero_mod(ord)).collect();
            let b: Vec<u64> = (0..n).map(|_| rng.gen_nonzero_mod(ord)).collect();
            let ip = inner_product_mod(&a, &b, ord);

            let (commit, proof, _) = ipa_prove(&c, &basis, &a, &b, ip);
            assert_eq!(proof.l_vec.len() + proof.r_vec.len(), 2 * n.trailing_zeros() as usize);
            assert!(ipa_verify(&c, &basis, commit, ip, &proof));

            let mut bad_a0 = proof.clone();
            bad_a0.a0 = mod_add(bad_a0.a0, 1, ord);
            assert!(!ipa_verify(&c, &basis, commit, ip, &bad_a0));

            let mut bad_l = proof.clone();
            bad_l.l_vec[0] = c.add(bad_l.l_vec[0], c.generator);
            assert!(!ipa_verify(&c, &basis, commit, ip, &bad_l));

            let bad_c = mod_add(ip, 1, ord);
            assert!(!ipa_verify(&c, &basis, commit, bad_c, &proof));
        }
    }

    #[test]
    fn test_trapdoor_forgery_and_bootle_groth_fork_extractor() {
        let mut rng = SplitMix64::new(2026);
        let c = generate_prime_order_curve(14, &mut rng);
        let ord = c.order;
        let n = 4usize;

        let w: Vec<u64> = (0..n).map(|_| rng.gen_nonzero_mod(ord)).collect();
        let v: Vec<u64> = (0..n).map(|_| rng.gen_nonzero_mod(ord)).collect();
        let u_dl = rng.gen_nonzero_mod(ord);
        let basis = IpaBasis {
            g: w.iter().map(|&wi| c.mul(c.generator, wi)).collect(),
            h: v.iter().map(|&vi| c.mul(c.generator, vi)).collect(),
            u: c.mul(c.generator, u_dl),
        };

        let a: Vec<u64> = (0..n).map(|_| rng.gen_nonzero_mod(ord)).collect();
        let b: Vec<u64> = (0..n).map(|_| rng.gen_nonzero_mod(ord)).collect();
        let c_true = inner_product_mod(&a, &b, ord);
        let c_fake = mod_add(c_true, 7, ord);
        let commit_c = pedersen_commit(&c, &basis, &a, &b);

        let a_fake = forge_trapdoor_witness(ord, &w, &a, &b, c_fake).unwrap();
        assert_ne!(a_fake, a);
        assert_eq!(pedersen_commit(&c, &basis, &a_fake, &b), commit_c);
        assert_eq!(inner_product_mod(&a_fake, &b, ord), c_fake);

        let (commit_f, proof_f, _) = ipa_prove(&c, &basis, &a_fake, &b, c_fake);
        assert_eq!(commit_f, commit_c);
        assert!(ipa_verify(&c, &basis, commit_c, c_fake, &proof_f));

        // Verify exact Vandermonde weights identity
        let xs = [2u64, 3, 5];
        let lam = vandermonde_weights(ord, xs);
        let mut s_u = 0u64;
        let mut s_1 = 0u64;
        let mut s_uinv = 0u64;
        for r in 0..3 {
            let u = mod_mul(xs[r], xs[r], ord);
            let uinv = mod_inv(u, ord).unwrap();
            s_u = mod_add(s_u, mod_mul(lam[r], u, ord), ord);
            s_1 = mod_add(s_1, lam[r], ord);
            s_uinv = mod_add(s_uinv, mod_mul(lam[r], uinv, ord), ord);
        }
        assert_eq!(s_u, 0);
        assert_eq!(s_1, 1);
        assert_eq!(s_uinv, 0);

        let xs_rounds = [[2u64, 3, 5], [7u64, 11, 13]];
        let (e1, _) = bootle_groth_fork_extract(ord, &a, &b, &xs_rounds, 0);
        let (e2, _) = bootle_groth_fork_extract(ord, &a_fake, &b, &xs_rounds, 0);
        assert_eq!(e1, a);
        assert_eq!(e2, a_fake);
        let delta: Vec<u64> = e1.iter().zip(e2.iter()).map(|(&x, &y)| mod_sub(x, y, ord)).collect();
        assert!(delta.iter().any(|&d| d != 0));
        assert!(c.msm(&delta, &basis.g).is_inf());
    }

    #[test]
    fn test_tight_dl_relation_to_ecdlp_and_rho() {
        let mut rng = SplitMix64::new(777);
        let c = generate_prime_order_curve(12, &mut rng);
        let ord = c.order;
        let k_true = rng.gen_nonzero_mod(ord);
        let q = c.mul(c.generator, k_true);

        // Pollard rho
        let rho = pollard_rho_w16_neg(&c, q, &mut rng);
        assert!(rho.verified);
        assert_eq!(rho.k, k_true);
        assert!(rho.ram_bytes < 1024);

        // Tight DL-Relation -> ECDLP reduction
        let mut alpha = [0u64; 4];
        let mut beta = [0u64; 4];
        let mut gens = [Point::Inf; 4];
        for i in 0..4 {
            alpha[i] = rng.gen_nonzero_mod(ord);
            beta[i] = rng.gen_nonzero_mod(ord);
            gens[i] = c.add(c.mul(c.generator, alpha[i]), c.mul(q, beta[i]));
        }
        let rel = mitm_multiscalar_relation(&c, &gens, &mut rng);
        assert!(rel.verified);
        let mut num_a = 0u64;
        let mut den_b = 0u64;
        for i in 0..4 {
            num_a = mod_add(num_a, mod_mul(rel.delta[i], alpha[i], ord), ord);
            den_b = mod_add(den_b, mod_mul(rel.delta[i], beta[i], ord), ord);
        }
        assert_ne!(den_b, 0);
        let k_rec = mod_mul(mod_neg(num_a, ord), mod_inv(den_b, ord).unwrap(), ord);
        assert_eq!(k_rec, k_true);
    }
}
