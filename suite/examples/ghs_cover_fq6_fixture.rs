//! GHS cover-and-decomposition over `F_{p^6}` — lever 6, study
//! `ghs-cover-fq6-20261208`.
//!
//! Constructs the Gaudry–Hess–Smart genus-3 hyperelliptic cover `H / F_{p^2}`
//! of a Scholten-form elliptic curve `E : y² = x(x−α)(x−α^{p²})` over
//! `F_{p^6}`, runs every exact check on toy parameters, measures the
//! constructor cost, estimates the density of curves admitting the cover, and
//! writes a reproducible fixture of instances (with their checks) that lever 7
//! consumes.
//!
//! ```sh
//! cargo run --release --example ghs_cover_fq6_fixture
//! ```
//!
//! No speed claim. Exploratory, `[pcc:unverified]` until an independent
//! verifier recomputes the checks.

use std::fs;
use std::time::Instant;

use num_bigint::BigUint;
use rand::rngs::StdRng;
use rand::SeedableRng;
use serde_json::json;

use cryptanalysis_suite::highgenus::ghs_cover::{admits_cover_fraction, GhsCoverFq6};

fn main() {
    // Deterministic master seed so the fixture is reproducible.
    let mut rng = StdRng::seed_from_u64(0x6768_735f_6671_3620); // "ghs_fq6 "
    let planted_d = BigUint::from(0x0123_4567_89ab_cdefu64);

    let mut instances = Vec::new();
    let mut all_pass = true;

    // A handful of instances per toy prime (kept small: < 64 KiB fixture).
    let plan: &[(u64, usize)] = &[(5, 6), (7, 4), (11, 2)];
    let mut cost_rows = Vec::new();

    for &(p, count) in plan {
        let mut built = 0usize;
        let mut total_secs = 0f64;
        while built < count {
            let t0 = Instant::now();
            let cover = match GhsCoverFq6::random(p, 128, &mut rng) {
                Ok(c) => c,
                Err(_) => continue,
            };
            let checks = cover.checks(&planted_d, &mut rng);
            let emc = cover.explicit_model_check();
            let dt = t0.elapsed().as_secs_f64();
            total_secs += dt;
            built += 1;

            let ok = checks.frobenius_structure_ok
                && checks.orbit_size_three
                && checks.genus == 3
                && checks.hyperelliptic
                && checks.cover_degree == 4
                && checks.order_e_fp6 == checks.order_jac_h_fp2
                && checks.divides
                && checks.l_poly_available
                && checks.weil_restriction_l_poly_matches
                && checks.dlp_roundtrip_ok
                && emc.coeffs_in_fp2
                && emc.matches;
            all_pass &= ok;

            instances.push(json!({
                "p": p,
                "field": "F_p^6 = F_p[x]/(pi6)",
                "pi6_coeffs_ascending": cover.modulus_coeffs(),
                "alpha_coeffs_ascending": cover.alpha_coeffs(),
                "frobenius_orbit_coeffs": cover.orbit_coeffs(),
                "E": "y^2 = x (x - alpha0) (x - alpha1), alpha1 = alpha0^(p^2)",
                "H": "genus-3 hyperelliptic over F_p^2, Jac(H) ~ Res_{F_p^6/F_p^2}(E)",
                "checks": {
                    "frobenius_structure_ok": checks.frobenius_structure_ok,
                    "orbit_size_three": checks.orbit_size_three,
                    "genus": checks.genus,
                    "hyperelliptic": checks.hyperelliptic,
                    "cover_degree": checks.cover_degree,
                    "order_E_Fp6": checks.order_e_fp6.to_string(),
                    "order_Jac_H_Fp2": checks.order_jac_h_fp2.to_string(),
                    "order_E_divides_order_Jac": checks.divides,
                    "dlp_transfer_roundtrip_ok": checks.dlp_roundtrip_ok,
                    "explicit_model_coeffs_in_Fp2": emc.coeffs_in_fp2,
                    "H_Fp2_finite_count": emc.h_fp2_finite,
                    "H_Fp2_finite_predicted": emc.h_fp2_finite_predicted,
                    "H_Fp2_count_matches": emc.matches,
                    "all_pass": ok
                }
            }));
        }
        cost_rows.push((p, count, total_secs, total_secs / count as f64));
        println!(
            "p={p:>2}: built {count} instances, {:.4}s total, {:.4}s/instance",
            total_secs,
            total_secs / count as f64
        );
    }

    // Density: fraction of Scholten-rooted curves admitting the cover (orbit
    // of size 3). The construction fixes s = r^{p^2}, so this is the fraction
    // of random r whose Frobenius orbit is genuinely cubic (not in F_{p^2}).
    let mut density_rows = Vec::new();
    for &p in &[5u64, 7, 11] {
        let (adm, n) = admits_cover_fraction(p, 2000, &mut rng).expect("density");
        let frac = adm as f64 / n as f64;
        density_rows.push(json!({
            "p": p,
            "sampled": n,
            "admitting_cover": adm,
            "fraction": frac,
            "note": "fraction of random alpha in F_p^6 with a genuine size-3 Frobenius orbit (1 - p^{-4} expected)"
        }));
        println!("p={p:>2}: cover-admitting fraction = {adm}/{n} = {frac:.6}");
    }

    let doc = json!({
        "study": "ghs-cover-fq6-20261208",
        "lever": "6 of 8 — GHS covers for Vitse-Joux cover-and-decomposition over F_{q^6}",
        "construction": {
            "E": "y^2 = x (x - alpha) (x - alpha^{p^2}) over F_p^6 (Scholten form)",
            "H": "normalization of fibre product C0 x_{P1} C1 x_{P1} C2 over the x-line, over F_p^2",
            "genus": 3,
            "hyperelliptic": true,
            "cover_degree_H_to_E": 4,
            "jacobian_decomposition": "Jac(H) ~ E x E^sigma x E^{sigma^2} = Res_{F_p^6/F_p^2}(E)",
            "divisibility": "#E(F_p^6) = #Jac(H)(F_p^2)",
            "sources": "Joux-Vitse Eurocrypt 2012; Gaudry-Hess-Smart; Diem; Momose-Chao (Scholten forms); Theriault",
            "derivation": "genus/hyperelliptic via Riemann-Hurwitz on the (Z/2)^3 cover (recomputed per instance); see suite/src/highgenus/ghs_cover.rs",
            "explicit_model": "F_p^2-rational symmetric-model (R1-R3 elimination): G2=sum g_i, G2b=sum_{i<j} g_i g_j, N=prod(x-alpha_i), all coeffs in F_p^2; plane model Phi(x,Y)=(((Y^2-G2)/2)^2-G2b)^2-4Y^2 x^3 N^2; finite #H(F_p^2) checked = p^2 (Weil-restriction trace-0 count, one point at infinity)"
        },
        "deferred": "the Y^2=f(t) hyperelliptic Weierstrass reduction (rational parametrisation of the genus-0 quotient Q + exact infinity/singular corrections, both to be count-checked) and a Mumford-arithmetic DLP round-trip on the genus-3 Jacobian; the explicit F_p^2-rational model and its finite point count are DONE this session, but the model is NOT yet native-engine-ready",
        "all_instances_pass": all_pass,
        "instances": instances,
        "density": density_rows,
        "pcc": "[pcc:unverified]"
    });

    let dir = "docs/highgenus/evidence/ghs-cover-fq6-20261208";
    fs::create_dir_all(dir).expect("mkdir evidence");
    let path = format!("{dir}/fixtures.json");
    let text = serde_json::to_string_pretty(&doc).expect("json");
    fs::write(&path, &text).expect("write fixture");
    println!(
        "\nWrote {} ({} bytes). all_instances_pass = {}",
        path,
        text.len(),
        all_pass
    );
    assert!(all_pass, "every fixture instance must pass all checks");
}
