//! Frozen EXP-HUS-HE-003 local development panel. No performance claim.
use cryptanalysis_suite::highgenus::ext::Fq;
use cryptanalysis_suite::highgenus::fp::Fp;
use cryptanalysis_suite::highgenus::instances::cartier_manin_profile;
use cryptanalysis_suite::highgenus::jacobi::{jacobian_order, JacobiSumCurve};
use cryptanalysis_suite::highgenus::poly::Poly;
use num_traits::ToPrimitive;
use serde_json::json;
use sha2::{Digest, Sha256};

fn count_points(f: &Poly, p: u64, degree: usize) -> i64 {
    let field = Fp::new(p).unwrap();
    let modulus = Poly::all_monic_irreducibles(degree, &field).remove(0);
    let extension = Fq::new(field, modulus);
    let q = p.pow(degree as u32);
    let mut n = q as i64 + 1;
    for mut code in 0..q {
        let mut digits = Vec::with_capacity(degree);
        for _ in 0..degree {
            digits.push(code % p);
            code /= p;
        }
        let x = Poly::from_coeffs(digits, &field);
        let mut y2 = Poly::zero();
        for &coeff in f.c.iter().rev() {
            y2 = extension.add(&extension.mul(&y2, &x), &Poly::constant(coeff));
        }
        if !y2.is_zero() {
            n += if extension.is_square(&y2) { 1 } else { -1 };
        }
    }
    n
}

fn l_mod_p_from_counts(f: &Poly, p: u64, genus: usize) -> Vec<u64> {
    let mut a = vec![1i64];
    let sums: Vec<i64> = (1..=genus)
        .map(|n| count_points(f, p, n) - p.pow(n as u32) as i64 - 1)
        .collect();
    for n in 1..=genus {
        let value: i64 = (1..=n).map(|k| sums[k - 1] * a[n - k]).sum();
        assert_eq!(value % n as i64, 0, "Newton identity not integral");
        a.push(value / n as i64);
    }
    a.into_iter()
        .map(|v| v.rem_euclid(p as i64) as u64)
        .collect()
}

fn panel_curves(genus: usize, field: &Fp) -> Vec<Poly> {
    let degree = 2 * genus + 1;
    let p = field.p_small();
    let mut curves = Vec::new();
    for mut code in 0..p.pow(degree as u32) {
        let mut coeffs = Vec::with_capacity(degree + 1);
        for _ in 0..degree {
            coeffs.push(code % p);
            code /= p;
        }
        coeffs.push(1);
        let f = Poly::from_coeffs(coeffs, field);
        if f.is_squarefree(field) {
            curves.push(f);
        }
        if curves.len() == 3 {
            break;
        }
    }
    assert_eq!(
        curves.len(),
        3,
        "panel did not find three squarefree curves"
    );
    curves
}

fn seeded_curves(genus: usize, field: &Fp, existing: &[Poly]) -> Vec<(u64, Poly)> {
    let p = field.p_small();
    let mut out = Vec::new();
    for candidate in 0..10000u64 {
        let mut coeffs = Vec::new();
        for j in 0..(2 * genus + 1) {
            let tag = format!("EXP-HUS-HE-003-extension-v1|g={genus}|p={p}|c={candidate}|j={j}");
            let digest = Sha256::digest(tag.as_bytes());
            let mut bytes = [0u8; 8];
            bytes.copy_from_slice(&digest[..8]);
            coeffs.push(u64::from_le_bytes(bytes) % p);
        }
        coeffs.push(1);
        let f = Poly::from_coeffs(coeffs, field);
        if f.is_squarefree(field)
            && !existing.iter().any(|x| x.c == f.c)
            && !out.iter().any(|(_, x): &(u64, Poly)| x.c == f.c)
        {
            out.push((candidate, f));
        }
        if out.len() == 3 {
            return out;
        }
    }
    panic!("seeded panel exhausted candidate cap");
}

fn run_extension() {
    let mut rows = Vec::new();
    for (genus, p, seeded) in [
        (4usize, 3u64, false),
        (4, 5, false),
        (4, 7, true),
        (2, 11, true),
    ] {
        let field = Fp::new(p).unwrap();
        let lexical = panel_curves(genus, &field);
        for (index, f) in lexical.iter().enumerate() {
            let profile = cartier_manin_profile(f, &field).unwrap();
            let reference = l_mod_p_from_counts(f, p, genus);
            let reference_p_rank = reference.iter().rposition(|&x| x != 0).unwrap_or(0);
            assert_eq!(
                profile.l_mod_p, reference,
                "L mod p: g={genus} p={p} i={index}"
            );
            assert_eq!(
                profile.p_rank, reference_p_rank,
                "p-rank: g={genus} p={p} i={index}"
            );
            rows.push(json!({"kind":"lex","genus":genus,"p":p,"index":index,
                "f":f.c,"one_step_rank":profile.one_step_rank,"p_rank":profile.p_rank,
                "l_mod_p":profile.l_mod_p,"reference_l_mod_p":reference,"pass":true}));
        }
        if seeded {
            for (index, (candidate, f)) in seeded_curves(genus, &field, &lexical).iter().enumerate()
            {
                let profile = cartier_manin_profile(f, &field).unwrap();
                let reference = l_mod_p_from_counts(f, p, genus);
                let reference_p_rank = reference.iter().rposition(|&x| x != 0).unwrap_or(0);
                assert_eq!(
                    profile.l_mod_p, reference,
                    "L mod p: g={genus} p={p} c={candidate}"
                );
                assert_eq!(
                    profile.p_rank, reference_p_rank,
                    "p-rank: g={genus} p={p} c={candidate}"
                );
                rows.push(json!({"kind":"seeded","genus":genus,"p":p,"index":index,
                    "candidate":candidate,"f":f.c,"one_step_rank":profile.one_step_rank,
                    "p_rank":profile.p_rank,"l_mod_p":profile.l_mod_p,
                    "reference_l_mod_p":reference,"pass":true}));
            }
        }
    }
    let field = Fp::new(19).unwrap();
    let f = Poly::from_coeffs(vec![1, 0, 0, 0, 0, 0, 0, 0, 0, 1], &field);
    let profile = cartier_manin_profile(&f, &field).unwrap();
    let order = jacobian_order(&JacobiSumCurve::PowerSum { m: 2, n: 9, a: 1 }, 19).unwrap();
    let order_mod_p = (&order % 19u64).to_u64().unwrap();
    let l_at_one_mod_p = profile.l_mod_p.iter().sum::<u64>() % 19;
    assert_eq!(l_at_one_mod_p, order_mod_p, "Jacobi L(1) mod 19");
    rows.push(json!({"kind":"jacobi_l1_only","genus":4,"p":19,"f":f.c,
        "one_step_rank":profile.one_step_rank,"p_rank":profile.p_rank,
        "l_mod_p":profile.l_mod_p,"jacobian_order":order.to_string(),
        "l_at_one_mod_p":l_at_one_mod_p,"order_mod_p":order_mod_p,"pass":true}));
    let field = Fp::new(3).unwrap();
    let nilpotent =
        cartier_manin_profile(&Poly::from_coeffs(vec![1, 0, 0, 0, 0, 1], &field), &field).unwrap();
    let ordinary =
        cartier_manin_profile(&Poly::from_coeffs(vec![0, 1, 0, 0, 0, 1], &field), &field).unwrap();
    assert_eq!((nilpotent.one_step_rank, nilpotent.p_rank), (1, 0));
    assert_eq!((ordinary.one_step_rank, ordinary.p_rank), (2, 2));
    let genus1_rejected =
        cartier_manin_profile(&Poly::from_coeffs(vec![1, 0, 0, 1], &field), &field).is_err();
    let singular_rejected =
        cartier_manin_profile(&Poly::from_coeffs(vec![0, 0, 0, 0, 0, 1], &field), &field).is_err();
    assert!(genus1_rejected && singular_rejected);
    assert_eq!(rows.len(), 19);
    println!(
        "{}",
        json!({"schema":"cartier-manin-extension/v1","protocol":"EXP-HUS-HE-003-extension",
        "rows":rows,"controls":{"nilpotent":true,"ordinary":true,
        "genus1_rejected":genus1_rejected,"singular_rejected":singular_rejected},
        "verdict":"PASS_EXTENSION"})
    );
}

fn g2_seeded_panel(field: &Fp) -> Vec<(u64, Poly)> {
    let p = field.p_small();
    let mut out = Vec::new();
    for candidate in 0..10000u64 {
        let mut coeffs = Vec::new();
        for j in 0..5 {
            let tag = format!("EXP-HUS-HE-003-g2-panel-v1|g=2|p={p}|c={candidate}|j={j}");
            let digest = Sha256::digest(tag.as_bytes());
            let mut bytes = [0u8; 8];
            bytes.copy_from_slice(&digest[..8]);
            coeffs.push(u64::from_le_bytes(bytes) % p);
        }
        coeffs.push(1);
        let f = Poly::from_coeffs(coeffs, field);
        if f.is_squarefree(field) && !out.iter().any(|(_, x): &(u64, Poly)| x.c == f.c) {
            out.push((candidate, f));
        }
        if out.len() == 50 {
            return out;
        }
    }
    panic!("g2 panel exhausted candidate cap");
}

fn run_g2_panel() {
    let mut rows = Vec::new();
    for p in [
        7u64, 11, 13, 17, 19, 23, 29, 31, 37, 43, 47, 53, 61, 71, 83, 101,
    ] {
        let field = Fp::new(p).unwrap();
        for (index, (candidate, f)) in g2_seeded_panel(&field).iter().enumerate() {
            let profile = cartier_manin_profile(f, &field).unwrap();
            let n1 = count_points(f, p, 1);
            let n2 = count_points(f, p, 2);
            let s1 = n1 - p as i64 - 1;
            let s2 = n2 - (p * p) as i64 - 1;
            assert_eq!((s1 * s1 + s2) % 2, 0, "Newton integrality");
            let c2 = (s1 * s1 + s2) / 2;
            let reference = vec![
                1,
                s1.rem_euclid(p as i64) as u64,
                c2.rem_euclid(p as i64) as u64,
            ];
            let reference_p_rank = reference.iter().rposition(|&x| x != 0).unwrap_or(0);
            assert_eq!(profile.l_mod_p, reference, "L mod p: p={p} c={candidate}");
            assert_eq!(
                profile.p_rank, reference_p_rank,
                "p-rank: p={p} c={candidate}"
            );
            rows.push(json!({"genus":2,"p":p,"index":index,"candidate":candidate,
                "f":f.c,"n1":n1,"n2":n2,"one_step_rank":profile.one_step_rank,
                "p_rank":profile.p_rank,"l_mod_p":profile.l_mod_p,
                "reference_l_mod_p":reference,"pass":true}));
        }
    }
    let field = Fp::new(3).unwrap();
    let nilpotent =
        cartier_manin_profile(&Poly::from_coeffs(vec![1, 0, 0, 0, 0, 1], &field), &field).unwrap();
    let ordinary =
        cartier_manin_profile(&Poly::from_coeffs(vec![0, 1, 0, 0, 0, 1], &field), &field).unwrap();
    assert_eq!((nilpotent.one_step_rank, nilpotent.p_rank), (1, 0));
    assert_eq!((ordinary.one_step_rank, ordinary.p_rank), (2, 2));
    let genus1_rejected =
        cartier_manin_profile(&Poly::from_coeffs(vec![1, 0, 0, 1], &field), &field).is_err();
    let singular_rejected =
        cartier_manin_profile(&Poly::from_coeffs(vec![0, 0, 0, 0, 0, 1], &field), &field).is_err();
    assert!(genus1_rejected && singular_rejected);
    assert_eq!(rows.len(), 800);
    println!(
        "{}",
        json!({"schema":"cartier-manin-g2-panel/v1",
        "protocol":"EXP-HUS-HE-003-g2-panel","rows":rows,
        "controls":{"nilpotent":true,"ordinary":true,"genus1_rejected":genus1_rejected,
        "singular_rejected":singular_rejected},"verdict":"PASS_G2_SLICE"})
    );
}

fn run_g3_panel() {
    let mut rows = Vec::new();
    for p in [7u64, 11, 13, 17, 19, 23] {
        let field = Fp::new(p).unwrap();
        let mut accepted: Vec<(u64, Poly)> = Vec::new();
        for candidate in 0..10000u64 {
            let mut coeffs = Vec::new();
            for j in 0..7 {
                let tag = format!("EXP-HUS-HE-003-g3-panel-v1|g=3|p={p}|c={candidate}|j={j}");
                let digest = Sha256::digest(tag.as_bytes());
                let mut bytes = [0u8; 8];
                bytes.copy_from_slice(&digest[..8]);
                coeffs.push(u64::from_le_bytes(bytes) % p);
            }
            coeffs.push(1);
            let f = Poly::from_coeffs(coeffs, &field);
            if f.is_squarefree(&field) && !accepted.iter().any(|(_, x)| x.c == f.c) {
                accepted.push((candidate, f));
            }
            if accepted.len() == 50 {
                break;
            }
        }
        assert_eq!(accepted.len(), 50, "g3 panel candidate cap");
        for (index, (candidate, f)) in accepted.iter().enumerate() {
            let profile = cartier_manin_profile(f, &field).unwrap();
            let counts: Vec<i64> = (1..=3).map(|n| count_points(f, p, n)).collect();
            let sums: Vec<i64> = (1..=3)
                .map(|n| counts[n - 1] - p.pow(n as u32) as i64 - 1)
                .collect();
            let mut a = vec![1i64];
            for n in 1..=3 {
                let value: i64 = (1..=n).map(|k| sums[k - 1] * a[n - k]).sum();
                assert_eq!(value % n as i64, 0, "Newton integrality");
                a.push(value / n as i64);
            }
            let reference: Vec<u64> = a.iter().map(|&v| v.rem_euclid(p as i64) as u64).collect();
            let reference_p_rank = reference.iter().rposition(|&x| x != 0).unwrap_or(0);
            assert_eq!(
                profile.l_mod_p, reference,
                "L mod p: g=3 p={p} c={candidate}"
            );
            assert_eq!(
                profile.p_rank, reference_p_rank,
                "p-rank: g=3 p={p} c={candidate}"
            );
            rows.push(json!({"genus":3,"p":p,"index":index,"candidate":candidate,
                "f":f.c,"counts":counts,"one_step_rank":profile.one_step_rank,
                "p_rank":profile.p_rank,"l_mod_p":profile.l_mod_p,
                "reference_l_mod_p":reference,"pass":true}));
        }
    }
    let field = Fp::new(3).unwrap();
    let nilpotent =
        cartier_manin_profile(&Poly::from_coeffs(vec![1, 0, 0, 0, 0, 1], &field), &field).unwrap();
    let ordinary =
        cartier_manin_profile(&Poly::from_coeffs(vec![0, 1, 0, 0, 0, 1], &field), &field).unwrap();
    assert_eq!((nilpotent.one_step_rank, nilpotent.p_rank), (1, 0));
    assert_eq!((ordinary.one_step_rank, ordinary.p_rank), (2, 2));
    let genus1_rejected =
        cartier_manin_profile(&Poly::from_coeffs(vec![1, 0, 0, 1], &field), &field).is_err();
    let singular_rejected =
        cartier_manin_profile(&Poly::from_coeffs(vec![0, 0, 0, 0, 0, 1], &field), &field).is_err();
    assert!(genus1_rejected && singular_rejected);
    assert_eq!(rows.len(), 300);
    println!(
        "{}",
        json!({"schema":"cartier-manin-g3-panel/v1",
        "protocol":"EXP-HUS-HE-003-g3-panel","rows":rows,
        "controls":{"nilpotent":true,"ordinary":true,
        "genus1_rejected":genus1_rejected,"singular_rejected":singular_rejected},
        "verdict":"PASS_G3_SLICE"})
    );
}

fn main() {
    if std::env::args().nth(1).as_deref() == Some("--g3-panel") {
        run_g3_panel();
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("--g2-panel") {
        run_g2_panel();
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("--extended") {
        run_extension();
        return;
    }
    let mut rows = Vec::new();
    for genus in [2usize, 3] {
        for p in [3u64, 5, 7] {
            let field = Fp::new(p).unwrap();
            for (index, f) in panel_curves(genus, &field).into_iter().enumerate() {
                let profile = cartier_manin_profile(&f, &field).unwrap();
                let reference = l_mod_p_from_counts(&f, p, genus);
                let reference_p_rank = reference.iter().rposition(|&x| x != 0).unwrap_or(0);
                assert_eq!(
                    profile.l_mod_p, reference,
                    "L mod p mismatch: g={genus} p={p} i={index}"
                );
                assert_eq!(
                    profile.p_rank, reference_p_rank,
                    "p-rank mismatch: g={genus} p={p} i={index}"
                );
                rows.push(json!({"kind":"panel","genus":genus,"p":p,"index":index,
                    "f":f.c,"one_step_rank":profile.one_step_rank,"p_rank":profile.p_rank,
                    "l_mod_p":profile.l_mod_p,"reference_l_mod_p":reference,"pass":true}));
            }
        }
    }
    let field = Fp::new(3).unwrap();
    for (name, f, expected_one, expected_stable) in [
        (
            "nilpotent",
            Poly::from_coeffs(vec![1, 0, 0, 0, 0, 1], &field),
            1,
            0,
        ),
        (
            "ordinary",
            Poly::from_coeffs(vec![0, 1, 0, 0, 0, 1], &field),
            2,
            2,
        ),
    ] {
        let profile = cartier_manin_profile(&f, &field).unwrap();
        let reference = l_mod_p_from_counts(&f, 3, 2);
        assert_eq!(profile.one_step_rank, expected_one, "plant one-step rank");
        assert_eq!(profile.p_rank, expected_stable, "plant stable rank");
        assert_eq!(profile.l_mod_p, reference, "plant L mod p");
        rows.push(json!({"kind":"control","name":name,"genus":2,"p":3,"f":f.c,
            "one_step_rank":profile.one_step_rank,"p_rank":profile.p_rank,
            "l_mod_p":profile.l_mod_p,"reference_l_mod_p":reference,"pass":true}));
    }
    assert!(cartier_manin_profile(&Poly::from_coeffs(vec![1, 0, 0, 1], &field), &field).is_err());
    assert!(
        cartier_manin_profile(&Poly::from_coeffs(vec![0, 0, 0, 0, 0, 1], &field), &field).is_err()
    );
    println!(
        "{}",
        json!({"schema":"cartier-manin-panel/v1","protocol":"EXP-HUS-HE-003",
        "rows":rows,"negative_controls":{"genus1_rejected":true,"singular_rejected":true},
        "verdict":"PASS_SCOPED"})
    );
}
