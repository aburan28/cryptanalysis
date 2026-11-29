//! Frozen EXP-HUS-HE-003 local development panel. No performance claim.
use cryptanalysis_suite::highgenus::ext::Fq;
use cryptanalysis_suite::highgenus::fp::Fp;
use cryptanalysis_suite::highgenus::instances::cartier_manin_profile;
use cryptanalysis_suite::highgenus::poly::Poly;
use serde_json::json;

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
    let p = field.p();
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

fn main() {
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
