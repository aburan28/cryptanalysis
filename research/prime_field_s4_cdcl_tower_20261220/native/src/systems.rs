//! Emits exact expanded msolve 0.11.0 polynomial systems matching each Experiment S4 arm.

use crate::cnf::Arm;
use crate::fp::{add_mod, mul_mod, sub_mod, vanishing_poly_coeffs};

fn push_term(terms: &mut Vec<String>, coeff: u64, monom: &str) {
    if coeff == 0 {
        return;
    }
    if monom.is_empty() {
        terms.push(coeff.to_string());
    } else if coeff == 1 {
        terms.push(monom.to_string());
    } else {
        terms.push(format!("{coeff}*{monom}"));
    }
}

fn s3_poly_str(xr: u64, a: u64, b: u64, p: u64) -> String {
    let xr2 = mul_mod(xr, xr, p);
    let neg_2xr = sub_mod(0, mul_mod(2, xr, p), p);
    let c_x1x2 = sub_mod(0, add_mod(mul_mod(2, xr2, p), mul_mod(2, a, p), p), p);
    let c_lin = sub_mod(
        0,
        add_mod(mul_mod(2, mul_mod(a, xr, p), p), mul_mod(4, b, p), p),
        p,
    );
    let c_const = sub_mod(mul_mod(a, a, p), mul_mod(4, mul_mod(b, xr, p), p), p);

    let mut terms = Vec::new();
    push_term(&mut terms, 1, "x1^2*x2^2");
    push_term(&mut terms, neg_2xr, "x1^2*x2");
    push_term(&mut terms, neg_2xr, "x1*x2^2");
    push_term(&mut terms, xr2, "x1^2");
    push_term(&mut terms, xr2, "x2^2");
    push_term(&mut terms, c_x1x2, "x1*x2");
    push_term(&mut terms, c_lin, "x1");
    push_term(&mut terms, c_lin, "x2");
    push_term(&mut terms, c_const, "");

    if terms.is_empty() {
        "0".to_string()
    } else {
        terms.join(" + ")
    }
}

pub fn build_msolve_instance(
    arm: Arm,
    p: u64,
    a: u64,
    b: u64,
    xr: u64,
    v: &[u64],
    t: usize,
) -> String {
    let mut vars: Vec<String> = vec!["x1".to_string(), "x2".to_string()];
    let mut eqs: Vec<String> = vec![s3_poly_str(xr, a, b, p)];

    let deg = 1usize << t;
    match arm {
        Arm::KummerQrs => {
            for idx in 1..=2 {
                let x = format!("x{idx}");
                if t == 1 {
                    eqs.push(format!("{x}^2 - 1"));
                } else {
                    let mut prev = x;
                    for j in 1..t {
                        let y = format!("y{idx}_{j}");
                        vars.push(y.clone());
                        eqs.push(format!("{y} - {prev}^2"));
                        prev = y;
                    }
                    eqs.push(format!("{prev}^2 - 1"));
                }
            }
        }
        Arm::RandomQrs => {
            let coeffs = vanishing_poly_coeffs(v, p);
            for idx in 1..=2 {
                let mut y_names = Vec::with_capacity(t);
                y_names.push(format!("x{idx}"));
                for j in 1..t {
                    let y = format!("y{idx}_{j}");
                    vars.push(y.clone());
                    eqs.push(format!("{y} - {}^2", y_names[j - 1]));
                    y_names.push(y);
                }

                let mut monom_names: Vec<Option<String>> = vec![None; deg];
                for (j, yn) in y_names.iter().enumerate() {
                    monom_names[1usize << j] = Some(yn.clone());
                }
                for k in 1..deg {
                    if monom_names[k].is_some() {
                        continue;
                    }
                    let lsb = k.trailing_zeros() as usize;
                    let rest = k ^ (1usize << lsb);
                    let m_name = format!("m{idx}_{k}");
                    vars.push(m_name.clone());
                    let r_name = monom_names[rest].as_ref().unwrap();
                    eqs.push(format!("{m_name} - {}*{r_name}", y_names[lsb]));
                    monom_names[k] = Some(m_name);
                }

                let mut sum_terms = vec![format!("{}^2", y_names[t - 1])];
                if coeffs[0] != 0 {
                    sum_terms.push(coeffs[0].to_string());
                }
                for (k, &ck) in coeffs.iter().enumerate().take(deg).skip(1) {
                    if ck != 0 {
                        sum_terms.push(format!("{ck}*{}", monom_names[k].as_ref().unwrap()));
                    }
                }
                eqs.push(sum_terms.join(" + "));
            }
        }
        Arm::FlatQrs => {
            let coeffs = vanishing_poly_coeffs(v, p);
            for idx in 1..=2 {
                let x = format!("x{idx}");
                // h_{idx}_1 = x + c_{deg-1}
                let h1 = format!("h{idx}_1");
                vars.push(h1.clone());
                let mut terms1 = vec![h1.clone(), format!("{}*{x}", p - 1)];
                let neg_c = sub_mod(0, coeffs[deg - 1], p);
                if neg_c != 0 {
                    terms1.push(neg_c.to_string());
                }
                eqs.push(terms1.join(" + "));

                let mut prev = h1;
                for step in 2..=deg {
                    let c = coeffs[deg - step];
                    if step == deg {
                        let mut terms = vec![format!("{prev}*{x}")];
                        if c != 0 {
                            terms.push(c.to_string());
                        }
                        eqs.push(terms.join(" + "));
                    } else {
                        let h = format!("h{idx}_{step}");
                        vars.push(h.clone());
                        let mut terms = vec![h.clone(), format!("{}*{prev}*{x}", p - 1)];
                        let nc = sub_mod(0, c, p);
                        if nc != 0 {
                            terms.push(nc.to_string());
                        }
                        eqs.push(terms.join(" + "));
                        prev = h;
                    }
                }
            }
        }
        Arm::KummerDirect => {
            eqs.push(format!("x1^{deg} - 1"));
            eqs.push(format!("x2^{deg} - 1"));
        }
    }

    format!("{}\n{p}\n{}\n", vars.join(", "), eqs.join(",\n"))
}
