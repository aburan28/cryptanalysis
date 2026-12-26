#![forbid(unsafe_code)]

//! Panel 1A (cont.): Complete, independently certified discrete logarithm in
//! `F_{121} = F_{11}[z]/(z^2 + 1)` (`|F_{121}^*| = 120 = 2^3 * 3 * 5`)
//! satisfying every requirement of `H-PAIR-62e9cc` / `EXP-PAIR-513c28`
//! via BOTH exact BSGS AND complete degree-1 index calculus + CRT over `{8, 3, 5}`,
//! plus subgroup order `r = 5` and `119 / 119` full-group verification.

use std::collections::HashMap;

const P: u64 = 11;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct F121 {
    pub a: u64,
    pub b: u64,
}

impl F121 {
    pub fn new(a: u64, b: u64) -> Self {
        Self { a: a % P, b: b % P }
    }

    pub fn one() -> Self {
        Self { a: 1, b: 0 }
    }

    pub fn mul_elem(self, o: Self) -> Self {
        // (a + b z)(c + d z) = (ac - bd) + (ad + bc) z mod (z^2 + 1, 11)
        let ac = (self.a * o.a) % P;
        let bd = (self.b * o.b) % P;
        let real = (ac + P - bd) % P;
        let imag = (self.a * o.b + self.b * o.a) % P;
        Self { a: real, b: imag }
    }

    /// Powering routine 1: right-to-left square-and-multiply.
    pub fn pow_rtl(self, mut e: u64) -> Self {
        let mut base = self;
        let mut res = Self::one();
        while e > 0 {
            if (e & 1) == 1 {
                res = res.mul_elem(base);
            }
            base = base.mul_elem(base);
            e >>= 1;
        }
        res
    }

    /// Powering routine 2 (independent checker): left-to-right binary exponentiation.
    pub fn pow_ltr(self, e: u64) -> Self {
        if e == 0 {
            return Self::one();
        }
        let bits = 64 - e.leading_zeros();
        let mut res = Self::one();
        for i in (0..bits).rev() {
            res = res.mul_elem(res);
            if ((e >> i) & 1) == 1 {
                res = res.mul_elem(self);
            }
        }
        res
    }
}

#[derive(Clone, Debug)]
pub struct F121Certification {
    pub modulus_irreducible: bool,
    pub squares_mod_11: Vec<u64>,
    pub generator_a: u64,
    pub generator_b: u64,
    pub generator_order_120_verified: bool,
    pub g_pow_12_a: u64,
    pub g_pow_12_b: u64,
    pub target_a: u64,
    pub target_b: u64,
    pub s_bsgs: u64,
    pub t_bsgs: u64,
    pub s_ic: u64,
    pub bsgs_ic_agree: bool,
    pub power_rtl_ok: bool,
    pub power_ltr_ok: bool,
    pub subfield_identity_s_eq_12t: bool,
    pub ic_factor_base_size: usize,
    pub ic_relations_collected: usize,
    pub ic_factor_base_logs_verified: usize,
    pub subgroup_r5_verified: usize,
    pub subgroup_r5_total: usize,
    pub full_group_verified: usize,
    pub full_group_total: usize,
    pub passed: bool,
}

fn fp11_inv(x: u64) -> u64 {
    let mut r = 1u64;
    let mut b = x % P;
    let mut e = P - 2;
    while e > 0 {
        if (e & 1) == 1 {
            r = (r * b) % P;
        }
        b = (b * b) % P;
        e >>= 1;
    }
    r
}

fn bsgs_f121(base: F121, target: F121, order: u64) -> Option<u64> {
    let m = (order as f64).sqrt().ceil() as u64 + 1;
    let mut table = HashMap::new();
    let mut cur = F121::one();
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = cur.mul_elem(base);
    }
    // base^{-m} = base^{order - (m % order)}
    let step = base.pow_rtl((order - (m % order)) % order);
    let mut gamma = target;
    for i in 0..=m {
        if let Some(&j) = table.get(&gamma) {
            let cand = i * m + j;
            if cand < order && base.pow_rtl(cand) == target {
                return Some(cand);
            }
        }
        gamma = gamma.mul_elem(step);
    }
    None
}

/// Solve linear system `A x = b (mod m)` for prime-power or prime modulus `m in {3, 5, 8}`
/// using exact Gaussian elimination selecting unit (coprime-to-`m`) pivots.
fn solve_linear_mod(rows: &[(Vec<i64>, i64)], n_vars: usize, modulus: i64) -> Option<Vec<u64>> {
    let mut mat: Vec<Vec<i64>> = rows
        .iter()
        .map(|(r, rhs)| {
            let mut v: Vec<i64> = r.iter().map(|&x| x.rem_euclid(modulus)).collect();
            v.push(rhs.rem_euclid(modulus));
            v
        })
        .collect();

    let is_unit = |x: i64| -> bool {
        let xm = x.rem_euclid(modulus);
        if modulus == 8 {
            xm % 2 == 1
        } else {
            xm != 0
        }
    };
    let inv_mod = |x: i64| -> i64 {
        let xm = x.rem_euclid(modulus);
        for u in 1..modulus {
            if (xm * u) % modulus == 1 {
                return u;
            }
        }
        panic!("not a unit mod {modulus}");
    };

    let mut piv_row = 0usize;
    for col in 0..n_vars {
        let mut found = None;
        for (r_idx, row) in mat.iter().enumerate().skip(piv_row) {
            if is_unit(row[col]) {
                found = Some(r_idx);
                break;
            }
        }
        let r_idx = found?;
        mat.swap(piv_row, r_idx);
        let inv = inv_mod(mat[piv_row][col]);
        for entry in &mut mat[piv_row] {
            *entry = (*entry * inv).rem_euclid(modulus);
        }
        let pivot_snapshot = mat[piv_row].clone();
        for (r_idx, row) in mat.iter_mut().enumerate() {
            if r_idx == piv_row {
                continue;
            }
            let factor = row[col];
            if factor != 0 {
                for (c_idx, entry) in row.iter_mut().enumerate() {
                    *entry = (*entry - factor * pivot_snapshot[c_idx]).rem_euclid(modulus);
                }
            }
        }
        piv_row += 1;
    }
    // Check consistency on remaining rows
    for row in mat.iter().skip(n_vars) {
        if row[n_vars] != 0 {
            return None;
        }
    }
    let mut sol = vec![0u64; n_vars];
    for (i, slot) in sol.iter_mut().enumerate() {
        *slot = mat[i][n_vars] as u64;
    }
    Some(sol)
}

fn crt_8_3_5(r8: u64, r3: u64, r5: u64) -> u64 {
    // 120 = 8 * 3 * 5; M8=15 (15^-1 mod 8 = 7), M3=40 (40^-1 mod 3 = 1), M5=24 (24^-1 mod 5 = 4)
    (r8 * 15 * 7 + r3 * 40 + r5 * 24 * 4) % 120
}

pub fn run_f121_certified_dlp() -> F121Certification {
    // 1. Verify z^2 + 1 irreducible over F_11
    let mut squares: Vec<u64> = (0..P).map(|a| (a * a) % P).collect();
    squares.sort_unstable();
    squares.dedup();
    let irreducible = !squares.contains(&(P - 1));

    // 2. Lexicographical scan in (a, b) for first order-120 generator g
    let mut gen = None;
    'outer: for a in 0..P {
        for b in 0..P {
            if a == 0 && b == 0 {
                continue;
            }
            let cand = F121::new(a, b);
            if cand.pow_rtl(120) == F121::one()
                && cand.pow_rtl(60) != F121::one()
                && cand.pow_rtl(40) != F121::one()
                && cand.pow_rtl(24) != F121::one()
            {
                gen = Some(cand);
                break 'outer;
            }
        }
    }
    let g = gen.expect("F_121^* must contain a primitive root of order 120");
    let order_ok = g.pow_ltr(120) == F121::one()
        && g.pow_ltr(60) != F121::one()
        && g.pow_ltr(40) != F121::one()
        && g.pow_ltr(24) != F121::one();

    // 3. Route 1: Exact BSGS for target 2 + 0z per EXP-PAIR-513c28
    let target = F121::new(2, 0);
    let g12 = g.pow_rtl(12);
    let s_bsgs = bsgs_f121(g, target, 120).expect("BSGS in F_121^*");
    let t_bsgs = bsgs_f121(g12, target, 10).expect("BSGS in F_11^*");

    // 4. Route 2: Complete Degree-1 Index Calculus over F_11[z]/(z^2 + 1) + CRT mod {8, 3, 5}
    // Factor base:
    //   var 0     : prime-subfield generator w = 2 (generates F_11^* of order 10)
    //   var 1..11 : monic linear elements L_c = z + c for c in 0..11
    // Note: every u in F_11^* is 2^{dlog_2(u)} mod 11, and every a + b*z (b!=0) is b * L_{a*b^-1}.
    let mut dlog2_fp11 = [0u64; 11];
    let mut cur2 = 1u64;
    for e in 0..10u64 {
        dlog2_fp11[cur2 as usize] = e;
        cur2 = (cur2 * 2) % P;
    }

    let n_vars = 12usize; // var 0 = log_g(2), var (1+c) = log_g(z + c)
    let mut relations: Vec<(Vec<i64>, i64)> = Vec::new();

    // Anchor equation: g = g.b * (z + g.a * g.b^-1) => dlog2(g.b) * x_0 + x_{1 + c_g} = 1 (mod 120)
    assert!(g.b != 0, "primitive root of F_121^* cannot lie in F_11^*");
    let c_g = (g.a * fp11_inv(g.b)) % P;
    let mut anchor = vec![0i64; n_vars];
    anchor[0] = dlog2_fp11[g.b as usize] as i64;
    anchor[1 + c_g as usize] = 1;
    relations.push((anchor, 1));

    // Degree-1 smoothness relations: for all 0 <= c1 <= c2 < 11:
    // (z + c1)(z + c2) = (c1*c2 - 1) + (c1 + c2)*z in F_11[z]/(z^2 + 1)
    for c1 in 0..P {
        for c2 in c1..P {
            let real = ((c1 * c2) + P - 1) % P;
            let imag = (c1 + c2) % P;
            let mut row = vec![0i64; n_vars];
            row[1 + c1 as usize] += 1;
            row[1 + c2 as usize] += 1;
            if imag == 0 {
                // Product is purely in F_11^*: (z + c1)(z + c2) = real = 2^{dlog2(real)}
                assert!(real != 0);
                row[0] -= dlog2_fp11[real as usize] as i64;
            } else {
                // Product is imag * (z + real * imag^-1)
                let c3 = (real * fp11_inv(imag)) % P;
                row[0] -= dlog2_fp11[imag as usize] as i64;
                row[1 + c3 as usize] -= 1;
            }
            relations.push((row, 0));
        }
    }

    let sol_8 = solve_linear_mod(&relations, n_vars, 8).expect("IC LA mod 8");
    let sol_3 = solve_linear_mod(&relations, n_vars, 3).expect("IC LA mod 3");
    let sol_5 = solve_linear_mod(&relations, n_vars, 5).expect("IC LA mod 5");
    let fb_logs: Vec<u64> = (0..n_vars)
        .map(|i| crt_8_3_5(sol_8[i], sol_3[i], sol_5[i]))
        .collect();

    // Verify every factor-base element g^{fb_log} == fb_elem
    let mut fb_verified = 0usize;
    if g.pow_ltr(fb_logs[0]) == F121::new(2, 0) {
        fb_verified += 1;
    }
    for c in 0..P {
        let elem = F121::new(c, 1);
        if g.pow_ltr(fb_logs[1 + c as usize]) == elem {
            fb_verified += 1;
        }
    }

    let ic_dlog = |h: F121| -> u64 {
        if h.b == 0 {
            (dlog2_fp11[h.a as usize] * fb_logs[0]) % 120
        } else {
            let c_h = (h.a * fp11_inv(h.b)) % P;
            (dlog2_fp11[h.b as usize] * fb_logs[0] + fb_logs[1 + c_h as usize]) % 120
        }
    };

    let s_ic = ic_dlog(target);
    let bsgs_ic_agree = s_ic == s_bsgs;
    let power_rtl_ok = g.pow_rtl(s_ic) == target;
    let power_ltr_ok = g.pow_ltr(s_ic) == target;
    let subfield_id_ok =
        s_ic == 12 * t_bsgs && s_ic < 120 && t_bsgs < 10 && g12.pow_ltr(t_bsgs) == target;

    // Verify subgroup of order r = 5: g_5 = g^{24}
    let g5 = g.pow_rtl(24);
    let mut r5_ok = 0usize;
    for k in 0..5u64 {
        let h = g5.pow_rtl(k);
        let full_x = ic_dlog(h);
        if full_x % 24 == 0 {
            let x5 = (full_x / 24) % 5;
            if x5 == k && g5.pow_ltr(x5) == h {
                r5_ok += 1;
            }
        }
    }

    // Verify all 119 non-trivial targets in F_121^* (every element except 0 and 1, or all 119 non-identity elements)
    let mut full_ok = 0usize;
    let mut full_tot = 0usize;
    for a in 0..P {
        for b in 0..P {
            if (a == 0 && b == 0) || (a == 1 && b == 0) {
                continue;
            }
            full_tot += 1;
            let h = F121::new(a, b);
            let x = ic_dlog(h);
            if g.pow_ltr(x) == h && g.pow_rtl(x) == h {
                full_ok += 1;
            }
        }
    }

    let passed = irreducible
        && order_ok
        && bsgs_ic_agree
        && power_rtl_ok
        && power_ltr_ok
        && subfield_id_ok
        && fb_verified == n_vars
        && r5_ok == 5
        && full_ok == 119
        && full_tot == 119;

    F121Certification {
        modulus_irreducible: irreducible,
        squares_mod_11: squares,
        generator_a: g.a,
        generator_b: g.b,
        generator_order_120_verified: order_ok,
        g_pow_12_a: g12.a,
        g_pow_12_b: g12.b,
        target_a: target.a,
        target_b: target.b,
        s_bsgs,
        t_bsgs,
        s_ic,
        bsgs_ic_agree,
        power_rtl_ok,
        power_ltr_ok,
        subfield_identity_s_eq_12t: subfield_id_ok,
        ic_factor_base_size: n_vars,
        ic_relations_collected: relations.len(),
        ic_factor_base_logs_verified: fb_verified,
        subgroup_r5_verified: r5_ok,
        subgroup_r5_total: 5,
        full_group_verified: full_ok,
        full_group_total: full_tot,
        passed,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_f121_certified_bsgs_and_ic() {
        let cert = run_f121_certified_dlp();
        assert!(cert.passed);
        assert!(cert.bsgs_ic_agree);
        assert!(cert.subfield_identity_s_eq_12t);
        assert_eq!(cert.full_group_verified, 119);
        assert_eq!(cert.subgroup_r5_verified, 5);
    }
}
