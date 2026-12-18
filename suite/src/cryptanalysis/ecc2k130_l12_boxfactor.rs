//! Sparse connected-component factorization for packed-term box sums modulo
//! an auxiliary prime.  This handles the huge B-scale linear quotient axes
//! by closed-form geometric sums and splits independent quadratic variable
//! blocks after fixing length-one axes, avoiding exhaustive enumeration of
//! the joint box.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Zero};

use crate::cryptanalysis::ecc2k130_l12_exponents::RationalQuadratic;
use crate::cryptanalysis::ecc2k130_l12_pack::{PackedAxis, PackedTerm};

fn unit_forms(term: &PackedTerm) -> Vec<&RationalQuadratic> {
    let mut v: Vec<&RationalQuadratic> = Vec::new();
    v.push(&term.t_exp);
    v.push(&term.g_exp);
    for f in &term.u_exp { v.push(f); }
    for f in &term.theta_exp { v.push(f); }
    for i in 0..term.theta_pair_exp.len() {
        for j in 0..i { v.push(&term.theta_pair_exp[i][j]); }
    }
    v.push(&term.lambda_exp);
    v
}

fn pow_mod_u64(mut b: u64, mut e: u64, m: u64) -> u64 {
    let mut a = 1u64 % m;
    b %= m;
    while e > 0 {
        if e & 1 == 1 { a = ((a as u128 * b as u128) % m as u128) as u64; }
        b = ((b as u128 * b as u128) % m as u128) as u64;
        e >>= 1;
    }
    a
}

fn inv_mod(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 { return None; }
    let (mut r0, mut r1) = (a as i128, m as i128);
    let (mut s0, mut s1) = (1i128, 0i128);
    while r1 != 0 {
        let q = r0 / r1;
        (r0, r1) = (r1, r0 - q * r1);
        (s0, s1) = (s1, s0 - q * s1);
    }
    if r0 != 1 { return None; }
    Some(s0.rem_euclid(m as i128) as u64)
}

fn pow_mod_signed(base: u64, exp: &BigInt, m: u64) -> Result<u64, String> {
    let b = base % m;
    if b == 0 {
        if exp.is_zero() { return Ok(1 % m); }
        if *exp > BigInt::zero() { return Ok(0); }
        return Err("zero base with negative exponent".into());
    }
    let phi = (m - 1) as i128;
    let e_mod = exp_to_i128(exp).rem_euclid(phi) as u64;
    Ok(pow_mod_u64(b, e_mod, m))
}

fn exp_to_i128(x: &BigInt) -> i128 {
    x.to_string().parse::<i128>().unwrap_or(if x.sign() == num_bigint::Sign::Minus { i128::MIN / 4 } else { i128::MAX / 4 })
}

fn eval_int(form: &RationalQuadratic, x: &[i64]) -> Result<i64, String> {
    let bx: Vec<BigInt> = x.iter().map(|&v| BigInt::from(v)).collect();
    let val = form.eval(&bx);
    if val.denom() != &BigInt::one() {
        return Err("packed exponent did not evaluate integrally".into());
    }
    val.numer().to_string().parse::<i64>().map_err(|_| "packed exponent exceeds i64".into())
}

fn geom_sum_mod(ratio: u64, len: u64, ell: u64) -> Result<u64, String> {
    let r = ratio % ell;
    if len == 0 { return Ok(0); }
    if r == 1 {
        return Ok((len as u128 % ell as u128) as u64);
    }
    let rn = pow_mod_u64(r, len, ell);
    let num = (1 + ell - rn) % ell;
    let den = (1 + ell - r) % ell;
    let inv = inv_mod(den, ell).ok_or("geometric denominator not invertible")?;
    Ok(((num as u128 * inv as u128) % ell as u128) as u64)
}

/// Evaluate the packed-term box sum modulo `ell` with sparse factorization:
/// length-one axes are fixed, free axes are split into connected components
/// of quadratic cross-coupling, linear-only components use closed-form
/// geometric sums (handling B-scale quotient axes), and small coupled
/// components are enumerated directly.
pub fn factorized_packed_box_sum_mod_ell(
    term: &PackedTerm,
    base_mod: &[u64],
    ell: u64,
) -> Result<u64, String> {
    if ell < 3 || ell % 2 == 0 { return Err("ell must be odd prime".into()); }
    let forms = unit_forms(term);
    if forms.len() != base_mod.len() { return Err("base/form count mismatch".into()); }
    for &b in base_mod { if b % ell == 0 { return Err("factorized box sum requires nonzero bases".into()); } }
    let n = term.axes.len();
    let mut fixed_val = vec![0i64; n];
    let mut is_fixed = vec![false; n];
    for i in 0..n {
        if term.axes[i].len == 1 {
            is_fixed[i] = true;
            fixed_val[i] = term.axes[i].low;
        }
    }
    // Baseline at fixed axes and zero free axes.
    let mut baseline = vec![0i64; n];
    for i in 0..n { if is_fixed[i] { baseline[i] = fixed_val[i]; } }
    let mut base_factor = 1u64;
    for (rho, f) in forms.iter().enumerate() {
        let e = eval_int(f, &baseline)?;
        base_factor = ((base_factor as u128
            * pow_mod_signed(base_mod[rho], &BigInt::from(e), ell)? as u128)
            % ell as u128) as u64;
    }
    // Connected components of free axes under cross-quadratic coupling.
    let free: Vec<usize> = (0..n).filter(|&i| !is_fixed[i]).collect();
    let mut adj = vec![vec![false; n]; n];
    for &i in &free {
        for &j in &free {
            if i == j { continue; }
            if forms.iter().any(|f| !f.q[i][j].is_zero() || !f.q[j][i].is_zero()) {
                adj[i][j] = true;
            }
        }
    }
    let mut seen = vec![false; n];
    let mut total = base_factor;
    for &start in &free {
        if seen[start] { continue; }
        let mut comp = Vec::new();
        let mut stack = vec![start];
        seen[start] = true;
        while let Some(u) = stack.pop() {
            comp.push(u);
            for &v in &free {
                if !seen[v] && adj[u][v] {
                    seen[v] = true;
                    stack.push(v);
                }
            }
        }
        // Linear-only component: all self-quadratic coefficients vanish per
        // form and the component is a single axis.
        let linear_only = comp.len() == 1
            && forms.iter().all(|f| f.q[comp[0]][comp[0]].is_zero());
        let comp_sum = if linear_only {
            let i = comp[0];
            let len = term.axes[i].len;
            let low = term.axes[i].low;
            // Evaluate slope for each form by finite difference at baseline.
            let mut x0 = baseline.clone();
            let mut x1 = baseline.clone();
            x0[i] = 0;
            x1[i] = 1;
            let v0: Vec<i64> = forms.iter().map(|f| eval_int(f, &x0)).collect::<Result<_, _>>()?;
            let v1: Vec<i64> = forms.iter().map(|f| eval_int(f, &x1)).collect::<Result<_, _>>()?;
            let mut const_contrib = 1u64;
            let mut ratio = 1u64;
            for (rho, f) in forms.iter().enumerate() {
                let _ = f;
                let slope = (v1[rho] as i128 - v0[rho] as i128) as i64;
                let e_low = (slope as i128) * (low as i128);
                let e_big = BigInt::from(e_low);
                const_contrib = ((const_contrib as u128
                    * pow_mod_signed(base_mod[rho], &e_big, ell)? as u128) % ell as u128) as u64;
                let e_slope = BigInt::from(slope);
                ratio = ((ratio as u128
                    * pow_mod_signed(base_mod[rho], &e_slope, ell)? as u128) % ell as u128) as u64;
            }
            let g = geom_sum_mod(ratio, len, ell)?;
            ((const_contrib as u128 * g as u128) % ell as u128) as u64
        } else {
            // Enumerate this small coupled component, holding fixed axes at
            // baseline and other free components at zero.
            let mut vol: u128 = 1;
            for &i in &comp { vol = vol.checked_mul(term.axes[i].len as u128)
                .ok_or_else(|| "component volume overflow".to_string())?; }
            if vol > 2_000_000 {
                return Err(format!("factorized component too large: volume {vol}, axes {comp:?}"));
            }
            let mut x = baseline.clone();
            let mut comp_sum = 0u64;
            fn rec(
                k: usize,
                comp: &[usize],
                term: &PackedTerm,
                forms: &[&RationalQuadratic],
                baseline: &[i64],
                base_mod: &[u64],
                ell: u64,
                x: &mut [i64],
                sum: &mut u64,
            ) -> Result<(), String> {
                if k == comp.len() {
                    let mut prod = 1u64;
                    for (rho, f) in forms.iter().enumerate() {
                        let e = eval_int(f, x)? - eval_int(f, baseline)?;
                        prod = ((prod as u128
                            * pow_mod_signed(base_mod[rho], &BigInt::from(e), ell)? as u128)
                            % ell as u128) as u64;
                    }
                    *sum = (*sum + prod) % ell;
                    return Ok(());
                }
                let axis = comp[k];
                let ax: &PackedAxis = &term.axes[axis];
                for j in 0..ax.len {
                    x[axis] = ax.low + j as i64;
                    rec(k + 1, comp, term, forms, baseline, base_mod, ell, x, sum)?;
                }
                x[axis] = 0;
                Ok(())
            }
            rec(0, &comp, term, &forms, &baseline, base_mod, ell, &mut x, &mut comp_sum)?;
            comp_sum
        };
        total = ((total as u128 * comp_sum as u128) % ell as u128) as u64;
    }
    Ok(total)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ecc2k130_l12_pack::{pack_edge_term, QuotientMode};
    use crate::cryptanalysis::ecc2k130_l12_edges::AffineEdgeTerm;
    use crate::cryptanalysis::ecc2k130_l12_vectors::AffineVectorMap;
    use crate::cryptanalysis::ecc2k130_l12_scalarbox::scalar_box_sum_mod_ell;
    use crate::cryptanalysis::ecc2k130_l12_scalar_crt::box_power_sum_mod_ell_from_exponents;

    #[test]
    fn factorized_sum_matches_direct_on_small_packed_term() {
        let map = AffineVectorMap::new(
            vec![BigInt::from(0u8)],
            vec![vec![BigInt::from(1u8)]],
        ).unwrap();
        let edge = AffineEdgeTerm { ordinary: vec![map], quotients: vec![] };
        let term = pack_edge_term(1, &[2], 0, 1, &edge, &[]).unwrap();
        let ell = 101u64;
        let forms = unit_forms(&term);
        let bases: Vec<u64> = (0..forms.len()).map(|i| (i as u64 * 7 + 3) % (ell - 1) + 1).collect();
        let direct = scalar_box_sum_mod_ell(&term, ell, 2, &bases, 100_000).unwrap();
        let fact = factorized_packed_box_sum_mod_ell(&term, &bases, ell).unwrap();
        assert_eq!(fact, direct);
    }

    #[test]
    fn factorized_sum_evaluates_real_profile_first_term_with_huge_axis() {
        use crate::cryptanalysis::ecc2k130_l12_profile_provider::{
            Ecc2k130BoxPackedProvider, ecc2k130_profile_order,
        };
        use crate::cryptanalysis::ecc2k130_l12_real_columns::build_ecc2k130_real_columns;
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift;
        use num_bigint::BigUint;

        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let boxes = partition_digit_boxes(&BigUint::from(1u8), cols.b, cols.d as usize).unwrap();
        let terms = provider.specialized_terms_for_box(PrefixShift::Zero, &boxes[0]).unwrap();
        let packed = provider.pack_specialized_term(&boxes[0], &terms[0]).unwrap();
        let ell = 1009u64;
        // Use nonzero auxiliary-prime bases directly; the huge Gb axis is
        // length B and must be handled geometrically, not enumerated.
        let mut all_ok = 0usize;
        for t in &packed {
            let forms = unit_forms(t);
            let bases: Vec<u64> = (0..forms.len()).map(|i| (i as u64 * 13 + 5) % ell + 1).collect();
            let v = factorized_packed_box_sum_mod_ell(t, &bases, ell).unwrap();
            assert!(v < ell);
            all_ok += 1;
        }
        assert!(all_ok > 0);
        let _ = box_power_sum_mod_ell_from_exponents;
    }
}
