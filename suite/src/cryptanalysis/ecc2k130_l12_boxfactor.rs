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
use crate::binary_ecc::f2m::F2mElement;
use crate::cryptanalysis::ecc2k130_l12::F2Ctx;
use num_bigint::BigUint;
use num_traits::One as _One;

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
    for f in &term.external_exp { v.push(f); }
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

fn eval_big(form: &RationalQuadratic, x: &[i64]) -> Result<BigInt, String> {
    let bx: Vec<BigInt> = x.iter().map(|&v| BigInt::from(v)).collect();
    let val = form.eval(&bx);
    if val.denom() != &BigInt::one() {
        return Err("packed exponent did not evaluate integrally".into());
    }
    Ok(val.numer().clone())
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

fn geom_sum_f2m(ctx: F2Ctx<'_>, ratio: &F2mElement, len: u64) -> Result<F2mElement, String> {
    if len == 0 { return Ok(ctx.zero()); }
    let one = ctx.one();
    if ratio == &one {
        return Ok(if len % 2 == 1 { one } else { ctx.zero() });
    }
    let rn = ctx.pow(ratio, &BigUint::from(len));
    let num = ctx.add(&one, &rn);
    let den = ctx.add(&one, ratio);
    if den.is_zero() { return Err("zero F2m geometric denominator".into()); }
    Ok(ctx.mul(&num, &ctx.inv(&den)))
}

fn pow_f2m_signed(ctx: F2Ctx<'_>, base: &F2mElement, exp: &BigInt) -> Result<F2mElement, String> {
    if base.is_zero() {
        if exp.is_zero() { return Ok(ctx.one()); }
        if *exp > BigInt::zero() { return Ok(ctx.zero()); }
        return Err("zero F2m base with negative exponent".into());
    }
    let group = (BigInt::one() << (ctx.m as usize)) - BigInt::one();
    let mut r = exp % &group;
    if r < BigInt::zero() { r += &group; }
    let e: BigUint = r.to_string().parse().map_err(|_| "bad exponent".to_string())?;
    Ok(ctx.pow(base, &e))
}

/// Direct `F_{2^m}` sparse connected-component evaluation of a packed-term
/// box sum.  This is the field-level analogue of the modular factorization
/// and avoids auxiliary-prime CRT for bounded digit boxes.
pub fn factorized_packed_box_sum_f2m(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases: &[F2mElement],
) -> Result<F2mElement, String> {
    factorized_packed_box_sum_f2m_with_fixed(ctx, term, bases, &[])
}

/// Inverse-slot variant matching Lean `Expand`'s shifted polynomial
/// evaluation: every positive unit slot has a separate inverse slot
/// `guard K (u^{-1})`, so a negative exponent is evaluated using the
/// supplied inverse basis rather than the scalar reciprocal of `u`.
pub fn factorized_packed_box_sum_f2m_with_inverse_bases(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases: &[F2mElement],
    inverse_bases: &[F2mElement],
) -> Result<F2mElement, String> {
    factorized_packed_box_sum_f2m_with_fixed_and_inverse_inner(
        ctx, term, bases, Some(inverse_bases), &[],
    )
}

/// Inverse-slot evaluator with explicitly fixed axes.
pub fn factorized_packed_box_sum_f2m_with_fixed_and_inverse(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases: &[F2mElement],
    inverse_bases: &[F2mElement],
    fixed_override: &[(usize, i64)],
) -> Result<F2mElement, String> {
    factorized_packed_box_sum_f2m_with_fixed_and_inverse_inner(
        ctx, term, bases, Some(inverse_bases), fixed_override,
    )
}

/// Component volume cap above which the factorized evaluator refuses to
/// enumerate a coupled component (mirrors the evaluator's own guard).
const FACTORIZED_COMPONENT_VOLUME_CAP: u128 = 2_000_000;

/// Largest enumerated-component volume over the free axes after fixing
/// `fixed` axes, matching the evaluator's connected-component split.  A
/// single-axis component with zero self-quadratic term is a closed-form
/// geometric sum and is never enumerated, so it is skipped.  Returns `None`
/// when no component would be enumerated.
fn worst_component_volume(
    term: &PackedTerm,
    forms: &[&RationalQuadratic],
    fixed: &[(usize, i64)],
) -> Option<u128> {
    let n = term.axes.len();
    let mut is_fixed = vec![false; n];
    for i in 0..n { if term.axes[i].len == 1 { is_fixed[i] = true; } }
    for &(a, _) in fixed { if a < n { is_fixed[a] = true; } }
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
    let mut worst: Option<u128> = None;
    for &start in &free {
        if seen[start] { continue; }
        let mut comp = Vec::new();
        let mut stack = vec![start];
        seen[start] = true;
        while let Some(u) = stack.pop() {
            comp.push(u);
            for &v in &free {
                if !seen[v] && adj[u][v] { seen[v] = true; stack.push(v); }
            }
        }
        let linear_only = comp.len() == 1
            && forms.iter().all(|f| f.q[comp[0]][comp[0]].is_zero());
        if linear_only { continue; }
        let vol: u128 = comp.iter().map(|&i| term.axes[i].len as u128)
            .fold(1u128, |acc, l| acc.saturating_mul(l));
        worst = Some(match worst { Some(w) if w >= vol => w, _ => vol });
    }
    worst
}

/// Choose a "hub" axis whose fixing splits the remaining free axes into small
/// independent components.  Candidates are free axes of length > 1 ordered by
/// decreasing coupling degree (the digit axis of a star coupling graph couples
/// with every leaf and so has the highest degree); the first candidate whose
/// fixing leaves every enumerated component within the volume cap is returned.
fn find_star_hub(
    term: &PackedTerm,
    forms: &[&RationalQuadratic],
) -> Option<usize> {
    let n = term.axes.len();
    let mut is_fixed = vec![false; n];
    for i in 0..n { if term.axes[i].len == 1 { is_fixed[i] = true; } }
    let free: Vec<usize> = (0..n)
        .filter(|&i| !is_fixed[i] && term.axes[i].len > 1)
        .collect();
    let mut deg: Vec<(usize, usize)> = free.iter().map(|&i| {
        let d = free.iter()
            .filter(|&&j| j != i && forms.iter()
                .any(|f| !f.q[i][j].is_zero() || !f.q[j][i].is_zero()))
            .count();
        (i, d)
    }).collect();
    deg.sort_by_key(|&(_, d)| std::cmp::Reverse(d));
    for &(h, _) in &deg {
        match worst_component_volume(term, forms, &[(h, term.axes[h].low)]) {
            None => return Some(h),
            Some(w) if w <= FACTORIZED_COMPONENT_VOLUME_CAP => return Some(h),
            _ => continue,
        }
    }
    None
}

/// Star-aware packed-term box sum in F_{2^m} (inverse-slot bases).  For a term
/// whose coupling graph is a star — a single hub (digit) axis of length > 1
/// joined to every leaf, so the joint component exceeds the enumeration cap
/// (the `N > 1` digit-box case that [`factorized_packed_box_sum_f2m_with_inverse_bases`]
/// rejects) — this evaluator sums over the hub axis instead of enumerating it
/// jointly: for each hub value `d` it fixes the hub axis to `d` via
/// `fixed_override` (which folds the hub's cross-terms into the leaves' linear
/// terms) and evaluates the remaining leaf box, whose components are small and
/// independent.  Characteristic-2 addition is order-independent, so the sum over
/// `d` is exact.  Terms that already factor into small components (e.g. `N = 1`)
/// are delegated to the plain factorized evaluator unchanged.
pub fn star_factorized_packed_box_sum_f2m_with_inverse_bases(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases: &[F2mElement],
    inverse_bases: &[F2mElement],
) -> Result<F2mElement, String> {
    let forms = unit_forms(term);
    // If the plain factorization already has every enumerated component within
    // the cap, use it unchanged (covers N = 1 and any already-small term).
    let needs_star = matches!(
        worst_component_volume(term, &forms, &[]),
        Some(w) if w > FACTORIZED_COMPONENT_VOLUME_CAP
    );
    if !needs_star {
        return factorized_packed_box_sum_f2m_with_inverse_bases(ctx, term, bases, inverse_bases);
    }
    let hub = find_star_hub(term, &forms)
        .ok_or_else(|| "star factorization: no axis decouples the box".to_string())?;
    let hub_low = term.axes[hub].low;
    let hub_len = term.axes[hub].len;
    let mut total = ctx.zero();
    for j in 0..hub_len {
        let d = hub_low.checked_add(j as i64)
            .ok_or_else(|| "star factorization: hub value overflow".to_string())?;
        let part = factorized_packed_box_sum_f2m_with_fixed_and_inverse(
            ctx, term, bases, inverse_bases, &[(hub, d)],
        )?;
        total = ctx.add(&total, &part);
    }
    Ok(total)
}

fn pow_f2m_signed_split(
    ctx: F2Ctx<'_>,
    base: &F2mElement,
    inverse: Option<&F2mElement>,
    exp: &BigInt,
) -> Result<F2mElement, String> {
    if exp.sign() == num_bigint::Sign::Minus {
        if let Some(inv) = inverse {
            let pos = -exp;
            return pow_f2m_signed(ctx, inv, &pos);
        }
    }
    pow_f2m_signed(ctx, base, exp)
}

pub fn factorized_packed_box_sum_f2m_with_fixed(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases: &[F2mElement],
    fixed_override: &[(usize, i64)],
) -> Result<F2mElement, String> {
    factorized_packed_box_sum_f2m_with_fixed_and_inverse_inner(
        ctx, term, bases, None, fixed_override,
    )
}

fn factorized_packed_box_sum_f2m_with_fixed_and_inverse_inner(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases: &[F2mElement],
    inverse_bases: Option<&[F2mElement]>,
    fixed_override: &[(usize, i64)],
) -> Result<F2mElement, String> {
    let forms = unit_forms(term);
    if forms.len() != bases.len() { return Err("base/form count mismatch".into()); }
    if let Some(inv) = inverse_bases {
        if inv.len() != bases.len() { return Err("inverse base/form count mismatch".into()); }
    }
    if bases.iter().any(|b| b.is_zero()) {
        return Err("factorized F2m sum requires nonzero bases".into());
    }
    let n = term.axes.len();
    let mut is_fixed = vec![false; n];
    let mut fixed_val = vec![0i64; n];
    for i in 0..n {
        if term.axes[i].len == 1 {
            is_fixed[i] = true;
            fixed_val[i] = term.axes[i].low;
        }
    }
    for &(axis, val) in fixed_override {
        if axis >= n { return Err("fixed axis out of range".into()); }
        let ax = &term.axes[axis];
        if val < ax.low || val >= ax.low + ax.len as i64 {
            return Err("fixed value outside box axis".into());
        }
        is_fixed[axis] = true;
        fixed_val[axis] = val;
    }
    let mut baseline = vec![0i64; n];
    for i in 0..n { if is_fixed[i] { baseline[i] = fixed_val[i]; } }
    let mut baseline_vals = Vec::with_capacity(forms.len());
    let mut base_factor = ctx.one();
    for (rho, f) in forms.iter().enumerate() {
        let e = eval_big(f, &baseline)?;
        base_factor = ctx.mul(&base_factor, &pow_f2m_signed_split(ctx, &bases[rho], inverse_bases.map(|v| &v[rho]), &e)?);
        baseline_vals.push(e);
    }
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
                if !seen[v] && adj[u][v] { seen[v] = true; stack.push(v); }
            }
        }
        let linear_only = comp.len() == 1
            && forms.iter().all(|f| f.q[comp[0]][comp[0]].is_zero());
        let comp_sum = if linear_only {
            let i = comp[0];
            let len = term.axes[i].len;
            let low = term.axes[i].low;
            let mut x0 = baseline.clone();
            let mut x1 = baseline.clone();
            x0[i] = 0;
            x1[i] = 1;
            let v0: Vec<BigInt> = forms.iter().map(|f| eval_big(f, &x0)).collect::<Result<_, _>>()?;
            let v1: Vec<BigInt> = forms.iter().map(|f| eval_big(f, &x1)).collect::<Result<_, _>>()?;
            let mut const_contrib = ctx.one();
            let mut ratio = ctx.one();
            for (rho, _f) in forms.iter().enumerate() {
                let slope = &v1[rho] - &v0[rho];
                let e_low = &slope * BigInt::from(low);
                const_contrib = ctx.mul(
                    &const_contrib,
                    &pow_f2m_signed_split(ctx, &bases[rho], inverse_bases.map(|v| &v[rho]), &e_low)?,
                );
                ratio = ctx.mul(
                    &ratio,
                    &pow_f2m_signed_split(ctx, &bases[rho], inverse_bases.map(|v| &v[rho]), &slope)?,
                );
            }
            let g = geom_sum_f2m(ctx, &ratio, len)?;
            ctx.mul(&const_contrib, &g)
        } else {
            let mut vol: u128 = 1;
            for &i in &comp {
                vol = vol.checked_mul(term.axes[i].len as u128)
                    .ok_or_else(|| "component volume overflow".to_string())?;
            }
            if vol > 2_000_000 {
                return Err(format!("factorized F2m component too large: volume {vol}"));
            }
            let mut x = baseline.clone();
            let mut comp_sum = ctx.zero();
            fn rec(
                k: usize,
                comp: &[usize],
                term: &PackedTerm,
                forms: &[&RationalQuadratic],
                baseline_vals: &[BigInt],
                ctx: F2Ctx<'_>,
                bases: &[F2mElement],
                inverse_bases: Option<&[F2mElement]>,
                x: &mut [i64],
                sum: &mut F2mElement,
            ) -> Result<(), String> {
                if k == comp.len() {
                    let mut prod = ctx.one();
                    for (rho, f) in forms.iter().enumerate() {
                        let e = &eval_big(f, x)? - &baseline_vals[rho];
                        prod = ctx.mul(&prod, &pow_f2m_signed_split(ctx, &bases[rho], inverse_bases.map(|v| &v[rho]), &e)?);
                    }
                    *sum = ctx.add(sum, &prod);
                    return Ok(());
                }
                let axis = comp[k];
                let ax = &term.axes[axis];
                for j in 0..ax.len {
                    x[axis] = ax.low + j as i64;
                    rec(k + 1, comp, term, forms, baseline_vals, ctx, bases, inverse_bases, x, sum)?;
                }
                x[axis] = 0;
                Ok(())
            }
            rec(0, &comp, term, &forms, &baseline_vals, ctx, bases, inverse_bases, &mut x, &mut comp_sum)?;
            comp_sum
        };
        total = ctx.mul(&total, &comp_sum);
    }
    Ok(total)
}

/// Parallel real-profile digit-box evaluator using the F_{2^m} sparse
/// factorization.  Packed terms are generated on demand in worker threads so
/// the 344-term first edge expansion is not materialized all at once.
pub fn evaluate_profile_box_f2m_factorized_parallel(
    ctx: F2Ctx<'_>,
    provider: &crate::cryptanalysis::ecc2k130_l12_profile_provider::Ecc2k130BoxPackedProvider,
    shift: crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift,
    bx: &crate::cryptanalysis::ecc2k130_l12_digitboxes::DigitBox,
    bases: &[F2mElement],
    max_threads: usize,
) -> Result<(F2mElement, usize), String> {
    evaluate_profile_box_f2m_factorized_parallel_inner(
        ctx, provider, shift, bx, bases, None, max_threads,
    )
}

/// Inverse-slot form of `evaluate_profile_box_f2m_factorized_parallel`.
pub fn evaluate_profile_box_f2m_factorized_parallel_with_inverse(
    ctx: F2Ctx<'_>,
    provider: &crate::cryptanalysis::ecc2k130_l12_profile_provider::Ecc2k130BoxPackedProvider,
    shift: crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift,
    bx: &crate::cryptanalysis::ecc2k130_l12_digitboxes::DigitBox,
    bases: &[F2mElement],
    inverse_bases: &[F2mElement],
    max_threads: usize,
) -> Result<(F2mElement, usize), String> {
    evaluate_profile_box_f2m_factorized_parallel_inner(
        ctx, provider, shift, bx, bases, Some(inverse_bases), max_threads,
    )
}

fn evaluate_profile_box_f2m_factorized_parallel_inner(
    ctx: F2Ctx<'_>,
    provider: &crate::cryptanalysis::ecc2k130_l12_profile_provider::Ecc2k130BoxPackedProvider,
    shift: crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift,
    bx: &crate::cryptanalysis::ecc2k130_l12_digitboxes::DigitBox,
    bases: &[F2mElement],
    inverse_bases: Option<&[F2mElement]>,
    max_threads: usize,
) -> Result<(F2mElement, usize), String> {
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::mpsc;
    if bx.axes.iter().any(|&l| l != 1) {
        return Err("direct F2m factorization currently supports length-one digit boxes".into());
    }
    let terms = provider.specialized_terms_for_box(shift, bx)?;
    let mut specs: Vec<(crate::cryptanalysis::ecc2k130_l12_edges::AffineEdgeTerm, Vec<crate::cryptanalysis::ecc2k130_l12_pack::QuotientMode>)> = Vec::new();
    for term in &terms {
        for mode in crate::cryptanalysis::ecc2k130_l12_profile_provider::quotient_mode_combinations(term.quotients.len())? {
            specs.push((term.clone(), mode));
        }
    }
    let total = specs.len();
    let next = AtomicUsize::new(0);
    let threads = max_threads.max(1).min(total.max(1));
    let (tx, rx) = mpsc::channel::<(usize, Result<F2mElement, String>)>();
    std::thread::scope(|scope| {
        for _ in 0..threads {
            let tx = tx.clone();
            let next = &next;
            let specs = &specs;
            let provider = provider;
            let bases = bases;
            let inverse_bases = inverse_bases;
            scope.spawn(move || loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= total { break; }
                let (term, mode) = &specs[i];
                let packed = crate::cryptanalysis::ecc2k130_l12_pack::pack_edge_term(
                    provider.columns.s0,
                    &bx.axes,
                    provider.k0,
                    provider.columns.b,
                    term,
                    mode,
                );
                let res = packed.and_then(|t| match inverse_bases {
                    Some(inv) => factorized_packed_box_sum_f2m_with_inverse_bases(ctx, &t, bases, inv),
                    None => factorized_packed_box_sum_f2m(ctx, &t, bases),
                });
                if tx.send((i, res)).is_err() { break; }
            });
        }
        drop(tx);
    });
    let mut results: Vec<Option<Result<F2mElement, String>>> = (0..total).map(|_| None).collect();
    for (i, res) in rx {
        results[i] = Some(res);
    }
    let mut acc = ctx.zero();
    for r in results {
        let v = r.ok_or_else(|| "missing parallel packed-term result".to_string())??;
        acc = ctx.add(&acc, &v);
    }
    Ok((acc, total))
}

/// Condition on all non-length-one digit axes when their product is small,
/// and evaluate the remaining free axes by sparse F2m factorization.
pub fn evaluate_profile_box_f2m_conditioned_parallel(
    ctx: F2Ctx<'_>,
    provider: &crate::cryptanalysis::ecc2k130_l12_profile_provider::Ecc2k130BoxPackedProvider,
    shift: crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift,
    bx: &crate::cryptanalysis::ecc2k130_l12_digitboxes::DigitBox,
    bases: &[F2mElement],
    max_threads: usize,
    max_conditioned_combinations: u128,
) -> Result<(F2mElement, usize), String> {
    evaluate_profile_box_f2m_conditioned_parallel_inner(
        ctx, provider, shift, bx, bases, None,
        max_threads, max_conditioned_combinations,
    )
}

/// Inverse-slot form of `evaluate_profile_box_f2m_conditioned_parallel`.
pub fn evaluate_profile_box_f2m_conditioned_parallel_with_inverse(
    ctx: F2Ctx<'_>,
    provider: &crate::cryptanalysis::ecc2k130_l12_profile_provider::Ecc2k130BoxPackedProvider,
    shift: crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift,
    bx: &crate::cryptanalysis::ecc2k130_l12_digitboxes::DigitBox,
    bases: &[F2mElement],
    inverse_bases: &[F2mElement],
    max_threads: usize,
    max_conditioned_combinations: u128,
) -> Result<(F2mElement, usize), String> {
    evaluate_profile_box_f2m_conditioned_parallel_inner(
        ctx, provider, shift, bx, bases, Some(inverse_bases),
        max_threads, max_conditioned_combinations,
    )
}

fn evaluate_profile_box_f2m_conditioned_parallel_inner(
    ctx: F2Ctx<'_>,
    provider: &crate::cryptanalysis::ecc2k130_l12_profile_provider::Ecc2k130BoxPackedProvider,
    shift: crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift,
    bx: &crate::cryptanalysis::ecc2k130_l12_digitboxes::DigitBox,
    bases: &[F2mElement],
    inverse_bases: Option<&[F2mElement]>,
    max_threads: usize,
    max_conditioned_combinations: u128,
) -> Result<(F2mElement, usize), String> {
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::mpsc;
    let mut variable_axes: Vec<usize> = bx.axes.iter().enumerate()
        .filter(|(_, &l)| l != 1).map(|(i, _)| i).collect();
    let mut combo_count: u128 = 1;
    for &i in &variable_axes {
        combo_count = combo_count.checked_mul(bx.axes[i] as u128)
            .ok_or_else(|| "conditioned digit volume overflow".to_string())?;
    }
    if combo_count > max_conditioned_combinations {
        return Err(format!(
            "conditioned digit box too large: {combo_count} > {max_conditioned_combinations}"
        ));
    }
    let mut combos: Vec<Vec<(usize, i64)>> = vec![Vec::new()];
    while let Some(axis) = variable_axes.pop() {
        let mut next = Vec::with_capacity(combos.len() * bx.axes[axis] as usize);
        // DigitBox axes use low 0 in packed terms; callers pass digit box with
        // zero-based axes, matching partition_digit_boxes.
        for prefix in &combos {
            for v in 0..bx.axes[axis] {
                let mut p = prefix.clone();
                p.push((axis, v as i64));
                next.push(p);
            }
        }
        combos = next;
    }
    let terms = provider.specialized_terms_for_box(shift, bx)?;
    let mut specs: Vec<(crate::cryptanalysis::ecc2k130_l12_edges::AffineEdgeTerm, Vec<crate::cryptanalysis::ecc2k130_l12_pack::QuotientMode>)> = Vec::new();
    for term in &terms {
        for mode in crate::cryptanalysis::ecc2k130_l12_profile_provider::quotient_mode_combinations(term.quotients.len())? {
            specs.push((term.clone(), mode));
        }
    }
    let total = specs.len();
    let next = AtomicUsize::new(0);
    let threads = max_threads.max(1).min(total.max(1));
    let (tx, rx) = mpsc::channel::<(usize, Result<F2mElement, String>)>();
    let combos_ref = &combos;
    std::thread::scope(|scope| {
        for _ in 0..threads {
            let tx = tx.clone();
            let next = &next;
            let specs = &specs;
            let provider = provider;
            let bases = bases;
            let inverse_bases = inverse_bases;
            scope.spawn(move || loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= total { break; }
                let (term, mode) = &specs[i];
                let packed = crate::cryptanalysis::ecc2k130_l12_pack::pack_edge_term(
                    provider.columns.s0, &bx.axes, provider.k0,
                    provider.columns.b, term, mode,
                );
                let res = packed.and_then(|t| {
                    let mut acc = ctx.zero();
                    for fixed in combos_ref {
                        let v = match inverse_bases {
                            Some(inv) => factorized_packed_box_sum_f2m_with_fixed_and_inverse(
                                ctx, &t, bases, inv, fixed,
                            )?,
                            None => factorized_packed_box_sum_f2m_with_fixed(ctx, &t, bases, fixed)?,
                        };
                        acc = ctx.add(&acc, &v);
                    }
                    Ok(acc)
                });
                if tx.send((i, res)).is_err() { break; }
            });
        }
        drop(tx);
    });
    let mut results: Vec<Option<Result<F2mElement, String>>> = (0..total).map(|_| None).collect();
    for (i, res) in rx { results[i] = Some(res); }
    let mut acc = ctx.zero();
    for r in results {
        let v = r.ok_or_else(|| "missing parallel conditioned result".to_string())??;
        acc = ctx.add(&acc, &v);
    }
    Ok((acc, total))
}

/// Evaluate one real-profile digit box through the real packed-term provider
/// and branch-node bases.  Length-one digit boxes (e.g. `N=1`) factor into
/// small independent components after fixing the digit axis.
pub fn evaluate_profile_box_f2m_factorized(
    ctx: F2Ctx<'_>,
    provider: &crate::cryptanalysis::ecc2k130_l12_profile_provider::Ecc2k130BoxPackedProvider,
    shift: crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift,
    bx: &crate::cryptanalysis::ecc2k130_l12_digitboxes::DigitBox,
    bases: &[F2mElement],
) -> Result<(F2mElement, usize), String> {
    if bx.axes.iter().any(|&l| l != 1) {
        return Err("direct F2m factorization currently supports length-one digit boxes".into());
    }
    let terms = provider.packed_terms_for_box(shift, bx)?;
    let mut acc = ctx.zero();
    for term in &terms {
        acc = ctx.add(&acc, &factorized_packed_box_sum_f2m(ctx, term, bases)?);
    }
    Ok((acc, terms.len()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::binary_ecc::f2m::IrreduciblePoly;
    use crate::cryptanalysis::ecc2k130_l12_pack::{pack_edge_term, QuotientMode};
    use crate::cryptanalysis::ecc2k130_l12_edges::AffineEdgeTerm;
    use crate::cryptanalysis::ecc2k130_l12_vectors::AffineVectorMap;
    use crate::cryptanalysis::ecc2k130_l12_scalarbox::scalar_box_sum_mod_ell;
    use crate::cryptanalysis::ecc2k130_l12_scalar_crt::box_power_sum_mod_ell_from_exponents;

    /// Synthetic star term: axis 0 is a hub of length `hub_len`, axis 1 a leaf
    /// of length `leaf_len`, coupled only through `t_exp`'s cross term
    /// `q[0][1] = 1` (so `Q(z) = z0*z1`).  The joint component has volume
    /// `hub_len*leaf_len`; choosing these over the cap forces the star path.
    fn synthetic_hub_term(hub_len: u64, leaf_len: u64) -> PackedTerm {
        let nvars = 2usize;
        let mut t = RationalQuadratic::zero(nvars);
        t.q[0][1] = BigRational::one();
        PackedTerm {
            axes: vec![
                PackedAxis { low: 0, len: hub_len },
                PackedAxis { low: 0, len: leaf_len },
            ],
            t_exp: t,
            g_exp: RationalQuadratic::zero(nvars),
            u_exp: vec![],
            theta_exp: vec![],
            theta_pair_exp: vec![],
            lambda_exp: RationalQuadratic::zero(nvars),
            external_exp: vec![],
        }
    }

    /// Three nonzero F_{2^8} bases plus their inverses (forms = t,g,lambda).
    fn star_test_bases(ctx: F2Ctx<'_>) -> (Vec<F2mElement>, Vec<F2mElement>) {
        let bases = vec![
            F2mElement::from_biguint(&BigUint::from(3u8), 8),
            F2mElement::from_biguint(&BigUint::from(5u8), 8),
            F2mElement::from_biguint(&BigUint::from(7u8), 8),
        ];
        let inv: Vec<F2mElement> = bases.iter().map(|b| ctx.inv(b)).collect();
        (bases, inv)
    }

    #[test]
    fn star_factorization_finds_hub_and_decouples() {
        // hub_len*leaf_len = 2048*1001 = 2_050_048 > 2e6 cap: the joint
        // hub+leaf component must be flagged, the hub detected, and fixing it
        // must leave the single linear-only leaf within the cap.
        let term = synthetic_hub_term(2048, 1001);
        let forms = unit_forms(&term);
        let worst = worst_component_volume(&term, &forms, &[]);
        assert!(
            matches!(worst, Some(w) if w > FACTORIZED_COMPONENT_VOLUME_CAP),
            "expected joint component over cap, got {worst:?}"
        );
        assert_eq!(find_star_hub(&term, &forms), Some(0));
        let after = worst_component_volume(&term, &forms, &[(0, 0)]);
        assert!(
            after.map_or(true, |w| w <= FACTORIZED_COMPONENT_VOLUME_CAP),
            "fixing the hub must leave components within cap, got {after:?}"
        );
        // A term that already factors into small components needs no hub.
        let small = synthetic_hub_term(2, 3);
        assert!(worst_component_volume(&small, &unit_forms(&small), &[])
            .map_or(true, |w| w <= FACTORIZED_COMPONENT_VOLUME_CAP));
    }

    #[test]
    fn star_factorized_delegates_to_plain_on_small_term() {
        // A term whose every component is within the cap must delegate to the
        // plain factorized evaluator unchanged (the N=1 / already-small path
        // used by the real-profile prefix oracle).
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let (bases, inv) = star_test_bases(ctx);
        let term = synthetic_hub_term(2, 3);
        let star = star_factorized_packed_box_sum_f2m_with_inverse_bases(
            ctx, &term, &bases, &inv,
        ).unwrap();
        let plain = factorized_packed_box_sum_f2m_with_inverse_bases(
            ctx, &term, &bases, &inv,
        ).unwrap();
        assert_eq!(star, plain);
    }

    #[test]
    fn star_factorized_matches_manual_hub_sum_f2m() {
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let (bases, inv) = star_test_bases(ctx);
        let term = synthetic_hub_term(2048, 1001);
        let star = star_factorized_packed_box_sum_f2m_with_inverse_bases(
            ctx, &term, &bases, &inv,
        ).unwrap();
        // Independent manual hub sum: fix axis 0 to each d, factor the leaf.
        let mut expected = ctx.zero();
        for d in 0..2048i64 {
            let part = factorized_packed_box_sum_f2m_with_fixed_and_inverse(
                ctx, &term, &bases, &inv, &[(0, d)],
            ).unwrap();
            expected = ctx.add(&expected, &part);
        }
        assert_eq!(star, expected);
    }

    #[test]
    #[ignore]
    fn star_factorized_matches_direct_enumeration_f2m() {
        // Fully independent reference: enumerate the whole joint box.
        let hub_len: u64 = 2048;
        let leaf_len: u64 = 1001;
        let term = synthetic_hub_term(hub_len, leaf_len);
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let (bases, inv) = star_test_bases(ctx);
        let star = star_factorized_packed_box_sum_f2m_with_inverse_bases(
            ctx, &term, &bases, &inv,
        ).unwrap();
        let mut direct = ctx.zero();
        for d in 0..hub_len {
            for l in 0..leaf_len {
                // Q = z0*z1 = d*l is the only nonzero exponent (t_exp base).
                let e = BigUint::from(d * l);
                direct = ctx.add(&direct, &ctx.pow(&bases[0], &e));
            }
        }
        assert_eq!(star, direct);
    }

    #[test]
    fn factorized_sum_matches_direct_on_small_packed_term() {
        let map = AffineVectorMap::new(
            vec![BigInt::from(0u8)],
            vec![vec![BigInt::from(1u8)]],
        ).unwrap();
        let edge = AffineEdgeTerm { ordinary: vec![map], quotients: vec![], external: vec![] };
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

    /// Cross-check the factorized box-sum path against the axis-peeling
    /// Fourier reconstruction on the first real N=1 packed term, and report
    /// the connected-component structure that makes the factorized path
    /// tractable (huge axis linear-only => geometric series; remaining
    /// components enumerated within the 2e6 cap).
    ///
    /// The factorized path computes the same quantity as
    /// `scalar_box_sum_mod_ell` (asserted equal on small terms in
    /// `factorized_sum_matches_direct_on_small_packed_term`) but without the
    /// ell-1 Fourier frequency sweep: the box sum factors as a product of
    /// connected-component sums of the coupling graph, with single
    /// zero-self-quadratic axes evaluated by geometric series.  This is the
    /// production-scale path candidate for the real box (volume ~1.3e16).
    #[test]
    #[ignore]
    fn real_profile_first_term_factorized_vs_peeled_crosscheck() {
        use crate::cryptanalysis::ecc2k130_l12_profile_provider::{
            Ecc2k130BoxPackedProvider, ecc2k130_profile_order,
        };
        use crate::cryptanalysis::ecc2k130_l12_real_columns::build_ecc2k130_real_columns;
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift;
        use crate::cryptanalysis::ecc2k130_l12_scalarbox::scalar_box_sum_mod_ell_peeled_default;
        use num_bigint::BigUint;
        use std::time::Instant;

        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let boxes = partition_digit_boxes(&BigUint::from(1u8), cols.b, cols.d as usize).unwrap();
        let terms = provider.specialized_terms_for_box(PrefixShift::Zero, &boxes[0]).unwrap();
        let packed = provider.pack_specialized_term(&boxes[0], &terms[0]).unwrap();
        eprintln!("packed terms for first specialized term: {}", packed.len());
        let t = &packed[0];

        // ---- Component structure report (mirrors the factorized path's
        // adjacency computation: coupling iff some unit form has a nonzero
        // cross-quadratic entry between two free axes). ----
        let forms = unit_forms(t);
        let n = t.axes.len();
        let mut is_fixed = vec![false; n];
        for i in 0..n {
            if t.axes[i].len == 1 { is_fixed[i] = true; }
        }
        let free: Vec<usize> = (0..n).filter(|&i| !is_fixed[i]).collect();
        let mut adj = vec![vec![false; n]; n];
        let mut coupling_entries = 0usize;
        for &i in &free {
            for &j in &free {
                if i == j { continue; }
                if forms.iter().any(|f| !f.q[i][j].is_zero() || !f.q[j][i].is_zero()) {
                    adj[i][j] = true;
                    coupling_entries += 1;
                }
            }
        }
        eprintln!("axes: {:?}", t.axes.iter().map(|a| a.len).collect::<Vec<u64>>());
        eprintln!("free axes: {free:?}  coupling entries: {coupling_entries}");
        let mut seen = vec![false; n];
        let mut comps: Vec<Vec<usize>> = Vec::new();
        for &start in &free {
            if seen[start] { continue; }
            let mut comp = Vec::new();
            let mut stack = vec![start];
            seen[start] = true;
            while let Some(u) = stack.pop() {
                comp.push(u);
                for &v in &free {
                    if !seen[v] && adj[u][v] { seen[v] = true; stack.push(v); }
                }
            }
            comps.push(comp);
        }
        for comp in &comps {
            let vol: u128 = comp.iter().map(|&i| t.axes[i].len as u128).product();
            let linear_only = comp.len() == 1
                && forms.iter().all(|f| f.q[comp[0]][comp[0]].is_zero());
            eprintln!(
                "component {:?} volume={} linear_only={} self_q_nonzero={:?}",
                comp,
                vol,
                linear_only,
                forms.iter().map(|f| !f.q[comp[0]][comp[0]].is_zero()).collect::<Vec<bool>>(),
            );
        }

        // ---- Cross-check on the first packed term at ell = 101. ----
        let ell = 101u64;
        let gen = 3u64;
        let bases: Vec<u64> = (0..forms.len())
            .map(|i| {
                let mut v = 1u64;
                let mut e = (i as u64 * 3 + 1) % (ell - 1);
                while e > 0 { v = ((v as u128 * gen as u128) % ell as u128) as u64; e -= 1; }
                v
            })
            .collect();

        let t0 = Instant::now();
        let fact = factorized_packed_box_sum_mod_ell(t, &bases, ell).unwrap();
        let dt_fact = t0.elapsed();

        let t1 = Instant::now();
        let peeled = scalar_box_sum_mod_ell_peeled_default(t, ell, gen, &bases).unwrap();
        let dt_peeled = t1.elapsed();

        // ---- Independent exact computation (third method). ----
        // Component decomposition with full BigInt exponents, square-and-multiply
        // exponentiation WITHOUT the ell-1 reduction used by pow_mod_signed, and
        // the huge-axis geometric sum via recursive len-splitting
        // (G(2k) = G(k)(1+R^k), G(2k+1) = G(2k) + R^{2k}) instead of the
        // closed form (r^len - 1)/(r - 1).  Small components are enumerated at
        // full points with eval_big(baseline) differencing.
        fn pow_exact_mod(base: u64, exp: &BigInt, ell: u64) -> u64 {
            // Square-and-multiply on the absolute value parsed as u128 (all
            // exponents here are small); negative exponents invert the base.
            let neg = exp.sign() == num_bigint::Sign::Minus;
            let s = exp.to_string();
            let s = s.strip_prefix('-').unwrap_or(&s);
            let e: u128 = s.parse().expect("exponent fits u128");
            let b = (base as u128) % (ell as u128);
            let mut result: u128 = 1 % (ell as u128);
            let mut bb = b;
            let mut ee = e;
            while ee > 0 {
                if ee & 1 == 1 {
                    result = (result * bb) % (ell as u128);
                }
                bb = (bb * bb) % (ell as u128);
                ee >>= 1;
            }
            let mut r = result as u64;
            if neg {
                // Brute-force inverse (ell is small).
                for x in 1..ell {
                    if (r as u128 * x as u128) % ell as u128 == 1 {
                        r = x as u64;
                        break;
                    }
                }
            }
            r
        }
        fn geom_split(ratio: u64, len: u64, ell: u64) -> u64 {
            // G(len) = sum_{j<len} ratio^j mod ell via recursive splitting.
            fn go(ratio: u64, len: u64, ell: u64) -> u64 {
                if len == 0 { return 0; }
                if len == 1 { return 1 % ell; }
                if len % 2 == 0 {
                    let half = go(ratio, len / 2, ell);
                    let rk = pow_exact_mod(ratio, &BigInt::from(len / 2), ell);
                    (((half as u128) * ((1 + rk) as u128)) % ell as u128) as u64
                } else {
                    let even = go(ratio, len - 1, ell);
                    let e = BigInt::from(len - 1);
                    let r2 = pow_exact_mod(ratio, &e, ell);
                    ((even as u128 + r2 as u128) % ell as u128) as u64
                }
            }
            go(ratio, len, ell)
        }

        let n = t.axes.len();
        let mut is_fixed = vec![false; n];
        for i in 0..n {
            if t.axes[i].len == 1 { is_fixed[i] = true; }
        }
        let mut baseline = vec![0i64; n];
        for i in 0..n {
            if is_fixed[i] { baseline[i] = t.axes[i].low; }
        }
        // base_factor with true BigInt exponents.
        let mut base_factor = 1u64;
        for (rho, f) in forms.iter().enumerate() {
            let e0 = eval_big(f, &baseline).unwrap();
            base_factor = ((base_factor as u128 * pow_exact_mod(bases[rho], &e0, ell) as u128)
                % ell as u128) as u64;
        }
        // Component sums.  The free-axis components are exactly those found
        // above; recompute them here and classify linear-only vs coupled.
        let free: Vec<usize> = (0..n).filter(|&i| !is_fixed[i]).collect();
        let mut seen2 = vec![false; n];
        let mut total = base_factor;
        let mut huge_sum_reported: Option<u64> = None;
        for &start in &free {
            if seen2[start] { continue; }
            let mut comp = Vec::new();
            let mut stack = vec![start];
            seen2[start] = true;
            while let Some(u) = stack.pop() {
                comp.push(u);
                for &v in &free {
                    if !seen2[v] && adj[u][v] { seen2[v] = true; stack.push(v); }
                }
            }
            let linear_only = comp.len() == 1
                && forms.iter().all(|f| f.q[comp[0]][comp[0]].is_zero());
            let comp_sum = if linear_only {
                let i = comp[0];
                let len = t.axes[i].len;
                let low = t.axes[i].low;
                // slope via finite difference of the exact BigInt evaluation.
                let mut x0 = baseline.clone();
                let mut x1 = baseline.clone();
                x0[i] = 0;
                x1[i] = 1;
                let v0: Vec<BigInt> = forms.iter().map(|f| eval_big(f, &x0).unwrap()).collect();
                let v1: Vec<BigInt> = forms.iter().map(|f| eval_big(f, &x1).unwrap()).collect();
                // R = prod_rho A_rho^{slope_rho}; const = prod_rho A_rho^{slope_rho*low}.
                let mut ratio = 1u64;
                let mut konst = 1u64;
                for (rho, f) in forms.iter().enumerate() {
                    let slope = v1[rho].clone() - v0[rho].clone();
                    let e_low = &slope * BigInt::from(low);
                    konst = ((konst as u128 * pow_exact_mod(bases[rho], &e_low, ell) as u128)
                        % ell as u128) as u64;
                    ratio = ((ratio as u128 * pow_exact_mod(bases[rho], &slope, ell) as u128)
                        % ell as u128) as u64;
                }
                let g = geom_split(ratio, len, ell);
                let cs = ((konst as u128 * g as u128) % ell as u128) as u64;
                if len > 1_000_000 {
                    huge_sum_reported = Some(cs);
                }
                cs
            } else {
                // Enumerate the component at full points; exponent = Q(x) - Q(baseline).
                let mut x = baseline.clone();
                let mut s = 0u64;
                fn rec_ind(
                    k: usize,
                    comp: &[usize],
                    t: &PackedTerm,
                    forms: &[&RationalQuadratic],
                    baseline: &[i64],
                    bases: &[u64],
                    ell: u64,
                    x: &mut [i64],
                    s: &mut u64,
                ) {
                    if k == comp.len() {
                        let mut prod = 1u64;
                        for (rho, f) in forms.iter().enumerate() {
                            let ex = eval_big(f, x).unwrap() - eval_big(f, baseline).unwrap();
                            prod = ((prod as u128 * pow_exact_mod(bases[rho], &ex, ell) as u128)
                                % ell as u128) as u64;
                        }
                        *s = ((*s as u128 + prod as u128) % ell as u128) as u64;
                        return;
                    }
                    let axis = comp[k];
                    for j in 0..t.axes[axis].len {
                        x[axis] = t.axes[axis].low + j as i64;
                        rec_ind(k + 1, comp, t, forms, baseline, bases, ell, x, s);
                    }
                    x[axis] = 0;
                }
                rec_ind(0, &comp, t, &forms, &baseline, &bases, ell, &mut x, &mut s);
                s
            };
            total = ((total as u128 * comp_sum as u128) % ell as u128) as u64;
        }
        if let Some(h) = huge_sum_reported {
            eprintln!("independent huge-axis geometric component sum: {h}");
        }

        eprintln!(
            "ell=101: factorized={fact} ({:?})  peeled-fourier={peeled} ({:?})  independent-exact={total}",
            dt_fact, dt_peeled,
        );
        assert_eq!(total, fact, "independent exact computation != factorized path");
        eprintln!("NOTE: peeled-fourier = {peeled} (f64 reconstruction; compare to {total})");
    }
    #[test]
    fn factorized_f2m_sum_matches_direct_on_small_term_and_real_profile_term() {
        use crate::binary_ecc::f2m::IrreduciblePoly;
        use crate::cryptanalysis::ecc2k130_l12_profile_provider::{
            build_family_chart_data, ecc2k130_profile_order,
            family_profile_bases_at_node_with_inverse, Ecc2k130BoxPackedProvider,
        };
        use crate::cryptanalysis::ecc2k130_l12_real_columns::{
            build_ecc2k130_real_columns, public_curve_and_target,
        };
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift;
        use crate::cryptanalysis::ecc2k130_l12_solve::{solve_anchor_series, AnchorTarget};
        use num_bigint::BigUint;

        // Small F2^8 direct-vs-factorized check.
        let irr8 = IrreduciblePoly::deg_8();
        let ctx8 = F2Ctx { irr: &irr8, m: 8 };
        let map = AffineVectorMap::new(vec![BigInt::from(0u8)], vec![vec![BigInt::from(1u8)]]).unwrap();
        let edge = AffineEdgeTerm { ordinary: vec![map], quotients: vec![], external: vec![] };
        let term8 = pack_edge_term(1, &[2], 0, 1, &edge, &[]).unwrap();
        let forms8 = unit_forms(&term8);
        let bases8: Vec<F2mElement> = (0..forms8.len())
            .map(|i| F2mElement::from_bit_positions(&[0, (i as u32 % 5) + 1], 8))
            .collect();
        // Direct enumeration in F2^8 over all axes.
        let mut direct = ctx8.zero();
        let mut x8 = vec![0i64; term8.axes.len()];
        fn rec8(
            axis: usize,
            term: &PackedTerm,
            forms: &[&RationalQuadratic],
            bases: &[F2mElement],
            ctx: F2Ctx<'_>,
            x: &mut [i64],
            acc: &mut F2mElement,
        ) {
            if axis == term.axes.len() {
                let mut prod = ctx.one();
                for (rho, f) in forms.iter().enumerate() {
                    let e = eval_int(f, x).unwrap();
                    let group = BigInt::from(255u16);
                    let mut ei = BigInt::from(e) % &group;
                    if ei < BigInt::zero() { ei += &group; }
                    let ebu: BigUint = ei.to_string().parse().unwrap();
                    prod = ctx.mul(&prod, &ctx.pow(&bases[rho], &ebu));
                }
                *acc = ctx.add(acc, &prod);
                return;
            }
            let ax = &term.axes[axis];
            for j in 0..ax.len {
                x[axis] = ax.low + j as i64;
                rec8(axis + 1, term, forms, bases, ctx, x, acc);
            }
        }
        rec8(0, &term8, &forms8, &bases8, ctx8, &mut x8, &mut direct);
        let fact8 = factorized_packed_box_sum_f2m(ctx8, &term8, &bases8).unwrap();
        assert_eq!(fact8, direct);

        // Real ECC2K-130 first edge term in F2^131 using genuine family
        // branch data and the guarded positive+inverse slot convention.
        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let boxes = partition_digit_boxes(&BigUint::from(1u8), cols.b, cols.d as usize).unwrap();
        let terms = provider.specialized_terms_for_box(PrefixShift::Zero, &boxes[0]).unwrap();
        let packed = provider.pack_specialized_term(&boxes[0], &terms[0]).unwrap();
        let irr = IrreduciblePoly { degree: 131, low_terms: vec![0, 1, 2, 13] };
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let (curve, pp, qq) = public_curve_and_target();
        let data = build_family_chart_data(ctx, &curve, &pp, &qq, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let anchor = solve_anchor_series(ctx, &data.marks[0], &target, 2).unwrap();
        let bits = vec![false; cols.s0 - 1];
        let mut enet = crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2::new(&curve, pp, qq);
        let mut node = F2mElement::from_biguint(&BigUint::from(1u8), ctx.m);
        let mut pair = family_profile_bases_at_node_with_inverse(
            ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
        ).unwrap();
        let mut tries = 0u64;
        while (pair.0.iter().any(|b| b.is_zero()) || pair.1.iter().any(|b| b.is_zero()))
            && tries < 32
        {
            tries += 1;
            node = F2mElement::from_biguint(&BigUint::from(tries + 1), ctx.m);
            pair = family_profile_bases_at_node_with_inverse(
                ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
            ).unwrap();
        }
        assert!(!pair.0.iter().any(|b| b.is_zero()), "no all-nonzero node found");
        assert!(!pair.1.iter().any(|b| b.is_zero()), "no all-nonzero inverse node found");
        let mut n_ok = 0usize;
        for t in &packed {
            if forms_for_eq(t) != pair.0.len() { continue; }
            let v = factorized_packed_box_sum_f2m_with_inverse_bases(
                ctx, t, &pair.0, &pair.1,
            ).unwrap();
            assert_eq!(v.m_value(), 131);
            n_ok += 1;
        }
        assert!(n_ok > 0);
        fn forms_for_eq(term: &PackedTerm) -> usize { unit_forms(term).len() }
    }

    #[test]
    #[ignore = "expensive full 344 packed-term real-profile evaluation; run explicitly"]
    fn real_profile_n1_prefix_value_in_f2m_via_factorized_provider() {
        use crate::cryptanalysis::ecc2k130_l12_profile_provider::{
            build_family_chart_data, ecc2k130_profile_order,
            family_profile_bases_at_node_with_inverse, Ecc2k130BoxPackedProvider,
        };
        use crate::cryptanalysis::ecc2k130_l12_real_columns::{
            build_ecc2k130_real_columns, public_curve_and_target,
        };
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift;
        use crate::cryptanalysis::ecc2k130_l12_solve::{solve_anchor_series, AnchorTarget};
        use num_bigint::BigUint;
        use crate::binary_ecc::f2m::IrreduciblePoly;

        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let boxes = partition_digit_boxes(&BigUint::from(1u8), cols.b, cols.d as usize).unwrap();
        let irr = IrreduciblePoly { degree: 131, low_terms: vec![0, 1, 2, 13] };
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let (curve, pp, qq) = public_curve_and_target();
        let data = build_family_chart_data(ctx, &curve, &pp, &qq, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let anchor = solve_anchor_series(ctx, &data.marks[0], &target, 2).unwrap();
        let bits = vec![false; cols.s0 - 1];
        let mut enet = crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2::new(&curve, pp, qq);
        let mut node = F2mElement::from_biguint(&BigUint::from(1u8), ctx.m);
        let mut pair = family_profile_bases_at_node_with_inverse(
            ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
        ).unwrap();
        let mut tries = 0u64;
        while (pair.0.iter().any(|b| b.is_zero()) || pair.1.iter().any(|b| b.is_zero()))
            && tries < 32
        {
            tries += 1;
            node = F2mElement::from_biguint(&BigUint::from(tries + 1), ctx.m);
            pair = family_profile_bases_at_node_with_inverse(
                ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
            ).unwrap();
        }
        assert!(!pair.0.iter().any(|b| b.is_zero()));
        assert!(!pair.1.iter().any(|b| b.is_zero()));
        let (val_factorized, nterms) = evaluate_profile_box_f2m_factorized_parallel_with_inverse(
            ctx, &provider, PrefixShift::Zero, &boxes[0], &pair.0, &pair.1, 16,
        ).unwrap();
        assert_eq!(nterms, 344);
        let (val_conditioned, nterms_c) =
            evaluate_profile_box_f2m_conditioned_parallel_with_inverse(
                ctx, &provider, PrefixShift::Zero, &boxes[0],
                &pair.0, &pair.1, 16, 1,
            ).unwrap();
        assert_eq!(nterms_c, 344);
        assert_eq!(val_factorized, val_conditioned);
        eprintln!(
            "real profile N=1 F2^131 inverse-slot factorized value: nonzero={} terms={}",
            !val_factorized.is_zero(), nterms,
        );
    }

    #[test]
    fn factorized_packed_sum_includes_ordered_external_pullback_units() {
        use crate::binary_ecc::f2m::IrreduciblePoly;
        use crate::cryptanalysis::ecc2k130_l12_pack::pack_edge_term;
        use crate::cryptanalysis::ecc2k130_l12_edges::AffineEdgeTerm;
        use crate::cryptanalysis::ecc2k130_l12_vectors::AffineVectorMap;
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        // v(z) = (1 + 2 z, -1 + 3 z), weighted by 5 in Pullback.total.
        let map = AffineVectorMap::new(
            vec![BigInt::from(1u8), BigInt::from(-1i8)],
            vec![vec![BigInt::from(2u8), BigInt::from(3u8)]],
        ).unwrap();
        let edge = AffineEdgeTerm {
            ordinary: vec![],
            quotients: vec![],
            external: vec![(map, BigRational::from_integer(BigInt::from(5u8)))],
        };
        let term = pack_edge_term(2, &[2], 0, 3, &edge, &[]).unwrap();
        let forms = unit_forms(&term);
        let ext_forms = 3usize; // two singles + one unordered pair
        let branch_forms = forms.len() - ext_forms;
        let ext_bases = vec![
            F2mElement::from_bit_positions(&[1, 3], 8),
            F2mElement::from_bit_positions(&[0, 2, 5], 8),
            F2mElement::from_bit_positions(&[2, 4], 8),
        ];
        let mut bases: Vec<F2mElement> = vec![ctx.one(); branch_forms];
        bases.extend(ext_bases.iter().cloned());
        let packed = factorized_packed_box_sum_f2m(ctx, &term, &bases).unwrap();
        // Independent Pullback.exponent evaluation at z=0 and z=1.
        let mut direct = ctx.zero();
        for z in 0i64..2 {
            let v0 = BigInt::from(1 + 2 * z);
            let v1 = BigInt::from(-1 + 3 * z);
            let sum = &v0 + &v1;
            let a0 = BigInt::from(2u8) * &v0 * &v0 - &v0 * &sum;
            let a1 = BigInt::from(2u8) * &v1 * &v1 - &v1 * &sum;
            let exps = [BigInt::from(5u8) * a0, BigInt::from(5u8) * a1, BigInt::from(5u8) * &v0 * &v1];
            let mut prod = ctx.one();
            for (base, e) in ext_bases.iter().zip(exps.iter()) {
                let mut exp = e.clone();
                let group = (BigInt::one() << 8) - BigInt::one();
                exp = exp % &group;
                if exp < BigInt::zero() { exp += &group; }
                let exp_u: BigUint = exp.to_string().parse().unwrap();
                prod = ctx.mul(&prod, &ctx.pow(base, &exp_u));
            }
            direct = ctx.add(&direct, &prod);
        }
        assert_eq!(packed, direct);
    }

    #[test]
    fn conditioned_factorization_matches_direct_on_two_point_axis() {
        use crate::binary_ecc::f2m::IrreduciblePoly;
        use crate::cryptanalysis::ecc2k130_l12_pack::pack_edge_term;
        use crate::cryptanalysis::ecc2k130_l12_edges::AffineEdgeTerm;
        use crate::cryptanalysis::ecc2k130_l12_vectors::AffineVectorMap;

        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let map = AffineVectorMap::new(vec![BigInt::from(0u8)], vec![vec![BigInt::from(1u8)]]).unwrap();
        let edge = AffineEdgeTerm { ordinary: vec![map], quotients: vec![], external: vec![] };
        let term = pack_edge_term(1, &[2], 0, 1, &edge, &[]).unwrap();
        let forms = unit_forms(&term);
        let bases: Vec<F2mElement> = (0..forms.len())
            .map(|i| F2mElement::from_bit_positions(&[0, (i as u32 % 5) + 1], 8))
            .collect();
        // Sum over axis 0 fixed to each of its two values.
        let mut total = ctx.zero();
        for v in 0..term.axes[0].len {
            let _ = v;
        }
        // Direct full sum via existing factorized function on fixed override
        // for the first axis if it is variable; here axes may have len1
        // theta axes and len2 digit axis at index0.
        for v in 0..term.axes[0].len {
            let fixed = vec![(0usize, term.axes[0].low + v as i64)];
            total = ctx.add(&total, &factorized_packed_box_sum_f2m_with_fixed(ctx, &term, &bases, &fixed).unwrap());
        }
        let direct = factorized_packed_box_sum_f2m(ctx, &term, &bases).unwrap();
        assert_eq!(total, direct);
    }

    #[test]
    fn factorized_inverse_slot_matches_direct_enumeration_on_negative_ordinary_map() {
        use crate::binary_ecc::f2m::IrreduciblePoly;
        use crate::cryptanalysis::ecc2k130_l12_edges::AffineEdgeTerm;
        use crate::cryptanalysis::ecc2k130_l12_pack::pack_edge_term;
        use crate::cryptanalysis::ecc2k130_l12_vectors::AffineVectorMap;
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let map = AffineVectorMap::new(
            vec![BigInt::from(0u8), BigInt::from(-1i8)],
            vec![vec![BigInt::from(0u8), BigInt::from(0u8)]],
        ).unwrap();
        let edge = AffineEdgeTerm {
            ordinary: vec![map], quotients: vec![], external: vec![],
        };
        let term = pack_edge_term(2, &[1], 1, 3, &edge, &[]).unwrap();
        let forms = unit_forms(&term);
        let bases: Vec<F2mElement> = (0..forms.len())
            .map(|i| F2mElement::from_bit_positions(&[0, (i as u32 % 5) + 1], 8))
            .collect();
        let inv: Vec<F2mElement> = bases.iter().map(|b| ctx.inv(b)).collect();
        let mut direct = ctx.zero();
        let mut x = vec![0i64; term.axes.len()];
        fn rec(
            axis: usize,
            term: &PackedTerm,
            forms: &[&RationalQuadratic],
            bases: &[F2mElement],
            inv: &[F2mElement],
            ctx: F2Ctx<'_>,
            x: &mut [i64],
            acc: &mut F2mElement,
        ) {
            if axis == term.axes.len() {
                let mut prod = ctx.one();
                for (rho, f) in forms.iter().enumerate() {
                    let e = eval_big(f, x).unwrap();
                    prod = ctx.mul(&prod, &pow_f2m_signed_split(ctx, &bases[rho], Some(&inv[rho]), &e).unwrap());
                }
                *acc = ctx.add(acc, &prod);
                return;
            }
            let ax = &term.axes[axis];
            for j in 0..ax.len {
                x[axis] = ax.low + j as i64;
                rec(axis + 1, term, forms, bases, inv, ctx, x, acc);
            }
        }
        rec(0, &term, &forms, &bases, &inv, ctx, &mut x, &mut direct);
        let fact = factorized_packed_box_sum_f2m_with_inverse_bases(
            ctx, &term, &bases, &inv,
        ).unwrap();
        assert_eq!(fact, direct);
    }

    /// Completeness check: does `factorized_packed_box_sum_mod_ell` handle every
    /// real N=1 packed term, or does it error on some?  The factorized path
    /// errors ("component too large") when a NON-linear-only connected component
    /// of the coupling graph has volume > 2e6; linear-only single axes (zero
    /// self-quadratic term) are handled by the geometric series at any length.
    /// This iterates every real N=1 packed term (both prefix shifts, all digit
    /// boxes) and reports the component structure, so we know whether a fallback
    /// evaluator is needed for real-scale boxes.  It only builds the terms and
    /// inspects the coupling graph — it does not evaluate any box sum.
    #[test]
    #[ignore]
    fn real_profile_factorized_completeness_check() {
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

        let mut total_terms = 0usize;
        let mut error_terms = 0usize;
        let mut max_nonlinear_component_vol: u128 = 0;
        let mut linear_only_huge = 0usize;
        for shift in [PrefixShift::Zero, PrefixShift::MinusE2] {
            for (bi, bx) in boxes.iter().enumerate() {
                let terms = provider.packed_terms_for_box(shift, bx).unwrap();
                for t in &terms {
                    total_terms += 1;
                    let forms = unit_forms(t);
                    let n = t.axes.len();
                    let mut is_fixed = vec![false; n];
                    for i in 0..n { if t.axes[i].len == 1 { is_fixed[i] = true; } }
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
                    for &start in &free {
                        if seen[start] { continue; }
                        let mut comp = Vec::new();
                        let mut stack = vec![start];
                        seen[start] = true;
                        while let Some(u) = stack.pop() {
                            comp.push(u);
                            for &v in &free {
                                if !seen[v] && adj[u][v] { seen[v] = true; stack.push(v); }
                            }
                        }
                        let linear_only = comp.len() == 1
                            && forms.iter().all(|f| f.q[comp[0]][comp[0]].is_zero());
                        let vol: u128 = comp.iter().map(|&i| t.axes[i].len as u128).product();
                        if linear_only {
                            if vol > 2_000_000 { linear_only_huge += 1; }
                        } else {
                            max_nonlinear_component_vol = max_nonlinear_component_vol.max(vol);
                            if vol > 2_000_000 {
                                error_terms += 1;
                                eprintln!(
                                    "shift={:?} box {bi}: component {:?} (axes {:?}) volume {} would ERROR",
                                    shift, comp,
                                    comp.iter().map(|&i| t.axes[i].len).collect::<Vec<u64>>(),
                                    vol,
                                );
                            }
                        }
                    }
                }
            }
        }
        eprintln!(
            "real N=1 factorized completeness: total_terms={total_terms} would-error={error_terms} \
             linear-only-huge-components={linear_only_huge} max-nonlinear-component-volume={max_nonlinear_component_vol}",
        );
    }

    /// Generality check for the factorized prefix oracle on the order/log
    /// driver's bisection inputs.  The driver queries `N = U+1` for
    /// `U = 1, 2, 4, 8, ...`, so this inspects the coupling-graph connected
    /// components of every real packed term for those digit boxes (both prefix
    /// shifts) WITHOUT evaluating the box sums.  The factorized evaluator only
    /// errors when a NON-linear-only component has volume > 2e6; linear-only
    /// single axes use the geometric series at any length.  If `would-error`
    /// stays 0 across the range, the factorized oracle can serve the full
    /// bisection on the real profile (bypassing the Section 7 axis guards and
    /// the System/Project rational-height barrier, which the direct F_{2^m}
    /// box sums never touch).
    #[test]
    #[ignore = "diagnostic; run explicitly"]
    fn real_profile_factorized_generality_check() {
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
        eprintln!("real radix b={} digits d={}", cols.b, cols.d);

        let mut n_vals: Vec<u64> = Vec::new();
        for j in 0..=5u32 { n_vals.push((1u64 << j) + 1); }
        n_vals.push(1000);
        for n in n_vals {
            let n_big = BigUint::from(n);
            let boxes = partition_digit_boxes(&n_big, cols.b, cols.d as usize).unwrap();
            let mut total_terms = 0usize;
            let mut error_terms = 0usize;
            let mut max_nonlinear_vol: u128 = 0;
            for shift in [PrefixShift::Zero, PrefixShift::MinusE2] {
                for bx in &boxes {
                    let terms = provider.packed_terms_for_box(shift, bx).unwrap();
                    for t in &terms {
                        total_terms += 1;
                        let forms = unit_forms(t);
                        let na = t.axes.len();
                        let mut is_fixed = vec![false; na];
                        for i in 0..na { if t.axes[i].len == 1 { is_fixed[i] = true; } }
                        let free: Vec<usize> = (0..na).filter(|&i| !is_fixed[i]).collect();
                        let mut adj = vec![vec![false; na]; na];
                        for &i in &free {
                            for &j in &free {
                                if i == j { continue; }
                                if forms.iter().any(|f| !f.q[i][j].is_zero() || !f.q[j][i].is_zero()) {
                                    adj[i][j] = true;
                                }
                            }
                        }
                        let mut seen = vec![false; na];
                        for &start in &free {
                            if seen[start] { continue; }
                            let mut comp = Vec::new();
                            let mut stack = vec![start];
                            seen[start] = true;
                            while let Some(u) = stack.pop() {
                                comp.push(u);
                                for &v in &free {
                                    if !seen[v] && adj[u][v] { seen[v] = true; stack.push(v); }
                                }
                            }
                            let linear_only = comp.len() == 1
                                && forms.iter().all(|f| f.q[comp[0]][comp[0]].is_zero());
                            let vol: u128 = comp.iter().map(|&i| t.axes[i].len as u128)
                                .fold(1u128, |acc, l| acc.saturating_mul(l));
                            if !linear_only {
                                max_nonlinear_vol = max_nonlinear_vol.max(vol);
                                if vol > 2_000_000 {
                                    error_terms += 1;
                                    if error_terms <= 5 {
                                        eprintln!(
                                            "  would-error component: axes {:?} volume {}",
                                            comp.iter().map(|&i| t.axes[i].len).collect::<Vec<u64>>(),
                                            vol,
                                        );
                                    }
                                }
                            }
                        }
                    }
                }
            }
            eprintln!(
                "N={n}: boxes={} total_terms={total_terms} would-error={error_terms} max-nonlinear-vol={max_nonlinear_vol}",
                boxes.len(),
            );
        }
    }

}
