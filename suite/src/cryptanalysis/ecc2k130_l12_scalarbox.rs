//! Section 6.3–6.4 scalar box reconstruction over an auxiliary prime:
//! multiplicative Fourier inversion recovering
//! `sum_{x in box} prod_rho A_rho^{Q_rho(x)} mod ell`.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{ToPrimitive, Zero};

use crate::cryptanalysis::ecc2k130_l12_pack::PackedTerm;
use crate::cryptanalysis::ecc2k130_l12_packphase::{
    packed_term_phase_at_u, packed_term_phase_expansion,
};
use crate::cryptanalysis::ecc2k130_l12_evaluator::{evaluate_damped_phase, EvaluationConfig};
use crate::cryptanalysis::ecc2k130_l12_gaussbox::{
    gauss_box_sum_via_peeling, GAUSSBOX_DEFAULT_MAX_SMALL_VOLUME,
};
use crate::cryptanalysis::ecc2k130_l12_scalar::crt_centered;
use crate::cryptanalysis::ecc2k130_l12_phase::QuadraticPhase;
use crate::cryptanalysis::ecc2k130_l12_fourier::C64;
use crate::cryptanalysis::ecc2k130_l12_section7_bridge::{evaluate_phase_box_certified, evaluate_phase_box_certified_with_bound, evaluate_phase_box_fast, evaluate_phase_box_section7, Section7BoxConfig};
use crate::cryptanalysis::ecc2k130_l12_digitprefix::digit_box_prefix_sum;
use crate::cryptanalysis::ecc2k130_l12_prefix::{PrefixOracle, PrefixShift};
use crate::cryptanalysis::ecc2k130_l12_digitboxes::DigitBox;
use crate::binary_ecc::f2m::F2mElement;
use crate::cryptanalysis::ecc2k130_l12::F2Ctx;
use crate::cryptanalysis::ecc2k130_l12_scalar_crt::{box_power_sum_f2m_crt_signed_with_node_and_inverse, box_power_sum_mod_ell_from_exponents, packed_unit_forms};
use crate::cryptanalysis::ecc2k130_l12_boxfactor::factorized_packed_box_sum_mod_ell;

fn discrete_log_table(ell: u64, gen: u64) -> Vec<u64> {
    let mut out = vec![0u64; ell as usize];
    let mut cur = 1u64;
    for j in 0..(ell - 1) {
        out[cur as usize] = j;
        cur = ((cur as u128 * gen as u128) % ell as u128) as u64;
    }
    out
}

fn mod_pow(mut b: u64, mut e: i64, m: u64) -> u64 {
    let phi = (m - 1) as i128;
    let mut exp = (e as i128).rem_euclid(phi) as u64;
    let mut r = 1u64 % m;
    b %= m;
    while exp > 0 {
        if exp & 1 == 1 { r = ((r as u128 * b as u128) % m as u128) as u64; }
        b = ((b as u128 * b as u128) % m as u128) as u64;
        exp >>= 1;
    }
    r
}

fn rq_to_i64(form: &crate::cryptanalysis::ecc2k130_l12_exponents::RationalQuadratic, x: &[BigInt]) -> Result<i64, String> {
    let v = form.eval(x);
    if v.denom() != &BigInt::from(1u8) { return Err("nonintegral exponent".into()); }
    v.numer().to_i64().ok_or_else(|| "exponent overflow i64".into())
}

fn unit_forms(term: &PackedTerm) -> Vec<&crate::cryptanalysis::ecc2k130_l12_exponents::RationalQuadratic> {
    let mut v: Vec<&crate::cryptanalysis::ecc2k130_l12_exponents::RationalQuadratic> = Vec::new();
    v.push(&term.t_exp);
    v.push(&term.g_exp);
    for f in &term.u_exp { v.push(f); }
    for f in &term.theta_exp { v.push(f); }
    for i in 0..term.theta_pair_exp.len() { for j in 0..i { v.push(&term.theta_pair_exp[i][j]); } }
    v.push(&term.lambda_exp);
    for f in &term.external_exp { v.push(f); }
    v
}

fn direct_box_sum_mod_ell(term: &PackedTerm, bases: &[u64], ell: u64) -> Result<u64, String> {
    let forms = unit_forms(term);
    if forms.len() != bases.len() { return Err("base count mismatch".into()); }
    let mut acc = 0u64;
    let dim = term.axes.len();
    let mut x = vec![BigInt::zero(); dim];
    fn rec(
        term: &PackedTerm,
        forms: &[&crate::cryptanalysis::ecc2k130_l12_exponents::RationalQuadratic],
        bases: &[u64],
        ell: u64,
        axis: usize,
        x: &mut [BigInt],
        acc: &mut u64,
    ) -> Result<(), String> {
        if axis == term.axes.len() {
            let mut prod = 1u64;
            for rho in 0..forms.len() {
                let e = rq_to_i64(forms[rho], x)?;
                prod = ((prod as u128 * mod_pow(bases[rho], e, ell) as u128) % ell as u128) as u64;
            }
            *acc = (*acc + prod) % ell;
            return Ok(());
        }
        for v in 0..term.axes[axis].len {
            x[axis] = BigInt::from(term.axes[axis].low as i128 + v as i128);
            rec(term, forms, bases, ell, axis + 1, x, acc)?;
        }
        Ok(())
    }
    rec(term, &forms, bases, ell, 0, &mut x, &mut acc)?;
    Ok(acc)
}

/// Reconstruct `Z = sum_{x in box} prod_rho A_rho^{Q_rho(x)+1} mod ell` via
/// Section 6.4 Fourier inversion, then divide by `prod A_rho` to recover the
/// scalar box sum.  Uses the direct phase sum at each Fourier frequency;
/// production replaces this reference sum with the Gaussian/HKZ evaluator.
pub fn scalar_box_sum_mod_ell(
    term: &PackedTerm,
    ell: u64,
    generator: u64,
    bases: &[u64],
    max_volume: u128,
) -> Result<u64, String> {
    scalar_box_sum_mod_ell_inner(term, ell, generator, bases, max_volume, false)
}

/// Same scalar box reconstruction, but each Fourier frequency's phase sum is
/// evaluated through the adaptive Section 7.1 smoothed plan evaluator rather
/// than direct box enumeration.
pub fn scalar_box_sum_mod_ell_analytic(
    term: &PackedTerm,
    ell: u64,
    generator: u64,
    bases: &[u64],
    max_volume: u128,
) -> Result<u64, String> {
    scalar_box_sum_mod_ell_inner(term, ell, generator, bases, max_volume, true)
}

fn scalar_box_sum_mod_ell_inner(
    term: &PackedTerm,
    ell: u64,
    generator: u64,
    bases: &[u64],
    max_volume: u128,
    use_analytic: bool,
) -> Result<u64, String> {
    scalar_box_sum_mod_ell_with(term, ell, generator, bases, max_volume, |phase| {
        if use_analytic {
            let ev = evaluate_damped_phase(
                phase,
                &EvaluationConfig { precision_bits: 8, smoothing_level: Some(8) },
            );
            Ok((ev.re, ev.im))
        } else {
            Ok(phase.naive_sum())
        }
    })
}

/// Scalar box reconstruction with a caller-supplied complex phase-sum
/// evaluator for each Fourier frequency.
pub fn scalar_box_sum_mod_ell_with<F>(
    term: &PackedTerm,
    ell: u64,
    generator: u64,
    bases: &[u64],
    max_volume: u128,
    mut phase_eval: F,
) -> Result<u64, String>
where
    F: FnMut(&QuadraticPhase) -> Result<(f64, f64), String>,
{
    if ell < 3 || ell % 2 == 0 { return Err("ell must be odd prime".into()); }
    let forms = unit_forms(term);
    if forms.len() != bases.len() { return Err("base count mismatch".into()); }
    let mprime = ell - 1;
    let volume: u128 = term.axes.iter().map(|a| a.len as u128).product();
    if volume > max_volume { return Err(format!("box volume {volume} exceeds reference limit {max_volume}")); }
    let dlog = discrete_log_table(ell, generator);
    for &b in bases {
        if b == 0 || dlog[b as usize] == 0 && b != 1 % ell {
            if b == 0 { return Err("zero base".into()); }
        }
    }
    let mut w = Vec::with_capacity(mprime as usize);
    let mut cur = 1u64;
    for _ in 0..mprime {
        w.push(cur);
        cur = ((cur as u128 * generator as u128) % ell as u128) as u64;
    }
    let mut acc_re = 0.0f64;
    let mut acc_im = 0.0f64;
    let pi = std::f64::consts::PI;
    // The u-independent phase expansion is built once; each frequency only
    // needs the O(dim^2) scalar recombination.
    let phase_exp = packed_term_phase_expansion(term, ell, generator, bases)?;
    for u in 0..mprime {
        let mut wu_re = 0.0f64;
        let mut wu_im = 0.0f64;
        for (j, &wj) in w.iter().enumerate() {
            let ang = -2.0 * pi * (u as f64) * (j as f64) / (mprime as f64);
            wu_re += wj as f64 * ang.cos();
            wu_im += wj as f64 * ang.sin();
        }
        let phase = packed_term_phase_at_u(&phase_exp, u)?;
        let (su_re, su_im, _) = evaluate_phase_sum_contracted(&phase, |p| {
            let (r, i) = phase_eval(p)?;
            Ok((r, i, 0.0))
        })?;
        acc_re += wu_re * su_re - wu_im * su_im;
        acc_im += wu_re * su_im + wu_im * su_re;
    }
    let avg_re = acc_re / (mprime as f64);
    let _ = acc_im;
    let rounded = avg_re.round();
    if !rounded.is_finite() { return Err("non-finite Fourier reconstruction".into()); }
    let z_mod = (rounded as i128).rem_euclid(ell as i128) as u64;
    let mut prod_bases = 1u64;
    for &b in bases {
        prod_bases = ((prod_bases as u128 * b as u128) % ell as u128) as u64;
    }
    let inv_prod = mod_pow(prod_bases, -1, ell);
    Ok(((z_mod as u128 * inv_prod as u128) % ell as u128) as u64)
}

/// Scalar box reconstruction whose per-frequency box sum is evaluated by the
/// axis-peeling Gauss evaluator ([`gauss_box_sum_via_peeling`]) instead of the
/// plan-based Section 7 machinery.
///
/// The full box volume guard of [`scalar_box_sum_mod_ell_with`] does not apply
/// here: the peel evaluator peels the largest axis analytically and only
/// enumerates the remaining axes, enforcing its own budget `max_small_volume`
/// on that remaining volume (it returns an error when the remaining volume is
/// too large).  So the entry point passes an unbounded `max_volume` to the
/// shared reconstruction and relies on the peel evaluator's budget.  This is
/// the CRT-path entry that makes the real `N = 1` term (box volume ~1.3e16,
/// remaining ~1.05e6 after peeling the `12487490323` axis) tractable.
pub fn scalar_box_sum_mod_ell_peeled(
    term: &PackedTerm,
    ell: u64,
    generator: u64,
    bases: &[u64],
    max_small_volume: u64,
) -> Result<u64, String> {
    scalar_box_sum_mod_ell_with(term, ell, generator, bases, u128::MAX, |phase| {
        let (re, im, _err) = gauss_box_sum_via_peeling(phase, max_small_volume)?;
        Ok((re, im))
    })
}

/// Default-budget convenience wrapper around [`scalar_box_sum_mod_ell_peeled`].
pub fn scalar_box_sum_mod_ell_peeled_default(
    term: &PackedTerm,
    ell: u64,
    generator: u64,
    bases: &[u64],
) -> Result<u64, String> {
    scalar_box_sum_mod_ell_peeled(term, ell, generator, bases, GAUSSBOX_DEFAULT_MAX_SMALL_VOLUME)
}

/// If an axis appears only linearly in the quadratic phase (zero row/column
/// in the quadratic matrix), contract that axis analytically.  Returns the
/// reduced phase, the removed `(length, linear_numerator)` list, and whether
/// contraction happened.
pub fn contract_linear_phase_axes(
    phase: &QuadraticPhase,
) -> Result<(QuadraticPhase, Vec<(u64, i64)>), String> {
    let dim = phase.dim;
    let mut linear_axes = Vec::new();
    let mut kept = Vec::new();
    for k in 0..dim {
        let linear = (0..dim).all(|j| phase.f[k][j] == 0 && phase.f[j][k] == 0);
        if linear {
            linear_axes.push(k);
        } else {
            kept.push(k);
        }
    }
    if linear_axes.is_empty() {
        return Ok((phase.clone(), Vec::new()));
    }
    let mut removed = Vec::with_capacity(linear_axes.len());
    let mut new_c0 = phase.c0 as i128;
    for &k in &linear_axes {
        removed.push((phase.box_axes[k].len, phase.v[k]));
        new_c0 += (phase.v[k] as i128) * (phase.box_axes[k].low as i128);
    }
    let new_dim = kept.len();
    let mut nf = vec![vec![0i64; new_dim]; new_dim];
    let mut nv = vec![0i64; new_dim];
    let mut naxes = Vec::with_capacity(new_dim);
    for (a, &ia) in kept.iter().enumerate() {
        nv[a] = phase.v[ia];
        naxes.push(phase.box_axes[ia].clone());
        for (b, &ib) in kept.iter().enumerate() {
            nf[a][b] = phase.f[ia][ib];
        }
    }
    let reduced = QuadraticPhase::new(
        new_dim,
        phase.modulus,
        nf,
        nv,
        new_c0 as i64,
        naxes,
    )?;
    Ok((reduced, removed))
}

fn c64_exp_i(theta: f64) -> C64 {
    C64::new(theta.cos(), theta.sin())
}

fn geometric_phase_factor(len: u64, slope_num: i64, modulus: u64) -> (C64, f64) {
    if len == 0 {
        return (C64::zero(), 0.0);
    }
    let m = modulus as f64;
    let mut sn = slope_num as i128 % modulus as i128;
    if sn < 0 { sn += modulus as i128; }
    let theta = 2.0 * std::f64::consts::PI * (sn as f64) / m;
    let half = 0.5 * theta;
    let s_half = half.sin();
    let (val, err) = if s_half.abs() < 1e-14 || len == 1 {
        (C64::new(len as f64, 0.0), 64.0 * f64::EPSILON * (len as f64))
    } else {
        let r = c64_exp_i(theta);
        let rn = c64_exp_i(theta * (len as f64));
        let one = C64::new(1.0, 0.0);
        let num = one.add(C64::new(-rn.re, -rn.im));
        let den = one.add(C64::new(-r.re, -r.im));
        let den_abs = (den.re * den.re + den.im * den.im).sqrt();
        let mut v = num.mul(C64::new(den.re / den_abs.powi(2), -den.im / den_abs.powi(2)));
        let vabs = (v.re * v.re + v.im * v.im).sqrt();
        // Conservative f64/trigonometric error allowance for the closed form.
        let e = 128.0 * f64::EPSILON * (len as f64) * (vabs + 1.0) / den_abs.max(1.0);
        (v, e)
    };
    val.abs();
    (val, err)
}

/// Evaluate a phase sum after analytically contracting all linear-only axes.
/// Returns `(re, im, certified_error_bound)`.
pub fn evaluate_phase_sum_contracted<F>(
    phase: &QuadraticPhase,
    mut phase_eval: F,
) -> Result<(f64, f64, f64), String>
where
    F: FnMut(&QuadraticPhase) -> Result<(f64, f64, f64), String>,
{
    let (reduced, removed) = contract_linear_phase_axes(phase)?;
    let (sr, si, se) = if reduced.dim == 0 {
        let m = reduced.modulus as i128;
        let mut c = reduced.c0 as i128 % m;
        if c < 0 { c += m; }
        let ang = 2.0 * std::f64::consts::PI * (c as f64) / (reduced.modulus as f64);
        (ang.cos(), ang.sin(), 0.0)
    } else {
        phase_eval(&reduced)?
    };
    let s_mag = (sr * sr + si * si).sqrt() + se;
    let mut fac = C64::new(1.0, 0.0);
    let mut efac = 0.0f64;
    for (len, slope) in removed {
        let (g, eg) = geometric_phase_factor(len, slope, phase.modulus);
        let f_abs = (fac.re * fac.re + fac.im * fac.im).sqrt();
        let g_abs = (g.re * g.re + g.im * g.im).sqrt();
        efac = f_abs * eg + g_abs * efac + eg * efac;
        fac = fac.mul(g);
    }
    let val = fac.mul(C64::new(sr, si));
    let fac_abs = (fac.re * fac.re + fac.im * fac.im).sqrt();
    let err = fac_abs * se + s_mag * efac + se * efac;
    Ok((val.re, val.im, err))
}

/// Scalar box reconstruction with a certified per-frequency complex error
/// bound.  Each Fourier phase evaluator returns `(re, im, err)` with
/// `|exact - (re+im i)| <= err`.  The routine propagates these bounds and a
/// conservative floating-point Fourier-table bound into the final modular
/// rounding; it fails if the reconstructed integer is ambiguous.
pub fn scalar_box_sum_mod_ell_certified<F>(
    term: &PackedTerm,
    ell: u64,
    generator: u64,
    bases: &[u64],
    max_volume: u128,
    mut phase_eval: F,
) -> Result<(u64, f64), String>
where
    F: FnMut(&QuadraticPhase) -> Result<(f64, f64, f64), String>,
{
    if ell < 3 || ell % 2 == 0 { return Err("ell must be odd prime".into()); }
    let forms = unit_forms(term);
    if forms.len() != bases.len() { return Err("base count mismatch".into()); }
    let mprime = ell - 1;
    let volume: u128 = term.axes.iter().map(|a| a.len as u128).product();
    if volume > max_volume { return Err(format!("box volume {volume} exceeds reference limit {max_volume}")); }
    let dlog = discrete_log_table(ell, generator);
    for &b in bases {
        if b == 0 || (dlog[b as usize] == 0 && b != 1 % ell) {
            if b == 0 { return Err("zero base".into()); }
        }
    }
    let mut w = Vec::with_capacity(mprime as usize);
    let mut cur = 1u64;
    for _ in 0..mprime {
        w.push(cur);
        cur = ((cur as u128 * generator as u128) % ell as u128) as u64;
    }
    let pi = std::f64::consts::PI;
    let eps = f64::EPSILON;
    // Conservative bound for one f64 Fourier coefficient W_u computed by
    // summing mprime terms of magnitude <= ell.
    let e_w = 8.0 * (mprime as f64) * (mprime as f64) * eps * (ell as f64) + 1e-12;
    let mut acc_re = 0.0f64;
    let mut acc_im = 0.0f64;
    let mut err_sum = 0.0f64;
    let mut non_round_abs = 0.0f64;
    // The u-independent phase expansion is built once; each frequency only
    // needs the O(dim^2) scalar recombination.
    let phase_exp = packed_term_phase_expansion(term, ell, generator, bases)?;
    for u in 0..mprime {
        let mut wu_re = 0.0f64;
        let mut wu_im = 0.0f64;
        for (j, &wj) in w.iter().enumerate() {
            let ang = -2.0 * pi * (u as f64) * (j as f64) / (mprime as f64);
            wu_re += wj as f64 * ang.cos();
            wu_im += wj as f64 * ang.sin();
        }
        let wnorm = (wu_re * wu_re + wu_im * wu_im).sqrt();
        let phase = packed_term_phase_at_u(&phase_exp, u)?;
        let (su_re, su_im, e_u) = evaluate_phase_sum_contracted(&phase, &mut phase_eval)?;
        if !(su_re.is_finite() && su_im.is_finite() && e_u.is_finite() && e_u >= 0.0) {
            return Err("invalid certified phase evaluator result".into());
        }
        let s_bound = volume as f64;
        err_sum += wnorm * e_u + s_bound * e_w + e_w * e_u;
        // Floating-point product and accumulation roundoff bound.
        let prod_mag = (wu_re * su_re - wu_im * su_im).abs()
            + (wu_re * su_im + wu_im * su_re).abs();
        non_round_abs += prod_mag;
        acc_re += wu_re * su_re - wu_im * su_im;
        acc_im += wu_re * su_im + wu_im * su_re;
    }
    let round_err = 16.0 * (mprime as f64) * eps * (non_round_abs + 1.0);
    let total_err = err_sum / (mprime as f64) + round_err / (mprime as f64);
    let avg_re = acc_re / (mprime as f64);
    let _ = acc_im;
    let rounded = avg_re.round();
    if !rounded.is_finite() { return Err("non-finite Fourier reconstruction".into()); }
    if total_err >= 0.5 {
        return Err(format!("ambiguous certified scalar-box rounding: err {total_err}"));
    }
    let z_mod = (rounded as i128).rem_euclid(ell as i128) as u64;
    let mut prod_bases = 1u64;
    for &b in bases {
        prod_bases = ((prod_bases as u128 * b as u128) % ell as u128) as u64;
    }
    let inv_prod = mod_pow(prod_bases, -1, ell);
    Ok((((z_mod as u128 * inv_prod as u128) % ell as u128) as u64, total_err))
}

/// Scalar box reconstruction wired to the Section 7 all-plan evaluator.
pub fn scalar_box_sum_mod_ell_section7(
    term: &PackedTerm,
    ell: u64,
    generator: u64,
    bases: &[u64],
    max_volume: u128,
    cfg: &Section7BoxConfig,
) -> Result<u64, String> {
    scalar_box_sum_mod_ell_with(term, ell, generator, bases, max_volume, |phase| {
        let (v, _cells) = evaluate_phase_box_section7(phase, cfg)?;
        Ok((v.re, v.im))
    })
}

/// Reconstruct a scalar box sum across several auxiliary primes via centered
/// CRT.  Each tuple supplies `(ell, generator, bases)` for that prime.
pub fn scalar_box_sum_crt(
    term: &PackedTerm,
    prime_data: &[(u64, u64, Vec<u64>)],
    max_volume: u128,
    analytic: bool,
) -> Result<num_bigint::BigInt, String> {
    if prime_data.is_empty() { return Err("no auxiliary primes".into()); }
    let mut primes = Vec::with_capacity(prime_data.len());
    let mut residues = Vec::with_capacity(prime_data.len());
    for (ell, gen, bases) in prime_data {
        let r = if analytic {
            scalar_box_sum_mod_ell_analytic(term, *ell, *gen, bases, max_volume)?
        } else {
            scalar_box_sum_mod_ell(term, *ell, *gen, bases, max_volume)?
        };
        primes.push(*ell);
        residues.push(r);
    }
    crt_centered(&primes, &residues)
}

/// Reconstruct a scalar box sum across several auxiliary primes via centered
/// CRT, using the exact factorized evaluator (connected-component decomposition
/// of the coupling graph, with closed-form geometric-series handling of
/// linear-only axes) instead of the f64 Fourier reconstruction.
///
/// This is the correct and fast evaluator for real-scale boxes (volume
/// ~1.3e16).  The Fourier reconstruction accumulates `sum_u wu * S(u)` in f64;
/// the u=0 frequency alone contributes `wu(0) * S(0) = (sum_j g^j mod ell) *
/// volume ~ 5050 * 1.3e16 ~ 6.6e19`, far beyond f64's ~15-significant-digit
/// mantissa, so the low bits that determine the residue mod ell are lost and
/// the reconstruction can be off by one (measured on the first real N=1 term at
/// ell=101: Fourier/peel returned 69, exact factorized returned 68).  The
/// factorized path is exact integer arithmetic modulo ell throughout.
///
/// The `generator` in each prime tuple is unused here (the factorized path needs
/// no discrete-log table); it is accepted for signature parity with
/// [`scalar_box_sum_crt`] so the two are drop-in interchangeable.
pub fn scalar_box_sum_crt_factorized(
    term: &PackedTerm,
    prime_data: &[(u64, u64, Vec<u64>)],
) -> Result<num_bigint::BigInt, String> {
    if prime_data.is_empty() { return Err("no auxiliary primes".into()); }
    let mut primes = Vec::with_capacity(prime_data.len());
    let mut residues = Vec::with_capacity(prime_data.len());
    for (ell, _gen, bases) in prime_data {
        let r = factorized_packed_box_sum_mod_ell(term, bases, *ell)?;
        primes.push(*ell);
        residues.push(r);
    }
    crt_centered(&primes, &residues)
}

/// Compute a packed-term auxiliary-prime CRT field element where each
/// `ScalarSelector` prime node is obtained through Section 6.4 scalar-box
/// Fourier reconstruction with the supplied phase-sum evaluator.
pub fn packed_box_power_sum_f2m_crt_fourier<F>(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases_in_field: &[F2mElement],
    primes: &[u64],
    generators: &[u64],
    max_volume: u128,
    phase_eval: F,
) -> Result<F2mElement, String>
where
    F: FnMut(&QuadraticPhase) -> Result<(f64, f64), String>,
{
    packed_box_power_sum_f2m_crt_fourier_inner(
        ctx, term, bases_in_field, None, primes, generators, max_volume, phase_eval,
    )
}

/// Inverse-slot form of `packed_box_power_sum_f2m_crt_fourier`.
pub fn packed_box_power_sum_f2m_crt_fourier_with_inverse<F>(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases_in_field: &[F2mElement],
    inverse_bases: &[F2mElement],
    primes: &[u64],
    generators: &[u64],
    max_volume: u128,
    phase_eval: F,
) -> Result<F2mElement, String>
where
    F: FnMut(&QuadraticPhase) -> Result<(f64, f64), String>,
{
    packed_box_power_sum_f2m_crt_fourier_inner(
        ctx, term, bases_in_field, Some(inverse_bases), primes, generators, max_volume, phase_eval,
    )
}

fn packed_box_power_sum_f2m_crt_fourier_inner<F>(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases_in_field: &[F2mElement],
    inverse_bases: Option<&[F2mElement]>,
    primes: &[u64],
    generators: &[u64],
    max_volume: u128,
    mut phase_eval: F,
) -> Result<F2mElement, String>
where
    F: FnMut(&QuadraticPhase) -> Result<(f64, f64), String>,
{
    if primes.len() != generators.len() {
        return Err("prime/generator count mismatch".into());
    }
    let forms_owned: Vec<_> = packed_unit_forms(term).into_iter().cloned().collect();
    box_power_sum_f2m_crt_signed_with_node_and_inverse(
        ctx,
        bases_in_field,
        inverse_bases,
        &forms_owned,
        &term.axes,
        primes,
        |digits, shifted_rows, ell, _x, shift| {
            // If a digit base is zero, Fourier multiplicative inversion is
            // unavailable; evaluate the already-shifted node directly.
            if digits.iter().any(|&d| d % ell == 0) {
                return box_power_sum_mod_ell_from_exponents(digits, shifted_rows, ell);
            }
            let idx = primes.iter().position(|&p| p == ell)
                .ok_or_else(|| "prime not in generator table".to_string())?;
            let generator = generators[idx];
            let orig = scalar_box_sum_mod_ell_with(term, ell, generator, digits, max_volume, |p| {
                phase_eval(p)
            })?;
            let mut val = orig;
            if shift > 0 {
                for &d in digits {
                    val = ((val as u128 * mod_pow(d % ell, shift as i64, ell) as u128)
                        % ell as u128) as u64;
                }
            }
            let _ = shifted_rows;
            Ok(val)
        },
    )
}

/// Fast Gauss-Legendre Section 7 wiring into Fourier scalar-box prime nodes
/// and auxiliary-prime CRT, with an optional scaled rectangle cutoff.
pub fn packed_box_power_sum_f2m_crt_section7_fast_with_limit(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases_in_field: &[F2mElement],
    primes: &[u64],
    generators: &[u64],
    max_volume: u128,
    cfg: &Section7BoxConfig,
    upper_sq_limit_override: Option<u128>,
) -> Result<F2mElement, String> {
    packed_box_power_sum_f2m_crt_fourier(
        ctx, term, bases_in_field, primes, generators, max_volume,
        |phase| {
            let v = evaluate_phase_box_fast(phase, cfg, upper_sq_limit_override)?;
            Ok((v.re, v.im))
        },
    )
}

/// Inverse-slot form of `packed_box_power_sum_f2m_crt_section7_fast_with_limit`.
pub fn packed_box_power_sum_f2m_crt_section7_fast_with_limit_with_inverse(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases_in_field: &[F2mElement],
    inverse_bases: &[F2mElement],
    primes: &[u64],
    generators: &[u64],
    max_volume: u128,
    cfg: &Section7BoxConfig,
    upper_sq_limit_override: Option<u128>,
) -> Result<F2mElement, String> {
    packed_box_power_sum_f2m_crt_fourier_with_inverse(
        ctx, term, bases_in_field, inverse_bases, primes, generators, max_volume,
        |phase| {
            let v = evaluate_phase_box_fast(phase, cfg, upper_sq_limit_override)?;
            Ok((v.re, v.im))
        },
    )
}

/// Certified Gauss-Legendre Section 7 wiring into Fourier scalar-box prime
/// nodes and auxiliary-prime CRT, with optional rectangle cutoff and
/// certified quadrature tolerance.
pub fn packed_box_power_sum_f2m_crt_section7_certified_with_limit(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases_in_field: &[F2mElement],
    primes: &[u64],
    generators: &[u64],
    max_volume: u128,
    cfg: &Section7BoxConfig,
    upper_sq_limit_override: Option<u128>,
    tolerance: f64,
) -> Result<F2mElement, String> {
    packed_box_power_sum_f2m_crt_fourier(
        ctx, term, bases_in_field, primes, generators, max_volume,
        |phase| {
            let v = evaluate_phase_box_certified(phase, cfg, upper_sq_limit_override, tolerance)?;
            Ok((v.re, v.im))
        },
    )
}

/// Inverse-slot form of `packed_box_power_sum_f2m_crt_section7_certified_with_limit`.
pub fn packed_box_power_sum_f2m_crt_section7_certified_with_limit_with_inverse(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases_in_field: &[F2mElement],
    inverse_bases: &[F2mElement],
    primes: &[u64],
    generators: &[u64],
    max_volume: u128,
    cfg: &Section7BoxConfig,
    upper_sq_limit_override: Option<u128>,
    tolerance: f64,
) -> Result<F2mElement, String> {
    packed_box_power_sum_f2m_crt_fourier_with_inverse(
        ctx, term, bases_in_field, inverse_bases, primes, generators, max_volume,
        |phase| {
            let v = evaluate_phase_box_certified(phase, cfg, upper_sq_limit_override, tolerance)?;
            Ok((v.re, v.im))
        },
    )
}

/// Certified Gauss-Legendre Section 7 wiring with certified Fourier
/// scalar-box rounding: every prime node is reconstructed with an explicit
/// error bound and rejected if the modular rounding is ambiguous.
pub fn packed_box_power_sum_f2m_crt_section7_checked_with_limit(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases_in_field: &[F2mElement],
    primes: &[u64],
    generators: &[u64],
    max_volume: u128,
    cfg: &Section7BoxConfig,
    upper_sq_limit_override: Option<u128>,
    tolerance: f64,
) -> Result<F2mElement, String> {
    packed_box_power_sum_f2m_crt_section7_checked_with_limit_inner(
        ctx, term, bases_in_field, None, primes, generators,
        max_volume, cfg, upper_sq_limit_override, tolerance,
    )
}

/// Inverse-slot form of `packed_box_power_sum_f2m_crt_section7_checked_with_limit`.
pub fn packed_box_power_sum_f2m_crt_section7_checked_with_limit_with_inverse(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases_in_field: &[F2mElement],
    inverse_bases: &[F2mElement],
    primes: &[u64],
    generators: &[u64],
    max_volume: u128,
    cfg: &Section7BoxConfig,
    upper_sq_limit_override: Option<u128>,
    tolerance: f64,
) -> Result<F2mElement, String> {
    packed_box_power_sum_f2m_crt_section7_checked_with_limit_inner(
        ctx, term, bases_in_field, Some(inverse_bases), primes, generators,
        max_volume, cfg, upper_sq_limit_override, tolerance,
    )
}

fn packed_box_power_sum_f2m_crt_section7_checked_with_limit_inner(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases_in_field: &[F2mElement],
    inverse_bases: Option<&[F2mElement]>,
    primes: &[u64],
    generators: &[u64],
    max_volume: u128,
    cfg: &Section7BoxConfig,
    upper_sq_limit_override: Option<u128>,
    tolerance: f64,
) -> Result<F2mElement, String> {
    let forms_owned: Vec<_> = packed_unit_forms(term).into_iter().cloned().collect();
    if primes.len() != generators.len() {
        return Err("prime/generator count mismatch".into());
    }
    box_power_sum_f2m_crt_signed_with_node_and_inverse(
        ctx,
        bases_in_field,
        inverse_bases,
        &forms_owned,
        &term.axes,
        primes,
        |digits, shifted_rows, ell, _x, shift| {
            if digits.iter().any(|&d| d % ell == 0) {
                return box_power_sum_mod_ell_from_exponents(digits, shifted_rows, ell);
            }
            let idx = primes.iter().position(|&p| p == ell)
                .ok_or_else(|| "prime not in generator table".to_string())?;
            let generator = generators[idx];
            let (orig, _bound) = scalar_box_sum_mod_ell_certified(
                term, ell, generator, digits, max_volume,
                |phase| {
                    let (v, b) = evaluate_phase_box_certified_with_bound(
                        phase, cfg, upper_sq_limit_override, tolerance,
                    )?;
                    Ok((v.re, v.im, b))
                },
            )?;
            let mut val = orig;
            if shift > 0 {
                for &d in digits {
                    val = ((val as u128 * mod_pow(d % ell, shift as i64, ell) as u128)
                        % ell as u128) as u64;
                }
            }
            Ok(val)
        },
    )
}

/// Factorized Section 6.4 -> connected-component scalar-box -> auxiliary-prime
/// CRT reconstruction.  This is the exact analogue of
/// `packed_box_power_sum_f2m_crt_section7_checked_with_limit_inner`, but each
/// auxiliary-prime node is evaluated by `factorized_packed_box_sum_mod_ell`
/// (exact integer arithmetic over the coupling-graph components: linear-only
/// axes by closed-form geometric series, coupled components by enumeration)
/// instead of the Fourier/peel reconstruction.  The Fourier path accumulates
/// `sum_u wu*S(u)` in `f64`, and the `u = 0` frequency of a real-scale box
/// contributes `~5050 * 1.3e16 ~ 6.6e19`, beyond `f64`'s ~15-digit mantissa,
/// so it loses the low bits that determine the residue mod `ell` (the
/// three-way cross-check on the first real `N = 1` term gave factorized = 68,
/// independent-exact = 68, peel-Fourier = 69).  The factorized path is exact,
/// ~46x faster, and complete on every real `N = 1` term (all B-scale Gb axes
/// are linear-only single-axis components; the largest coupled component has
/// volume 4), so it is the production box-sum evaluator for real-scale boxes.
fn packed_box_power_sum_f2m_crt_factorized_inner(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases_in_field: &[F2mElement],
    inverse_bases: Option<&[F2mElement]>,
    primes: &[u64],
) -> Result<F2mElement, String> {
    let forms_owned: Vec<_> = packed_unit_forms(term).into_iter().cloned().collect();
    box_power_sum_f2m_crt_signed_with_node_and_inverse(
        ctx,
        bases_in_field,
        inverse_bases,
        &forms_owned,
        &term.axes,
        primes,
        |digits, shifted_rows, ell, _x, shift| {
            if digits.iter().any(|&d| d % ell == 0) {
                return box_power_sum_mod_ell_from_exponents(digits, shifted_rows, ell);
            }
            let orig = factorized_packed_box_sum_mod_ell(term, digits, ell)?;
            let mut val = orig;
            if shift > 0 {
                for &d in digits {
                    val = ((val as u128 * mod_pow(d % ell, shift as i64, ell) as u128)
                        % ell as u128) as u64;
                }
            }
            Ok(val)
        },
    )
}

/// Factorized packed-term auxiliary-prime CRT reconstruction (no `f64`).
pub fn packed_box_power_sum_f2m_crt_factorized(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases_in_field: &[F2mElement],
    primes: &[u64],
) -> Result<F2mElement, String> {
    packed_box_power_sum_f2m_crt_factorized_inner(ctx, term, bases_in_field, None, primes)
}

/// Inverse-slot form of `packed_box_power_sum_f2m_crt_factorized`.
pub fn packed_box_power_sum_f2m_crt_factorized_with_inverse(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases_in_field: &[F2mElement],
    inverse_bases: &[F2mElement],
    primes: &[u64],
) -> Result<F2mElement, String> {
    packed_box_power_sum_f2m_crt_factorized_inner(ctx, term, bases_in_field, Some(inverse_bases), primes)
}

/// Production fast Section 7 -> Fourier scalar-box -> auxiliary-prime CRT.
pub fn packed_box_power_sum_f2m_crt_section7_fast(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases_in_field: &[F2mElement],
    primes: &[u64],
    generators: &[u64],
    max_volume: u128,
    cfg: &Section7BoxConfig,
) -> Result<F2mElement, String> {
    packed_box_power_sum_f2m_crt_section7_fast_with_limit(
        ctx, term, bases_in_field, primes, generators, max_volume, cfg, None,
    )
}

/// Section 7-wired packed-term auxiliary-prime CRT reconstruction.
pub fn packed_box_power_sum_f2m_crt_section7(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases_in_field: &[F2mElement],
    primes: &[u64],
    generators: &[u64],
    max_volume: u128,
    cfg: &Section7BoxConfig,
) -> Result<F2mElement, String> {
    packed_box_power_sum_f2m_crt_fourier(
        ctx, term, bases_in_field, primes, generators, max_volume,
        |phase| {
            let (v, _) = evaluate_phase_box_section7(phase, cfg)?;
            Ok((v.re, v.im))
        },
    )
}

/// Live Section 4.6 oracle over a digit-box partition where each box is
/// mapped to a packed term, reconstructed through certified Section 7 phase
/// sums, certified Fourier scalar-box rounding, and auxiliary-prime CRT.
pub struct PackedDigitBoxPrefixOracle<'a, F> {
    pub ctx: F2Ctx<'a>,
    pub radix: u64,
    pub digits: usize,
    pub primes: Vec<u64>,
    pub generators: Vec<u64>,
    pub max_volume: u128,
    pub cfg: Section7BoxConfig,
    pub upper_sq_limit_override: Option<u128>,
    pub tolerance: f64,
    pub term_for_box: F,
}

impl<'a, F> PrefixOracle for PackedDigitBoxPrefixOracle<'a, F>
where
    F: for<'b> FnMut(
        PrefixShift,
        &'b DigitBox,
    ) -> Result<(PackedTerm, Vec<F2mElement>, Vec<F2mElement>), String>,
{
    type Weight = F2mElement;

    fn prefix(&mut self, shift: PrefixShift, n: &num_bigint::BigUint) -> F2mElement {
        let ctx = self.ctx;
        let radix = self.radix;
        let digits = self.digits;
        let primes = &self.primes;
        let generators = &self.generators;
        let max_volume = self.max_volume;
        let cfg = &self.cfg;
        let limit = self.upper_sq_limit_override;
        let tolerance = self.tolerance;
        let term_for_box = &mut self.term_for_box;
        digit_box_prefix_sum(ctx, n, radix, digits, |bx| {
            let (term, bases, inverse_bases) = term_for_box(shift, bx)?;
            packed_box_power_sum_f2m_crt_section7_checked_with_limit_with_inverse(
                ctx, &term, &bases, &inverse_bases, primes, generators,
                max_volume, cfg, limit, tolerance,
            )
        }).expect("packed digit-box prefix evaluator failed")
    }
}

/// Multi-term generalization of the packed digit-box prefix oracle: each
/// digit box maps to a vector of `(PackedTerm, branch-node bases)` pairs and
/// all resulting certified CRT values are summed in `F_{2^m}`.
pub struct PackedTermsDigitBoxPrefixOracle<'a, F> {
    pub ctx: F2Ctx<'a>,
    pub radix: u64,
    pub digits: usize,
    pub primes: Vec<u64>,
    pub generators: Vec<u64>,
    pub max_volume: u128,
    pub cfg: Section7BoxConfig,
    pub upper_sq_limit_override: Option<u128>,
    pub tolerance: f64,
    pub terms_for_box: F,
}

impl<'a, F> PrefixOracle for PackedTermsDigitBoxPrefixOracle<'a, F>
where
    F: for<'b> FnMut(
        PrefixShift,
        &'b DigitBox,
    ) -> Result<Vec<(PackedTerm, Vec<F2mElement>, Vec<F2mElement>)>, String>,
{
    type Weight = F2mElement;

    fn prefix(&mut self, shift: PrefixShift, n: &num_bigint::BigUint) -> F2mElement {
        let ctx = self.ctx;
        let radix = self.radix;
        let digits = self.digits;
        let primes = &self.primes;
        let generators = &self.generators;
        let max_volume = self.max_volume;
        let cfg = &self.cfg;
        let limit = self.upper_sq_limit_override;
        let tolerance = self.tolerance;
        let terms_for_box = &mut self.terms_for_box;
        digit_box_prefix_sum(ctx, n, radix, digits, |bx| {
            let entries = terms_for_box(shift, bx)?;
            let mut acc = ctx.zero();
            for (term, bases, inverse_bases) in entries {
                let v = packed_box_power_sum_f2m_crt_section7_checked_with_limit_with_inverse(
                    ctx, &term, &bases, &inverse_bases, primes, generators,
                    max_volume, cfg, limit, tolerance,
                )?;
                acc = ctx.add(&acc, &v);
            }
            Ok(acc)
        }).expect("multi-term packed digit-box prefix evaluator failed")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ecc2k130_l12_edges::AffineEdgeTerm;
    use crate::cryptanalysis::ecc2k130_l12_pack::{pack_edge_term, QuotientMode};
    use crate::cryptanalysis::ecc2k130_l12_qexpansion::{LtSign, LtSign::Plus};
    use crate::cryptanalysis::ecc2k130_l12_vectors::AffineVectorMap;

    #[test]
    fn scalar_box_reconstruction_matches_direct_for_small_packed_term() {
        let map = AffineVectorMap::new(
            vec![BigInt::from(0u8), BigInt::from(0u8)],
            vec![
                vec![BigInt::from(1u8), BigInt::from(0u8)],
                vec![BigInt::from(0u8), BigInt::from(1u8)],
            ],
        )
        .unwrap();
        let edge = AffineEdgeTerm {
            ordinary: vec![map.clone()],
            quotients: vec![], // keep box small for exact reference Fourier sum
            external: vec![],
        };
        let packed = pack_edge_term(2, &[2, 2], 1, 3, &edge, &[]).unwrap();
        let ell = 17u64;
        let gen = 3u64;
        let nforms = unit_forms(&packed).len();
        let bases: Vec<u64> = (0..nforms).map(|i| {
            let mut v = 1u64;
            let mut e = (i as u64 * 3 + 1) % (ell - 1);
            while e > 0 { v = ((v as u128 * gen as u128) % ell as u128) as u64; e -= 1; }
            v
        }).collect();
        let got = scalar_box_sum_mod_ell(&packed, ell, gen, &bases, 100_000).unwrap();
        let expected = direct_box_sum_mod_ell(&packed, &bases, ell).unwrap();
        assert_eq!(got, expected, "Fourier scalar reconstruction");
        let _ = LtSign::Plus;
    }

    /// The axis-peeling CRT entry point must reproduce the naive Fourier
    /// reconstruction's `z mod ell` on a packed term.  The box here is small,
    /// so the peel evaluator falls back to its direct-enumeration path; this
    /// verifies the CRT integration (peel evaluator + hoisted phase expansion +
    /// Fourier reconstruction + unbounded-volume guard).  The peel-specific
    /// path (analytic Gauss tables) is covered by the `ecc2k130_l12_gaussbox`
    /// unit tests and the real-term end-to-end measurement.
    #[test]
    fn scalar_box_sum_peeled_matches_naive_on_small_term() {
        let map = AffineVectorMap::new(
            vec![BigInt::from(0u8), BigInt::from(0u8)],
            vec![
                vec![BigInt::from(1u8), BigInt::from(0u8)],
                vec![BigInt::from(0u8), BigInt::from(1u8)],
            ],
        )
        .unwrap();
        let edge = AffineEdgeTerm {
            ordinary: vec![map.clone()],
            quotients: vec![],
            external: vec![],
        };
        let packed = pack_edge_term(2, &[2, 2], 1, 3, &edge, &[]).unwrap();
        let ell = 17u64;
        let gen = 3u64;
        let nforms = unit_forms(&packed).len();
        let bases: Vec<u64> = (0..nforms).map(|i| {
            let mut v = 1u64;
            let mut e = (i as u64 * 3 + 1) % (ell - 1);
            while e > 0 { v = ((v as u128 * gen as u128) % ell as u128) as u64; e -= 1; }
            v
        }).collect();
        let naive = scalar_box_sum_mod_ell(&packed, ell, gen, &bases, 100_000).unwrap();
        let direct = direct_box_sum_mod_ell(&packed, &bases, ell).unwrap();
        assert_eq!(naive, direct, "naive CRT reconstruction != direct");
        // Default budget: the box (volume 16) is below the peel budget, so the
        // peel evaluator uses its direct-enumeration path; this still verifies
        // the CRT integration end to end.
        let peeled = scalar_box_sum_mod_ell_peeled_default(&packed, ell, gen, &bases).unwrap();
        assert_eq!(peeled, naive, "peeled CRT reconstruction (direct path) != naive");
        // Budget 4 forces the analytic peel path: the box [2,2,4] has volume
        // 16 > 4, and peeling the length-4 axis leaves the [2,2] remainder of
        // volume 4 <= 4, so the Gauss-table path runs instead of enumeration.
        let peeled_forced = scalar_box_sum_mod_ell_peeled(&packed, ell, gen, &bases, 4).unwrap();
        assert_eq!(peeled_forced, naive, "peeled CRT reconstruction (Gauss-table path) != naive");
    }

    /// The factorized CRT entry must reproduce the naive Fourier CRT on a small
    /// term across several auxiliary primes.  Both paths compute the same box
    /// sum; the factorized path is exact integer arithmetic and is the correct
    /// evaluator for real-scale boxes where the f64 Fourier reconstruction loses
    /// precision.  This test verifies the CRT wiring (factorized per-prime
    /// evaluator + centered CRT) against the Fourier reference.
    #[test]
    fn scalar_box_sum_crt_factorized_matches_naive_on_small_term() {
        let map = AffineVectorMap::new(
            vec![BigInt::from(0u8), BigInt::from(0u8)],
            vec![
                vec![BigInt::from(1u8), BigInt::from(0u8)],
                vec![BigInt::from(0u8), BigInt::from(1u8)],
            ],
        )
        .unwrap();
        let edge = AffineEdgeTerm {
            ordinary: vec![map.clone()],
            quotients: vec![],
            external: vec![],
        };
        let packed = pack_edge_term(2, &[2, 2], 1, 3, &edge, &[]).unwrap();
        let nforms = unit_forms(&packed).len();
        // Several auxiliary primes; bases are distinct powers of a generator.
        let primes: Vec<u64> = vec![17, 19, 23, 31];
        let gens: Vec<u64> = vec![3, 2, 5, 3];
        let prime_data: Vec<(u64, u64, Vec<u64>)> = primes
            .iter()
            .zip(gens.iter())
            .map(|(&ell, &gen)| {
                let bases: Vec<u64> = (0..nforms)
                    .map(|i| {
                        let mut v = 1u64;
                        let mut e = (i as u64 * 3 + 1) % (ell - 1);
                        while e > 0 { v = ((v as u128 * gen as u128) % ell as u128) as u64; e -= 1; }
                        v
                    })
                    .collect();
                (ell, gen, bases)
            })
            .collect();
        let naive = scalar_box_sum_crt(&packed, &prime_data, 100_000, false).unwrap();
        let fact = scalar_box_sum_crt_factorized(&packed, &prime_data).unwrap();
        assert_eq!(naive, fact, "factorized CRT != naive Fourier CRT");
    }

    /// The factorized `F_{2^m}` CRT reconstruction must equal the certified
    /// Section 7 CRT reconstruction on the same packed term, bases and
    /// auxiliary primes, and both must equal an independent closed-form
    /// evaluation.  The box is a single axis of length 3 with the unit form
    /// `f(x) = x`, so the box sum is the geometric series `1 + b + b^2` in
    /// `F_{2^m}`.  This pins the factorized node wiring (exact integer
    /// arithmetic via `factorized_packed_box_sum_mod_ell`) against the
    /// Fourier/peel reference at the field level, complementing the integer-
    /// level `scalar_box_sum_crt_factorized_matches_naive_on_small_term`.
    #[test]
    fn packed_box_power_sum_f2m_crt_factorized_matches_section7_and_closed_form() {
        use crate::cryptanalysis::ecc2k130_l12_exponents::RationalQuadratic;
        use crate::cryptanalysis::ecc2k130_l12_pack::PackedAxis;
        use crate::binary_ecc::f2m::IrreduciblePoly;
        use num_bigint::BigInt;
        use num_rational::BigRational;

        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let cfg = Section7BoxConfig {
            precision: 1,
            taylor_order: 1,
            pi_ratio_override: None,
            retention_bound_override: None,
        };
        // Single axis, length 3, low 0.  Unit form f(x) = x (linear[0] = 1);
        // g_exp and lambda_exp are zero forms, so their bases are irrelevant
        // (exponent always 0) but must be nonzero for the factorized path.
        let mut t_exp = RationalQuadratic::constant(1, BigRational::zero());
        t_exp.linear[0] = BigRational::from_integer(BigInt::from(1u8));
        let zero = RationalQuadratic::zero(1);
        let term = PackedTerm {
            axes: vec![PackedAxis { low: 0, len: 3 }],
            t_exp,
            g_exp: zero.clone(),
            u_exp: vec![],
            theta_exp: vec![],
            theta_pair_exp: vec![],
            lambda_exp: zero,
            external_exp: vec![],
        };
        // Three unit forms (t_exp, g_exp, lambda_exp); bases match.
        let b0 = F2mElement::from_bit_positions(&[1, 2], 8);
        let bases = vec![b0.clone(), ctx.one(), ctx.one()];
        let primes = vec![101u64];
        let generators = vec![2u64];

        // Independent closed form: sum_{d=0}^{2} b0^d = 1 + b0 + b0^2.
        let b0_sq = ctx.mul(&b0, &b0);
        let closed = ctx.add(&ctx.one(), &ctx.add(&b0, &b0_sq));

        let fact = super::packed_box_power_sum_f2m_crt_factorized(
            ctx, &term, &bases, &primes,
        ).unwrap();
        let section7 = super::packed_box_power_sum_f2m_crt_section7_checked_with_limit(
            ctx, &term, &bases, &primes, &generators, 100, &cfg, Some(2), 1e-4,
        ).unwrap();
        // The direct F_{2^m} connected-component evaluator (no auxiliary-prime
        // CRT) must agree too: it is the node-table-free production evaluator
        // for real-scale boxes, where the CRT path would need ~ell-1 node
        // evaluations per term.
        let field_level =
            crate::cryptanalysis::ecc2k130_l12_boxfactor::factorized_packed_box_sum_f2m(
                ctx, &term, &bases,
            ).unwrap();
        assert_eq!(fact, closed, "factorized CRT != closed-form geometric sum");
        assert_eq!(section7, closed, "section7 CRT != closed-form geometric sum");
        assert_eq!(field_level, closed, "field-level factorized != closed-form geometric sum");
        assert_eq!(fact, section7, "factorized CRT != section7 CRT");
        assert_eq!(fact, field_level, "factorized CRT != field-level factorized");
    }

    #[test]
    fn analytic_smoothed_phase_sum_matches_direct_scalar_box() {
        let map = AffineVectorMap::new(
            vec![BigInt::from(0u8), BigInt::from(0u8)],
            vec![
                vec![BigInt::from(1u8), BigInt::from(0u8)],
                vec![BigInt::from(0u8), BigInt::from(1u8)],
            ],
        )
        .unwrap();
        let edge = AffineEdgeTerm { ordinary: vec![map.clone()], quotients: vec![], external: vec![] };
        let packed = pack_edge_term(2, &[2, 2], 1, 3, &edge, &[]).unwrap();
        let ell = 17u64;
        let gen = 3u64;
        let nforms = unit_forms(&packed).len();
        let bases: Vec<u64> = (0..nforms).map(|i| {
            let mut v = 1u64;
            let mut e = (i as u64 * 3 + 1) % (ell - 1);
            while e > 0 { v = ((v as u128 * gen as u128) % ell as u128) as u64; e -= 1; }
            v
        }).collect();
        let got = scalar_box_sum_mod_ell_analytic(&packed, ell, gen, &bases, 100_000).unwrap();
        let expected = direct_box_sum_mod_ell(&packed, &bases, ell).unwrap();
        assert_eq!(got, expected, "analytic scalar reconstruction");
    }

    #[test]
    fn scalar_box_generic_evaluator_callback_matches_direct() {
        let map = AffineVectorMap::new(
            vec![BigInt::from(0u8), BigInt::from(0u8)],
            vec![
                vec![BigInt::from(1u8), BigInt::from(0u8)],
                vec![BigInt::from(0u8), BigInt::from(1u8)],
            ],
        ).unwrap();
        let edge = AffineEdgeTerm { ordinary: vec![map], quotients: vec![], external: vec![] };
        let packed = pack_edge_term(2, &[2, 2], 1, 3, &edge, &[]).unwrap();
        let ell = 17u64;
        let gen = 3u64;
        let nforms = unit_forms(&packed).len();
        let bases: Vec<u64> = (0..nforms).map(|i| {
            let mut v = 1u64;
            let mut e = (i as u64 * 3 + 1) % (ell - 1);
            while e > 0 { v = ((v as u128 * gen as u128) % ell as u128) as u64; e -= 1; }
            v
        }).collect();
        let got = scalar_box_sum_mod_ell_with(&packed, ell, gen, &bases, 100_000, |phase| {
            Ok(phase.naive_sum())
        }).unwrap();
        let expected = direct_box_sum_mod_ell(&packed, &bases, ell).unwrap();
        assert_eq!(got, expected);
        let _ = std::marker::PhantomData::<fn(&Section7BoxConfig)>;
    }

    #[test]
    fn fourier_prime_nodes_feed_aux_prime_crt_f2m_lift() {
        use crate::cryptanalysis::ecc2k130_l12_exponents::RationalQuadratic;
        use crate::cryptanalysis::ecc2k130_l12_pack::{PackedAxis, PackedTerm};
        use crate::cryptanalysis::ecc2k130_l12_scalar_crt::box_power_sum_f2m_direct_signed;
        use crate::binary_ecc::f2m::IrreduciblePoly;
        use num_rational::BigRational;
        use num_traits::One;

        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        // One digit variable z in {0,1}; nontrivial linear exponent form z.
        let mut f = RationalQuadratic::constant(1, BigRational::zero());
        f.linear[0] = BigRational::one();
        let zero_form = RationalQuadratic::zero(1);
        let term = PackedTerm {
            axes: vec![PackedAxis { low: 0, len: 2 }],
            t_exp: f,
            g_exp: zero_form.clone(),
            u_exp: vec![],
            theta_exp: vec![],
            theta_pair_exp: vec![],
            lambda_exp: zero_form,
            external_exp: vec![],
        };
        let forms: Vec<RationalQuadratic> = super::packed_unit_forms(&term).into_iter().cloned().collect();
        let bases = vec![
            F2mElement::from_bit_positions(&[1, 2], 8),
            F2mElement::from_bit_positions(&[0, 3], 8),
            F2mElement::from_bit_positions(&[2, 5], 8),
        ];
        let primes = vec![11u64, 13, 17, 19, 23, 29];
        let mut generators = Vec::new();
        for &ell in &primes {
            let mut g = 2u64;
            loop {
                let mut cur = 1u64;
                let mut order = 0u64;
                loop {
                    cur = ((cur as u128 * g as u128) % ell as u128) as u64;
                    order += 1;
                    if cur == 1 { break; }
                }
                if order == ell - 1 { generators.push(g); break; }
                g += 1;
            }
        }
        let direct = box_power_sum_f2m_direct_signed(ctx, &bases, &forms, &term.axes).unwrap();
        let recovered = packed_box_power_sum_f2m_crt_fourier(
            ctx, &term, &bases, &primes, &generators, 100,
            |phase| Ok(phase.naive_sum()),
        ).unwrap();
        assert_eq!(recovered, direct);
    }

    #[test]
    fn ecc2k130_field_fourier_prime_nodes_feed_crt_lift() {
        use crate::cryptanalysis::ecc2k130_l12_exponents::RationalQuadratic;
        use crate::cryptanalysis::ecc2k130_l12_pack::{PackedAxis, PackedTerm};
        use crate::cryptanalysis::ecc2k130_l12_scalar_crt::box_power_sum_f2m_direct_signed;
        use crate::binary_ecc::f2m::IrreduciblePoly;
        use num_rational::BigRational;
        use num_traits::One;

        let irr = IrreduciblePoly { degree: 131, low_terms: vec![0, 1, 2, 13] };
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let mut f = RationalQuadratic::constant(1, BigRational::zero());
        f.linear[0] = BigRational::one();
        let zero_form = RationalQuadratic::zero(1);
        let term = PackedTerm {
            axes: vec![PackedAxis { low: 0, len: 2 }],
            t_exp: f,
            g_exp: zero_form.clone(),
            u_exp: vec![],
            theta_exp: vec![],
            theta_pair_exp: vec![],
            lambda_exp: zero_form,
            external_exp: vec![],
        };
        let forms: Vec<RationalQuadratic> = super::packed_unit_forms(&term).into_iter().cloned().collect();
        let bases = vec![
            F2mElement::from_bit_positions(&[0, 7, 64, 130], 131),
            F2mElement::from_bit_positions(&[1, 33, 99], 131),
            F2mElement::from_bit_positions(&[5, 67, 128], 131),
        ];
        // Degree bound = 1*131 = 131, so ell-1=138 suffices.  The recovered
        // coefficients are 0/1, hence one prime reconstructs them exactly.
        let primes = vec![139u64];
        let mut g = 2u64;
        let generator;
        loop {
            let mut cur = 1u64;
            let mut order = 0u64;
            loop {
                cur = ((cur as u128 * g as u128) % 139u128) as u64;
                order += 1;
                if cur == 1 { break; }
            }
            if order == 138 { generator = g; break; }
            g += 1;
        }
        let direct = box_power_sum_f2m_direct_signed(ctx, &bases, &forms, &term.axes).unwrap();
        let recovered = packed_box_power_sum_f2m_crt_fourier(
            ctx, &term, &bases, &primes, &[generator], 100,
            |phase| Ok(phase.naive_sum()),
        ).unwrap();
        assert_eq!(recovered, direct);
    }

    #[test]
    fn fast_section7_wrapper_connects_to_fourier_crt_path() {
        use crate::cryptanalysis::ecc2k130_l12_exponents::RationalQuadratic;
        use crate::cryptanalysis::ecc2k130_l12_pack::{PackedAxis, PackedTerm};
        use crate::cryptanalysis::ecc2k130_l12_section7_bridge::Section7BoxConfig;
        use crate::binary_ecc::f2m::IrreduciblePoly;
        use num_rational::BigRational;
        use num_bigint::BigInt;

        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let mut f = RationalQuadratic::constant(1, BigRational::zero());
        f.linear[0] = BigRational::from_integer(BigInt::from(1u8));
        let zero_form = RationalQuadratic::zero(1);
        let term = PackedTerm {
            axes: vec![PackedAxis { low: 0, len: 2 }],
            t_exp: f,
            g_exp: zero_form.clone(),
            u_exp: vec![],
            theta_exp: vec![],
            theta_pair_exp: vec![],
            lambda_exp: zero_form,
            external_exp: vec![],
        };
        let bases = vec![
            F2mElement::from_bit_positions(&[1, 2], 8),
            F2mElement::from_bit_positions(&[0, 3], 8),
            F2mElement::from_bit_positions(&[2, 5], 8),
        ];
        let primes = vec![11u64, 13];
        let generators = {
            vec![2u64, 2u64]
        };
        let cfg = Section7BoxConfig {
            precision: 1,
            taylor_order: 1,
            pi_ratio_override: Some(BigRational::new(
                num_bigint::BigInt::from(314159u64),
                num_bigint::BigInt::from(100000u64),
            )),
            retention_bound_override: Some(BigRational::new(
                num_bigint::BigInt::from(1u8),
                num_bigint::BigInt::from(1u8),
            )),
        };
        let got = super::packed_box_power_sum_f2m_crt_section7_fast_with_limit(
            ctx, &term, &bases, &primes, &generators, 100, &cfg, Some(2),
        ).unwrap();
        let expected = super::packed_box_power_sum_f2m_crt_fourier(
            ctx, &term, &bases, &primes, &generators, 100,
            |phase| {
                let v = crate::cryptanalysis::ecc2k130_l12_section7_bridge::evaluate_phase_box_fast(
                    phase, &cfg, Some(2),
                )?;
                Ok((v.re, v.im))
            },
        ).unwrap();
        assert_eq!(got, expected);
    }

    #[test]
    fn checked_section7_inverse_slots_match_crt_reference() {
        use crate::cryptanalysis::ecc2k130_l12_exponents::RationalQuadratic;
        use crate::cryptanalysis::ecc2k130_l12_pack::{PackedAxis, PackedTerm};
        use crate::cryptanalysis::ecc2k130_l12_scalar_crt::packed_box_power_sum_f2m_crt_with_inverse;
        use crate::cryptanalysis::ecc2k130_l12_section7_bridge::Section7BoxConfig;
        use crate::binary_ecc::f2m::IrreduciblePoly;
        use num_bigint::BigInt;
        use num_rational::BigRational;
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let zero = RationalQuadratic::constant(1, BigRational::zero());
        let mut uexp = RationalQuadratic::constant(
            1, BigRational::from_integer(BigInt::from(-1i8)),
        );
        uexp.linear[0] = BigRational::from_integer(BigInt::from(1u8));
        let term = PackedTerm {
            axes: vec![PackedAxis { low: 0, len: 2 }],
            t_exp: zero.clone(),
            g_exp: zero.clone(),
            u_exp: vec![uexp],
            theta_exp: vec![],
            theta_pair_exp: vec![],
            lambda_exp: zero,
            external_exp: vec![],
        };
        let bases = vec![
            F2mElement::from_bit_positions(&[0, 1], 8),
            F2mElement::from_bit_positions(&[1, 3], 8),
            F2mElement::from_bit_positions(&[2, 4], 8),
            F2mElement::from_bit_positions(&[3, 5], 8),
        ];
        let inverse_bases = vec![
            F2mElement::from_bit_positions(&[0, 2], 8),
            F2mElement::from_bit_positions(&[1, 4], 8),
            F2mElement::from_bit_positions(&[2, 5], 8),
            F2mElement::from_bit_positions(&[0, 6], 8),
        ];
        let primes = vec![101u64, 103];
        let generators = vec![2u64, 5];
        let cfg = Section7BoxConfig {
            precision: 1,
            taylor_order: 1,
            pi_ratio_override: Some(BigRational::new(
                BigInt::from(314159u64),
                BigInt::from(100000u64),
            )),
            retention_bound_override: Some(BigRational::from_integer(BigInt::from(1u8))),
        };
        let checked = super::packed_box_power_sum_f2m_crt_section7_checked_with_limit_with_inverse(
            ctx, &term, &bases, &inverse_bases, &primes, &generators,
            100, &cfg, Some(2), 1e-6,
        ).unwrap();
        let expected = packed_box_power_sum_f2m_crt_with_inverse(
            ctx, &term, &bases, &inverse_bases, &primes,
        ).unwrap();
        assert_eq!(checked, expected);
        let legacy = super::packed_box_power_sum_f2m_crt_section7_checked_with_limit(
            ctx, &term, &bases, &primes, &generators,
            100, &cfg, Some(2), 1e-6,
        ).unwrap();
        assert_ne!(checked, legacy);
    }

    #[test]
    fn certified_scalar_box_rounding_bound_matches_direct() {
        let map = AffineVectorMap::new(
            vec![BigInt::from(0u8), BigInt::from(0u8)],
            vec![
                vec![BigInt::from(1u8), BigInt::from(0u8)],
                vec![BigInt::from(0u8), BigInt::from(1u8)],
            ],
        ).unwrap();
        let edge = AffineEdgeTerm { ordinary: vec![map], quotients: vec![], external: vec![] };
        let packed = pack_edge_term(2, &[2, 2], 1, 3, &edge, &[]).unwrap();
        let ell = 17u64;
        let gen = 3u64;
        let nforms = unit_forms(&packed).len();
        let bases: Vec<u64> = (0..nforms).map(|i| {
            let mut v = 1u64;
            let mut e = (i as u64 * 3 + 1) % (ell - 1);
            while e > 0 { v = ((v as u128 * gen as u128) % ell as u128) as u64; e -= 1; }
            v
        }).collect();
        let (got, bound) = scalar_box_sum_mod_ell_certified(
            &packed, ell, gen, &bases, 100_000,
            |phase| {
                let (r, i) = phase.naive_sum();
                Ok((r, i, 1e-9))
            },
        ).unwrap();
        let expected = direct_box_sum_mod_ell(&packed, &bases, ell).unwrap();
        assert_eq!(got, expected);
        assert!(bound >= 0.0 && bound < 0.5, "bound {bound}");
        let ambiguous = scalar_box_sum_mod_ell_certified(
            &packed, ell, gen, &bases, 100_000,
            |phase| {
                let (r, i) = phase.naive_sum();
                Ok((r, i, 1.0))
            },
        );
        assert!(ambiguous.is_err());
    }

    #[test]
    fn packed_digit_box_prefix_oracle_wires_certified_section7_box_terms() {
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_exponents::RationalQuadratic;
        use crate::cryptanalysis::ecc2k130_l12_pack::PackedAxis;
        use crate::binary_ecc::f2m::IrreduciblePoly;
        use num_bigint::{BigInt, BigUint};
        use num_rational::BigRational;

        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let cfg = Section7BoxConfig {
            precision: 1,
            taylor_order: 1,
            pi_ratio_override: Some(BigRational::new(
                BigInt::from(314159u64), BigInt::from(100000u64),
            )),
            retention_bound_override: Some(BigRational::from_integer(BigInt::from(1u8))),
        };
        let primes = vec![11u64];
        let generators = vec![2u64];
        let bases = vec![
            F2mElement::from_bit_positions(&[1, 2], 8),
            F2mElement::from_bit_positions(&[0, 3], 8),
            F2mElement::from_bit_positions(&[2, 5], 8),
        ];
        let bases_for_cb = bases.clone();
        let mut oracle = PackedDigitBoxPrefixOracle {
            ctx,
            radix: 3,
            digits: 1,
            primes: primes.clone(),
            generators: generators.clone(),
            max_volume: 100,
            cfg: cfg.clone(),
            upper_sq_limit_override: Some(2),
            tolerance: 1e-4,
            term_for_box: move |_shift, bx: &DigitBox| {
                let mut f = RationalQuadratic::constant(bx.axes.len(), BigRational::zero());
                f.linear[0] = BigRational::from_integer(BigInt::from(1u8));
                let zero = RationalQuadratic::zero(bx.axes.len());
                let term = PackedTerm {
                    axes: bx.axes.iter().map(|&len| PackedAxis { low: 0, len }).collect(),
                    t_exp: f,
                    g_exp: zero.clone(),
                    u_exp: vec![],
                    theta_exp: vec![],
                    theta_pair_exp: vec![],
                    lambda_exp: zero,
                    external_exp: vec![],
                };
                Ok((term, bases_for_cb.clone(), bases_for_cb.clone()))
            },
        };
        let got = oracle.prefix(PrefixShift::Zero, &BigUint::from(1u8));
        // Independent recomputation for the single digit box of N=1.
        let boxes = partition_digit_boxes(&BigUint::from(1u8), 3, 1).unwrap();
        assert_eq!(boxes.len(), 1);
        let mut f = RationalQuadratic::constant(boxes[0].axes.len(), BigRational::zero());
        f.linear[0] = BigRational::from_integer(BigInt::from(1u8));
        let zero = RationalQuadratic::zero(boxes[0].axes.len());
        let term = PackedTerm {
            axes: boxes[0].axes.iter().map(|&len| PackedAxis { low: 0, len }).collect(),
            t_exp: f,
            g_exp: zero.clone(),
            u_exp: vec![],
            theta_exp: vec![],
            theta_pair_exp: vec![],
            lambda_exp: zero,
            external_exp: vec![],
        };
        let expected = super::packed_box_power_sum_f2m_crt_section7_checked_with_limit(
            ctx, &term, &bases, &primes, &generators, 100, &cfg, Some(2), 1e-4,
        ).unwrap();
        assert_eq!(got, expected);
    }

    #[test]
    fn multi_term_packed_digit_box_oracle_sums_box_terms() {
        use crate::cryptanalysis::ecc2k130_l12_exponents::RationalQuadratic;
        use crate::cryptanalysis::ecc2k130_l12_pack::PackedAxis;
        use crate::binary_ecc::f2m::IrreduciblePoly;
        use num_bigint::{BigInt, BigUint};
        use num_rational::BigRational;

        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let cfg = Section7BoxConfig {
            precision: 1,
            taylor_order: 1,
            pi_ratio_override: Some(BigRational::new(
                BigInt::from(314159u64), BigInt::from(100000u64),
            )),
            retention_bound_override: Some(BigRational::from_integer(BigInt::from(1u8))),
        };
        let primes = vec![11u64];
        let generators = vec![2u64];
        let bases = vec![
            F2mElement::from_bit_positions(&[1, 2], 8),
            F2mElement::from_bit_positions(&[0, 3], 8),
            F2mElement::from_bit_positions(&[2, 5], 8),
        ];
        let make_term = |axes_len: usize| {
            let mut f = RationalQuadratic::constant(axes_len, BigRational::zero());
            f.linear[0] = BigRational::from_integer(BigInt::from(1u8));
            let zero = RationalQuadratic::zero(axes_len);
            PackedTerm {
                axes: vec![PackedAxis { low: 0, len: 1 }],
                t_exp: f,
                g_exp: zero.clone(),
                u_exp: vec![],
                theta_exp: vec![],
                theta_pair_exp: vec![],
                lambda_exp: zero,
                external_exp: vec![],
            }
        };
        let bases_c = bases.clone();
        let mut multi = PackedTermsDigitBoxPrefixOracle {
            ctx,
            radix: 3,
            digits: 1,
            primes: primes.clone(),
            generators: generators.clone(),
            max_volume: 100,
            cfg: cfg.clone(),
            upper_sq_limit_override: Some(2),
            tolerance: 1e-4,
            terms_for_box: move |_shift: PrefixShift, _bx: &DigitBox| {
                let t1 = make_term(1);
                let t2 = make_term(1);
                Ok(vec![(t1, bases_c.clone(), bases_c.clone()), (t2, bases_c.clone(), bases_c.clone())])
            },
        };
        let got = multi.prefix(PrefixShift::Zero, &BigUint::from(1u8));
        // In characteristic two, two identical box contributions cancel.
        assert!(got.is_zero(), "multi-term sum {:?}", got);
    }

    #[test]
    fn bounded_multi_term_digit_box_oracle_recovers_order_and_log() {
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::DigitBox;
        use crate::cryptanalysis::ecc2k130_l12_digitprefix::digit_box_indices;
        use crate::cryptanalysis::ecc2k130_l12_exponents::RationalQuadratic;
        use crate::cryptanalysis::ecc2k130_l12_pack::PackedAxis;
        use crate::cryptanalysis::ecc2k130_l12_prefix::{
            search_log_from_prefix_distinguished, search_order_from_prefix, LogPrefixOutcome,
        };
        use crate::binary_ecc::f2m::IrreduciblePoly;
        use num_bigint::{BigInt, BigUint};
        use num_rational::BigRational;
        use std::cell::Cell;
        use std::rc::Rc;
        use std::str::FromStr;

        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let cfg = Section7BoxConfig {
            precision: 1,
            taylor_order: 1,
            pi_ratio_override: Some(BigRational::new(
                BigInt::from(314159u64), BigInt::from(100000u64),
            )),
            retention_bound_override: Some(BigRational::from_integer(BigInt::from(1u8))),
        };
        let pos_base = F2mElement::from_biguint(&BigUint::from(2u8), 8);
        let bases = vec![ctx.one(), ctx.one(), pos_base, ctx.one()];
        let inverse_bases = vec![ctx.one(); bases.len()];
        let term_count = Rc::new(Cell::new(0usize));
        let box_count = Rc::new(Cell::new(0usize));
        let tc = term_count.clone();
        let bc = box_count.clone();
        let bases_c = bases.clone();
        let inverse_bases_c = inverse_bases.clone();
        let radix = 3u64;
        let digits = 2usize;
        // Bounded profile: support of Zero is {0, 3}, support of MinusE2 is {2}.
        // Each selected box contributes one constant packed term.
        let mut oracle = PackedTermsDigitBoxPrefixOracle {
            ctx,
            radix,
            digits,
            primes: vec![101u64],
            generators: vec![2u64],
            max_volume: 100,
            cfg,
            upper_sq_limit_override: Some(2),
            tolerance: 1e-4,
            terms_for_box: move |shift, bx: &DigitBox| {
                bc.set(bc.get() + 1);
                let idxs = digit_box_indices(bx, radix, digits)?;
                let mut parity = 0usize;
                for i_u in idxs {
                    let i_u64 = i_u.to_string().parse::<u64>().unwrap_or(u64::MAX);
                    let hit = match shift {
                        PrefixShift::Zero => i_u64 == 0 || i_u64 == 3,
                        PrefixShift::MinusE2 => i_u64 == 2,
                    };
                    if hit { parity ^= 1; }
                }
                if parity == 0 {
                    return Ok(Vec::new());
                }
                tc.set(tc.get() + 1);
                let zero = RationalQuadratic::zero(1);
                let mut neg_one = RationalQuadratic::constant(
                    1, BigRational::from_integer(BigInt::from(-1i8)),
                );
                neg_one.linear[0] = BigRational::zero();
                let term = PackedTerm {
                    axes: vec![PackedAxis { low: 0, len: 1 }],
                    t_exp: zero.clone(),
                    g_exp: zero.clone(),
                    u_exp: vec![neg_one],
                    theta_exp: vec![],
                    theta_pair_exp: vec![],
                    lambda_exp: zero,
                    external_exp: vec![],
                };
                // The term is u^{-1} with positive slot `2` and inverse
                // slot `1`; it must evaluate to one at every box point.
                Ok(vec![(term, bases_c.clone(), inverse_bases_c.clone())])
            },
        };
        let order = BigUint::from(3u8);
        let ord = search_order_from_prefix(&mut oracle, &order).expect("bounded order driver");
        assert_eq!(ord.value, order);
        match search_log_from_prefix_distinguished(&mut oracle, &ord.value) {
            LogPrefixOutcome::Found(out) => assert_eq!(out.value, BigUint::from(2u8)),
            LogPrefixOutcome::Absent { .. } => panic!("bounded log absent"),
        }
        eprintln!(
            "bounded packed-oracle accounting: prefix_queries={} boxes={} terms={}",
            ord.prefix_queries, box_count.get(), term_count.get()
        );
        assert!(box_count.get() > 0 && term_count.get() > 0);
        let _ = BigUint::from_str("0");
    }

    #[test]
    fn linear_phase_axis_contraction_matches_direct_and_handles_huge_axis() {
        use crate::cryptanalysis::ecc2k130_l12_phase::{BoxAxis, QuadraticPhase};
        let phase = QuadraticPhase::new(
            2,
            101,
            vec![vec![0i64, 0], vec![0, 3]],
            vec![7i64, 5],
            9,
            vec![BoxAxis { low: 0, len: 200 }, BoxAxis { low: 0, len: 3 }],
        ).unwrap();
        let (red, removed) = super::contract_linear_phase_axes(&phase).unwrap();
        assert_eq!(red.dim, 1);
        assert_eq!(removed, vec![(200u64, 7i64)]);
        let (rr, ri, _) = super::evaluate_phase_sum_contracted(&phase, |p| {
            let (r, i) = p.naive_sum();
            Ok((r, i, 1e-9))
        }).unwrap();
        let (dr, di) = phase.naive_sum();
        assert!((rr - dr).abs() < 1e-8, "re {rr} vs {dr}");
        assert!((ri - di).abs() < 1e-8, "im {ri} vs {di}");
        // A huge linear axis is contracted to a one-dimensional small box.
        let huge = QuadraticPhase::new(
            2,
            101,
            vec![vec![0i64, 0], vec![0, 3]],
            vec![7i64, 5],
            9,
            vec![BoxAxis { low: 0, len: 1_000_000_000 }, BoxAxis { low: 0, len: 3 }],
        ).unwrap();
        let (hr, hi, he) = super::evaluate_phase_sum_contracted(&huge, |p| {
            let (r, i) = p.naive_sum();
            Ok((r, i, 1e-9))
        }).unwrap();
        assert!(hr.is_finite() && hi.is_finite() && he.is_finite());
    }

}
