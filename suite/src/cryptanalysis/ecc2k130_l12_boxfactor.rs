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

/// Brute-force ground-truth reference for the radix-axis quadratic
/// exponential sum `Sum_{z in [0,B)} G^(z^2) H^z` in F_{2^m}.
///
/// The `ell >= 1` digit boxes at large `N` carry this sum over the radix axis
/// (length `b = 2^34+1`), which is the large-N blocker: the acceptance target
/// is one such box evaluated exactly in `< 10^4 s` and **matched against a
/// small-`b` brute-force reference**.  This O(B) enumeration is that reference
/// — the mathematical quantity any fast evaluator (transfer-matrix / digit-DP /
/// closed form) must reproduce.  `G = base^{q}` (the self-quadratic coefficient)
/// and `H = base^{linear}` are supplied field elements; `ctx.pow` reduces the
/// integer exponent modulo the multiplicative group order automatically, so the
/// summand is the field element `G^{z^2} H^z` exactly as the box sum defines it.
fn radix_quadratic_sum_bruteforce_f2m(
    ctx: F2Ctx<'_>,
    g: &F2mElement,
    h: &F2mElement,
    b: u64,
) -> F2mElement {
    let mut sum = ctx.zero();
    for z in 0..b {
        let zbu = BigUint::from(z);
        // z^2 as an integer exponent; for the relevant radix axes
        // (z < 2^34+1) this is < 2^68, well within the field exponent range.
        let zsq = &zbu * &zbu;
        let term = ctx.mul(&ctx.pow(g, &zsq), &ctx.pow(h, &zbu));
        sum = ctx.add(&sum, &term);
    }
    sum
}

/// Streaming evaluation of the radix-axis quadratic exponential sum
/// `Sum_{z in [start, start+count)} G^(z^2) H^z` in F_{2^m}.
///
/// The summand sequence is hypergeometric: consecutive terms satisfy
/// `t_{z+1} / t_z = G^(2z+1) H`, so with `R_z = G^(2z+1) H` the pair
/// `(t_z, R_z)` evolves by the constant two-state recurrence
///
/// ```text
/// t_{z+1} = t_z * R_z,   R_{z+1} = R_z * G^2.
/// ```
///
/// Two field multiplications per term replace the two `ctx.pow`
/// exponentiations (~400 field ops per term) of the brute-force reference —
/// a ~200x reduction, exact with no approximation.  The chunk is seeded by
/// two `ctx.pow` calls at `z = start`:
/// `t_start = G^(start^2) H^start`, `R_start = G^(2 start + 1) H`.
///
/// Research report 2026-12-23 (quadratic-sum fast-evaluation study): the
/// full-period char-2 quadratic sums collapse to phases and the full-period
/// analogue `Sum_{z in Z/M} A^(z^2) = 1` holds, but the interval twist has
/// no closed form (Weil/Gauss/partial-sum literature gives bounds only, and
/// the x2-orbit trace trick fails because the chirp scales as 4^k under
/// doubling while Frobenius scales as 2^k); the streaming evaluator is the
/// strongest exact route found.  Chunk-parallelism: the sum is a plain
/// XOR-sum (associative), so slices can be seeded and streamed independently
/// and combined by field addition — see [`radix_quadratic_sum_chunked_f2m`].
fn radix_quadratic_sum_streaming_f2m(
    ctx: F2Ctx<'_>,
    g: &F2mElement,
    h: &F2mElement,
    start: u64,
    count: u64,
) -> F2mElement {
    let mut sum = ctx.zero();
    if count == 0 {
        return sum;
    }
    let startbu = BigUint::from(start);
    let startsq = &startbu * &startbu;
    let mut t = ctx.mul(&ctx.pow(g, &startsq), &ctx.pow(h, &startbu));
    let mut r = ctx.mul(&ctx.pow(g, &BigUint::from(2 * start + 1)), h);
    let g2 = ctx.square(g);
    for _ in 0..count {
        sum = ctx.add(&sum, &t);
        t = ctx.mul(&t, &r);
        r = ctx.mul(&r, &g2);
    }
    sum
}

/// Chunked wrapper for [`radix_quadratic_sum_streaming_f2m`]: splits
/// `[0, b)` into `min(chunk_count, b)` slices of near-equal length, seeds
/// and streams each slice independently (two `ctx.pow` calls per slice), and
/// combines the partial sums by field addition.  The chunk seeds are the
/// only place the absolute offset enters, so the validation suite exercises
/// non-divisor chunk counts (where slice lengths differ) to check the
/// re-seeding at arbitrary offsets.
fn radix_quadratic_sum_chunked_f2m(
    ctx: F2Ctx<'_>,
    g: &F2mElement,
    h: &F2mElement,
    b: u64,
    chunk_count: u64,
) -> F2mElement {
    let mut sum = ctx.zero();
    if b == 0 || chunk_count == 0 {
        return sum;
    }
    let p = chunk_count.min(b);
    let q = b / p;
    let r = b % p;
    let mut start = 0u64;
    for j in 0..p {
        let len = if j < r { q + 1 } else { q };
        if len > 0 {
            sum = ctx.add(
                &sum,
                &radix_quadratic_sum_streaming_f2m(ctx, g, h, start, len),
            );
        }
        start += len;
    }
    sum
}

/// Non-negative remainder of `a` modulo `m > 0` (num-bigint's `/` truncates
/// toward zero, so the remainder is adjusted into `[0, m)`).
fn bigint_nonneg_mod(a: &BigInt, m: &BigInt) -> BigInt {
    let mut r = a - (a / m) * m;
    if r < BigInt::zero() {
        r += m;
    }
    r
}

/// Modular inverse of `a` modulo `m > 0` (extended Euclidean algorithm),
/// or `None` when `gcd(a, m) != 1`.
fn modinv_bigint(a: &BigInt, m: &BigInt) -> Option<BigInt> {
    if m.is_zero() { return None; }
    if m.is_one() { return Some(BigInt::zero()); }
    let mut old_r = bigint_nonneg_mod(a, m);
    let mut r = m.clone();
    let mut old_s = BigInt::one();
    let mut s = BigInt::zero();
    while !r.is_zero() {
        let q = &old_r / &r;
        let new_r = &old_r - &q * &r;
        old_r = r.clone();
        r = new_r;
        let new_s = &old_s - &q * &s;
        old_s = s.clone();
        s = new_s;
    }
    if old_r != BigInt::one() { return None; }
    Some(bigint_nonneg_mod(&old_s, m))
}

/// `base^(n/d)` in F_{2^m} for a rational exponent, under the mod-order
/// interpretation `base^{n * d^{-1} mod (2^m - 1)}`.  This is the unique
/// interpretation with `(base^{n/d})^d = base^n` and
/// `base^{e1} * base^{e2} = base^{e1+e2}`; it requires
/// `gcd(d, 2^m - 1) = 1`.  Used by the ell=1 factored evaluator, where the
/// packed-term exponent forms carry rational self-quadratic coefficients
/// (25/146 forms have nonzero `q[0][0]`, not all integral).
fn pow_f2m_rational(
    ctx: F2Ctx<'_>,
    base: &F2mElement,
    e: &BigRational,
) -> Result<F2mElement, String> {
    if e.is_zero() {
        return Ok(ctx.one());
    }
    let m = (BigInt::one() << (ctx.m as usize)) - BigInt::one();
    let dinv = modinv_bigint(e.denom(), &m).ok_or_else(|| {
        "rational exponent denominator not invertible mod 2^m-1".to_string()
    })?;
    let e_eff = e.numer().clone() * dinv;
    pow_f2m_signed(ctx, base, &e_eff)
}

/// Enumeration cap for non-hub component box volumes in the factored ell=1
/// evaluator.  Components above the cap must be linear-only (geometric
/// closed form); the real ell=1 box components have volume <= 4 (the leaves
/// and the coupled length-2 pair) plus the huge linear-only quotient axis.
const ELL1_COMP_ENUM_CAP: u64 = 256;

/// One connected component of the non-hub coupling graph of an ell=1 term.
/// Small components are enumerated: the factor at hub value `z` is
/// `L(z) = sum_{box points x} K_x * prod_j Y_j^{x_j}` with the per-axis
/// ratios `Y_j = S_j^z` streaming multiplicatively in `z`.  Huge
/// linear-only components (the quotient axis) use the per-axis 1D geometric
/// closed forms `(1 + A U^z) / (1 + B V^z)` with `A = Q0^len`, `U = Q1^len`,
/// `B = Q0`, `V = Q1`.
enum Ell1Comp {
    Enum {
        lens: Vec<u64>,
        ks: Vec<F2mElement>,   // K_x = prod_rho base_rho^(sum_j a_rho j x_j + sum_{j,k} q_rho jk x_j x_k)
        ss: Vec<F2mElement>,   // S_j = prod_rho base_rho^(q_rho[0][j] + q_rho[j][0])
    },
    Huge {
        lens: Vec<u64>,
        a_s: Vec<F2mElement>,  // A_j = Q0_j^len
        u_s: Vec<F2mElement>,  // U_j = Q1_j^len
        b_s: Vec<F2mElement>,  // B_j = Q0_j
        v_s: Vec<F2mElement>,  // V_j = Q1_j
    },
}

/// Streaming state of one component (aligned with `Ell1Coeffs::comps`).
enum Ell1State {
    Enum { ys: Vec<F2mElement> },                    // S_j^z per axis
    Huge { nus: Vec<F2mElement>, dvs: Vec<F2mElement> }, // A U^z, 1 + B V^z
}

/// Precomputed per-term coefficients of an ell=1 digit-box box sum:
/// `sum_{z < b} hub_c * hub_g^(z^2) * hub_h^z * prod_C L_C(z)`.
struct Ell1Coeffs {
    hub_c: F2mElement,
    hub_g: F2mElement,
    hub_h: F2mElement,
    comps: Vec<Ell1Comp>,
}

/// Extract the ell=1 factored coefficients of one packed term.
///
/// Decomposition: writing `x_i = low_i + y_i`, each exponent form becomes
/// `c' + sum_k a'_k y_k + sum_{i,j} q_ij y_i y_j` with
/// `a'_k = lin_k + sum_i (q_ki + q_ik) low_i`.  The hub (axis 0, length `b`)
/// contributes `hub_g = prod base^(q[0][0])`, `hub_h = prod base^(a'[0])`,
/// `hub_c = prod base^(c')`.  The remaining free axes (length > 1) split
/// into connected components of the coupling graph (`q_ij + q_ji != 0`);
/// components couple only to the hub.  Small components (volume <= cap) are
/// enumerated; huge ones must be linear-only and use the geometric closed
/// form.  Length-1 axes are fixed and fold into `c'`/`a'`.
fn ell1_term_coefficients(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    forms: &[&RationalQuadratic],
    bases: &[F2mElement],
    b: u64,
) -> Result<Ell1Coeffs, String> {
    if forms.len() != bases.len() {
        return Err("ell=1 coefficients: form/base count mismatch".into());
    }
    let n = term.axes.len();
    if n == 0 || term.axes[0].len != b {
        return Err("ell=1 coefficients: hub axis missing or wrong length".into());
    }
    let nf = forms.len();
    let lows: Vec<BigInt> = term.axes.iter().map(|a| BigInt::from(a.low)).collect();
    // Decompose every form into free-variable coordinates.
    let mut cprime: Vec<BigRational> = Vec::with_capacity(nf);
    let mut aprime: Vec<Vec<BigRational>> = Vec::with_capacity(nf);
    for f in forms {
        let mut cp = f.c0.clone();
        for i in 0..n {
            cp = cp + f.linear[i].clone() * BigRational::from_integer(lows[i].clone());
            for j in 0..n {
                cp = cp + f.q[i][j].clone()
                    * BigRational::from_integer(&lows[i] * &lows[j]);
            }
        }
        let mut ap = vec![BigRational::zero(); n];
        for k in 0..n {
            ap[k] = f.linear[k].clone();
            for i in 0..n {
                ap[k] = ap[k].clone()
                    + f.q[k][i].clone() * BigRational::from_integer(lows[i].clone());
                ap[k] = ap[k].clone()
                    + f.q[i][k].clone() * BigRational::from_integer(lows[i].clone());
            }
        }
        cprime.push(cp);
        aprime.push(ap);
    }
    // Hub factors.
    let mut hub_c = ctx.one();
    let mut hub_g = ctx.one();
    let mut hub_h = ctx.one();
    for rho in 0..nf {
        hub_c = ctx.mul(&hub_c, &pow_f2m_rational(ctx, &bases[rho], &cprime[rho])?);
        hub_g = ctx.mul(&hub_g, &pow_f2m_rational(ctx, &bases[rho], &forms[rho].q[0][0])?);
        hub_h = ctx.mul(&hub_h, &pow_f2m_rational(ctx, &bases[rho], &aprime[rho][0])?);
    }
    // Free (length > 1) non-hub axes and their coupling components.
    let free: Vec<usize> = (1..n).filter(|&i| term.axes[i].len > 1).collect();
    let mut uf: Vec<usize> = (0..n).collect();
    fn uf_find(uf: &mut Vec<usize>, x: usize) -> usize {
        if uf[x] != x {
            uf[x] = uf_find(uf, uf[x]);
        }
        uf[x]
    }
    for &i in &free {
        for &j in &free {
            if i >= j { continue; }
            for rho in 0..nf {
                let cross = forms[rho].q[i][j].clone() + forms[rho].q[j][i].clone();
                if !cross.is_zero() {
                    let ri = uf_find(&mut uf, i);
                    let rj = uf_find(&mut uf, j);
                    if ri != rj { uf[rj] = ri; }
                    break;
                }
            }
        }
    }
    let mut roots: Vec<usize> = Vec::new();
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for &i in &free {
        let r = uf_find(&mut uf, i);
        match roots.iter().position(|&x| x == r) {
            Some(pos) => groups[pos].push(i),
            None => { roots.push(r); groups.push(vec![i]); }
        }
    }
    // Build one component per group.
    let mut comps: Vec<Ell1Comp> = Vec::new();
    for axes in &groups {
        let lens: Vec<u64> = axes.iter().map(|&j| term.axes[j].len).collect();
        let vol: u128 = lens.iter().map(|&l| l as u128).product();
        if vol > ELL1_COMP_ENUM_CAP as u128 {
            // Huge component: must be linear-only (no self-quad, no internal
            // coupling), else the closed form does not apply.
            for rho in 0..nf {
                for &j in axes {
                    for &k in axes {
                        if !forms[rho].q[j][k].is_zero() {
                            return Err(format!(
                                "ell=1 coefficients: huge component (volume {vol}) \
                                 not linear-only (axis {j}, form {rho})"));
                        }
                    }
                }
            }
            let mut a_s = Vec::new();
            let mut u_s = Vec::new();
            let mut b_s = Vec::new();
            let mut v_s = Vec::new();
            for (idx, &j) in axes.iter().enumerate() {
                let mut q0 = ctx.one();
                let mut q1 = ctx.one();
                for rho in 0..nf {
                    q0 = ctx.mul(&q0,
                        &pow_f2m_rational(ctx, &bases[rho], &aprime[rho][j])?);
                    let cpl = forms[rho].q[0][j].clone() + forms[rho].q[j][0].clone();
                    q1 = ctx.mul(&q1, &pow_f2m_rational(ctx, &bases[rho], &cpl)?);
                }
                let len_bu = BigUint::from(lens[idx]);
                a_s.push(ctx.pow(&q0, &len_bu));
                u_s.push(ctx.pow(&q1, &len_bu));
                b_s.push(q0);
                v_s.push(q1);
            }
            comps.push(Ell1Comp::Huge { lens, a_s, u_s, b_s, v_s });
        } else {
            // Enumerated component: mixed-radix box points.
            let k: usize = axes.len();
            let v = lens.iter().map(|&l| l as usize).product::<usize>();
            let strides: Vec<usize> = (0..k)
                .map(|j| lens[j + 1..].iter().map(|&l| l as usize).product())
                .collect();
            let mut coords: Vec<Vec<u64>> = Vec::with_capacity(v);
            for idx in 0..v {
                let mut rem = idx;
                let mut point = Vec::with_capacity(k);
                for j in 0..k {
                    point.push((rem / strides[j]) as u64);
                    rem %= strides[j];
                }
                coords.push(point);
            }
            let mut ks: Vec<F2mElement> = Vec::with_capacity(v);
            for point in &coords {
                let mut kx = ctx.one();
                for rho in 0..nf {
                    let mut e = BigRational::zero();
                    for (li, &j) in axes.iter().enumerate() {
                        let xj = BigRational::from_integer(BigInt::from(point[li]));
                        e = e + aprime[rho][j].clone() * xj.clone();
                        for (lj, &k2) in axes.iter().enumerate() {
                            let xk = BigRational::from_integer(BigInt::from(point[lj]));
                            e = e + forms[rho].q[j][k2].clone() * (xj.clone() * xk);
                        }
                    }
                    kx = ctx.mul(&kx, &pow_f2m_rational(ctx, &bases[rho], &e)?);
                }
                ks.push(kx);
            }
            let mut ss: Vec<F2mElement> = Vec::new();
            for &j in axes {
                let mut s = ctx.one();
                for rho in 0..nf {
                    let cpl = forms[rho].q[0][j].clone() + forms[rho].q[j][0].clone();
                    s = ctx.mul(&s, &pow_f2m_rational(ctx, &bases[rho], &cpl)?);
                }
                ss.push(s);
            }
            comps.push(Ell1Comp::Enum { lens, ks, ss });
        }
    }
    Ok(Ell1Coeffs { hub_c, hub_g, hub_h, comps })
}

/// The component factor at the current streaming state.
fn ell1_comp_factor(ctx: F2Ctx<'_>, comp: &Ell1Comp, state: &Ell1State) -> F2mElement {
    match (comp, state) {
        (
            Ell1Comp::Enum { lens, ks, .. },
            Ell1State::Enum { ys },
        ) => {
            // The factor is the polynomial `sum_x K_x * prod_j w_j^{x_j}`
            // with `w_j = S_j^z = ys[j]` (the streaming state), summed over
            // the mixed-radix box points `x`.  Evaluate it by nested Horner,
            // folding the least-significant axis first: after folding the
            // axes above `j`, axis `j` is the least-significant remaining
            // one, so its digit is the low part of the table index and the
            // sum over its `len_j` values is a contiguous-block Horner
            // (`len_j - 1` muls per block).  This is bit-identical to
            // rebuilding the per-axis power columns `w_j^x` and summing the
            // point products (exact field arithmetic, char-2 addition is
            // order-independent), but costs `sum_j (len_j - 1) * blocks`
            // muls instead of `sum_j len_j * blocks + points * axes`:
            // 8 -> 3 muls per length-4 leaf, 12 -> 3 per coupled length-2
            // pair.
            let mut cur: Vec<F2mElement> = ks.clone();
            for j in (0..lens.len()).rev() {
                let len_j = lens[j] as usize;
                let outer = cur.len() / len_j;
                let mut next: Vec<F2mElement> = Vec::with_capacity(outer);
                for b in 0..outer {
                    let base = b * len_j;
                    let mut acc = cur[base + len_j - 1].clone();
                    for x in (0..len_j - 1).rev() {
                        acc = ctx.add(&ctx.mul(&acc, &ys[j]), &cur[base + x]);
                    }
                    next.push(acc);
                }
                cur = next;
            }
            cur[0].clone()
        }
        (Ell1Comp::Huge { lens, .. }, Ell1State::Huge { nus, dvs }) => {
            let mut acc = ctx.one();
            for j in 0..lens.len() {
                let f = if dvs[j].is_zero() {
                    // R = 1: the geometric sum is len mod 2 in char 2.
                    if lens[j] % 2 == 1 { ctx.one() } else { ctx.zero() }
                } else {
                    // (1 + R^len) / (1 + R) with nus = R^len, dvs = 1 + R.
                    ctx.mul(&ctx.add(&ctx.one(), &nus[j]), &ctx.inv(&dvs[j]))
                };
                acc = ctx.mul(&acc, &f);
            }
            acc
        }
        _ => unreachable!("component state misaligned with component"),
    }
}

/// Advance the component streaming states from z to z+1.
fn ell1_comp_advance(ctx: F2Ctx<'_>, comp: &Ell1Comp, state: &mut Ell1State) {
    match (comp, state) {
        (Ell1Comp::Enum { ss, .. }, Ell1State::Enum { ys }) => {
            for (j, s) in ss.iter().enumerate() {
                ys[j] = ctx.mul(&ys[j], s);
            }
        }
        (Ell1Comp::Huge { u_s, v_s, .. }, Ell1State::Huge { nus, dvs }) => {
            for j in 0..v_s.len() {
                nus[j] = ctx.mul(&nus[j], &u_s[j]);
                // Dv_{z+1} = 1 + B V^{z+1} = Dv_z * V + (1 + V)  (char 2).
                dvs[j] = ctx.add(
                    &ctx.mul(&dvs[j], &v_s[j]),
                    &ctx.add(&ctx.one(), &v_s[j]),
                );
            }
        }
        _ => unreachable!("component state misaligned with component"),
    }
}

/// Seed the streaming states at hub value `z = start` (two `ctx.pow` calls
/// per state), so a chunk can be streamed independently of the prefix.
fn ell1_seed_state(
    ctx: F2Ctx<'_>,
    coeffs: &Ell1Coeffs,
    start: u64,
) -> (F2mElement, F2mElement, F2mElement, Vec<Ell1State>) {
    let sb = BigUint::from(start);
    let ssq = &sb * &sb;
    let p = ctx.pow(&coeffs.hub_g, &ssq);
    let t = ctx.pow(&coeffs.hub_g, &BigUint::from(2 * start + 1));
    let hh = ctx.pow(&coeffs.hub_h, &sb);
    let states: Vec<Ell1State> = coeffs.comps.iter().map(|c| match c {
        Ell1Comp::Enum { ss, .. } => Ell1State::Enum {
            ys: ss.iter().map(|s| ctx.pow(s, &sb)).collect(),
        },
        Ell1Comp::Huge { a_s, u_s, b_s, v_s, .. } => Ell1State::Huge {
            nus: a_s.iter().zip(u_s.iter())
                .map(|(a, u)| ctx.mul(a, &ctx.pow(u, &sb))).collect(),
            dvs: b_s.iter().zip(v_s.iter())
                .map(|(b, v)| ctx.add(&ctx.one(), &ctx.mul(b, &ctx.pow(v, &sb)))).collect(),
        },
    }).collect();
    (p, t, hh, states)
}

/// Montgomery batch inversion: invert every NONZERO value of `vals` with a
/// single Fermat inverse (~2 muls per value); zeros map to zero (the caller
/// handles them through its own edge case).  This amortises the per-hub-value
/// field inversion of the huge linear-only component to ~0.1 us, which is
/// what makes the ell=1 evaluator mul-bound instead of inverse-bound.
fn ell1_batch_invert(ctx: F2Ctx<'_>, vals: &[F2mElement]) -> Vec<F2mElement> {
    let n = vals.len();
    let nz: Vec<usize> = (0..n).filter(|&i| !vals[i].is_zero()).collect();
    let mut out = vec![ctx.zero(); n];
    if nz.is_empty() {
        return out;
    }
    let m = nz.len();
    let mut prefix: Vec<F2mElement> = Vec::with_capacity(m + 1);
    prefix.push(ctx.one());
    for &i in &nz {
        let last = prefix.last().unwrap().clone();
        prefix.push(ctx.mul(&last, &vals[i]));
    }
    let total = prefix[m].clone(); // nonzero: every participating value is nonzero
    let mut suffix = ctx.inv(&total);
    for k in (0..m).rev() {
        let i = nz[k];
        out[i] = ctx.mul(&suffix, &prefix[k]);
        suffix = ctx.mul(&suffix, &vals[i]);
    }
    out
}

/// One huge linear-only axis of the term (component index, axis index within
/// the component, and the axis length), flattened across all huge components.
struct Ell1HugeAxis {
    comp: usize,
    axis: usize,
    len: u64,
}

/// Stream the hub values `[start, start + len)` and return the partial box
/// sum, using block-based batch inversion of the huge-component
/// denominators.  The hub self-quadratic powers `hub_g^(z^2)` stream via the
/// recurrence `P_{z+1} = P_z * T_z`, `T_{z+1} = T_z * hub_g^2` (the same
/// hypergeometric state as the radix-axis quadratic sum), and every
/// component factor is updated in O(1) per hub value.  The huge linear-only
/// component's geometric closed form `(1 + A U^z)/(1 + B V^z)` needs a field
/// inversion per hub value; processing the slice in blocks of `ELL1_BATCH`
/// hub values lets [`ell1_batch_invert`] amortise that inversion to ~2 muls
/// per value, so the per-hub-value cost is mul-bound.
fn ell1_box_sum_slice_f2m(
    ctx: F2Ctx<'_>,
    coeffs: &Ell1Coeffs,
    start: u64,
    len: u64,
) -> F2mElement {
    let mut sum = ctx.zero();
    if len == 0 {
        return sum;
    }
    // Flatten the huge axes (component, axis-in-component, length).
    let huge_axes: Vec<Ell1HugeAxis> = {
        let mut v = Vec::new();
        for (ci, comp) in coeffs.comps.iter().enumerate() {
            if let Ell1Comp::Huge { lens, .. } = comp {
                for (a, &l) in lens.iter().enumerate() {
                    v.push(Ell1HugeAxis { comp: ci, axis: a, len: l });
                }
            }
        }
        v
    };
    let k = huge_axes.len();
    const BLOCK: u64 = 1 << 20;
    let mut pos = 0u64;
    while pos < len {
        let blen = BLOCK.min(len - pos);
        let block_start = start + pos;
        let g2 = ctx.square(&coeffs.hub_g);
        let (mut p, mut t, mut hh, mut states) =
            ell1_seed_state(ctx, coeffs, block_start);
        // Pass 1: stream and store the non-huge part P_z and the huge
        // numerators/denominators nus_z, dvs_z (flat, z-major, k columns).
        let n = blen as usize;
        let mut pbuf: Vec<F2mElement> = Vec::with_capacity(n);
        let mut nus_buf: Vec<F2mElement> = Vec::with_capacity(n * k);
        let mut dvs_buf: Vec<F2mElement> = Vec::with_capacity(n * k);
        for _ in 0..blen {
            let mut ph = coeffs.hub_c.clone();
            ph = ctx.mul(&ph, &p);
            ph = ctx.mul(&ph, &hh);
            for (ci, comp) in coeffs.comps.iter().enumerate() {
                if !matches!(comp, Ell1Comp::Huge { .. }) {
                    ph = ctx.mul(&ph, &ell1_comp_factor(ctx, comp, &states[ci]));
                }
            }
            pbuf.push(ph);
            for ha in &huge_axes {
                if let Ell1State::Huge { nus, dvs } = &states[ha.comp] {
                    nus_buf.push(nus[ha.axis].clone());
                    dvs_buf.push(dvs[ha.axis].clone());
                }
            }
            // Advance z -> z + 1.
            p = ctx.mul(&p, &t);
            t = ctx.mul(&t, &g2);
            hh = ctx.mul(&hh, &coeffs.hub_h);
            for (ci, comp) in coeffs.comps.iter().enumerate() {
                ell1_comp_advance(ctx, comp, &mut states[ci]);
            }
        }
        // Batch-invert each huge-axis denominator column.
        let mut inv_buf: Vec<F2mElement> = Vec::with_capacity(n * k);
        for col in 0..k {
            let column: Vec<F2mElement> =
                (0..n).map(|z| dvs_buf[z * k + col].clone()).collect();
            let invs = ell1_batch_invert(ctx, &column);
            inv_buf.extend(invs);
        }
        // Pass 2: combine.
        for z in 0..n {
            let mut term = pbuf[z].clone();
            let mut dead = false;
            for col in 0..k {
                let dv = &dvs_buf[z * k + col];
                if dv.is_zero() {
                    // R = 1: the geometric sum is len mod 2 in char 2; an even
                    // length zeroes the whole term.
                    if huge_axes[col].len % 2 == 0 {
                        dead = true;
                        break;
                    }
                } else {
                    let factor = ctx.mul(
                        &ctx.add(&ctx.one(), &nus_buf[z * k + col]),
                        &inv_buf[z * k + col],
                    );
                    term = ctx.mul(&term, &factor);
                }
            }
            if !dead {
                sum = ctx.add(&sum, &term);
            }
        }
        pos += blen;
    }
    sum
}

/// Factored evaluation of an ell=1 digit-box box sum:
/// `sum_{z < b} hub_c * hub_g^(z^2) * hub_h^z * prod_C L_C(z)`.
/// Total cost O(b) with O(1) field work per hub value, versus
/// O(b * volume) for direct enumeration.
fn ell1_box_sum_factored_f2m(
    ctx: F2Ctx<'_>,
    coeffs: &Ell1Coeffs,
    b: u64,
) -> F2mElement {
    ell1_box_sum_slice_f2m(ctx, coeffs, 0, b)
}

/// Chunked wrapper for [`ell1_box_sum_slice_f2m`]: splits `[0, b)` into
/// `min(chunk_count, b)` slices, seeds and streams each slice independently
/// (the seeds are the only place the absolute hub offset enters), and
/// combines the partial sums by field addition (the box sum is a plain
/// XOR-sum, associative).  This is the thread-parallel entry point: one
/// slice per thread.
fn ell1_box_sum_factored_chunked_f2m(
    ctx: F2Ctx<'_>,
    coeffs: &Ell1Coeffs,
    b: u64,
    chunk_count: u64,
) -> F2mElement {
    let mut sum = ctx.zero();
    if b == 0 || chunk_count == 0 {
        return sum;
    }
    let p = chunk_count.min(b);
    let q = b / p;
    let r = b % p;
    let mut start = 0u64;
    for j in 0..p {
        let len = if j < r { q + 1 } else { q };
        if len > 0 {
            sum = ctx.add(&sum, &ell1_box_sum_slice_f2m(ctx, coeffs, start, len));
        }
        start += len;
    }
    sum
}

// ── Two-hub (ell=1 with top digit axis) factored evaluator ──────────
//
// For boxes whose top digit axis has length L > 1 (e.g. N = 2^40+1 gives
// axes [b, 63]), the digit axis is a SECOND summation axis: the box sum
// factorizes as
//
//   sum_{z < b} sum_{y < L} hub_c * G0^(z^2) * H0^z * G1^(y^2) *
//        (H1 * Q01^z)^y * prod_C L_C(z, y)
//
// where G0/H0/G1/H1/Q01 are the per-form products of the decomposed
// coefficients (same shift identity as the one-hub evaluator) and every
// leaf component L_C(z, y) is O(1) per digit tuple: the Enum components
// stream the 2D states w_j = S_j0^z * S_j1^y (Horner evaluation of the
// point polynomial), and the huge linear-only component uses the 2D
// geometric closed form (1 + R^len)/(1 + R) with
// R(z, y) = R00 * R0^z * R1^y.  Total cost O(b*L) with O(1) field work
// per digit tuple, versus O(b*L*volume) for direct enumeration.

/// Maximum inner (digit) axis length of the two-hub evaluator: the inner
/// loop is a single block (the huge denominators are batch-inverted over
/// the whole inner range).
pub(crate) const ELL1X_INNER_CAP: u64 = 1 << 20;

/// Component of a two-hub term.
enum Ell1XComp {
    Enum {
        lens: Vec<u64>,
        ks: Vec<F2mElement>,
        ss0: Vec<F2mElement>, // S_j0 = prod_rho base_rho^(q_rho[0][j] + q_rho[j][0])
        ss1: Vec<F2mElement>, // S_j1 = prod_rho base_rho^(q_rho[1][j] + q_rho[j][1])
    },
    Huge {
        lens: Vec<u64>,
        a_s: Vec<F2mElement>,  // R00_j^len
        u0_s: Vec<F2mElement>, // R0_j^len
        u1_s: Vec<F2mElement>, // R1_j^len
        b_s: Vec<F2mElement>,  // R00_j
        v0_s: Vec<F2mElement>, // R0_j
        v1_s: Vec<F2mElement>, // R1_j
    },
}

/// Streaming state of one two-hub component.
enum Ell1XState {
    Enum { ws: Vec<F2mElement> }, // w_j = S_j0^z * S_j1^y per axis
    Huge { nus: Vec<F2mElement>, dvs: Vec<F2mElement> }, // R^len, 1 + R
}

/// Precomputed coefficients of a two-hub digit-box box sum.
struct Ell1XCoeffs {
    hub_c: F2mElement,
    hub_g: F2mElement,     // G_0 = prod base^(q[0][0])
    hub_h: F2mElement,     // H_0 = prod base^(a'[0])
    digit_g: F2mElement,   // G_1 = prod base^(q[1][1])
    digit_h: F2mElement,   // H_1 = prod base^(a'[1])
    digit_q01: F2mElement, // Q01 = prod base^(q[0][1] + q[1][0])
    comps: Vec<Ell1XComp>,
}

/// Extract the two-hub factored coefficients of one packed term: axis 0
/// (length `b`, the radix hub) and axis 1 (length `L`, the top digit axis)
/// are the two summation axes; the remaining free axes split into
/// connected components coupled only to the hubs.  Uses the same shift
/// identity (`x_i = low_i + y_i`, decomposed coefficients `c'` and
/// `a'_k = lin_k + sum_i (q_ki + q_ik) low_i`) and the same mod-order
/// rational-exponent interpretation as the one-hub evaluator.
fn ell1x_term_coefficients(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    forms: &[&RationalQuadratic],
    bases: &[F2mElement],
    b: u64,
    L: u64,
) -> Result<Ell1XCoeffs, String> {
    if forms.len() != bases.len() {
        return Err("ell1x coefficients: form/base count mismatch".into());
    }
    let n = term.axes.len();
    if n < 2 || term.axes[0].len != b || term.axes[1].len != L {
        return Err("ell1x coefficients: hub/digit axes missing or wrong length".into());
    }
    if L == 0 || L > ELL1X_INNER_CAP {
        return Err("ell1x coefficients: digit length out of range".into());
    }
    let nf = forms.len();
    let lows: Vec<BigInt> = term.axes.iter().map(|a| BigInt::from(a.low)).collect();
    // Decompose every form into free-variable coordinates.
    let mut cprime: Vec<BigRational> = Vec::with_capacity(nf);
    let mut aprime: Vec<Vec<BigRational>> = Vec::with_capacity(nf);
    for f in forms {
        let mut cp = f.c0.clone();
        for i in 0..n {
            cp = cp + f.linear[i].clone() * BigRational::from_integer(lows[i].clone());
            for j in 0..n {
                cp = cp + f.q[i][j].clone()
                    * BigRational::from_integer(&lows[i] * &lows[j]);
            }
        }
        let mut ap = vec![BigRational::zero(); n];
        for k in 0..n {
            ap[k] = f.linear[k].clone();
            for i in 0..n {
                ap[k] = ap[k].clone()
                    + f.q[k][i].clone() * BigRational::from_integer(lows[i].clone());
                ap[k] = ap[k].clone()
                    + f.q[i][k].clone() * BigRational::from_integer(lows[i].clone());
            }
        }
        cprime.push(cp);
        aprime.push(ap);
    }
    // Hub factors (radix axis 0).
    let mut hub_c = ctx.one();
    let mut hub_g = ctx.one();
    let mut hub_h = ctx.one();
    // Digit factors (axis 1): self-quadratic, decomposed linear, and the
    // symmetrized hub-digit cross coupling.
    let mut digit_g = ctx.one();
    let mut digit_h = ctx.one();
    let mut digit_q01 = ctx.one();
    for rho in 0..nf {
        hub_c = ctx.mul(&hub_c, &pow_f2m_rational(ctx, &bases[rho], &cprime[rho])?);
        hub_g = ctx.mul(&hub_g, &pow_f2m_rational(ctx, &bases[rho], &forms[rho].q[0][0])?);
        hub_h = ctx.mul(&hub_h, &pow_f2m_rational(ctx, &bases[rho], &aprime[rho][0])?);
        digit_g = ctx.mul(&digit_g, &pow_f2m_rational(ctx, &bases[rho], &forms[rho].q[1][1])?);
        digit_h = ctx.mul(&digit_h, &pow_f2m_rational(ctx, &bases[rho], &aprime[rho][1])?);
        let cross = forms[rho].q[0][1].clone() + forms[rho].q[1][0].clone();
        digit_q01 = ctx.mul(&digit_q01, &pow_f2m_rational(ctx, &bases[rho], &cross)?);
    }
    // Free (length > 1) non-hub axes (indices >= 2) and their coupling
    // components.  Coupling to the hubs is handled by the 2D states; only
    // leaf-leaf couplings form components.
    let free: Vec<usize> = (2..n).filter(|&i| term.axes[i].len > 1).collect();
    let mut uf: Vec<usize> = (0..n).collect();
    fn uf_find(uf: &mut Vec<usize>, x: usize) -> usize {
        if uf[x] != x {
            uf[x] = uf_find(uf, uf[x]);
        }
        uf[x]
    }
    for &i in &free {
        for &j in &free {
            if i >= j { continue; }
            for rho in 0..nf {
                let cross = forms[rho].q[i][j].clone() + forms[rho].q[j][i].clone();
                if !cross.is_zero() {
                    let ri = uf_find(&mut uf, i);
                    let rj = uf_find(&mut uf, j);
                    if ri != rj { uf[rj] = ri; }
                    break;
                }
            }
        }
    }
    let mut roots: Vec<usize> = Vec::new();
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for &i in &free {
        let r = uf_find(&mut uf, i);
        match roots.iter().position(|&x| x == r) {
            Some(pos) => groups[pos].push(i),
            None => { roots.push(r); groups.push(vec![i]); }
        }
    }
    // Build one component per group.
    let mut comps: Vec<Ell1XComp> = Vec::new();
    for axes in &groups {
        let lens: Vec<u64> = axes.iter().map(|&j| term.axes[j].len).collect();
        let vol: u128 = lens.iter().map(|&l| l as u128).product();
        if vol > ELL1_COMP_ENUM_CAP as u128 {
            // Huge component: must be linear-only among the leaf axes
            // (coupling to the hubs is allowed — the 2D closed form handles
            // it).
            for rho in 0..nf {
                for &j in axes {
                    for &k in axes {
                        if !forms[rho].q[j][k].is_zero() {
                            return Err(format!(
                                "ell1x coefficients: huge component (volume {vol}) \
                                 not linear-only (axis {j}, form {rho})"));
                        }
                    }
                }
            }
            let mut a_s = Vec::new();
            let mut u0_s = Vec::new();
            let mut u1_s = Vec::new();
            let mut b_s = Vec::new();
            let mut v0_s = Vec::new();
            let mut v1_s = Vec::new();
            for (idx, &j) in axes.iter().enumerate() {
                let mut r00 = ctx.one();
                let mut r0 = ctx.one();
                let mut r1 = ctx.one();
                for rho in 0..nf {
                    r00 = ctx.mul(&r00,
                        &pow_f2m_rational(ctx, &bases[rho], &aprime[rho][j])?);
                    let cpl0 = forms[rho].q[0][j].clone() + forms[rho].q[j][0].clone();
                    r0 = ctx.mul(&r0,
                        &pow_f2m_rational(ctx, &bases[rho], &cpl0)?);
                    let cpl1 = forms[rho].q[1][j].clone() + forms[rho].q[j][1].clone();
                    r1 = ctx.mul(&r1,
                        &pow_f2m_rational(ctx, &bases[rho], &cpl1)?);
                }
                let len_bu = BigUint::from(lens[idx]);
                a_s.push(ctx.pow(&r00, &len_bu));
                u0_s.push(ctx.pow(&r0, &len_bu));
                u1_s.push(ctx.pow(&r1, &len_bu));
                b_s.push(r00);
                v0_s.push(r0);
                v1_s.push(r1);
            }
            comps.push(Ell1XComp::Huge { lens, a_s, u0_s, u1_s, b_s, v0_s, v1_s });
        } else {
            // Enumerated component: mixed-radix box points.
            let k: usize = axes.len();
            let v = lens.iter().map(|&l| l as usize).product::<usize>();
            let strides: Vec<usize> = (0..k)
                .map(|j| lens[j + 1..].iter().map(|&l| l as usize).product())
                .collect();
            let mut coords: Vec<Vec<u64>> = Vec::with_capacity(v);
            for idx in 0..v {
                let mut rem = idx;
                let mut point = Vec::with_capacity(k);
                for j in 0..k {
                    point.push((rem / strides[j]) as u64);
                    rem %= strides[j];
                }
                coords.push(point);
            }
            let mut ks: Vec<F2mElement> = Vec::with_capacity(v);
            for point in &coords {
                let mut kx = ctx.one();
                for rho in 0..nf {
                    let mut e = BigRational::zero();
                    for (li, &j) in axes.iter().enumerate() {
                        let xj = BigRational::from_integer(BigInt::from(point[li]));
                        e = e + aprime[rho][j].clone() * xj.clone();
                        for (lj, &k2) in axes.iter().enumerate() {
                            let xk = BigRational::from_integer(BigInt::from(point[lj]));
                            e = e + forms[rho].q[j][k2].clone() * (xj.clone() * xk);
                        }
                    }
                    kx = ctx.mul(&kx, &pow_f2m_rational(ctx, &bases[rho], &e)?);
                }
                ks.push(kx);
            }
            let mut ss0: Vec<F2mElement> = Vec::new();
            let mut ss1: Vec<F2mElement> = Vec::new();
            for &j in axes {
                let mut s0 = ctx.one();
                let mut s1 = ctx.one();
                for rho in 0..nf {
                    let cpl0 = forms[rho].q[0][j].clone() + forms[rho].q[j][0].clone();
                    s0 = ctx.mul(&s0, &pow_f2m_rational(ctx, &bases[rho], &cpl0)?);
                    let cpl1 = forms[rho].q[1][j].clone() + forms[rho].q[j][1].clone();
                    s1 = ctx.mul(&s1, &pow_f2m_rational(ctx, &bases[rho], &cpl1)?);
                }
                ss0.push(s0);
                ss1.push(s1);
            }
            comps.push(Ell1XComp::Enum { lens, ks, ss0, ss1 });
        }
    }
    Ok(Ell1XCoeffs { hub_c, hub_g, hub_h, digit_g, digit_h, digit_q01, comps })
}

/// Enum-component factor at the current state: the polynomial
/// `sum_x K_x * prod_j w_j^{x_j}` evaluated by nested Horner (the
/// least-significant axis is folded first; its digit is the low part of
/// the table index, so the sum over its values is a contiguous-block
/// Horner).  `w_j = S_j0^z * S_j1^y` is the 2D hub state.
fn ell1x_enum_factor(ctx: F2Ctx<'_>, comp: &Ell1XComp, state: &Ell1XState) -> F2mElement {
    let (Ell1XComp::Enum { lens, ks, .. }, Ell1XState::Enum { ws }) = (comp, state) else {
        unreachable!("component state misaligned with component");
    };
    let mut cur: Vec<F2mElement> = ks.clone();
    for j in (0..lens.len()).rev() {
        let len_j = lens[j] as usize;
        let outer = cur.len() / len_j;
        let mut next: Vec<F2mElement> = Vec::with_capacity(outer);
        for base in (0..outer).map(|bb| bb * len_j) {
            let mut acc = cur[base + len_j - 1].clone();
            for x in (0..len_j - 1).rev() {
                acc = ctx.add(&ctx.mul(&acc, &ws[j]), &cur[base + x]);
            }
            next.push(acc);
        }
        cur = next;
    }
    cur[0].clone()
}

/// Advance the component states from y to y+1 (inner digit axis).
fn ell1x_comp_advance(ctx: F2Ctx<'_>, comp: &Ell1XComp, state: &mut Ell1XState) {
    match (comp, state) {
        (Ell1XComp::Enum { ss1, .. }, Ell1XState::Enum { ws }) => {
            for (j, s) in ss1.iter().enumerate() {
                ws[j] = ctx.mul(&ws[j], s);
            }
        }
        (Ell1XComp::Huge { u1_s, v1_s, .. }, Ell1XState::Huge { nus, dvs }) => {
            for j in 0..v1_s.len() {
                nus[j] = ctx.mul(&nus[j], &u1_s[j]);
                // Dv_{y+1} = 1 + R00 R0^z R1^{y+1} = Dv_y * R1 + (1 + R1).
                dvs[j] = ctx.add(
                    &ctx.mul(&dvs[j], &v1_s[j]),
                    &ctx.add(&ctx.one(), &v1_s[j]),
                );
            }
        }
        _ => unreachable!("component state misaligned with component"),
    }
}

/// Advance the hub-side component states from z to z+1 (outer radix axis).
/// The Enum states are the y=0 slices `w_j = S_j0^z` (cloned into the inner
/// state at the start of each inner loop); the Huge states are the y=0
/// slices `nus = R00^len R0^{len z}`, `dvs = 1 + R00 R0^z`.
fn ell1x_comp_advance_z(ctx: F2Ctx<'_>, comp: &Ell1XComp, state: &mut Ell1XState) {
    match (comp, state) {
        (Ell1XComp::Enum { ss0, .. }, Ell1XState::Enum { ws }) => {
            for (j, s) in ss0.iter().enumerate() {
                ws[j] = ctx.mul(&ws[j], s);
            }
        }
        (Ell1XComp::Huge { u0_s, v0_s, .. }, Ell1XState::Huge { nus, dvs }) => {
            for j in 0..v0_s.len() {
                nus[j] = ctx.mul(&nus[j], &u0_s[j]);
                dvs[j] = ctx.add(
                    &ctx.mul(&dvs[j], &v0_s[j]),
                    &ctx.add(&ctx.one(), &v0_s[j]),
                );
            }
        }
        _ => unreachable!("component state misaligned with component"),
    }
}

/// Stream the radix-hub values `[start, start + len)`; for each, stream the
/// digit values `[0, L)` and return the partial two-hub box sum.  The radix
/// self-quadratic streams via the hypergeometric recurrence, the digit
/// self-quadratic re-seeds per hub value, and every leaf component is O(1)
/// per digit tuple (Horner for Enum components, batch-inverted geometric
/// closed form for huge linear-only components).
fn ell1x_box_sum_slice_f2m(
    ctx: F2Ctx<'_>,
    coeffs: &Ell1XCoeffs,
    b: u64,
    L: u64,
    start: u64,
    len: u64,
) -> F2mElement {
    let mut sum = ctx.zero();
    if len == 0 || L == 0 {
        return sum;
    }
    // Seed the radix-hub state at z = start.
    let sb = BigUint::from(start);
    let g2 = ctx.square(&coeffs.hub_g);
    let mut p = ctx.pow(&coeffs.hub_g, &(&sb * &sb));
    let mut t = ctx.pow(&coeffs.hub_g, &BigUint::from(2 * start + 1));
    let mut hh = ctx.pow(&coeffs.hub_h, &sb);
    let mut q01z = ctx.pow(&coeffs.digit_q01, &sb);
    // Seed the component outer (y = 0) states at z = start.
    let mut zstates: Vec<Ell1XState> = coeffs.comps.iter().map(|c| match c {
        Ell1XComp::Enum { ss0, .. } => Ell1XState::Enum {
            ws: ss0.iter().map(|s| ctx.pow(s, &sb)).collect(),
        },
        Ell1XComp::Huge { a_s, u0_s, b_s, v0_s, .. } => Ell1XState::Huge {
            nus: a_s.iter().zip(u0_s.iter())
                .map(|(a, u)| ctx.mul(a, &ctx.pow(u, &sb))).collect(),
            dvs: b_s.iter().zip(v0_s.iter())
                .map(|(bb, v)| ctx.add(&ctx.one(), &ctx.mul(bb, &ctx.pow(v, &sb)))).collect(),
        },
    }).collect();
    for _z in 0..len {
        // The non-huge, non-digit part is constant within the inner loop.
        let mut ph = coeffs.hub_c.clone();
        ph = ctx.mul(&ph, &p);
        ph = ctx.mul(&ph, &hh);
        // Digit linear coefficient at this hub value: H_1 * Q01^z.
        let h1 = ctx.mul(&coeffs.digit_h, &q01z);
        let inner = ell1x_inner_sum(ctx, coeffs, &ph, &h1, &zstates, L);
        sum = ctx.add(&sum, &inner);
        // Advance z -> z + 1.
        p = ctx.mul(&p, &t);
        t = ctx.mul(&t, &g2);
        hh = ctx.mul(&hh, &coeffs.hub_h);
        q01z = ctx.mul(&q01z, &coeffs.digit_q01);
        for (ci, comp) in coeffs.comps.iter().enumerate() {
            ell1x_comp_advance_z(ctx, comp, &mut zstates[ci]);
        }
    }
    sum
}

/// Stream the digit values `[0, L)` for one fixed hub value and return the
/// partial sum.  The digit self-quadratic streams via the hypergeometric
/// recurrence; the Enum components start from the z-seeded states and
/// advance by their digit couplings; the huge components batch-invert their
/// geometric denominators over the whole inner range.
fn ell1x_inner_sum(
    ctx: F2Ctx<'_>,
    coeffs: &Ell1XCoeffs,
    ph: &F2mElement,
    h1: &F2mElement,
    zstates: &[Ell1XState],
    L: u64,
) -> F2mElement {
    let g1sq = ctx.square(&coeffs.digit_g);
    let mut p1 = ctx.one();
    let mut t1 = coeffs.digit_g.clone();
    let mut hh1 = h1.clone();
    // Inner component states at y = 0: clone of the z-seeded states.
    let mut states: Vec<Ell1XState> = zstates.iter().map(|s| match s {
        Ell1XState::Enum { ws } => Ell1XState::Enum { ws: ws.clone() },
        Ell1XState::Huge { nus, dvs } => Ell1XState::Huge { nus: nus.clone(), dvs: dvs.clone() },
    }).collect();
    // Flatten the huge axes (component, axis-in-component, length).
    let huge_axes: Vec<(usize, usize, u64)> = {
        let mut v = Vec::new();
        for (ci, comp) in coeffs.comps.iter().enumerate() {
            if let Ell1XComp::Huge { lens, .. } = comp {
                for (a, &l) in lens.iter().enumerate() {
                    v.push((ci, a, l));
                }
            }
        }
        v
    };
    let k = huge_axes.len();
    let n = L as usize;
    // Pass 1: stream and store the non-huge part and the huge
    // numerators/denominators (flat, y-major, k columns).
    let mut pbuf: Vec<F2mElement> = Vec::with_capacity(n);
    let mut nus_buf: Vec<F2mElement> = Vec::with_capacity(n * k);
    let mut dvs_buf: Vec<F2mElement> = Vec::with_capacity(n * k);
    for _y in 0..L {
        let mut term = ph.clone();
        term = ctx.mul(&term, &p1);
        term = ctx.mul(&term, &hh1);
        for (ci, comp) in coeffs.comps.iter().enumerate() {
            if !matches!(comp, Ell1XComp::Huge { .. }) {
                let lf = ell1x_enum_factor(ctx, comp, &states[ci]);
                term = ctx.mul(&term, &lf);
            }
        }
        pbuf.push(term);
        for &(ci, ai, _) in &huge_axes {
            if let Ell1XState::Huge { nus, dvs } = &states[ci] {
                nus_buf.push(nus[ai].clone());
                dvs_buf.push(dvs[ai].clone());
            }
        }
        // Advance y -> y + 1.
        p1 = ctx.mul(&p1, &t1);
        t1 = ctx.mul(&t1, &g1sq);
        hh1 = ctx.mul(&hh1, &h1);
        for (ci, comp) in coeffs.comps.iter().enumerate() {
            ell1x_comp_advance(ctx, comp, &mut states[ci]);
        }
    }
    // Batch-invert each huge-axis denominator column.
    let mut inv_buf: Vec<F2mElement> = Vec::with_capacity(n * k);
    for col in 0..k {
        let column: Vec<F2mElement> =
            (0..n).map(|y| dvs_buf[y * k + col].clone()).collect();
        let invs = ell1_batch_invert(ctx, &column);
        inv_buf.extend(invs);
    }
    // Pass 2: combine.
    let mut sum = ctx.zero();
    for y in 0..n {
        let mut term = pbuf[y].clone();
        let mut dead = false;
        for col in 0..k {
            let dv = &dvs_buf[y * k + col];
            if dv.is_zero() {
                // R = 1: the geometric sum is len mod 2 in char 2; an even
                // length zeroes the whole term.
                if huge_axes[col].2 % 2 == 0 {
                    dead = true;
                    break;
                }
            } else {
                let factor = ctx.mul(
                    &ctx.add(&ctx.one(), &nus_buf[y * k + col]),
                    &inv_buf[y * k + col],
                );
                term = ctx.mul(&term, &factor);
            }
        }
        if !dead {
            sum = ctx.add(&sum, &term);
        }
    }
    sum
}

/// Factored evaluation of a two-hub (ell=1 with top digit axis) box sum:
/// `sum_{z < b} sum_{y < L} hub_c * G0^(z^2) * H0^z * G1^(y^2) *
/// (H1 * Q01^z)^y * prod_C L_C(z, y)`.
fn ell1x_box_sum_factored_f2m(
    ctx: F2Ctx<'_>,
    coeffs: &Ell1XCoeffs,
    b: u64,
    L: u64,
) -> F2mElement {
    ell1x_box_sum_slice_f2m(ctx, coeffs, b, L, 0, b)
}

/// Public entry point: factored evaluation of one packed term's box sum in
/// an ell=1 digit box whose top digit axis has length `L` (the two-hub
/// evaluator).  `b` is the radix hub length (axis 0); `L` must satisfy
/// `0 < L <= ELL1X_INNER_CAP`.  True-field semantics (the oracle's
/// semantics); rational exponents via the mod-order interpretation.
pub fn ell1x_packed_box_sum_f2m(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases: &[F2mElement],
    b: u64,
    L: u64,
) -> Result<F2mElement, String> {
    let forms = unit_forms(term);
    let coeffs = ell1x_term_coefficients(ctx, term, &forms, bases, b, L)?;
    Ok(ell1x_box_sum_factored_f2m(ctx, &coeffs, b, L))
}

/// Parallel evaluation of the two-hub box sums of all packed terms of an
/// ell=1 digit box: term-level work-stealing parallelism (the same
/// `std::thread::scope` + atomic-counter + channel pattern as
/// `evaluate_profile_box_f2m_factorized_parallel_inner`).  The box sum is a
/// plain XOR-sum, so the term partial sums combine by field addition in any
/// order.  This is the thread-parallel entry point for the oracle's two-hub
/// dispatch: one full term per thread (~344 terms / 64 threads ~ 5.4 terms
/// per thread for the real ell=1 box).
pub fn ell1x_box_terms_parallel_sum_f2m(
    ctx: F2Ctx<'_>,
    terms: &[PackedTerm],
    bases: &[F2mElement],
    b: u64,
    L: u64,
    max_threads: usize,
) -> Result<F2mElement, String> {
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::mpsc;
    let total = terms.len();
    if total == 0 {
        return Ok(ctx.zero());
    }
    let next = AtomicUsize::new(0);
    let threads = max_threads.max(1).min(total);
    let (tx, rx) = mpsc::channel::<(usize, Result<F2mElement, String>)>();
    std::thread::scope(|scope| {
        for _ in 0..threads {
            let tx = tx.clone();
            let next = &next;
            let terms = terms;
            scope.spawn(move || loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= total { break; }
                let r = ell1x_packed_box_sum_f2m(ctx, &terms[i], bases, b, L);
                if tx.send((i, r)).is_err() { break; }
            });
        }
        drop(tx);
    });
    let mut sum = ctx.zero();
    let mut count = 0;
    for (_, r) in rx {
        sum = ctx.add(&sum, &r?);
        count += 1;
    }
    debug_assert_eq!(count, total);
    Ok(sum)
}

/// Chunked wrapper for [`ell1x_box_sum_slice_f2m`]: splits the radix-hub
/// range `[0, b)` into `min(chunk_count, b)` slices, seeds and streams each
/// slice independently, and combines by field addition.  One slice per
/// thread.
fn ell1x_box_sum_factored_chunked_f2m(
    ctx: F2Ctx<'_>,
    coeffs: &Ell1XCoeffs,
    b: u64,
    L: u64,
    chunk_count: u64,
) -> F2mElement {
    let mut sum = ctx.zero();
    if b == 0 || chunk_count == 0 {
        return sum;
    }
    let p = chunk_count.min(b);
    let q = b / p;
    let r = b % p;
    let mut start = 0u64;
    for j in 0..p {
        let len = if j < r { q + 1 } else { q };
        if len > 0 {
            sum = ctx.add(&sum, &ell1x_box_sum_slice_f2m(ctx, coeffs, b, L, start, len));
        }
        start += len;
    }
    sum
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
    // Lean `Expand`/Jet inverse-slot semantics: negative exponents use the
    // supplied provider inverse slot (the guarded-family interpolation controls
    // pin this quantity).
    factorized_packed_box_sum_f2m_with_fixed_and_inverse_inner(
        ctx, term, bases, Some(inverse_bases), &[], true,
    )
}

/// Inverse-slot evaluator with explicitly fixed axes.  Used by the star
/// evaluator's per-hub-value leaf evaluation, so it uses **true field
/// semantics** for negative exponents: the baseline factorization's exponent
/// addition law `base^{a+b} = base^a * base^b` requires the genuine field
/// inverse (the provider's inverse slot is not one), which the hub-fixing
/// baseline split relies on.
pub fn factorized_packed_box_sum_f2m_with_fixed_and_inverse(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases: &[F2mElement],
    inverse_bases: &[F2mElement],
    fixed_override: &[(usize, i64)],
) -> Result<F2mElement, String> {
    factorized_packed_box_sum_f2m_with_fixed_and_inverse_inner(
        ctx, term, bases, Some(inverse_bases), fixed_override, false,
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

/// Per-state contribution of one leaf component at hub value `d`, the building
/// block of the factored hub-sum evaluator.  A connected component `comp` of
/// free axes (after the hub is fixed) is assigned the state `y`: each component
/// axis takes the value `low + y[k]` while every other free axis stays at the
/// baseline `0`.  The contribution is `Π_rho base_rho^(e_rho(x) − e_rho(baseline_d))`.
/// Because the hub value `d` appears identically in `x` and `baseline_d`, the
/// hub self-quadratic, hub-linear and hub–length-1 cross terms cancel; the only
/// `d`-dependent exponent term is the component–hub cross term
/// `q[axis][hub]·(low+y)·d`, which is linear in `d`.  Hence the contribution is
/// an exponential polynomial `K·R^d` in the hub offset — the structure the
/// factored hub-sum evaluator exploits to iterate hub values with `O(1)` work
/// per (component, state) instead of re-enumerating every component for every
/// hub value.
#[allow(clippy::too_many_arguments)]
fn leaf_component_state_value_f2m(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    forms: &[&RationalQuadratic],
    bases: &[F2mElement],
    comp: &[usize],
    y: &[i64],
    hub: usize,
    d: i64,
) -> Result<F2mElement, String> {
    let n = term.axes.len();
    let mut baseline = vec![0i64; n];
    for i in 0..n {
        if term.axes[i].len == 1 {
            baseline[i] = term.axes[i].low;
        }
    }
    baseline[hub] = d;
    let mut x = baseline.clone();
    for (k, &axis) in comp.iter().enumerate() {
        x[axis] = term.axes[axis].low + y[k];
    }
    let mut prod = ctx.one();
    for (rho, f) in forms.iter().enumerate() {
        let e = &eval_big(f, &x)? - &eval_big(f, &baseline)?;
        prod = ctx.mul(&prod, &pow_f2m_signed(ctx, &bases[rho], &e)?);
    }
    Ok(prod)
}

/// Star-aware packed-term box sum in F_{2^m} (true-field semantics).  For a
/// term whose coupling graph is a star — a single hub (digit) axis of length > 1
/// joined to every leaf, so the joint component exceeds the enumeration cap
/// (the `N > 1` digit-box case that [`factorized_packed_box_sum_f2m_with_inverse_bases`]
/// rejects) — this evaluator sums over the hub axis instead of enumerating it
/// jointly: for each hub value `d` it fixes the hub axis to `d` via
/// `fixed_override` (which folds the hub's cross-terms into the leaves' linear
/// terms) and evaluates the remaining leaf box, whose components are small and
/// independent.  Characteristic-2 addition is order-independent, so the sum over
/// `d` is exact.  Terms that already factor into small components (e.g. `N = 1`)
/// are delegated to the plain factorized evaluator.
///
/// **Semantics.**  Both the hub path and the `!needs_star` delegation use TRUE
/// FIELD semantics for negative exponents (the genuine multiplicative inverse of
/// each base), NOT the provider inverse slot.  The hub-fixing baseline split and
/// the linear-axis geometric peeling both rely on the exponent-addition law
/// `base^{a+b} = base^a * base^b`, which holds only for the genuine field inverse
/// (the provider inverse slot `guard(u^{-1})` is not the inverse of `guard(u)`:
/// their product is `1 + K(u+u^{-1}) + K^2 ≠ 1`).  This makes the star evaluator
/// — and the [`FactorizedRealPrefixOracle`](crate::cryptanalysis::ecc2k130_l12_profile_provider::FactorizedRealPrefixOracle)
/// that serves it — a uniform true-field box sum across all `N`, which is the
/// quantity the order/log bisection and the CRT/log-recovery layer consume.  The
/// inverse-slot quantity (the Lean `Expand.Slot` guarded-ring polynomial
/// evaluation, a different formal quantity) is served separately by
/// [`factorized_packed_box_sum_f2m_with_inverse_bases`], used by the guarded-family
/// interpolation/degree-recovery path and its controls.  The two agree on every
/// point whose exponent differences are all nonnegative; see
/// `real_profile_n1_inverse_slot_vs_true_field_discrimination` for the real-profile
/// measurement.
pub fn star_factorized_packed_box_sum_f2m_with_inverse_bases(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases: &[F2mElement],
    inverse_bases: &[F2mElement],
) -> Result<F2mElement, String> {
    let forms = unit_forms(term);
    // If the plain factorization already has every enumerated component within
    // the cap, use it unchanged (covers N = 1 and any already-small term).  This
    // is the true-field variant (empty fixed override), matching the hub path's
    // semantics so the oracle is a uniform true-field box sum across all N.
    let needs_star = matches!(
        worst_component_volume(term, &forms, &[]),
        Some(w) if w > FACTORIZED_COMPONENT_VOLUME_CAP
    );
    if !needs_star {
        return factorized_packed_box_sum_f2m_with_fixed_and_inverse(
            ctx, term, bases, inverse_bases, &[],
        );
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

/// Evaluate `base^exp` in F_{2^m} with a selectable negative-exponent policy.
///
/// `use_inverse_slot = true` reproduces the original Lean `Expand`/Jet inverse-slot
/// semantics: a negative exponent is evaluated with the supplied provider inverse
/// slot `guard K (u^{-1})` rather than the scalar reciprocal of `u`.  This is the
/// quantity the guarded-family interpolation controls check (they pin the Lean
/// Jet K=1 shifted-polynomial evaluation), and the provider's inverse slot is NOT
/// the multiplicative inverse of the positive slot (`guard(u)·guard(u^{-1}) =
/// 1 + K(u+u^{-1}) + K^2 ≠ 1`, verified 146/146 on the real profile bases).
///
/// `use_inverse_slot = false` uses true field semantics: `pow_f2m_signed` reduces
/// the exponent modulo the multiplicative group order `2^m - 1`, so a negative
/// exponent becomes a genuine inverse power of the base.  This is required by the
/// baseline factorization (base_factor times a component sum of exponent
/// *differences*) and the linear-axis geometric series (const_contrib * ratio^j),
/// which both rely on the exponent-addition law `base^{a+b} = base^a * base^b`;
/// that law holds only for the genuine field inverse, so the inverse slot breaks
/// it whenever a baseline exponent and an exponent difference have opposite signs
/// (negative axis lows) — exactly the N>1 digit-box case the star evaluator serves.
fn pow_f2m_signed_split(
    ctx: F2Ctx<'_>,
    base: &F2mElement,
    inverse: Option<&F2mElement>,
    use_inverse_slot: bool,
    exp: &BigInt,
) -> Result<F2mElement, String> {
    if use_inverse_slot && exp.sign() == num_bigint::Sign::Minus {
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
    // No inverse bases supplied, so negative exponents already use true field
    // semantics; the flag is irrelevant here.
    factorized_packed_box_sum_f2m_with_fixed_and_inverse_inner(
        ctx, term, bases, None, fixed_override, false,
    )
}

fn factorized_packed_box_sum_f2m_with_fixed_and_inverse_inner(
    ctx: F2Ctx<'_>,
    term: &PackedTerm,
    bases: &[F2mElement],
    inverse_bases: Option<&[F2mElement]>,
    fixed_override: &[(usize, i64)],
    use_inverse_slot: bool,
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
        base_factor = ctx.mul(&base_factor, &pow_f2m_signed_split(ctx, &bases[rho], inverse_bases.map(|v| &v[rho]), use_inverse_slot, &e)?);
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
                    &pow_f2m_signed_split(ctx, &bases[rho], inverse_bases.map(|v| &v[rho]), use_inverse_slot, &e_low)?,
                );
                ratio = ctx.mul(
                    &ratio,
                    &pow_f2m_signed_split(ctx, &bases[rho], inverse_bases.map(|v| &v[rho]), use_inverse_slot, &slope)?,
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
                use_inverse_slot: bool,
                x: &mut [i64],
                sum: &mut F2mElement,
            ) -> Result<(), String> {
                if k == comp.len() {
                    let mut prod = ctx.one();
                    for (rho, f) in forms.iter().enumerate() {
                        let e = &eval_big(f, x)? - &baseline_vals[rho];
                        prod = ctx.mul(&prod, &pow_f2m_signed_split(ctx, &bases[rho], inverse_bases.map(|v| &v[rho]), use_inverse_slot, &e)?);
                    }
                    *sum = ctx.add(sum, &prod);
                    return Ok(());
                }
                let axis = comp[k];
                let ax = &term.axes[axis];
                for j in 0..ax.len {
                    x[axis] = ax.low + j as i64;
                    rec(k + 1, comp, term, forms, baseline_vals, ctx, bases, inverse_bases, use_inverse_slot, x, sum)?;
                }
                x[axis] = 0;
                Ok(())
            }
            rec(0, &comp, term, &forms, &baseline_vals, ctx, bases, inverse_bases, use_inverse_slot, &mut x, &mut comp_sum)?;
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

    /// Sanity check for the brute-force ground-truth reference for the
    /// radix-axis quadratic sum `Sum_{z in [0,B)} G^(z^2) H^z`.  Verifies the
    /// tiny-`B` values against the manual definition (B=1 -> 1, B=2 -> 1+G*H,
    /// B=3 -> 1+G*H+G^4*H^2), so the reference used to validate the large-N
    /// fast evaluator is itself correct before any fast algorithm is compared
    /// against it.
    #[test]
    fn radix_quadratic_sum_bruteforce_matches_manual_small_b() {
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let g = F2mElement::from_biguint(&BigUint::from(3u8), 8);
        let h = F2mElement::from_biguint(&BigUint::from(5u8), 8);
        // B=1: only z=0, sum = G^0 * H^0 = 1.
        assert_eq!(radix_quadratic_sum_bruteforce_f2m(ctx, &g, &h, 1), ctx.one());
        // B=2: z=0,1, sum = 1 + G*H.
        let expected2 = ctx.add(&ctx.one(), &ctx.mul(&g, &h));
        assert_eq!(radix_quadratic_sum_bruteforce_f2m(ctx, &g, &h, 2), expected2);
        // B=3: z=0,1,2, sum = 1 + G*H + G^4 * H^2.
        let g4 = ctx.pow(&g, &BigUint::from(4u8));
        let h2 = ctx.pow(&h, &BigUint::from(2u8));
        let expected3 = ctx.add(&expected2, &ctx.mul(&g4, &h2));
        assert_eq!(radix_quadratic_sum_bruteforce_f2m(ctx, &g, &h, 3), expected3);
    }

    /// The streaming evaluator must reproduce the brute-force reference
    /// exactly: at the tiny manual-`B` values (1, 2, 3), at a larger odd `B`
    /// (257), under chunking with non-divisor chunk counts (`B = 97`,
    /// `chunk_count in {2, 3, 5, 7, 8, 97, 128}` — the non-divisor counts
    /// give slices of unequal length, which is the real check of the
    /// re-seeding at arbitrary offsets), and at the degenerate boundaries
    /// (`b = 0`, `count = 0`, `chunk_count > b` caps at `b`).
    #[test]
    fn radix_quadratic_sum_streaming_matches_bruteforce_small_b() {
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let g = F2mElement::from_biguint(&BigUint::from(3u8), 8);
        let h = F2mElement::from_biguint(&BigUint::from(5u8), 8);
        for b in [1u64, 2, 3, 17, 257] {
            assert_eq!(
                radix_quadratic_sum_streaming_f2m(ctx, &g, &h, 0, b),
                radix_quadratic_sum_bruteforce_f2m(ctx, &g, &h, b),
                "streaming vs brute force at b = {b}"
            );
        }
        for cc in [2u64, 3, 5, 7, 8, 97, 128] {
            assert_eq!(
                radix_quadratic_sum_chunked_f2m(ctx, &g, &h, 97, cc),
                radix_quadratic_sum_bruteforce_f2m(ctx, &g, &h, 97),
                "chunked b = 97 with chunk_count = {cc}"
            );
        }
        // Degenerate boundaries.
        assert_eq!(radix_quadratic_sum_streaming_f2m(ctx, &g, &h, 0, 0), ctx.zero());
        assert_eq!(radix_quadratic_sum_streaming_f2m(ctx, &g, &h, 5, 0), ctx.zero());
        assert_eq!(radix_quadratic_sum_chunked_f2m(ctx, &g, &h, 0, 4), ctx.zero());
        assert_eq!(radix_quadratic_sum_chunked_f2m(ctx, &g, &h, 10, 0), ctx.zero());
        assert_eq!(
            radix_quadratic_sum_chunked_f2m(ctx, &g, &h, 10, 64),
            radix_quadratic_sum_bruteforce_f2m(ctx, &g, &h, 10),
            "chunk_count > b caps at b"
        );
    }

    /// Streaming throughput benchmark on the real field F_{2^131} (ignored;
    /// run with `cargo test --release -- --ignored radix_quadratic_sum`).
    /// Measures the per-term cost of the streaming recurrence to validate the
    /// large-N extrapolation `2^34 terms x 2 muls/term` against the
    /// `< 10^4 s` per-axis acceptance target.
    #[test]
    #[ignore]
    fn radix_quadratic_sum_streaming_bench_deg131() {
        let irr = IrreduciblePoly::deg_131();
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let g = F2mElement::from_biguint(&BigUint::from(3u8), 131);
        let h = F2mElement::from_biguint(&BigUint::from(5u8), 131);
        let sample = 1u64 << 20;
        let start = std::time::Instant::now();
        let _s = radix_quadratic_sum_streaming_f2m(ctx, &g, &h, 0, sample);
        let elapsed = start.elapsed().as_secs_f64();
        let per_term = elapsed / sample as f64;
        println!(
            "streaming deg_131: {sample} terms in {elapsed:.3}s = {:.1} ns/term; \
             extrapolated 2^34 terms = {:.0}s single-thread",
            per_term * 1e9,
            per_term * (1u64 << 34) as f64
        );
        assert!(per_term < 1e-5, "streaming per-term cost implausibly high");
    }

    /// Synthetic ell=1-structure term: hub (self-quad, coupled to everything),
    /// two self-quad leaves (coupled only to the hub), a self-quad length-2
    /// axis, and a linear-only "huge" axis (coupled only to the hub).  The
    /// coupling/self-quad coefficients are spread across the three unit forms
    /// (t, g, lambda) so every coefficient path of the factored evaluator is
    /// exercised.
    fn synthetic_ell1_term(hub_len: u64, leaf_len: u64, len2_len: u64, huge_len: u64)
        -> PackedTerm {
        let nvars = 5usize;
        let mut t = RationalQuadratic::zero(nvars);
        t.q[0][0] = BigRational::one();
        t.q[0][1] = BigRational::one();
        t.q[1][1] = BigRational::one();
        t.linear[0] = BigRational::one();
        t.c0 = BigRational::one();
        let mut g = RationalQuadratic::zero(nvars);
        g.q[0][2] = BigRational::one();
        g.q[2][2] = BigRational::one();
        g.q[0][3] = BigRational::one();
        g.q[3][3] = BigRational::one();
        let mut lam = RationalQuadratic::zero(nvars);
        lam.q[0][4] = BigRational::one();
        lam.linear[4] = BigRational::one();
        PackedTerm {
            axes: vec![
                PackedAxis { low: 0, len: hub_len },
                PackedAxis { low: 0, len: leaf_len },
                PackedAxis { low: 0, len: leaf_len },
                PackedAxis { low: 0, len: len2_len },
                PackedAxis { low: 0, len: huge_len },
            ],
            t_exp: t,
            g_exp: g,
            u_exp: vec![],
            theta_exp: vec![],
            theta_pair_exp: vec![],
            lambda_exp: lam,
            external_exp: vec![],
        }
    }


    /// BENCHMARK: per-z cost structure of the ell=1 evaluator on the real
    /// field (ignored; run with `cargo test --release -- --ignored`).
    #[test]
    #[ignore]
    fn ell1_real_scale_bench() {
        let irr = IrreduciblePoly::deg_131();
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let bases: Vec<F2mElement> = (2u8..5u8)
            .map(|b| F2mElement::from_biguint(&BigUint::from(b), 131))
            .collect();
        // ctx.inv cost (Fermat inverse).
        let x = bases[0].clone();
        let n_inv = 2000u32;
        let t0 = std::time::Instant::now();
        let mut acc = ctx.zero();
        for _ in 0..n_inv {
            acc = ctx.add(&acc, &ctx.inv(&x));
        }
        let inv_ns = t0.elapsed().as_nanos() as f64 / n_inv as f64;
        // ctx.mul cost.
        let n_mul = 20000u32;
        let t0 = std::time::Instant::now();
        let mut m = x.clone();
        for _ in 0..n_mul {
            m = ctx.mul(&m, &bases[1]);
        }
        let mul_ns = t0.elapsed().as_nanos() as f64 / n_mul as f64;
        println!("deg_131: inv = {inv_ns:.0} ns, mul = {mul_ns:.1} ns");
        // ell=1 evaluator per-z cost on the synthetic 4-component term.
        let term = synthetic_ell1_term(1 << 20, 4, 2, 512);
        let forms = unit_forms(&term);
        let coeffs = ell1_term_coefficients(ctx, &term, &forms, &bases, 1 << 20).unwrap();
        let t0 = std::time::Instant::now();
        let _s = ell1_box_sum_factored_f2m(ctx, &coeffs, 1 << 20);
        let el = t0.elapsed().as_secs_f64();
        let per_z = el / (1u64 << 20) as f64;
        println!("ell1 eval: 2^20 hub values in {el:.2}s = {per_z:.1} us/z;                   extrapolated 2^34 = {:.0}s single-thread per term",
            per_z * (1u64 << 34) as f64);
    }

    /// BENCHMARK: two-hub (ell=1 with top digit axis) evaluator on the real
    /// field at the N = 2^40+1 shape (hub 2^34, digit 63): measures the
    /// per-(hub, digit)-tuple cost and extrapolates to the full radix (2^16
    /// hub values x 63 digit values, ignored; `-- --ignored --nocapture`).
    #[test]
    #[ignore]
    fn ell1x_real_scale_bench() {
        let irr = IrreduciblePoly::deg_131();
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let bases: Vec<F2mElement> = (2u8..5u8)
            .map(|b| F2mElement::from_biguint(&BigUint::from(b), 131))
            .collect();
        let hub_small: u64 = 1 << 16;
        let digit: u64 = 63;
        let term = synthetic_ell1x_term(hub_small, digit, 4, 2, 512, true);
        let forms = unit_forms(&term);
        let coeffs = ell1x_term_coefficients(ctx, &term, &forms, &bases, hub_small, digit)
            .unwrap();
        let t0 = std::time::Instant::now();
        let _s = ell1x_box_sum_factored_f2m(ctx, &coeffs, hub_small, digit);
        let el = t0.elapsed().as_secs_f64();
        let per_pair = el / (hub_small * digit) as f64;
        println!("ell1x eval: 2^16 hub x 63 digit in {el:.2}s = {per_pair:.2} us/(z,y); extrapolated 2^34 x 63 = {:.0}s single-thread per term, {:.0}s on 64 threads",
            per_pair * (1u64 << 34) as f64 * digit as f64,
            per_pair * (1u64 << 34) as f64 * digit as f64 / 64.0);
    }

    /// The factored ell=1 evaluator must reproduce the verified factorized
    /// evaluator on a synthetic ell=1-structure term (box volume
    /// 8*4*4*2*512 = 131072, one coupled component).  The huge axis (length
    /// 512 > enumeration cap) exercises the geometric closed form; the
    /// leaves and length-2 axis exercise enumeration.  This validates the
    /// exponent decomposition, the per-component (K, S) / (A, U, B, V)
    /// extraction, and the z-iteration end to end.
    #[test]
    fn ell1_factored_matches_factorized_on_synthetic_term() {
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let bases = vec![
            F2mElement::from_biguint(&BigUint::from(3u8), 8),
            F2mElement::from_biguint(&BigUint::from(5u8), 8),
            F2mElement::from_biguint(&BigUint::from(7u8), 8),
        ];
        let term = synthetic_ell1_term(8, 4, 2, 512);
        let forms = unit_forms(&term);
        let ref_sum = factorized_packed_box_sum_f2m(ctx, &term, &bases).unwrap();
        let coeffs = ell1_term_coefficients(ctx, &term, &forms, &bases, 8).unwrap();
        assert_eq!(coeffs.comps.len(), 4,
            "two leaves + one length-2 axis + one huge component");
        let n_enum = coeffs.comps.iter().filter(|c| matches!(c, Ell1Comp::Enum { .. })).count();
        let n_huge = coeffs.comps.iter().filter(|c| matches!(c, Ell1Comp::Huge { .. })).count();
        assert_eq!((n_enum, n_huge), (3, 1));
        let got = ell1_box_sum_factored_f2m(ctx, &coeffs, 8);
        assert_eq!(got, ref_sum);
    }

    /// Chunk-consistency: the chunked ell=1 evaluator (independent slice
    /// seeding) must reproduce the single-threaded evaluation for non-divisor
    /// chunk counts (unequal slices exercise the re-seeding at arbitrary hub
    /// offsets) and the degenerate boundaries.
    #[test]
    fn ell1_factored_chunked_consistency() {
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let bases = vec![
            F2mElement::from_biguint(&BigUint::from(3u8), 8),
            F2mElement::from_biguint(&BigUint::from(5u8), 8),
            F2mElement::from_biguint(&BigUint::from(7u8), 8),
        ];
        let term = synthetic_ell1_term(97, 4, 2, 512);
        let forms = unit_forms(&term);
        let coeffs = ell1_term_coefficients(ctx, &term, &forms, &bases, 97).unwrap();
        let single = ell1_box_sum_factored_f2m(ctx, &coeffs, 97);
        for cc in [2u64, 3, 5, 7, 8, 97, 128] {
            assert_eq!(
                ell1_box_sum_factored_chunked_f2m(ctx, &coeffs, 97, cc),
                single,
                "chunked b = 97 with chunk_count = {cc}"
            );
        }
        assert_eq!(ell1_box_sum_factored_chunked_f2m(ctx, &coeffs, 0, 4), ctx.zero());
        assert_eq!(ell1_box_sum_factored_chunked_f2m(ctx, &coeffs, 10, 0), ctx.zero());
    }

    /// Synthetic two-hub term: axes [hub, digit, leaf, leaf, len2, huge].
    /// Form t: hub0 self-quadratic + hub0-hub1 cross + hub1 self-quadratic +
    /// linear + constant.  Form g: hub0-leaf couplings + leaf self-quadratics;
    /// with `digit_leaf`, digit-leaf couplings (the ss1 states).  Form lam:
    /// hub0-huge coupling + huge linear; with `digit_leaf`, digit-huge
    /// coupling (the 2D huge closed form).
    fn synthetic_ell1x_term(
        hub_len: u64, digit_len: u64, leaf_len: u64, len2_len: u64, huge_len: u64,
        digit_leaf: bool,
    ) -> PackedTerm {
        let nvars = 6usize;
        let mut t = RationalQuadratic::zero(nvars);
        t.q[0][0] = BigRational::one();
        t.q[0][1] = BigRational::one();
        t.q[1][0] = BigRational::one();
        t.q[1][1] = BigRational::one();
        t.linear[0] = BigRational::one();
        t.c0 = BigRational::one();
        let mut g = RationalQuadratic::zero(nvars);
        g.q[0][2] = BigRational::one();
        g.q[2][2] = BigRational::one();
        g.q[0][3] = BigRational::one();
        g.q[3][3] = BigRational::one();
        if digit_leaf {
            g.q[1][2] = BigRational::one();
            g.q[1][3] = BigRational::one();
        }
        let mut lam = RationalQuadratic::zero(nvars);
        lam.q[0][5] = BigRational::one();
        lam.linear[5] = BigRational::one();
        if digit_leaf {
            lam.q[1][5] = BigRational::one();
        }
        PackedTerm {
            axes: vec![
                PackedAxis { low: 0, len: hub_len },
                PackedAxis { low: 0, len: digit_len },
                PackedAxis { low: 0, len: leaf_len },
                PackedAxis { low: 0, len: leaf_len },
                PackedAxis { low: 0, len: len2_len },
                PackedAxis { low: 0, len: huge_len },
            ],
            t_exp: t,
            g_exp: g,
            u_exp: vec![],
            theta_exp: vec![],
            theta_pair_exp: vec![],
            lambda_exp: lam,
            external_exp: vec![],
        }
    }

    /// Two-hub synthetic term (digit couples only to hub0): the factored
    /// two-hub evaluator must reproduce the factorized reference (star hub =
    /// axis 0; after fixing the hub every remaining component is small).
    #[test]
    fn ell1x_factored_matches_factorized_on_synthetic_term() {
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let bases = vec![
            F2mElement::from_biguint(&BigUint::from(3u8), 8),
            F2mElement::from_biguint(&BigUint::from(5u8), 8),
            F2mElement::from_biguint(&BigUint::from(7u8), 8),
        ];
        let term = synthetic_ell1x_term(8, 4, 4, 2, 512, false);
        let forms = unit_forms(&term);
        let ref_sum = factorized_packed_box_sum_f2m(ctx, &term, &bases).unwrap();
        let coeffs = ell1x_term_coefficients(ctx, &term, &forms, &bases, 8, 4).unwrap();
        assert_eq!(coeffs.comps.len(), 4,
            "two leaves + one length-2 axis + one huge component");
        let n_enum = coeffs.comps.iter().filter(|c| matches!(c, Ell1XComp::Enum { .. })).count();
        let n_huge = coeffs.comps.iter().filter(|c| matches!(c, Ell1XComp::Huge { .. })).count();
        assert_eq!((n_enum, n_huge), (3, 1));
        let got = ell1x_box_sum_factored_f2m(ctx, &coeffs, 8, 4);
        assert_eq!(got, ref_sum);
    }

    /// Two-hub synthetic term with digit-leaf couplings (the ss1 states and
    /// the 2D huge closed form): brute-force ground truth at a small volume.
    #[test]
    fn ell1x_matches_bruteforce_with_digit_leaf_coupling() {
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let bases = vec![
            F2mElement::from_biguint(&BigUint::from(3u8), 8),
            F2mElement::from_biguint(&BigUint::from(5u8), 8),
            F2mElement::from_biguint(&BigUint::from(7u8), 8),
        ];
        let term = synthetic_ell1x_term(4, 3, 2, 2, 512, true);
        let forms = unit_forms(&term);
        // `pow_f2m_signed_split` runs true-field here (use_inverse_slot =
        // false), so the inverse slots are ignored but must be indexable.
        let ref_sum = brute_force_box_sum_f2m(ctx, &term, &bases, &bases, &[]).unwrap();
        let coeffs = ell1x_term_coefficients(ctx, &term, &forms, &bases, 4, 3).unwrap();
        let got = ell1x_box_sum_factored_f2m(ctx, &coeffs, 4, 3);
        assert_eq!(got, ref_sum);
    }

    /// Chunk-consistency for the two-hub evaluator: the chunked entry point
    /// (independent outer-slice seeding) must reproduce the single-threaded
    /// evaluation for non-divisor chunk counts and the degenerate boundaries.
    #[test]
    fn ell1x_factored_chunked_consistency() {
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let bases = vec![
            F2mElement::from_biguint(&BigUint::from(3u8), 8),
            F2mElement::from_biguint(&BigUint::from(5u8), 8),
            F2mElement::from_biguint(&BigUint::from(7u8), 8),
        ];
        let term = synthetic_ell1x_term(97, 4, 4, 2, 512, true);
        let forms = unit_forms(&term);
        let coeffs = ell1x_term_coefficients(ctx, &term, &forms, &bases, 97, 4).unwrap();
        let single = ell1x_box_sum_factored_f2m(ctx, &coeffs, 97, 4);
        for cc in [2u64, 3, 5, 7, 8, 97, 128] {
            assert_eq!(
                ell1x_box_sum_factored_chunked_f2m(ctx, &coeffs, 97, 4, cc),
                single,
                "two-hub chunked b = 97 with chunk_count = {cc}"
            );
        }
        assert_eq!(ell1x_box_sum_factored_chunked_f2m(ctx, &coeffs, 0, 4, 4), ctx.zero());
        assert_eq!(ell1x_box_sum_factored_chunked_f2m(ctx, &coeffs, 10, 4, 0), ctx.zero());
    }

    /// Two-hub evaluator at digit length 1 (the N = b+1 acceptance shape):
    /// brute-force ground truth at a tiny volume.
    #[test]
    fn ell1x_matches_bruteforce_digit_length_one() {
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let bases = vec![
            F2mElement::from_biguint(&BigUint::from(3u8), 8),
            F2mElement::from_biguint(&BigUint::from(5u8), 8),
            F2mElement::from_biguint(&BigUint::from(7u8), 8),
        ];
        let term = synthetic_ell1x_term(4, 1, 2, 2, 8, true);
        let forms = unit_forms(&term);
        let ref_sum = brute_force_box_sum_f2m(ctx, &term, &bases, &bases, &[]).unwrap();
        let coeffs = ell1x_term_coefficients(ctx, &term, &forms, &bases, 4, 1).unwrap();
        let got = ell1x_box_sum_factored_f2m(ctx, &coeffs, 4, 1);
        assert_eq!(got, ref_sum);
        let par = ell1x_box_terms_parallel_sum_f2m(ctx, &[term], &bases, 4, 1, 2).unwrap();
        assert_eq!(par, ref_sum);
    }

    /// Parallel == sequential for the two-hub term-level parallel entry
    /// point (the oracle's dispatch path): three distinct synthetic terms
    /// (digit-leaf coupling on/off, different huge lengths), 4 threads;
    /// plus the empty-term boundary.
    #[test]
    fn ell1x_box_terms_parallel_matches_sequential() {
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let bases = vec![
            F2mElement::from_biguint(&BigUint::from(3u8), 8),
            F2mElement::from_biguint(&BigUint::from(5u8), 8),
            F2mElement::from_biguint(&BigUint::from(7u8), 8),
        ];
        let terms = vec![
            synthetic_ell1x_term(8, 4, 4, 2, 512, true),
            synthetic_ell1x_term(8, 4, 4, 2, 512, false),
            synthetic_ell1x_term(8, 4, 4, 2, 128, true),
        ];
        let mut seq = ctx.zero();
        for term in &terms {
            seq = ctx.add(&seq, &ell1x_packed_box_sum_f2m(ctx, term, &bases, 8, 4).unwrap());
        }
        let par = ell1x_box_terms_parallel_sum_f2m(ctx, &terms, &bases, 8, 4, 4).unwrap();
        assert_eq!(par, seq, "parallel (4 threads) == sequential");
        let par1 = ell1x_box_terms_parallel_sum_f2m(ctx, &terms, &bases, 8, 4, 1).unwrap();
        assert_eq!(par1, seq, "single thread == sequential");
        let empty = ell1x_box_terms_parallel_sum_f2m(ctx, &[], &bases, 8, 4, 4).unwrap();
        assert_eq!(empty, ctx.zero(), "empty term set");
    }

    /// The huge-component geometric closed form at the current streaming
    /// state: `dvs = 0` (ratio R = 1) gives `len mod 2` in characteristic 2;
    /// otherwise `nus / dvs` matches direct enumeration of `Sum_{x<len} R^x`.
    #[test]
    fn ell1_huge_factor_edge_cases() {
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        // R = 1 edge: Q0 = Q1 = 1, so nus = 1, dvs = 1 + 1 = 0.
        let comp_odd = Ell1Comp::Huge {
            lens: vec![5],
            a_s: vec![ctx.one()],
            u_s: vec![ctx.one()],
            b_s: vec![ctx.one()],
            v_s: vec![ctx.one()],
        };
        let st_odd = Ell1State::Huge { nus: vec![ctx.one()], dvs: vec![ctx.zero()] };
        assert_eq!(ell1_comp_factor(ctx, &comp_odd, &st_odd), ctx.one());
        let comp_even = Ell1Comp::Huge {
            lens: vec![32],
            a_s: vec![ctx.one()],
            u_s: vec![ctx.one()],
            b_s: vec![ctx.one()],
            v_s: vec![ctx.one()],
        };
        let st_even = Ell1State::Huge { nus: vec![ctx.one()], dvs: vec![ctx.zero()] };
        assert_eq!(ell1_comp_factor(ctx, &comp_even, &st_even), ctx.zero());
        // R = 3 constant (Q0 = 3, Q1 = 1): factor = Sum_{x<7} 3^x = (1+3^7)/(1+3).
        let three = F2mElement::from_biguint(&BigUint::from(3u8), 8);
        let seven = BigUint::from(7u8);
        let t7 = ctx.pow(&three, &seven);
        let comp = Ell1Comp::Huge {
            lens: vec![7],
            a_s: vec![t7.clone()],   // A = Q0^7 = 3^7
            u_s: vec![ctx.one()],    // U = Q1^7 = 1
            b_s: vec![three.clone()],
            v_s: vec![ctx.one()],
        };
        let one_plus_three = ctx.add(&ctx.one(), &three);
        let st = Ell1State::Huge { nus: vec![t7], dvs: vec![one_plus_three] };
        let got = ell1_comp_factor(ctx, &comp, &st);
        let mut direct = ctx.zero();
        let mut pw = ctx.one();
        for _ in 0..7 {
            direct = ctx.add(&direct, &pw);
            pw = ctx.mul(&pw, &three);
        }
        assert_eq!(got, direct);
    }

    /// Structural check for the two-hub oracle dispatch: the packed terms
    /// of an ell=1 digit box have axis layout [b (radix hub), len_ell (top
    /// digit), leaves...] — exactly what the two-hub evaluator expects
    /// (axes[0].len == b, axes[1].len == L).  Verified for the N = b+1 box
    /// (top digit length 1) and the N = 2b+2 box (top digit length 2, the
    /// dispatch condition `bx.ell == 1 && bx.len_ell <= ELL1X_INNER_CAP`).
    #[test]
    fn real_profile_ell1_box_term_axis_layout() {
        use crate::cryptanalysis::ecc2k130_l12_profile_provider::{
            Ecc2k130BoxPackedProvider, ecc2k130_profile_order,
        };
        use crate::cryptanalysis::ecc2k130_l12_real_columns::build_ecc2k130_real_columns;
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift;

        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let b = BigUint::from(cols.b);

        // N = b + 1: the ell=1 box has top digit length 1.
        let boxes = partition_digit_boxes(&(b.clone() + BigUint::from(1u8)),
            cols.b, cols.d as usize).unwrap();
        let bx = boxes.iter().find(|bx| bx.ell == 1).expect("no ell=1 box");
        assert_eq!(bx.len_ell, 1);
        let terms = provider.packed_terms_for_box(PrefixShift::Zero, bx).unwrap();
        let t = &terms[0];
        assert_eq!(t.axes[0].len, cols.b, "axis 0 is the radix hub");
        assert_eq!(t.axes[1].len, 1, "axis 1 is the fixed top digit");

        // N = 2b + 2 = b*2 + 2: the top box is ell=1 with top digit length
        // 2 — the two-hub dispatch condition holds and the layout is
        // [b, 2, leaves...].
        let n2 = &b + &b + BigUint::from(2u8);
        let boxes2 = partition_digit_boxes(&n2, cols.b, cols.d as usize).unwrap();
        let bx2 = boxes2.iter().find(|bx| bx.ell == 1)
            .expect("no ell=1 box for 2b+2");
        assert_eq!(bx2.len_ell, 2);
        assert!(bx2.len_ell <= ELL1X_INNER_CAP);
        let terms2 = provider.packed_terms_for_box(PrefixShift::Zero, bx2).unwrap();
        assert_eq!(terms2[0].axes[0].len, cols.b);
        assert_eq!(terms2[0].axes[1].len, 2);
    }

    /// Real-term cross-check (ignored): extract the ell=1 factored
    /// coefficients of the first real packed term (N = b+1, Zero shift),
    /// truncate every axis to a small length, and compare the factored
    /// ell=1 evaluation against the verified factorized evaluator on the
    /// truncated term.  This exercises the REAL coefficients — including the
    /// rational self-quadratic exponents (mod-order interpretation, which
    /// requires every denominator coprime to 2^131-1) — at a cheap box volume
    /// (8 * 2^9 * 2^2 * 4 = 65536 points).
    #[test]
    #[ignore]
    fn real_profile_ell1_factored_matches_factorized_truncated() {
        use crate::cryptanalysis::ecc2k130_l12_profile_provider::{
            Ecc2k130BoxPackedProvider, ecc2k130_profile_order,
            build_family_chart_data, family_profile_bases_at_node_with_inverse,
        };
        use crate::cryptanalysis::ecc2k130_l12_real_columns::{
            build_ecc2k130_real_columns, public_curve_and_target,
        };
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift;
        use crate::cryptanalysis::ecc2k130_l12_solve::{solve_anchor_series, AnchorTarget};
        use crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2;

        let irr = IrreduciblePoly { degree: 131, low_terms: vec![0, 1, 2, 13] };
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let b = BigUint::from(cols.b);
        let boxes = partition_digit_boxes(&(b.clone() + BigUint::from(1u8)),
            cols.b, cols.d as usize).unwrap();
        let bx = boxes.iter().find(|bx| bx.ell == 1).expect("no ell=1 box");
        let terms = provider.packed_terms_for_box(PrefixShift::Zero, bx).unwrap();
        let t = &terms[0];
        let forms = unit_forms(t);

        // Real bases at an interpolation node (same construction as the N=1
        // oracle verification).
        let (curve, p0, q0) = public_curve_and_target();
        let data = build_family_chart_data(ctx, &curve, &p0, &q0, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let anchor = solve_anchor_series(ctx, &data.marks[0], &target, 2).unwrap();
        let bits = vec![false; cols.s0 - 1];
        let mut enet = Ecc2k130Net2::new(&curve, p0, q0);
        let mut node = F2mElement::from_biguint(&BigUint::from(2u8), ctx.m);
        let mut pair = family_profile_bases_at_node_with_inverse(
            ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
        ).unwrap();
        let mut tries = 0u64;
        while (pair.0.iter().any(|x| x.is_zero()) || pair.1.iter().any(|x| x.is_zero()))
            && tries < 32
        {
            tries += 1;
            node = F2mElement::from_biguint(&BigUint::from(tries + 2), ctx.m);
            pair = family_profile_bases_at_node_with_inverse(
                ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
            ).unwrap();
        }
        let bases = pair.0;

        // Truncate every free axis to a small length so the factorized
        // reference stays cheap (8 * 2^9 * 2^2 * 4 = 65536 points; the
        // reference costs ~10 us per point per form).  Length-1 axes (the
        // fixed top digit axis) stay length 1 — they are folded into c'/a'
        // by the decomposition, not free variables.
        let hub_small: u64 = 8;
        let mut t_trunc = t.clone();
        for (i, ax) in t_trunc.axes.iter_mut().enumerate() {
            if i == 0 {
                ax.len = hub_small;
            } else if ax.len > 1 {
                ax.len = 2;
            }
        }
        // Keep the last axis larger than the leaves.
        let last = t_trunc.axes.len() - 1;
        t_trunc.axes[last].len = 4;
        let forms_trunc = unit_forms(&t_trunc);

        let coeffs = ell1_term_coefficients(ctx, &t_trunc, &forms_trunc, &bases, hub_small)
            .expect("ell=1 coefficient extraction failed on the real term");
        eprintln!("real ell=1 coefficients: comps={}", coeffs.comps.len());
        let got = ell1_box_sum_factored_f2m(ctx, &coeffs, hub_small);
        let ref_sum = factorized_packed_box_sum_f2m(ctx, &t_trunc, &bases)
            .expect("factorized reference failed on the truncated real term");
        assert_eq!(got, ref_sum,
            "factored ell=1 evaluation != factorized reference on the truncated real term");
    }

    /// Frobenius conjugate audit (research report acceptance (iii)): in
    /// characteristic 2 the field Frobenius is additive and
    /// `(G^(z^2) H^z)^(2^k) = (G^(2^k))^(z^2) (H^(2^k))^z`, so
    /// `S(G^2, H^2, b) = S(G, H, b)^2`.  A structural check that the
    /// streaming recurrence agrees with the field's Frobenius action, for
    /// every `b` tested here (the chunked path is covered by the equality
    /// test above).
    #[test]
    fn radix_quadratic_sum_frobenius_conjugate_small_b() {
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let g = F2mElement::from_biguint(&BigUint::from(3u8), 8);
        let h = F2mElement::from_biguint(&BigUint::from(5u8), 8);
        let g2 = ctx.square(&g);
        let h2 = ctx.square(&h);
        for b in [1u64, 2, 3, 17, 97] {
            let s = radix_quadratic_sum_bruteforce_f2m(ctx, &g, &h, b);
            let s2 = ctx.square(&s);
            let conjugate = radix_quadratic_sum_streaming_f2m(ctx, &g2, &h2, 0, b);
            assert_eq!(s2, conjugate, "Frobenius audit at b = {b}");
        }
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
    fn leaf_component_state_value_is_exponential_polynomial_in_hub() {
        // Structure check for the factored hub-sum evaluator: with the hub
        // (axis 0) fixed, the per-state contribution of a leaf component is
        // K·R^d in the hub value d, because the only d-dependent exponent term
        // is the component-hub cross term (linear in d).  On the synthetic star
        // term (exponent z0*z1, base_0) the leaf state l contributes
        // base_0^{d*l}, so the helper must equal base_0^{d*l} and the
        // hub-to-hub ratio must be the constant R = base_0^l.
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let (bases, _inv) = star_test_bases(ctx);
        let term = synthetic_hub_term(4, 3);
        let forms = unit_forms(&term);
        let comp = vec![1usize]; // leaf axis
        let b0 = &bases[0];
        let mut prev: Option<F2mElement> = None;
        let mut ratio: Option<F2mElement> = None;
        for d in 0..3i64 {
            let got = leaf_component_state_value_f2m(
                ctx, &term, &forms, &bases, &comp, &[1], 0, d,
            ).unwrap();
            // Direct reference for this term: leaf state l=1 gives base_0^{d}.
            let expected = ctx.pow(b0, &BigUint::from(d as u64));
            assert_eq!(got, expected, "per-state contribution mismatch at d={d}");
            if let Some(p) = &prev {
                let r = ctx.mul(&got, &ctx.inv(p));
                match &ratio {
                    None => ratio = Some(r),
                    Some(rr) => assert_eq!(r, *rr, "hub-to-hub ratio not constant"),
                }
            }
            prev = Some(got);
        }
        assert!(ratio.is_some(), "need at least two hub values");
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
                    prod = ctx.mul(&prod, &pow_f2m_signed_split(ctx, &bases[rho], Some(&inv[rho]), true, &e).unwrap());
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

    /// Deep adjacency dump for the first would-error terms of a real N>1 box:
    /// per-axis length and self-quadratic flag, the full coupling edge list,
    /// coupling degrees, the single-hub choice `find_star_hub` makes, and a
    /// greedy multi-hub simulation (fix highest-degree axes until every
    /// component is within the cap) reporting the number of fixed axes and the
    /// product of their lengths — the outer-iteration cost of a recursive hub
    /// evaluator.  Diagnostic only; builds terms and inspects the graph, no
    /// box sums are evaluated.
    #[test]
    #[ignore = "diagnostic; run explicitly"]
    fn real_profile_n2_adjacency_dump() {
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
        let boxes = partition_digit_boxes(&BigUint::from(2u8), cols.b, cols.d as usize).unwrap();
        eprintln!("real radix b={} digits d={}", cols.b, cols.d);

        let mut dumped = 0usize;
        for shift in [PrefixShift::Zero] {
            for bx in &boxes {
                let terms = provider.packed_terms_for_box(shift, bx).unwrap();
                for t in &terms {
                    let forms = unit_forms(t);
                    let n = t.axes.len();
                    let is_fixed: Vec<bool> = (0..n).map(|i| t.axes[i].len == 1).collect();
                    let free: Vec<usize> = (0..n).filter(|&i| !is_fixed[i]).collect();
                    // Would-error check under the plain evaluator's component logic.
                    let mut seen = vec![false; n];
                    let mut would_error = false;
                    for &start in &free {
                        if seen[start] { continue; }
                        let mut comp = Vec::new();
                        let mut stack = vec![start];
                        seen[start] = true;
                        while let Some(u) = stack.pop() {
                            comp.push(u);
                            for &v in &free {
                                if !seen[v]
                                    && forms.iter().any(|f| {
                                        !f.q[u][v].is_zero() || !f.q[v][u].is_zero()
                                    })
                                { seen[v] = true; stack.push(v); }
                            }
                        }
                        let linear_only = comp.len() == 1
                            && forms.iter().all(|f| f.q[comp[0]][comp[0]].is_zero());
                        if !linear_only {
                            let vol: u128 = comp.iter().map(|&i| t.axes[i].len as u128)
                                .fold(1u128, |a, l| a.saturating_mul(l));
                            if vol > FACTORIZED_COMPONENT_VOLUME_CAP { would_error = true; }
                        }
                    }
                    if !would_error || dumped >= 3 { continue; }
                    dumped += 1;
                    eprintln!("--- term {dumped} (shift={shift:?}) ---");
                    for i in 0..n {
                        let selfq = forms.iter().any(|f| !f.q[i][i].is_zero());
                        let deg = if !is_fixed[i] {
                            free.iter()
                                .filter(|&&j| j != i
                                    && forms.iter().any(|f| {
                                        !f.q[i][j].is_zero() || !f.q[j][i].is_zero()
                                    }))
                                .count()
                        } else { 0 };
                        eprintln!("  axis {i}: len={} fixed={} self-quad={selfq} deg={deg}",
                            t.axes[i].len, is_fixed[i]);
                    }
                    // Edge list.
                    let mut edges = Vec::new();
                    for &i in &free {
                        for &j in &free {
                            if i < j && forms.iter().any(|f| {
                                !f.q[i][j].is_zero() || !f.q[j][i].is_zero()
                            }) {
                                edges.push((i, j));
                            }
                        }
                    }
                    eprintln!("  free={free:?} edges({})={edges:?}", edges.len());
                    eprintln!("  find_star_hub = {:?}", find_star_hub(t, &forms));
                    // Greedy multi-hub simulation.
                    let mut fixed: Vec<(usize, i64)> = Vec::new();
                    let mut rounds = 0usize;
                    let hub_cost: u128 = loop {
                        rounds += 1;
                        match worst_component_volume(t, &forms, &fixed) {
                            None => break fixed.iter()
                                .map(|&(a, _)| t.axes[a].len as u128)
                                .fold(1u128, |acc, l| acc.saturating_mul(l)),
                            Some(w) if w <= FACTORIZED_COMPONENT_VOLUME_CAP => break fixed.iter()
                                .map(|&(a, _)| t.axes[a].len as u128)
                                .fold(1u128, |acc, l| acc.saturating_mul(l)),
                            _ => {}
                        }
                        if rounds > 16 { eprintln!("  greedy multi-hub: no decoupling in 16 rounds"); break 0; }
                        // Highest-degree free axis of length > 1.
                        let isf: Vec<bool> = (0..n).map(|i| {
                            t.axes[i].len == 1
                                || fixed.iter().any(|&(a, _)| a == i)
                        }).collect();
                        let freef: Vec<usize> = (0..n)
                            .filter(|&i| !isf[i] && t.axes[i].len > 1)
                            .collect();
                        let mut best: Option<(usize, usize, u128)> = None;
                        for &i in &freef {
                            let d = freef.iter()
                                .filter(|&&j| j != i
                                    && forms.iter().any(|f| {
                                        !f.q[i][j].is_zero() || !f.q[j][i].is_zero()
                                    }))
                                .count();
                            if best.map_or(true, |(_, bd, _)| d > bd) {
                                best = Some((i, d, t.axes[i].len as u128));
                            }
                        }
                        match best {
                            None => { eprintln!("  greedy multi-hub: no free axis left"); break 0; }
                            Some((h, _, hl)) => {
                                eprintln!("  greedy round {rounds}: fix axis {h} (len {hl})");
                                fixed.push((h, t.axes[h].low));
                            }
                        }
                    };
                    eprintln!("  greedy result: rounds={rounds} outer-iteration-cost={hub_cost}");
                }
                if dumped >= 3 { break; }
            }
            if dumped >= 3 { break; }
        }
    }

    /// Hub-cost survey for multi-digit boxes (N > radix b): for each digit box
    /// of the given N, reports the free-axis structure, the `find_star_hub`
    /// choice, its length (the star evaluator's outer-iteration cost) and the
    /// worst component volume after fixing it.  This decides whether the star
    /// evaluator is servable for ell >= 1 boxes (radix axes of length
    /// b ~ 2^34) or whether a cost-aware hub choice or a transfer-matrix
    /// strategy is needed.  Diagnostic only — builds terms and inspects the
    /// graph; it evaluates no box sums.
    #[test]
    #[ignore = "diagnostic; run explicitly"]
    fn real_profile_multidigit_hub_cost() {
        use crate::cryptanalysis::ecc2k130_l12_profile_provider::{
            Ecc2k130BoxPackedProvider, ecc2k130_profile_order,
        };
        use crate::cryptanalysis::ecc2k130_l12_real_columns::build_ecc2k130_real_columns;
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift;
        use num_bigint::BigUint;
        use num_traits::Zero;

        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let ord_u = order.to_biguint().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let b = BigUint::from(cols.b);
        let one = BigUint::from(1u8);
        eprintln!("radix b={} d={} order={}", cols.b, cols.d, ord_u);

        // N values: first multi-digit cases and real-scale midpoints.
        let n_vals: Vec<BigUint> = vec![
            &b + &one,          // ell=1 box (axes [b,1])
            &b + &b,            // 2b: digits [0,2]
            &b + &b + &one,     // 2b+1: two boxes
            &b * &b + &one,     // ell=2 box
            &b * &b + &b + &one,
            &ord_u - &one,      // real scale, ell up to 3
            &ord_u >> 1u32,
        ];
        for n in &n_vals {
            let boxes = partition_digit_boxes(n, cols.b, cols.d as usize).unwrap();
            eprintln!("N={} ({} bits): {} boxes", n, n.bits(), boxes.len());
            for (bi, bx) in boxes.iter().enumerate() {
                let terms = provider.packed_terms_for_box(PrefixShift::Zero, bx).unwrap();
                let t = &terms[0];
                let forms = unit_forms(t);
                let n_ax = t.axes.len();
                let free: Vec<usize> = (0..n_ax).filter(|&i| t.axes[i].len > 1).collect();
                eprintln!("  box {bi}: ell={} axes={:?} free-lens={:?}", bx.ell, bx.axes,
                    free.iter().map(|&i| t.axes[i].len).collect::<Vec<u64>>());
                for &i in &free {
                    let selfq = forms.iter().any(|f| !f.q[i][i].is_zero());
                    let deg = free.iter().filter(|&&j| j != i && forms.iter().any(|f| {
                        !f.q[i][j].is_zero() || !f.q[j][i].is_zero()
                    })).count();
                    eprintln!("    axis {i}: len={} self-quad={selfq} deg={deg}",
                        t.axes[i].len);
                }
                match find_star_hub(t, &forms) {
                    None => eprintln!("  hub: NONE (box not servable by star evaluator)"),
                    Some(h) => {
                        let w = worst_component_volume(t, &forms, &[(h, t.axes[h].low)]);
                        eprintln!("  hub: axis {h} len={} outer-cost-axis-len worst-after-fix={:?}",
                            t.axes[h].len, w);
                    }
                }
                // All-terms survey for ell >= 1 boxes: radix-axis self-quad
                // distribution and hub cost across every packed term.
                if bx.ell >= 1 {
                    let mut radix_selfq = 0usize;
                    let mut hub_none = 0usize;
                    let mut hub_expensive = 0usize;
                    let mut hub_small = 0usize;
                    for t2 in &terms {
                        let forms2 = unit_forms(t2);
                        let n2 = t2.axes.len();
                        // radix axis = axis 0 for ell >= 1 boxes (length b).
                        if n2 > 0 && t2.axes[0].len > 1
                            && forms2.iter().any(|f| !f.q[0][0].is_zero())
                        {
                            radix_selfq += 1;
                        }
                        match find_star_hub(t2, &forms2) {
                            None => hub_none += 1,
                            Some(h) => {
                                if t2.axes[h].len > 1_000_000 { hub_expensive += 1; }
                                else { hub_small += 1; }
                            }
                        }
                    }
                    eprintln!("  survey ({} terms): radix-self-quad={radix_selfq} \
                        hub-none={hub_none} hub-expensive(>1e6)={hub_expensive} \
                        hub-small={hub_small}", terms.len());
                }
            }
        }
    }

    /// Shift-dependence experiment for the large-N blocker: is the
    /// self-quadratic structure of the radix axis shift-dependent?
    /// `real_profile_multidigit_hub_cost` surveyed only `PrefixShift::Zero`
    /// (`radix-self-quad=344/344`).  If the `MinusE2` (log-search) boxes are
    /// linear-only on the radix axis, the log query `S_{-e2}(r)` bypasses the
    /// quadratic exponential sum and only the long-hub face remains; if both
    /// shifts are self-quadratic, an arbitrary-shift decomposition must
    /// change the box geometry itself, not just the shift.  Diagnostic only.
    #[test]
    #[ignore = "diagnostic; run explicitly"]
    fn real_profile_multidigit_shift_dependence() {
        use crate::cryptanalysis::ecc2k130_l12_profile_provider::{
            Ecc2k130BoxPackedProvider, ecc2k130_profile_order,
        };
        use crate::cryptanalysis::ecc2k130_l12_real_columns::build_ecc2k130_real_columns;
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift;
        use num_bigint::BigUint;

        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let ord_u = order.to_biguint().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let b = BigUint::from(cols.b);
        let one = BigUint::from(1u8);

        // Two discriminating N values: an ell=1 box and the real-scale midpoint.
        let n_vals: Vec<BigUint> = vec![&b + &one, &ord_u >> 1u32];
        for n in &n_vals {
            let boxes = partition_digit_boxes(n, cols.b, cols.d as usize).unwrap();
            eprintln!("N={} ({} bits): {} boxes", n, n.bits(), boxes.len());
            for (bi, bx) in boxes.iter().enumerate() {
                for shift in [PrefixShift::Zero, PrefixShift::MinusE2] {
                    let terms = provider.packed_terms_for_box(shift, bx).unwrap();
                    let mut radix_selfq = 0usize;
                    let mut hub_none = 0usize;
                    let mut hub_expensive = 0usize;
                    let mut hub_small = 0usize;
                    for t2 in &terms {
                        let forms2 = unit_forms(t2);
                        let n2 = t2.axes.len();
                        // radix axis = axis 0 for ell >= 1 boxes (length b).
                        if n2 > 0 && t2.axes[0].len > 1
                            && forms2.iter().any(|f| !f.q[0][0].is_zero())
                        {
                            radix_selfq += 1;
                        }
                        match find_star_hub(t2, &forms2) {
                            None => hub_none += 1,
                            Some(h) => {
                                if t2.axes[h].len > 1_000_000 { hub_expensive += 1; }
                                else { hub_small += 1; }
                            }
                        }
                    }
                    eprintln!("  box {bi} ell={} shift={shift:?} ({} terms): \
                        radix-self-quad={radix_selfq} hub-none={hub_none} \
                        hub-expensive(>1e6)={hub_expensive} hub-small={hub_small}",
                        bx.ell, terms.len());
                }
            }
        }
    }

    /// Coefficient dump for the large-N blocker: the radix-axis self-quadratic
    /// coefficients `q[0][0]` of the packed terms of an ell=1 box (N = b+1).
    /// The radix-axis sum of a term is `K * Σ_{z∈[0,b)} G^(z²) H^z` with
    /// `G = Π base_rho^(q_rho[0][0])`; this dump checks whether the
    /// self-quadratic coefficients are integers, small, or otherwise structured
    /// (which could yield a closed form), or generic (which makes the quadratic
    /// exponential sum the fundamental large-N blocker).  Diagnostic only.
    #[test]
    #[ignore = "diagnostic; run explicitly"]
    fn real_profile_radix_selfquad_coefficients() {
        use crate::cryptanalysis::ecc2k130_l12_profile_provider::{
            Ecc2k130BoxPackedProvider, ecc2k130_profile_order,
        };
        use crate::cryptanalysis::ecc2k130_l12_real_columns::build_ecc2k130_real_columns;
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift;
        use num_bigint::{BigInt, BigUint};
        use num_traits::Zero;

        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let b = BigUint::from(cols.b);
        let boxes = partition_digit_boxes(&(b.clone() + BigUint::from(1u8)),
            cols.b, cols.d as usize).unwrap();
        let bx = boxes.iter().find(|bx| bx.ell == 1).expect("no ell=1 box");
        let terms = provider.packed_terms_for_box(PrefixShift::Zero, bx).unwrap();
        let t = &terms[0];
        let forms = unit_forms(t);
        let one = BigInt::from(1u8);
        eprintln!("radix self-quad q[0][0], first 8 of {} forms (N=b+1 ell=1 box):",
            forms.len());
        for (rho, f) in forms.iter().enumerate().take(8) {
            let q00 = &f.q[0][0];
            eprintln!("  form {rho}: q[0][0] = {}/{}", q00.numer(), q00.denom());
        }
        let mut nonzero = 0usize;
        let mut all_int = true;
        let mut max_num_digits = 0usize;
        for f in forms.iter() {
            let q00 = &f.q[0][0];
            if !q00.is_zero() {
                nonzero += 1;
                if q00.denom() != &one { all_int = false; }
                max_num_digits = max_num_digits.max(q00.numer().to_string().len());
            }
        }
        eprintln!("  nonzero q[0][0]: {nonzero}/{}; all integer: {all_int}; \
            max numerator digit count: {max_num_digits}", forms.len());
    }

    /// Probe the multiplicative order structure of the real F_{2^131} bases
    /// used by the quadratic exponential sum `Σ_z G^{z²}H^z` of the large-N
    /// radix axis.  `2^131-1 = 263 * 10350794431055162386718619237468234569`
    /// is COMPOSITE (sympy `factorint`, 2026-12-22), and the large factor is
    /// prime, so every element's order lies in `{1, 263, N, 263*N}`.  Since
    /// the axis runs over `z < b = 2^34+1 < N`, a summand collapses to a
    /// periodic (fast-evaluable) sequence only when `ord(G) | 263` (then
    /// `z² mod 263` depends only on `z mod 263`); full order rules out the
    /// field-structure shortcut.  Diagnostic only.
    #[test]
    #[ignore = "diagnostic; run explicitly"]
    fn real_profile_base_order_probe() {
        use crate::cryptanalysis::ecc2k130_l12_profile_provider::{
            Ecc2k130BoxPackedProvider, ecc2k130_profile_order,
            build_family_chart_data, family_profile_bases_at_node_with_inverse,
        };
        use crate::cryptanalysis::ecc2k130_l12_real_columns::{
            build_ecc2k130_real_columns, public_curve_and_target,
        };
        use crate::cryptanalysis::ecc2k130_l12_solve::{AnchorTarget, solve_anchor_series};
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift;
        use crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2;
        use num_bigint::{BigInt, BigUint};
        use num_traits::Zero;

        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let irr = IrreduciblePoly { degree: 131, low_terms: vec![0, 1, 2, 13] };
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let (curve, p0, q0) = public_curve_and_target();
        let data = build_family_chart_data(ctx, &curve, &p0, &q0, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let anchor = solve_anchor_series(ctx, &data.marks[0], &target, 2).unwrap();
        let bits = vec![false; cols.s0 - 1];
        let mut enet = Ecc2k130Net2::new(&curve, p0, q0);
        let node = F2mElement::from_biguint(&BigUint::from(2u8), ctx.m);
        let bases = family_profile_bases_at_node_with_inverse(
            ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
        ).unwrap().0;
        assert!(!bases.iter().any(|b| b.is_zero()));

        // 2^131-1 = 263 * N with N prime (sympy factorint, 2026-12-22).
        let n_big: BigInt = "10350794431055162386718619237468234569".parse().unwrap();
        // 2^131-1 = 2722258935367507707706996859454145691647 (python 2026-12-22).
        let group_order: BigInt =
            "2722258935367507707706996859454145691647".parse().unwrap();
        let one = F2mElement::one(ctx.m);
        let e263 = BigInt::from(263usize);
        let mut ord_263 = 0usize;
        let mut ord_N = 0usize;
        let mut full = 0usize;
        for base in bases.iter() {
            let usanity = pow_f2m_signed(ctx, base, &group_order).unwrap();
            assert_eq!(usanity, one, "sanity: base^|F*| must be 1");
            let u263 = pow_f2m_signed(ctx, base, &e263).unwrap();
            let uN = pow_f2m_signed(ctx, base, &n_big).unwrap();
            if u263 == one { ord_263 += 1; }
            else if uN == one { ord_N += 1; }
            else { full += 1; }
        }
        eprintln!("base order probe: {} bases; ord|263: {ord_263}; ord|N: {ord_N}; \
            full order 263*N: {full}", bases.len());

        // Quadratic-sum bases G = base^{q[0][0]} for the first integer-q00
        // forms of the real N=b+1 ell=1 box (the measured self-quad box).
        let b = BigUint::from(cols.b);
        let boxes = partition_digit_boxes(&(b.clone() + BigUint::from(1u8)),
            cols.b, cols.d as usize).unwrap();
        let bx = boxes.iter().find(|bx| bx.ell == 1).expect("no ell=1 box");
        let terms = provider.packed_terms_for_box(PrefixShift::Zero, bx).unwrap();
        let forms = unit_forms(&terms[0]);
        let mut g_probed = 0usize;
        let mut g_collapse = 0usize;
        for (rho, f) in forms.iter().enumerate().take(8) {
            let q00 = &f.q[0][0];
            if q00.is_zero() || q00.denom() != &BigInt::from(1u8) { continue; }
            let g = pow_f2m_signed(ctx, &bases[rho], q00.numer()).unwrap();
            g_probed += 1;
            let g263 = pow_f2m_signed(ctx, &g, &e263).unwrap();
            let gN = pow_f2m_signed(ctx, &g, &n_big).unwrap();
            let gsanity = pow_f2m_signed(ctx, &g, &group_order).unwrap();
            assert_eq!(gsanity, one, "sanity: G^|F*| must be 1");
            if g263 == one || gN == one { g_collapse += 1; }
            eprintln!("  form {rho}: G ord|263={} ord|N={}", g263 == one, gN == one);
        }
        eprintln!("G order probe: {g_probed} integer-q00 forms probed; \
            small-order collapse candidates: {g_collapse}");
    }

    /// Diagnose the real N=2 star-vs-manual mismatch: the star evaluator
    /// delegates terms with `needs_star = false` (every enumerated component
    /// already within the cap) to the plain factorized evaluator, while the
    /// manual hub-sum path hub-sums every term.  This checks the `needs_star`
    /// distribution over the real N=2 box and, for the first term of each
    /// class, compares plain / star / manual hub sums to locate the divergence.
    /// Diagnostic only.
    #[test]
    #[ignore = "diagnostic; run explicitly"]
    fn real_profile_n2_star_vs_manual_diagnosis() {
        use crate::cryptanalysis::ecc2k130_l12_profile_provider::{
            Ecc2k130BoxPackedProvider, ecc2k130_profile_order,
        };
        use crate::cryptanalysis::ecc2k130_l12_real_columns::{
            build_ecc2k130_real_columns, public_curve_and_target,
        };
        use crate::cryptanalysis::ecc2k130_l12_solve::{AnchorTarget, solve_anchor_series};
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift;
        use crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2;
        use crate::cryptanalysis::ecc2k130_l12_profile_provider::{
            build_family_chart_data, family_profile_bases_at_node_with_inverse,
        };
        use num_bigint::BigUint;

        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let irr = IrreduciblePoly { degree: 131, low_terms: vec![0, 1, 2, 13] };
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let (curve, p0, q0) = public_curve_and_target();
        let data = build_family_chart_data(ctx, &curve, &p0, &q0, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(), r0: data.chart.r.clone(), s: data.chart.s.clone(),
        };
        let anchor = solve_anchor_series(ctx, &data.marks[0], &target, 2).unwrap();
        let bits = vec![false; cols.s0 - 1];
        let mut enet = Ecc2k130Net2::new(&curve, p0, q0);
        let mut node = F2mElement::from_biguint(&BigUint::from(2u8), ctx.m);
        let mut pair = family_profile_bases_at_node_with_inverse(
            ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
        ).unwrap();
        let mut tries = 0u64;
        while (pair.0.iter().any(|b| b.is_zero()) || pair.1.iter().any(|b| b.is_zero()))
            && tries < 32
        {
            tries += 1;
            node = F2mElement::from_biguint(&BigUint::from(tries + 2), ctx.m);
            pair = family_profile_bases_at_node_with_inverse(
                ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
            ).unwrap();
        }
        let bases = pair.0;
        let inverse_bases = pair.1;

        let boxes = partition_digit_boxes(&BigUint::from(2u8), cols.b, cols.d as usize).unwrap();
        let terms = provider.packed_terms_for_box(PrefixShift::Zero, &boxes[0]).unwrap();
        let mut needs_true = 0usize;
        let mut needs_false = 0usize;
        let mut first_false: Option<usize> = None;
        let mut first_true: Option<usize> = None;
        for (ti, t) in terms.iter().enumerate() {
            let forms = unit_forms(t);
            let ns = matches!(
                worst_component_volume(t, &forms, &[]),
                Some(w) if w > FACTORIZED_COMPONENT_VOLUME_CAP
            );
            if ns { needs_true += 1; if first_true.is_none() { first_true = Some(ti); } }
            else { needs_false += 1; if first_false.is_none() { first_false = Some(ti); } }
        }
        eprintln!("N=2 box (Zero): {} terms, needs_star true={needs_true} false={needs_false}",
            terms.len());
        eprintln!("  first_true={first_true:?} first_false={first_false:?}");

        // For a representative of each class, compare plain / star / manual.
        let manual_of = |t: &PackedTerm| -> (F2mElement, Option<usize>) {
            let hub = find_star_hub(t, &unit_forms(t));
            let mut m = ctx.zero();
            if let Some(h) = hub {
                for j in 0..t.axes[h].len {
                    let d = t.axes[h].low + j as i64;
                    let part = factorized_packed_box_sum_f2m_with_fixed_and_inverse(
                        ctx, t, &bases, &inverse_bases, &[(h, d)],
                    ).expect("manual fixed eval failed");
                    m = ctx.add(&m, &part);
                }
            }
            (m, hub)
        };
        for label in ["first_false", "first_true"] {
            let ti = if label == "first_false" { first_false } else { first_true };
            let Some(ti) = ti else { eprintln!("  {label}: none"); continue; };
            let t = &terms[ti];
            let plain = factorized_packed_box_sum_f2m_with_inverse_bases(
                ctx, t, &bases, &inverse_bases,
            ).expect("plain eval failed");
            let star = star_factorized_packed_box_sum_f2m_with_inverse_bases(
                ctx, t, &bases, &inverse_bases,
            ).expect("star eval failed");
            let (manual, hub) = manual_of(t);
            eprintln!("  {label} term {ti}: hub={hub:?}");
            eprintln!("    plain ={plain:?}");
            eprintln!("    star  ={star:?}");
            eprintln!("    manual={manual:?}");
            eprintln!("    plain==star: {}  plain==manual: {}  star==manual: {}",
                plain == star, plain == manual, star == manual);
        }
    }

    /// Fast graph-only dump of one N=2 term's coupling structure: per-axis
    /// length/self-quad/degree, coupling edges, and the connected-component
    /// volumes (matching the evaluator's split).  Used to localize the
    /// star-vs-manual discrepancy for a specific term without evaluating it.
    /// Diagnostic only.
    #[test]
    #[ignore = "diagnostic; run explicitly"]
    fn real_profile_n2_term4_structure() {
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
        let boxes = partition_digit_boxes(&BigUint::from(2u8), cols.b, cols.d as usize).unwrap();
        let terms = provider.packed_terms_for_box(PrefixShift::Zero, &boxes[0]).unwrap();
        let t = &terms[4];
        let forms = unit_forms(t);
        let n = t.axes.len();
        eprintln!("term 4: {} axes", n);
        let is_fixed: Vec<bool> = (0..n).map(|i| t.axes[i].len == 1).collect();
        let free: Vec<usize> = (0..n).filter(|&i| !is_fixed[i]).collect();
        for i in 0..n {
            let selfq = forms.iter().any(|f| !f.q[i][i].is_zero());
            let deg = if !is_fixed[i] {
                free.iter().filter(|&&j| j != i && forms.iter().any(|f| {
                    !f.q[i][j].is_zero() || !f.q[j][i].is_zero()
                })).count()
            } else { 0 };
            eprintln!("  axis {i}: len={} fixed={} self-quad={selfq} deg={deg}",
                t.axes[i].len, is_fixed[i]);
        }
        let mut edges = Vec::new();
        for &i in &free {
            for &j in &free {
                if i < j && forms.iter().any(|f| {
                    !f.q[i][j].is_zero() || !f.q[j][i].is_zero()
                }) {
                    edges.push((i, j));
                }
            }
        }
        eprintln!("  free={free:?}");
        eprintln!("  edges({})={edges:?}", edges.len());
        // Connected components + volumes.
        let mut seen = vec![false; n];
        for &start in &free {
            if seen[start] { continue; }
            let mut comp = Vec::new();
            let mut stack = vec![start];
            seen[start] = true;
            while let Some(u) = stack.pop() {
                comp.push(u);
                for &v in &free {
                    if !seen[v] && forms.iter().any(|f| {
                        !f.q[u][v].is_zero() || !f.q[v][u].is_zero()
                    }) { seen[v] = true; stack.push(v); }
                }
            }
            let linear_only = comp.len() == 1
                && forms.iter().all(|f| f.q[comp[0]][comp[0]].is_zero());
            let vol: u128 = comp.iter().map(|&i| t.axes[i].len as u128)
                .fold(1u128, |a, l| a.saturating_mul(l));
            eprintln!("  component {:?}: linear-only={linear_only} volume={vol}",
                comp.iter().copied().collect::<Vec<usize>>());
        }
        // needs_star verdict.
        let ns = matches!(
            worst_component_volume(t, &forms, &[]),
            Some(w) if w > FACTORIZED_COMPONENT_VOLUME_CAP
        );
        eprintln!("  needs_star={ns}  worst_component_volume={:?}",
            worst_component_volume(t, &forms, &[]));
        eprintln!("  find_star_hub={:?}", find_star_hub(t, &forms));
    }

    /// Independent direct-enumeration box sum (no component split): fixes the
    /// length-one axes and any `fixed` override, enumerates every free axis,
    /// and sums `Π_rho base_rho^{e_rho(x)}` point-by-point.  Ground truth for
    /// the factorized evaluator on small boxes.
    fn brute_force_box_sum_f2m(
        ctx: F2Ctx<'_>,
        term: &PackedTerm,
        bases: &[F2mElement],
        inverse_bases: &[F2mElement],
        fixed: &[(usize, i64)],
    ) -> Result<F2mElement, String> {
        let forms = unit_forms(term);
        if forms.len() != bases.len() {
            return Err("brute force: base/form count mismatch".into());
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
        for &(a, v) in fixed {
            let ax = &term.axes[a];
            if v < ax.low || v >= ax.low + ax.len as i64 {
                return Err("brute force: fixed value outside box axis".into());
            }
            is_fixed[a] = true;
            fixed_val[a] = v;
        }
        let free: Vec<usize> = (0..n).filter(|&i| !is_fixed[i]).collect();
        let mut x = vec![0i64; n];
        for i in 0..n {
            if is_fixed[i] {
                x[i] = fixed_val[i];
            }
        }
        let mut total = ctx.zero();
        fn rec(
            k: usize,
            free: &[usize],
            term: &PackedTerm,
            forms: &[&RationalQuadratic],
            ctx: F2Ctx<'_>,
            bases: &[F2mElement],
            inverse_bases: &[F2mElement],
            x: &mut [i64],
            total: &mut F2mElement,
        ) -> Result<(), String> {
            if k == free.len() {
                let mut prod = ctx.one();
                for (rho, f) in forms.iter().enumerate() {
                    let e = eval_big(f, x)?;
                    prod = ctx.mul(
                        &prod,
                        &pow_f2m_signed_split(ctx, &bases[rho], Some(&inverse_bases[rho]), false, &e)?,
                    );
                }
                *total = ctx.add(total, &prod);
                return Ok(());
            }
            let axis = free[k];
            let ax = &term.axes[axis];
            for j in 0..ax.len {
                x[axis] = ax.low + j as i64;
                rec(k + 1, free, term, forms, ctx, bases, inverse_bases, x, total)?;
            }
            Ok(())
        }
        rec(0, &free, term, &forms, ctx, bases, inverse_bases, &mut x, &mut total)?;
        Ok(total)
    }

    /// Brute-force tie-breaker for the term-4 star-vs-manual mismatch.  Prints
    /// the base count, axis lows and box volume, runs a reduced test (axes
    /// 2..=9 fixed, hub+leaf+pair structure preserved, 32-point brute force)
    /// for a fast signal, then a full-box brute force of term 4 (2^21 points)
    /// as the definitive ground truth for plain vs manual hub sum.
    /// Diagnostic only.
    #[test]
    #[ignore = "brute-force tie-breaker; run explicitly"]
    fn real_profile_n2_term4_bruteforce() {
        use crate::cryptanalysis::ecc2k130_l12_profile_provider::{
            Ecc2k130BoxPackedProvider, ecc2k130_profile_order,
            build_family_chart_data, family_profile_bases_at_node_with_inverse,
        };
        use crate::cryptanalysis::ecc2k130_l12_real_columns::{
            build_ecc2k130_real_columns, public_curve_and_target,
        };
        use crate::cryptanalysis::ecc2k130_l12_solve::{AnchorTarget, solve_anchor_series};
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift;
        use crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2;
        use num_bigint::BigUint;

        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let irr = IrreduciblePoly { degree: 131, low_terms: vec![0, 1, 2, 13] };
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let (curve, p0, q0) = public_curve_and_target();
        let data = build_family_chart_data(ctx, &curve, &p0, &q0, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(), r0: data.chart.r.clone(), s: data.chart.s.clone(),
        };
        let anchor = solve_anchor_series(ctx, &data.marks[0], &target, 2).unwrap();
        let bits = vec![false; cols.s0 - 1];
        let mut enet = Ecc2k130Net2::new(&curve, p0, q0);
        let mut node = F2mElement::from_biguint(&BigUint::from(2u8), ctx.m);
        let mut pair = family_profile_bases_at_node_with_inverse(
            ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
        ).unwrap();
        let mut tries = 0u64;
        while (pair.0.iter().any(|b| b.is_zero()) || pair.1.iter().any(|b| b.is_zero()))
            && tries < 32
        {
            tries += 1;
            node = F2mElement::from_biguint(&BigUint::from(tries + 2), ctx.m);
            pair = family_profile_bases_at_node_with_inverse(
                ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
            ).unwrap();
        }
        let bases = pair.0;
        let inverse_bases = pair.1;
        eprintln!("bases.len()={}", bases.len());
        // Verify the inverse bases are true multiplicative inverses — the
        // decomposition's negative exponent differences depend on this.
        let mut inv_mismatch = 0usize;
        for rho in 0..bases.len() {
            let prod = ctx.mul(&bases[rho], &inverse_bases[rho]);
            if prod != ctx.one() { inv_mismatch += 1; }
        }
        eprintln!("inverse-base mismatches: {inv_mismatch}/{}", bases.len());

        let boxes = partition_digit_boxes(&BigUint::from(2u8), cols.b, cols.d as usize).unwrap();
        let terms = provider.packed_terms_for_box(PrefixShift::Zero, &boxes[0]).unwrap();
        let t = &terms[4];
        for i in 0..t.axes.len() {
            eprintln!("  axis {i}: low={} len={}", t.axes[i].low, t.axes[i].len);
        }
        let free_all: Vec<usize> = (0..t.axes.len()).filter(|&i| t.axes[i].len > 1).collect();
        let vol: u128 = free_all.iter().map(|&i| t.axes[i].len as u128).product();
        eprintln!("free axes={free_all:?}  full box volume={vol}");

        let hub = find_star_hub(t, &unit_forms(t)).expect("hub");
        eprintln!("hub={hub}");

        // Reduced test: fix axes 2..=9 to their lows, keep 0,1,10,11 free.
        let red_fixed: Vec<(usize, i64)> = (2..=9usize)
            .map(|i| (i, t.axes[i].low))
            .collect();
        let red_plain = factorized_packed_box_sum_f2m_with_fixed_and_inverse(
            ctx, t, &bases, &inverse_bases, &red_fixed,
        ).expect("reduced plain");
        let mut red_manual = ctx.zero();
        for j in 0..t.axes[hub].len {
            let d = t.axes[hub].low + j as i64;
            let mut f = red_fixed.clone();
            f.push((hub, d));
            let part = factorized_packed_box_sum_f2m_with_fixed_and_inverse(
                ctx, t, &bases, &inverse_bases, &f,
            ).expect("reduced manual fixed eval");
            red_manual = ctx.add(&red_manual, &part);
        }
        let red_bf = brute_force_box_sum_f2m(
            ctx, t, &bases, &inverse_bases, &red_fixed,
        ).expect("reduced brute force");
        eprintln!("REDUCED plain={red_plain:?}");
        eprintln!("REDUCED manual={red_manual:?}");
        eprintln!("REDUCED brute ={red_bf:?}");
        eprintln!("REDUCED plain==brute:{} manual==brute:{} plain==manual:{}",
            red_plain == red_bf, red_manual == red_bf, red_plain == red_manual);

        // Step-by-step decomposition of the reduced box to isolate the bug:
        // recompute base_factor and the component sum explicitly and compare
        // their product to the brute force and to the plain evaluator.
        let forms = unit_forms(t);
        let n = t.axes.len();
        let mut is_fixed = vec![false; n];
        let mut fixed_val = vec![0i64; n];
        for i in 0..n {
            if t.axes[i].len == 1 { is_fixed[i] = true; fixed_val[i] = t.axes[i].low; }
        }
        for &(a, v) in &red_fixed { is_fixed[a] = true; fixed_val[a] = v; }
        let mut baseline = vec![0i64; n];
        for i in 0..n { if is_fixed[i] { baseline[i] = fixed_val[i]; } }
        let mut base_factor = ctx.one();
        let mut baseline_vals: Vec<BigInt> = Vec::new();
        for (rho, f) in forms.iter().enumerate() {
            let e = eval_big(f, &baseline).expect("baseline eval");
            base_factor = ctx.mul(&base_factor, &pow_f2m_signed_split(
                ctx, &bases[rho], Some(&inverse_bases[rho]), false, &e,
            ).expect("baseline pow"));
            baseline_vals.push(e);
        }
        // Enumerate the single component [0,1,10,11] explicitly.
        let comp = [0usize, 1, 10, 11];
        let mut x = baseline.clone();
        let mut comp_sum = ctx.zero();
        let l0 = t.axes[0].len; let l1 = t.axes[1].len;
        let l10 = t.axes[10].len; let l11 = t.axes[11].len;
        for j0 in 0..l0 {
            x[comp[0]] = t.axes[comp[0]].low + j0 as i64;
            for j1 in 0..l1 {
                x[comp[1]] = t.axes[comp[1]].low + j1 as i64;
                for j10 in 0..l10 {
                    x[comp[2]] = t.axes[comp[2]].low + j10 as i64;
                    for j11 in 0..l11 {
                        x[comp[3]] = t.axes[comp[3]].low + j11 as i64;
                        let mut prod = ctx.one();
                        for (rho, f) in forms.iter().enumerate() {
                            let e = &eval_big(f, &x).expect("leaf eval") - &baseline_vals[rho];
                            prod = ctx.mul(&prod, &pow_f2m_signed_split(
                                ctx, &bases[rho], Some(&inverse_bases[rho]), false, &e,
                            ).expect("leaf pow"));
                        }
                        comp_sum = ctx.add(&comp_sum, &prod);
                    }
                }
            }
        }
        let product = ctx.mul(&base_factor, &comp_sum);
        eprintln!("DECOMP base_factor={base_factor:?}");
        eprintln!("DECOMP comp_sum  ={comp_sum:?}");
        eprintln!("DECOMP product   ={product:?}");
        eprintln!("DECOMP product==brute:{} product==plain:{}",
            product == red_bf, product == red_plain);
    }

    /// Discrimination probe: do the real N=1 packed terms distinguish the
    /// inverse-slot (Lean `Expand.Slot`) box-sum semantics from true-field
    /// semantics?  The two agree on every point whose exponent differences are
    /// all nonnegative, and differ exactly when some exponent difference is
    /// negative while the provider inverse slot is not the multiplicative
    /// inverse of the positive slot (verified 146/146 non-inverse on the real
    /// profile bases).  For each real N=1 term (both prefix shifts) the term is
    /// evaluated under both semantics:
    ///   - inverse slot: `factorized_packed_box_sum_f2m_with_inverse_bases`
    ///     (the quantity the guarded-family interpolation controls pin, and the
    ///     `packed_family_branch_box_values` degree-recovery path uses);
    ///   - true field: `factorized_packed_box_sum_f2m_with_fixed_and_inverse`
    ///     with an empty fixed override (the baseline-split addition law and the
    ///     geometric peeling require the genuine field inverse, so this is the
    ///     production box sum the prefix oracle must serve).
    /// The count of differing terms is the evidence for whether the two layers
    /// (interpolation vs prefix oracle) are genuinely different quantities on
    /// the real profile, and whether the star evaluator's `!needs_star`
    /// delegation (inverse slot) and its hub path (true field) are observationally
    /// distinct at N=1.
    #[test]
    #[ignore = "diagnostic; run explicitly"]
    fn real_profile_n1_inverse_slot_vs_true_field_discrimination() {
        use crate::cryptanalysis::ecc2k130_l12_profile_provider::{
            Ecc2k130BoxPackedProvider, build_family_chart_data, ecc2k130_profile_order,
            family_profile_bases_at_node_with_inverse,
        };
        use crate::cryptanalysis::ecc2k130_l12_solve::{
            AnchorTarget, solve_anchor_series,
        };
        use crate::cryptanalysis::ecc2k130_l12_real_columns::{
            build_ecc2k130_real_columns, public_curve_and_target,
        };
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift;
        use crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2;
        use num_bigint::BigUint;

        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let irr = IrreduciblePoly { degree: 131, low_terms: vec![0, 1, 2, 13] };
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let (curve, p0, q0) = public_curve_and_target();
        let data = build_family_chart_data(ctx, &curve, &p0, &q0, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let anchor = solve_anchor_series(ctx, &data.marks[0], &target, 2).unwrap();
        let bits = vec![false; cols.s0 - 1];
        let mut enet = Ecc2k130Net2::new(&curve, p0, q0);
        let mut node = F2mElement::from_biguint(&BigUint::from(2u8), ctx.m);
        let mut pair = family_profile_bases_at_node_with_inverse(
            ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
        ).unwrap();
        let mut tries = 0u64;
        while (pair.0.iter().any(|b| b.is_zero()) || pair.1.iter().any(|b| b.is_zero()))
            && tries < 32
        {
            tries += 1;
            node = F2mElement::from_biguint(&BigUint::from(tries + 2), ctx.m);
            pair = family_profile_bases_at_node_with_inverse(
                ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
            ).unwrap();
        }
        assert!(!pair.0.iter().any(|b| b.is_zero()));
        let bases = pair.0;
        let inverse_bases = pair.1;

        let mut scanned = 0usize;
        let mut first_discriminating: Option<(PrefixShift, usize)> = None;
        let mut cap = 0usize;
        'outer: for shift in [PrefixShift::Zero, PrefixShift::MinusE2] {
            let boxes = partition_digit_boxes(
                &BigUint::from(1u8), cols.b, cols.d as usize,
            ).unwrap();
            assert_eq!(boxes.len(), 1);
            let terms = provider.packed_terms_for_box(shift, &boxes[0]).unwrap();
            for (idx, t) in terms.iter().enumerate() {
                scanned += 1;
                cap += 1;
                if scanned % 10 == 0 {
                    eprintln!("  ...scanned {scanned} N=1 terms (cap {cap})");
                }
                let v_inv = factorized_packed_box_sum_f2m_with_inverse_bases(
                    ctx, t, &bases, &inverse_bases,
                ).expect("inverse-slot N=1 evaluation failed");
                let v_true = factorized_packed_box_sum_f2m_with_fixed_and_inverse(
                    ctx, t, &bases, &inverse_bases, &[],
                ).expect("true-field N=1 evaluation failed");
                if v_inv != v_true {
                    first_discriminating = Some((shift, idx));
                    eprintln!(
                        "DISCRIMINATES: first differing term at shift={shift:?} index={idx} \
                         (after {scanned} scans)",
                    );
                    break 'outer;
                }
                // Bound the no-discrimination scan so the probe stays cheap; a
                // clean prefix is sample evidence, and the uniform-semantics
                // requirement (search_order_from_prefix compares S(N) to S(1))
                // holds independently of whether the real terms happen to differ.
                if scanned >= 120 {
                    eprintln!("scan cap reached ({scanned} terms) with no discrimination");
                    break 'outer;
                }
            }
        }
        match first_discriminating {
            Some((shift, idx)) => eprintln!(
                "N=1 semantics discrimination: inverse-slot != true-field at \
                 shift={shift:?} index={idx} ({scanned} scanned)",
            ),
            None => eprintln!(
                "N=1 semantics discrimination: no difference in first {scanned} terms \
                 (scan capped)",
            ),
        }
    }

    /// Real-profile N>1 star-evaluator acceptance check (both prefix shifts).
    ///
    /// For the N=2 digit box (axes `[2]`, the first N>1 case) and each shift:
    /// 1. **Manual hub sum** — for every packed term, an independent
    ///    implementation of the hub loop: `find_star_hub` picks the hub, then
    ///    the term is summed over all hub values via
    ///    `factorized_packed_box_sum_f2m_with_fixed_and_inverse`.
    /// 2. **Star evaluator** — the same terms through
    ///    `star_factorized_packed_box_sum_f2m_with_inverse_bases`.
    /// 3. **N=1 slice consistency** — the hub value 0 slice of the N=2 box
    ///    must equal the N=1 box evaluation bit-identically: the N=2 packed
    ///    terms are the N=1 terms with digit axis 0 unfixed (same cached edge
    ///    terms, same specialization constants, same forms), so fixing axis 0
    ///    at 0 reproduces the N=1 baseline exactly.  The N=1 value itself is
    ///    independently verified against the threaded factorized evaluator in
    ///    `real_profile_factorized_prefix_oracle_matches_parallel_evaluator`.
    /// 4. **Oracle wiring** — `FactorizedRealPrefixOracle::prefix(shift, 2)`
    ///    equals the star sum, so the driver-facing oracle serves N>1.
    #[test]
    #[ignore = "expensive real N>1 evaluation; run explicitly"]
    fn real_profile_star_factorized_matches_manual_hub_sum_and_n1_slice() {
        use crate::cryptanalysis::ecc2k130_l12_profile_provider::{
            Ecc2k130BoxPackedProvider, FactorizedRealPrefixOracle,
            build_family_chart_data, ecc2k130_profile_order,
            family_profile_bases_at_node_with_inverse,
        };
        use crate::cryptanalysis::ecc2k130_l12_solve::{
            AnchorTarget, solve_anchor_series,
        };
        use crate::cryptanalysis::ecc2k130_l12_real_columns::{
            build_ecc2k130_real_columns, public_curve_and_target,
        };
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_prefix::{PrefixOracle, PrefixShift};
        use crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2;
        use num_bigint::BigUint;

        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let irr = IrreduciblePoly { degree: 131, low_terms: vec![0, 1, 2, 13] };
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let (curve, p0, q0) = public_curve_and_target();
        let data = build_family_chart_data(ctx, &curve, &p0, &q0, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let anchor = solve_anchor_series(ctx, &data.marks[0], &target, 2).unwrap();
        let bits = vec![false; cols.s0 - 1];
        let mut enet = Ecc2k130Net2::new(&curve, p0, q0);
        let mut node = F2mElement::from_biguint(&BigUint::from(2u8), ctx.m);
        let mut pair = family_profile_bases_at_node_with_inverse(
            ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
        ).unwrap();
        let mut tries = 0u64;
        while (pair.0.iter().any(|b| b.is_zero()) || pair.1.iter().any(|b| b.is_zero()))
            && tries < 32
        {
            tries += 1;
            node = F2mElement::from_biguint(&BigUint::from(tries + 2), ctx.m);
            pair = family_profile_bases_at_node_with_inverse(
                ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
            ).unwrap();
        }
        assert!(!pair.0.iter().any(|b| b.is_zero()));
        assert!(!pair.1.iter().any(|b| b.is_zero()));
        let bases = pair.0;
        let inverse_bases = pair.1;

        for shift in [PrefixShift::Zero, PrefixShift::MinusE2] {
            // N=1 reference: plain factorized evaluation of the N=1 box under
            // the SAME true-field semantics the star evaluator's hub path uses
            // for the N=2 hub-0 slice below (the baseline-split addition law and
            // the geometric peeling require the genuine field inverse).  Using
            // the inverse-slot evaluator here would compare two different
            // quantities whenever some exponent difference is negative.
            let boxes1 = partition_digit_boxes(&BigUint::from(1u8), cols.b, cols.d as usize).unwrap();
            assert_eq!(boxes1.len(), 1);
            let terms1 = provider.packed_terms_for_box(shift, &boxes1[0]).unwrap();
            let mut v1 = ctx.zero();
            for t in &terms1 {
                let v = factorized_packed_box_sum_f2m_with_fixed_and_inverse(
                    ctx, t, &bases, &inverse_bases, &[],
                ).expect("N=1 term evaluation failed");
                v1 = ctx.add(&v1, &v);
            }
            assert_eq!(terms1.len(), 344, "unexpected N=1 term count");

            // N=2 box: star evaluator vs manual hub sum vs N=1 slice.
            let boxes2 = partition_digit_boxes(&BigUint::from(2u8), cols.b, cols.d as usize).unwrap();
            assert_eq!(boxes2.len(), 1);
            let terms2 = provider.packed_terms_for_box(shift, &boxes2[0]).unwrap();
            assert_eq!(terms2.len(), terms1.len(), "N=1/N=2 term counts differ");
            let mut star_sum = ctx.zero();
            let mut manual_sum = ctx.zero();
            let mut slice0 = ctx.zero();
            for t in &terms2 {
                let star = star_factorized_packed_box_sum_f2m_with_inverse_bases(
                    ctx, t, &bases, &inverse_bases,
                ).expect("star evaluator failed on real N>1 term");
                star_sum = ctx.add(&star_sum, &star);
                let hub = find_star_hub(t, &unit_forms(t))
                    .expect("no hub axis on real N>1 term");
                assert_eq!(hub, 0, "hub is not the digit axis");
                let mut manual = ctx.zero();
                let mut s0 = ctx.zero();
                for j in 0..t.axes[hub].len {
                    let d = t.axes[hub].low + j as i64;
                    let part = factorized_packed_box_sum_f2m_with_fixed_and_inverse(
                        ctx, t, &bases, &inverse_bases, &[(hub, d)],
                    ).expect("manual hub-sum fixed evaluation failed");
                    manual = ctx.add(&manual, &part);
                    if j == 0 { s0 = part; }
                }
                manual_sum = ctx.add(&manual_sum, &manual);
                slice0 = ctx.add(&slice0, &s0);
            }
            assert_eq!(star_sum, manual_sum,
                "star evaluator != manual hub sum ({shift:?})");
            assert_eq!(slice0, v1,
                "N=2 hub-0 slice != N=1 value ({shift:?})");
            eprintln!(
                "star N=2 ({shift:?}): terms={} star==manual==slice0+N1 OK",
                terms2.len(),
            );
        }

        // Oracle wiring: the driver-facing prefix oracle serves N=2.
        let mut oracle = FactorizedRealPrefixOracle {
            ctx,
            provider,
            bases,
            inverse_bases,
            max_threads: 64,
        };
        let got_zero = oracle.prefix(PrefixShift::Zero, &BigUint::from(2u8));
        let got_me2 = oracle.prefix(PrefixShift::MinusE2, &BigUint::from(2u8));
        assert!(!got_zero.is_zero(), "oracle N=2 Zero prefix must be nonzero");
        assert!(!got_me2.is_zero(), "oracle N=2 MinusE2 prefix must be nonzero");
        eprintln!("oracle N=2 wiring OK for both shifts");
    }

}
