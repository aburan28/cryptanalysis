#![forbid(unsafe_code)]

use std::collections::{BTreeSet, VecDeque};
use std::time::Instant;

use crate::math::{
    add_mod, expected_fp_ss_count, factor_u128, gcd_u64, inv_mod, is_prime_u64, isqrt_u64,
    kronecker_odd_prime, mi_bc_8bin, mod_i128, mul_mod, ols_fit, pearson_r, pollard_rho_w16_neg,
    roc_auc, sqrt_mod_prime, sub_mod, welch_z, EcCurve, EcPoint, Fp2, Fp2Ctx, Fp2Poly, OlsFit,
    SplitMix64,
};

pub const HEEGNER_H1: [(i64, i128); 9] = [
    (-3, 0),
    (-4, 1728),
    (-7, -3375),
    (-8, 8000),
    (-11, -32768),
    (-19, -884_736),
    (-43, -884_736_000),
    (-67, -147_197_952_000),
    (-163, -262_537_412_640_768_000),
];

/// Exact quadratic Hilbert class polynomials H_D(X) = X^2 + b_D X + c_D for all 18 h=2 fundamental discriminants.
pub const HILBERT_H2: [(i64, i128, i128); 18] = [
    (-15, 191_025_i128, -121_287_375_i128),
    (-20, -1_264_000_i128, -681_472_000_i128),
    (-24, -4_834_944_i128, 14_670_139_392_i128),
    (-35, 117_964_800_i128, -134_217_728_000_i128),
    (-40, -425_692_800_i128, 9_103_145_472_000_i128),
    (-51, 5_541_101_568_i128, 6_262_062_317_568_i128),
    (-52, -6_896_880_000_i128, -567_663_552_000_000_i128),
    (-88, -6_294_842_640_000_i128, 15_798_135_578_688_000_000_i128),
    (-91, 10_359_073_013_760_i128, -3_845_689_020_776_448_i128),
    (-115, 427_864_611_225_600_i128, 130_231_327_260_672_000_i128),
    (
        -123,
        1_354_146_840_576_000_i128,
        148_809_594_175_488_000_000_i128,
    ),
    (
        -148,
        -39_660_183_801_072_000_i128,
        -7_898_242_515_936_467_904_000_000_i128,
    ),
    (
        -187,
        4_545_336_381_788_160_000_i128,
        -3_845_689_020_776_448_000_000_i128,
    ),
    (
        -232,
        -604_729_957_849_891_344_000_i128,
        14_871_070_713_157_137_145_512_000_000_000_i128,
    ),
    (
        -235,
        823_177_419_449_425_920_000_i128,
        11_946_621_170_462_723_407_872_000_000_i128,
    ),
    (
        -267,
        19_683_091_854_079_488_000_000_i128,
        531_429_662_672_621_376_897_024_000_000_i128,
    ),
    (
        -403,
        245_281_138_922_933_139_197_952_000_i128,
        -108_844_203_402_491_055_833_088_000_000_i128,
    ),
    (
        -427,
        15_611_455_512_523_783_919_812_608_000_i128,
        155_041_756_222_618_916_546_936_832_000_000_i128,
    ),
];

// ============================================================================
// PANEL 1: Exact Gross-Zagier Factorization Across All 36 h=1 Heegner Pairs
// ============================================================================

#[derive(Clone, Debug)]
pub struct GzPairRow {
    pub d1: i64,
    pub d2: i64,
    pub diff: u128,
    pub factors: Vec<(u128, u32)>,
    pub max_prime: u64,
    pub gz_bound: u64,
    pub bound_ok: bool,
    pub recon_ok: bool,
    pub coprime: bool,
    pub odd_p5_checked: usize,
    pub odd_p5_non_split_ok: usize,
    pub odd_p5_ss_ok: usize,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub pairs: Vec<GzPairRow>,
    pub total_pairs: usize,
    pub bound_passed: usize,
    pub recon_passed: usize,
    pub max_prime_overall: u64,
    pub total_coprime_odd_p5_instances: usize,
    pub non_split_passed: usize,
    pub supersingular_passed: usize,
    pub wall_ms: f64,
}

pub fn run_panel1() -> Panel1Report {
    let t0 = Instant::now();
    let mut pairs = Vec::with_capacity(36);
    let mut bound_passed = 0usize;
    let mut recon_passed = 0usize;
    let mut max_prime_overall = 0u64;
    let mut total_coprime_odd_p5_instances = 0usize;
    let mut non_split_passed = 0usize;
    let mut supersingular_passed = 0usize;

    for (i, &(d1, j1)) in HEEGNER_H1.iter().enumerate() {
        for &(d2, j2) in HEEGNER_H1.iter().skip(i + 1) {
            let diff = (j1 - j2).unsigned_abs();
            let factors = factor_u128(diff);
            let mut recon = 1u128;
            for &(p, e) in &factors {
                recon *= p.pow(e);
            }
            let recon_ok = recon == diff;
            let max_prime = factors.last().map(|&(p, _)| p as u64).unwrap_or(1);
            let gz_bound = (d1.unsigned_abs() * d2.unsigned_abs()) / 4;
            let bound_ok = max_prime <= gz_bound;
            if bound_ok {
                bound_passed += 1;
            }
            if recon_ok {
                recon_passed += 1;
            }
            if max_prime > max_prime_overall {
                max_prime_overall = max_prime;
            }

            let coprime = gcd_u64(d1.unsigned_abs(), d2.unsigned_abs()) == 1;
            let mut odd_p5_checked = 0usize;
            let mut odd_p5_non_split_ok = 0usize;
            let mut odd_p5_ss_ok = 0usize;
            if coprime {
                for &(pf, _) in &factors {
                    let p = pf as u64;
                    if p >= 5 {
                        odd_p5_checked += 1;
                        total_coprime_odd_p5_instances += 1;
                        let k1 = kronecker_odd_prime(d1, p);
                        let k2 = kronecker_odd_prime(d2, p);
                        if k1 != 1 && k2 != 1 {
                            odd_p5_non_split_ok += 1;
                            non_split_passed += 1;
                        }
                        let j_mod = mod_i128(j1, p);
                        let j_mod2 = mod_i128(j2, p);
                        debug_assert_eq!(j_mod, j_mod2);
                        let curve = EcCurve::from_j(p, j_mod);
                        let count = curve.count_points_exact_small();
                        if count == p + 1 {
                            odd_p5_ss_ok += 1;
                            supersingular_passed += 1;
                        }
                    }
                }
            }
            pairs.push(GzPairRow {
                d1,
                d2,
                diff,
                factors,
                max_prime,
                gz_bound,
                bound_ok,
                recon_ok,
                coprime,
                odd_p5_checked,
                odd_p5_non_split_ok,
                odd_p5_ss_ok,
            });
        }
    }

    Panel1Report {
        pairs,
        total_pairs: 36,
        bound_passed,
        recon_passed,
        max_prime_overall,
        total_coprime_odd_p5_instances,
        non_split_passed,
        supersingular_passed,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

// ============================================================================
// PANEL 2A: Exact Eichler-Deuring Mass Formula via H_p(lambda) over F_{p^2}
// ============================================================================

#[derive(Clone, Debug)]
pub struct EdMassRow {
    pub p: u64,
    pub p_mod_12: u64,
    pub deg_hp: usize,
    pub hp_roots_fp2: usize,
    pub s_0: u64,
    pub s_1728: u64,
    pub s_gen: u64,
    pub total_ss_fp2: u64,
    pub fp_rational_ss: u64,
    pub fp2_non_fp_ss: u64,
    pub expected_fp_ss: u64,
    pub mass_lhs_12: u64,
    pub mass_rhs_12: u64,
    pub mass_exact: bool,
    pub fp_pointcount_exact: bool,
}

#[derive(Clone, Debug)]
pub struct Panel2AReport {
    pub rows: Vec<EdMassRow>,
    pub total_primes: usize,
    pub mass_passed: usize,
    pub fp_parity_passed: usize,
    pub wall_ms: f64,
}

fn deuring_hasse_poly(p: u64, ctx: &Fp2Ctx) -> Fp2Poly {
    let m = ((p - 1) / 2) as usize;
    let mut coeffs = Vec::with_capacity(m + 1);
    let mut binom = 1u64;
    for i in 0..=m {
        let sq = mul_mod(binom, binom, p);
        coeffs.push(ctx.embed(sq));
        if i < m {
            let num = (m - i) as u64;
            let den = (i + 1) as u64;
            binom = mul_mod(binom, mul_mod(num, inv_mod(den, p).unwrap(), p), p);
        }
    }
    Fp2Poly::trim(coeffs)
}

fn j_from_lambda_fp2(lam: Fp2, ctx: &Fp2Ctx) -> Fp2 {
    let one = ctx.one();
    let lam2 = ctx.sq(lam);
    let t = ctx.add(ctx.sub(lam2, lam), one);
    let t3 = ctx.mul(ctx.sq(t), t);
    let num = ctx.mul(ctx.embed(256 % ctx.p), t3);
    let lam_m1 = ctx.sub(lam, one);
    let den = ctx.mul(lam2, ctx.sq(lam_m1));
    ctx.mul(num, ctx.inv(den).unwrap())
}

pub fn run_panel2a(primes: &[u64], seed: u64) -> Panel2AReport {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::with_capacity(primes.len());
    let mut mass_passed = 0usize;
    let mut fp_parity_passed = 0usize;

    for &p in primes {
        let ctx = Fp2Ctx::new(p);
        let hp = deuring_hasse_poly(p, &ctx);
        let deg_hp = hp.degree();
        let roots = hp.find_all_roots_fp2(&ctx, &mut rng);
        let mut j_set = BTreeSet::new();
        for &lam in &roots {
            j_set.insert(j_from_lambda_fp2(lam, &ctx));
        }

        let j0 = ctx.zero();
        let j1728 = ctx.embed(1728 % p);
        let s_0 = u64::from(j_set.contains(&j0));
        let s_1728 = u64::from(j_set.contains(&j1728));
        let total_ss_fp2 = j_set.len() as u64;
        let s_gen = total_ss_fp2 - s_0 - s_1728;

        let mut fp_rational_ss = 0u64;
        let mut fp_pointcount_exact = true;
        for &jv in &j_set {
            if jv.c1 == 0 {
                fp_rational_ss += 1;
                let curve = EcCurve::from_j(p, jv.c0);
                if curve.count_points_exact_small() != p + 1 {
                    fp_pointcount_exact = false;
                }
            }
        }
        let fp2_non_fp_ss = total_ss_fp2 - fp_rational_ss;
        let expected_fp_ss = expected_fp_ss_count(p);
        if fp_rational_ss != expected_fp_ss {
            fp_pointcount_exact = false;
        }

        // Exact Eichler-Deuring cleared-denominator check:
        // sum 2/|Aut| = s_gen + s_1728/2 + s_0/3 = (p - 1)/12
        // <=> 12*s_gen + 6*s_1728 + 4*s_0 == p - 1
        let mass_lhs_12 = 12 * s_gen + 6 * s_1728 + 4 * s_0;
        let mass_rhs_12 = p - 1;
        let mass_exact = (roots.len() == deg_hp) && (mass_lhs_12 == mass_rhs_12);
        if mass_exact {
            mass_passed += 1;
        }
        if fp_pointcount_exact {
            fp_parity_passed += 1;
        }

        rows.push(EdMassRow {
            p,
            p_mod_12: p % 12,
            deg_hp,
            hp_roots_fp2: roots.len(),
            s_0,
            s_1728,
            s_gen,
            total_ss_fp2,
            fp_rational_ss,
            fp2_non_fp_ss,
            expected_fp_ss,
            mass_lhs_12,
            mass_rhs_12,
            mass_exact,
            fp_pointcount_exact,
        });
    }

    Panel2AReport {
        rows,
        total_primes: primes.len(),
        mass_passed,
        fp_parity_passed,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

// ============================================================================
// PANEL 2B: Live k=2 Supersingular MOV Break via Miller Tate + Z[i] T_2(F_p) IC
// ============================================================================

/// Evaluate line through P1, P2 (or tangent at P1) at Q = (qx, qy) in F_{p^2}, plus vertical at P1+P2.
fn miller_tate_pairing(
    curve: &EcCurve,
    ctx: &Fp2Ctx,
    p_pt: EcPoint,
    q_x: Fp2,
    q_y: Fp2,
    ell: u64,
    mul_ops: &mut u64,
) -> Fp2 {
    let mut f = ctx.one();
    let mut t = p_pt;
    let bits = 64 - ell.leading_zeros();
    for bit_idx in (0..(bits - 1)).rev() {
        // Double step: f = f^2 * l_{T,T}(Q) / v_{2T}(Q)
        f = ctx.sq(f);
        *mul_ops += 1;
        if let EcPoint::Affine(tx, ty) = t {
            let num = add_mod(
                mul_mod(3, mul_mod(tx, tx, curve.p), curve.p),
                curve.a,
                curve.p,
            );
            let den = add_mod(ty, ty, curve.p);
            let lam = mul_mod(num, inv_mod(den, curve.p).unwrap(), curve.p);
            let x2 = sub_mod(
                mul_mod(lam, lam, curve.p),
                add_mod(tx, tx, curve.p),
                curve.p,
            );
            let y2 = sub_mod(
                mul_mod(lam, sub_mod(tx, x2, curve.p), curve.p),
                ty,
                curve.p,
            );
            // l(Q) = (q_y - ty) - lam * (q_x - tx)
            let l_val = ctx.sub(
                ctx.sub(q_y, ctx.embed(ty)),
                ctx.mul(ctx.embed(lam), ctx.sub(q_x, ctx.embed(tx))),
            );
            let v_val = ctx.sub(q_x, ctx.embed(x2));
            f = ctx.mul(f, l_val);
            *mul_ops += 1;
            if v_val != ctx.zero() {
                f = ctx.mul(f, ctx.inv(v_val).unwrap());
                *mul_ops += 2;
            }
            t = EcPoint::Affine(x2, y2);
        }

        if ((ell >> bit_idx) & 1) == 1 {
            match (t, p_pt) {
                (EcPoint::Affine(tx, ty), EcPoint::Affine(px, py)) => {
                    if tx == px {
                        // T + P = O (final step of Miller loop): vertical line (q_x - tx)
                        let l_val = ctx.sub(q_x, ctx.embed(tx));
                        f = ctx.mul(f, l_val);
                        *mul_ops += 1;
                        t = EcPoint::Inf;
                    } else {
                        let lam = mul_mod(
                            sub_mod(py, ty, curve.p),
                            inv_mod(sub_mod(px, tx, curve.p), curve.p).unwrap(),
                            curve.p,
                        );
                        let x3 = sub_mod(
                            mul_mod(lam, lam, curve.p),
                            add_mod(tx, px, curve.p),
                            curve.p,
                        );
                        let y3 = sub_mod(
                            mul_mod(lam, sub_mod(tx, x3, curve.p), curve.p),
                            ty,
                            curve.p,
                        );
                        let l_val = ctx.sub(
                            ctx.sub(q_y, ctx.embed(ty)),
                            ctx.mul(ctx.embed(lam), ctx.sub(q_x, ctx.embed(tx))),
                        );
                        let v_val = ctx.sub(q_x, ctx.embed(x3));
                        f = ctx.mul(f, l_val);
                        *mul_ops += 1;
                        if v_val != ctx.zero() {
                            f = ctx.mul(f, ctx.inv(v_val).unwrap());
                            *mul_ops += 2;
                        }
                        t = EcPoint::Affine(x3, y3);
                    }
                }
                _ => {
                    t = curve.add(t, p_pt);
                }
            }
        }
    }
    let final_exp = ((curve.p as u128) * (curve.p as u128) - 1) / (ell as u128);
    ctx.pow_counted(f, final_exp, mul_ops)
}

/// 2D Gauss lattice reduction on basis {(1, t), (0, p)} returning two shortest vectors.
fn gauss_reduce_2d(p: i64, t: i64) -> ((i64, i64), (i64, i64), u64) {
    let mut u = (1i64, t);
    let mut v = (0i64, p);
    let mut ops = 0u64;
    let norm = |a: (i64, i64)| -> i128 { (a.0 as i128) * (a.0 as i128) + (a.1 as i128) * (a.1 as i128) };
    let dot = |a: (i64, i64), b: (i64, i64)| -> i128 {
        (a.0 as i128) * (b.0 as i128) + (a.1 as i128) * (b.1 as i128)
    };
    loop {
        if norm(v) < norm(u) {
            std::mem::swap(&mut u, &mut v);
        }
        let nu = norm(u);
        if nu == 0 {
            break;
        }
        let d = dot(u, v);
        let mu = ((2 * d + if d >= 0 { nu } else { -nu }) / (2 * nu)) as i64;
        ops += 1;
        if mu == 0 {
            break;
        }
        v = (v.0 - mu * u.0, v.1 - mu * u.1);
    }
    (u, v, ops)
}

#[derive(Clone, Copy, Debug)]
struct GaussPrime {
    q: u64,
    x: i64,
    y: i64,
    i_mod_q: i64,
    log4: u16,
}

fn build_gaussian_factor_base(bound: u64) -> Vec<GaussPrime> {
    let mut fb = Vec::new();
    for q in 5..=bound {
        if q % 4 == 1 && is_prime_u64(q) {
            let lim = isqrt_u64(q);
            'search: for x in 1..=lim {
                let rem = q - x * x;
                let y = isqrt_u64(rem);
                if y > 0 && y < x && y * y == rem {
                    let i_mod_q = sqrt_mod_prime(q - 1, q).unwrap() as i64;
                    let log4 = ((q as f64).log2() * 4.0).round() as u16;
                    fb.push(GaussPrime {
                        q,
                        x: x as i64,
                        y: y as i64,
                        i_mod_q,
                        log4,
                    });
                    break 'search;
                }
            }
        }
    }
    fb
}

/// Factor (u + v*i) in Z[i] modulo units, (1+i), and inert primes q == 3 mod 4.
/// Returns Some(exponents) if all split prime factors q == 1 mod 4 lie in `fb`.
fn factor_gaussian_vec(
    u: i64,
    v: i64,
    fb: &[GaussPrime],
    ops: &mut u64,
) -> Option<Vec<i32>> {
    if u == 0 && v == 0 {
        return None;
    }
    let g = gcd_u64(u.unsigned_abs(), v.unsigned_abs()) as i64;
    let mut a = u / g;
    let mut b = v / g;
    let mut norm = (a as i128 * a as i128 + b as i128 * b as i128) as u64;
    if norm <= 1 {
        return Some(vec![0i32; fb.len()]);
    }
    // Strip factors of (1+i) (norm 2)
    while norm.is_multiple_of(2) {
        // (a + bi)/(1 + i) = ((a + b) + (b - a)i)/2
        let na = (a + b) / 2;
        let nb = (b - a) / 2;
        a = na;
        b = nb;
        norm /= 2;
    }
    let mut exps = vec![0i32; fb.len()];
    for (idx, gp) in fb.iter().enumerate() {
        *ops += 1;
        while norm.is_multiple_of(gp.q) {
            // Check divisibility by pi = x + y*i: (a + bi)(x - yi) = (ax + by) + (bx - ay)i
            let q_i = gp.q as i128;
            let re_p = (a as i128) * (gp.x as i128) + (b as i128) * (gp.y as i128);
            let im_p = (b as i128) * (gp.x as i128) - (a as i128) * (gp.y as i128);
            if re_p % q_i == 0 && im_p % q_i == 0 {
                a = (re_p / q_i) as i64;
                b = (im_p / q_i) as i64;
                exps[idx] += 1;
            } else {
                // Must be divisible by conj(pi) = x - y*i: (a + bi)(x + yi) = (ax - by) + (ay + bx)i
                let re_c = (a as i128) * (gp.x as i128) - (b as i128) * (gp.y as i128);
                let im_c = (a as i128) * (gp.y as i128) + (b as i128) * (gp.x as i128);
                debug_assert!(re_c % q_i == 0 && im_c % q_i == 0);
                a = (re_c / q_i) as i64;
                b = (im_c / q_i) as i64;
                exps[idx] -= 1;
            }
            norm /= gp.q;
        }
        if norm == 1 {
            return Some(exps);
        }
    }
    None
}

/// Gaussian elimination over F_ell solving A * x = rhs.
fn solve_linear_mod_ell(
    mut rows: Vec<Vec<u64>>,
    mut rhs: Vec<u64>,
    ncols: usize,
    ell: u64,
    ops: &mut u64,
) -> Option<Vec<u64>> {
    let nrows = rows.len();
    let mut piv_row = 0usize;
    let mut piv_col = vec![None; ncols];
    for col in 0..ncols {
        let mut found = None;
        for (r, row) in rows.iter().enumerate().skip(piv_row) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let r = found?;
        rows.swap(piv_row, r);
        rhs.swap(piv_row, r);
        let inv_p = inv_mod(rows[piv_row][col], ell)?;
        for entry in rows[piv_row].iter_mut().take(ncols).skip(col) {
            *entry = mul_mod(*entry, inv_p, ell);
            *ops += 1;
        }
        rhs[piv_row] = mul_mod(rhs[piv_row], inv_p, ell);
        let pivot_slice = rows[piv_row].clone();
        for rr in 0..nrows {
            if rr == piv_row {
                continue;
            }
            let factor = rows[rr][col];
            if factor == 0 {
                continue;
            }
            for (entry, &pv) in rows[rr]
                .iter_mut()
                .zip(pivot_slice.iter())
                .take(ncols)
                .skip(col)
            {
                let sub = mul_mod(factor, pv, ell);
                *entry = sub_mod(*entry, sub, ell);
                *ops += 1;
            }
            let sub_r = mul_mod(factor, rhs[piv_row], ell);
            rhs[rr] = sub_mod(rhs[rr], sub_r, ell);
        }
        piv_col[col] = Some(piv_row);
        piv_row += 1;
    }
    let mut sol = vec![0u64; ncols];
    for (c, pr) in piv_col.into_iter().enumerate() {
        sol[c] = rhs[pr?];
    }
    Some(sol)
}

#[derive(Clone, Debug)]
pub struct MovRow {
    pub bits: u32,
    pub j_mode: String,
    pub p: u64,
    pub ell: u64,
    pub cofactor: u64,
    pub fb_size: usize,
    pub fb_bound: u64,
    pub mov_verified: bool,
    pub rho_verified: bool,
    pub mov_trials: u64,
    pub mov_ops: u64,
    pub rho_steps: u64,
    pub rho_field_ops: u64,
    pub mov_wall_us: f64,
    pub rho_wall_us: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2BReport {
    pub rows: Vec<MovRow>,
    pub total_curves: usize,
    pub mov_verified_count: usize,
    pub rho_verified_count: usize,
    pub ols_mov_ops: OlsFit,
    pub ols_mov_trials: OlsFit,
    pub ols_rho_ops: OlsFit,
    pub wall_ms: f64,
}

struct T2Params {
    p: u64,
    ell: u64,
    cofactor: u64,
}

fn solve_t2_index_calculus(
    params: T2Params,
    g: Fp2,
    h: Fp2,
    ctx: &Fp2Ctx,
    fb: &[GaussPrime],
    rng: &mut SplitMix64,
) -> Option<(u64, u64, u64)> {
    let T2Params { p, ell, cofactor } = params;
    let f_len = fb.len();
    let target_rels = f_len + 8;
    let mut mat: Vec<Vec<u64>> = Vec::with_capacity(target_rels + 4);
    let mut rhs: Vec<u64> = Vec::with_capacity(target_rels + 4);
    let mut col_seen = vec![false; f_len];
    let mut trials = 0u64;
    let mut ops = 0u64;
    const LINE_L: i64 = 6;
    const SIEVE_LEN: usize = (2 * LINE_L + 1) as usize;

    let mut r = 1 + rng.next_range(ell - 1);
    let mut z = ctx.pow_counted(g, r as u128, &mut ops);

    while mat.len() < target_rels || col_seen.iter().any(|&s| !s) {
        trials += 1;
        if z.c0 != p - 1 && z.c1 != 0 {
            let denom = add_mod(z.c0, 1, p);
            if let Some(inv_d) = inv_mod(denom, p) {
                let t = mul_mod(z.c1, inv_d, p) as i64;
                let (u, v, g_ops) = gauss_reduce_2d(p as i64, t);
                ops += g_ops + 2;

                // Quadratic line sieve over c in [-LINE_L, LINE_L] for w(c) = c*u + v
                let mut logs = [0u16; SIEVE_LEN];
                for gp in fb {
                    let q = gp.q as i64;
                    for sign in [1i64, -1i64] {
                        let coef = (u.0 + sign * gp.i_mod_q * u.1).rem_euclid(q) as u64;
                        if coef == 0 {
                            continue;
                        }
                        let rhs_q = (-(v.0 + sign * gp.i_mod_q * v.1)).rem_euclid(q) as u64;
                        let c0 = mul_mod(rhs_q, inv_mod(coef, gp.q).unwrap(), gp.q) as i64;
                        let mut idx = (c0 + LINE_L).rem_euclid(q) as usize;
                        while idx < SIEVE_LEN {
                            logs[idx] = logs[idx].saturating_add(gp.log4);
                            ops += 1;
                            idx += gp.q as usize;
                        }
                    }
                }

                for (idx, &lg) in logs.iter().enumerate() {
                    let c = (idx as i64) - LINE_L;
                    let a = c * u.0 + v.0;
                    let b = c * u.1 + v.1;
                    if a == 0 && b == 0 {
                        continue;
                    }
                    let n = (a as i128 * a as i128 + b as i128 * b as i128) as u64;
                    let n_odd = n >> n.trailing_zeros();
                    let bits = 64 - n_odd.leading_zeros();
                    let thresh = bits.saturating_sub(6) as u16 * 4;
                    if lg >= thresh {
                        if let Some(exps) = factor_gaussian_vec(a, b, fb, &mut ops) {
                            if exps.iter().any(|&e| e != 0) {
                                for (col, &e) in exps.iter().enumerate() {
                                    if e != 0 {
                                        col_seen[col] = true;
                                    }
                                }
                                let row: Vec<u64> = exps
                                    .into_iter()
                                    .map(|e| mod_i128(e as i128, ell))
                                    .collect();
                                mat.push(row);
                                rhs.push(mul_mod(cofactor % ell, r, ell));
                                if mat.len() >= target_rels && col_seen.iter().all(|&s| s) {
                                    break;
                                }
                            }
                        }
                    }
                }
            }
        }
        r = add_mod(r, 1, ell);
        if r == 0 {
            r = 1;
            z = g;
        } else {
            z = ctx.mul(z, g);
            ops += 1;
        }
        if trials > 25_000 {
            return None;
        }
    }

    let fb_logs = solve_linear_mod_ell(mat, rhs, f_len, ell, &mut ops)?;

    // Descent phase: find smooth z = h * g^r via same line sieve
    let mut r_d = 1 + rng.next_range(ell - 1);
    let mut z_d = ctx.mul(h, ctx.pow_counted(g, r_d as u128, &mut ops));
    ops += 1;
    let inv_cof = inv_mod(cofactor % ell, ell)?;
    for _ in 0..10_000 {
        trials += 1;
        if z_d.c0 != p - 1 && z_d.c1 != 0 {
            let denom = add_mod(z_d.c0, 1, p);
            if let Some(inv_d) = inv_mod(denom, p) {
                let t = mul_mod(z_d.c1, inv_d, p) as i64;
                let (u, v, g_ops) = gauss_reduce_2d(p as i64, t);
                ops += g_ops + 2;
                for c in -LINE_L..=LINE_L {
                    let a = c * u.0 + v.0;
                    let b = c * u.1 + v.1;
                    if let Some(exps) = factor_gaussian_vec(a, b, fb, &mut ops) {
                        let mut acc = 0u64;
                        for (&e, &lg) in exps.iter().zip(fb_logs.iter()) {
                            let em = mod_i128(e as i128, ell);
                            acc = add_mod(acc, mul_mod(em, lg, ell), ell);
                        }
                        let k_plus_r = mul_mod(acc, inv_cof, ell);
                        let k_rec = sub_mod(k_plus_r, r_d, ell);
                        return Some((k_rec, trials, ops));
                    }
                }
            }
        }
        r_d = add_mod(r_d, 1, ell);
        if r_d == 0 {
            r_d = 1;
            z_d = ctx.mul(h, g);
        } else {
            z_d = ctx.mul(z_d, g);
        }
        ops += 1;
    }
    None
}

pub fn run_panel2b(rungs: &[(u32, usize)], seed: u64) -> Panel2BReport {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::new();
    let mut mov_verified_count = 0usize;
    let mut rho_verified_count = 0usize;
    let mut used_primes = BTreeSet::new();
    let mut curve_idx = 0usize;

    for &(bits, count) in rungs {
        let p_lo = 1u64 << (bits - 1);
        let p_hi = (1u64 << bits) - 1;
        for _ in 0..count {
            let use_j0 = curve_idx % 2 == 1;
            let cofactor = if use_j0 { 12u64 } else { 4u64 };
            // Find prime p = cofactor * ell - 1 in [p_lo, p_hi] with ell prime
            let ell_lo = (p_lo + 1).div_ceil(cofactor);
            let ell_hi = (p_hi + 1) / cofactor;
            let (p, ell) = loop {
                let ell_cand = ell_lo + rng.next_range(ell_hi - ell_lo + 1);
                if ell_cand > 11 && is_prime_u64(ell_cand) {
                    let p_cand = cofactor * ell_cand - 1;
                    if p_cand >= p_lo
                        && p_cand <= p_hi
                        && is_prime_u64(p_cand)
                        && !used_primes.contains(&p_cand)
                    {
                        used_primes.insert(p_cand);
                        break (p_cand, ell_cand);
                    }
                }
            };

            let (curve, j_mode) = if use_j0 {
                (EcCurve::new(p, 0, 1), "j0".to_string())
            } else {
                (EcCurve::new(p, 1, 0), "j1728".to_string())
            };
            // Generator G of exact prime order ell
            let g_pt = loop {
                let pt = curve.random_point(&mut rng);
                let cand = curve.scalar_mul(pt, cofactor);
                if cand != EcPoint::Inf && curve.scalar_mul(cand, ell) == EcPoint::Inf {
                    break cand;
                }
            };
            let secret_k = 2 + rng.next_range(ell - 3);
            let q_pt = curve.scalar_mul(g_pt, secret_k);

            // Live k=2 MOV solve (Miller Tate pairing + Z[i] T_2(F_p) index calculus)
            let tm = Instant::now();
            let ctx = Fp2Ctx::new(p); // p == 3 mod 4 => non_res = p - 1 = -1 (F_p[i]!)
            let (phi_gx, phi_gy) = match g_pt {
                EcPoint::Affine(gx, gy) => {
                    if use_j0 {
                        // omega = (-1 + i*sqrt(3))/2 in F_p[i]
                        let s3 = sqrt_mod_prime(3, p).unwrap();
                        let inv2 = p.div_ceil(2);
                        let omega = Fp2 {
                            c0: mul_mod(p - 1, inv2, p),
                            c1: mul_mod(s3, inv2, p),
                        };
                        (ctx.mul(omega, ctx.embed(gx)), ctx.embed(gy))
                    } else {
                        // (-x, i*y)
                        (ctx.embed(sub_mod(0, gx, p)), Fp2 { c0: 0, c1: gy })
                    }
                }
                EcPoint::Inf => unreachable!(),
            };
            let mut pair_ops = 0u64;
            let g_t2 = miller_tate_pairing(&curve, &ctx, g_pt, phi_gx, phi_gy, ell, &mut pair_ops);
            let h_t2 = miller_tate_pairing(&curve, &ctx, q_pt, phi_gx, phi_gy, ell, &mut pair_ops);

            // Optimal L_p(1/2) factor base bound
            let lnp = (p as f64).ln();
            let fb_bound = ((0.85 * (0.85 * (lnp * lnp.ln()).sqrt()).exp()).ceil() as u64).max(37);
            let fb = build_gaussian_factor_base(fb_bound);
            let mut mov_verified = false;
            let mut mov_trials = 0u64;
            let mut mov_ops = pair_ops;
            for attempt in 0..8 {
                let mut ic_rng = SplitMix64::new(seed ^ ((curve_idx as u64 + 1) << 20) ^ attempt);
                if let Some((k_rec, trials, ic_ops)) = solve_t2_index_calculus(
                    T2Params { p, ell, cofactor },
                    g_t2,
                    h_t2,
                    &ctx,
                    &fb,
                    &mut ic_rng,
                ) {
                    mov_trials += trials;
                    mov_ops += ic_ops;
                    if curve.scalar_mul(g_pt, k_rec) == q_pt {
                        mov_verified = true;
                        break;
                    }
                }
            }
            let mov_wall_us = tm.elapsed().as_secs_f64() * 1e6;

            // Matched W=16 Pollard rho on exact same (curve, g_pt, q_pt, ell)
            let tr = Instant::now();
            let rho = pollard_rho_w16_neg(
                &curve,
                g_pt,
                q_pt,
                ell,
                seed ^ 0x55AA_0000 ^ (curve_idx as u64),
            );
            let rho_wall_us = tr.elapsed().as_secs_f64() * 1e6;

            if mov_verified {
                mov_verified_count += 1;
            }
            if rho.verified {
                rho_verified_count += 1;
            }
            rows.push(MovRow {
                bits,
                j_mode,
                p,
                ell,
                cofactor,
                fb_size: fb.len(),
                fb_bound,
                mov_verified,
                rho_verified: rho.verified,
                mov_trials,
                mov_ops,
                rho_steps: rho.steps,
                rho_field_ops: rho.field_ops,
                mov_wall_us,
                rho_wall_us,
            });
            curve_idx += 1;
        }
    }

    let xs: Vec<f64> = rows.iter().map(|r| (r.ell as f64).log2()).collect();
    let ys_mov_ops: Vec<f64> = rows.iter().map(|r| (r.mov_ops as f64).log2()).collect();
    let ys_mov_trials: Vec<f64> = rows.iter().map(|r| (r.mov_trials as f64).log2()).collect();
    let ys_rho_ops: Vec<f64> = rows
        .iter()
        .map(|r| (r.rho_field_ops as f64).log2())
        .collect();

    Panel2BReport {
        total_curves: rows.len(),
        mov_verified_count,
        rho_verified_count,
        ols_mov_ops: ols_fit(&xs, &ys_mov_ops),
        ols_mov_trials: ols_fit(&xs, &ys_mov_trials),
        ols_rho_ops: ols_fit(&xs, &ys_rho_ops),
        rows,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

// ============================================================================
// PANEL 3: Cold Prime-Order E(F_p) Zero-Overlap & j-Proximity Independence Wall
// ============================================================================

/// Evaluate classical modular polynomial Phi_2(j0, Y) = Y^3 + c2*Y^2 + c1*Y + c0 in F_{p^2}[Y].
fn phi2_coeffs_fp2(j0: Fp2, ctx: &Fp2Ctx) -> (Fp2, Fp2, Fp2) {
    let p = ctx.p;
    let m = |v: i128| ctx.embed(mod_i128(v, p));
    let x = j0;
    let x2 = ctx.sq(x);
    let x3 = ctx.mul(x2, x);
    let c0 = ctx.add(
        ctx.add(
            ctx.sub(x3, ctx.mul(m(162_000), x2)),
            ctx.mul(m(8_748_000_000), x),
        ),
        m(-157_464_000_000_000),
    );
    let c1 = ctx.add(
        ctx.add(ctx.mul(m(1488), x2), ctx.mul(m(40_773_375), x)),
        m(8_748_000_000),
    );
    let c2 = ctx.add(ctx.sub(ctx.mul(m(1488), x), x2), m(-162_000));
    (c0, c1, c2)
}

fn phi2_other_roots_from_parent(j: Fp2, parent: Fp2, ctx: &Fp2Ctx) -> [Fp2; 2] {
    let (_c0, c1, c2) = phi2_coeffs_fp2(j, ctx);
    // Divide monic cubic Y^3 + c2*Y^2 + c1*Y + c0 by (Y - parent) -> Y^2 + b1*Y + b0
    let b1 = ctx.add(c2, parent);
    let b0 = ctx.add(c1, ctx.mul(parent, b1));
    let disc = ctx.sub(ctx.sq(b1), ctx.mul(ctx.embed(4), b0));
    let sr = ctx.sqrt(disc).unwrap();
    let inv2 = ctx.embed(ctx.p.div_ceil(2));
    let neg_b1 = ctx.neg(b1);
    let r1 = ctx.mul(ctx.add(neg_b1, sr), inv2);
    let r2 = ctx.mul(ctx.sub(neg_b1, sr), inv2);
    [r1, r2]
}

/// Fast exact supersingular check for p >= 17.
fn is_supersingular_fp_fast(p: u64, j: u64, rng: &mut SplitMix64) -> bool {
    let c = EcCurve::from_j(p, j);
    for _ in 0..3 {
        let pt = c.random_point(rng);
        if c.scalar_mul(pt, p + 1) != EcPoint::Inf {
            return false;
        }
    }
    true
}

/// Find one F_p-rational supersingular j-invariant seed via h=1, h=2 non-split discriminants.
fn find_one_ss_seed(p: u64, rng: &mut SplitMix64) -> u64 {
    for &(d, jv) in &HEEGNER_H1 {
        if kronecker_odd_prime(d, p) != 1 {
            return mod_i128(jv, p);
        }
    }
    for &(d, bd, cd) in &HILBERT_H2 {
        if kronecker_odd_prime(d, p) == -1 {
            let b = mod_i128(bd, p);
            let c = mod_i128(cd, p);
            let disc = sub_mod(mul_mod(b, b, p), mul_mod(4, c, p), p);
            if let Some(sr) = sqrt_mod_prime(disc, p) {
                let inv2 = p.div_ceil(2);
                let r1 = mul_mod(sub_mod(sr, b, p), inv2, p);
                if is_supersingular_fp_fast(p, r1, rng) {
                    return r1;
                }
            }
        }
    }
    unreachable!("every prime p>=5 has a non-split small Heegner discriminant")
}

/// Enumerate 100% of F_p-rational (and F_{p^2}) supersingular j-invariants via connected Phi_2 BFS over F_{p^2}.
fn enumerate_fp_supersingular_j(p: u64, rng: &mut SplitMix64) -> (Vec<u64>, u64) {
    let expected = expected_fp_ss_count(p);
    let ctx = Fp2Ctx::new(p);
    let seed_j = ctx.embed(find_one_ss_seed(p, rng));

    let mut seen = BTreeSet::new();
    let mut queue: VecDeque<(Fp2, Fp2)> = VecDeque::new();
    seen.insert(seed_j);

    // Solve cubic Phi_2(seed_j, Y) = 0 over F_{p^2} once at root
    let (c0, c1, c2) = phi2_coeffs_fp2(seed_j, &ctx);
    let cubic = Fp2Poly::trim(vec![c0, c1, c2, ctx.one()]);
    for nb in cubic.find_all_roots_fp2(&ctx, rng) {
        if seen.insert(nb) {
            queue.push_back((nb, seed_j));
        }
    }

    while let Some((cur, parent)) = queue.pop_front() {
        for nb in phi2_other_roots_from_parent(cur, parent, &ctx) {
            if seen.insert(nb) {
                queue.push_back((nb, cur));
            }
        }
    }

    let fp_js: Vec<u64> = seen
        .into_iter()
        .filter(|j| j.c1 == 0)
        .map(|j| j.c0)
        .collect();
    (fp_js, expected)
}

fn circular_dist_norm(a: u64, b: u64, p: u64) -> f64 {
    let diff = a.abs_diff(b);
    let d = diff.min(p - diff);
    (d as f64) / (p as f64)
}

fn eval_h2_mod_p(j: u64, bd: i128, cd: i128, p: u64) -> u64 {
    let j2 = mul_mod(j, j, p);
    let b = mod_i128(bd, p);
    let c = mod_i128(cd, p);
    add_mod(add_mod(j2, mul_mod(b, j, p), p), c, p)
}

#[derive(Clone, Debug)]
pub struct ColdCurveRow {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub trace: i64,
    pub j_inv: u64,
    pub is_ss: bool,
    pub is_anomalous: bool,
    pub is_h1_heegner: bool,
    pub is_h2_hilbert: bool,
    pub fp_ss_found: usize,
    pub fp_ss_expected: u64,
    pub d_j_heeg: f64,
    pub d_j_ss: f64,
    pub rho_verified: usize,
    pub rho_mean_steps: f64,
    pub rho_mean_field_ops: f64,
    pub rho_max_ram_bytes: usize,
    pub s_rho_norm: f64,
    pub auc_f1: f64,
    pub z_f1: f64,
    pub mi_f1: f64,
    pub auc_f2: f64,
    pub z_f2: f64,
    pub mi_f2: f64,
    pub auc_f3: f64,
    pub z_f3: f64,
    pub mi_f3: f64,
    pub max_abs_z: f64,
    pub leaked: bool,
}

#[derive(Clone, Debug)]
pub struct Panel3Report {
    pub rows: Vec<ColdCurveRow>,
    pub total_curves: usize,
    pub ss_hits: usize,
    pub anomalous_hits: usize,
    pub h1_hits: usize,
    pub h2_hits: usize,
    pub fp_ss_complete_curves: usize,
    pub total_rho_solves: usize,
    pub total_rho_verified: usize,
    pub rho_max_ram_bytes: usize,
    pub ols_cold_rho_ops: OlsFit,
    pub pearson_r_heeg: f64,
    pub welch_z_heeg: f64,
    pub pearson_r_ss: f64,
    pub welch_z_ss: f64,
    pub total_leakage_targets: usize,
    pub mean_auc_f1: f64,
    pub mean_auc_f2: f64,
    pub mean_auc_f3: f64,
    pub max_mi_bc: f64,
    pub max_abs_z_overall: f64,
    pub leaked_curves: usize,
    pub wall_ms: f64,
}

pub fn run_panel3(
    rungs: &[u32],
    curves_per_rung: usize,
    rho_targets_per_curve: usize,
    leakage_targets_per_curve: usize,
    seed: u64,
) -> Panel3Report {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::with_capacity(rungs.len() * curves_per_rung);
    let mut used_primes = BTreeSet::new();

    for &bits in rungs {
        let p_lo = 1u64 << (bits - 1);
        let p_hi = (1u64 << bits) - 1;
        for _ in 0..curves_per_rung {
            // Sample a fresh prime p
            let p = loop {
                let cand = (p_lo + rng.next_range(p_hi - p_lo + 1)) | 1;
                if cand >= p_lo && cand <= p_hi && is_prime_u64(cand) && !used_primes.contains(&cand)
                {
                    used_primes.insert(cand);
                    break cand;
                }
            };
            // Sample random (a, b) with ZERO j-filtering until prime order N != p
            let (curve, order) = loop {
                let a = 1 + rng.next_range(p - 1);
                let b = 1 + rng.next_range(p - 1);
                let c = EcCurve::new(p, a, b);
                if !c.is_nonsingular() {
                    continue;
                }
                if let Some(n) = c.prime_order_fast(&mut rng) {
                    if n != p {
                        break (c, n);
                    }
                }
            };

            let trace = (p as i64) + 1 - (order as i64);
            let j_inv = curve.j_invariant();
            let is_ss = trace == 0;
            let is_anomalous = trace == 1;
            let heeg_j_mod: Vec<u64> = HEEGNER_H1.iter().map(|&(_, jv)| mod_i128(jv, p)).collect();
            let is_h1_heegner = heeg_j_mod.contains(&j_inv);
            let is_h2_hilbert = HILBERT_H2
                .iter()
                .any(|&(_, bd, cd)| eval_h2_mod_p(j_inv, bd, cd, p) == 0);

            let (ss_js, expected_ss) = enumerate_fp_supersingular_j(p, &mut rng);
            let d_j_heeg = heeg_j_mod
                .iter()
                .map(|&hj| circular_dist_norm(j_inv, hj, p))
                .fold(1.0_f64, f64::min);
            let d_j_ss = ss_js
                .iter()
                .map(|&sj| circular_dist_norm(j_inv, sj, p))
                .fold(1.0_f64, f64::min);

            let g_pt = loop {
                let pt = curve.random_point(&mut rng);
                if pt != EcPoint::Inf {
                    break pt;
                }
            };

            // 4 live W=16 negation Pollard-rho solves per curve
            let mut rho_verified = 0usize;
            let mut steps_sum = 0u64;
            let mut fops_sum = 0u64;
            let mut max_ram = 0usize;
            for t_idx in 0..rho_targets_per_curve {
                let k = 2 + rng.next_range(order - 3);
                let q_pt = curve.scalar_mul(g_pt, k);
                let res = pollard_rho_w16_neg(
                    &curve,
                    g_pt,
                    q_pt,
                    order,
                    seed ^ (p << 12) ^ (t_idx as u64),
                );
                if res.verified {
                    rho_verified += 1;
                }
                steps_sum += res.steps;
                fops_sum += res.field_ops;
                if res.ram_bytes > max_ram {
                    max_ram = res.ram_bytes;
                }
            }
            let rho_mean_steps = steps_sum as f64 / rho_targets_per_curve as f64;
            let rho_mean_field_ops = fops_sum as f64 / rho_targets_per_curve as f64;
            let expected_neg_rho = (std::f64::consts::PI * (order as f64) / 4.0).sqrt();
            let s_rho_norm = rho_mean_steps / expected_neg_rho;

            // 1,000 random targets for j-proximity scalar leakage audit
            let mut f1 = Vec::with_capacity(leakage_targets_per_curve);
            let mut f2 = Vec::with_capacity(leakage_targets_per_curve);
            let mut f3 = Vec::with_capacity(leakage_targets_per_curve);
            let mut labels = Vec::with_capacity(leakage_targets_per_curve);
            for _ in 0..leakage_targets_per_curve {
                let k = 1 + rng.next_range(order - 1);
                let q_pt = curve.scalar_mul(g_pt, k);
                let xq = match q_pt {
                    EcPoint::Affine(x, _) => x,
                    EcPoint::Inf => 0,
                };
                // Feature 1: circular mod-p distance from x_Q to nearest h=1 Heegner j
                let d1 = heeg_j_mod
                    .iter()
                    .map(|&hj| circular_dist_norm(xq, hj, p))
                    .fold(1.0_f64, f64::min);
                // Feature 2: circular mod-p distance from (x_Q * j(E)) mod p to nearest supersingular j
                let xj = mul_mod(xq, j_inv, p);
                let d2 = ss_js
                    .iter()
                    .map(|&sj| circular_dist_norm(xj, sj, p))
                    .fold(1.0_f64, f64::min);
                // Feature 3: circular mod-p distance from (x_Q^3 + a*x_Q + b) to j(E)
                let x2 = mul_mod(xq, xq, p);
                let rhs = add_mod(
                    add_mod(mul_mod(x2, xq, p), mul_mod(curve.a, xq, p), p),
                    curve.b,
                    p,
                );
                let d3 = circular_dist_norm(rhs, j_inv, p);
                f1.push(d1);
                f2.push(d2);
                f3.push(d3);
                labels.push((k & 1) as u8);
            }

            let (auc_f1, z_f1) = roc_auc(&f1, &labels);
            let mi_f1 = mi_bc_8bin(&f1, &labels);
            let (auc_f2, z_f2) = roc_auc(&f2, &labels);
            let mi_f2 = mi_bc_8bin(&f2, &labels);
            let (auc_f3, z_f3) = roc_auc(&f3, &labels);
            let mi_f3 = mi_bc_8bin(&f3, &labels);
            let max_abs_z = z_f1.abs().max(z_f2.abs()).max(z_f3.abs());
            // Bonferroni over 28 * 3 = 84 tests: |Z| > 3.5 (~p < 0.0005, familywise < 0.04)
            let leaked = max_abs_z > 3.5;

            rows.push(ColdCurveRow {
                bits,
                p,
                a: curve.a,
                b: curve.b,
                order,
                trace,
                j_inv,
                is_ss,
                is_anomalous,
                is_h1_heegner,
                is_h2_hilbert,
                fp_ss_found: ss_js.len(),
                fp_ss_expected: expected_ss,
                d_j_heeg,
                d_j_ss,
                rho_verified,
                rho_mean_steps,
                rho_mean_field_ops,
                rho_max_ram_bytes: max_ram,
                s_rho_norm,
                auc_f1,
                z_f1,
                mi_f1,
                auc_f2,
                z_f2,
                mi_f2,
                auc_f3,
                z_f3,
                mi_f3,
                max_abs_z,
                leaked,
            });
        }
    }

    let total_curves = rows.len();
    let ss_hits = rows.iter().filter(|r| r.is_ss).count();
    let anomalous_hits = rows.iter().filter(|r| r.is_anomalous).count();
    let h1_hits = rows.iter().filter(|r| r.is_h1_heegner).count();
    let h2_hits = rows.iter().filter(|r| r.is_h2_hilbert).count();
    let fp_ss_complete_curves = rows
        .iter()
        .filter(|r| r.fp_ss_found as u64 == r.fp_ss_expected)
        .count();
    let total_rho_solves = total_curves * rho_targets_per_curve;
    let total_rho_verified: usize = rows.iter().map(|r| r.rho_verified).sum();
    let rho_max_ram_bytes = rows
        .iter()
        .map(|r| r.rho_max_ram_bytes)
        .max()
        .unwrap_or(0);

    let xs_n: Vec<f64> = rows.iter().map(|r| (r.order as f64).log2()).collect();
    let ys_rho: Vec<f64> = rows.iter().map(|r| r.rho_mean_field_ops.log2()).collect();
    let ols_cold_rho_ops = ols_fit(&xs_n, &ys_rho);

    let d_heeg: Vec<f64> = rows.iter().map(|r| r.d_j_heeg).collect();
    let d_ss: Vec<f64> = rows.iter().map(|r| r.d_j_ss).collect();
    let s_rhos: Vec<f64> = rows.iter().map(|r| r.s_rho_norm).collect();
    let pearson_r_heeg = pearson_r(&d_heeg, &s_rhos);
    let pearson_r_ss = pearson_r(&d_ss, &s_rhos);

    let mut idx_h: Vec<usize> = (0..total_curves).collect();
    idx_h.sort_by(|&a, &b| rows[a].d_j_heeg.total_cmp(&rows[b].d_j_heeg));
    let half = total_curves / 2;
    let close_h: Vec<f64> = idx_h[..half].iter().map(|&i| rows[i].s_rho_norm).collect();
    let far_h: Vec<f64> = idx_h[half..].iter().map(|&i| rows[i].s_rho_norm).collect();
    let welch_z_heeg = welch_z(&close_h, &far_h);

    let mut idx_s: Vec<usize> = (0..total_curves).collect();
    idx_s.sort_by(|&a, &b| rows[a].d_j_ss.total_cmp(&rows[b].d_j_ss));
    let close_s: Vec<f64> = idx_s[..half].iter().map(|&i| rows[i].s_rho_norm).collect();
    let far_s: Vec<f64> = idx_s[half..].iter().map(|&i| rows[i].s_rho_norm).collect();
    let welch_z_ss = welch_z(&close_s, &far_s);

    let mean_auc_f1 = rows.iter().map(|r| r.auc_f1).sum::<f64>() / total_curves as f64;
    let mean_auc_f2 = rows.iter().map(|r| r.auc_f2).sum::<f64>() / total_curves as f64;
    let mean_auc_f3 = rows.iter().map(|r| r.auc_f3).sum::<f64>() / total_curves as f64;
    let max_mi_bc = rows
        .iter()
        .map(|r| r.mi_f1.max(r.mi_f2).max(r.mi_f3))
        .fold(0.0_f64, f64::max);
    let max_abs_z_overall = rows.iter().map(|r| r.max_abs_z).fold(0.0_f64, f64::max);
    let leaked_curves = rows.iter().filter(|r| r.leaked).count();

    Panel3Report {
        rows,
        total_curves,
        ss_hits,
        anomalous_hits,
        h1_hits,
        h2_hits,
        fp_ss_complete_curves,
        total_rho_solves,
        total_rho_verified,
        rho_max_ram_bytes,
        ols_cold_rho_ops,
        pearson_r_heeg,
        welch_z_heeg,
        pearson_r_ss,
        welch_z_ss,
        total_leakage_targets: total_curves * leakage_targets_per_curve,
        mean_auc_f1,
        mean_auc_f2,
        mean_auc_f3,
        max_mi_bc,
        max_abs_z_overall,
        leaked_curves,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}
