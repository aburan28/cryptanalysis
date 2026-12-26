#![forbid(unsafe_code)]

use crate::arith::{
    add_mod_u128, count_nontrivial_factors_u64, crt_u128, gcd_u128, inv_mod_u128, mul_mod_u128,
    pow_u128, q_adic_valuation, sqrt_mod_p, sub_mod_u128, SplitMix64,
};
use crate::ec_ring::{
    find_prime_order_curve_for_prime, AffPoint, CurveFp, CurveRing, ProjPoint,
};
use crate::stats::{miller_madow_mi_bits, pearson_z, roc_auc};

/// Panel 1A record: Quadratic Hensel–Newton lifting from `Z/qZ` to `Z/q^{16}Z`.
#[derive(Clone, Debug)]
pub struct HenselLiftRow {
    pub q: u64,
    pub poly_kind: &'static str,
    pub valuations: [u32; 5], // v_q(f(x_t)) for t = 0, 1, 2, 3, 4 (target >= 1, 2, 4, 8, 16)
    pub exact_doubling_ok: bool,
    pub final_mod_q16_zero: bool,
}

/// Evaluate polynomial `c0 + c1*x + c2*x^2 + c3*x^3 (mod M)` and its derivative.
fn eval_poly_and_deriv(coeffs: &[u128; 4], x: u128, m: u128) -> (u128, u128) {
    let c0 = coeffs[0] % m;
    let c1 = coeffs[1] % m;
    let c2 = coeffs[2] % m;
    let c3 = coeffs[3] % m;
    let x2 = mul_mod_u128(x, x, m);
    let x3 = mul_mod_u128(x2, x, m);
    let fx = add_mod_u128(
        add_mod_u128(c0, mul_mod_u128(c1, x, m), m),
        add_mod_u128(mul_mod_u128(c2, x2, m), mul_mod_u128(c3, x3, m), m),
        m,
    );
    let two_c2 = add_mod_u128(c2, c2, m);
    let three_c3 = add_mod_u128(add_mod_u128(c3, c3, m), c3, m);
    let dfx = add_mod_u128(
        add_mod_u128(c1, mul_mod_u128(two_c2, x, m), m),
        mul_mod_u128(three_c3, x2, m),
        m,
    );
    (fx, dfx)
}

/// Run Panel 1A: 24 quadratic Hensel–Newton lifts across 12 primes (`q in [11, 97]`, 2 polys/prime).
pub fn run_panel1a_quadratic_hensel(primes: &[u64], rng: &mut SplitMix64) -> Vec<HenselLiftRow> {
    let mut rows = Vec::with_capacity(primes.len() * 2);
    for &q in primes {
        let q128 = q as u128;
        let q16 = pow_u128(q128, 16);

        // Poly 0: Elliptic curve y-coordinate lift f(y) = y^2 - c (mod q^16)
        let y0 = (1 + rng.gen_range_u64(q - 1)) as u128; // 2*y0 != 0 mod q
        let c_lift = (y0 * y0) % q128 + q128 * (1 + rng.gen_range_u128(pow_u128(q128, 8)));
        let c_mod = c_lift % q16;
        let quad_coeffs = [sub_mod_u128(0, c_mod, q16), 0, 1, 0];
        rows.push(lift_single_poly(q, "ec_sqrt_quadratic", &quad_coeffs, y0));

        // Poly 1: Cubic f(x) = x^3 + c2*x^2 + c1*x + c0 with guaranteed simple root x0 mod q
        let (x0, cubic_coeffs) = loop {
            let x0 = rng.gen_range_u64(q) as u128;
            let c3 = 1u128;
            let c2 = rng.gen_range_u128(q16);
            let c1 = rng.gen_range_u128(q16);
            // Choose c0 so f(x0) == 0 mod q, with random higher q-adic digits
            let partial = (x0 * x0 * x0 + (c2 % q128) * x0 * x0 + (c1 % q128) * x0) % q128;
            let c0_base = (q128 - partial) % q128;
            let c0 = (c0_base + q128 * rng.gen_range_u128(q16 / q128)) % q16;
            let coeffs = [c0, c1, c2, c3];
            let (fx, dfx) = eval_poly_and_deriv(&coeffs, x0, q128);
            if fx == 0 && dfx != 0 {
                break (x0, coeffs);
            }
        };
        rows.push(lift_single_poly(q, "cubic_simple_root", &cubic_coeffs, x0));
    }
    rows
}

fn lift_single_poly(
    q: u64,
    poly_kind: &'static str,
    coeffs: &[u128; 4],
    x0: u128,
) -> HenselLiftRow {
    let q128 = q as u128;
    let q16 = pow_u128(q128, 16);
    let mut x = x0 % q128;
    let mut valuations = [0u32; 5];

    let (fx0, _) = eval_poly_and_deriv(coeffs, x, q16);
    valuations[0] = q_adic_valuation(fx0, q128, 16);

    let mut doubling_ok = valuations[0] >= 1;
    let mut target_exp = 1u32;
    for slot in valuations.iter_mut().skip(1) {
        target_exp *= 2; // 2, 4, 8, 16
        let mod_next = pow_u128(q128, target_exp);
        let (fx, dfx) = eval_poly_and_deriv(coeffs, x, mod_next);
        let inv_dfx = inv_mod_u128(dfx, mod_next).expect("simple root has unit derivative");
        let step = mul_mod_u128(fx, inv_dfx, mod_next);
        x = sub_mod_u128(x, step, mod_next);
        let (fx_full, _) = eval_poly_and_deriv(coeffs, x, q16);
        let v = q_adic_valuation(fx_full, q128, 16);
        *slot = v;
        if v < target_exp {
            doubling_ok = false;
        }
    }
    let (fx_final, _) = eval_poly_and_deriv(coeffs, x, q16);
    HenselLiftRow {
        q,
        poly_kind,
        valuations,
        exact_doubling_ok: doubling_ok && fx_final == 0,
        final_mod_q16_zero: fx_final == 0,
    }
}

/// Panel 1B record: Exact `O(m log q)` `E(Z/q^m Z)` Ring-ECDLP break vs matched ring Pollard rho.
#[derive(Clone, Debug)]
pub struct RingEcdlpRow {
    pub q: u64,
    pub m: u32,
    pub variant: u32,
    pub modulus: u128,
    pub modulus_bits: u32,
    pub base_order_nq: u64,
    pub ring_group_order: u128,
    pub log2_group_order: f64,
    pub hensel_verified: bool,
    pub hensel_ops: u64,
    pub rho_verified: bool,
    pub rho_ops: u64,
    pub speedup_rho_over_hensel: f64,
}

/// Lift an affine point `(x, y) in E(F_q)` to `E(Z/q^m Z)` with chosen higher `q`-adic `x`-perturbation.
pub fn upward_hensel_lift_point(
    ring: &CurveRing,
    x_fp: u64,
    y_fp: u64,
    x_extra_mult_q: u128,
) -> ProjPoint {
    let q = ring.q;
    let m = ring.m;
    let modulus = ring.modulus;
    let x_lift = (x_fp as u128 + q * x_extra_mult_q) % modulus;
    let x2 = mul_mod_u128(x_lift, x_lift, modulus);
    let x3 = mul_mod_u128(x2, x_lift, modulus);
    let rhs = add_mod_u128(
        add_mod_u128(x3, mul_mod_u128(ring.a, x_lift, modulus), modulus),
        ring.b,
        modulus,
    );

    let mut y = (y_fp as u128) % q;
    let mut cur_exp = 1u32;
    while cur_exp < m {
        let next_exp = (cur_exp * 2).min(m);
        let mod_next = pow_u128(q, next_exp);
        let y2 = mul_mod_u128(y, y, mod_next);
        let fy = sub_mod_u128(y2, rhs % mod_next, mod_next);
        let two_y = add_mod_u128(y, y, mod_next);
        let inv = inv_mod_u128(two_y, mod_next).expect("2*y invertible mod q^k");
        y = sub_mod_u128(y, mul_mod_u128(fy, inv, mod_next), mod_next);
        cur_exp = next_exp;
    }
    let pt = ProjPoint::affine(x_lift, y % modulus);
    debug_assert!(ring.is_on_curve(pt));
    pt
}

/// Exact `O(m log q)` Hensel/formal-group ECDLP solver on `E(Z/q^m Z)` of order `N_q * q^{m-1}`.
pub fn solve_ring_ecdlp_hensel(
    ring: &CurveRing,
    base_fp: &CurveFp,
    g: ProjPoint,
    q_pt: ProjPoint,
) -> (u128, u64) {
    let q = ring.q;
    let m = ring.m;
    let nq = base_fp.n as u128;

    // Step 1: Base E(F_q) DLP via BSGS (O(sqrt(N_q)))
    let g_norm = ring.normalize(g);
    let q_norm = ring.normalize(q_pt);
    let g_fp = if g_norm.z.is_multiple_of(q) {
        AffPoint::Inf
    } else {
        AffPoint::Pt((g_norm.x % q) as u64, (g_norm.y % q) as u64)
    };
    let q_fp = if q_norm.z.is_multiple_of(q) {
        AffPoint::Inf
    } else {
        AffPoint::Pt((q_norm.x % q) as u64, (q_norm.y % q) as u64)
    };
    let (k0_u64, base_ops) = base_fp.bsgs(g_fp, q_fp);
    let k0 = k0_u64 as u128;
    let mut total_ops = base_ops;

    // Step 2: Project to E_1(Z/q^m Z) ~= Z / q^{m-1} Z via multiplication by N_q
    let (mut h_cur, ops_h) = ring.scalar_mul_counted(nq, g);
    let (mut r_cur, ops_r) = ring.scalar_mul_counted(nq, q_pt);
    total_ops += ops_h + ops_r;

    // Step 3: Extract m - 1 base-q digits of k mod q^{m-1}
    let mut k_ker = 0u128;
    let mut q_pow = 1u128;
    for j in 0..(m - 1) {
        let div_pow = pow_u128(q, j + 1);
        let t_h = ring.formal_param_t(h_cur);
        let t_r = ring.formal_param_t(r_cur);
        debug_assert!(t_h.is_multiple_of(div_pow));
        debug_assert!(t_r.is_multiple_of(div_pow));
        let u_j = (t_h / div_pow) % q;
        let v_j = (t_r / div_pow) % q;
        let inv_u = inv_mod_u128(u_j, q).expect("generator has full order q^{m-1} in E_1");
        let d_j = (v_j * inv_u) % q;
        k_ker += d_j * q_pow;
        if d_j > 0 {
            let (dh, ops_d) = ring.scalar_mul_counted(d_j, h_cur);
            r_cur = ring.add(r_cur, ring.neg(dh));
            total_ops += ops_d + 1;
        }
        if j + 1 < m - 1 {
            let (h_next, ops_q) = ring.scalar_mul_counted(q, h_cur);
            h_cur = h_next;
            total_ops += ops_q;
        }
        q_pow *= q;
    }
    debug_assert!(ring.is_identity(r_cur));

    // Step 4: CRT combine (k0 mod N_q, k_ker mod q^{m-1})
    let q_ker = pow_u128(q, m - 1);
    let k_rec = crt_u128(k0, nq, k_ker, q_ker).expect("gcd(N_q, q^{m-1}) = 1");
    (k_rec, total_ops)
}

/// Matched `W = 16` Pollard rho directly on `E(Z/q^m Z)` of cyclic order `ord = N_q * q^{m-1}`.
pub fn solve_ring_ecdlp_pollard_rho(
    ring: &CurveRing,
    g: ProjPoint,
    q_pt: ProjPoint,
    ord: u128,
    walk_width: usize,
    rng: &mut SplitMix64,
) -> (u128, u64) {
    let w = walk_width.max(4);
    let mut total_ops = 0u64;

    loop {
        let mut r_pts = Vec::with_capacity(w);
        let mut r_a = Vec::with_capacity(w);
        let mut r_b = Vec::with_capacity(w);
        for _ in 0..w {
            let a = 1 + rng.gen_range_u128(ord - 1);
            let b = 1 + rng.gen_range_u128(ord - 1);
            let pt = ring.normalize(ring.add(ring.scalar_mul(a, g), ring.scalar_mul(b, q_pt)));
            r_pts.push(pt);
            r_a.push(a);
            r_b.push(b);
        }

        let step = |pt: ProjPoint, a: u128, b: u128| -> (ProjPoint, u128, u128) {
            let h = pt.x.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ pt.y ^ (pt.z << 7);
            let idx = (h as usize) % w;
            let next_pt = ring.normalize(ring.add(pt, r_pts[idx]));
            let next_a = add_mod_u128(a, r_a[idx], ord);
            let next_b = add_mod_u128(b, r_b[idx], ord);
            (next_pt, next_a, next_b)
        };

        let start_a = 1 + rng.gen_range_u128(ord - 1);
        let start_b = 1 + rng.gen_range_u128(ord - 1);
        let start_pt = ring.normalize(ring.add(
            ring.scalar_mul(start_a, g),
            ring.scalar_mul(start_b, q_pt),
        ));

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (start_pt, start_a, start_b);
        let mut hare = step(start_pt, start_a, start_b);
        total_ops += 1;
        let max_steps = (18.0 * (ord as f64).sqrt()).max(256.0) as u64;
        let mut steps = 0u64;
        let mut collided = false;

        while steps < max_steps {
            if tort.0 == hare.0 {
                collided = true;
                break;
            }
            if power == lam {
                tort = hare;
                power *= 2;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2);
            total_ops += 1;
            lam += 1;
            steps += 1;
        }

        if collided {
            let db = sub_mod_u128(tort.2, hare.2, ord);
            let da = sub_mod_u128(hare.1, tort.1, ord);
            let g_div = gcd_u128(db, ord);
            if g_div < ord && da.is_multiple_of(g_div) && g_div <= 256 {
                let ord_red = ord / g_div;
                if let Some(inv_db) = inv_mod_u128((db / g_div) % ord_red, ord_red) {
                    let base_k = mul_mod_u128((da / g_div) % ord_red, inv_db, ord_red);
                    for s in 0..g_div {
                        let cand = base_k + s * ord_red;
                        if ring.eq_points(ring.scalar_mul(cand, g), q_pt) {
                            return (cand, total_ops);
                        }
                    }
                }
            }
        }
    }
}

/// Run Panel 1B: 24 `E(Z/q^m Z)` ring-ECDLP instances comparing Hensel vs matched ring Pollard rho.
pub fn run_panel1b_ring_ecdlp(
    instances: &[(u64, u32, u32)],
    walk_width: usize,
    rng_curve: &mut SplitMix64,
    rng_target: &mut SplitMix64,
    rng_rho: &mut SplitMix64,
) -> Vec<RingEcdlpRow> {
    let mut rows = Vec::with_capacity(instances.len());
    for &(q, m, variant) in instances {
        let base_fp = find_prime_order_curve_for_prime(q, rng_curve)
            .expect("prime-order base curve exists");
        let q128 = q as u128;
        let modulus = pow_u128(q128, m);
        // Lift coefficients a, b arbitrarily into Z/q^m Z
        let a_lift = base_fp.a as u128 + q128 * rng_curve.gen_range_u128(modulus / q128);
        let b_lift = base_fp.b as u128 + q128 * rng_curve.gen_range_u128(modulus / q128);
        let ring = CurveRing::new(a_lift, b_lift, q128, m);

        // Find generator G of full order N_q * q^{m-1} (check v_q(t([N_q]G)) == 1)
        let nq = base_fp.n as u128;
        let q_ker = pow_u128(q128, m - 1);
        let ord = nq * q_ker;
        let g = loop {
            let extra = rng_curve.gen_range_u128(modulus / q128);
            let cand = upward_hensel_lift_point(&ring, base_fp.g.0, base_fp.g.1, extra);
            let h = ring.scalar_mul(nq, cand);
            if ring.in_formal_kernel(h) {
                let t_h = ring.formal_param_t(h);
                if q_adic_valuation(t_h, q128, m) == 1 {
                    break cand;
                }
            }
        };

        let secret_k = 1 + rng_target.gen_range_u128(ord - 1);
        let q_pt = ring.scalar_mul(secret_k, g);

        let (hensel_k, hensel_ops) = solve_ring_ecdlp_hensel(&ring, &base_fp, g, q_pt);
        let hensel_verified = hensel_k == secret_k && ring.eq_points(ring.scalar_mul(hensel_k, g), q_pt);

        let (rho_k, rho_ops) =
            solve_ring_ecdlp_pollard_rho(&ring, g, q_pt, ord, walk_width, rng_rho);
        let rho_verified = rho_k == secret_k && ring.eq_points(ring.scalar_mul(rho_k, g), q_pt);

        let modulus_bits = 128 - modulus.leading_zeros();
        let speedup = (rho_ops as f64) / (hensel_ops.max(1) as f64);

        rows.push(RingEcdlpRow {
            q,
            m,
            variant,
            modulus,
            modulus_bits,
            base_order_nq: base_fp.n,
            ring_group_order: ord,
            log2_group_order: (ord as f64).log2(),
            hensel_verified,
            hensel_ops,
            rho_verified,
            rho_ops,
            speedup_rho_over_hensel: speedup,
        });
    }
    rows
}

/// Panel 2 record: Upward Hensel lifting `E(F_p) -> E(Z/p^3 Z)` & direct-product decomposition.
#[derive(Clone, Debug)]
pub struct UpwardLiftCurveRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub points_tested: usize,
    pub mod_p3_eq_ok: usize,
    pub teichmuller_order_n_ok: usize,
    pub kernel_e1_ok: usize,
    pub idempotent_split_ok: usize,
}

pub fn run_panel2_upward_lifting(
    curves: &[(u32, CurveFp)],
    points_per_curve: usize,
    rng: &mut SplitMix64,
) -> Vec<UpwardLiftCurveRow> {
    let mut rows = Vec::with_capacity(curves.len());
    for &(bits, curve) in curves {
        let p = curve.p as u128;
        let n = curve.n as u128;
        let p2 = p * p;
        let ring = CurveRing::new(curve.a as u128, curve.b as u128, p, 3);
        let inv_p2_mod_n = inv_mod_u128(p2 % n, n).expect("gcd(p^2, N) = 1");
        let inv_n_mod_p2 = inv_mod_u128(n % p2, p2).expect("gcd(N, p^2) = 1");
        let e_n = p2 * inv_p2_mod_n; // == 1 mod N, == 0 mod p^2
        let e_p = n * inv_n_mod_p2; // == 0 mod N, == 1 mod p^2

        let mut mod_p3_eq_ok = 0usize;
        let mut teich_ok = 0usize;
        let mut ker_ok = 0usize;
        let mut idem_ok = 0usize;

        let g_aff = AffPoint::Pt(curve.g.0, curve.g.1);
        for idx in 0..points_per_curve {
            let k = 1 + ((idx as u64 * 17 + 3) % (curve.n - 1));
            let pt_fp = curve.scalar_mul(k, g_aff);
            let (x_fp, y_fp) = match pt_fp {
                AffPoint::Pt(x, y) => (x, y),
                AffPoint::Inf => unreachable!("k in [1, N-1]"),
            };
            let extra = rng.gen_range_u128(p2);
            let p_lift = upward_hensel_lift_point(&ring, x_fp, y_fp, extra);

            // 1. Curve equation mod p^3 and mod p reduction
            let norm_lift = ring.normalize(p_lift);
            let eq_ok = ring.is_on_curve(p_lift)
                && (norm_lift.x % p) == x_fp as u128
                && (norm_lift.y % p) == y_fp as u128
                && norm_lift.z == 1;
            if eq_ok {
                mod_p3_eq_ok += 1;
            }

            // 2. [p^2] P_lift has exact order N (prime) and canonical Teichmuller lift reduces to P mod p
            let p_proj_n = ring.scalar_mul(p2, p_lift);
            let teich = ring.scalar_mul(inv_p2_mod_n, p_proj_n);
            let teich_norm = ring.normalize(teich);
            let t_ok = !ring.is_identity(p_proj_n)
                && ring.is_identity(ring.scalar_mul(n, p_proj_n))
                && ring.is_identity(ring.scalar_mul(n, teich))
                && (teich_norm.x % p) == x_fp as u128
                && (teich_norm.y % p) == y_fp as u128;
            if t_ok {
                teich_ok += 1;
            }

            // 3. [N] P_lift lies strictly in E_1(Z/p^3 Z) (p | Z) and has order dividing p^2
            let k_proj = ring.scalar_mul(n, p_lift);
            let k_norm = ring.normalize(k_proj);
            let k_ok = ring.in_formal_kernel(k_proj)
                && k_norm.z.is_multiple_of(p)
                && ring.is_identity(ring.scalar_mul(p2, k_proj));
            if k_ok {
                ker_ok += 1;
            }

            // 4. Exact direct-product reconstruction P_lift == [e_N] P_lift + [e_p] P_lift
            let comp_n = ring.scalar_mul(e_n % (n * p2), p_lift);
            let comp_p = ring.scalar_mul(e_p % (n * p2), p_lift);
            if ring.eq_points(ring.add(comp_n, comp_p), p_lift) {
                idem_ok += 1;
            }
        }

        rows.push(UpwardLiftCurveRow {
            bits,
            p: curve.p,
            n: curve.n,
            points_tested: points_per_curve,
            mod_p3_eq_ok,
            teichmuller_order_n_ok: teich_ok,
            kernel_e1_ok: ker_ok,
            idempotent_split_ok: idem_ok,
        });
    }
    rows
}

/// Panel 3A record: Prime-modulus `m = 1` non-factorability & upward-Hensel `E_1(Z/p^2 Z)` orthogonality.
#[derive(Clone, Debug)]
pub struct Panel3aCurveRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub nontrivial_factors_of_p: u64,
    pub gcd_n_p: u128,
    pub gcd_n_p2: u128,
    pub gcd_n_p3: u128,
    pub targets_tested: usize,
    pub auc_psi_msb_k: f64,
    pub mi_bc_bits: f64,
    pub pearson_r: f64,
    pub pearson_z: f64,
    pub hom_match_fraction: f64,
    pub leaks_k: bool,
    pub cold_solves: usize,
}

pub fn run_panel3a_cold_upward_wall(
    curves: &[(u32, CurveFp)],
    targets_per_curve: usize,
    rng: &mut SplitMix64,
) -> Vec<Panel3aCurveRow> {
    let mut rows = Vec::with_capacity(curves.len());
    for &(bits, curve) in curves {
        let p = curve.p as u128;
        let n = curve.n as u128;
        let factors = count_nontrivial_factors_u64(curve.p);
        let gcd1 = gcd_u128(n, p);
        let gcd2 = gcd_u128(n, p * p);
        let gcd3 = gcd_u128(n, p * p * p);

        let ring = CurveRing::new(curve.a as u128, curve.b as u128, p, 2);
        let g_aff = AffPoint::Pt(curve.g.0, curve.g.1);

        // Compute psi(G) for canonical upward lift of G to test non-homomorphism
        let g_lift = upward_hensel_lift_point(&ring, curve.g.0, curve.g.1, 0);
        let g_ker = ring.scalar_mul(n, g_lift);
        let psi_g = (ring.formal_param_t(g_ker) / p) % p;

        let mut psi_norm = Vec::with_capacity(targets_per_curve);
        let mut k_norm = Vec::with_capacity(targets_per_curve);
        let mut k_msb = Vec::with_capacity(targets_per_curve);
        let mut hom_matches = 0usize;

        for _ in 0..targets_per_curve {
            let k = 1 + rng.gen_range_u64(curve.n - 1);
            let q_aff = curve.scalar_mul(k, g_aff);
            let (xq, yq) = match q_aff {
                AffPoint::Pt(x, y) => (x, y),
                AffPoint::Inf => unreachable!(),
            };
            // Canonical upward Hensel lift (x_Q in [0, p) with 0 extra p-multiple)
            let q_lift = upward_hensel_lift_point(&ring, xq, yq, 0);
            let q_ker = ring.scalar_mul(n, q_lift);
            debug_assert!(ring.in_formal_kernel(q_ker));
            let t_ker = ring.formal_param_t(q_ker);
            debug_assert!(t_ker.is_multiple_of(p));
            let psi_q = (t_ker / p) % p;

            if psi_q == ((k as u128 * psi_g) % p) {
                hom_matches += 1;
            }
            psi_norm.push((psi_q as f64) / (curve.p as f64));
            k_norm.push((k as f64) / (curve.n as f64));
            k_msb.push(k >= curve.n / 2);
        }

        let auc = roc_auc(&psi_norm, &k_msb);
        let mi_bc = miller_madow_mi_bits(&psi_norm, &k_norm, 8);
        let (r, z) = pearson_z(&psi_norm, &k_norm);
        let leaks = z.abs() >= 4.0 || (auc - 0.5).abs() >= 0.07 || mi_bc >= 0.05;

        rows.push(Panel3aCurveRow {
            bits,
            p: curve.p,
            n: curve.n,
            nontrivial_factors_of_p: factors,
            gcd_n_p: gcd1,
            gcd_n_p2: gcd2,
            gcd_n_p3: gcd3,
            targets_tested: targets_per_curve,
            auc_psi_msb_k: auc,
            mi_bc_bits: mi_bc,
            pearson_r: r,
            pearson_z: z,
            hom_match_fraction: (hom_matches as f64) / (targets_per_curve as f64),
            leaks_k: leaks,
            cold_solves: 0,
        });
    }
    rows
}

/// Evaluate the 3rd Semaev polynomial `S_3(x1, x2, x3) mod m` for curve `y^2 = x^3 + a*x + b`:
/// `S_3 = (x1 - x2)^2 * x3^2 - 2*((x1 + x2)*(x1*x2 + a) + 2*b)*x3 + (x1*x2 - a)^2 - 4*b*(x1 + x2)`.
pub fn eval_semaev_s3_mod(x1: u128, x2: u128, x3: u128, a: u128, b: u128, m: u128) -> u128 {
    let x1 = x1 % m;
    let x2 = x2 % m;
    let x3 = x3 % m;
    let a = a % m;
    let b = b % m;

    let diff = sub_mod_u128(x1, x2, m);
    let diff2 = mul_mod_u128(diff, diff, m);
    let x3_2 = mul_mod_u128(x3, x3, m);
    let term1 = mul_mod_u128(diff2, x3_2, m);

    let sum = add_mod_u128(x1, x2, m);
    let prod = mul_mod_u128(x1, x2, m);
    let two_b = add_mod_u128(b, b, m);
    let inner = add_mod_u128(mul_mod_u128(sum, add_mod_u128(prod, a, m), m), two_b, m);
    let term2 = mul_mod_u128(add_mod_u128(inner, inner, m), x3, m);

    let pa_diff = sub_mod_u128(prod, a, m);
    let term3 = mul_mod_u128(pa_diff, pa_diff, m);
    let four_b = add_mod_u128(two_b, two_b, m);
    let term4 = mul_mod_u128(four_b, sum, m);

    let res = sub_mod_u128(term1, term2, m);
    let res = add_mod_u128(res, term3, m);
    sub_mod_u128(res, term4, m)
}

/// Panel 3B record: Auxiliary-prime `q`-reduction Semaev `S_3` orthogonality wall.
#[derive(Clone, Debug)]
pub struct Panel3bCurveRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub trials: usize,
    pub mod_q_valid_count: usize,
    pub coprime_pairs_ok: usize,
    pub mod_p_hits_aux_q: usize,
    pub mod_p_hits_null: usize,
    pub expected_random_hits: f64,
    pub z_score_vs_random: f64,
    pub boosted: bool,
    pub cold_solves: usize,
}

pub fn run_panel3b_semaev_aux_q(
    curves: &[(u32, CurveFp)],
    aux_primes: &[u64],
    trials_per_prime: usize,
    rng_aux: &mut SplitMix64,
    rng_null: &mut SplitMix64,
) -> Vec<Panel3bCurveRow> {
    let mut rows = Vec::with_capacity(curves.len());
    for &(bits, curve) in curves {
        let p = curve.p as u128;
        let a = curve.a as u128;
        let b = curve.b as u128;
        let g_aff = AffPoint::Pt(curve.g.0, curve.g.1);

        let mut mod_q_valid = 0usize;
        let mut coprime_ok = 0usize;
        let mut mod_p_hits = 0usize;
        let mut null_hits = 0usize;

        for &q in aux_primes {
            let q128 = q as u128;
            if gcd_u128(p, q128) == 1 {
                coprime_ok += 1;
            }
            // Precompute solutions (r1, r2) mod q indexed by r3 = x_Q mod q
            let mut sols_by_r3: Vec<Vec<(u64, u64)>> = vec![Vec::new(); q as usize];
            for r3 in 0..q {
                for r1 in 0..q {
                    for r2 in 0..q {
                        if eval_semaev_s3_mod(
                            r1 as u128,
                            r2 as u128,
                            r3 as u128,
                            a,
                            b,
                            q128,
                        ) == 0
                        {
                            sols_by_r3[r3 as usize].push((r1, r2));
                        }
                    }
                }
            }

            for _ in 0..trials_per_prime {
                // Pick a cold target Q = [k]G whose x_Q mod q admits at least one S_3 mod q root
                let xq = loop {
                    let k = 1 + rng_aux.gen_range_u64(curve.n - 1);
                    if let AffPoint::Pt(x, _) = curve.scalar_mul(k, g_aff) {
                        if !sols_by_r3[(x % q) as usize].is_empty() {
                            break x;
                        }
                    }
                };
                let bucket = &sols_by_r3[(xq % q) as usize];
                let (r1, r2) = bucket[rng_aux.gen_range_u64(bucket.len() as u64) as usize];

                // Lift (r1, r2) uniformly to [0, p) preserving x1 == r1 (mod q), x2 == r2 (mod q)
                let max_t1 = (curve.p - 1 - r1) / q;
                let max_t2 = (curve.p - 1 - r2) / q;
                let x1 = r1 + q * rng_aux.gen_range_u64(max_t1 + 1);
                let x2 = r2 + q * rng_aux.gen_range_u64(max_t2 + 1);

                if eval_semaev_s3_mod(x1 as u128, x2 as u128, xq as u128, a, b, q128) == 0 {
                    mod_q_valid += 1;
                }
                if eval_semaev_s3_mod(x1 as u128, x2 as u128, xq as u128, a, b, p) == 0 {
                    mod_p_hits += 1;
                }

                // Matched uniform random null pair (x1, x2) in [0, p)^2
                let nx1 = rng_null.gen_range_u64(curve.p);
                let nx2 = rng_null.gen_range_u64(curve.p);
                if eval_semaev_s3_mod(nx1 as u128, nx2 as u128, xq as u128, a, b, p) == 0 {
                    null_hits += 1;
                }
            }
        }

        let trials = aux_primes.len() * trials_per_prime;
        let expected = (trials as f64) / (curve.p as f64);
        let sd = (expected * (1.0 - 1.0 / (curve.p as f64))).sqrt().max(1e-9);
        let z = ((mod_p_hits as f64) - expected) / sd;
        // Require both statistical significance and >= 2 hits (avoid single-hit small-expected Poisson false positive)
        let boosted = z >= 3.5 && mod_p_hits >= 3;

        rows.push(Panel3bCurveRow {
            bits,
            p: curve.p,
            n: curve.n,
            trials,
            mod_q_valid_count: mod_q_valid,
            coprime_pairs_ok: coprime_ok,
            mod_p_hits_aux_q: mod_p_hits,
            mod_p_hits_null: null_hits,
            expected_random_hits: expected,
            z_score_vs_random: z,
            boosted,
            cold_solves: 0,
        });
    }
    rows
}

/// Verify that `x_fp` has a valid curve point for unit testing Semaev `S_3`.
#[allow(dead_code)]
pub fn has_curve_y(curve: &CurveFp, x: u64) -> bool {
    let p = curve.p as u128;
    let x128 = x as u128;
    let rhs = (((x128 * x128) % p * x128) % p + (curve.a as u128 * x128) % p + curve.b as u128) % p;
    sqrt_mod_p(rhs as u64, curve.p).is_some()
}
