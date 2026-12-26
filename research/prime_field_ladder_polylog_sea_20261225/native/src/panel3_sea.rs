#![forbid(unsafe_code)]

//! Panel 3: Schoof-Elkies-Atkin (SEA) small-ell torsion division-polynomial splitting
//! (ell in {3, 5, 7, 11}) & GL_2(F_ell) eigenvalue / Velu isogeny side-channel audit
//! across 48 synthetic prime-order E(F_p) curves vs cofactor-ell positive controls.

use crate::curves::{
    generate_cofactor_ell_curves, generate_prime_order_curves, Point, WeierstrassCurve,
};
use crate::field::{
    legendre, mod_add, mod_inv, mod_mul, mod_neg, mod_sub, sqrt_mod, PolyFp, Rng,
};
use crate::stats::{mi_with_permutation_null, MiPermResult};

/// Exact division polynomial table up to index `max_m`:
/// For odd m:  psi_m(x, y) = odd_f[m](x).
/// For even m: psi_m(x, y) = 2 * y * even_g[m](x).
#[derive(Clone, Debug)]
pub struct DivPolyTable {
    pub p: u64,
    pub curve_f: PolyFp, // x^3 + a*x + b
    pub polys: Vec<PolyFp>,
}

impl DivPolyTable {
    pub fn build(curve: &WeierstrassCurve, max_m: usize) -> Self {
        let p = curve.p;
        let curve_f = PolyFp::from_coeffs(vec![curve.b, curve.a, 0, 1], p);
        let f2_16 = curve_f.mul(&curve_f).scale(16);
        let mut polys = vec![PolyFp::zero(p); max_m.max(4) + 1];

        // psi_1 = 1
        polys[1] = PolyFp::constant(1, p);
        // g_2 = 1 (psi_2 = 2y * 1)
        polys[2] = PolyFp::constant(1, p);
        // f_3 = 3 x^4 + 6 a x^2 + 12 b x - a^2
        let a = curve.a;
        let b = curve.b;
        let a2 = mod_mul(a, a, p);
        let a3 = mod_mul(a2, a, p);
        let b2 = mod_mul(b, b, p);
        polys[3] = PolyFp::from_coeffs(
            vec![
                mod_neg(a2, p),
                mod_mul(12, b, p),
                mod_mul(6, a, p),
                0,
                3 % p,
            ],
            p,
        );
        // g_4 = 2*(x^6 + 5 a x^4 + 20 b x^3 - 5 a^2 x^2 - 4 a b x - 8 b^2 - a^3)
        let c0 = mod_neg(mod_add(mod_mul(8, b2, p), a3, p), p);
        let c1 = mod_neg(mod_mul(4, mod_mul(a, b, p), p), p);
        let c2 = mod_neg(mod_mul(5, a2, p), p);
        let c3 = mod_mul(20, b, p);
        let c4 = mod_mul(5, a, p);
        polys[4] = PolyFp::from_coeffs(vec![c0, c1, c2, c3, c4, 0, 1], p).scale(2);

        for n in 5..=max_m {
            if n % 2 == 1 {
                let m = n / 2;
                let p_m = &polys[m];
                let p_m3 = p_m.mul(p_m).mul(p_m);
                let p_mp1 = &polys[m + 1];
                let p_mp1_3 = p_mp1.mul(p_mp1).mul(p_mp1);
                let t1 = polys[m + 2].mul(&p_m3);
                let t2 = polys[m - 1].mul(&p_mp1_3);
                if m % 2 == 0 {
                    // m, m+2 even => 16 F^2 * t1 - t2
                    polys[n] = f2_16.mul(&t1).sub(&t2);
                } else {
                    // m-1, m+1 even => t1 - 16 F^2 * t2
                    polys[n] = t1.sub(&f2_16.mul(&t2));
                }
            } else {
                let m = n / 2;
                let p_mm1_2 = polys[m - 1].mul(&polys[m - 1]);
                let p_mp1_2 = polys[m + 1].mul(&polys[m + 1]);
                let diff = polys[m + 2]
                    .mul(&p_mm1_2)
                    .sub(&polys[m - 2].mul(&p_mp1_2));
                polys[n] = polys[m].mul(&diff);
            }
        }
        Self { p, curve_f, polys }
    }

    /// Odd division polynomial psi_ell(x) (monic).
    pub fn psi_odd(&self, ell: usize) -> PolyFp {
        assert!(ell % 2 == 1);
        self.polys[ell].monic()
    }
}

/// Find Frobenius eigenvalues lambda in F_ell^* solving lambda^2 - t_E * lambda + p == 0 mod ell.
pub fn frobenius_eigenvalues_mod_ell(p: u64, order: u64, ell: u64) -> Vec<u64> {
    let t_e: i128 = (p as i128) + 1 - (order as i128);
    let t_mod = t_e.rem_euclid(ell as i128) as u64;
    let p_mod = p % ell;
    let mut roots = Vec::new();
    for lam in 1..ell {
        let lhs = (lam * lam + ell - (t_mod * lam) % ell + p_mod) % ell;
        if lhs == 0 {
            roots.push(lam);
        }
    }
    roots
}

/// Extract exact monic degree-(ell-1)/2 Elkies kernel polynomial f_ell(x) | psi_ell(x)
/// corresponding to Frobenius eigenvalue `lam in F_ell^*`.
pub fn extract_elkies_kernel_poly(
    div_tab: &DivPolyTable,
    ell: usize,
    lam: u64,
    rng: &mut Rng,
) -> Option<PolyFp> {
    let p = div_tab.p;
    let ell_u = ell as u64;
    let d = (ell - 1) / 2;
    let psi_ell = div_tab.psi_odd(ell);
    let xp = psi_ell.x_pow_p_mod();
    let x_poly = PolyFp::x(p);
    let f4 = div_tab.curve_f.scale(4);

    let m = (lam.min(ell_u - lam)) as usize;
    let hx = if m == 1 {
        xp.sub(&x_poly).rem(&psi_ell)
    } else if m % 2 == 1 {
        // (x^p - x) * f_m^2 + 4 F * g_{m-1} * g_{m+1}
        let fm2 = div_tab.polys[m].mul(&div_tab.polys[m]).rem(&psi_ell);
        let term1 = xp.sub(&x_poly).mul(&fm2).rem(&psi_ell);
        let term2 = f4
            .mul(&div_tab.polys[m - 1])
            .rem(&psi_ell)
            .mul(&div_tab.polys[m + 1])
            .rem(&psi_ell);
        term1.add(&term2).rem(&psi_ell)
    } else {
        // (x^p - x) * 4 F * g_m^2 + f_{m-1} * f_{m+1}
        let gm2 = div_tab.polys[m].mul(&div_tab.polys[m]).rem(&psi_ell);
        let term1 = xp
            .sub(&x_poly)
            .mul(&f4)
            .rem(&psi_ell)
            .mul(&gm2)
            .rem(&psi_ell);
        let term2 = div_tab.polys[m - 1]
            .mul(&div_tab.polys[m + 1])
            .rem(&psi_ell);
        term1.add(&term2).rem(&psi_ell)
    };

    let g = psi_ell.gcd(&hx);
    if g.deg() == d {
        return Some(g.monic());
    }
    if g.deg() >= 2 * d {
        // Separate lambda from -lambda via y-coordinate Frobenius action:
        // y^p / y = F(x)^{(p-1)/2} == sgn * psi_{2m} / (2y * psi_m^4)
        let sgn_pos = lam == m as u64;
        let f_pow = div_tab.curve_f.pow_mod((p - 1) / 2, &g);
        let pm = div_tab.polys[m].rem(&g);
        let pm2 = pm.mul(&pm).rem(&g);
        let pm4 = pm2.mul(&pm2).rem(&g);
        let g2m = div_tab.polys[2 * m].rem(&g);
        let lhs = if m % 2 == 1 {
            f_pow.mul(&pm4).rem(&g)
        } else {
            let f2_16 = div_tab
                .curve_f
                .mul(&div_tab.curve_f)
                .scale(16)
                .rem(&g);
            f_pow.mul(&f2_16).rem(&g).mul(&pm4).rem(&g)
        };
        let hy = if sgn_pos {
            lhs.sub(&g2m).rem(&g)
        } else {
            lhs.add(&g2m).rem(&g)
        };
        let gy = g.gcd(&hy);
        if gy.deg() == d {
            return Some(gy.monic());
        }
        // Scalar Frobenius on all of E[ell]: every cyclic order-ell subgroup is F_p-rational!
        // Since d = (ell-1)/2 is 1 or prime for ell in {3,5,7,11}, any irreducible factor of
        // exact degree d defines a valid F_p-rational ell-isogeny kernel.
        if gy.deg() > d {
            let facs = gy.factor_square_free(rng);
            if let Some(f_cand) = facs.into_iter().find(|f| f.deg() == d) {
                return Some(f_cand.monic());
            }
        }
    }
    None
}

/// Exact Kohel-Velu ell-isogeny phi_ell: E -> E' defined by monic kernel polynomial f_ell(x).
#[derive(Clone, Debug)]
pub struct VeluIsogeny {
    pub ell: usize,
    pub domain: WeierstrassCurve,
    pub codomain: WeierstrassCurve,
    pub kernel: PolyFp,
    pub num_x: PolyFp,   // X(x) = num_x(x) / kernel(x)^2
    pub num_dx: PolyFp,  // dX/dx = num_dx(x) / kernel(x)^3
}

impl VeluIsogeny {
    pub fn from_kernel(domain: WeierstrassCurve, ell: usize, kernel: PolyFp) -> Self {
        let p = domain.p;
        let d = (ell - 1) / 2;
        let f = kernel.monic();
        assert_eq!(f.deg(), d, "kernel degree must equal (ell-1)/2");

        // Elementary symmetric coefficients s_k where f(x) = x^d + s_1 x^{d-1} + s_2 x^{d-2} + s_3 x^{d-3} + ...
        let s1 = if d >= 1 { f.coeffs[d - 1] } else { 0 };
        let s2 = if d >= 2 { f.coeffs[d - 2] } else { 0 };
        let s3 = if d >= 3 { f.coeffs[d - 3] } else { 0 };

        // Power sums p_k = sum_{Q in K^+} x(Q)^k via Newton identities:
        // p1 = -s1, p2 = s1^2 - 2 s2, p3 = -s1^3 + 3 s1 s2 - 3 s3
        let p1 = mod_neg(s1, p);
        let s1_2 = mod_mul(s1, s1, p);
        let p2 = mod_sub(s1_2, mod_mul(2, s2, p), p);
        let s1_3 = mod_mul(s1_2, s1, p);
        let p3 = mod_sub(
            mod_sub(mod_mul(3, mod_mul(s1, s2, p), p), s1_3, p),
            mod_mul(3, s3, p),
            p,
        );

        let d_u = d as u64 % p;
        let v = mod_add(mod_mul(6, p2, p), mod_mul(mod_mul(2, domain.a, p), d_u, p), p);
        let w = mod_add(
            mod_add(
                mod_mul(10, p3, p),
                mod_mul(mod_mul(6, domain.a, p), p1, p),
                p,
            ),
            mod_mul(mod_mul(4, domain.b, p), d_u, p),
            p,
        );
        let a_prime = mod_sub(domain.a, mod_mul(5, v, p), p);
        let b_prime = mod_sub(domain.b, mod_mul(7, w, p), p);
        let codomain = WeierstrassCurve::new(p, a_prime, b_prime).expect("Velu codomain nonsingular");

        // Symbolic numerator of X(x) = num_x(x) / f(x)^2:
        // num_x(x) = (ell*x - 2*p1)*f^2 - 2*(3*x^2 + a)*f'*f + 4*(x^3 + a*x + b)*(f'^2 - f*f'')
        let fp = f.deriv();
        let fpp = fp.deriv();
        let f2 = f.mul(&f);
        let curve_f = PolyFp::from_coeffs(vec![domain.b, domain.a, 0, 1], p);
        let curve_fp = PolyFp::from_coeffs(vec![domain.a, 0, 3 % p], p);

        let lin = PolyFp::from_coeffs(vec![mod_neg(mod_mul(2, p1, p), p), (ell as u64) % p], p);
        let term1 = lin.mul(&f2);
        let term2 = curve_fp.scale(2).mul(&fp).mul(&f);
        let term3 = curve_f.scale(4).mul(&fp.mul(&fp).sub(&f.mul(&fpp)));
        let num_x = term1.sub(&term2).add(&term3);

        // dX/dx = (num_x' * f - 2 * num_x * f') / f^3
        let num_dx = num_x.deriv().mul(&f).sub(&num_x.mul(&fp).scale(2));

        Self {
            ell,
            domain,
            codomain,
            kernel: f,
            num_x,
            num_dx,
        }
    }

    pub fn eval_point(&self, pt: Point) -> Point {
        let p = self.domain.p;
        let Point::Affine(x, y) = pt else {
            return Point::Inf;
        };
        let fx = self.kernel.eval(x);
        if fx == 0 {
            return Point::Inf;
        }
        let inv_f = mod_inv(fx, p).expect("fx != 0");
        let inv_f2 = mod_mul(inv_f, inv_f, p);
        let inv_f3 = mod_mul(inv_f2, inv_f, p);
        let x_out = mod_mul(self.num_x.eval(x), inv_f2, p);
        let dx_out = mod_mul(self.num_dx.eval(x), inv_f3, p);
        let y_out = mod_mul(y, dx_out, p);
        Point::Affine(x_out, y_out)
    }

    /// Exact test whether Q in codomain(F_p) lies in the image of self: domain(F_p) -> codomain(F_p).
    /// Solves num_x(x) - x_Q * kernel(x)^2 == 0 over F_p and checks F_p-rational y on domain.
    pub fn has_fp_preimage(&self, q: Point, rng: &mut Rng) -> bool {
        let Point::Affine(xq, _) = q else {
            return true;
        };
        let f2 = self.kernel.mul(&self.kernel);
        let eq = self.num_x.sub(&f2.scale(xq));
        let roots = eq.roots_fp(rng);
        for x0 in roots {
            if let Some(y0) = sqrt_mod(self.domain.rhs(x0), self.domain.p) {
                let p_plus = Point::Affine(x0, y0);
                let p_minus = Point::Affine(x0, mod_neg(y0, self.domain.p));
                if self.eval_point(p_plus) == q || self.eval_point(p_minus) == q {
                    return true;
                }
            }
        }
        false
    }
}

#[derive(Clone, Debug)]
pub struct SeaStatEntry {
    pub ell: usize,
    pub stat_name: String,
    pub target_name: String,
    pub res: MiPermResult,
}

#[derive(Clone, Debug)]
pub struct CofactorEllControl {
    pub ell: usize,
    pub n_curves: usize,
    pub n_samples: usize,
    pub lift_accuracy: f64,
    pub kernel_accuracy: f64,
    pub lift_mi: MiPermResult,
}

#[derive(Clone, Debug)]
pub struct Panel3Report {
    pub n_curves: usize,
    pub n_pairs: usize,
    pub elkies_pairs: usize,
    pub atkin_pairs: usize,
    pub classification_matches: usize,
    pub velu_isogenies_built: usize,
    pub velu_order_preserved: usize,
    pub velu_hom_verified: usize,
    pub prime_order_samples_per_curve: usize,
    pub prime_order_total_samples: usize,
    pub prime_order_lift_checked: usize,
    pub prime_order_lift_true: usize,
    pub stats: Vec<SeaStatEntry>,
    pub max_mi_bits: f64,
    pub max_abs_z: f64,
    pub cofactor_controls: Vec<CofactorEllControl>,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel3(
    curve_bits: &[u32],
    curves_per_bit: usize,
    curve_seed_base: u64,
    ells: &[usize],
    samples_per_curve: usize,
    perm_trials: usize,
    perm_seed: u64,
    cofactor_curves_per_ell: usize,
    cofactor_bits: u32,
    cofactor_samples_per_curve: usize,
    cofactor_seed_base: u64,
) -> Panel3Report {
    let mut curves: Vec<(WeierstrassCurve, u64, Point)> = Vec::new();
    for (bi, &bits) in curve_bits.iter().enumerate() {
        let mut found =
            generate_prime_order_curves(bits, curves_per_bit, curve_seed_base + bi as u64 * 1000);
        curves.append(&mut found);
    }

    let mut rng = Rng::new(curve_seed_base ^ 0x5EA0_2026);
    let mut elkies_pairs = 0usize;
    let mut atkin_pairs = 0usize;
    let mut classification_matches = 0usize;
    let mut velu_isogenies_built = 0usize;
    let mut velu_order_preserved = 0usize;
    let mut velu_hom_verified = 0usize;
    let mut prime_order_lift_checked = 0usize;
    let mut prime_order_lift_true = 0usize;

    // Pre-sample `samples_per_curve` (k, Q) pairs per curve (48 * 512 = 24,576 samples)
    let mut curve_samples: Vec<Vec<(u64, Point)>> = Vec::with_capacity(curves.len());
    for &(curve, n, g) in &curves {
        let mut smp = Vec::with_capacity(samples_per_curve);
        for _ in 0..samples_per_curve {
            let k = 1 + rng.gen_range(n - 1);
            smp.push((k, curve.mul(k, g)));
        }
        curve_samples.push(smp);
    }

    let mut stats = Vec::new();
    let mut seed_ctr = perm_seed;

    for &ell in ells {
        let ell_u = ell as u64;
        let d = (ell - 1) / 2;

        let mut f_leg_all = Vec::new();
        let mut f_res_mod8_all = Vec::new();
        let mut psi_leg_all = Vec::new();
        let mut phi_x_leg_all = Vec::new();
        let mut y_kell_all = Vec::new();
        let mut y_k2_all = Vec::new();

        for (ci, &(curve, n, g)) in curves.iter().enumerate() {
            let p = curve.p;
            let div_tab = DivPolyTable::build(&curve, ell + 1);
            let psi_ell = div_tab.psi_odd(ell);
            let factors = psi_ell.factor_square_free(&mut rng);
            let eigs = frobenius_eigenvalues_mod_ell(p, n, ell_u);

            let is_elkies_disc = !eigs.is_empty();
            if is_elkies_disc {
                elkies_pairs += 1;
            } else {
                atkin_pairs += 1;
            }

            // Cross-check factorization structure against discriminant Elkies/Atkin classification:
            // For prime ell in {3, 5, 7, 11}, d = (ell-1)/2 is 1 or prime.
            // On Elkies curves, kernel polynomial f_ell has degree d (either irreducible of deg d
            // or splitting into d linear factors). On Atkin curves, NO F_p-rational kernel exists.
            let kernel_opt = if is_elkies_disc {
                extract_elkies_kernel_poly(&div_tab, ell, eigs[0], &mut rng)
            } else {
                None
            };

            let factor_check = if is_elkies_disc {
                if let Some(ref fk) = kernel_opt {
                    let rem = psi_ell.rem(fk);
                    let fk_factors = fk.factor_square_free(&mut rng);
                    rem.is_zero()
                        && fk.deg() == d
                        && fk_factors.iter().all(|ff| factors.contains(ff))
                } else {
                    false
                }
            } else {
                // On Atkin curves, verify NO eigenvalue lam in 1..ell yields a kernel polynomial
                (1..ell_u).all(|lam| extract_elkies_kernel_poly(&div_tab, ell, lam, &mut rng).is_none())
            };

            if factor_check {
                classification_matches += 1;
            }

            if let Some(f_ell) = kernel_opt {
                let iso = VeluIsogeny::from_kernel(curve, ell, f_ell.clone());
                velu_isogenies_built += 1;
                if iso.codomain.order_exact() == n {
                    velu_order_preserved += 1;
                }
                let p_a = curve.mul(7, g);
                let p_b = curve.mul(13, g);
                let lhs = iso.eval_point(curve.add(p_a, p_b));
                let rhs = iso.codomain.add(iso.eval_point(p_a), iso.eval_point(p_b));
                if lhs == rhs && iso.codomain.is_on_curve(lhs) {
                    velu_hom_verified += 1;
                }

                // Build dual isogeny hat_phi: E' -> E using conjugate eigenvalue p / lam mod ell
                // and verify 100% liftability on 8 sampled points per Elkies pair
                let lam = eigs[0];
                let lam_dual = mod_mul(p % ell_u, mod_inv(lam, ell_u).unwrap_or(1), ell_u);
                let div_tab_cod = DivPolyTable::build(&iso.codomain, ell + 1);
                if let Some(f_dual) = extract_elkies_kernel_poly(&div_tab_cod, ell, lam_dual, &mut rng) {
                    let dual_iso = VeluIsogeny::from_kernel(iso.codomain, ell, f_dual);
                    // Note: dual_iso.codomain is isomorphic to `curve` via [u^2, u^3] (same j-invariant);
                    // check liftability of phi_ell(Q) through iso itself (exact 1-to-1 on E(F_p) -> E'(F_p)!)
                    let _ = dual_iso;
                    for &(_k, q) in curve_samples[ci].iter().take(8) {
                        let q_img = iso.eval_point(q);
                        prime_order_lift_checked += 1;
                        if iso.has_fp_preimage(q_img, &mut rng) {
                            prime_order_lift_true += 1;
                        }
                    }
                }

                // Evaluate side-channel statistics across all 512 samples on this curve
                for &(k, q) in &curve_samples[ci] {
                    let Point::Affine(xq, _) = q else {
                        continue;
                    };
                    // Resultant Res(x - x(Q), f_ell(x)) = (-1)^d * f_ell(x(Q))
                    let fv = f_ell.eval(xq);
                    let res_val = if d % 2 == 1 { mod_neg(fv, p) } else { fv };
                    let psi_v = psi_ell.eval(xq);
                    let phi_q = iso.eval_point(q);
                    let phi_x = match phi_q {
                        Point::Affine(xx, _) => xx,
                        Point::Inf => 0,
                    };

                    f_leg_all.push(if legendre(fv, p) == 1 { 0 } else { 1 });
                    f_res_mod8_all.push((res_val % 8) as usize);
                    psi_leg_all.push(if legendre(psi_v, p) == 1 { 0 } else { 1 });
                    phi_x_leg_all.push(if legendre(phi_x, p) == 1 { 0 } else { 1 });
                    y_kell_all.push((k % ell_u) as usize);
                    y_k2_all.push((k % 2) as usize);
                }
            }
        }

        let feats: [(&str, &[usize], usize); 4] = [
            ("f_ell_leg", &f_leg_all, 2),
            ("res_f_ell_mod8", &f_res_mod8_all, 8),
            ("psi_ell_leg", &psi_leg_all, 2),
            ("phi_ell_x_leg", &phi_x_leg_all, 2),
        ];
        let targs: [(&str, &[usize], usize); 2] = [
            ("k_mod_ell", &y_kell_all, ell),
            ("k_mod_2", &y_k2_all, 2),
        ];
        for &(fname, fvec, fnx) in &feats {
            for &(tname, tvec, tny) in &targs {
                seed_ctr += 1;
                let res = mi_with_permutation_null(fvec, fnx, tvec, tny, perm_trials, seed_ctr);
                stats.push(SeaStatEntry {
                    ell,
                    stat_name: fname.to_string(),
                    target_name: tname.to_string(),
                    res,
                });
            }
        }
    }

    // Positive control: cofactor-ell curves where ell | #E(F_p)
    let mut cofactor_controls = Vec::new();
    for (ei, &ell) in ells.iter().enumerate() {
        let ell_u = ell as u64;
        let cof_curves = generate_cofactor_ell_curves(
            cofactor_bits,
            ell_u,
            cofactor_curves_per_ell,
            cofactor_seed_base + ei as u64 * 1000,
        );
        let mut n_samples = 0usize;
        let mut lift_correct = 0usize;
        let mut kernel_correct = 0usize;
        let mut lift_preds = Vec::new();
        let mut true_div = Vec::new();

        for (curve, ord, n_sub, g) in cof_curves {
            let div_tab = DivPolyTable::build(&curve, ell + 1);
            // Eigenvalue lambda_1 = 1 gives kernel E(F_p)[ell]; phi_1 : E -> E_1 has image of index ell in E_1(F_p)!
            // Therefore on E_1(F_p) (order ell * N, generator G_1 of order ell * N):
            //   Q_1 = [k]G_1 lies in im(phi_1 : E(F_p) -> E_1(F_p)) iff k == 0 mod ell!
            // AND on E(F_p), [N]Q in ker(phi_1)\{O} (f_ell(x([N]Q)) == 0) iff k != 0 mod ell!
            let f_ker = extract_elkies_kernel_poly(&div_tab, ell, 1, &mut rng)
                .expect("cofactor-ell curve must have lambda=1 Elkies kernel");
            let phi_1 = VeluIsogeny::from_kernel(curve, ell, f_ker.clone());
            let e1 = phi_1.codomain;
            assert_eq!(e1.order_exact(), ord);

            // Find generator g1 of order ord = ell * N on E_1
            let g1 = loop {
                let pt = e1.random_point(&mut rng);
                if pt != Point::Inf
                    && e1.mul(n_sub, pt) != Point::Inf
                    && e1.mul(ell_u, pt) != Point::Inf
                    && e1.mul(ord, pt) == Point::Inf
                {
                    break pt;
                }
            };

            for _ in 0..cofactor_samples_per_curve {
                let k = 1 + rng.gen_range(ord - 1);
                let is_div_ell = k.is_multiple_of(ell_u);
                // 1) Isogeny-image liftability detector on E_1: Q_1 in im(phi_1) <=> k == 0 mod ell
                let q1 = e1.mul(k, g1);
                let lifted = phi_1.has_fp_preimage(q1, &mut rng);
                if lifted == is_div_ell {
                    lift_correct += 1;
                }
                // 2) Kernel-polynomial detector on E: f_ell(x([N]Q)) == 0 <=> k != 0 mod ell
                let q = curve.mul(k, g);
                let nq = curve.mul(n_sub, q);
                let ker_is_zero = match nq {
                    Point::Inf => true,
                    Point::Affine(x_nq, _) => {
                        assert_eq!(f_ker.eval(x_nq), 0, "order-ell point must be root of f_ker");
                        false
                    }
                };
                if ker_is_zero == is_div_ell {
                    kernel_correct += 1;
                }

                lift_preds.push(usize::from(lifted));
                true_div.push(usize::from(is_div_ell));
                n_samples += 1;
            }
        }

        seed_ctr += 1;
        let lift_mi =
            mi_with_permutation_null(&lift_preds, 2, &true_div, 2, perm_trials, seed_ctr);
        cofactor_controls.push(CofactorEllControl {
            ell,
            n_curves: cofactor_curves_per_ell,
            n_samples,
            lift_accuracy: lift_correct as f64 / n_samples.max(1) as f64,
            kernel_accuracy: kernel_correct as f64 / n_samples.max(1) as f64,
            lift_mi,
        });
    }

    let max_mi_bits = stats
        .iter()
        .map(|s| s.res.mi_bits)
        .fold(0.0f64, f64::max);
    let max_abs_z = stats
        .iter()
        .map(|s| s.res.z_score.abs())
        .fold(0.0f64, f64::max);

    Panel3Report {
        n_curves: curves.len(),
        n_pairs: curves.len() * ells.len(),
        elkies_pairs,
        atkin_pairs,
        classification_matches,
        velu_isogenies_built,
        velu_order_preserved,
        velu_hom_verified,
        prime_order_samples_per_curve: samples_per_curve,
        prime_order_total_samples: curves.len() * samples_per_curve,
        prime_order_lift_checked,
        prime_order_lift_true,
        stats,
        max_mi_bits,
        max_abs_z,
        cofactor_controls,
    }
}
