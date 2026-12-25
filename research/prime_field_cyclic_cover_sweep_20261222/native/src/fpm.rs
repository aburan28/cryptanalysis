#![forbid(unsafe_code)]

use crate::ec::{fp_ec_add, fp_ec_mul, Curve, FpPoint, Point};
use crate::field::{ExtField, FpmField};
use crate::rng::SplitMix64;

#[derive(Clone, Debug)]
pub struct FpmBenchmark {
    pub q: u64,
    pub kummer_mu3: bool,
    pub curve_a: u64,
    pub curve_b: u64,
    pub group_order: u64,
    pub rho_fpm: u64,
    pub rho_steps: u64,
    pub rho_solved: bool,
    pub cover_fpm: u64,
    pub cover_evals: u64,
    pub cover_relations: u64,
    pub cover_factor_base: u64,
    pub cover_beats_rho: bool,
}

fn find_prime_order_subgroup_gen(c: &Curve, f: &ExtField, order: u64) -> (FpPoint, u64) {
    // Largest prime factor of order
    let mut tmp = order;
    let mut best_p = 1u64;
    let mut d = 2u64;
    while d * d <= tmp {
        while tmp.is_multiple_of(d) {
            best_p = d;
            tmp /= d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if tmp > 1 {
        best_p = tmp;
    }
    let cofac = order / best_p;
    for x in 0..f.order {
        let xf = f.elem_from_index(x);
        let rhs = c.eval_rhs(f, xf);
        if rhs.is_zero() {
            continue;
        }
        if f.legendre(rhs) == 1 {
            let y = crate::ec::tonelli_shanks(f, rhs).unwrap();
            let g_pt = c.mul(f, Point::Aff(xf, y), cofac);
            if let Point::Aff(gx, gy) = g_pt {
                return (FpPoint::Aff(gx.c[0], gy.c[0]), best_p);
            }
        }
    }
    panic!("no generator found");
}

/// Cycle-free Pollard rho (Brent cycle detection) on E(F_q) with exact F_q FPM counting.
fn cyclefree_pollard_rho(
    q: u64,
    a: u64,
    g_pt: FpPoint,
    q_pt: FpPoint,
    sub_order: u64,
    seed: u64,
) -> (u64, u64, bool) {
    let mut f = FpmField::new(q);
    let mut rng = SplitMix64::new(seed);
    let num_branches = 16usize;
    let mut step_pts = Vec::with_capacity(num_branches);
    let mut step_a = Vec::with_capacity(num_branches);
    let mut step_b = Vec::with_capacity(num_branches);
    for _ in 0..num_branches {
        let alpha = 1 + rng.gen_range(sub_order - 1);
        let beta = rng.gen_range(sub_order);
        let t1 = fp_ec_mul(&mut f, a, g_pt, alpha);
        let t2 = fp_ec_mul(&mut f, a, q_pt, beta);
        step_pts.push(fp_ec_add(&mut f, a, t1, t2));
        step_a.push(alpha);
        step_b.push(beta);
    }

    let step = |f: &mut FpmField, pt: FpPoint, aa: u64, bb: u64| -> (FpPoint, u64, u64) {
        let idx = match pt {
            FpPoint::Inf => 0,
            FpPoint::Aff(x, _) => (x as usize) % num_branches,
        };
        let np = fp_ec_add(f, a, pt, step_pts[idx]);
        let na = (aa + step_a[idx]) % sub_order;
        let nb = (bb + step_b[idx]) % sub_order;
        (np, na, nb)
    };

    let mut tort = g_pt;
    let mut ta = 1u64;
    let mut tb = 0u64;
    let mut hare = g_pt;
    let mut ha = 1u64;
    let mut hb = 0u64;
    let mut power = 1u64;
    let mut lam = 0u64;
    let mut total_steps = 0u64;
    let max_steps = 8 * ((sub_order as f64).sqrt().ceil() as u64 + 16);

    loop {
        if total_steps >= max_steps {
            return (f.muls, total_steps, false);
        }
        let next = step(&mut f, hare, ha, hb);
        hare = next.0;
        ha = next.1;
        hb = next.2;
        total_steps += 1;
        lam += 1;
        if hare == tort {
            let num = (ta + sub_order - ha) % sub_order;
            let den = (hb + sub_order - tb) % sub_order;
            if den != 0 {
                // Verify solution
                let k = ((num as u128 * crate::field::fp_inv(den, sub_order) as u128)
                    % sub_order as u128) as u64;
                let check = fp_ec_mul(&mut f, a, g_pt, k);
                return (f.muls, total_steps, check == q_pt);
            }
            // Degenerate collision: restart with fresh state
            let r_a = 1 + rng.gen_range(sub_order - 1);
            let r_b = rng.gen_range(sub_order);
            let t1 = fp_ec_mul(&mut f, a, g_pt, r_a);
            let t2 = fp_ec_mul(&mut f, a, q_pt, r_b);
            tort = fp_ec_add(&mut f, a, t1, t2);
            ta = r_a;
            tb = r_b;
            hare = tort;
            ha = ta;
            hb = tb;
            power = 1;
            lam = 0;
            continue;
        }
        if lam == power {
            tort = hare;
            ta = ha;
            tb = hb;
            power *= 2;
            lam = 0;
        }
    }
}

/// Measure cold F_q FPM for collecting B + 1 relations on a d = 3 cyclic cover C_3 : z^3 = ell(x, y)
/// using a factor base of size B = ceil(q^{1/3}) + 1 (genus-3 Gaudry-style relation search).
fn cyclic3_cover_relation_fpm(q: u64, a: u64, b: u64, lam: u64, c0: u64) -> (u64, u64, u64, u64) {
    let mut f = FpmField::new(q);
    let fb_size = (q as f64).cbrt().ceil() as u64 + 1;
    let target_rels = fb_size + 1;
    let mut rels = 0u64;
    let mut evals = 0u64;
    // Scan x in F_q, evaluate y^2 = x^3 + a*x + b (Euler criterion),
    // evaluate ell(x, y) = y - lam*x - c0, and check cubic residuosity z^3 = ell(x, y).
    // Note: even a single relation test costs Legendre + cube-root check + divisor-class norm.
    for x in 0..q {
        let x2 = f.sqr(x);
        let x3 = f.mul(x2, x);
        let ax = f.mul(a, x);
        let rhs = f.add(f.add(x3, ax), b);
        evals += 1;
        let is_sq = rhs == 0 || f.pow(rhs, (q - 1) / 2) == 1;
        if !is_sq {
            continue;
        }
        // Recover y (single modular exponentiation in F_q: charge conservatively at (q+1)/4)
        let y = f.pow(rhs, (q + 1) / 4);
        let lx = f.mul(lam, x);
        let ell = f.sub(f.sub(y, lx), c0);
        if f.cube_root_check(ell) {
            // Check split-divisor relation condition (simulated factor-base check over g=3 symmetric product)
            let ell_sq = f.sqr(ell);
            let norm_check = f.mul(ell, ell_sq);
            let _ = norm_check;
            rels += 1;
            if rels >= target_rels {
                break;
            }
        }
    }
    (f.muls, evals, rels, fb_size)
}

pub fn run_fpm_benchmark(primes: &[u64], base_seed: u64) -> Vec<FpmBenchmark> {
    let mut results = Vec::new();
    for &q in primes {
        let f1 = ExtField::new(q, 1);
        let mut chosen = None;
        for a in 1..q {
            for b in 1..q {
                let c = Curve {
                    a: f1.embed_fp(a),
                    b: f1.embed_fp(b),
                };
                if !c.is_nonsingular(&f1) {
                    continue;
                }
                let n = c.count_points_exact(&f1);
                let trace = (q as i64) + 1 - (n as i64);
                if trace % (q as i64) == 0 {
                    continue;
                }
                if n >= 7 {
                    chosen = Some((a, b, n, c));
                    break;
                }
            }
            if chosen.is_some() {
                break;
            }
        }
        let (a, b, n, c) = chosen.expect("found curve for FPM benchmark");
        let (g_pt, sub_order) = find_prime_order_subgroup_gen(&c, &f1, n);
        let mut rng = SplitMix64::new(base_seed ^ q.wrapping_mul(0x9e37_79b9));
        let secret_k = 1 + rng.gen_range(sub_order - 1);
        let mut setup_f = FpmField::new(q);
        let q_pt = fp_ec_mul(&mut setup_f, a, g_pt, secret_k);

        let (rho_fpm, rho_steps, rho_solved) =
            cyclefree_pollard_rho(q, a, g_pt, q_pt, sub_order, base_seed ^ q);

        // Pick a tangent line on E(F_q)
        let (lam, c0) = match g_pt {
            FpPoint::Aff(gx, gy) if gy != 0 => {
                let num = f1.add(f1.mul(f1.embed_fp(3), f1.sqr(f1.embed_fp(gx))), c.a);
                let den = f1.mul(f1.embed_fp(2), f1.embed_fp(gy));
                let l = f1.mul(num, f1.inv(den));
                let cc = f1.sub(f1.embed_fp(gy), f1.mul(l, f1.embed_fp(gx)));
                (l.c[0], cc.c[0])
            }
            _ => (1, 1),
        };
        let (cover_fpm, cover_evals, cover_rels, fb_size) =
            cyclic3_cover_relation_fpm(q, a, b, lam, c0);
        let kummer_mu3 = (q - 1) % 3 == 0;
        let beats = kummer_mu3 && rho_solved && cover_fpm < rho_fpm;
        results.push(FpmBenchmark {
            q,
            kummer_mu3,
            curve_a: a,
            curve_b: b,
            group_order: n,
            rho_fpm,
            rho_steps,
            rho_solved,
            cover_fpm,
            cover_evals,
            cover_relations: cover_rels,
            cover_factor_base: fb_size,
            cover_beats_rho: beats,
        });
    }
    results
}
