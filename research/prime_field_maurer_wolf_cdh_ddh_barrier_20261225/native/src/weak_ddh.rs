#![forbid(unsafe_code)]

use crate::{
    count_curve_order, is_prime_u64, legendre, mod_add, mod_inv, mod_mul, mod_sub, roc_auc,
    welch_z, EcCurve, EcPoint, SplitMix64,
};

/// Element of F_{p^2} = F_p[i] / (i^2 + 1) for p = 3 mod 4.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub fn one() -> Self {
        Self { c0: 1, c1: 0 }
    }

    pub fn add(self, o: Self, p: u64) -> Self {
        Self {
            c0: mod_add(self.c0, o.c0, p),
            c1: mod_add(self.c1, o.c1, p),
        }
    }

    pub fn sub(self, o: Self, p: u64) -> Self {
        Self {
            c0: mod_sub(self.c0, o.c0, p),
            c1: mod_sub(self.c1, o.c1, p),
        }
    }

    pub fn mul(self, o: Self, p: u64) -> Self {
        // (a + b i)(c + d i) = (ac - bd) + (ad + bc) i
        let ac = mod_mul(self.c0, o.c0, p);
        let bd = mod_mul(self.c1, o.c1, p);
        let ad = mod_mul(self.c0, o.c1, p);
        let bc = mod_mul(self.c1, o.c0, p);
        Self {
            c0: mod_sub(ac, bd, p),
            c1: mod_add(ad, bc, p),
        }
    }

    pub fn sq(self, p: u64) -> Self {
        let a2 = mod_mul(self.c0, self.c0, p);
        let b2 = mod_mul(self.c1, self.c1, p);
        let ab = mod_mul(self.c0, self.c1, p);
        Self {
            c0: mod_sub(a2, b2, p),
            c1: mod_add(ab, ab, p),
        }
    }

    pub fn conj(self, p: u64) -> Self {
        Self {
            c0: self.c0,
            c1: if self.c1 == 0 { 0 } else { p - self.c1 },
        }
    }

    pub fn inv(self, p: u64) -> Self {
        let norm = mod_add(mod_mul(self.c0, self.c0, p), mod_mul(self.c1, self.c1, p), p);
        let inv_n = mod_inv(norm, p).expect("Fp2 inverse of zero");
        let cj = self.conj(p);
        Self {
            c0: mod_mul(cj.c0, inv_n, p),
            c1: mod_mul(cj.c1, inv_n, p),
        }
    }

    pub fn pow(self, mut exp: u64, p: u64) -> Self {
        let mut res = Self::one();
        let mut base = self;
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(base, p);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.sq(p);
            }
        }
        res
    }
}

/// Reduced Tate pairing e_N(P, phi(Q)) in mu_N <= F_{p^2}^* on supersingular E: y^2 = x^3 + x
/// over p = 3 mod 4, N = (p+1)/4 prime, with distortion map phi(x, y) = (-x, i*y).
pub fn supersingular_tate_pairing(
    curve: &EcCurve,
    n: u64,
    p_pt: EcPoint,
    q_pt: EcPoint,
) -> Fp2 {
    let p = curve.p;
    let (xq_raw, yq_raw) = match (p_pt, q_pt) {
        (EcPoint::Inf, _) | (_, EcPoint::Inf) => return Fp2::one(),
        (_, EcPoint::Affine(x, y)) => (x, y),
    };
    // phi(Q) = (x', y') where x' = -xq mod p in F_p, y' = yq * i in F_{p^2}.
    let xp = if xq_raw == 0 { 0 } else { p - xq_raw };
    let yp_i = yq_raw;

    let mut f = Fp2::one();
    let mut t = p_pt;
    let bit_len = 64 - n.leading_zeros();
    for bit_idx in (0..(bit_len - 1)).rev() {
        // Doubling step: tangent at T
        f = f.sq(p);
        if let EcPoint::Affine(tx, ty) = t {
            // slope lambda = (3*tx^2 + 1) / (2*ty)
            let num = mod_add(mod_mul(3, mod_mul(tx, tx, p), p), 1, p);
            let den = mod_add(ty, ty, p);
            let lam = mod_mul(num, mod_inv(den, p).unwrap(), p);
            // line(Q') = (y' - ty) - lam*(x' - tx) = (-ty - lam*(xp - tx)) + yp_i * i
            let dx = mod_sub(xp, tx, p);
            let c0 = mod_sub(if ty == 0 { 0 } else { p - ty }, mod_mul(lam, dx, p), p);
            let line_val = Fp2 { c0, c1: yp_i };
            f = f.mul(line_val, p);
            t = curve.add(t, t);
            // Vertical denominator (xp - x(2T)) is in F_p^* and killed by final exponentiation (p-1).
        }
        if (n >> bit_idx) & 1 == 1 {
            // Addition step: chord through T and P
            match (t, p_pt) {
                (EcPoint::Affine(tx, ty), EcPoint::Affine(px, py)) => {
                    if tx == px && ty != py {
                        // T + P = O: vertical line (xp - tx) in F_p^*, ignored under ^(p-1).
                        t = EcPoint::Inf;
                    } else {
                        let lam = if tx == px {
                            let num = mod_add(mod_mul(3, mod_mul(tx, tx, p), p), 1, p);
                            let den = mod_add(ty, ty, p);
                            mod_mul(num, mod_inv(den, p).unwrap(), p)
                        } else {
                            let num = mod_sub(py, ty, p);
                            let den = mod_sub(px, tx, p);
                            mod_mul(num, mod_inv(den, p).unwrap(), p)
                        };
                        let dx = mod_sub(xp, tx, p);
                        let c0 = mod_sub(if ty == 0 { 0 } else { p - ty }, mod_mul(lam, dx, p), p);
                        let line_val = Fp2 { c0, c1: yp_i };
                        f = f.mul(line_val, p);
                        t = curve.add(t, p_pt);
                    }
                }
                _ => {
                    t = curve.add(t, p_pt);
                }
            }
        }
    }
    debug_assert_eq!(t, EcPoint::Inf, "Miller loop did not end at O");
    // Final exponentiation: (p^2 - 1) / N = 4 * (p - 1).
    // f^(p-1) = conj(f) / f, then raise to 4th power.
    let fp_minus_1 = f.conj(p).mul(f.inv(p), p);
    let sq = fp_minus_1.sq(p);
    sq.sq(p)
}

#[derive(Clone, Debug)]
pub struct SsCurveRow {
    pub bits: u32,
    pub p: u64,
    pub order_n: u64,
    pub bilinearity_ok: bool,
    pub non_degenerate: bool,
    pub real_tp: u64,
    pub real_n: u64,
    pub rand_fp: u64,
    pub rand_n: u64,
    pub advantage: f64,
    pub auc: f64,
}

#[derive(Clone, Debug)]
pub struct EvenCurveRow {
    pub bits: u32,
    pub p: u64,
    pub order_2n: u64,
    pub e0: u64,
    pub hom_checks_ok: u64,
    pub hom_checks_total: u64,
    pub real_tp: u64,
    pub real_n: u64,
    pub rand_fp: u64,
    pub rand_n: u64,
    pub advantage: f64,
    pub auc: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub ss_rows: Vec<SsCurveRow>,
    pub even_rows: Vec<EvenCurveRow>,
    pub ss_total_real: u64,
    pub ss_total_rand: u64,
    pub ss_tp: u64,
    pub ss_fp: u64,
    pub ss_advantage: f64,
    pub ss_auc: f64,
    pub ss_z: f64,
    pub even_total_real: u64,
    pub even_total_rand: u64,
    pub even_tp: u64,
    pub even_fp: u64,
    pub even_advantage: f64,
    pub even_auc: f64,
    pub even_z: f64,
    pub even_hom_verified: u64,
    pub even_hom_total: u64,
}

/// Sample a supersingular k=2 curve y^2 = x^3 + x over p = 3 mod 4 with N = (p+1)/4 prime.
fn sample_supersingular_curve(bits: u32, rng: &mut SplitMix64) -> (EcCurve, EcPoint, u64) {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let cand = lo + (rng.next_u64() % (hi - lo + 1));
        let p = (cand | 3) & hi;
        if p < lo || p % 4 != 3 || !is_prime_u64(p) {
            continue;
        }
        let n = (p + 1) / 4;
        if !is_prime_u64(n) {
            continue;
        }
        let curve = EcCurve::new(p, 1, 0);
        // Find generator G of prime-order subgroup E(F_p)[N]
        for _ in 0..256 {
            if let Some(pt) = curve.random_point(rng) {
                let g = curve.scalar_mul(pt, 4);
                if g != EcPoint::Inf && curve.scalar_mul(g, n) == EcPoint::Inf {
                    return (curve, g, n);
                }
            }
        }
    }
}

/// Kummer 2-descent map delta_2(P) = ((x(P) - e0) | p) on cyclic even-order E: y^2 = (x - e0)(x^2 + u*x + v).
pub fn delta_2(p_pt: EcPoint, e0: u64, p: u64) -> i8 {
    match p_pt {
        EcPoint::Inf => 1,
        EcPoint::Affine(x, _) => {
            if x == e0 {
                // Unique 2-torsion point T = [N]G in cyclic Z/2NZ has odd log N => delta_2(T) = -1.
                -1
            } else {
                legendre(mod_sub(x, e0, p), p)
            }
        }
    }
}

/// Sample a cyclic even-order curve #E(F_p) = 2*N (N odd prime) in short Weierstrass form
/// y^2 = x^3 + a*x + b with a unique rational 2-torsion point (e0, 0).
fn sample_even_order_curve(bits: u32, rng: &mut SplitMix64) -> (EcCurve, EcPoint, u64, u64) {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let cand = lo + (rng.next_u64() % (hi - lo + 1));
        let p = (cand | 1) & hi;
        if p < lo || !is_prime_u64(p) || p < 100 {
            continue;
        }
        // Build y^2 = (x - e0)*(x^2 + e0*x + v) = x^3 + (v - e0^2)*x - e0*v
        // Discriminant of quadratic x^2 + e0*x + v is D = e0^2 - 4*v; require D to be QNR mod p
        // so E[2](F_p) has order 2 (unique 2-torsion point (e0, 0)), guaranteeing cyclic Sylow 2-subgroup!
        for _ in 0..32 {
            let e0 = 1 + (rng.next_u64() % (p - 1));
            let v = 1 + (rng.next_u64() % (p - 1));
            let e0_sq = mod_mul(e0, e0, p);
            let q_disc = mod_sub(e0_sq, mod_mul(4, v, p), p);
            if legendre(q_disc, p) != -1 {
                continue;
            }
            // Also require e0 not a root of x^2 + e0*x + v: 2*e0^2 + v != 0
            if mod_add(mod_mul(2, e0_sq, p), v, p) == 0 {
                continue;
            }
            let a = mod_sub(v, e0_sq, p);
            let b = mod_sub(0, mod_mul(e0, v, p), p);
            let curve = EcCurve::new(p, a, b);
            let order = count_curve_order(&curve, rng.next_u64());
            if order.is_multiple_of(2) && (order / 2) % 2 == 1 && is_prime_u64(order / 2) {
                let n = order / 2;
                // Find generator G of full cyclic group of order 2N (delta_2(G) == -1 and [2]G != O, [N]G != O)
                for _ in 0..64 {
                    if let Some(g) = curve.random_point(rng) {
                        if g != EcPoint::Inf
                            && curve.scalar_mul(g, 2) != EcPoint::Inf
                            && curve.scalar_mul(g, n) != EcPoint::Inf
                            && curve.scalar_mul(g, order) == EcPoint::Inf
                            && delta_2(g, e0, p) == -1
                        {
                            return (curve, g, order, e0);
                        }
                    }
                }
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel2(
    ss_bits: &[u32],
    even_bits: &[u32],
    n_real: u64,
    n_rand: u64,
    rng_ss_c: &mut SplitMix64,
    rng_ss_t: &mut SplitMix64,
    rng_ev_c: &mut SplitMix64,
    rng_ev_t: &mut SplitMix64,
) -> Panel2Report {
    let mut ss_rows = Vec::with_capacity(ss_bits.len());
    let mut ss_real_scores = Vec::with_capacity(ss_bits.len() * n_real as usize);
    let mut ss_rand_scores = Vec::with_capacity(ss_bits.len() * n_rand as usize);

    for &bits in ss_bits {
        let (curve, g, n) = sample_supersingular_curve(bits, rng_ss_c);
        // Verify non-degeneracy and bilinearity
        let e_gg = supersingular_tate_pairing(&curve, n, g, g);
        let non_deg = e_gg != Fp2::one() && e_gg.pow(n, curve.p) == Fp2::one();
        let ta = 1 + (rng_ss_t.next_u64() % (n - 1));
        let tb = 1 + (rng_ss_t.next_u64() % (n - 1));
        let pa = curve.scalar_mul(g, ta);
        let pb = curve.scalar_mul(g, tb);
        let lhs = supersingular_tate_pairing(&curve, n, pa, pb);
        let rhs = e_gg.pow(((ta as u128 * tb as u128) % n as u128) as u64, curve.p);
        let bilin = lhs == rhs;
        assert!(non_deg && bilin, "Tate pairing verification failed on p={}", curve.p);

        let mut c_real = Vec::with_capacity(n_real as usize);
        let mut c_rand = Vec::with_capacity(n_rand as usize);
        let mut tp = 0u64;
        let mut fp = 0u64;

        for _ in 0..n_real {
            let a = 1 + (rng_ss_t.next_u64() % (n - 1));
            let b = 1 + (rng_ss_t.next_u64() % (n - 1));
            let c = ((a as u128 * b as u128) % n as u128) as u64;
            let pa = curve.scalar_mul(g, a);
            let pb = curve.scalar_mul(g, b);
            let pc = curve.scalar_mul(g, c);
            let eq = supersingular_tate_pairing(&curve, n, pa, pb)
                == supersingular_tate_pairing(&curve, n, g, pc);
            let sc = if eq { 1.0 } else { 0.0 };
            if eq {
                tp += 1;
            }
            c_real.push(sc);
            ss_real_scores.push(sc);
        }
        for _ in 0..n_rand {
            let a = 1 + (rng_ss_t.next_u64() % (n - 1));
            let b = 1 + (rng_ss_t.next_u64() % (n - 1));
            let ab = ((a as u128 * b as u128) % n as u128) as u64;
            let mut c = 1 + (rng_ss_t.next_u64() % (n - 1));
            if c == ab {
                c = if c + 1 < n { c + 1 } else { 1 };
            }
            let pa = curve.scalar_mul(g, a);
            let pb = curve.scalar_mul(g, b);
            let pc = curve.scalar_mul(g, c);
            let eq = supersingular_tate_pairing(&curve, n, pa, pb)
                == supersingular_tate_pairing(&curve, n, g, pc);
            let sc = if eq { 1.0 } else { 0.0 };
            if eq {
                fp += 1;
            }
            c_rand.push(sc);
            ss_rand_scores.push(sc);
        }
        let adv = (tp as f64 / n_real as f64) - (fp as f64 / n_rand as f64);
        let auc = roc_auc(&c_real, &c_rand);
        ss_rows.push(SsCurveRow {
            bits,
            p: curve.p,
            order_n: n,
            bilinearity_ok: bilin,
            non_degenerate: non_deg,
            real_tp: tp,
            real_n: n_real,
            rand_fp: fp,
            rand_n: n_rand,
            advantage: adv,
            auc,
        });
    }

    let mut even_rows = Vec::with_capacity(even_bits.len());
    let mut ev_real_scores = Vec::with_capacity(even_bits.len() * n_real as usize);
    let mut ev_rand_scores = Vec::with_capacity(even_bits.len() * n_rand as usize);
    let mut total_hom_ok = 0u64;
    let mut total_hom_all = 0u64;

    for &bits in even_bits {
        let (curve, g, order, e0) = sample_even_order_curve(bits, rng_ev_c);
        // Verify Kummer 2-descent homomorphism on 64 random pairs
        let mut hom_ok = 0u64;
        let hom_tot = 64u64;
        for _ in 0..hom_tot {
            let u = rng_ev_t.next_u64() % order;
            let v = rng_ev_t.next_u64() % order;
            let pu = curve.scalar_mul(g, u);
            let pv = curve.scalar_mul(g, v);
            let puv = curve.add(pu, pv);
            if delta_2(pu, e0, curve.p) * delta_2(pv, e0, curve.p) == delta_2(puv, e0, curve.p) {
                hom_ok += 1;
            }
        }
        assert_eq!(hom_ok, hom_tot, "2-descent homomorphism check failed");
        total_hom_ok += hom_ok;
        total_hom_all += hom_tot;

        let mut c_real = Vec::with_capacity(n_real as usize);
        let mut c_rand = Vec::with_capacity(n_rand as usize);
        let mut tp = 0u64;
        let mut fp = 0u64;

        for _ in 0..n_real {
            let a = 1 + (rng_ev_t.next_u64() % (order - 1));
            let b = 1 + (rng_ev_t.next_u64() % (order - 1));
            let c = ((a as u128 * b as u128) % order as u128) as u64;
            let pa = curve.scalar_mul(g, a);
            let pb = curve.scalar_mul(g, b);
            let pc = curve.scalar_mul(g, c);
            let da = delta_2(pa, e0, curve.p) == -1;
            let db = delta_2(pb, e0, curve.p) == -1;
            let dc = delta_2(pc, e0, curve.p) == -1;
            let hit = (da && db) == dc;
            let sc = if hit { 1.0 } else { 0.0 };
            if hit {
                tp += 1;
            }
            c_real.push(sc);
            ev_real_scores.push(sc);
        }
        for _ in 0..n_rand {
            let a = 1 + (rng_ev_t.next_u64() % (order - 1));
            let b = 1 + (rng_ev_t.next_u64() % (order - 1));
            let c = 1 + (rng_ev_t.next_u64() % (order - 1));
            let pa = curve.scalar_mul(g, a);
            let pb = curve.scalar_mul(g, b);
            let pc = curve.scalar_mul(g, c);
            let da = delta_2(pa, e0, curve.p) == -1;
            let db = delta_2(pb, e0, curve.p) == -1;
            let dc = delta_2(pc, e0, curve.p) == -1;
            let hit = (da && db) == dc;
            let sc = if hit { 1.0 } else { 0.0 };
            if hit {
                fp += 1;
            }
            c_rand.push(sc);
            ev_rand_scores.push(sc);
        }
        let adv = (tp as f64 / n_real as f64) - (fp as f64 / n_rand as f64);
        let auc = roc_auc(&c_real, &c_rand);
        even_rows.push(EvenCurveRow {
            bits,
            p: curve.p,
            order_2n: order,
            e0,
            hom_checks_ok: hom_ok,
            hom_checks_total: hom_tot,
            real_tp: tp,
            real_n: n_real,
            rand_fp: fp,
            rand_n: n_rand,
            advantage: adv,
            auc,
        });
    }

    let ss_total_real = ss_real_scores.len() as u64;
    let ss_total_rand = ss_rand_scores.len() as u64;
    let ss_tp: u64 = ss_rows.iter().map(|r| r.real_tp).sum();
    let ss_fp: u64 = ss_rows.iter().map(|r| r.rand_fp).sum();
    let ss_adv = (ss_tp as f64 / ss_total_real as f64) - (ss_fp as f64 / ss_total_rand as f64);
    let ss_auc = roc_auc(&ss_real_scores, &ss_rand_scores);
    let ss_z = welch_z(&ss_real_scores, &ss_rand_scores);

    let even_total_real = ev_real_scores.len() as u64;
    let even_total_rand = ev_rand_scores.len() as u64;
    let even_tp: u64 = even_rows.iter().map(|r| r.real_tp).sum();
    let even_fp: u64 = even_rows.iter().map(|r| r.rand_fp).sum();
    let even_adv =
        (even_tp as f64 / even_total_real as f64) - (even_fp as f64 / even_total_rand as f64);
    let even_auc = roc_auc(&ev_real_scores, &ev_rand_scores);
    let even_z = welch_z(&ev_real_scores, &ev_rand_scores);

    Panel2Report {
        ss_rows,
        even_rows,
        ss_total_real,
        ss_total_rand,
        ss_tp,
        ss_fp,
        ss_advantage: ss_adv,
        ss_auc,
        ss_z,
        even_total_real,
        even_total_rand,
        even_tp,
        even_fp,
        even_advantage: even_adv,
        even_auc,
        even_z,
        even_hom_verified: total_hom_ok,
        even_hom_total: total_hom_all,
    }
}
