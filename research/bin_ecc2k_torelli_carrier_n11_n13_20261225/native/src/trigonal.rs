#![forbid(unsafe_code)]

//! Non-hyperelliptic smooth trigonal / C_{3,m} curves over F_2 for g = 10, 11, 12:
//! - g = 10: C_{3,11}: y^3 + p(x) y^2 + q(x) y + r(x) = 0, deg p <= 3, deg q <= 7, r monic deg 11
//! - g = 11: Hirzebruch F_3 trigonal (3 C_0 + 11 F): s_0(x) y^3 + s_1(x) y^2 + s_2(x) y + s_3(x) = 0
//!   with s_0 monic deg 2, deg s_1 <= 5, deg s_2 <= 8, deg s_3 <= 11
//! - g = 12: C_{3,13}: y^3 + p(x) y^2 + q(x) y + r(x) = 0, deg p <= 4, deg q <= 8, r monic deg 13
//!
//! By Castelnuovo-Severi, no smooth trigonal curve of genus g >= 3 is hyperelliptic.

use crate::gf2k::{pderiv, pgcd, pmul, Field2k, FieldTower, SplitMix64};

/// Fiber splitting type above a degree-d place of P^1 for a smooth degree-3 cover.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CubicFiber {
    /// 3 distinct linear roots in F_{2^d}: contributes 3d to all N_{m*d}
    Split3,
    /// 1 linear + 1 irreducible quadratic in F_{2^d}: d for odd m, 3d for even m
    Split1Quad2,
    /// 1 irreducible cubic over F_{2^d}: 0 if 3 !| m, 3d if 3 | m
    Inert3,
    /// 1 double root + 1 simple root (simple ramification): 2d to all N_{m*d}
    Ram2Plus1,
    /// 1 triple root (total ramification): d to all N_{m*d}
    Ram3,
}

/// Classify a monic cubic y^3 + b y^2 + c y + d = 0 over F_{2^k} in O(1) using precomputed tables.
#[inline]
pub fn classify_monic_cubic(b: u16, c: u16, d: u16, fld: &Field2k) -> CubicFiber {
    // Depress via y = u + b: u^3 + A u + B = 0, where A = b^2 + c, B = b*c + d (char 2).
    let a = fld.sq(b) ^ c;
    let big_b = fld.mul(b, c) ^ d;
    if big_b == 0 {
        if a == 0 {
            return CubicFiber::Ram3;
        }
        return CubicFiber::Ram2Plus1;
    }
    if a == 0 {
        // u^3 = big_b != 0
        if fld.d.is_multiple_of(2) {
            if (fld.log[big_b as usize] as usize).is_multiple_of(3) {
                return CubicFiber::Split3;
            }
            return CubicFiber::Inert3;
        }
        return CubicFiber::Split1Quad2;
    }
    // Both a != 0 and big_b != 0: substitute u = sqrt(a) * v -> v^3 + v + C = 0
    // where C = big_b / (a * sqrt(a)).
    let sa = fld.sqrt[a as usize];
    let denom = fld.mul(a, sa);
    let c_norm = fld.div(big_b, denom);
    match fld.cubic_roots[c_norm as usize] {
        3 => CubicFiber::Split3,
        1 => CubicFiber::Split1Quad2,
        0 => CubicFiber::Inert3,
        _ => unreachable!("v^3 + v + C with C != 0 is always separable"),
    }
}

/// Classify the fiber of s0 y^3 + s1 y^2 + s2 y + s3 = 0 (including y = inf when s0 == 0).
#[inline]
pub fn classify_general_cubic(s0: u16, s1: u16, s2: u16, s3: u16, fld: &Field2k) -> CubicFiber {
    if s0 != 0 {
        let inv0 = fld.inv[s0 as usize];
        let b = fld.mul(s1, inv0);
        let c = fld.mul(s2, inv0);
        let d = fld.mul(s3, inv0);
        return classify_monic_cubic(b, c, d, fld);
    }
    // s0 == 0: 1 smooth point at y = inf (since gcd(s0, s1) == 1 => s1 != 0)
    // plus roots of Artin-Schreier quadratic s1 y^2 + s2 y + s3 = 0.
    // Smoothness also ensures gcd(s0, s2) == 1 => s2 != 0!
    // Substitute y = (s2 / s1) * z -> z^2 + z = (s1 * s3) / s2^2.
    let val = fld.mul(fld.mul(s1, s3), fld.inv_sq[s2 as usize]);
    if fld.trace[val as usize] == 0 {
        // 2 finite roots + 1 point at y = inf => 3 distinct points in F_{2^d}
        CubicFiber::Split3
    } else {
        // 0 finite roots (irred quadratic) + 1 point at y = inf
        CubicFiber::Split1Quad2
    }
}

/// Exact affine smoothness of C_{3,m}: y^3 + p y^2 + q y + r = 0 over F_2_bar.
/// Automatically smooth at infinity when 3 !| m and r is monic of degree m.
#[inline]
pub fn is_smooth_c3m(p: u64, q: u64, r: u64) -> bool {
    let disc = pmul(p, q) ^ r;
    let pp = pderiv(p);
    let qp = pderiv(q);
    let rp = pderiv(r);
    let t1 = pmul(pmul(qp, qp), q);
    let t2_inner = pmul(pp, q) ^ rp;
    let t2 = pmul(t2_inner, t2_inner);
    let e = t1 ^ t2;
    pgcd(disc, e) == 1
}

/// Exact 4-chart smoothness of Hirzebruch F_3 trigonal curve (g = 11):
/// s0(x) y^3 + s1(x) y^2 + s2(x) y + s3(x) = 0,
/// with s0 monic deg 2, deg s1 <= 5, deg s2 <= 8, deg s3 <= 11.
#[inline]
pub fn is_smooth_f3_trigonal(s0: u64, s1: u64, s2: u64, s3: u64) -> bool {
    // Chart 2 (z = 0) & affine s0 = 0 check: gcd(s0, s1) == 1 and gcd(s0, s2) == 1.
    if pgcd(s0, s1) != 1 || pgcd(s0, s2) != 1 {
        return false;
    }
    // Affine s0 != 0 check:
    let disc = pmul(s1, s2) ^ pmul(s0, s3);
    let s0p = pderiv(s0);
    let s1p = pderiv(s1);
    let s2p = pderiv(s2);
    let s3p = pderiv(s3);
    let a_term = pmul(s0p, s2) ^ pmul(s0, s2p);
    let b_term = pmul(s1p, s2) ^ pmul(s0, s3p);
    let e = pmul(pmul(a_term, a_term), s2) ^ pmul(s0, pmul(b_term, b_term));
    if pgcd(disc, e) != 1 {
        return false;
    }
    // Chart 3 at u = 1/x = 0: leading cubic v^3 + c1 v^2 + c2 v + c3 = 0
    // where c1 = [x^5]s1, c2 = [x^8]s2, c3 = [x^11]s3 (s0 is monic deg 2 so c0 = 1).
    let c1 = (s1 >> 5) & 1;
    let c2 = (s2 >> 8) & 1;
    let c3 = (s3 >> 11) & 1;
    if ((c1 & c2) ^ c3) == 1 {
        // Separable cubic at u = 0 => automatically smooth
        return true;
    }
    // Double/triple root at v = c2 in F_2: smooth iff partial_u F_tilde(0, c2) == 1
    let d0 = (s0 >> 1) & 1;
    let d1 = (s1 >> 4) & 1;
    let d2 = (s2 >> 7) & 1;
    let d3 = (s3 >> 10) & 1;
    let fu = (d0 & c2) ^ (d1 & c2) ^ (d2 & c2) ^ d3;
    fu == 1
}

/// Trigonal curve model covering C_{3,11} (g=10), F_3-trigonal (g=11), and C_{3,13} (g=12).
#[derive(Clone, Copy, Debug)]
pub struct TrigonalCurve {
    pub s0: u64,
    pub s1: u64,
    pub s2: u64,
    pub s3: u64,
    pub is_f3: bool,
}

impl TrigonalCurve {
    /// Sample uniform smooth non-hyperelliptic trigonal curve of genus g in {10, 11, 12}.
    pub fn sample_smooth(g: usize, rng: &mut SplitMix64) -> Self {
        match g {
            10 => {
                // C_{3,11}: deg p <= 3 (4b), deg q <= 7 (8b), r monic deg 11 (11b)
                for _ in 0..10_000 {
                    let w = rng.next_u64();
                    let p = w & 0xF;
                    let q = (w >> 4) & 0xFF;
                    let r = ((w >> 12) & 0x7FF) | (1u64 << 11);
                    if is_smooth_c3m(p, q, r) {
                        return Self {
                            s0: 1,
                            s1: p,
                            s2: q,
                            s3: r,
                            is_f3: false,
                        };
                    }
                }
                panic!("sample_smooth C3,11 exceeded draw cap");
            }
            11 => {
                // Hirzebruch F_3 trigonal: s0 monic deg 2 (2b), s1<=5 (6b), s2<=8 (9b), s3<=11 (12b)
                for _ in 0..10_000 {
                    let w = rng.next_u64();
                    let s0 = (w & 0x3) | (1u64 << 2);
                    let s1 = (w >> 2) & 0x3F;
                    let s2 = (w >> 8) & 0x1FF;
                    let s3 = (w >> 17) & 0xFFF;
                    if is_smooth_f3_trigonal(s0, s1, s2, s3) {
                        return Self {
                            s0,
                            s1,
                            s2,
                            s3,
                            is_f3: true,
                        };
                    }
                }
                panic!("sample_smooth F3-trigonal exceeded draw cap");
            }
            12 => {
                // C_{3,13}: deg p <= 4 (5b), deg q <= 8 (9b), r monic deg 13 (13b)
                for _ in 0..10_000 {
                    let w = rng.next_u64();
                    let p = w & 0x1F;
                    let q = (w >> 5) & 0x1FF;
                    let r = ((w >> 14) & 0x1FFF) | (1u64 << 13);
                    if is_smooth_c3m(p, q, r) {
                        return Self {
                            s0: 1,
                            s1: p,
                            s2: q,
                            s3: r,
                            is_f3: false,
                        };
                    }
                }
                panic!("sample_smooth C3,13 exceeded draw cap");
            }
            _ => panic!("unsupported trigonal genus {g}"),
        }
    }

    /// Fiber type at x = infinity over F_2 (degree 1).
    #[inline]
    pub fn inf_fiber(&self, f2: &Field2k) -> CubicFiber {
        if !self.is_f3 {
            // C_{3,11} and C_{3,13}: single totally ramified point at infinity
            CubicFiber::Ram3
        } else {
            let c1 = ((self.s1 >> 5) & 1) as u16;
            let c2 = ((self.s2 >> 8) & 1) as u16;
            let c3 = ((self.s3 >> 11) & 1) as u16;
            classify_monic_cubic(c1, c2, c3, f2)
        }
    }

    /// Exact point counts #C(F_{2^k}) for k = 1..=kmax using Frobenius-orbit cubic fibers.
    pub fn count_full(&self, kmax: usize, tower: &FieldTower) -> Vec<i64> {
        let mut c_s3 = [0i64; 16];
        let mut c_s1q2 = [0i64; 16];
        let mut c_i3 = [0i64; 16];
        let mut c_r21 = [0i64; 16];
        let mut c_r3 = [0i64; 16];

        for d in 1..=kmax {
            let fld = tower.get(d);
            for pl in &fld.places {
                let v0 = if self.is_f3 {
                    Field2k::eval_poly_pows(self.s0, &pl.pows)
                } else {
                    1
                };
                let v1 = Field2k::eval_poly_pows(self.s1, &pl.pows);
                let v2 = Field2k::eval_poly_pows(self.s2, &pl.pows);
                let v3 = Field2k::eval_poly_pows(self.s3, &pl.pows);
                match classify_general_cubic(v0, v1, v2, v3, fld) {
                    CubicFiber::Split3 => c_s3[d] += 1,
                    CubicFiber::Split1Quad2 => c_s1q2[d] += 1,
                    CubicFiber::Inert3 => c_i3[d] += 1,
                    CubicFiber::Ram2Plus1 => c_r21[d] += 1,
                    CubicFiber::Ram3 => c_r3[d] += 1,
                }
            }
        }

        let inf = self.inf_fiber(tower.get(1));
        let mut out = vec![0i64; kmax];
        for (idx, slot) in out.iter_mut().enumerate() {
            let k = idx + 1;
            let mut nk = fiber_contrib(inf, k);
            for d in 1..=k {
                if k.is_multiple_of(d) {
                    let m = k / d;
                    let mut contrib = 3 * c_s3[d] + 2 * c_r21[d] + c_r3[d];
                    contrib += if m.is_multiple_of(2) {
                        3 * c_s1q2[d]
                    } else {
                        c_s1q2[d]
                    };
                    if m.is_multiple_of(3) {
                        contrib += 3 * c_i3[d];
                    }
                    nk += (d as i64) * contrib;
                }
            }
            *slot = nk;
        }
        out
    }

    /// Direct brute-force point count over all (x, y) in F_{2^k}^2 + infinity (for unit tests).
    #[cfg(test)]
    pub fn count_bruteforce(&self, fld: &Field2k, f2: &Field2k) -> i64 {
        let mut cnt = fiber_contrib(self.inf_fiber(f2), fld.d);
        for x in 0..fld.q {
            let xv = x as u16;
            let v0 = if self.is_f3 {
                fld.eval_poly(self.s0, xv)
            } else {
                1
            };
            let v1 = fld.eval_poly(self.s1, xv);
            let v2 = fld.eval_poly(self.s2, xv);
            let v3 = fld.eval_poly(self.s3, xv);
            if v0 == 0 {
                // 1 point at y = infinity in chart 2
                cnt += 1;
            }
            for y in 0..fld.q {
                let yv = y as u16;
                let y2 = fld.sq(yv);
                let y3 = fld.mul(y2, yv);
                let val = fld.mul(v0, y3) ^ fld.mul(v1, y2) ^ fld.mul(v2, yv) ^ v3;
                if val == 0 {
                    cnt += 1;
                }
            }
        }
        cnt
    }
}

#[inline]
fn fiber_contrib(fiber: CubicFiber, m: usize) -> i64 {
    match fiber {
        CubicFiber::Split3 => 3,
        CubicFiber::Split1Quad2 => {
            if m.is_multiple_of(2) {
                3
            } else {
                1
            }
        }
        CubicFiber::Inert3 => {
            if m.is_multiple_of(3) {
                3
            } else {
                0
            }
        }
        CubicFiber::Ram2Plus1 => 2,
        CubicFiber::Ram3 => 1,
    }
}
