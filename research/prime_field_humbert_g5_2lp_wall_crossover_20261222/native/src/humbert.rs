//! Twisted Humbert `(Z/2Z)^4` genus-5 cover `C / F_q` of `E / F_{q^4}`,
//! uniform minimal-cofactor (`h = 4`, `#E(F_{q^4}) = 4 * r`) curve sampling,
//! Galois `F_{q^2}`-subfield closed-form hyperplane norm (`FastHyper`),
//! fast precomputed `L(2 D_inf)` quadric norm (`QuadricNodes`), Panel 1 exact
//! `L`-polynomial & `[8]P` pushforward verification, and the cold blind IC solvers
//! (`humbert_1lp_2core`, `humbert_2lp_gttd`).

use crate::ec::{
    Curve4, Curve8, Pt4, Pt8, factor_u128, gcd_u64, group_order_fq4, invr, mulr,
    try_uniform_h4_order_fq4,
};
use crate::field::{E4, EL, FK, FL, Fp, Rng, Sqrt4, StackGfk, addm, legendre, mulm, powm};
use crate::poly::{self, Interp};
use crate::solver::{
    OneLp2Core, SignedGainGraph2Lp, addr, merge_row, negr, solve_kernel_mod_r, subr,
};
use std::collections::HashSet;
use std::time::Instant;

#[derive(Clone, Copy, Debug)]
pub struct GPt {
    pub x: EL,
    pub w: [EL; 4],
}

#[derive(Clone, Debug)]
pub struct HumbertInstance {
    pub p: u64,
    pub l: FL,
    pub sq4: Sqrt4,
    pub eta: E4,
    pub etas: [E4; 4],
    pub lams: [E4; 4],
    pub mu: E4,
    pub chi_eta: i32,
    pub gamma: E4,
    pub tconj: [[E4; 4]; 4],
    pub a2: E4,
    pub a4: E4,
    pub a6: E4,
    pub e_order: u128,
    pub d_order: u64,
    pub r: u64,
    pub cofactor_h: u64,
    pub trace_e: i128,
    pub is_ordinary: bool,
    pub j_not_0_1728: bool,
    pub j_orbit_4: bool,
}

impl HumbertInstance {
    pub fn fk(&self) -> &FK {
        &self.l.k
    }

    pub fn curve4(&self) -> Curve4<'_> {
        Curve4 {
            f: self.fk(),
            a2: self.a2,
            a4: self.a4,
            a6: self.a6,
        }
    }

    /// Deterministically sample an admissible `(E / F_{q^4}, C / F_q)` instance.
    /// When `enforce_uniform_h4` is true (Panel 2), enforces smooth `E`, `j != 0, 1728`,
    /// `j`-orbit size 4, strictly ordinary (`a_E mod q != 0`), exact minimal cofactor
    /// `#E(F_{q^4}) = 4 * r` with `r` prime (`h = 4`), `r \nmid #D(F_q)`, and `nx >= (q - 1)/2`.
    pub fn sample(p: u64, twist: i32, enforce_uniform_h4: bool, rng: &mut Rng) -> Self {
        assert!((17..(1 << 17)).contains(&p));
        for _cand in 0..50_000 {
            let m = vec![
                rng.below(p),
                rng.below(p),
                rng.below(p),
                rng.below(p),
                1,
            ];
            if !poly::is_irreducible_quartic(&m, p) {
                continue;
            }
            let fk = FK::new(p, [m[0], m[1], m[2], m[3]]);
            let nu = loop {
                let c = [rng.below(p), rng.below(p), rng.below(p), rng.below(p)];
                if fk.chi(&c) == -1 {
                    break c;
                }
            };
            let sq4 = Sqrt4::new(&fk, &nu);
            let eta = loop {
                let c = [rng.below(p), rng.below(p), rng.below(p), rng.below(p)];
                if c != [0; 4] && fk.chi(&c) == twist {
                    break c;
                }
            };
            let alpha = [0, 1, 0, 0];
            let mut lams = [alpha; 4];
            let mut etas = [eta; 4];
            for i in 1..4 {
                lams[i] = fk.frob_uncounted(&lams[i - 1]);
                etas[i] = fk.frob_uncounted(&etas[i - 1]);
            }

            let mut gamma = fk.add(&alpha, &lams[2]);
            if FK::is_fp(&gamma) {
                gamma = fk.add(
                    &fk.mul_uncounted(&alpha, &alpha),
                    &fk.mul_uncounted(&lams[2], &lams[2]),
                );
            }
            if FK::is_fp(&gamma) || fk.frob2_uncounted(&gamma) != gamma {
                continue;
            }

            let e0 = fk.mul_uncounted(&eta, &lams[0]);
            let e1 = fk.mul_uncounted(&eta, &lams[1]);
            let e2 = fk.mul_uncounted(&eta, &lams[2]);
            let a2 = fk.neg(&fk.add(&fk.add(&e0, &e1), &e2));
            let a4 = fk.add(
                &fk.add(&fk.mul_uncounted(&e0, &e1), &fk.mul_uncounted(&e0, &e2)),
                &fk.mul_uncounted(&e1, &e2),
            );
            let a6 = fk.neg(&fk.mul_uncounted(&fk.mul_uncounted(&e0, &e1), &e2));

            let (e_order, r, j_not_0_1728, j_orbit_4, is_ordinary, trace_e) = {
                let cv = Curve4 {
                    f: &fk,
                    a2,
                    a4,
                    a6,
                };
                let Some(j_inv) = cv.j_invariant_and_smooth() else {
                    continue;
                };
                let j_not_0_1728 = j_inv != [0; 4] && j_inv != [1728 % p, 0, 0, 0];
                let j_orbit_4 = fk.orbit_size(&j_inv) == 4;
                if enforce_uniform_h4 && (!j_not_0_1728 || !j_orbit_4) {
                    continue;
                }

                if enforce_uniform_h4 {
                    let Some((ord, r_prime)) = try_uniform_h4_order_fq4(&cv, &sq4, rng) else {
                        continue;
                    };
                    let tr = (p as i128).pow(4) + 1 - ord as i128;
                    let ord_ok = tr % (p as i128) != 0;
                    if !ord_ok {
                        continue;
                    }
                    (ord, r_prime, j_not_0_1728, j_orbit_4, ord_ok, tr)
                } else {
                    let ord = group_order_fq4(&cv, &sq4, rng);
                    let tr = (p as i128).pow(4) + 1 - ord as i128;
                    let ord_ok = tr % (p as i128) != 0;
                    let fs = factor_u128(ord);
                    let (r128, exp_r) = *fs.last().unwrap();
                    let cof = ord / r128;
                    if exp_r != 1 || cof > 128 || !(17..(1u128 << 62)).contains(&r128) {
                        continue;
                    }
                    (ord, r128 as u64, j_not_0_1728, j_orbit_4, ord_ok, tr)
                }
            };

            let ne = fk.norm(&eta);
            let inf_d = (1 + legendre(ne, p)) as u64;
            let mut aff_d = 0u64;
            for x in 0..p {
                let mx = fk.norm(&fk.sub(&[x, 0, 0, 0], &lams[0]));
                let ch = legendre(mulm(ne, mx, p), p);
                if ch == 1 {
                    aff_d += 2;
                } else if ch == 0 {
                    aff_d += 1;
                }
            }
            let d_order = inf_d + aff_d;
            if d_order.is_multiple_of(r) {
                continue;
            }
            let nx = aff_d / 2;
            if enforce_uniform_h4 && nx < (p - 1) / 2 {
                continue;
            }

            let l = FL::new(fk, nu);
            let mu_sq = l.k.mul_uncounted(&etas[1], &etas[2]);
            let mu = if let Some(m4) = sq4.sqrt(&l.k, &mu_sq) {
                m4
            } else {
                let ml = l.sqrt(&l.emb(&mu_sq)).unwrap();
                assert!(FL::in_k4(&ml));
                ml.0
            };

            let mut tconj = [[[0u64; 4]; 4]; 4];
            let mut tj = [1, 0, 0, 0];
            for row_j in &mut tconj {
                row_j[0] = tj;
                for i in 1..4 {
                    row_j[i] = l.k.frob_uncounted(&row_j[i - 1]);
                }
                tj = l.k.mul_uncounted(&tj, &alpha);
            }
            let cofactor_h = (e_order / r as u128) as u64;
            if enforce_uniform_h4 {
                assert_eq!(cofactor_h, 4);
                assert_eq!(e_order, 4 * r as u128);
            }

            return Self {
                p,
                l,
                sq4,
                eta,
                etas,
                lams,
                mu,
                chi_eta: twist,
                gamma,
                tconj,
                a2,
                a4,
                a6,
                e_order,
                d_order,
                r,
                cofactor_h,
                trace_e,
                is_ordinary,
                j_not_0_1728,
                j_orbit_4,
            };
        }
        panic!("HumbertInstance::sample exhausted 50,000 candidates at p={p}");
    }

    pub fn phi(&self, q: &GPt) -> GPt {
        let l = &self.l;
        GPt {
            x: l.frob(&q.x),
            w: [
                l.frob(&q.w[3]),
                l.frob(&q.w[0]),
                l.frob(&q.w[1]),
                l.frob(&q.w[2]),
            ],
        }
    }

    pub fn on_c(&self, q: &GPt) -> bool {
        let l = &self.l;
        (0..4).all(|i| {
            let rhs = l.mul(&l.emb(&self.etas[i]), &l.sub(&q.x, &l.emb(&self.lams[i])));
            l.mul(&q.w[i], &q.w[i]) == rhs
        })
    }

    pub fn basis12(&self, q: &GPt) -> [EL; 12] {
        let l = &self.l;
        let mut g = [l.zero(); 12];
        g[0] = l.one();
        g[1] = q.x;
        for j in 0..4 {
            let mut s1 = l.zero();
            let mut s2 = l.zero();
            for i in 0..4 {
                let c = l.emb(&self.tconj[j][i]);
                s1 = l.add(&s1, &l.mul(&c, &q.w[i]));
                s2 = l.add(&s2, &l.mul(&c, &l.mul(&q.w[i], &q.w[(i + 1) % 4])));
            }
            g[2 + j] = s1;
            g[6 + j] = s2;
        }
        let w02 = l.mul(&q.w[0], &q.w[2]);
        let w13 = l.mul(&q.w[1], &q.w[3]);
        for (idx, d) in [[1, 0, 0, 0], self.gamma].iter().enumerate() {
            let dp = l.k.frob(d);
            g[10 + idx] = l.add(&l.mul(&l.emb(d), &w02), &l.mul(&l.emb(&dp), &w13));
        }
        g
    }
}

/// Factor base of `F_q`-rational points on `C`, paired by `iota(x, w) = (x, -w)`.
pub struct FactorBase {
    pub xs: Vec<u64>,
    pub xidx: Vec<usize>,
    pub rows: Vec<[u64; 12]>,
    pub pick: Vec<usize>,
    pub is_small: Vec<bool>,
}

impl FactorBase {
    pub fn build(s: &HumbertInstance, gttd_coeff: f64, subset_seed: u64) -> Self {
        let fk = s.fk();
        let p = s.p;
        let mut xs = Vec::new();
        let mut xidx = vec![usize::MAX; p as usize];
        let mut rows = Vec::new();
        let gam_f = fk.frob(&s.gamma);

        for x in 0..p {
            let z = fk.mul(&s.eta, &fk.sub(&[x, 0, 0, 0], &s.lams[0]));
            if fk.chi(&z) != 1 {
                continue;
            }
            let mut w = s.sq4.sqrt(fk, &z).unwrap();
            let wn = fk.neg(&w);
            if wn < w {
                w = wn;
            }
            xidx[x as usize] = xs.len();
            xs.push(x);

            let mut wi = [w; 4];
            for i in 1..4 {
                wi[i] = fk.frob(&wi[i - 1]);
            }
            let mut g = [[0u64; 4]; 12];
            g[0] = [1, 0, 0, 0];
            g[1] = [x, 0, 0, 0];
            let ww = [
                fk.mul(&wi[0], &wi[1]),
                fk.mul(&wi[1], &wi[2]),
                fk.mul(&wi[2], &wi[3]),
                fk.mul(&wi[3], &wi[0]),
            ];
            for j in 0..4 {
                let mut s1 = [0u64; 4];
                let mut s2 = [0u64; 4];
                for i in 0..4 {
                    let c = &s.tconj[j][i];
                    s1 = fk.add(&s1, &fk.mul(c, &wi[i]));
                    s2 = fk.add(&s2, &fk.mul(c, &ww[i]));
                }
                g[2 + j] = s1;
                g[6 + j] = s2;
            }
            let w02 = fk.mul(&wi[0], &wi[2]);
            let w13 = fk.mul(&wi[1], &wi[3]);
            g[10] = fk.add(&w02, &w13);
            g[11] = fk.add(&fk.mul(&s.gamma, &w02), &fk.mul(&gam_f, &w13));

            let mut row = [0u64; 12];
            for c in 0..12 {
                assert!(FK::is_fp(&g[c]), "basis12 not F_q-valued at rational point");
                row[c] = g[c][0];
            }
            let mut rowm = row;
            for c in 2..6 {
                rowm[c] = fk.f.neg(row[c]);
            }
            rows.push(row);
            rows.push(rowm);
        }

        let nx = xs.len();
        let k_target = (gttd_coeff * (p as f64).powf(0.80)).round() as usize;
        let k = k_target.clamp(12, nx.saturating_sub(4).max(12));
        let mut idx: Vec<usize> = (0..nx).collect();
        let mut prng = Rng(subset_seed ^ p.wrapping_mul(0x9E37_79B9));
        for i in (1..idx.len()).rev() {
            idx.swap(i, prng.below(i as u64 + 1) as usize);
        }
        idx.truncate(k);
        idx.sort_unstable();
        let mut is_small = vec![false; nx];
        for &j in &idx {
            is_small[j] = true;
        }
        Self {
            xs,
            xidx,
            rows,
            pick: idx,
            is_small,
        }
    }
}

pub type DeferredT6 = Option<(QuadricPre, u64)>;

pub struct QuadricPre {
    c0: u64,
    c1: u64,
    b: [E4; 4],
    cc: [E4; 4],
    d0: E4,
    d1: E4,
}

/// Precomputed `FL` square roots at interpolation nodes `t = 0..=16` for `L(2 D_inf)` quadrics.
pub struct QuadricNodes {
    pub r: Vec<[EL; 4]>,
    pub rr: Vec<[EL; 6]>,
    pub interp5: Interp,
    pub interp16: Interp,
}

impl QuadricNodes {
    pub fn new(s: &HumbertInstance) -> Self {
        let l = &s.l;
        let fk = s.fk();
        let mut r = Vec::with_capacity(17);
        let mut rr = Vec::with_capacity(17);
        for t in 0..=16u64 {
            let z = fk.mul(&s.eta, &fk.sub(&[t, 0, 0, 0], &s.lams[0]));
            let r0 = l.sqrt(&l.emb(&z)).unwrap();
            let mut ri = [r0; 4];
            for i in 1..4 {
                ri[i] = l.frob(&ri[i - 1]);
            }
            rr.push([
                l.mul(&ri[0], &ri[1]),
                l.mul(&ri[1], &ri[2]),
                l.mul(&ri[2], &ri[3]),
                l.mul(&ri[3], &ri[0]),
                l.mul(&ri[0], &ri[2]),
                l.mul(&ri[1], &ri[3]),
            ]);
            r.push(ri);
        }
        let interp5 = Interp::new(5, s.p);
        let interp16 = Interp::new(16, s.p);
        fk.add_ops(interp5.build_ops + interp16.build_ops);
        Self {
            r,
            rr,
            interp5,
            interp16,
        }
    }

    fn quadric_pre(&self, s: &HumbertInstance, c: &[u64; 12]) -> QuadricPre {
        let fk = s.fk();
        let mut b = [[0u64; 4]; 4];
        let mut cc = [[0u64; 4]; 4];
        b[0] = [c[2], c[3], c[4], c[5]];
        cc[0] = [c[6], c[7], c[8], c[9]];
        for i in 1..4 {
            b[i] = fk.frob(&b[i - 1]);
            cc[i] = fk.frob(&cc[i - 1]);
        }
        let d0 = fk.add(&[c[10], 0, 0, 0], &fk.scal(c[11], &s.gamma));
        let d1 = fk.frob(&d0);
        QuadricPre {
            c0: c[0],
            c1: c[1],
            b,
            cc,
            d0,
            d1,
        }
    }

    fn quadric_norm_at_pre(&self, s: &HumbertInstance, pr: &QuadricPre, t: usize) -> u64 {
        let l = &s.l;
        let fk = s.fk();
        let rt = &self.r[t];
        let rrt = &self.rr[t];
        let br: [EL; 4] = [
            l.mul_k4(&pr.b[0], &rt[0]),
            l.mul_k4(&pr.b[1], &rt[1]),
            l.mul_k4(&pr.b[2], &rt[2]),
            l.mul_k4(&pr.b[3], &rt[3]),
        ];
        let cr: [EL; 4] = [
            l.mul_k4(&pr.cc[0], &rrt[0]),
            l.mul_k4(&pr.cc[1], &rrt[1]),
            l.mul_k4(&pr.cc[2], &rrt[2]),
            l.mul_k4(&pr.cc[3], &rrt[3]),
        ];
        let d0r = l.mul_k4(&pr.d0, &rrt[4]);
        let d1r = l.mul_k4(&pr.d1, &rrt[5]);
        fk.add_ops(1);
        let a = fk.f.add(pr.c0, fk.f.mul(pr.c1, t as u64));

        let mut prod = l.one();
        for e in 0..8u32 {
            let eps = [
                1i32,
                if e & 1 != 0 { -1 } else { 1 },
                if e & 2 != 0 { -1 } else { 1 },
                if e & 4 != 0 { -1 } else { 1 },
            ];
            let mut v = l.zero();
            for i in 0..4 {
                v = if eps[i] > 0 {
                    l.add(&v, &br[i])
                } else {
                    l.sub(&v, &br[i])
                };
            }
            let mut u = l.scalar(a);
            for i in 0..4 {
                let sg = eps[i] * eps[(i + 1) % 4];
                u = if sg > 0 {
                    l.add(&u, &cr[i])
                } else {
                    l.sub(&u, &cr[i])
                };
            }
            u = if eps[0] * eps[2] > 0 {
                l.add(&u, &d0r)
            } else {
                l.sub(&u, &d0r)
            };
            u = if eps[1] * eps[3] > 0 {
                l.add(&u, &d1r)
            } else {
                l.sub(&u, &d1r)
            };
            // u^2 - v^2 = (u - v)(u + v): 1 FL mul instead of 2 FL sqrs
            let factor = l.mul(&l.sub(&u, &v), &l.add(&u, &v));
            prod = if e == 0 { factor } else { l.mul(&prod, &factor) };
        }
        assert!(FL::in_fp(&prod), "quadric norm not in F_q");
        prod.0[0]
    }

    /// Evaluates the degree-5 residual `N(G)(x) / known_deg11(x)` using 6 nodes (`t = 0..=5`)
    /// whenever `known_deg11(t) != 0` on `t = 0..=6`, plus deferred `t = 6` verification
    /// via `verify_quadric_t6`, falling back to 17-node `interp16` otherwise.
    pub fn quadric_residual_deg5(
        &self,
        s: &HumbertInstance,
        c: &[u64; 12],
        known11: &[u64],
    ) -> Option<(Vec<u64>, DeferredT6)> {
        let fk = s.fk();
        let p = s.p;
        let mut kn_vals = [0u64; 7];
        let mut can_use_6 = true;
        for (t, kv) in kn_vals.iter_mut().enumerate() {
            fk.add_ops(11);
            let v = poly::eval(known11, t as u64, p);
            if v == 0 {
                can_use_6 = false;
                break;
            }
            *kv = v;
        }

        let pr = self.quadric_pre(s, c);
        if can_use_6 {
            let mut rvals = [0u64; 6];
            for t in 0..6 {
                let nt = self.quadric_norm_at_pre(s, &pr, t);
                let inv_k = fk.inv_fp[kn_vals[t] as usize] as u64;
                fk.add_ops(2);
                rvals[t] = fk.f.mul(nt, inv_k);
            }
            fk.add_ops(36);
            let res = self.interp5.interpolate(&rvals, p);
            if poly::deg(&res) != 5 {
                return None;
            }
            return Some((res, Some((pr, kn_vals[6]))));
        }

        let mut vals = [0u64; 17];
        for (t, vt) in vals.iter_mut().enumerate() {
            *vt = self.quadric_norm_at_pre(s, &pr, t);
        }
        fk.add_ops(289);
        let n_poly = self.interp16.interpolate(&vals, p);
        if poly::deg(&n_poly) != 16 {
            return None;
        }
        fk.add_ops(6 * 12);
        let (res, rem) = poly::divrem(&n_poly, known11, p);
        assert!(rem.is_empty(), "quadric section not divisible by known11");
        if poly::deg(&res) == 5 {
            Some((res, None))
        } else {
            None
        }
    }
}

// ---- Galois F_{q^2}-Subfield Hyperplane Norm & Equal-Degree Splitter ----

pub type E2 = [u64; 2];

#[derive(Clone, Copy)]
struct QuartRing {
    red: [[u64; 4]; 3],
}

impl QuartRing {
    #[inline(always)]
    fn mul(&self, f: &Fp, a: &E4, b: &E4) -> E4 {
        let mut c = [0u64; 7];
        for i in 0..4 {
            for j in 0..4 {
                c[i + j] += a[i] * b[j];
            }
        }
        let mut r = [c[0], c[1], c[2], c[3]];
        for h in 0..3 {
            let ch = f.red(c[4 + h]);
            for (ri, &red_hi) in r.iter_mut().zip(&self.red[h]) {
                *ri += ch * red_hi;
            }
        }
        [f.red(r[0]), f.red(r[1]), f.red(r[2]), f.red(r[3])]
    }

    #[inline(always)]
    fn mul_t(&self, f: &Fp, a: &E4) -> E4 {
        let a3 = a[3];
        [
            f.red(a3 * self.red[0][0]),
            f.red(a[0] + a3 * self.red[0][1]),
            f.red(a[1] + a3 * self.red[0][2]),
            f.red(a[2] + a3 * self.red[0][3]),
        ]
    }

    fn for_monic(f: &Fp, m: &[u64; 4]) -> Self {
        let x4 = [f.neg(m[0]), f.neg(m[1]), f.neg(m[2]), f.neg(m[3])];
        let mut q = Self {
            red: [x4, [0; 4], [0; 4]],
        };
        q.red[1] = q.mul_t(f, &x4);
        q.red[2] = q.mul_t(f, &q.red[1]);
        q
    }
}

pub struct HyperPreK2 {
    c0: u64,
    c1: u64,
    sg: E2,
    sh: E2,
    p2: E2,
    p1: E2,
    p0: E2,
}

#[cfg(test)]
pub struct HyperPreK4Ref {
    c0: u64,
    c1: u64,
    sg: E4,
    sh: E4,
    qg: E4,
    qh: E4,
    uu: E4,
    uv: E4,
    vv: E4,
    g13: E4,
    x13: E4,
    h13: E4,
}

pub struct FastHyper {
    pub f: Fp,
    k4: QuartRing,
    frob_t: [E4; 4],
    frob2_t: [E4; 4],
    #[cfg(test)]
    tconj: [[E4; 4]; 4],
    eta: [E4; 4],
    #[cfg(test)]
    eta_lam: [E4; 4],
    omega: E4,
    delta0: u64,
    inv2: u64,
    inv_2delta0: u64,
    basis9: [[u64; 9]; 9],
    basis5: [[u64; 5]; 5],
    sqrt_fp: Vec<u32>,
}

impl FastHyper {
    pub fn new(s: &HumbertInstance) -> Self {
        let p = s.p;
        let fk = s.fk();
        let f = fk.f;
        let k4 = QuartRing { red: fk.red };
        #[cfg(test)]
        let mut eta_lam = [[0u64; 4]; 4];
        #[cfg(test)]
        for (el, (&ei, &li)) in eta_lam.iter_mut().zip(s.etas.iter().zip(&s.lams)) {
            *el = k4.mul(&f, &ei, &li);
        }

        // Quadratic subfield K2 = F_q[omega]/(omega^2 - delta0), omega = gamma - gamma^q, omega^q = -omega
        let gamma_q = fk.frob_uncounted(&s.gamma);
        let omega = fk.sub(&s.gamma, &gamma_q);
        assert!(omega != [0; 4], "omega must be nonzero in K2");
        let omega_sq = fk.mul_uncounted(&omega, &omega);
        assert!(
            FK::is_fp(&omega_sq) && omega_sq[0] != 0,
            "omega^2 must lie in F_q^*"
        );
        let delta0 = omega_sq[0];
        let inv2 = fk.inv_fp[2] as u64;
        let two_d0 = f.add(delta0, delta0);
        let inv_2delta0 = fk.inv_fp[two_d0 as usize] as u64;

        let interp8 = Interp::new(8, p);
        let interp4 = Interp::new(4, p);
        let mut basis9 = [[0u64; 9]; 9];
        for (t, row) in interp8.basis.iter().enumerate() {
            for (i, &val) in row.iter().enumerate() {
                basis9[t][i] = val;
            }
        }
        let mut basis5 = [[0u64; 5]; 5];
        for (t, row) in interp4.basis.iter().enumerate() {
            for (i, &val) in row.iter().enumerate() {
                basis5[t][i] = val;
            }
        }
        let mut sqrt_fp = vec![u32::MAX; p as usize];
        for y in 0..p {
            let sq = f.mul(y, y) as usize;
            if sqrt_fp[sq] == u32::MAX {
                sqrt_fp[sq] = y as u32;
            }
        }
        fk.add_ops(44 + interp8.build_ops + interp4.build_ops + p);
        Self {
            f,
            k4,
            frob_t: fk.frob_t,
            frob2_t: fk.frob2_t,
            #[cfg(test)]
            tconj: s.tconj,
            eta: s.etas,
            #[cfg(test)]
            eta_lam,
            omega,
            delta0,
            inv2,
            inv_2delta0,
            basis9,
            basis5,
            sqrt_fp,
        }
    }

    #[inline(always)]
    fn kmul(&self, a: &E4, b: &E4) -> E4 {
        self.k4.mul(&self.f, a, b)
    }

    #[inline(always)]
    fn kadd(&self, a: &E4, b: &E4) -> E4 {
        [
            self.f.add(a[0], b[0]),
            self.f.add(a[1], b[1]),
            self.f.add(a[2], b[2]),
            self.f.add(a[3], b[3]),
        ]
    }

    #[inline(always)]
    fn ksub(&self, a: &E4, b: &E4) -> E4 {
        [
            self.f.sub(a[0], b[0]),
            self.f.sub(a[1], b[1]),
            self.f.sub(a[2], b[2]),
            self.f.sub(a[3], b[3]),
        ]
    }

    #[inline(always)]
    fn kfrob(&self, a: &E4) -> E4 {
        let mut r = [0u64; 4];
        for (&aj, frob_j) in a.iter().zip(&self.frob_t) {
            for (ri, &fji) in r.iter_mut().zip(frob_j) {
                *ri += aj * fji;
            }
        }
        [
            self.f.red(r[0]),
            self.f.red(r[1]),
            self.f.red(r[2]),
            self.f.red(r[3]),
        ]
    }

    #[inline(always)]
    fn kfrob2(&self, a: &E4) -> E4 {
        let mut r = [0u64; 4];
        for (&aj, frob_j) in a.iter().zip(&self.frob2_t) {
            for (ri, &fji) in r.iter_mut().zip(frob_j) {
                *ri += aj * fji;
            }
        }
        [
            self.f.red(r[0]),
            self.f.red(r[1]),
            self.f.red(r[2]),
            self.f.red(r[3]),
        ]
    }

    /// Exact projection of a `Frob^2`-fixed element `u in K2` onto `{1, omega}`.
    #[inline(always)]
    fn proj_k2(&self, u: &E4, ops: &mut u64) -> E2 {
        debug_assert_eq!(self.kfrob2(u), *u);
        let uq = self.kfrob(u);
        let u0 = self.f.mul(self.f.add(u[0], uq[0]), self.inv2);
        let diff = self.ksub(u, &uq);
        let dw = self.kmul(&diff, &self.omega);
        let u1 = self.f.mul(dw[0], self.inv_2delta0);
        *ops += 16 + 28 + 2;
        [u0, u1]
    }

    #[inline(always)]
    fn f2_sub(&self, a: E2, b: E2) -> E2 {
        [self.f.sub(a[0], b[0]), self.f.sub(a[1], b[1])]
    }

    #[inline(always)]
    fn f2_mul(&self, a: E2, b: E2) -> E2 {
        // (a0 + a1 w)(b0 + b1 w) = (a0 b0 + delta0 (a1 b1)) + (a0 b1 + a1 b0) w (5 F_q muls)
        let f = &self.f;
        let a0b0 = a[0] * b[0];
        let a1b1 = f.mul(a[1], b[1]);
        let c0 = f.red(a0b0 + self.delta0 * a1b1);
        let c1 = f.red(a[0] * b[1] + a[1] * b[0]);
        [c0, c1]
    }

    #[inline(always)]
    fn f2_sqr(&self, a: E2) -> E2 {
        // (a0 + a1 w)^2 = (a0^2 + delta0 a1^2) + (2 a0 a1) w (4 F_q muls)
        let f = &self.f;
        let a0s = a[0] * a[0];
        let a1s = f.mul(a[1], a[1]);
        let c0 = f.red(a0s + self.delta0 * a1s);
        let c1 = f.red(2 * a[0] * a[1]);
        [c0, c1]
    }

    pub fn norm_pre_k2(&self, c: &[u64; 12], ops: &mut u64) -> HyperPreK2 {
        // b_0 = sum_{j=0}^3 c[2+j] alpha^j = [c[2], c[3], c[4], c[5]]
        let b0: E4 = [c[2], c[3], c[4], c[5]];
        let b0_sq = self.kmul(&b0, &b0);
        let g0 = self.kmul(&b0_sq, &self.eta[0]);
        let h0 = self.k4.mul_t(&self.f, &g0);
        let g2 = self.kfrob2(&g0);
        let h2 = self.kfrob2(&h0);
        *ops += 28 + 28 + 4 + 32;

        let sg4 = self.kadd(&g0, &g2);
        let sh4 = self.kadd(&h0, &h2);
        let g0g2 = self.kmul(&g0, &g2);
        let h0h2 = self.kmul(&h0, &h2);
        let cross = self.ksub(
            &self.ksub(&self.kmul(&self.kadd(&g0, &h0), &self.kadd(&g2, &h2)), &g0g2),
            &h0h2,
        );
        *ops += 3 * 28;

        let sg = self.proj_k2(&sg4, ops);
        let sh = self.proj_k2(&sh4, ops);
        let p2 = self.proj_k2(&g0g2, ops);
        let p1 = self.proj_k2(&cross, ops);
        let p0 = self.proj_k2(&h0h2, ops);

        HyperPreK2 {
            c0: c[0],
            c1: c[1],
            sg,
            sh,
            p2,
            p1,
            p0,
        }
    }

    pub fn norm_at_k2(&self, pr: &HyperPreK2, t: u64, ops: &mut u64) -> u64 {
        let f = &self.f;
        let p = f.p;
        let tt = t % p;
        let t2 = f.mul(tt, tt);
        let mt = f.neg(tt);
        let a = f.red(pr.c0 + pr.c1 * tt);
        let a2 = f.mul(a, a);

        let s: E2 = [
            f.red(tt * pr.sg[0] + (p - 1) * pr.sh[0]),
            f.red(tt * pr.sg[1] + (p - 1) * pr.sh[1]),
        ];
        let sig: E2 = [s[0], f.neg(s[1])];
        let p02: E2 = [
            f.red(t2 * pr.p2[0] + mt * pr.p1[0] + pr.p0[0]),
            f.red(t2 * pr.p2[1] + mt * pr.p1[1] + pr.p0[1]),
        ];
        let dd: E2 = [p02[0], f.neg(p02[1])];
        let s_sq = self.f2_sqr(s);
        let d: E2 = [
            f.red(s_sq[0] + (p - 4) * p02[0]),
            f.red(s_sq[1] + (p - 4) * p02[1]),
        ];

        let m0: E2 = [f.add(sig[0], a2), sig[1]];
        let m0sq = self.f2_sqr(m0);
        let sm0 = self.f2_mul(s, m0);
        let c4a2 = f.red(4 * a2);
        let c8a2 = f.red(8 * a2);
        let k16 = f.neg(f.red(16 * a2));
        let k32 = f.red(2 * k16);

        let a0: E2 = [
            f.red(m0sq[0] + 4 * dd[0] + c4a2 * sig[0] + (p - 2) * sm0[0] + d[0]),
            f.red(m0sq[1] + 4 * dd[1] + c4a2 * sig[1] + (p - 2) * sm0[1] + d[1]),
        ];
        let a1: E2 = [
            f.add(f.red(4 * m0[0] + (p - 4) * s[0]), c8a2),
            f.red(4 * m0[1] + (p - 4) * s[1]),
        ];

        let w0 = self.f2_sub(m0, s);
        let wsq = self.f2_sqr(w0);
        let q0: E2 = [f.red(wsq[0] + 4 * dd[0]), f.red(wsq[1] + 4 * dd[1])];
        let q1: E2 = [f.red(4 * w0[0]), f.red(4 * w0[1])];

        let sq0 = self.f2_mul(sig, q0);
        let dq1 = self.f2_mul(dd, q1);
        let sq1 = self.f2_mul(sig, q1);
        let a0sq = self.f2_sqr(a0);
        let a1sq = self.f2_sqr(a1);
        let da1sq = self.f2_mul(dd, a1sq);
        let a0a1 = self.f2_mul(a0, a1);

        let h0: E2 = [
            f.red(a0sq[0] + da1sq[0] + k16 * sq0[0] + k32 * dq1[0]),
            f.red(a0sq[1] + da1sq[1] + k16 * sq0[1] + k32 * dq1[1]),
        ];
        let h1: E2 = [
            f.red(2 * a0a1[0] + k16 * sq1[0] + k32 * q0[0]),
            f.red(2 * a0a1[1] + k16 * sq1[1] + k32 * q0[1]),
        ];
        let h0sq = self.f2_sqr(h0);
        let h1sq = self.f2_sqr(h1);
        let dh1sq = self.f2_mul(dd, h1sq);
        let n = self.f2_sub(h0sq, dh1sq);
        assert_eq!(n[1], 0, "K2 hyperplane norm must lie in F_q");
        // Exact F_q multiplication count: 7*5 (f2_mul) + 7*4 (f2_sqr) + 22 scalar products = 85 ops30
        *ops += 85;
        n[0]
    }

    #[cfg(test)]
    pub fn norm_pre_k4_ref(&self, c: &[u64; 12]) -> HyperPreK4Ref {
        let f = &self.f;
        let mut b = [[0u64; 4]; 4];
        for (i, bi) in b.iter_mut().enumerate() {
            let mut acc = [0u64; 4];
            for j in 0..4 {
                let cj = c[2 + j];
                for (acc_l, &tji_l) in acc.iter_mut().zip(&self.tconj[j][i]) {
                    *acc_l += cj * tji_l;
                }
            }
            *bi = [f.red(acc[0]), f.red(acc[1]), f.red(acc[2]), f.red(acc[3])];
        }
        let mut g = [[0u64; 4]; 4];
        let mut h = [[0u64; 4]; 4];
        for i in 0..4 {
            let bsq = self.kmul(&b[i], &b[i]);
            g[i] = self.kmul(&bsq, &self.eta[i]);
            h[i] = self.kmul(&bsq, &self.eta_lam[i]);
        }
        let u = self.ksub(&g[0], &g[2]);
        let v = self.ksub(&h[0], &h[2]);
        let uu = self.kmul(&u, &u);
        let uv = self.kmul(&u, &v);
        let vv = self.kmul(&v, &v);
        let sg = self.kadd(&g[0], &g[2]);
        let sh = self.kadd(&h[0], &h[2]);
        let qg = self.kadd(&g[1], &g[3]);
        let qh = self.kadd(&h[1], &h[3]);
        let g13 = self.kmul(&g[1], &g[3]);
        let h13 = self.kmul(&h[1], &h[3]);
        let x13 = self.ksub(
            &self.ksub(
                &self.kmul(&self.kadd(&g[1], &h[1]), &self.kadd(&g[3], &h[3])),
                &g13,
            ),
            &h13,
        );
        HyperPreK4Ref {
            c0: c[0],
            c1: c[1],
            sg,
            sh,
            qg,
            qh,
            uu,
            uv,
            vv,
            g13,
            x13,
            h13,
        }
    }

    #[cfg(test)]
    pub fn norm_at_k4_ref(&self, pr: &HyperPreK4Ref, t: u64) -> u64 {
        let f = &self.f;
        let p = f.p;
        let tt = t % p;
        let t2 = f.mul(tt, tt);
        let mt = f.neg(tt);
        let m2t = f.neg(f.red(2 * tt));
        let a = f.red(pr.c0 + pr.c1 * tt);
        let a2 = f.mul(a, a);
        let mut s = [0u64; 4];
        let mut sig = [0u64; 4];
        let mut d = [0u64; 4];
        let mut dd = [0u64; 4];
        for l in 0..4 {
            s[l] = f.red(tt * pr.sg[l] + (p - 1) * pr.sh[l]);
            sig[l] = f.red(tt * pr.qg[l] + (p - 1) * pr.qh[l]);
            d[l] = f.red(t2 * pr.uu[l] + m2t * pr.uv[l] + pr.vv[l]);
            dd[l] = f.red(t2 * pr.g13[l] + mt * pr.x13[l] + pr.h13[l]);
        }
        let mut m0 = sig;
        m0[0] = f.add(m0[0], a2);
        let m0sq = self.kmul(&m0, &m0);
        let sm0 = self.kmul(&s, &m0);
        let c4a2 = f.red(4 * a2);
        let c8a2 = f.red(8 * a2);
        let k16 = f.neg(f.red(16 * a2));
        let k32 = f.red(2 * k16);
        let mut a0 = [0u64; 4];
        let mut a1 = [0u64; 4];
        for l in 0..4 {
            a0[l] = f.red(m0sq[l] + 4 * dd[l] + c4a2 * sig[l] + (p - 2) * sm0[l] + d[l]);
            a1[l] = f.red(4 * m0[l] + (p - 4) * s[l]);
        }
        a1[0] = f.add(a1[0], c8a2);
        let w0 = self.ksub(&m0, &s);
        let wsq = self.kmul(&w0, &w0);
        let mut q0 = [0u64; 4];
        let mut q1 = [0u64; 4];
        for l in 0..4 {
            q0[l] = f.red(wsq[l] + 4 * dd[l]);
            q1[l] = f.red(4 * w0[l]);
        }
        let sq0 = self.kmul(&sig, &q0);
        let dq1 = self.kmul(&dd, &q1);
        let sq1 = self.kmul(&sig, &q1);
        let a0sq = self.kmul(&a0, &a0);
        let a1sq = self.kmul(&a1, &a1);
        let da1sq = self.kmul(&dd, &a1sq);
        let a0a1 = self.kmul(&a0, &a1);
        let mut h0 = [0u64; 4];
        let mut h1 = [0u64; 4];
        for l in 0..4 {
            h0[l] = f.red(a0sq[l] + da1sq[l] + k16 * sq0[l] + k32 * dq1[l]);
            h1[l] = f.red(2 * a0a1[l] + k16 * sq1[l] + k32 * q0[l]);
        }
        let h0sq = self.kmul(&h0, &h0);
        let h1sq = self.kmul(&h1, &h1);
        let dh1sq = self.kmul(&dd, &h1sq);
        let n = self.ksub(&h0sq, &dh1sq);
        assert!(n[1] == 0 && n[2] == 0 && n[3] == 0);
        n[0]
    }

    fn pow_x_quart(&self, q: &QuartRing, e: u64, ops: &mut u64) -> E4 {
        let mut r: E4 = [1, 0, 0, 0];
        let bits = 64 - e.leading_zeros();
        for i in (0..bits).rev() {
            r = q.mul(&self.f, &r, &r);
            *ops += 28;
            if (e >> i) & 1 == 1 {
                r = q.mul_t(&self.f, &r);
                *ops += 4;
            }
        }
        r
    }

    fn mulmod_poly6(
        &self,
        a: &[u64; 6],
        b: &[u64; 6],
        m: &[u64; 6],
        d: usize,
        ops: &mut u64,
    ) -> [u64; 6] {
        let f = &self.f;
        let mut c = [0u64; 11];
        for i in 0..d {
            for j in 0..d {
                c[i + j] += a[i] * b[j];
            }
        }
        *ops += (d * d) as u64;
        for x in &mut c[..2 * d - 1] {
            *x = f.red(*x);
        }
        for k in (d..2 * d - 1).rev() {
            let ck = c[k];
            if ck == 0 {
                continue;
            }
            c[k] = 0;
            for i in 0..d {
                c[k - d + i] = f.sub(c[k - d + i], f.mul(ck, m[i]));
            }
            *ops += d as u64;
        }
        let mut r = [0u64; 6];
        r[..d].copy_from_slice(&c[..d]);
        r
    }

    fn gcd_monic6(
        &self,
        a: &[u64; 6],
        m: &[u64; 6],
        d: usize,
        inv_fp: &[u32],
        ops: &mut u64,
    ) -> ([u64; 6], usize) {
        let f = &self.f;
        let deg_of = |x: &[u64; 6], hi: isize| -> isize {
            let mut k = hi;
            while k >= 0 && x[k as usize] == 0 {
                k -= 1;
            }
            k
        };
        let mut x = *m;
        let mut dx = d as isize;
        let mut y = *a;
        let mut dy = deg_of(&y, d as isize - 1);
        while dy >= 0 {
            let li = inv_fp[y[dy as usize] as usize] as u64;
            *ops += 1;
            while dx >= dy {
                let c = f.mul(x[dx as usize], li);
                let sh = (dx - dy) as usize;
                for j in 0..=dy as usize {
                    x[sh + j] = f.sub(x[sh + j], f.mul(c, y[j]));
                }
                *ops += 2 + dy as u64;
                dx = deg_of(&x, dx - 1);
            }
            std::mem::swap(&mut x, &mut y);
            std::mem::swap(&mut dx, &mut dy);
        }
        let dxu = dx as usize;
        let li = inv_fp[x[dxu] as usize] as u64;
        for c in x.iter_mut().take(dxu + 1) {
            *c = f.mul(*c, li);
        }
        *ops += dxu as u64 + 2;
        (x, dxu)
    }

    pub fn split_roots_monic(
        &self,
        m: &[u64; 6],
        d: usize,
        inv_fp: &[u32],
        out: &mut Vec<u64>,
        ops: &mut u64,
    ) {
        let f = &self.f;
        let p = f.p;
        match d {
            0 => {}
            1 => out.push(f.neg(m[0])),
            2 => {
                let disc = f.sub(f.mul(m[1], m[1]), f.red(4 * m[0]));
                let sq = self.sqrt_fp[disc as usize];
                assert!(sq != u32::MAX);
                let i2 = inv_fp[2] as u64;
                let nb = f.neg(m[1]);
                out.push(f.mul(f.add(nb, sq as u64), i2));
                out.push(f.mul(f.sub(nb, sq as u64), i2));
                *ops += 5;
            }
            _ => {
                let e = (p - 1) / 2;
                let bits = 64 - e.leading_zeros();
                for delta in 0..p {
                    let mut base = [0u64; 6];
                    base[0] = delta;
                    base[1] = 1;
                    let mut h = [0u64; 6];
                    h[0] = 1;
                    for i in (0..bits).rev() {
                        h = self.mulmod_poly6(&h, &h, m, d, ops);
                        if (e >> i) & 1 == 1 {
                            h = self.mulmod_poly6(&h, &base, m, d, ops);
                        }
                    }
                    h[0] = f.sub(h[0], 1);
                    if h[..d].iter().all(|&x| x == 0) {
                        continue;
                    }
                    let (g, dg) = self.gcd_monic6(&h, m, d, inv_fp, ops);
                    if dg == 0 || dg == d {
                        continue;
                    }
                    let mut r = *m;
                    let dq = d - dg;
                    let mut q = [0u64; 6];
                    for i in (0..=dq).rev() {
                        let c = r[i + dg];
                        q[i] = c;
                        if c != 0 {
                            for j in 0..=dg {
                                r[i + j] = f.sub(r[i + j], f.mul(c, g[j]));
                            }
                            *ops += dg as u64 + 1;
                        }
                    }
                    self.split_roots_monic(&g, dg, inv_fp, out, ops);
                    self.split_roots_monic(&q, dq, inv_fp, out, ops);
                    return;
                }
                panic!("split_roots_monic failed to split degree-{d} polynomial");
            }
        }
    }

    pub fn try_split_deg5(&self, res: &[u64], inv_fp: &[u32], ops: &mut u64) -> Option<Vec<u64>> {
        if res.len() != 6 || res[5] == 0 {
            return None;
        }
        let f = &self.f;
        let li = inv_fp[res[5] as usize] as u64;
        let mut m = [0u64; 6];
        for i in 0..5 {
            m[i] = f.mul(res[i], li);
        }
        m[5] = 1;
        *ops += 6;

        let mut base = [0u64; 6];
        base[1] = 1;
        let mut xp = [0u64; 6];
        xp[0] = 1;
        let p = f.p;
        let bits = 64 - p.leading_zeros();
        for i in (0..bits).rev() {
            xp = self.mulmod_poly6(&xp, &xp, &m, 5, ops);
            if (p >> i) & 1 == 1 {
                xp = self.mulmod_poly6(&xp, &base, &m, 5, ops);
            }
        }
        xp[1] = f.sub(xp[1], 1);
        if xp[..5] != [0; 5] {
            return None;
        }
        let mut out = Vec::with_capacity(5);
        self.split_roots_monic(&m, 5, inv_fp, &mut out, ops);
        out.sort_unstable();
        Some(out)
    }
}

#[derive(Clone, Debug)]
pub struct Relation {
    pub pts: Vec<usize>,
    pub inf: i64,
}

#[inline]
fn eval_row12(row: &[u64; 12], c: &[u64; 12], f: &Fp) -> u64 {
    let mut acc = 0u64;
    for i in 0..12 {
        acc += row[i] * c[i];
    }
    f.red(acc)
}

pub fn identify_point(fb: &FactorBase, c: &[u64; 12], x: u64, fk: &FK) -> Option<usize> {
    let j = fb.xidx[x as usize];
    if j == usize::MAX {
        return None;
    }
    fk.add_ops(24);
    let zp = eval_row12(&fb.rows[2 * j], c, &fk.f) == 0;
    let zm = eval_row12(&fb.rows[2 * j + 1], c, &fk.f) == 0;
    match (zp, zm) {
        (true, false) => Some(2 * j),
        (false, true) => Some(2 * j + 1),
        _ => None,
    }
}

pub fn hyperplane_candidate(
    s: &HumbertInstance,
    fb: &FactorBase,
    fh: &FastHyper,
    rng: &mut Rng,
) -> Option<Relation> {
    let fk = s.fk();
    let f = &fh.f;
    let inv_fp = &fk.inv_fp;
    let mut ops = 0u64;

    let mut chosen = [0usize; 4];
    let mut nch = 0;
    while nch < 4 {
        let j = fb.pick[rng.below(fb.pick.len() as u64) as usize];
        if chosen[..nch].iter().any(|&c| c / 2 == j) {
            continue;
        }
        chosen[nch] = 2 * j + (rng.next_u64() & 1) as usize;
        nch += 1;
    }

    let hyp_cols = [0usize, 2, 3, 4, 5];
    let mut m = [[0u64; 5]; 4];
    for (ri, &i) in chosen.iter().enumerate() {
        for (ti, &col) in hyp_cols.iter().enumerate() {
            m[ri][ti] = fb.rows[i][col];
        }
    }
    let mut piv = [0usize; 5];
    let mut npiv = 0;
    let mut r = 0;
    for col in 0..5 {
        let Some(pr) = (r..4).find(|&i| m[i][col] != 0) else {
            continue;
        };
        m.swap(r, pr);
        let inv = inv_fp[m[r][col] as usize] as u64;
        for mrj in &mut m[r] {
            *mrj = f.mul(*mrj, inv);
        }
        ops += 6;
        let piv_row = m[r];
        for (i, row_i) in m.iter_mut().enumerate() {
            if i != r && row_i[col] != 0 {
                let fc = row_i[col];
                for (mij, &prj) in row_i.iter_mut().zip(&piv_row) {
                    *mij = f.sub(*mij, f.mul(fc, prj));
                }
                ops += 5;
            }
        }
        piv[npiv] = col;
        npiv += 1;
        r += 1;
        if r == 4 {
            break;
        }
    }
    if npiv != 4 {
        fk.add_ops(ops);
        return None;
    }
    let free = (0..5).find(|c| !piv[..npiv].contains(c)).unwrap();
    let mut ker = [0u64; 5];
    ker[free] = 1;
    for ri in 0..npiv {
        ker[piv[ri]] = f.neg(m[ri][free]);
    }
    let mut c = [0u64; 12];
    for (t, &col) in hyp_cols.iter().enumerate() {
        c[col] = ker[t];
    }
    if c[0] == 0 {
        fk.add_ops(ops);
        let mut pts = Vec::with_capacity(8);
        for &i in &chosen {
            pts.push(i & !1);
            pts.push(i | 1);
        }
        return Some(Relation { pts, inf: -1 });
    }

    let mut known = [0u64; 5];
    known[0] = 1;
    let mut xs = [0u64; 4];
    for (dk, &i) in chosen.iter().enumerate() {
        xs[dk] = fb.xs[i / 2];
        let nx = f.neg(xs[dk]);
        for j in (0..=dk + 1).rev() {
            let hi = if j > 0 { known[j - 1] } else { 0 };
            let lo = if j <= dk { f.mul(known[j], nx) } else { 0 };
            known[j] = f.add(hi, lo);
        }
        ops += dk as u64 + 1;
    }

    let ev5 = |poly5: &[u64; 5], t: u64| -> u64 {
        let mut acc = 0u64;
        for &cc in poly5.iter().rev() {
            acc = f.red(acc * t + cc);
        }
        acc
    };

    let pr = fh.norm_pre_k2(&c, &mut ops);
    let fast_nodes = xs.iter().all(|&x| x > 5);
    let res: [u64; 5] = if fast_nodes {
        let mut rv = [0u64; 5];
        for t in 0..5u64 {
            let nt = fh.norm_at_k2(&pr, t, &mut ops);
            let kinv = inv_fp[ev5(&known, t) as usize] as u64;
            rv[t as usize] = f.mul(nt, kinv);
        }
        ops += 30;
        let mut rpoly = [0u64; 5];
        for (i, rpi) in rpoly.iter_mut().enumerate() {
            let mut acc = 0u64;
            for (&rvt, b5t) in rv.iter().zip(&fh.basis5) {
                acc += rvt * b5t[i];
            }
            *rpi = f.red(acc);
        }
        ops += 25;
        if rpoly[4] == 0 {
            fk.add_ops(ops);
            return None;
        }
        rpoly
    } else {
        let mut vals = [0u64; 9];
        for (t, vt) in vals.iter_mut().enumerate() {
            *vt = fh.norm_at_k2(&pr, t as u64, &mut ops);
        }
        let mut n = [0u64; 9];
        for (i, ni) in n.iter_mut().enumerate() {
            let mut acc = 0u64;
            for (&vt, b9t) in vals.iter().zip(&fh.basis9) {
                acc += vt * b9t[i];
            }
            *ni = f.red(acc);
        }
        ops += 81;
        if n[8] == 0 {
            fk.add_ops(ops);
            return None;
        }
        let mut rem = n;
        let mut rpoly = [0u64; 5];
        for i in (0..5).rev() {
            let cq = rem[i + 4];
            rpoly[i] = cq;
            if cq != 0 {
                for j in 0..=4 {
                    rem[i + j] = f.sub(rem[i + j], f.mul(cq, known[j]));
                }
                ops += 5;
            }
        }
        assert!(rem[..4].iter().all(|&x| x == 0));
        rpoly
    };

    let li = inv_fp[res[4] as usize] as u64;
    let mon = [
        f.mul(res[0], li),
        f.mul(res[1], li),
        f.mul(res[2], li),
        f.mul(res[3], li),
    ];
    let qr = QuartRing::for_monic(f, &mon);
    ops += 13;
    let mut xp = fh.pow_x_quart(&qr, f.p, &mut ops);
    xp[1] = f.sub(xp[1], 1);
    if xp != [0; 4] {
        fk.add_ops(ops);
        return None;
    }

    // Verify exact divisibility at t = 5 on 100% of split candidates
    if fast_nodes {
        let n5 = fh.norm_at_k2(&pr, 5, &mut ops);
        ops += 11;
        assert_eq!(f.mul(ev5(&res, 5), ev5(&known, 5)), n5);
    }

    let m6 = [mon[0], mon[1], mon[2], mon[3], 1, 0];
    let mut roots = Vec::with_capacity(4);
    fh.split_roots_monic(&m6, 4, inv_fp, &mut roots, &mut ops);
    roots.sort_unstable();
    fk.add_ops(ops);

    if roots.len() != 4 || xs.iter().any(|x| roots.contains(x)) {
        return None;
    }
    let mut pts = chosen.to_vec();
    for x in roots {
        pts.push(identify_point(fb, &c, x, fk)?);
    }
    Some(Relation { pts, inf: -1 })
}

fn kernel_fp_12(rows_in: &[Vec<u64>], fk: &FK) -> Option<[u64; 12]> {
    let f = &fk.f;
    let inv_fp = &fk.inv_fp;
    let mut m = rows_in.to_vec();
    let mut piv = Vec::with_capacity(12);
    let mut r = 0;
    let mut ops = 0u64;
    for col in 0..12 {
        let Some(pr) = (r..m.len()).find(|&i| m[i][col] != 0) else {
            continue;
        };
        m.swap(r, pr);
        let inv = inv_fp[m[r][col] as usize] as u64;
        for mrj in &mut m[r][col..12] {
            *mrj = f.mul(*mrj, inv);
        }
        ops += (13 - col) as u64;
        let piv_slice: Vec<u64> = m[r][col..12].to_vec();
        for (i, row_i) in m.iter_mut().enumerate() {
            if i != r && row_i[col] != 0 {
                let fc = row_i[col];
                for (mij, &prj) in row_i[col..12].iter_mut().zip(&piv_slice) {
                    *mij = f.sub(*mij, f.mul(fc, prj));
                }
                ops += (12 - col) as u64;
            }
        }
        piv.push(col);
        r += 1;
        if r == m.len() {
            break;
        }
    }
    fk.add_ops(ops);
    let free: Vec<usize> = (0..12).filter(|c| !piv.contains(c)).collect();
    if free.len() != 1 {
        return None;
    }
    let fcol = free[0];
    let mut out = [0u64; 12];
    out[fcol] = 1;
    for (ri, &pc) in piv.iter().enumerate() {
        out[pc] = f.neg(m[ri][fcol]);
    }
    Some(out)
}

pub fn quadric_candidate(
    s: &HumbertInstance,
    fb: &FactorBase,
    qn: &QuadricNodes,
    fh: &FastHyper,
    rng: &mut Rng,
) -> Option<Relation> {
    let fk = s.fk();
    let p = s.p;
    let mut chosen = Vec::with_capacity(11);
    while chosen.len() < 11 {
        let j = fb.pick[rng.below(fb.pick.len() as u64) as usize];
        if chosen.iter().any(|&c| c / 2 == j) {
            continue;
        }
        chosen.push(2 * j + (rng.next_u64() & 1) as usize);
    }
    let rows: Vec<Vec<u64>> = chosen.iter().map(|&i| fb.rows[i].to_vec()).collect();
    let c = kernel_fp_12(&rows, fk)?;

    let mut known = vec![1u64];
    for &i in &chosen {
        fk.add_ops(known.len() as u64 + 1);
        known = poly::mul(&known, &[(p - fb.xs[i / 2]) % p, 1], p);
    }
    let (res, deferred_t6) = qn.quadric_residual_deg5(s, &c, &known)?;
    let mut split_ops = 0u64;
    let roots = fh.try_split_deg5(&res, &fk.inv_fp, &mut split_ops)?;
    fk.add_ops(split_ops);

    if let Some((pr, kn6)) = deferred_t6 {
        let n6 = qn.quadric_norm_at_pre(s, &pr, 6);
        fk.add_ops(7);
        let r6 = poly::eval(&res, 6, p);
        assert_eq!(fk.f.mul(r6, kn6), n6);
    }

    if roots.len() != 5 || chosen.iter().any(|&i| roots.contains(&fb.xs[i / 2])) {
        return None;
    }
    let mut pts = chosen;
    for x in roots {
        pts.push(identify_point(fb, &c, x, fk)?);
    }
    Some(Relation { pts, inf: -2 })
}

// ---- Transfer T(P), Pushforward Check pi_{0*}(T(P)) = [8]P, and Quadric Descent ----

pub fn transfer_places(s: &HumbertInstance, pt_xy: (E4, E4)) -> Vec<Vec<GPt>> {
    let l = &s.l;
    let fk = s.fk();
    let ei = fk.inv(&s.eta);
    let xp = fk.mul(&pt_xy.0, &ei);
    let yp = fk.mul(&pt_xy.1, &ei);
    let mut rho = [l.zero(); 4];
    for (rho_i, (&ei_4, &li_4)) in rho.iter_mut().zip(s.etas.iter().zip(&s.lams)) {
        let z = fk.mul(&ei_4, &fk.sub(&xp, &li_4));
        *rho_i = l.sqrt(&l.emb(&z)).unwrap();
    }
    let target = l.emb(&fk.mul(&s.mu, &yp));
    let mut b = Vec::with_capacity(8);
    for e in 0..8u32 {
        let w0 = if e & 1 != 0 { l.neg(&rho[0]) } else { rho[0] };
        let w1 = if e & 2 != 0 { l.neg(&rho[1]) } else { rho[1] };
        let w3 = if e & 4 != 0 { l.neg(&rho[3]) } else { rho[3] };
        let w01 = l.mul(&w0, &w1);
        let w2 = if l.mul(&w01, &rho[2]) == target {
            rho[2]
        } else {
            assert_eq!(l.mul(&w01, &l.neg(&rho[2])), target);
            l.neg(&rho[2])
        };
        let q = GPt {
            x: l.emb(&xp),
            w: [w0, w1, w2, w3],
        };
        debug_assert!(s.on_c(&q));
        b.push(q);
    }

    let same = |a: &GPt, b: &GPt| a.x == b.x && a.w == b.w;
    let mut places: Vec<Vec<GPt>> = Vec::new();
    for q in &b {
        if places.iter().any(|z| z.iter().any(|y| same(y, q))) {
            continue;
        }
        let mut orb = vec![*q];
        let mut cur = s.phi(q);
        while !same(&cur, q) {
            orb.push(cur);
            cur = s.phi(&cur);
            assert!(orb.len() <= 16, "Frobenius orbit exceeded degree 16");
        }
        places.push(orb);
    }
    places
}

pub fn pushforward_check_8p(s: &HumbertInstance, places: &[Vec<GPt>], pt_xy: (E4, E4)) -> bool {
    let l = &s.l;
    let fk = s.fk();
    let ce = Curve8 {
        f: l,
        a2: l.emb(&s.a2),
        a4: l.emb(&s.a4),
        a6: l.emb(&s.a6),
    };
    let mu_inv = l.emb(&fk.inv(&s.mu));
    let eta = l.emb(&s.eta);
    let mut acc: Pt8 = None;
    let mut npts = 0usize;
    for z in places {
        for q in z {
            let y = l.mul(&l.mul(&l.mul(&q.w[0], &q.w[1]), &q.w[2]), &mu_inv);
            let pt = Some((l.mul(&eta, &q.x), l.mul(&eta, &y)));
            if !ce.on_curve(&pt) {
                return false;
            }
            acc = ce.add(&acc, &pt);
            npts += 1;
        }
    }
    if npts != 32 {
        return false;
    }
    let p8 = ce.mul(&Some((l.emb(&pt_xy.0), l.emb(&pt_xy.1))), 8);
    acc == p8
}

#[allow(clippy::too_many_arguments)]
pub fn descend_place_bounded(
    s: &HumbertInstance,
    fb: &FactorBase,
    qn: &QuadricNodes,
    fh: &FastHyper,
    z: &[GPt],
    has_log: &dyn Fn(usize) -> bool,
    rng: &mut Rng,
    max_trials: u64,
    cands_used: &mut u64,
) -> Option<Vec<usize>> {
    let fk = s.fk();
    let l = &s.l;
    let p = s.p;
    let ell = z.len();
    if ell > 10 {
        return None;
    }
    let g = s.basis12(&z[0]);
    let mut zrows: Vec<Vec<u64>> = (0..8)
        .map(|t| (0..12).map(|c| FL::coords(&g[c])[t]).collect())
        .collect();
    zrows.retain(|r| r.iter().any(|&v| v != 0));

    let mut mz: Vec<EL> = vec![l.one()];
    for q in z {
        let mut nm = vec![l.zero(); mz.len() + 1];
        for (i, c) in mz.iter().enumerate() {
            nm[i + 1] = l.add(&nm[i + 1], c);
            nm[i] = l.sub(&nm[i], &l.mul(c, &q.x));
        }
        mz = nm;
    }
    let mz_fp: Vec<u64> = mz
        .iter()
        .map(|c| {
            assert!(FL::in_fp(c));
            c.0[0]
        })
        .collect();

    let need_choose = 11 - ell;
    for _trial in 0..max_trials {
        *cands_used += 1;
        let mut chosen = Vec::with_capacity(need_choose);
        while chosen.len() < need_choose {
            let j = fb.pick[rng.below(fb.pick.len() as u64) as usize];
            if chosen.iter().any(|&c| c / 2 == j) {
                continue;
            }
            chosen.push(2 * j + (rng.next_u64() & 1) as usize);
        }
        let mut rows = zrows.clone();
        for &i in &chosen {
            rows.push(fb.rows[i].to_vec());
        }
        let Some(c) = kernel_fp_12(&rows, fk) else {
            continue;
        };
        let mut known = mz_fp.clone();
        for &i in &chosen {
            fk.add_ops(known.len() as u64 + 1);
            known = poly::mul(&known, &[(p - fb.xs[i / 2]) % p, 1], p);
        }
        let Some((res, deferred_t6)) = qn.quadric_residual_deg5(s, &c, &known) else {
            continue;
        };
        let mut split_ops = 0u64;
        let Some(roots) = fh.try_split_deg5(&res, &fk.inv_fp, &mut split_ops) else {
            fk.add_ops(split_ops);
            continue;
        };
        fk.add_ops(split_ops);
        if roots.len() != 5 || chosen.iter().any(|&i| roots.contains(&fb.xs[i / 2])) {
            continue;
        }
        // Check roots all lie in B U L_known BEFORE paying t=6 check
        if !roots.iter().all(|&x| {
            let j = fb.xidx[x as usize];
            j != usize::MAX && has_log(2 * j)
        }) {
            continue;
        }
        if let Some((pr, kn6)) = deferred_t6 {
            let n6 = qn.quadric_norm_at_pre(s, &pr, 6);
            fk.add_ops(7);
            let r6 = poly::eval(&res, 6, p);
            assert_eq!(fk.f.mul(r6, kn6), n6);
        }
        let mut pts = chosen;
        let mut ok = true;
        for x in roots {
            match identify_point(fb, &c, x, fk) {
                Some(i) if has_log(i) => pts.push(i),
                _ => {
                    ok = false;
                    break;
                }
            }
        }
        if ok {
            assert_eq!(pts.len(), 16 - ell);
            return Some(pts);
        }
    }
    None
}

// ---- Cold Blind IC Solver Modes (1LP-2Core, 2LP-GTTD) ----

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IcMode {
    Gttd1Lp2Core,
    Gttd2Lp,
}

#[derive(Clone, Debug)]
pub struct IcSolveMetrics {
    pub x_recovered: u64,
    pub verified: bool,
    pub fb_b: usize,
    pub lp_pool_l: usize,
    pub nx_total: usize,
    pub pure_ic_folded_ratio: f64,
    pub pure_ic_unfolded_ratio: f64,
    pub candidates_hyp: u64,
    pub candidates_quad: u64,
    pub candidates_descent: u64,
    pub full_0lp_relations: u64,
    pub one_lp_collisions: u64,
    pub balanced_2lp_cycles: u64,
    pub closed_2lp_cycles: u64,
    pub odd_2lp_cycles: u64,
    pub lp_vertices_seen: usize,
    pub lp_leaves_pruned: usize,
    pub lp_known_for_descent: usize,
    pub la_cols: usize,
    pub la_rows: usize,
    pub la_mulmods: u64,
    pub ops30: u64,
    pub wall_ns: u64,
    pub iota_invariants_ok: bool,
    pub pushforward_8p_ok: bool,
}

pub fn solve_humbert_ic_cold(
    s: &HumbertInstance,
    gen: &Pt4,
    target_q: &Pt4,
    mode: IcMode,
    gttd_coeff: f64,
    fb_subset_seed: u64,
    walk_seed: u64,
) -> IcSolveMetrics {
    let t0 = Instant::now();
    s.fk().reset_ops(0);
    let mut rng = Rng(walk_seed);
    let r = s.r;

    let fb = FactorBase::build(s, gttd_coeff, fb_subset_seed);
    let fh = FastHyper::new(s);
    let qn = QuadricNodes::new(s);

    let nx = fb.xs.len();
    let fb_b = fb.pick.len();
    let lp_pool_l = nx.saturating_sub(fb_b);
    let sqrtr = (r as f64).sqrt();
    let pure_ic_folded_ratio = (fb_b + lp_pool_l) as f64 / sqrtr;
    let pure_ic_unfolded_ratio = (2 * (fb_b + lp_pool_l)) as f64 / sqrtr;

    let mut small_col: Vec<Option<usize>> = vec![None; nx];
    for (k, &j) in fb.pick.iter().enumerate() {
        if k > 0 {
            small_col[j] = Some(k - 1);
        }
    }
    let pinned = fb.pick[0];
    let ncols = fb_b + 1;
    let c_col = fb_b - 1;
    let inf_col = fb_b;
    let big_c = nx;
    let big_inf = nx + 1;

    let to_big = |rel: &Relation| -> Vec<(usize, u64)> {
        let mut row = Vec::with_capacity(rel.pts.len() + 2);
        for &i in &rel.pts {
            let j = i / 2;
            if i.is_multiple_of(2) {
                row.push((j, 1));
            } else {
                row.push((j, r - 1));
                row.push((big_c, 1));
            }
        }
        let inf = if rel.inf >= 0 {
            (rel.inf as u64) % r
        } else {
            negr(((-rel.inf) as u64) % r, r)
        };
        row.push((big_inf, inf));
        merge_row(row, r)
    };

    let compact = |big: &[(usize, u64)]| -> Vec<(usize, u64)> {
        let mut row = Vec::with_capacity(big.len());
        for &(k, v) in big {
            if k == big_c {
                row.push((c_col, v));
            } else if k == big_inf {
                row.push((inf_col, v));
            } else if k == pinned {
                // Y_pinned == 0
            } else {
                row.push((small_col[k].expect("uneliminated large prime in full row"), v));
            }
        }
        merge_row(row, r)
    };

    let mut rows: Vec<Vec<(usize, u64)>> = Vec::new();
    let mut seen: HashSet<Vec<(usize, u64)>> = HashSet::new();
    let mut window: Vec<bool> = Vec::with_capacity(200);
    let mut use_quadrics = false;

    let mut one_lp = OneLp2Core::new(r);
    let mut two_lp = SignedGainGraph2Lp::new(r);
    let mut graph_ops = 0u64;

    let mut candidates_hyp = 0u64;
    let mut candidates_quad = 0u64;
    let mut full_0lp_relations = 0u64;

    let mut target_rows = ncols + 8;
    let mut la_mulmods = 0u64;
    let mut la_round = 0u64;
    let max_total_candidates = 12_000_000u64;

    let kernel_vec = loop {
        while rows.len() < target_rows {
            assert!(
                candidates_hyp + candidates_quad < max_total_candidates,
                "relation search exceeded safety cap"
            );
            let rel = if use_quadrics {
                candidates_quad += 1;
                quadric_candidate(s, &fb, &qn, &fh, &mut rng)
            } else {
                candidates_hyp += 1;
                hyperplane_candidate(s, &fb, &fh, &mut rng)
            };
            let Some(rel) = rel else {
                continue;
            };
            let big = to_big(&rel);
            let fresh = seen.insert(big.clone());
            if !use_quadrics {
                window.push(fresh);
                if window.len() >= 200 {
                    let dup = window.iter().filter(|f| !**f).count();
                    if dup * 2 > window.len() {
                        use_quadrics = true;
                    }
                    window.clear();
                }
            }
            if !fresh {
                continue;
            }

            let mut lps: Vec<(usize, u64)> = Vec::new();
            let mut fb_part: Vec<(usize, u64)> = Vec::new();
            for &(k, v) in &big {
                if k < nx && !fb.is_small[k] {
                    lps.push((k, v));
                } else {
                    fb_part.push((k, v));
                }
            }

            let full_big_opt: Option<Vec<(usize, u64)>> = match (mode, lps.len()) {
                (_, 0) => {
                    full_0lp_relations += 1;
                    Some(big)
                }
                (IcMode::Gttd1Lp2Core, 1) => {
                    let (k, coef) = lps[0];
                    one_lp.insert_or_collide(k, coef, &big, &mut graph_ops)
                }
                (IcMode::Gttd1Lp2Core, _) => None,
                (IcMode::Gttd2Lp, 1) => {
                    let (k, coef) = lps[0];
                    let s1 = if coef == 1 {
                        1i8
                    } else {
                        assert_eq!(coef, r - 1);
                        -1i8
                    };
                    two_lp.add_1lp(k, s1, &fb_part, &mut graph_ops)
                }
                (IcMode::Gttd2Lp, 2) => {
                    let (k1, c1) = lps[0];
                    let (k2, c2) = lps[1];
                    let s1 = if c1 == 1 {
                        1i8
                    } else {
                        assert_eq!(c1, r - 1);
                        -1i8
                    };
                    let s2 = if c2 == 1 {
                        1i8
                    } else {
                        assert_eq!(c2, r - 1);
                        -1i8
                    };
                    two_lp.add_2lp((k1, s1), (k2, s2), &fb_part, &mut graph_ops)
                }
                (IcMode::Gttd2Lp, _) => None,
            };

            if let Some(full_big) = full_big_opt {
                let comp = compact(&full_big);
                if !comp.is_empty() {
                    rows.push(comp);
                }
            }
        }

        la_round += 1;
        let la = solve_kernel_mod_r(&rows, ncols, inf_col, r, walk_seed ^ la_round);
        la_mulmods += la.mulmods;
        if la.kernel_dim == 1 {
            if let Some(xv) = la.x {
                break xv;
            }
        }
        let bump = if la.mulmods == 0 {
            (2 * (la.kernel_dim - 1)).max(6)
        } else {
            (ncols / 16).max(6)
        };
        target_rows += bump;
    };

    let mut yv: Vec<Option<u64>> = vec![None; nx];
    for j in 0..nx {
        if j == pinned {
            yv[j] = Some(0);
        } else if let Some(c) = small_col[j] {
            yv[j] = Some(kernel_vec[c]);
        }
    }
    let eval_big = |k: usize, arr: &[Option<u64>]| -> u64 {
        if k == big_c {
            kernel_vec[c_col]
        } else if k == big_inf {
            kernel_vec[inf_col]
        } else {
            arr[k].unwrap()
        }
    };
    match mode {
        IcMode::Gttd1Lp2Core => one_lp.backsub_known(&mut yv, &eval_big, &mut graph_ops),
        IcMode::Gttd2Lp => two_lp.backsub_known(&mut yv, &eval_big, &mut graph_ops),
    }

    let lp_known_for_descent = (0..nx)
        .filter(|&j| !fb.is_small[j] && yv[j].is_some())
        .count();

    let point_log = |i: usize| -> u64 {
        let y = yv[i / 2].expect("point outside known log set");
        if i.is_multiple_of(2) {
            y
        } else {
            subr(kernel_vec[c_col], y, r)
        }
    };
    let has_log = |i: usize| -> bool { yv[i / 2].is_some() };
    let x_inf = kernel_vec[inf_col];
    let c_val = addr(point_log(2 * pinned), point_log(2 * pinned + 1), r);
    let mut iota_pairs_ok = true;
    for j in (0..nx).filter(|&j| has_log(2 * j)) {
        if addr(point_log(2 * j), point_log(2 * j + 1), r) != c_val {
            iota_pairs_ok = false;
        }
    }
    let iota_invariants_ok = iota_pairs_ok && x_inf == mulr(4, c_val, r);

    let ce = s.curve4();
    let mut candidates_descent = 0u64;
    let mut pushforward_8p_ok = true;
    let mut endpoint_logs = [0u64; 2];

    for (bi, base) in [gen, target_q].iter().enumerate() {
        let mut m_try = 1u64;
        let mut solved_base: Option<u64> = None;
        while m_try <= 128 {
            if gcd_u64(m_try, r) != 1 {
                m_try += 1;
                continue;
            }
            let mp = ce.mul(base, m_try as u128).unwrap();
            let places = transfer_places(s, mp);
            if m_try < 64 && places.iter().any(|z| z.len() > 4) {
                m_try += 1;
                continue;
            }
            if bi == 0 || m_try <= 4 {
                pushforward_8p_ok &= pushforward_check_8p(s, &places, mp);
            }
            let mut lg = negr(mulr(4, x_inf, r), r);
            let mut all_places_ok = true;
            for z in &places {
                if let Some(pts) = descend_place_bounded(
                    s,
                    &fb,
                    &qn,
                    &fh,
                    z,
                    &has_log,
                    &mut rng,
                    180_000,
                    &mut candidates_descent,
                ) {
                    let mut lz = mulr(2, x_inf, r);
                    for &pt_idx in &pts {
                        lz = subr(lz, point_log(pt_idx), r);
                    }
                    lg = addr(lg, lz, r);
                } else {
                    all_places_ok = false;
                    break;
                }
            }
            if all_places_ok {
                graph_ops += 31;
                solved_base = Some(mulr(lg, invr(m_try % r, r), r));
                break;
            }
            m_try += 1;
        }
        endpoint_logs[bi] =
            solved_base.expect("individual-log descent exhausted multiplier budget");
    }

    graph_ops += 31;
    let x_recovered = if endpoint_logs[0] != 0 {
        mulr(endpoint_logs[1], invr(endpoint_logs[0], r), r)
    } else {
        0
    };
    let ops30 = s.fk().get_ops() + graph_ops + la_mulmods;
    let verified = ce.mul(gen, x_recovered as u128) == *target_q;
    let wall_ns = t0.elapsed().as_nanos() as u64;

    let (
        one_lp_collisions,
        balanced_2lp_cycles,
        closed_2lp_cycles,
        odd_2lp_cycles,
        lp_vertices_seen,
        lp_leaves_pruned,
    ) = match mode {
        IcMode::Gttd1Lp2Core => (
            one_lp.collisions,
            0,
            0,
            0,
            one_lp.vertices_seen(),
            one_lp.leaves_pruned(),
        ),
        IcMode::Gttd2Lp => (
            two_lp.closed_1lp_anchors,
            two_lp.balanced_cycles,
            two_lp.closed_2lp_cycles,
            two_lp.odd_cycles,
            two_lp.vertices_seen(),
            two_lp.leaves_pruned(),
        ),
    };

    IcSolveMetrics {
        x_recovered,
        verified,
        fb_b,
        lp_pool_l,
        nx_total: nx,
        pure_ic_folded_ratio,
        pure_ic_unfolded_ratio,
        candidates_hyp,
        candidates_quad,
        candidates_descent,
        full_0lp_relations,
        one_lp_collisions,
        balanced_2lp_cycles,
        closed_2lp_cycles,
        odd_2lp_cycles,
        lp_vertices_seen,
        lp_leaves_pruned,
        lp_known_for_descent,
        la_cols: ncols,
        la_rows: rows.len(),
        la_mulmods,
        ops30,
        wall_ns,
        iota_invariants_ok,
        pushforward_8p_ok,
    }
}

// ---- Panel 1 Exact Zeta / L-Polynomial & Pushforward Verification ----

pub fn count_c_points(s: &HumbertInstance, kmax: usize, rng: &mut Rng) -> Vec<u64> {
    let fk = s.fk();
    let p = s.p;
    let chi = s.chi_eta;
    let ne = fk.norm(&s.eta);
    let mcoef = [fk.m[0], fk.m[1], fk.m[2], fk.m[3], 1];
    let mut out = Vec::with_capacity(kmax);

    for kk in 1..=kmax {
        let mut inf = 0u64;
        for e in 0..8u32 {
            let eps = [
                1i32,
                if e & 1 != 0 { -1 } else { 1 },
                if e & 2 != 0 { -1 } else { 1 },
                if e & 4 != 0 { -1 } else { 1 },
            ];
            let mut f = eps;
            for _ in 0..kk {
                f = [chi * f[3], f[0], f[1], f[2]];
            }
            if f == eps || f.iter().zip(eps.iter()).all(|(a, b)| *a == -*b) {
                inf += 1;
            }
        }

        let mut aff = 0u64;
        match kk {
            1 => {
                for idx in 0..p {
                    let nm = poly::eval(&mcoef, idx, p);
                    aff += (1 + legendre(mulm(ne, nm, p), p)) as u64;
                }
            }
            3 | 5 => {
                let gfk = loop {
                    let mut m: Vec<u64> = (0..kk).map(|_| rng.below(p)).collect();
                    m.push(1);
                    if poly::is_irreducible_prime_deg(&m, kk, p) {
                        break StackGfk::new(p, kk, &m);
                    }
                };
                let nek = powm(ne, kk as u128, p);
                let total = (p as u128).pow(kk as u32) as u64;
                for idx in 0..total {
                    let mut x = [0u64; 5];
                    let mut v = idx;
                    for c in x.iter_mut().take(kk) {
                        *c = v % p;
                        v /= p;
                    }
                    let mut acc = [0u64; 5];
                    for &co in mcoef.iter().rev() {
                        acc = gfk.mul(&acc, &x);
                        acc[0] = addm(acc[0], co, p);
                    }
                    let nm = gfk.norm(&acc);
                    aff += (1 + legendre(mulm(nek, nm, p), p)) as u64;
                }
            }
            2 => {
                for a in 0..p {
                    for b in 0..p {
                        let x = fk.add(&[a, 0, 0, 0], &fk.scal(b, &s.gamma));
                        let c0 = fk.chi(&fk.mul_uncounted(&s.etas[0], &fk.sub(&x, &s.lams[0])));
                        let c1 = fk.chi(&fk.mul_uncounted(&s.etas[1], &fk.sub(&x, &s.lams[1])));
                        aff += ((1 + c0) * (1 + c1)) as u64;
                    }
                }
            }
            4 => {
                for idx in 0..p.pow(4) {
                    let x = [
                        idx % p,
                        (idx / p) % p,
                        (idx / p / p) % p,
                        idx / p / p / p,
                    ];
                    let mut prod = 1u64;
                    for i in 0..4 {
                        let c = fk.chi(&fk.mul_uncounted(&s.etas[i], &fk.sub(&x, &s.lams[i])));
                        prod *= (1 + c) as u64;
                        if prod == 0 {
                            break;
                        }
                    }
                    aff += prod;
                }
            }
            _ => unreachable!(),
        }
        out.push(aff + inf);
    }
    out
}

pub fn lpoly_from_counts(p: u64, counts: &[u64], g: usize) -> Vec<i128> {
    let p = p as i128;
    let s: Vec<i128> = (1..=g)
        .map(|k| p.pow(k as u32) + 1 - counts[k - 1] as i128)
        .collect();
    let mut a = vec![0i128; 2 * g + 1];
    a[0] = 1;
    for j in 1..=g {
        let mut acc = 0i128;
        for i in 1..=j {
            acc += s[i - 1] * a[j - i];
        }
        assert_eq!(acc % j as i128, 0);
        a[j] = -acc / j as i128;
    }
    for j in 0..g {
        a[2 * g - j] = p.pow((g - j) as u32) * a[j];
    }
    a
}

fn poly_mul_i128(a: &[i128], b: &[i128]) -> Vec<i128> {
    let mut c = vec![0i128; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            c[i + j] += x * y;
        }
    }
    c
}

#[derive(Clone, Debug)]
pub struct Panel1Record {
    pub q: u64,
    pub e_order: u128,
    pub d_order: u64,
    pub r: u64,
    pub lpoly_checked: bool,
    pub lpoly_exact_match: bool,
    pub wrong_twist_rejected: bool,
    pub jac_order_match: bool,
    pub pushforward_8p_ok: bool,
}

pub fn run_panel1_check(q: u64, full_lpoly: bool, seed: u64) -> Panel1Record {
    let mut rng = Rng(seed ^ q.wrapping_mul(0x517C_C1B7));
    let s = HumbertInstance::sample(q, 1, false, &mut rng);
    let ce = s.curve4();
    let cof = s.e_order / s.r as u128;
    let gen = loop {
        let pt = ce.mul(&ce.random_point(&s.sq4, &mut rng), cof);
        if pt.is_some() {
            break pt;
        }
    };
    let places = transfer_places(&s, gen.unwrap());
    let pushforward_8p_ok = pushforward_check_8p(&s, &places, gen.unwrap());

    let (lpoly_exact_match, wrong_twist_rejected, jac_order_match) = if full_lpoly {
        let counts = count_c_points(&s, 5, &mut rng);
        let lc = lpoly_from_counts(q, &counts, 5);
        let pi = q as i128;
        let a_e = pi.pow(4) + 1 - s.e_order as i128;
        let a_d = pi + 1 - s.d_order as i128;
        let mut le4 = vec![0i128; 9];
        le4[0] = 1;
        le4[4] = -a_e;
        le4[8] = pi.pow(4);
        let ld = vec![1, -a_d, pi];
        let pred = poly_mul_i128(&le4, &ld);
        let mut le4_tw = le4.clone();
        le4_tw[4] = a_e;
        let pred_tw = poly_mul_i128(&le4_tw, &ld);
        let jac_c: i128 = lc.iter().sum();
        let jac_pred = s.e_order as i128 * s.d_order as i128;
        (pred == lc, pred_tw != lc || a_e == 0, jac_c == jac_pred)
    } else {
        (true, true, true)
    };

    Panel1Record {
        q,
        e_order: s.e_order,
        d_order: s.d_order,
        r: s.r,
        lpoly_checked: full_lpoly,
        lpoly_exact_match,
        wrong_twist_rejected,
        jac_order_match,
        pushforward_8p_ok,
    }
}
