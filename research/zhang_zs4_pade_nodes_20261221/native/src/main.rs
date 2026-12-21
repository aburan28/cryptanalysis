#![forbid(unsafe_code)]

//! ZS4-PADE-NODE-DEGREE (`research/zhang_zs4_pade_nodes_20261221/`):
//! Exact function-field F_p(t) and multipoint / shifted-jet Padé vs Lagrange
//! node-count measurement for K. Zhang's L_q[1/2] elliptic-net sphere-sum
//! weights over deformed Weierstrass pencils `E_t: y^2 = x^3 + (A_0 + t) x + (B_0 + c t)`.

use std::env;
use std::fs;
use std::time::Instant;

const ROOT_SEED: u64 = 2026122104;
const PRIMES: [u64; 3] = [1009, 4099, 16411];
const Y_GRID: [usize; 7] = [4, 6, 8, 12, 16, 24, 32];
const SLOPE_Y_MIN: usize = 8;
const STABILITY_WINDOW: usize = 8;
const EXHAUSTIVE_LINEAR_SCAN_CAP: usize = 300;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Fp {
    p: u64,
}

impl Fp {
    #[inline]
    const fn new(p: u64) -> Self {
        Self { p }
    }

    #[inline]
    const fn add(self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    const fn sub(self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline]
    const fn neg(self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    const fn mul(self, a: u64, b: u64) -> u64 {
        // p < 2^31 throughout this crate, so a * b < 2^62 fits in u64 without u128 software division.
        (a * b) % self.p
    }

    fn pow(self, mut base: u64, mut exp: u64) -> u64 {
        let mut acc = 1u64;
        base %= self.p;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        acc
    }

    #[inline]
    fn inv(self, a: u64) -> u64 {
        assert!(a != 0, "Fp::inv on zero");
        self.pow(a, self.p - 2)
    }
}

#[derive(Clone, Copy, Debug)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    const fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn next_range(&mut self, bound: u64) -> u64 {
        self.next_u64() % bound
    }
}

// ── Univariate polynomials over F_p ─────────────────────────────────────────

#[derive(Clone, Debug, PartialEq, Eq)]
struct Poly {
    /// Ascending coefficients `[c_0, c_1, ..., c_d]`; empty vector represents `0`.
    coeffs: Vec<u64>,
}

impl Poly {
    fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    fn constant(fp: Fp, c: u64) -> Self {
        let c = c % fp.p;
        if c == 0 {
            Self::zero()
        } else {
            Self { coeffs: vec![c] }
        }
    }

    fn from_vec(fp: Fp, mut v: Vec<u64>) -> Self {
        for x in &mut v {
            *x %= fp.p;
        }
        let mut poly = Self { coeffs: v };
        poly.trim();
        poly
    }

    fn trim(&mut self) {
        while self.coeffs.last() == Some(&0) {
            self.coeffs.pop();
        }
    }

    #[inline]
    fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    /// Algebraic degree (`0` for constants including `0`; check `is_zero()` separately if needed).
    #[inline]
    fn deg(&self) -> usize {
        self.coeffs.len().saturating_sub(1)
    }

    fn eval(&self, fp: Fp, t: u64) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = fp.add(fp.mul(acc, t), c);
        }
        acc
    }

    #[inline]
    fn coeff0(&self) -> u64 {
        self.coeffs.first().copied().unwrap_or(0)
    }

    fn add(&self, fp: Fp, rhs: &Self) -> Self {
        let n = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = rhs.coeffs.get(i).copied().unwrap_or(0);
            out.push(fp.add(a, b));
        }
        let mut res = Self { coeffs: out };
        res.trim();
        res
    }

    fn sub(&self, fp: Fp, rhs: &Self) -> Self {
        let n = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = rhs.coeffs.get(i).copied().unwrap_or(0);
            out.push(fp.sub(a, b));
        }
        let mut res = Self { coeffs: out };
        res.trim();
        res
    }

    fn neg(&self, fp: Fp) -> Self {
        let out = self.coeffs.iter().map(|&c| fp.neg(c)).collect();
        Self { coeffs: out }
    }

    fn scale(&self, fp: Fp, s: u64) -> Self {
        let s = s % fp.p;
        if s == 0 || self.is_zero() {
            return Self::zero();
        }
        let out = self.coeffs.iter().map(|&c| fp.mul(c, s)).collect();
        Self { coeffs: out }
    }

    fn mul(&self, fp: Fp, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        // For p < 2^20 (here p <= 16411 < 2^15), accumulating up to 16384 products in u64
        // satisfies 16384 * p^2 < 2^44 << 2^64, eliminating all inner-loop modulos and u128 divisions.
        let p = fp.p;
        let mut acc = vec![0u64; self.coeffs.len() + rhs.coeffs.len() - 1];
        for (i, &ai) in self.coeffs.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            for (j, &bj) in rhs.coeffs.iter().enumerate() {
                acc[i + j] += ai * bj;
            }
            if (i & 8191) == 8191 {
                for v in &mut acc {
                    *v %= p;
                }
            }
        }
        for v in &mut acc {
            *v %= p;
        }
        let mut res = Self { coeffs: acc };
        res.trim();
        res
    }

    fn div_rem(&self, fp: Fp, divisor: &Self) -> (Self, Self) {
        assert!(!divisor.is_zero(), "Poly::div_rem by zero");
        if self.is_zero() || self.coeffs.len() < divisor.coeffs.len() {
            return (Self::zero(), self.clone());
        }
        let mut rem = self.coeffs.clone();
        let d_len = divisor.coeffs.len();
        let inv_lead = fp.inv(*divisor.coeffs.last().unwrap());
        let mut quot = vec![0u64; rem.len() - d_len + 1];
        while rem.len() >= d_len {
            let lead = *rem.last().unwrap();
            let shift = rem.len() - d_len;
            if lead != 0 {
                let q = fp.mul(lead, inv_lead);
                quot[shift] = q;
                for i in 0..d_len {
                    let sub_term = fp.mul(q, divisor.coeffs[i]);
                    rem[shift + i] = fp.sub(rem[shift + i], sub_term);
                }
            }
            while rem.last() == Some(&0) {
                rem.pop();
            }
        }
        let mut q_poly = Self { coeffs: quot };
        q_poly.trim();
        let mut r_poly = Self { coeffs: rem };
        r_poly.trim();
        (q_poly, r_poly)
    }

    fn gcd(fp: Fp, a: &Self, b: &Self) -> Self {
        let mut r0 = a.clone();
        let mut r1 = b.clone();
        while !r1.is_zero() {
            let (_, r2) = r0.div_rem(fp, &r1);
            r0 = r1;
            r1 = r2;
        }
        if !r0.is_zero() {
            let inv = fp.inv(*r0.coeffs.last().unwrap());
            r0 = r0.scale(fp, inv);
        }
        r0
    }
}

fn reduce_rational(fp: Fp, num: &Poly, den: &Poly) -> (Poly, Poly) {
    assert!(!den.is_zero(), "zero rational denominator");
    if num.is_zero() {
        return (Poly::zero(), Poly::constant(fp, 1));
    }
    let g = Poly::gcd(fp, num, den);
    let (mut n_red, nr) = num.div_rem(fp, &g);
    let (mut d_red, dr) = den.div_rem(fp, &g);
    debug_assert!(nr.is_zero() && dr.is_zero());
    let inv_lead = fp.inv(*d_red.coeffs.last().unwrap());
    n_red = n_red.scale(fp, inv_lead);
    d_red = d_red.scale(fp, inv_lead);
    (n_red, d_red)
}

// ── Truncated formal power series F_p[[u]] / (u^len) ────────────────────────

fn series_add(fp: Fp, a: &[u64], b: &[u64]) -> Vec<u64> {
    debug_assert_eq!(a.len(), b.len());
    a.iter().zip(b.iter()).map(|(&x, &y)| fp.add(x, y)).collect()
}

fn series_sub(fp: Fp, a: &[u64], b: &[u64]) -> Vec<u64> {
    debug_assert_eq!(a.len(), b.len());
    a.iter().zip(b.iter()).map(|(&x, &y)| fp.sub(x, y)).collect()
}

fn series_neg(fp: Fp, a: &[u64]) -> Vec<u64> {
    a.iter().map(|&x| fp.neg(x)).collect()
}

fn series_scale(fp: Fp, a: &[u64], s: u64) -> Vec<u64> {
    let s = s % fp.p;
    a.iter().map(|&x| fp.mul(x, s)).collect()
}

fn series_mul_trunc(fp: Fp, a: &[u64], b: &[u64], k: usize) -> Vec<u64> {
    let p = fp.p;
    let mut acc = vec![0u64; k];
    let na = a.len().min(k);
    let nb = b.len().min(k);
    for (i, &ai) in a[..na].iter().enumerate() {
        if ai == 0 {
            continue;
        }
        let max_j = nb.min(k - i);
        for (j, &bj) in b[..max_j].iter().enumerate() {
            acc[i + j] += ai * bj;
        }
        if (i & 8191) == 8191 {
            for v in &mut acc {
                *v %= p;
            }
        }
    }
    for v in &mut acc {
        *v %= p;
    }
    acc
}

/// Newton power-series inversion `g_{next} = g * (2 - f * g) mod u^m` up to `u^k`.
fn series_inv(fp: Fp, f: &[u64], k: usize) -> Vec<u64> {
    assert!(k > 0 && f[0] != 0, "series_inv requires non-zero constant term");
    let mut g = vec![fp.inv(f[0])];
    let mut m = 1usize;
    while m < k {
        let next_m = (m * 2).min(k);
        let fg = series_mul_trunc(fp, &f[..f.len().min(next_m)], &g, next_m);
        let mut two_minus_fg = vec![0u64; next_m];
        two_minus_fg[0] = fp.sub(2 % fp.p, fg[0]);
        for i in 1..next_m {
            two_minus_fg[i] = fp.neg(fg[i]);
        }
        g = series_mul_trunc(fp, &g, &two_minus_fg, next_m);
        m = next_m;
    }
    g
}

// ── Elliptic curve on E_0 and deformation pencil E_t ────────────────────────

#[derive(Clone, Debug)]
struct PencilInstance {
    fp: Fp,
    a0: u64,
    b0: u64,
    x0: u64,
    y0: u64,
    c: u64,
    section_preserving: bool,
    valid_nodes: Vec<u64>,
    t_base: u64,
}

fn ec_add_short(fp: Fp, a: u64, p1: Option<(u64, u64)>, p2: Option<(u64, u64)>) -> Option<(u64, u64)> {
    match (p1, p2) {
        (None, q) => q,
        (p, None) => p,
        (Some((x1, y1)), Some((x2, y2))) => {
            let lam = if x1 == x2 {
                if fp.add(y1, y2) == 0 {
                    return None;
                }
                let num = fp.add(fp.mul(3, fp.mul(x1, x1)), a);
                let den = fp.mul(2, y1);
                fp.mul(num, fp.inv(den))
            } else {
                fp.mul(fp.sub(y2, y1), fp.inv(fp.sub(x2, x1)))
            };
            let x3 = fp.sub(fp.sub(fp.mul(lam, lam), x1), x2);
            let y3 = fp.sub(fp.mul(lam, fp.sub(x1, x3)), y1);
            Some((x3, y3))
        }
    }
}

fn point_order_exceeds(fp: Fp, a0: u64, x0: u64, y0: u64, min_order: usize) -> bool {
    let base = Some((x0, y0));
    let mut cur = None;
    for step in 1..=min_order {
        cur = ec_add_short(fp, a0, cur, base);
        if cur.is_none() && step <= min_order {
            return false;
        }
    }
    true
}

/// Normalized division-polynomial / elliptic-net evaluation at a concrete `t_k in F_p`:
/// `W(v) = bw(v)` for odd `v`, and `W(v) = (2 y_t) * bw(v)` for even `v`, where
/// `z2 = (2 y_t)^2 = 4 * (x0^3 + (A0 + t_k) x0 + (B0 + c t_k)) in F_p`.
struct ScalarNetEval {
    fp: Fp,
    x0: u64,
    y0: u64,
    z2: u64,
    bw: Vec<u64>, // indices 0..=max_v
}

impl ScalarNetEval {
    fn compute(inst: &PencilInstance, tk: u64, max_v: usize) -> Option<Self> {
        let fp = inst.fp;
        let at = fp.add(inst.a0, tk);
        let bt = fp.add(inst.b0, fp.mul(inst.c, tk));
        let disc = fp.add(
            fp.mul(4, fp.mul(at, fp.mul(at, at))),
            fp.mul(27, fp.mul(bt, bt)),
        );
        if disc == 0 {
            return None;
        }
        let x0 = inst.x0;
        let x0_2 = fp.mul(x0, x0);
        let x0_3 = fp.mul(x0_2, x0);
        let rhs = fp.add(fp.add(x0_3, fp.mul(at, x0)), bt);
        let z2 = fp.mul(4, rhs);
        if z2 == 0 {
            return None;
        }
        let cap = max_v.max(4);
        let mut bw = vec![0u64; cap + 1];
        bw[1] = 1;
        bw[2] = 1;
        let b4 = fp.mul(2, at);
        let b6 = fp.mul(4, bt);
        let b8 = fp.neg(fp.mul(at, at));
        let x0_4 = fp.mul(x0_2, x0_2);
        let x0_6 = fp.mul(x0_4, x0_2);
        bw[3] = fp.add(
            fp.add(fp.mul(3, x0_4), fp.mul(fp.mul(3, b4), x0_2)),
            fp.add(fp.mul(fp.mul(3, b6), x0), b8),
        );
        let mut t4 = fp.add(fp.mul(2, x0_6), fp.mul(fp.mul(5, b4), x0_4));
        t4 = fp.add(t4, fp.mul(fp.mul(10, b6), x0_3));
        t4 = fp.add(t4, fp.mul(fp.mul(10, b8), x0_2));
        t4 = fp.sub(t4, fp.mul(fp.mul(b4, b6), x0));
        t4 = fp.add(t4, fp.sub(fp.mul(b4, b8), fp.mul(b6, b6)));
        bw[4] = t4;

        let z2_sq = fp.mul(z2, z2);
        for v in 5..=cap {
            if v & 1 == 1 {
                let u = v.div_ceil(2);
                let w = (v - 1) / 2;
                let mut t1 = fp.mul(fp.mul(bw[u + 1], bw[u - 1]), fp.mul(bw[w], bw[w]));
                let mut t2 = fp.mul(fp.mul(bw[w + 1], bw[w - 1]), fp.mul(bw[u], bw[u]));
                if u.is_multiple_of(2) {
                    t2 = fp.mul(t2, z2_sq);
                } else {
                    t1 = fp.mul(t1, z2_sq);
                }
                bw[v] = fp.sub(t1, t2);
            } else {
                let u = (v + 2) / 2;
                let w = (v - 2) / 2;
                let t1 = fp.mul(fp.mul(bw[u + 1], bw[u - 1]), fp.mul(bw[w], bw[w]));
                let t2 = fp.mul(fp.mul(bw[w + 1], bw[w - 1]), fp.mul(bw[u], bw[u]));
                bw[v] = fp.sub(t1, t2);
            }
        }
        Some(Self {
            fp,
            x0,
            y0: inst.y0,
            z2,
            bw,
        })
    }

    #[inline]
    fn bw_signed(&self, v: isize) -> u64 {
        if v == 0 {
            0
        } else if v > 0 {
            self.bw[v as usize]
        } else {
            self.fp.neg(self.bw[(-v) as usize])
        }
    }

    /// True `W(v)` when `section_preserving` holds (`2 y_t = 2 y_0 in F_p`).
    #[inline]
    fn w_true(&self, v: isize) -> u64 {
        let b = self.bw_signed(v);
        if v != 0 && v.rem_euclid(2) == 0 {
            self.fp.mul(self.fp.mul(2, self.y0), b)
        } else {
            b
        }
    }

    /// `W(v)^2 in F_p` for arbitrary `c in F_p`.
    #[inline]
    fn w_sq(&self, v: isize) -> u64 {
        if v == 0 {
            return 0;
        }
        let b = self.bw_signed(v);
        let b2 = self.fp.mul(b, b);
        if v.rem_euclid(2) == 0 {
            self.fp.mul(b2, self.z2)
        } else {
            b2
        }
    }

    /// `W(v+1) * W(v-1) in F_p` for arbitrary `c in F_p`.
    #[inline]
    fn w_adj_prod(&self, v: isize) -> u64 {
        let bp = self.bw_signed(v + 1);
        let bm = self.bw_signed(v - 1);
        let prod = self.fp.mul(bp, bm);
        if v.rem_euclid(2) != 0 {
            self.fp.mul(prod, self.z2)
        } else {
            prod
        }
    }

    /// Zhang Eq. (3.5) regularised numerator `X_v = x0 * W(v)^2 - W(v+1) * W(v-1)`.
    #[inline]
    fn x_reg(&self, v: isize) -> u64 {
        self.fp.sub(self.fp.mul(self.x0, self.w_sq(v)), self.w_adj_prod(v))
    }

    fn eval_arm_a(&self, y_bound: usize, section_preserving: bool) -> u64 {
        let yb = y_bound as isize;
        let mut acc = 0u64;
        for v in -yb..=yb {
            let mut term = self.x_reg(v);
            if section_preserving {
                term = self.fp.add(term, self.w_true(v + 2));
            }
            acc = self.fp.add(acc, term);
        }
        acc
    }

    fn eval_arm_b(&self, y_bound: usize) -> Option<u64> {
        let mut acc = 0u64;
        for v in 1..=(y_bound as isize) {
            let den = self.w_sq(v);
            if den == 0 {
                return None;
            }
            let num = self.fp.mul(2, self.w_adj_prod(v));
            acc = self.fp.add(acc, self.fp.mul(num, self.fp.inv(den)));
        }
        Some(acc)
    }

    fn eval_arm_c(&self, y_bound: usize) -> Option<u64> {
        let v = y_bound as isize;
        let den = self.w_sq(v);
        if den == 0 {
            return None;
        }
        Some(self.fp.mul(self.w_adj_prod(v), self.fp.inv(den)))
    }
}

fn select_pencil_instance(p: u64, rep: usize) -> PencilInstance {
    let fp = Fp::new(p);
    let seed = ROOT_SEED ^ p.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ (rep as u64);
    let mut rng = SplitMix64::new(seed);
    let max_y = *Y_GRID.last().unwrap();
    loop {
        let a0 = 1 + rng.next_range(p - 1);
        let x0 = 1 + rng.next_range(p - 1);
        let y0 = 1 + rng.next_range(p - 1);
        let x0_3 = fp.mul(x0, fp.mul(x0, x0));
        let b0 = fp.sub(fp.mul(y0, y0), fp.add(x0_3, fp.mul(a0, x0)));
        let disc = fp.add(
            fp.mul(4, fp.mul(a0, fp.mul(a0, a0))),
            fp.mul(27, fp.mul(b0, b0)),
        );
        if disc == 0 {
            continue;
        }
        if !point_order_exceeds(fp, a0, x0, y0, 64) {
            continue;
        }
        let section_preserving = rep == 0;
        let c = if section_preserving {
            fp.neg(x0)
        } else {
            let mut cand = 1 + rng.next_range(p - 1);
            while fp.add(cand, x0) == 0 {
                cand = 1 + rng.next_range(p - 1);
            }
            cand
        };

        let mut provisional = PencilInstance {
            fp,
            a0,
            b0,
            x0,
            y0,
            c,
            section_preserving,
            valid_nodes: Vec::new(),
            t_base: 1,
        };
        // Verify t = 0 has non-zero W(v) for 1..=max_y+2.
        let Some(net0) = ScalarNetEval::compute(&provisional, 0, max_y + 3) else {
            continue;
        };
        if (1..=(max_y + 2)).any(|v| net0.bw[v] == 0) {
            continue;
        }

        let mut valid_nodes = Vec::with_capacity(p as usize);
        for tk in 1..p {
            if let Some(netk) = ScalarNetEval::compute(&provisional, tk, max_y + 3) {
                if (1..=max_y).all(|v| netk.bw[v] != 0) {
                    valid_nodes.push(tk);
                }
            }
        }
        if valid_nodes.len() < (p as usize) / 2 {
            continue;
        }
        // Deterministic Fisher-Yates permutation of valid evaluation nodes.
        for i in (1..valid_nodes.len()).rev() {
            let j = (rng.next_u64() as usize) % (i + 1);
            valid_nodes.swap(i, j);
        }
        provisional.t_base = valid_nodes[0];
        provisional.valid_nodes = valid_nodes;
        return provisional;
    }
}

// ── Symbolic division-polynomial net in F_p[t] ──────────────────────────────

struct SymbolicNet {
    fp: Fp,
    x0: u64,
    y0: u64,
    z2: Poly,
    bw: Vec<Poly>,
}

impl SymbolicNet {
    fn compute(inst: &PencilInstance, max_v: usize) -> Self {
        let fp = inst.fp;
        let at = Poly::from_vec(fp, vec![inst.a0, 1]);
        let bt = Poly::from_vec(fp, vec![inst.b0, inst.c]);
        let x0 = inst.x0;
        let x0_2 = fp.mul(x0, x0);
        let x0_3 = fp.mul(x0_2, x0);
        let c0_rhs = fp.add(fp.add(x0_3, fp.mul(inst.a0, x0)), inst.b0);
        let c1_rhs = fp.add(x0, inst.c);
        let z2 = Poly::from_vec(fp, vec![fp.mul(4, c0_rhs), fp.mul(4, c1_rhs)]);

        let cap = max_v.max(4);
        let mut bw = vec![Poly::zero(); cap + 1];
        bw[1] = Poly::constant(fp, 1);
        bw[2] = Poly::constant(fp, 1);

        let b4 = at.scale(fp, 2);
        let b6 = bt.scale(fp, 4);
        let b8 = at.mul(fp, &at).neg(fp);
        let x0_4 = fp.mul(x0_2, x0_2);
        let x0_6 = fp.mul(x0_4, x0_2);

        let p3_a = Poly::constant(fp, fp.mul(3, x0_4)).add(fp, &b4.scale(fp, fp.mul(3, x0_2)));
        let p3_b = b6.scale(fp, fp.mul(3, x0)).add(fp, &b8);
        bw[3] = p3_a.add(fp, &p3_b);

        let mut t4 = Poly::constant(fp, fp.mul(2, x0_6)).add(fp, &b4.scale(fp, fp.mul(5, x0_4)));
        t4 = t4.add(fp, &b6.scale(fp, fp.mul(10, x0_3)));
        t4 = t4.add(fp, &b8.scale(fp, fp.mul(10, x0_2)));
        t4 = t4.sub(fp, &b4.mul(fp, &b6).scale(fp, x0));
        t4 = t4.add(fp, &b4.mul(fp, &b8).sub(fp, &b6.mul(fp, &b6)));
        bw[4] = t4;

        let z2_sq = z2.mul(fp, &z2);
        for v in 5..=cap {
            if v & 1 == 1 {
                let u = v.div_ceil(2);
                let w = (v - 1) / 2;
                let mut t1 = bw[u + 1].mul(fp, &bw[u - 1]).mul(fp, &bw[w].mul(fp, &bw[w]));
                let mut t2 = bw[w + 1].mul(fp, &bw[w - 1]).mul(fp, &bw[u].mul(fp, &bw[u]));
                if u.is_multiple_of(2) {
                    t2 = t2.mul(fp, &z2_sq);
                } else {
                    t1 = t1.mul(fp, &z2_sq);
                }
                bw[v] = t1.sub(fp, &t2);
            } else {
                let u = (v + 2) / 2;
                let w = (v - 2) / 2;
                let t1 = bw[u + 1].mul(fp, &bw[u - 1]).mul(fp, &bw[w].mul(fp, &bw[w]));
                let t2 = bw[w + 1].mul(fp, &bw[w - 1]).mul(fp, &bw[u].mul(fp, &bw[u]));
                bw[v] = t1.sub(fp, &t2);
            }
        }
        Self {
            fp,
            x0,
            y0: inst.y0,
            z2,
            bw,
        }
    }

    fn bw_signed(&self, v: isize) -> Poly {
        if v == 0 {
            Poly::zero()
        } else if v > 0 {
            self.bw[v as usize].clone()
        } else {
            self.bw[(-v) as usize].neg(self.fp)
        }
    }

    fn w_true(&self, v: isize) -> Poly {
        let b = self.bw_signed(v);
        if v != 0 && v.rem_euclid(2) == 0 {
            b.scale(self.fp, self.fp.mul(2, self.y0))
        } else {
            b
        }
    }

    fn w_sq(&self, v: isize) -> Poly {
        if v == 0 {
            return Poly::zero();
        }
        let b = self.bw_signed(v);
        let b2 = b.mul(self.fp, &b);
        if v.rem_euclid(2) == 0 {
            b2.mul(self.fp, &self.z2)
        } else {
            b2
        }
    }

    fn w_adj_prod(&self, v: isize) -> Poly {
        let bp = self.bw_signed(v + 1);
        let bm = self.bw_signed(v - 1);
        let prod = bp.mul(self.fp, &bm);
        if v.rem_euclid(2) != 0 {
            prod.mul(self.fp, &self.z2)
        } else {
            prod
        }
    }

    fn x_reg(&self, v: isize) -> Poly {
        self.w_sq(v).scale(self.fp, self.x0).sub(self.fp, &self.w_adj_prod(v))
    }

    fn arm_a_rational(&self, y_bound: usize, section_preserving: bool) -> (Poly, Poly) {
        let yb = y_bound as isize;
        let mut acc = Poly::zero();
        for v in -yb..=yb {
            let mut term = self.x_reg(v);
            if section_preserving {
                term = term.add(self.fp, &self.w_true(v + 2));
            }
            acc = acc.add(self.fp, &term);
        }
        (acc, Poly::constant(self.fp, 1))
    }

    fn arm_b_rational(&self, y_bound: usize) -> (Poly, Poly) {
        let fp = self.fp;
        let mut num = Poly::zero();
        let mut den = Poly::constant(fp, 1);
        for v in 1..=(y_bound as isize) {
            let nv = self.w_adj_prod(v).scale(fp, 2);
            let dv = self.w_sq(v);
            let g = Poly::gcd(fp, &den, &dv);
            let (dv_red, _) = dv.div_rem(fp, &g);
            let (den_red, _) = den.div_rem(fp, &g);
            num = num.mul(fp, &dv_red).add(fp, &nv.mul(fp, &den_red));
            den = den.mul(fp, &dv_red);
        }
        reduce_rational(fp, &num, &den)
    }

    fn arm_c_rational(&self, y_bound: usize) -> (Poly, Poly) {
        let v = y_bound as isize;
        reduce_rational(self.fp, &self.w_adj_prod(v), &self.w_sq(v))
    }
}

// ── Shifted-jet formal series net in F_p[[u]] / (u^k) around t_base != 0 ────

struct SeriesNet {
    fp: Fp,
    x0: u64,
    y0: u64,
    k: usize,
    z2: Vec<u64>,
    bw: Vec<Vec<u64>>,
}

impl SeriesNet {
    fn compute(inst: &PencilInstance, max_v: usize, k: usize) -> Self {
        let fp = inst.fp;
        let mut at = vec![0u64; k];
        let mut bt = vec![0u64; k];
        at[0] = fp.add(inst.a0, inst.t_base);
        bt[0] = fp.add(inst.b0, fp.mul(inst.c, inst.t_base));
        if k > 1 {
            at[1] = 1;
            bt[1] = inst.c;
        }
        let x0 = inst.x0;
        let x0_2 = fp.mul(x0, x0);
        let x0_3 = fp.mul(x0_2, x0);
        let mut z2 = vec![0u64; k];
        let rhs0 = fp.add(fp.add(x0_3, fp.mul(at[0], x0)), bt[0]);
        z2[0] = fp.mul(4, rhs0);
        if k > 1 {
            z2[1] = fp.mul(4, fp.add(x0, inst.c));
        }

        let cap = max_v.max(4);
        let mut bw = vec![vec![0u64; k]; cap + 1];
        bw[1][0] = 1;
        bw[2][0] = 1;

        let b4 = series_scale(fp, &at, 2);
        let b6 = series_scale(fp, &bt, 4);
        let b8 = series_neg(fp, &series_mul_trunc(fp, &at, &at, k));
        let x0_4 = fp.mul(x0_2, x0_2);
        let x0_6 = fp.mul(x0_4, x0_2);

        let mut p3 = series_scale(fp, &b4, fp.mul(3, x0_2));
        p3[0] = fp.add(p3[0], fp.mul(3, x0_4));
        p3 = series_add(fp, &p3, &series_scale(fp, &b6, fp.mul(3, x0)));
        p3 = series_add(fp, &p3, &b8);
        bw[3] = p3;

        let mut t4 = series_scale(fp, &b4, fp.mul(5, x0_4));
        t4[0] = fp.add(t4[0], fp.mul(2, x0_6));
        t4 = series_add(fp, &t4, &series_scale(fp, &b6, fp.mul(10, x0_3)));
        t4 = series_add(fp, &t4, &series_scale(fp, &b8, fp.mul(10, x0_2)));
        let b4b6 = series_mul_trunc(fp, &b4, &b6, k);
        t4 = series_sub(fp, &t4, &series_scale(fp, &b4b6, x0));
        let b4b8 = series_mul_trunc(fp, &b4, &b8, k);
        let b6b6 = series_mul_trunc(fp, &b6, &b6, k);
        t4 = series_add(fp, &t4, &series_sub(fp, &b4b8, &b6b6));
        bw[4] = t4;

        let z2_sq = series_mul_trunc(fp, &z2, &z2, k);
        for v in 5..=cap {
            if v & 1 == 1 {
                let u = v.div_ceil(2);
                let w = (v - 1) / 2;
                let uu = series_mul_trunc(fp, &bw[u + 1], &bw[u - 1], k);
                let ww_sq = series_mul_trunc(fp, &bw[w], &bw[w], k);
                let mut t1 = series_mul_trunc(fp, &uu, &ww_sq, k);

                let ww = series_mul_trunc(fp, &bw[w + 1], &bw[w - 1], k);
                let uu_sq = series_mul_trunc(fp, &bw[u], &bw[u], k);
                let mut t2 = series_mul_trunc(fp, &ww, &uu_sq, k);

                if u.is_multiple_of(2) {
                    t2 = series_mul_trunc(fp, &t2, &z2_sq, k);
                } else {
                    t1 = series_mul_trunc(fp, &t1, &z2_sq, k);
                }
                bw[v] = series_sub(fp, &t1, &t2);
            } else {
                let u = (v + 2) / 2;
                let w = (v - 2) / 2;
                let uu = series_mul_trunc(fp, &bw[u + 1], &bw[u - 1], k);
                let ww_sq = series_mul_trunc(fp, &bw[w], &bw[w], k);
                let t1 = series_mul_trunc(fp, &uu, &ww_sq, k);

                let ww = series_mul_trunc(fp, &bw[w + 1], &bw[w - 1], k);
                let uu_sq = series_mul_trunc(fp, &bw[u], &bw[u], k);
                let t2 = series_mul_trunc(fp, &ww, &uu_sq, k);
                bw[v] = series_sub(fp, &t1, &t2);
            }
        }

        Self {
            fp,
            x0,
            y0: inst.y0,
            k,
            z2,
            bw,
        }
    }

    fn bw_signed(&self, v: isize) -> Vec<u64> {
        if v == 0 {
            vec![0u64; self.k]
        } else if v > 0 {
            self.bw[v as usize].clone()
        } else {
            series_neg(self.fp, &self.bw[(-v) as usize])
        }
    }

    fn w_true(&self, v: isize) -> Vec<u64> {
        let b = self.bw_signed(v);
        if v != 0 && v.rem_euclid(2) == 0 {
            series_scale(self.fp, &b, self.fp.mul(2, self.y0))
        } else {
            b
        }
    }

    fn w_sq(&self, v: isize) -> Vec<u64> {
        if v == 0 {
            return vec![0u64; self.k];
        }
        let b = self.bw_signed(v);
        let b2 = series_mul_trunc(self.fp, &b, &b, self.k);
        if v.rem_euclid(2) == 0 {
            series_mul_trunc(self.fp, &b2, &self.z2, self.k)
        } else {
            b2
        }
    }

    fn w_adj_prod(&self, v: isize) -> Vec<u64> {
        let bp = self.bw_signed(v + 1);
        let bm = self.bw_signed(v - 1);
        let prod = series_mul_trunc(self.fp, &bp, &bm, self.k);
        if v.rem_euclid(2) != 0 {
            series_mul_trunc(self.fp, &prod, &self.z2, self.k)
        } else {
            prod
        }
    }

    fn arm_a_jet(&self, y_bound: usize, section_preserving: bool) -> Vec<u64> {
        let yb = y_bound as isize;
        let mut acc = vec![0u64; self.k];
        for v in -yb..=yb {
            let xv = series_sub(
                self.fp,
                &series_scale(self.fp, &self.w_sq(v), self.x0),
                &self.w_adj_prod(v),
            );
            acc = series_add(self.fp, &acc, &xv);
            if section_preserving {
                acc = series_add(self.fp, &acc, &self.w_true(v + 2));
            }
        }
        acc
    }

    fn arm_b_jet(&self, y_bound: usize) -> Vec<u64> {
        let mut acc = vec![0u64; self.k];
        for v in 1..=(y_bound as isize) {
            let num = series_scale(self.fp, &self.w_adj_prod(v), 2);
            let inv_den = series_inv(self.fp, &self.w_sq(v), self.k);
            let term = series_mul_trunc(self.fp, &num, &inv_den, self.k);
            acc = series_add(self.fp, &acc, &term);
        }
        acc
    }

    fn arm_c_jet(&self, y_bound: usize) -> Vec<u64> {
        let v = y_bound as isize;
        let num = self.w_adj_prod(v);
        let inv_den = series_inv(self.fp, &self.w_sq(v), self.k);
        series_mul_trunc(self.fp, &num, &inv_den, self.k)
    }
}

// ── Incremental Newton-Lagrange + EEA Cauchy-Padé / Sugiyama-Padé ───────────

struct IncrementalInterpolator {
    fp: Fp,
    m_poly: Poly,
    l_poly: Poly,
    count: usize,
    lagrange_at_zero: Vec<u64>,
}

impl IncrementalInterpolator {
    fn new(fp: Fp) -> Self {
        Self {
            fp,
            m_poly: Poly::constant(fp, 1),
            l_poly: Poly::zero(),
            count: 0,
            lagrange_at_zero: Vec::new(),
        }
    }

    fn extend_to(&mut self, nodes: &[u64], values: &[u64], target_n: usize) {
        let fp = self.fp;
        while self.count < target_n {
            let ti = nodes[self.count];
            let yi = values[self.count];
            let l_val = self.l_poly.eval(fp, ti);
            let m_val = self.m_poly.eval(fp, ti);
            let diff = fp.mul(fp.sub(yi, l_val), fp.inv(m_val));
            if diff != 0 {
                let scaled = self.m_poly.scale(fp, diff);
                self.l_poly = self.l_poly.add(fp, &scaled);
            }
            // M_{N+1}(t) = M_N(t) * (t - t_i)
            let neg_ti = fp.neg(ti);
            let mut next_coeffs = vec![0u64; self.m_poly.coeffs.len() + 1];
            for (idx, &c) in self.m_poly.coeffs.iter().enumerate() {
                next_coeffs[idx] = fp.add(next_coeffs[idx], fp.mul(c, neg_ti));
                next_coeffs[idx + 1] = fp.add(next_coeffs[idx + 1], c);
            }
            self.m_poly = Poly { coeffs: next_coeffs };
            self.m_poly.trim();
            self.count += 1;
            self.lagrange_at_zero.push(self.l_poly.coeff0());
        }
    }
}

/// Diagonal/balanced Cauchy-Padé / Sugiyama-Padé step on modulus `mod_poly` (degree `n`)
/// and remainder `val_poly` (degree `< n`) with `m_bound = n / 2` (so `(m, k) = (n/2, (n-1)/2)`).
/// Evaluates `r(eval_pt) / v(eval_pt)`.
fn eea_pade_balanced_at(
    fp: Fp,
    mod_poly: &Poly,
    val_poly: &Poly,
    n: usize,
    eval_pt: u64,
) -> Option<(u64, Poly, Poly)> {
    let m_bound = n / 2;
    let mut r0 = mod_poly.clone();
    let mut r1 = val_poly.clone();
    let mut v0 = Poly::zero();
    let mut v1 = Poly::constant(fp, 1);
    while !r1.is_zero() && r1.deg() > m_bound {
        let (q, r2) = r0.div_rem(fp, &r1);
        let v2 = v0.sub(fp, &q.mul(fp, &v1));
        r0 = r1;
        r1 = r2;
        v0 = v1;
        v1 = v2;
    }
    let den_val = v1.eval(fp, eval_pt);
    if den_val == 0 {
        return None;
    }
    let num_val = r1.eval(fp, eval_pt);
    Some((fp.mul(num_val, fp.inv(den_val)), r1, v1))
}

/// Canonical-split Cauchy-Padé / Sugiyama-Padé across the three standard unknown-degree splits
/// `m_bound in {n - 1 (polynomial), (n + 1) / 2 (superdiagonal), n / 2 (diagonal)}`, requiring
/// `v` to be coprime to `mod_poly` (non-zero at all nodes / non-zero constant term in `u`) so
/// every evaluated approximant genuinely interpolates all `n` inputs without `1/p` birthday hits.
fn eea_pade_canonical_splits_match(
    fp: Fp,
    mod_poly: &Poly,
    val_poly: &Poly,
    n: usize,
    eval_pt: u64,
    target: u64,
    is_series_mode: bool,
) -> bool {
    let valid_denom = |v: &Poly| -> bool {
        if v.is_zero() {
            return false;
        }
        if is_series_mode {
            v.coeff0() != 0
        } else {
            Poly::gcd(fp, mod_poly, v).deg() == 0
        }
    };
    let check_pair = |r: &Poly, v: &Poly| -> bool {
        if !valid_denom(v) {
            return false;
        }
        let den_val = v.eval(fp, eval_pt);
        if den_val == 0 {
            return false;
        }
        fp.mul(r.eval(fp, eval_pt), fp.inv(den_val)) == target
    };

    // Split 1: polynomial (n - 1, 0) -> (val_poly, 1)
    let one = Poly::constant(fp, 1);
    if check_pair(val_poly, &one) {
        return true;
    }

    let bound_super = n.div_ceil(2);
    let bound_diag = n / 2;
    let mut r0 = mod_poly.clone();
    let mut r1 = val_poly.clone();
    let mut v0 = Poly::zero();
    let mut v1 = one;
    let mut checked_super = false;

    while !r1.is_zero() && r1.deg() > bound_diag {
        if !checked_super && r1.deg() <= bound_super {
            checked_super = true;
            if check_pair(&r1, &v1) {
                return true;
            }
        }
        let (q, r2) = r0.div_rem(fp, &r1);
        let v2 = v0.sub(fp, &q.mul(fp, &v1));
        r0 = r1;
        r1 = r2;
        v0 = v1;
        v1 = v2;
    }
    if !checked_super && check_pair(&r1, &v1) {
        return true;
    }
    check_pair(&r1, &v1)
}

/// Exact `N_poly` from precomputed `lagrange_at_zero[0..cap]`: smallest `N >= 1`
/// with `STABILITY_WINDOW` consecutive exact hits.
fn find_lagrange_n_min(lagrange_at_zero: &[u64], target: u64) -> Option<usize> {
    if lagrange_at_zero.len() < STABILITY_WINDOW {
        return None;
    }
    let last_start = lagrange_at_zero.len() - STABILITY_WINDOW;
    for start in 0..=last_start {
        if lagrange_at_zero[start..start + STABILITY_WINDOW]
            .iter()
            .all(|&v| v == target)
        {
            return Some(start + 1);
        }
    }
    None
}

/// Exact `N_min` for a monotone-above-threshold predicate `ok_at(n)` (`1 <= n <= max_n`):
/// 1) Exhaustively checks every `n` in `1..=min(EXHAUSTIVE_LINEAR_SCAN_CAP, max_n - 7)` so
///    no sub-quadratic / `O(Y)` plateau at `Y <= 32` can ever be skipped.
/// 2) Above `EXHAUSTIVE_LINEAR_SCAN_CAP`, uses exponential doubling + binary search and
///    verifies `ok_at(n_min - 1) == false` and `ok_at(n_min .. n_min + 7) == all true`.
fn find_exact_plateau_n_min<F>(max_n: usize, mut ok_at: F) -> Option<usize>
where
    F: FnMut(usize) -> bool,
{
    if max_n < STABILITY_WINDOW {
        return None;
    }
    let max_start = max_n - STABILITY_WINDOW + 1;
    let linear_end = EXHAUSTIVE_LINEAR_SCAN_CAP.min(max_n);
    let mut cache = vec![None; max_n + 1];
    let eval = |n: usize, cache: &mut [Option<bool>], ok_fn: &mut F| -> bool {
        if let Some(res) = cache[n] {
            res
        } else {
            let res = ok_fn(n);
            cache[n] = Some(res);
            res
        }
    };

    for n in 1..=linear_end {
        let _ = eval(n, &mut cache, &mut ok_at);
    }
    let linear_last_start = linear_end.saturating_sub(STABILITY_WINDOW - 1);
    for start in 1..=linear_last_start {
        if (start..start + STABILITY_WINDOW).all(|k| cache[k] == Some(true)) {
            return Some(start);
        }
    }
    if max_start <= linear_last_start {
        return None;
    }

    // Exponential doubling from linear_last_start to max_start.
    let mut lo = linear_last_start.max(1);
    // Walk back lo if cache[lo] happened to be true at the boundary.
    while lo > 1 && eval(lo, &mut cache, &mut ok_at) {
        lo -= 1;
    }
    let mut hi = (lo * 2).min(max_start);
    while !eval(hi, &mut cache, &mut ok_at) {
        if hi == max_start {
            return None;
        }
        lo = hi;
        hi = (hi * 2).min(max_start);
    }
    // Binary search for first n in (lo, hi] where eval(n) is true.
    while lo + 1 < hi {
        let mid = lo + (hi - lo) / 2;
        if eval(mid, &mut cache, &mut ok_at) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    // Verify the full 8-point stability window starting at `hi` (or advance slightly if a 1/p collision occurred at `hi`).
    let mut cand = hi;
    while cand <= max_start {
        if (cand..cand + STABILITY_WINDOW).all(|k| eval(k, &mut cache, &mut ok_at)) {
            return Some(cand);
        }
        cand += 1;
    }
    None
}

fn multipoint_pade_counts(
    fp: Fp,
    nodes: &[u64],
    values: &[u64],
    target: u64,
    num_true: &Poly,
    den_true: &Poly,
    max_scan_n: usize,
) -> (Option<usize>, Option<usize>, Option<usize>, bool) {
    let cap = max_scan_n.min(nodes.len());
    let mut interp = IncrementalInterpolator::new(fp);
    interp.extend_to(nodes, values, cap);
    let n_poly = find_lagrange_n_min(&interp.lagrange_at_zero, target);

    // For multipoint Cauchy-Padé at arbitrary N <= cap, build snapshots via separate interpolator on demand
    // or advance/rebuild cleanly. Rebuilding up to N? Wait: caching (M_N, L_N) only for queried N!
    // Even faster: pre-store M_N and L_N? At cap=9520, 9520 vectors of average len 4760 u64 = 360 MB (tiny on 64-core wrx90!),
    // OR compute (M_N, L_N) on demand in 10 ms per binary-search probe (zero memory)!
    // Let's cache linear 1..=300 and compute >300 on demand in O(N^2) (~12 probes = 0.15 s, < 2 MB RAM!).
    let small_cap = EXHAUSTIVE_LINEAR_SCAN_CAP.min(cap);
    let mut small_ml = Vec::with_capacity(small_cap + 1);
    small_ml.push((Poly::constant(fp, 1), Poly::zero()));
    let checkpoint_stride = 256usize;
    let mut checkpoints: Vec<(usize, IncrementalInterpolator)> = Vec::new();
    {
        let mut sub_interp = IncrementalInterpolator {
            fp,
            m_poly: Poly::constant(fp, 1),
            l_poly: Poly::zero(),
            count: 0,
            lagrange_at_zero: Vec::new(),
        };
        for n in 1..=cap {
            sub_interp.extend_to(nodes, values, n);
            if n <= small_cap {
                small_ml.push((sub_interp.m_poly.clone(), sub_interp.l_poly.clone()));
            }
            if n % checkpoint_stride == 0 {
                checkpoints.push((
                    n,
                    IncrementalInterpolator {
                        fp,
                        m_poly: sub_interp.m_poly.clone(),
                        l_poly: sub_interp.l_poly.clone(),
                        count: sub_interp.count,
                        lagrange_at_zero: Vec::new(),
                    },
                ));
            }
        }
    }

    let build_ml = |n: usize| -> (Poly, Poly) {
        if n <= small_cap {
            small_ml[n].clone()
        } else {
            let mut tmp = if let Some((_, cp)) = checkpoints.iter().rev().find(|(cn, _)| *cn <= n)
            {
                IncrementalInterpolator {
                    fp,
                    m_poly: cp.m_poly.clone(),
                    l_poly: cp.l_poly.clone(),
                    count: cp.count,
                    lagrange_at_zero: Vec::new(),
                }
            } else {
                IncrementalInterpolator::new(fp)
            };
            tmp.extend_to(nodes, values, n);
            (tmp.m_poly, tmp.l_poly)
        }
    };

    let n_pade_bal = find_exact_plateau_n_min(cap, |n| {
        let (m_p, l_p) = build_ml(n);
        matches!(eea_pade_balanced_at(fp, &m_p, &l_p, n, 0), Some((val, ref _r, ref v))
            if val == target && Poly::gcd(fp, &m_p, v).deg() == 0)
    });

    let n_pade_opt = find_exact_plateau_n_min(cap, |n| {
        let (m_p, l_p) = build_ml(n);
        eea_pade_canonical_splits_match(fp, &m_p, &l_p, n, 0, target, false)
    });

    // Cross-product exactness check at n_pade_bal when present.
    let cross_product_exact = if let Some(nb) = n_pade_bal {
        let (m_p, l_p) = build_ml(nb);
        if let Some((val, p_hat, q_hat)) = eea_pade_balanced_at(fp, &m_p, &l_p, nb, 0) {
            val == target && p_hat.mul(fp, den_true) == q_hat.mul(fp, num_true)
        } else {
            false
        }
    } else {
        true
    };

    (n_poly, n_pade_bal, n_pade_opt, cross_product_exact)
}

fn shifted_jet_bm_count(
    fp: Fp,
    jet: &[u64],
    t_base: u64,
    target: u64,
) -> (Option<usize>, Option<usize>) {
    let eval_pt = fp.neg(t_base); // u = -t_base corresponds to t = t_base + u = 0
    let max_n = jet.len();

    let make_u_pow_and_g = |n: usize| -> (Poly, Poly) {
        let mut u_n = vec![0u64; n + 1];
        u_n[n] = 1;
        let mod_p = Poly { coeffs: u_n };
        let g_p = Poly::from_vec(fp, jet[..n].to_vec());
        (mod_p, g_p)
    };

    let n_bm_bal = find_exact_plateau_n_min(max_n, |n| {
        let (mod_p, g_p) = make_u_pow_and_g(n);
        matches!(eea_pade_balanced_at(fp, &mod_p, &g_p, n, eval_pt), Some((val, _, ref v))
            if val == target && v.coeff0() != 0)
    });

    let n_bm_opt = find_exact_plateau_n_min(max_n, |n| {
        let (mod_p, g_p) = make_u_pow_and_g(n);
        eea_pade_canonical_splits_match(fp, &mod_p, &g_p, n, eval_pt, target, true)
    });

    (n_bm_bal, n_bm_opt)
}

// ── Regression & cell measurement ───────────────────────────────────────────

#[derive(Clone, Copy, Debug)]
struct OlsFit {
    slope: f64,
    intercept: f64,
    r2: f64,
    n_pts: usize,
}

fn fit_log_log(xs: &[usize], ys: &[usize]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let lx: Vec<f64> = xs.iter().map(|&x| (x as f64).ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|&y| (y as f64).ln()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in lx.iter().zip(ly.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let r2 = if syy == 0.0 {
        1.0
    } else {
        (sxy * sxy) / (sxx * syy)
    };
    OlsFit {
        slope,
        intercept,
        r2,
        n_pts: xs.len(),
    }
}

#[derive(Clone, Debug)]
struct ArmMetrics {
    deg_num: usize,
    deg_den: usize,
    theory_n_min: usize,
    direct_t0: u64,
    sym_t0: u64,
    group_law_t0: Option<u64>,
    n_poly_mp: Option<usize>,
    n_pade_mp_bal: Option<usize>,
    n_pade_mp_opt: Option<usize>,
    mp_field_exhausted: bool,
    n_bm_bal: usize,
    n_bm_opt: usize,
    parity_ok: bool,
}

#[derive(Clone, Debug)]
struct CellRecord {
    p: u64,
    rep: usize,
    y: usize,
    valid_pool_size: usize,
    deg_w_y: usize,
    arm_a: ArmMetrics,
    arm_b: ArmMetrics,
    arm_c: ArmMetrics,
}

#[derive(Clone, Debug)]
struct ReplicateSummary {
    p: u64,
    rep: usize,
    section_preserving: bool,
    a0: u64,
    b0: u64,
    x0: u64,
    y0: u64,
    c: u64,
    t_base: u64,
    valid_pool_size: usize,
    positive_control_n_pade: usize,
    negative_control_false_plateau: bool,
    slope_deg_w_y: OlsFit,
    slope_arm_a_poly: OlsFit,
    slope_arm_a_pade_opt: OlsFit,
    slope_arm_a_pade_bal: OlsFit,
    slope_arm_b_bm_bal: OlsFit,
    slope_arm_b_mp_pade: Option<OlsFit>,
    slope_arm_c_bm_bal: OlsFit,
}

fn measure_replicate(p: u64, rep: usize) -> (ReplicateSummary, Vec<CellRecord>) {
    let inst = select_pencil_instance(p, rep);
    let fp = inst.fp;
    let max_y = *Y_GRID.last().unwrap();

    // Direct E_0 net evaluation and affine Weierstrass group-law cross-check.
    let net0 = ScalarNetEval::compute(&inst, 0, max_y + 3).expect("valid E_0 net");
    let mut group_x = vec![0u64; max_y + 1];
    let base_pt = Some((inst.x0, inst.y0));
    let mut acc_pt = None;
    for (v, gx_slot) in group_x.iter_mut().enumerate().skip(1) {
        acc_pt = ec_add_short(fp, inst.a0, acc_pt, base_pt);
        let (xv, _) = acc_pt.expect("point order > 64");
        *gx_slot = xv;
        let net_xv = fp.mul(net0.x_reg(v as isize), fp.inv(net0.w_sq(v as isize)));
        assert_eq!(net_xv, xv, "group-law x([v]P_0) mismatch at p={p}, v={v}");
    }

    // Symbolic F_p[t] division-polynomial net up to max_y + 3.
    let sym = SymbolicNet::compute(&inst, max_y + 3);

    // Precompute scalar multipoint evaluations across all valid nodes in F_p \ {0}.
    let pool_len = inst.valid_nodes.len();
    let mut node_nets = Vec::with_capacity(pool_len);
    for &tk in &inst.valid_nodes {
        node_nets.push(
            ScalarNetEval::compute(&inst, tk, max_y + 3)
                .expect("valid_nodes pre-filtered smooth non-pole"),
        );
    }

    // Positive control: synthetic rational (1 + 2t + 3t^2) / (1 + 5t + 7t^2), exact N_pade = 5.
    let pos_num = Poly::from_vec(fp, vec![1, 2, 3]);
    let pos_den = Poly::from_vec(fp, vec![1, 5, 7]);
    let mut pos_nodes = Vec::with_capacity(40);
    let mut pos_vals = Vec::with_capacity(40);
    for &tk in &inst.valid_nodes {
        let d = pos_den.eval(fp, tk);
        if d != 0 {
            pos_nodes.push(tk);
            pos_vals.push(fp.mul(pos_num.eval(fp, tk), fp.inv(d)));
            if pos_nodes.len() == 40 {
                break;
            }
        }
    }
    let pos_target = fp.mul(pos_num.eval(fp, 0), fp.inv(pos_den.eval(fp, 0)));
    let (_, pos_nbal, _, pos_exact) =
        multipoint_pade_counts(fp, &pos_nodes, &pos_vals, pos_target, &pos_num, &pos_den, 32);
    assert!(pos_exact);
    let positive_control_n_pade = pos_nbal.expect("positive control must recover");

    // Negative control: pseudo-random y_k stream over first 120 nodes must not exhibit an 8-point plateau.
    let mut neg_rng = SplitMix64::new(ROOT_SEED ^ 0xDEAD_BEEF_CAFE_F00D ^ (p * 17 + rep as u64));
    let neg_cap = 120.min(pool_len);
    let neg_vals: Vec<u64> = (0..neg_cap).map(|_| neg_rng.next_range(p)).collect();
    let neg_target = neg_rng.next_range(p);
    let mut neg_interp = IncrementalInterpolator::new(fp);
    neg_interp.extend_to(&inst.valid_nodes[..neg_cap], &neg_vals, neg_cap);
    let neg_poly_hit = find_lagrange_n_min(&neg_interp.lagrange_at_zero, neg_target).is_some();
    let mut neg_ml = Vec::with_capacity(neg_cap + 1);
    neg_ml.push((Poly::constant(fp, 1), Poly::zero()));
    {
        let mut sub = IncrementalInterpolator::new(fp);
        for n in 1..=neg_cap {
            sub.extend_to(&inst.valid_nodes[..neg_cap], &neg_vals, n);
            neg_ml.push((sub.m_poly.clone(), sub.l_poly.clone()));
        }
    }
    let neg_pade_hit = (1..=(neg_cap - STABILITY_WINDOW + 1)).any(|start| {
        (start..start + STABILITY_WINDOW).all(|n| {
            let (ref m_p, ref l_p) = neg_ml[n];
            matches!(eea_pade_balanced_at(fp, m_p, l_p, n, 0), Some((v, _, _)) if v == neg_target)
        })
    });
    let negative_control_false_plateau = neg_poly_hit || neg_pade_hit;

    // Max jet length needed across all Y (for Y=32 Arm B, deg_num + deg_den + 1 <= 9505; +32 margin = 9540).
    let max_jet_len = 9600usize;
    let series_net = SeriesNet::compute(&inst, max_y + 3, max_jet_len);

    let mut cells = Vec::with_capacity(Y_GRID.len());
    for &y in &Y_GRID {
        let deg_w_y = sym.bw[y].deg();

        // ── Arm A: denominator-cleared regularised polynomial sum ──
        let (num_a, den_a) = sym.arm_a_rational(y, inst.section_preserving);
        let deg_num_a = num_a.deg();
        let deg_den_a = den_a.deg();
        let theory_a = deg_num_a + deg_den_a + 1;
        let direct_a = net0.eval_arm_a(y, inst.section_preserving);
        let sym_a = fp.mul(num_a.eval(fp, 0), fp.inv(den_a.eval(fp, 0)));
        let vals_a: Vec<u64> = node_nets
            .iter()
            .map(|nn| nn.eval_arm_a(y, inst.section_preserving))
            .collect();
        let scan_cap_a = (2 * deg_num_a + 24).min(pool_len);
        let (n_poly_a, n_pade_bal_a, n_pade_opt_a, exact_a) = multipoint_pade_counts(
            fp,
            &inst.valid_nodes,
            &vals_a,
            direct_a,
            &num_a,
            &den_a,
            scan_cap_a,
        );
        let jet_len_a = (2 * deg_num_a + 24).min(max_jet_len);
        let jet_a = series_net.arm_a_jet(y, inst.section_preserving);
        let (bm_bal_a, bm_opt_a) =
            shifted_jet_bm_count(fp, &jet_a[..jet_len_a], inst.t_base, direct_a);
        let n_bm_bal_a = bm_bal_a.expect("Arm A shifted-jet balanced Padé must recover");
        let n_bm_opt_a = bm_opt_a.expect("Arm A shifted-jet optimal Padé must recover");
        let parity_a = direct_a == sym_a
            && exact_a
            && n_poly_a == Some(theory_a)
            && n_pade_opt_a == Some(theory_a)
            && n_bm_opt_a == theory_a;

        let arm_a = ArmMetrics {
            deg_num: deg_num_a,
            deg_den: deg_den_a,
            theory_n_min: theory_a,
            direct_t0: direct_a,
            sym_t0: sym_a,
            group_law_t0: None,
            n_poly_mp: n_poly_a,
            n_pade_mp_bal: n_pade_bal_a,
            n_pade_mp_opt: n_pade_opt_a,
            mp_field_exhausted: theory_a > pool_len,
            n_bm_bal: n_bm_bal_a,
            n_bm_opt: n_bm_opt_a,
            parity_ok: parity_a,
        };

        // ── Arm B: un-cleared rational elliptic-net quotient sum ──
        let (num_b, den_b) = sym.arm_b_rational(y);
        let deg_num_b = num_b.deg();
        let deg_den_b = den_b.deg();
        let theory_b = deg_num_b + deg_den_b + 1;
        let direct_b = net0.eval_arm_b(y).expect("no pole at t=0");
        let sym_b = fp.mul(num_b.eval(fp, 0), fp.inv(den_b.eval(fp, 0)));
        let mut gl_b = 0u64;
        for &gx in group_x.iter().take(y + 1).skip(1) {
            gl_b = fp.add(gl_b, fp.mul(2, fp.sub(inst.x0, gx)));
        }
        let exhausted_b = theory_b + STABILITY_WINDOW > pool_len;
        let (n_poly_b, n_pade_bal_b, n_pade_opt_b, exact_b) = if !exhausted_b {
            let vals_b: Vec<u64> = node_nets
                .iter()
                .map(|nn| nn.eval_arm_b(y).expect("valid_nodes non-pole"))
                .collect();
            // Run Lagrange over the full pool (up to min(pool_len, theory_b + 32)) to test polynomial failure too.
            let scan_cap_b = (theory_b + 24).min(pool_len);
            multipoint_pade_counts(
                fp,
                &inst.valid_nodes,
                &vals_b,
                direct_b,
                &num_b,
                &den_b,
                scan_cap_b,
            )
        } else {
            // Still check Lagrange over the entire available pool to verify no O(Y) polynomial shortcut exists.
            let vals_b: Vec<u64> = node_nets
                .iter()
                .map(|nn| nn.eval_arm_b(y).expect("valid_nodes non-pole"))
                .collect();
            let mut interp = IncrementalInterpolator::new(fp);
            interp.extend_to(&inst.valid_nodes, &vals_b, pool_len);
            let np = find_lagrange_n_min(&interp.lagrange_at_zero, direct_b);
            (np, None, None, true)
        };
        let jet_len_b = (theory_b + 24).min(max_jet_len);
        let jet_b = series_net.arm_b_jet(y);
        let (bm_bal_b, bm_opt_b) =
            shifted_jet_bm_count(fp, &jet_b[..jet_len_b], inst.t_base, direct_b);
        let n_bm_bal_b = bm_bal_b.expect("Arm B shifted-jet balanced Padé must recover");
        let n_bm_opt_b = bm_opt_b.expect("Arm B shifted-jet optimal Padé must recover");
        let theory_diag_b = (2 * deg_num_b).max(2 * deg_den_b + 1);
        let parity_b = direct_b == sym_b
            && direct_b == gl_b
            && exact_b
            && n_bm_opt_b == theory_b
            && n_bm_bal_b == theory_diag_b
            && (exhausted_b
                || (n_pade_opt_b == Some(theory_b) && n_pade_bal_b == Some(theory_diag_b)));

        let arm_b = ArmMetrics {
            deg_num: deg_num_b,
            deg_den: deg_den_b,
            theory_n_min: theory_b,
            direct_t0: direct_b,
            sym_t0: sym_b,
            group_law_t0: Some(gl_b),
            n_poly_mp: n_poly_b,
            n_pade_mp_bal: n_pade_bal_b,
            n_pade_mp_opt: n_pade_opt_b,
            mp_field_exhausted: exhausted_b,
            n_bm_bal: n_bm_bal_b,
            n_bm_opt: n_bm_opt_b,
            parity_ok: parity_b,
        };

        // ── Arm C: single-term rational quotient at v = Y ──
        let (num_c, den_c) = sym.arm_c_rational(y);
        let deg_num_c = num_c.deg();
        let deg_den_c = den_c.deg();
        let theory_c = deg_num_c + deg_den_c + 1;
        let direct_c = net0.eval_arm_c(y).expect("no pole at t=0");
        let sym_c = fp.mul(num_c.eval(fp, 0), fp.inv(den_c.eval(fp, 0)));
        let gl_c = fp.sub(inst.x0, group_x[y]);
        let exhausted_c = theory_c + STABILITY_WINDOW > pool_len;
        let (n_poly_c, n_pade_bal_c, n_pade_opt_c, exact_c) = if !exhausted_c {
            let vals_c: Vec<u64> = node_nets
                .iter()
                .map(|nn| nn.eval_arm_c(y).expect("valid_nodes non-pole"))
                .collect();
            let scan_cap_c = (theory_c + 24).min(pool_len);
            multipoint_pade_counts(
                fp,
                &inst.valid_nodes,
                &vals_c,
                direct_c,
                &num_c,
                &den_c,
                scan_cap_c,
            )
        } else {
            (None, None, None, true)
        };
        let jet_len_c = (theory_c + 24).min(max_jet_len);
        let jet_c = series_net.arm_c_jet(y);
        let (bm_bal_c, bm_opt_c) =
            shifted_jet_bm_count(fp, &jet_c[..jet_len_c], inst.t_base, direct_c);
        let n_bm_bal_c = bm_bal_c.expect("Arm C shifted-jet balanced Padé must recover");
        let n_bm_opt_c = bm_opt_c.expect("Arm C shifted-jet optimal Padé must recover");
        let theory_diag_c = (2 * deg_num_c).max(2 * deg_den_c + 1);
        let parity_c = direct_c == sym_c
            && direct_c == gl_c
            && exact_c
            && n_bm_opt_c == theory_c
            && n_bm_bal_c == theory_diag_c
            && (exhausted_c
                || (n_pade_opt_c == Some(theory_c) && n_pade_bal_c == Some(theory_diag_c)));

        let arm_c = ArmMetrics {
            deg_num: deg_num_c,
            deg_den: deg_den_c,
            theory_n_min: theory_c,
            direct_t0: direct_c,
            sym_t0: sym_c,
            group_law_t0: Some(gl_c),
            n_poly_mp: n_poly_c,
            n_pade_mp_bal: n_pade_bal_c,
            n_pade_mp_opt: n_pade_opt_c,
            mp_field_exhausted: exhausted_c,
            n_bm_bal: n_bm_bal_c,
            n_bm_opt: n_bm_opt_c,
            parity_ok: parity_c,
        };

        cells.push(CellRecord {
            p,
            rep,
            y,
            valid_pool_size: pool_len,
            deg_w_y,
            arm_a,
            arm_b,
            arm_c,
        });
    }

    let fit_cells: Vec<&CellRecord> = cells.iter().filter(|c| c.y >= SLOPE_Y_MIN).collect();
    let ys: Vec<usize> = fit_cells.iter().map(|c| c.y).collect();
    let slope_deg_w_y = fit_log_log(
        &ys,
        &fit_cells.iter().map(|c| c.deg_w_y).collect::<Vec<_>>(),
    );
    let slope_arm_a_poly = fit_log_log(
        &ys,
        &fit_cells
            .iter()
            .map(|c| c.arm_a.n_poly_mp.unwrap())
            .collect::<Vec<_>>(),
    );
    let slope_arm_a_pade_opt = fit_log_log(
        &ys,
        &fit_cells
            .iter()
            .map(|c| c.arm_a.n_pade_mp_opt.unwrap())
            .collect::<Vec<_>>(),
    );
    let slope_arm_a_pade_bal = fit_log_log(
        &ys,
        &fit_cells
            .iter()
            .map(|c| c.arm_a.n_bm_bal)
            .collect::<Vec<_>>(),
    );
    let slope_arm_b_bm_bal = fit_log_log(
        &ys,
        &fit_cells
            .iter()
            .map(|c| c.arm_b.n_bm_opt)
            .collect::<Vec<_>>(),
    );
    let slope_arm_b_mp_pade = if fit_cells.iter().all(|c| c.arm_b.n_pade_mp_opt.is_some()) {
        Some(fit_log_log(
            &ys,
            &fit_cells
                .iter()
                .map(|c| c.arm_b.n_pade_mp_opt.unwrap())
                .collect::<Vec<_>>(),
        ))
    } else {
        None
    };
    let slope_arm_c_bm_bal = fit_log_log(
        &ys,
        &fit_cells
            .iter()
            .map(|c| c.arm_c.n_bm_opt)
            .collect::<Vec<_>>(),
    );

    let summary = ReplicateSummary {
        p,
        rep,
        section_preserving: inst.section_preserving,
        a0: inst.a0,
        b0: inst.b0,
        x0: inst.x0,
        y0: inst.y0,
        c: inst.c,
        t_base: inst.t_base,
        valid_pool_size: pool_len,
        positive_control_n_pade,
        negative_control_false_plateau,
        slope_deg_w_y,
        slope_arm_a_poly,
        slope_arm_a_pade_opt,
        slope_arm_a_pade_bal,
        slope_arm_b_bm_bal,
        slope_arm_b_mp_pade,
        slope_arm_c_bm_bal,
    };

    (summary, cells)
}

// ── JSON serialization (zero external dependencies) ─────────────────────────

fn opt_usize_json(v: Option<usize>) -> String {
    match v {
        Some(n) => n.to_string(),
        None => "null".to_string(),
    }
}

fn opt_u64_json(v: Option<u64>) -> String {
    match v {
        Some(n) => n.to_string(),
        None => "null".to_string(),
    }
}

fn ols_json(f: OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"n_pts\": {}}}",
        f.slope, f.intercept, f.r2, f.n_pts
    )
}

fn arm_json(a: &ArmMetrics) -> String {
    format!(
        "{{\"deg_num\": {}, \"deg_den\": {}, \"theory_n_min\": {}, \"direct_t0\": {}, \"sym_t0\": {}, \"group_law_t0\": {}, \"n_poly_mp\": {}, \"n_pade_mp_bal\": {}, \"n_pade_mp_opt\": {}, \"mp_field_exhausted\": {}, \"n_bm_bal\": {}, \"n_bm_opt\": {}, \"parity_ok\": {}}}",
        a.deg_num,
        a.deg_den,
        a.theory_n_min,
        a.direct_t0,
        a.sym_t0,
        opt_u64_json(a.group_law_t0),
        opt_usize_json(a.n_poly_mp),
        opt_usize_json(a.n_pade_mp_bal),
        opt_usize_json(a.n_pade_mp_opt),
        a.mp_field_exhausted,
        a.n_bm_bal,
        a.n_bm_opt,
        a.parity_ok
    )
}

fn format_full_json(
    wall_s: f64,
    summaries: &[ReplicateSummary],
    cells: &[CellRecord],
) -> String {
    let all_parity = cells
        .iter()
        .all(|c| c.arm_a.parity_ok && c.arm_b.parity_ok && c.arm_c.parity_ok);
    let pos_ok = summaries.iter().all(|s| s.positive_control_n_pade == 5);
    let neg_ok = summaries.iter().all(|s| !s.negative_control_false_plateau);

    let p2_ok = summaries.iter().all(|s| {
        (1.85..=2.15).contains(&s.slope_deg_w_y.slope)
            && (1.85..=2.15).contains(&s.slope_arm_c_bm_bal.slope)
    });
    let p3_arm_a_ok = summaries.iter().all(|s| {
        s.slope_arm_a_poly.slope >= 1.80 && s.slope_arm_a_pade_opt.slope >= 1.80
    });
    let p3_arm_b_ok = summaries.iter().all(|s| {
        s.slope_arm_b_bm_bal.slope >= 1.80
            && s.slope_arm_b_mp_pade
                .is_none_or(|fit| fit.slope >= 1.80)
    });

    // Check A/A max slope gap across primes.
    let mut max_aa_gap = 0.0f64;
    for &p in &PRIMES {
        let s0 = summaries.iter().find(|s| s.p == p && s.rep == 0).unwrap();
        let s1 = summaries.iter().find(|s| s.p == p && s.rep == 1).unwrap();
        for (a, b) in [
            (s0.slope_deg_w_y.slope, s1.slope_deg_w_y.slope),
            (s0.slope_arm_a_poly.slope, s1.slope_arm_a_poly.slope),
            (s0.slope_arm_b_bm_bal.slope, s1.slope_arm_b_bm_bal.slope),
            (s0.slope_arm_c_bm_bal.slope, s1.slope_arm_c_bm_bal.slope),
        ] {
            max_aa_gap = max_aa_gap.max((a - b).abs());
        }
    }

    // Falsifier: any N_pade or N_poly slope <= 1.25 across Y=8..32 on >= 2 primes.
    let mut falsifier_primes = 0usize;
    for &p in &PRIMES {
        let hit = summaries
            .iter()
            .filter(|s| s.p == p)
            .any(|s| {
                s.slope_arm_a_poly.slope <= 1.25
                    || s.slope_arm_a_pade_opt.slope <= 1.25
                    || s.slope_arm_b_bm_bal.slope <= 1.25
                    || s.slope_arm_b_mp_pade
                        .is_some_and(|fit| fit.slope <= 1.25)
            });
        if hit {
            falsifier_primes += 1;
        }
    }
    let falsifier_fired = falsifier_primes >= 2;

    let min_arm_a_slope = summaries
        .iter()
        .map(|s| s.slope_arm_a_pade_opt.slope)
        .fold(f64::INFINITY, f64::min);
    let min_arm_b_slope = summaries
        .iter()
        .map(|s| s.slope_arm_b_bm_bal.slope)
        .fold(f64::INFINITY, f64::min);
    let mean_w_slope =
        summaries.iter().map(|s| s.slope_deg_w_y.slope).sum::<f64>() / (summaries.len() as f64);
    let mean_arm_a_slope = summaries
        .iter()
        .map(|s| s.slope_arm_a_pade_opt.slope)
        .sum::<f64>()
        / (summaries.len() as f64);
    let mean_arm_b_slope = summaries
        .iter()
        .map(|s| s.slope_arm_b_bm_bal.slope)
        .sum::<f64>()
        / (summaries.len() as f64);
    let mean_arm_c_slope = summaries
        .iter()
        .map(|s| s.slope_arm_c_bm_bal.slope)
        .sum::<f64>()
        / (summaries.len() as f64);

    let mut out = String::with_capacity(32768);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"ZS4-PADE-NODE-DEGREE-20261221\",\n");
    out.push_str(&format!("  \"root_seed\": {},\n", ROOT_SEED));
    out.push_str(&format!("  \"wall_s\": {:.4},\n", wall_s));
    out.push_str(&format!("  \"total_cells\": {},\n", cells.len()));
    out.push_str(&format!("  \"p1_all_parity_exact\": {},\n", all_parity));
    out.push_str(&format!("  \"p2_single_term_quadratic\": {},\n", p2_ok));
    out.push_str(&format!("  \"p3_arm_a_at_least_quadratic\": {},\n", p3_arm_a_ok));
    out.push_str(&format!("  \"p3_arm_b_at_least_quadratic\": {},\n", p3_arm_b_ok));
    out.push_str(&format!("  \"p4_positive_control_ok\": {},\n", pos_ok));
    out.push_str(&format!("  \"p4_negative_control_ok\": {},\n", neg_ok));
    out.push_str(&format!("  \"max_aa_slope_gap\": {:.6},\n", max_aa_gap));
    out.push_str(&format!("  \"falsifier_fired\": {},\n", falsifier_fired));
    out.push_str(&format!("  \"mean_deg_w_y_slope\": {:.6},\n", mean_w_slope));
    out.push_str(&format!("  \"mean_arm_a_pade_opt_slope\": {:.6},\n", mean_arm_a_slope));
    out.push_str(&format!("  \"mean_arm_b_pade_slope\": {:.6},\n", mean_arm_b_slope));
    out.push_str(&format!("  \"mean_arm_c_single_quot_slope\": {:.6},\n", mean_arm_c_slope));
    out.push_str(&format!("  \"min_arm_a_pade_opt_slope\": {:.6},\n", min_arm_a_slope));
    out.push_str(&format!("  \"min_arm_b_pade_slope\": {:.6},\n", min_arm_b_slope));

    out.push_str("  \"replicates\": [\n");
    for (idx, s) in summaries.iter().enumerate() {
        let mp_fit_str = match s.slope_arm_b_mp_pade {
            Some(fit) => ols_json(fit),
            None => "null".to_string(),
        };
        out.push_str(&format!(
            "    {{\"p\": {}, \"rep\": {}, \"section_preserving\": {}, \"a0\": {}, \"b0\": {}, \"x0\": {}, \"y0\": {}, \"c\": {}, \"t_base\": {}, \"valid_pool_size\": {}, \"positive_control_n_pade\": {}, \"negative_control_false_plateau\": {}, \"slope_deg_w_y\": {}, \"slope_arm_a_poly\": {}, \"slope_arm_a_pade_opt\": {}, \"slope_arm_a_pade_bal\": {}, \"slope_arm_b_bm_bal\": {}, \"slope_arm_b_mp_pade\": {}, \"slope_arm_c_bm_bal\": {}}}",
            s.p,
            s.rep,
            s.section_preserving,
            s.a0,
            s.b0,
            s.x0,
            s.y0,
            s.c,
            s.t_base,
            s.valid_pool_size,
            s.positive_control_n_pade,
            s.negative_control_false_plateau,
            ols_json(s.slope_deg_w_y),
            ols_json(s.slope_arm_a_poly),
            ols_json(s.slope_arm_a_pade_opt),
            ols_json(s.slope_arm_a_pade_bal),
            ols_json(s.slope_arm_b_bm_bal),
            mp_fit_str,
            ols_json(s.slope_arm_c_bm_bal),
        ));
        if idx + 1 < summaries.len() {
            out.push(',');
        }
        out.push('\n');
    }
    out.push_str("  ],\n");

    out.push_str("  \"cells\": [\n");
    for (idx, c) in cells.iter().enumerate() {
        out.push_str(&format!(
            "    {{\"p\": {}, \"rep\": {}, \"y\": {}, \"valid_pool_size\": {}, \"deg_w_y\": {}, \"arm_a\": {}, \"arm_b\": {}, \"arm_c\": {}}}",
            c.p,
            c.rep,
            c.y,
            c.valid_pool_size,
            c.deg_w_y,
            arm_json(&c.arm_a),
            arm_json(&c.arm_b),
            arm_json(&c.arm_c),
        ));
        if idx + 1 < cells.len() {
            out.push(',');
        }
        out.push('\n');
    }
    out.push_str("  ]\n}\n");
    out
}

/// Otto harness execution mode (`--otto`): reads `OTTO_ARM`, `OTTO_SEED`, `OTTO_METRICS`,
/// maps `seed in {0, 1, 2}` to `p in {1009, 4099, 16411}`, and emits integer metrics:
/// - `baseline-single-rep0`: single-term rational quotient `q_t(Y)` on `rep = 0` (`Theta(Y^2)` baseline).
/// - `aa-single-rep1`: single-term rational quotient `q_t(Y)` on `rep = 1` (A/A negative control vs `rep = 0`).
/// - `summed-rat-pade`: summed rational elliptic-net sphere/ball sum `S_Y^{(rat)}(t)` on `rep = 0` (testing LCM inflation vs `O(Y)` collapse).
/// - `cleared-poly-omega`: Zhang cleared-denominator regularised sum `S_Y^{(poly)}(t)` on `rep = 0`.
fn run_otto_mode() {
    let arm = env::var("OTTO_ARM").expect("OTTO_ARM env required in --otto mode");
    let seed: usize = env::var("OTTO_SEED")
        .expect("OTTO_SEED env required in --otto mode")
        .parse()
        .expect("OTTO_SEED integer");
    let metrics_path = env::var("OTTO_METRICS").expect("OTTO_METRICS env required in --otto mode");
    let p = PRIMES[seed % PRIMES.len()];
    let rep = if arm == "aa-single-rep1" { 1 } else { 0 };
    let (summary, cells) = measure_replicate(p, rep);

    let (slope_milli, n_y16, n_y32, total_nodes_grid) = match arm.as_str() {
        "baseline-single-rep0" | "aa-single-rep1" => {
            let s = (summary.slope_arm_c_bm_bal.slope * 1_000_000.0).round() as i64;
            let n16 = cells.iter().find(|c| c.y == 16).unwrap().arm_c.n_bm_opt as i64;
            let n32 = cells.iter().find(|c| c.y == 32).unwrap().arm_c.n_bm_opt as i64;
            let tot: i64 = cells.iter().map(|c| c.arm_c.n_bm_opt as i64).sum();
            (s, n16, n32, tot)
        }
        "summed-rat-pade" => {
            let s = (summary.slope_arm_b_bm_bal.slope * 1_000_000.0).round() as i64;
            let n16 = cells.iter().find(|c| c.y == 16).unwrap().arm_b.n_bm_opt as i64;
            let n32 = cells.iter().find(|c| c.y == 32).unwrap().arm_b.n_bm_opt as i64;
            let tot: i64 = cells.iter().map(|c| c.arm_b.n_bm_opt as i64).sum();
            (s, n16, n32, tot)
        }
        "cleared-poly-omega" => {
            let s = (summary.slope_arm_a_pade_opt.slope * 1_000_000.0).round() as i64;
            let n16 = cells.iter().find(|c| c.y == 16).unwrap().arm_a.n_bm_opt as i64;
            let n32 = cells.iter().find(|c| c.y == 32).unwrap().arm_a.n_bm_opt as i64;
            let tot: i64 = cells.iter().map(|c| c.arm_a.n_bm_opt as i64).sum();
            (s, n16, n32, tot)
        }
        other => panic!("unknown OTTO_ARM: {other}"),
    };

    let parity_mismatches: i64 = cells
        .iter()
        .map(|c| {
            i64::from(!c.arm_a.parity_ok)
                + i64::from(!c.arm_b.parity_ok)
                + i64::from(!c.arm_c.parity_ok)
        })
        .sum();
    assert_eq!(parity_mismatches, 0, "P1 parity mismatch in Otto run");

    let json = format!(
        "{{\"n_pade_grid_sum\":{},\"n_pade_y16\":{},\"n_pade_y32\":{},\"parity_mismatches\":{},\"slope_ppm\":{}}}\n",
        total_nodes_grid, n_y16, n_y32, parity_mismatches, slope_milli
    );
    fs::write(metrics_path, json).expect("write OTTO_METRICS");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.iter().any(|a| a == "--otto") {
        run_otto_mode();
        return;
    }

    let mut out_path: Option<String> = None;
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" {
            out_path = Some(args.get(i + 1).expect("--out requires path").clone());
            i += 2;
        } else {
            panic!("unknown argument: {}", args[i]);
        }
    }

    let t0 = Instant::now();
    let mut summaries = Vec::new();
    let mut all_cells = Vec::new();
    for &p in &PRIMES {
        for rep in 0..2 {
            let (sum, cells) = measure_replicate(p, rep);
            summaries.push(sum);
            all_cells.extend(cells);
        }
    }
    let wall_s = t0.elapsed().as_secs_f64();
    let json = format_full_json(wall_s, &summaries, &all_cells);

    if let Some(path) = out_path {
        fs::write(&path, &json).expect("failed writing output JSON");
        println!(
            "ZS4-PADE-NODE-DEGREE completed {} cells in {:.3}s -> {}",
            all_cells.len(),
            wall_s,
            path
        );
    } else {
        print!("{json}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn poly_gcd_and_rational_reduction_exact() {
        let fp = Fp::new(1009);
        // (t + 3)(2t + 5) / ((t + 3)(7t + 11)) -> (2t + 5)/(7t + 11) monic
        let common = Poly::from_vec(fp, vec![3, 1]);
        let num = common.mul(fp, &Poly::from_vec(fp, vec![5, 2]));
        let den = common.mul(fp, &Poly::from_vec(fp, vec![11, 7]));
        let (rn, rd) = reduce_rational(fp, &num, &den);
        assert_eq!(rn.deg(), 1);
        assert_eq!(rd.deg(), 1);
        let inv7 = fp.inv(7);
        assert_eq!(rn, Poly::from_vec(fp, vec![fp.mul(5, inv7), fp.mul(2, inv7)]));
        assert_eq!(rd, Poly::from_vec(fp, vec![fp.mul(11, inv7), 1]));
    }

    #[test]
    fn elliptic_net_matches_weierstrass_group_law_across_primes() {
        for &p in &PRIMES {
            for rep in 0..2 {
                let inst = select_pencil_instance(p, rep);
                let fp = inst.fp;
                let net0 = ScalarNetEval::compute(&inst, 0, 20).unwrap();
                let mut cur = None;
                let base = Some((inst.x0, inst.y0));
                for v in 1..=16 {
                    cur = ec_add_short(fp, inst.a0, cur, base);
                    let (xv, _) = cur.unwrap();
                    let net_x = fp.mul(net0.x_reg(v as isize), fp.inv(net0.w_sq(v as isize)));
                    assert_eq!(net_x, xv);
                }
            }
        }
    }

    #[test]
    fn cauchy_pade_and_lagrange_exact_on_known_degrees() {
        let fp = Fp::new(1009);
        // Degree-6 polynomial: Lagrange needs 7, optimal-split Padé needs 7, diagonal (n/2) Padé needs 12.
        let poly6 = Poly::from_vec(fp, vec![9, 4, 7, 2, 11, 5, 3]);
        let one = Poly::constant(fp, 1);
        let nodes: Vec<u64> = (1..=40).collect();
        let vals: Vec<u64> = nodes.iter().map(|&t| poly6.eval(fp, t)).collect();
        let (np, nbal, nopt, exact) =
            multipoint_pade_counts(fp, &nodes, &vals, poly6.eval(fp, 0), &poly6, &one, 30);
        assert!(exact);
        assert_eq!(np, Some(7));
        assert_eq!(nopt, Some(7));
        assert_eq!(nbal, Some(12));

        // Rational (3, 3): N_pade = 3 + 3 + 1 = 7, Lagrange fails on 30 points.
        let rnum = Poly::from_vec(fp, vec![4, 1, 9, 2]);
        let rden = Poly::from_vec(fp, vec![1, 6, 3, 5]);
        let mut rnodes = Vec::new();
        let mut rvals = Vec::new();
        for t in 1..80u64 {
            let d = rden.eval(fp, t);
            if d != 0 {
                rnodes.push(t);
                rvals.push(fp.mul(rnum.eval(fp, t), fp.inv(d)));
            }
        }
        let target = fp.mul(rnum.eval(fp, 0), fp.inv(rden.eval(fp, 0)));
        let (np_r, nbal_r, nopt_r, exact_r) =
            multipoint_pade_counts(fp, &rnodes, &rvals, target, &rnum, &rden, 40);
        assert!(exact_r);
        assert_eq!(np_r, None);
        assert_eq!(nbal_r, Some(7));
        assert_eq!(nopt_r, Some(7));
    }

    #[test]
    fn small_grid_symbolic_and_multipoint_parity() {
        let inst = select_pencil_instance(1009, 0);
        let fp = inst.fp;
        let sym = SymbolicNet::compute(&inst, 12);
        let net0 = ScalarNetEval::compute(&inst, 0, 12).unwrap();
        let (num_b, den_b) = sym.arm_b_rational(6);
        assert_eq!(num_b.deg(), 36);
        assert_eq!(den_b.deg(), 34);
        let direct = net0.eval_arm_b(6).unwrap();
        let sym_v = fp.mul(num_b.eval(fp, 0), fp.inv(den_b.eval(fp, 0)));
        assert_eq!(direct, sym_v);
    }
}
