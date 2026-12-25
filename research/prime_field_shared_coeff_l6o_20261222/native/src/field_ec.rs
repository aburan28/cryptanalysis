use std::fmt;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounts {
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
    pub fr_mul: u64,
    pub fr_inv: u64,
    pub table_ops: u64,
    pub f4_la_ops: u64,
}

impl OpCounts {
    pub fn ops30(&self) -> u64 {
        self.fp_mul
            + self.fp_sqr
            + self.fr_mul
            + 30 * (self.fp_inv + self.fr_inv)
            + self.table_ops
            + self.f4_la_ops
    }

    pub fn add_assign(&mut self, rhs: &OpCounts) {
        self.fp_mul += rhs.fp_mul;
        self.fp_sqr += rhs.fp_sqr;
        self.fp_inv += rhs.fp_inv;
        self.fr_mul += rhs.fr_mul;
        self.fr_inv += rhs.fr_inv;
        self.table_ops += rhs.table_ops;
        self.f4_la_ops += rhs.f4_la_ops;
    }
}

#[derive(Clone, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
    pub fn new(seed: u64) -> Self {
        Self {
            state: seed ^ 0x9E37_79B9_7F4A_7C15,
        }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn next_mod(&mut self, m: u64) -> u64 {
        debug_assert!(m > 0);
        self.next_u64() % m
    }

    pub fn next_nonzero_mod(&mut self, m: u64) -> u64 {
        debug_assert!(m > 1);
        1 + (self.next_u64() % (m - 1))
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { p - (b - a) }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64, ops: &mut OpCounts) -> u64 {
    ops.fp_mul += 1;
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn fp_mul_uncounted(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn fp_sqr(a: u64, p: u64, ops: &mut OpCounts) -> u64 {
    ops.fp_sqr += 1;
    ((a as u128 * a as u128) % (p as u128)) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64, ops: &mut OpCounts) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = fp_mul(acc, base, p, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_sqr(base, p, ops);
        }
    }
    acc
}

pub fn fp_pow_uncounted(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = fp_mul_uncounted(acc, base, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_mul_uncounted(base, base, p);
        }
    }
    acc
}

pub fn mod_inv_raw(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = a as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

#[inline]
pub fn fp_inv(a: u64, p: u64, ops: &mut OpCounts) -> Option<u64> {
    ops.fp_inv += 1;
    mod_inv_raw(a, p)
}

#[inline]
pub fn fr_mul(a: u64, b: u64, r: u64, ops: &mut OpCounts) -> u64 {
    ops.fr_mul += 1;
    ((a as u128 * b as u128) % (r as u128)) as u64
}

#[inline]
pub fn fr_inv(a: u64, r: u64, ops: &mut OpCounts) -> Option<u64> {
    ops.fr_inv += 1;
    mod_inv_raw(a, r)
}

/// Montgomery batched inversion over F_p (zeros left as 0).
pub fn fp_batch_inv(vals: &[u64], out: &mut [u64], p: u64, ops: &mut OpCounts) {
    debug_assert_eq!(vals.len(), out.len());
    let mut acc = 1u64;
    let mut nz_count = 0usize;
    for (i, &v) in vals.iter().enumerate() {
        out[i] = acc;
        if v != 0 {
            if nz_count > 0 {
                acc = fp_mul(acc, v, p, ops);
            } else {
                acc = v;
            }
            nz_count += 1;
        }
    }
    if nz_count == 0 {
        out.fill(0);
        return;
    }
    let mut inv_acc = fp_inv(acc, p, ops).expect("nonzero product mod prime p");
    let mut seen = 0usize;
    for i in (0..vals.len()).rev() {
        let v = vals[i];
        if v == 0 {
            out[i] = 0;
        } else {
            seen += 1;
            if seen == nz_count {
                out[i] = inv_acc;
            } else {
                let prefix = out[i];
                out[i] = fp_mul(inv_acc, prefix, p, ops);
                inv_acc = fp_mul(inv_acc, v, p, ops);
            }
        }
    }
}

/// Tonelli-Shanks square root mod prime p (returns canonical smaller root in [0, p/2]).
pub fn fp_sqrt(n: u64, p: u64, ops: &mut OpCounts) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if fp_pow(n, (p - 1) / 2, p, ops) != 1 {
        return None;
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while fp_pow(z, (p - 1) / 2, p, ops) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p, ops);
    let mut t = fp_pow(n, q, p, ops);
    let mut r = fp_pow(n, q.div_ceil(2), p, ops);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = fp_sqr(t, p, ops);
        while tmp != 1 {
            tmp = fp_sqr(tmp, p, ops);
            i += 1;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = fp_sqr(b, p, ops);
        }
        let b2 = fp_sqr(b, p, ops);
        m = i;
        c = b2;
        t = fp_mul(t, b2, p, ops);
        r = fp_mul(r, b, p, ops);
    }
    Some(r.min(p - r))
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
pub struct Pt {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl fmt::Debug for Pt {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.inf {
            write!(f, "O")
        } else {
            write!(f, "({}, {})", self.x, self.y)
        }
    }
}

impl Pt {
    pub const INF: Pt = Pt {
        x: 0,
        y: 0,
        inf: true,
    };

    pub fn affine(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub id: &'static str,
    pub p: u64,
    pub log2_p: f64,
    pub h_proth: u64,
    pub v2_p_minus_1: u32,
    pub g_fp: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub g: Pt,
    pub dp_bits: u32,
    pub panel3_coset_t: u32,
    pub mitm_t: u32,
}

impl Curve {
    #[inline]
    pub fn eval_w(&self, x: u64, ops: &mut OpCounts) -> u64 {
        let x2 = fp_sqr(x, self.p, ops);
        let x3 = fp_mul(x2, x, self.p, ops);
        let ax = fp_mul(self.a, x, self.p, ops);
        fp_add(fp_add(x3, ax, self.p), self.b, self.p)
    }

    pub fn on_curve(&self, pt: Pt) -> bool {
        if pt.inf {
            return true;
        }
        let mut ops = OpCounts::default();
        let lhs = fp_sqr(pt.y, self.p, &mut ops);
        let rhs = self.eval_w(pt.x, &mut ops);
        lhs == rhs
    }

    #[inline]
    pub fn neg(&self, pt: Pt) -> Pt {
        if pt.inf {
            Pt::INF
        } else {
            Pt::affine(pt.x, fp_neg(pt.y, self.p))
        }
    }

    pub fn double(&self, pt: Pt, ops: &mut OpCounts) -> Pt {
        if pt.inf || pt.y == 0 {
            return Pt::INF;
        }
        let p = self.p;
        let x2 = fp_sqr(pt.x, p, ops);
        let three_x2 = fp_add(fp_add(x2, x2, p), x2, p);
        let num = fp_add(three_x2, self.a, p);
        let den = fp_add(pt.y, pt.y, p);
        let inv_den = fp_inv(den, p, ops).expect("2*y != 0");
        let lam = fp_mul(num, inv_den, p, ops);
        let lam2 = fp_sqr(lam, p, ops);
        let two_x = fp_add(pt.x, pt.x, p);
        let x3 = fp_sub(lam2, two_x, p);
        let y3 = fp_sub(fp_mul(lam, fp_sub(pt.x, x3, p), p, ops), pt.y, p);
        Pt::affine(x3, y3)
    }

    pub fn add(&self, p1: Pt, p2: Pt, ops: &mut OpCounts) -> Pt {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        let p = self.p;
        if p1.x == p2.x {
            if fp_add(p1.y, p2.y, p) == 0 {
                return Pt::INF;
            }
            return self.double(p1, ops);
        }
        let num = fp_sub(p2.y, p1.y, p);
        let den = fp_sub(p2.x, p1.x, p);
        let inv_den = fp_inv(den, p, ops).expect("x1 != x2");
        let lam = fp_mul(num, inv_den, p, ops);
        let lam2 = fp_sqr(lam, p, ops);
        let x3 = fp_sub(fp_sub(lam2, p1.x, p), p2.x, p);
        let y3 = fp_sub(fp_mul(lam, fp_sub(p1.x, x3, p), p, ops), p1.y, p);
        Pt::affine(x3, y3)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Pt, ops: &mut OpCounts) -> Pt {
        let mut acc = Pt::INF;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base, ops);
            }
        }
        acc
    }

    /// Montgomery-batched affine additions `out[i] = lhs[i] + rhs[i]`.
    pub fn batch_add(&self, lhs: &[Pt], rhs: &[Pt], out: &mut [Pt], ops: &mut OpCounts) {
        let n = lhs.len();
        debug_assert_eq!(n, rhs.len());
        debug_assert_eq!(n, out.len());
        let p = self.p;
        let mut dens = vec![0u64; n];
        let mut invs = vec![0u64; n];
        for i in 0..n {
            let a = lhs[i];
            let b = rhs[i];
            if a.inf || b.inf {
                dens[i] = 0;
            } else if a.x == b.x {
                if fp_add(a.y, b.y, p) == 0 {
                    dens[i] = 0;
                } else {
                    dens[i] = fp_add(a.y, a.y, p);
                }
            } else {
                dens[i] = fp_sub(b.x, a.x, p);
            }
        }
        fp_batch_inv(&dens, &mut invs, p, ops);
        for i in 0..n {
            let a = lhs[i];
            let b = rhs[i];
            if a.inf {
                out[i] = b;
            } else if b.inf {
                out[i] = a;
            } else if a.x == b.x {
                if fp_add(a.y, b.y, p) == 0 || a.y == 0 {
                    out[i] = Pt::INF;
                } else {
                    let x2 = fp_sqr(a.x, p, ops);
                    let three_x2 = fp_add(fp_add(x2, x2, p), x2, p);
                    let num = fp_add(three_x2, self.a, p);
                    let lam = fp_mul(num, invs[i], p, ops);
                    let lam2 = fp_sqr(lam, p, ops);
                    let x3 = fp_sub(lam2, fp_add(a.x, a.x, p), p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(a.x, x3, p), p, ops), a.y, p);
                    out[i] = Pt::affine(x3, y3);
                }
            } else {
                let num = fp_sub(b.y, a.y, p);
                let lam = fp_mul(num, invs[i], p, ops);
                let lam2 = fp_sqr(lam, p, ops);
                let x3 = fp_sub(fp_sub(lam2, a.x, p), b.x, p);
                let y3 = fp_sub(fp_mul(lam, fp_sub(a.x, x3, p), p, ops), a.y, p);
                out[i] = Pt::affine(x3, y3);
            }
        }
    }
}

/// Multiplicative coset factor base `B = {x in F_p^* : x^(2^t) = c0}` of size `2^t`.
#[derive(Clone, Debug)]
pub struct CosetBase {
    pub t: u32,
    pub size_b: usize,
    pub coset_j0: u32,
    pub c0: u64,
    pub all_x: Vec<u64>,
    pub fb_pts: Vec<Pt>,
    pub twist_x: Vec<u64>,
    pub x_to_fb: Vec<u32>,
}

impl CosetBase {
    pub const NO_FB: u32 = u32::MAX;

    pub fn build(curve: &Curve, t: u32, ops: &mut OpCounts) -> Self {
        let p = curve.p;
        assert!(t <= curve.v2_p_minus_1, "2^t must divide p - 1");
        let sz = 1usize << t;
        let zeta = fp_pow(curve.g_fp, (p - 1) >> t, p, ops);
        let mut roots = Vec::with_capacity(sz);
        let mut cur = 1u64;
        for _ in 0..sz {
            roots.push(cur);
            cur = fp_mul(cur, zeta, p, ops);
        }
        let max_j = ((p - 1) >> t).min(16) as u32;
        let mut best_j = 0u32;
        let mut best_cnt = 0usize;
        // Deterministic scan over first <=16 cosets to guarantee >=5 usable distinct curve x for t>=3
        // Note: for large t (>= 10), j=0 already has ~2^(t-1) >= 512 points so 1 coset suffices!
        let scan_j = if t >= 9 { 1 } else { max_j };
        for j in 0..scan_j {
            let shift = fp_pow(curve.g_fp, j as u64, p, ops);
            let mut cnt = 0usize;
            for &u in &roots {
                let x = fp_mul(shift, u, p, ops);
                let w = curve.eval_w(x, ops);
                if w != 0 && fp_pow(w, (p - 1) / 2, p, ops) == 1 {
                    cnt += 1;
                }
            }
            if cnt > best_cnt {
                best_cnt = cnt;
                best_j = j;
            }
        }
        let shift = fp_pow(curve.g_fp, best_j as u64, p, ops);
        let c0 = fp_pow(shift, sz as u64, p, ops);
        let mut all_x = Vec::with_capacity(sz);
        let mut fb_pts = Vec::with_capacity(best_cnt.max(sz / 2));
        let mut twist_x = Vec::new();
        let mut x_to_fb = vec![Self::NO_FB; p as usize];
        for &u in &roots {
            let x = fp_mul(shift, u, p, ops);
            all_x.push(x);
        }
        all_x.sort_unstable();
        for &x in &all_x {
            let w = curve.eval_w(x, ops);
            if w != 0 {
                if let Some(y) = fp_sqrt(w, p, ops) {
                    let idx = fb_pts.len() as u32;
                    fb_pts.push(Pt::affine(x, y));
                    x_to_fb[x as usize] = idx;
                } else {
                    twist_x.push(x);
                }
            } else {
                // 2-torsion point (x, 0) on curve
                let idx = fb_pts.len() as u32;
                fb_pts.push(Pt::affine(x, 0));
                x_to_fb[x as usize] = idx;
            }
        }
        Self {
            t,
            size_b: sz,
            coset_j0: best_j,
            c0,
            all_x,
            fb_pts,
            twist_x,
            x_to_fb,
        }
    }
}

pub fn primary_curves() -> Vec<Curve> {
    vec![
        Curve {
            id: "c15_40961",
            p: 40961,
            log2_p: 15.32,
            h_proth: 5,
            v2_p_minus_1: 13,
            g_fp: 3,
            a: 3,
            b: 39,
            r: 40699,
            g: Pt::affine(1, 4690),
            dp_bits: 4,
            panel3_coset_t: 11,
            mitm_t: 4,
        },
        Curve {
            id: "c16_65537",
            p: 65537,
            log2_p: 16.00,
            h_proth: 1,
            v2_p_minus_1: 16,
            g_fp: 3,
            a: 3,
            b: 73,
            r: 65983,
            g: Pt::affine(1, 8894),
            dp_bits: 4,
            panel3_coset_t: 12,
            mitm_t: 4,
        },
        Curve {
            id: "c17_114689",
            p: 114689,
            log2_p: 16.81,
            h_proth: 7,
            v2_p_minus_1: 14,
            g_fp: 3,
            a: 3,
            b: 55,
            r: 114467,
            g: Pt::affine(2, 15604),
            dp_bits: 5,
            panel3_coset_t: 12,
            mitm_t: 4,
        },
        Curve {
            id: "c17b_147457",
            p: 147457,
            log2_p: 17.17,
            h_proth: 9,
            v2_p_minus_1: 14,
            g_fp: 10,
            a: 3,
            b: 7,
            r: 147107,
            g: Pt::affine(2, 61885),
            dp_bits: 5,
            panel3_coset_t: 12,
            mitm_t: 4,
        },
        Curve {
            id: "c17c_163841",
            p: 163841,
            log2_p: 17.32,
            h_proth: 5,
            v2_p_minus_1: 15,
            g_fp: 3,
            a: 3,
            b: 68,
            r: 163483,
            g: Pt::affine(1, 67839),
            dp_bits: 5,
            panel3_coset_t: 13,
            mitm_t: 4,
        },
        Curve {
            id: "c20_786433",
            p: 786433,
            log2_p: 19.58,
            h_proth: 3,
            v2_p_minus_1: 18,
            g_fp: 10,
            a: 3,
            b: 28,
            r: 785333,
            g: Pt::affine(1, 160689),
            dp_bits: 6,
            panel3_coset_t: 16,
            mitm_t: 4,
        },
    ]
}

pub fn aux_f4_curve() -> Curve {
    Curve {
        id: "c12_3329",
        p: 3329,
        log2_p: 11.70,
        h_proth: 13,
        v2_p_minus_1: 8,
        g_fp: 3,
        a: 3,
        b: 17,
        r: 3407,
        g: Pt::affine(3, 690),
        dp_bits: 3,
        panel3_coset_t: 7,
        mitm_t: 3,
    }
}
