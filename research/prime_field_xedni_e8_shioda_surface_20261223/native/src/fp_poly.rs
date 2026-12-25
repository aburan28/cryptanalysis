//! Zero-dependency prime-field `F_p`, elliptic curve `E(F_p)`, polynomial `F_p[t]`,
//! and rational function `F_p(t)` arithmetic with exact `F_p` multiplication counting.

#[derive(Clone, Copy, Debug, Default)]
pub struct FpmCounter {
    pub muls: u64,
}

impl FpmCounter {
    #[inline]
    pub fn new() -> Self {
        Self { muls: 0 }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    #[inline]
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn from_domain(master: u64, domain: u64, salt: u64) -> Self {
        let mut s = Self::new(master ^ domain.rotate_left(13) ^ salt.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let _ = s.next_u64();
        let _ = s.next_u64();
        s
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn next_mod(&mut self, m: u64) -> u64 {
        debug_assert!(m > 0);
        self.next_u64() % m
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
pub fn fp_mul_c(a: u64, b: u64, p: u64, c: &mut FpmCounter) -> u64 {
    c.muls += 1;
    fp_mul(a, b, p)
}

#[inline]
pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) != 0 {
            acc = fp_mul(acc, base, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_mul(base, base, p);
        }
    }
    acc
}

#[inline]
pub fn fp_pow_c(mut base: u64, mut exp: u64, p: u64, c: &mut FpmCounter) -> u64 {
    let mut acc = 1 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) != 0 {
            acc = fp_mul_c(acc, base, p, c);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_mul_c(base, base, p, c);
        }
    }
    acc
}

#[inline]
pub fn fp_inv(a: u64, p: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(p));
    fp_pow(a, p - 2, p)
}

#[inline]
pub fn fp_inv_c(a: u64, p: u64, c: &mut FpmCounter) -> u64 {
    debug_assert!(!a.is_multiple_of(p));
    fp_pow_c(a, p - 2, p, c)
}

/// Extended-GCD modular inverse mod arbitrary `m` (returns `None` if not coprime).
pub fn mod_inv_any(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, (a % m) as i128);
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

/// Deterministic Tonelli-Shanks / quadratic square root in `F_p`.
pub fn fp_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if fp_pow(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while fp_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(a, q, p);
    let mut r = fp_pow(a, q.div_ceil(2), p);
    loop {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut tt = fp_mul(t, t, p);
        while tt != 1 {
            tt = fp_mul(tt, tt, p);
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul(b, b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Pt {
    Inf,
    Aff { x: u64, y: u64 },
}

#[derive(Clone, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub j: u64,
    pub g: Pt,
}

impl CurveFp {
    pub fn new(p: u64, a: u64, b: u64, n: u64, gx: u64, gy: u64) -> Self {
        let a = a % p;
        let b = b % p;
        let a3 = fp_mul(a, fp_mul(a, a, p), p);
        let b2 = fp_mul(b, b, p);
        let disc = fp_add(fp_mul(4 % p, a3, p), fp_mul(27 % p, b2, p), p);
        assert!(disc != 0, "singular curve over F_{p}");
        let j = fp_mul(fp_mul(1728 % p, fp_mul(4 % p, a3, p), p), fp_inv(disc, p), p);
        let g = Pt::Aff { x: gx % p, y: gy % p };
        let c = Self { p, a, b, n, j, g };
        assert!(c.is_on_curve(g), "generator off curve over F_{p}");
        assert_eq!(c.scalar_mul(g, n), Pt::Inf, "n*G != O over F_{p}");
        c
    }

    #[inline]
    pub fn is_on_curve(&self, pt: Pt) -> bool {
        match pt {
            Pt::Inf => true,
            Pt::Aff { x, y } => {
                let p = self.p;
                let lhs = fp_mul(y, y, p);
                let x2 = fp_mul(x, x, p);
                let x3 = fp_mul(x2, x, p);
                let rhs = fp_add(fp_add(x3, fp_mul(self.a, x, p), p), self.b, p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Pt) -> Pt {
        match pt {
            Pt::Inf => Pt::Inf,
            Pt::Aff { x, y } => Pt::Aff { x, y: fp_neg(y, self.p) },
        }
    }

    pub fn add(&self, p1: Pt, p2: Pt) -> Pt {
        let p = self.p;
        match (p1, p2) {
            (Pt::Inf, q) => q,
            (q, Pt::Inf) => q,
            (Pt::Aff { x: x1, y: y1 }, Pt::Aff { x: x2, y: y2 }) => {
                let lam = if x1 == x2 {
                    if fp_add(y1, y2, p) == 0 {
                        return Pt::Inf;
                    }
                    let num = fp_add(fp_mul(3 % p, fp_mul(x1, x1, p), p), self.a, p);
                    fp_mul(num, fp_inv(fp_add(y1, y1, p), p), p)
                } else {
                    fp_mul(fp_sub(y2, y1, p), fp_inv(fp_sub(x2, x1, p), p), p)
                };
                let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), x1, p), x2, p);
                let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                Pt::Aff { x: x3, y: y3 }
            }
        }
    }

    pub fn add_c(&self, p1: Pt, p2: Pt, c: &mut FpmCounter) -> Pt {
        let p = self.p;
        match (p1, p2) {
            (Pt::Inf, q) => q,
            (q, Pt::Inf) => q,
            (Pt::Aff { x: x1, y: y1 }, Pt::Aff { x: x2, y: y2 }) => {
                let lam = if x1 == x2 {
                    if fp_add(y1, y2, p) == 0 {
                        return Pt::Inf;
                    }
                    let x1_sq = fp_mul_c(x1, x1, p, c);
                    let num = fp_add(fp_mul_c(3 % p, x1_sq, p, c), self.a, p);
                    let inv2y = fp_inv_c(fp_add(y1, y1, p), p, c);
                    fp_mul_c(num, inv2y, p, c)
                } else {
                    let inv_dx = fp_inv_c(fp_sub(x2, x1, p), p, c);
                    fp_mul_c(fp_sub(y2, y1, p), inv_dx, p, c)
                };
                let lam_sq = fp_mul_c(lam, lam, p, c);
                let x3 = fp_sub(fp_sub(lam_sq, x1, p), x2, p);
                let y3 = fp_sub(fp_mul_c(lam, fp_sub(x1, x3, p), p, c), y1, p);
                Pt::Aff { x: x3, y: y3 }
            }
        }
    }

    pub fn scalar_mul(&self, mut base: Pt, mut k: u64) -> Pt {
        k %= self.n;
        let mut acc = Pt::Inf;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base);
            }
        }
        acc
    }

    pub fn scalar_mul_signed(&self, base: Pt, k: i64) -> Pt {
        if k == 0 {
            Pt::Inf
        } else if k > 0 {
            self.scalar_mul(base, k as u64)
        } else {
            self.neg(self.scalar_mul(base, (-k) as u64))
        }
    }

    pub fn scalar_mul_c(&self, mut base: Pt, mut k: u64, c: &mut FpmCounter) -> Pt {
        k %= self.n;
        let mut acc = Pt::Inf;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add_c(acc, base, c);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_c(base, base, c);
            }
        }
        acc
    }

    pub fn all_non_inf_points(&self) -> Vec<(u64, u64)> {
        let mut pts = Vec::with_capacity(self.n as usize);
        for s in 1..self.n {
            if let Pt::Aff { x, y } = self.scalar_mul(self.g, s) {
                pts.push((x, y));
            }
        }
        pts
    }
}

/// Univariate polynomial over `F_p`, stored low-degree first with trailing zeros trimmed
/// (zero polynomial is represented as empty `vec![]` or `[0]`, normalized to `[0]`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp {
    pub coeffs: Vec<u64>,
    pub p: u64,
}

impl PolyFp {
    pub fn zero(p: u64) -> Self {
        Self { coeffs: vec![0], p }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        Self { coeffs: vec![c % p], p }
    }

    pub fn from_vec(mut coeffs: Vec<u64>, p: u64) -> Self {
        for x in &mut coeffs {
            *x %= p;
        }
        while coeffs.len() > 1 && *coeffs.last().unwrap_or(&0) == 0 {
            coeffs.pop();
        }
        if coeffs.is_empty() {
            coeffs.push(0);
        }
        Self { coeffs, p }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.coeffs.len() == 1 && self.coeffs[0] == 0
    }

    #[inline]
    pub fn deg(&self) -> usize {
        if self.is_zero() { 0 } else { self.coeffs.len() - 1 }
    }

    #[inline]
    pub fn coeff(&self, idx: usize) -> u64 {
        self.coeffs.get(idx).copied().unwrap_or(0)
    }

    pub fn eval(&self, t: u64) -> u64 {
        let p = self.p;
        let t = t % p;
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = fp_add(fp_mul(acc, t, p), c, p);
        }
        acc
    }

    pub fn eval_c(&self, t: u64, cnt: &mut FpmCounter) -> u64 {
        let p = self.p;
        let t = t % p;
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = fp_add(fp_mul_c(acc, t, p, cnt), c, p);
        }
        acc
    }

    pub fn add(&self, rhs: &Self) -> Self {
        let p = self.p;
        let len = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = Vec::with_capacity(len);
        for i in 0..len {
            out.push(fp_add(self.coeff(i), rhs.coeff(i), p));
        }
        Self::from_vec(out, p)
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        let p = self.p;
        let len = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = Vec::with_capacity(len);
        for i in 0..len {
            out.push(fp_sub(self.coeff(i), rhs.coeff(i), p));
        }
        Self::from_vec(out, p)
    }

    pub fn scale(&self, c: u64) -> Self {
        let p = self.p;
        let c = c % p;
        if c == 0 || self.is_zero() {
            return Self::zero(p);
        }
        Self::from_vec(self.coeffs.iter().map(|&x| fp_mul(c, x, p)).collect(), p)
    }

    pub fn scale_c(&self, c: u64, cnt: &mut FpmCounter) -> Self {
        let p = self.p;
        let c = c % p;
        if c == 0 || self.is_zero() {
            return Self::zero(p);
        }
        Self::from_vec(
            self.coeffs.iter().map(|&x| fp_mul_c(c, x, p, cnt)).collect(),
            p,
        )
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        let p = self.p;
        if self.is_zero() || rhs.is_zero() {
            return Self::zero(p);
        }
        let mut out = vec![0u64; self.coeffs.len() + rhs.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in rhs.coeffs.iter().enumerate() {
                out[i + j] = fp_add(out[i + j], fp_mul(a, b, p), p);
            }
        }
        Self::from_vec(out, p)
    }

    pub fn mul_c(&self, rhs: &Self, cnt: &mut FpmCounter) -> Self {
        let p = self.p;
        if self.is_zero() || rhs.is_zero() {
            return Self::zero(p);
        }
        let mut out = vec![0u64; self.coeffs.len() + rhs.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in rhs.coeffs.iter().enumerate() {
                out[i + j] = fp_add(out[i + j], fp_mul_c(a, b, p, cnt), p);
            }
        }
        Self::from_vec(out, p)
    }

    pub fn pow(&self, mut exp: u32) -> Self {
        let mut acc = Self::constant(1, self.p);
        let mut base = self.clone();
        while exp > 0 {
            if (exp & 1) != 0 {
                acc = acc.mul(&base);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul(&base);
            }
        }
        acc
    }

    pub fn pow_c(&self, mut exp: u32, cnt: &mut FpmCounter) -> Self {
        let mut acc = Self::constant(1, self.p);
        let mut base = self.clone();
        while exp > 0 {
            if (exp & 1) != 0 {
                acc = acc.mul_c(&base, cnt);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul_c(&base, cnt);
            }
        }
        acc
    }

    pub fn deriv(&self) -> Self {
        let p = self.p;
        if self.coeffs.len() <= 1 {
            return Self::zero(p);
        }
        let mut out = Vec::with_capacity(self.coeffs.len() - 1);
        for (i, &c) in self.coeffs.iter().enumerate().skip(1) {
            out.push(fp_mul((i as u64) % p, c, p));
        }
        Self::from_vec(out, p)
    }

    pub fn div_rem(&self, den: &Self) -> (Self, Self) {
        assert!(!den.is_zero(), "PolyFp division by zero");
        let p = self.p;
        if self.is_zero() || self.coeffs.len() < den.coeffs.len() {
            return (Self::zero(p), self.clone());
        }
        let mut rem = self.clone();
        let mut q = vec![0u64; self.coeffs.len() - den.coeffs.len() + 1];
        let inv_lead = fp_inv(*den.coeffs.last().unwrap(), p);
        while !rem.is_zero() && rem.coeffs.len() >= den.coeffs.len() {
            let deg_diff = rem.coeffs.len() - den.coeffs.len();
            let c = fp_mul(*rem.coeffs.last().unwrap(), inv_lead, p);
            q[deg_diff] = c;
            for (j, &dc) in den.coeffs.iter().enumerate() {
                let idx = deg_diff + j;
                rem.coeffs[idx] = fp_sub(rem.coeffs[idx], fp_mul(c, dc, p), p);
            }
            rem = Self::from_vec(rem.coeffs, p);
        }
        (Self::from_vec(q, p), rem)
    }

    pub fn div_rem_c(&self, den: &Self, cnt: &mut FpmCounter) -> (Self, Self) {
        assert!(!den.is_zero(), "PolyFp division by zero");
        let p = self.p;
        if self.is_zero() || self.coeffs.len() < den.coeffs.len() {
            return (Self::zero(p), self.clone());
        }
        let mut rem = self.clone();
        let mut q = vec![0u64; self.coeffs.len() - den.coeffs.len() + 1];
        let inv_lead = fp_inv_c(*den.coeffs.last().unwrap(), p, cnt);
        while !rem.is_zero() && rem.coeffs.len() >= den.coeffs.len() {
            let deg_diff = rem.coeffs.len() - den.coeffs.len();
            let c = fp_mul_c(*rem.coeffs.last().unwrap(), inv_lead, p, cnt);
            q[deg_diff] = c;
            for (j, &dc) in den.coeffs.iter().enumerate() {
                let idx = deg_diff + j;
                let prod = fp_mul_c(c, dc, p, cnt);
                rem.coeffs[idx] = fp_sub(rem.coeffs[idx], prod, p);
            }
            rem = Self::from_vec(rem.coeffs, p);
        }
        (Self::from_vec(q, p), rem)
    }

    pub fn div_exact(&self, den: &Self) -> Option<Self> {
        let (q, r) = self.div_rem(den);
        if r.is_zero() { Some(q) } else { None }
    }

    pub fn div_exact_c(&self, den: &Self, cnt: &mut FpmCounter) -> Option<Self> {
        let (q, r) = self.div_rem_c(den, cnt);
        if r.is_zero() { Some(q) } else { None }
    }

    pub fn gcd(&self, rhs: &Self) -> Self {
        let p = self.p;
        let mut a = self.clone();
        let mut b = rhs.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b);
            a = b;
            b = r;
        }
        if !a.is_zero() {
            let inv_l = fp_inv(*a.coeffs.last().unwrap(), p);
            a = a.scale(inv_l);
        }
        a
    }

    pub fn gcd_c(&self, rhs: &Self, cnt: &mut FpmCounter) -> Self {
        let p = self.p;
        let mut a = self.clone();
        let mut b = rhs.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem_c(&b, cnt);
            a = b;
            b = r;
        }
        if !a.is_zero() {
            let inv_l = fp_inv_c(*a.coeffs.last().unwrap(), p, cnt);
            a = a.scale_c(inv_l, cnt);
        }
        a
    }

    /// Modular exponentiation `base(t)^exp mod modulus(t)` over `F_p[t]`.
    pub fn pow_mod_c(&self, mut exp: u64, modulus: &Self, cnt: &mut FpmCounter) -> Self {
        let p = self.p;
        let mut acc = Self::constant(1, p);
        let (_, mut base) = self.div_rem_c(modulus, cnt);
        while exp > 0 {
            if (exp & 1) != 0 {
                let prod = acc.mul_c(&base, cnt);
                let (_, r) = prod.div_rem_c(modulus, cnt);
                acc = r;
            }
            exp >>= 1;
            if exp > 0 {
                let sq = base.mul_c(&base, cnt);
                let (_, r) = sq.div_rem_c(modulus, cnt);
                base = r;
            }
        }
        acc
    }

    /// Extract all distinct `F_p`-rational roots of `self` in `O(deg^2 log p)` field operations
    /// via Frobenius `gcd(f(u), u^p - u)` + Cantor-Zassenhaus equal-degree splitting!
    pub fn roots_fp_c(&self, cnt: &mut FpmCounter) -> Vec<u64> {
        let p = self.p;
        if self.is_zero() || self.deg() == 0 {
            return Vec::new();
        }
        if self.deg() == 1 {
            let inv1 = fp_inv_c(self.coeffs[1], p, cnt);
            let r = fp_mul_c(fp_neg(self.coeffs[0], p), inv1, p, cnt);
            return vec![r];
        }
        // Make monic
        let inv_l = fp_inv_c(*self.coeffs.last().unwrap(), p, cnt);
        let mut f = self.scale_c(inv_l, cnt);
        let mut roots = Vec::new();
        if f.coeff(0) == 0 {
            roots.push(0);
            while !f.is_zero() && f.coeff(0) == 0 && f.coeffs.len() > 1 {
                f.coeffs.remove(0);
            }
        }
        if f.deg() == 0 {
            roots.sort_unstable();
            roots.dedup();
            return roots;
        }
        let x_poly = Self::from_vec(vec![0, 1], p);
        let xp = x_poly.pow_mod_c(p, &f, cnt);
        let split = f.gcd_c(&xp.sub(&x_poly), cnt);
        if split.deg() == 0 {
            roots.sort_unstable();
            roots.dedup();
            return roots;
        }
        let mut stack = vec![split];
        let mut seed = 0xD1B5_4A32_D192_ED03u64 ^ p;
        let mut rng = SplitMix64::new(seed);
        while let Some(g) = stack.pop() {
            let d = g.deg();
            if d == 0 {
                continue;
            }
            if d == 1 {
                let inv1 = fp_inv_c(g.coeffs[1], p, cnt);
                let r = fp_mul_c(fp_neg(g.coeffs[0], p), inv1, p, cnt);
                roots.push(r);
                continue;
            }
            // Equal-degree degree-1 split via (x + shift)^((p-1)/2) - 1 mod g
            let mut factored = false;
            for _ in 0..64 {
                seed = seed.wrapping_add(1);
                let shift = rng.next_mod(p);
                let base = Self::from_vec(vec![shift, 1], p);
                let hp = base.pow_mod_c((p - 1) / 2, &g, cnt);
                let h = g.gcd_c(&hp.sub(&Self::constant(1, p)), cnt);
                if h.deg() > 0 && h.deg() < d {
                    let q = g.div_exact_c(&h, cnt).unwrap();
                    stack.push(h);
                    stack.push(q);
                    factored = true;
                    break;
                }
            }
            if !factored {
                // Bounded fallback scan if p is tiny
                for cand in 0..p {
                    if g.eval_c(cand, cnt) == 0 {
                        roots.push(cand);
                    }
                }
            }
        }
        roots.sort_unstable();
        roots.dedup();
        roots
    }
}

/// Rational function `num(t) / den(t)` in `F_p(t)` with monic non-zero denominator and `gcd = 1`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RatFp {
    pub num: PolyFp,
    pub den: PolyFp,
}

impl RatFp {
    pub fn from_poly(num: PolyFp) -> Self {
        let p = num.p;
        Self { num, den: PolyFp::constant(1, p) }
    }

    pub fn new(num: PolyFp, den: PolyFp) -> Self {
        assert!(!den.is_zero(), "RatFp zero denominator");
        let p = num.p;
        if num.is_zero() {
            return Self { num: PolyFp::zero(p), den: PolyFp::constant(1, p) };
        }
        let g = num.gcd(&den);
        let mut nn = num.div_exact(&g).unwrap();
        let mut dd = den.div_exact(&g).unwrap();
        let inv_l = fp_inv(*dd.coeffs.last().unwrap(), p);
        nn = nn.scale(inv_l);
        dd = dd.scale(inv_l);
        Self { num: nn, den: dd }
    }

    pub fn new_c(num: PolyFp, den: PolyFp, cnt: &mut FpmCounter) -> Self {
        assert!(!den.is_zero(), "RatFp zero denominator");
        let p = num.p;
        if num.is_zero() {
            return Self { num: PolyFp::zero(p), den: PolyFp::constant(1, p) };
        }
        let g = num.gcd_c(&den, cnt);
        let mut nn = num.div_exact_c(&g, cnt).unwrap();
        let mut dd = den.div_exact_c(&g, cnt).unwrap();
        let inv_l = fp_inv_c(*dd.coeffs.last().unwrap(), p, cnt);
        nn = nn.scale_c(inv_l, cnt);
        dd = dd.scale_c(inv_l, cnt);
        Self { num: nn, den: dd }
    }

    pub fn add(&self, rhs: &Self) -> Self {
        let n = self.num.mul(&rhs.den).add(&rhs.num.mul(&self.den));
        let d = self.den.mul(&rhs.den);
        Self::new(n, d)
    }

    pub fn add_c(&self, rhs: &Self, cnt: &mut FpmCounter) -> Self {
        let n = self.num.mul_c(&rhs.den, cnt).add(&rhs.num.mul_c(&self.den, cnt));
        let d = self.den.mul_c(&rhs.den, cnt);
        Self::new_c(n, d, cnt)
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        let n = self.num.mul(&rhs.den).sub(&rhs.num.mul(&self.den));
        let d = self.den.mul(&rhs.den);
        Self::new(n, d)
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        Self::new(self.num.mul(&rhs.num), self.den.mul(&rhs.den))
    }

    pub fn mul_c(&self, rhs: &Self, cnt: &mut FpmCounter) -> Self {
        Self::new_c(self.num.mul_c(&rhs.num, cnt), self.den.mul_c(&rhs.den, cnt), cnt)
    }

    pub fn div(&self, rhs: &Self) -> Self {
        Self::new(self.num.mul(&rhs.den), self.den.mul(&rhs.num))
    }

    pub fn div_c(&self, rhs: &Self, cnt: &mut FpmCounter) -> Self {
        Self::new_c(self.num.mul_c(&rhs.den, cnt), self.den.mul_c(&rhs.num, cnt), cnt)
    }
}
