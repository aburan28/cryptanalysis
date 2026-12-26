//! Exact `GF(2^n)` (`n <= 29`) arithmetic and binary Koblitz curves
//! `E_a(F_{2^n}): y^2 + x y = x^3 + a x^2 + 1` (`a in {0, 1}`).

#[derive(Clone, Copy, Debug)]
pub struct Gf2n {
    pub n: u32,
    pub poly: u32,
    pub low_poly: u32,
    pub mask: u32,
}

const SQ_BYTE: [u16; 256] = {
    let mut t = [0u16; 256];
    let mut i = 0usize;
    while i < 256 {
        let mut v = 0u16;
        let mut b = 0usize;
        while b < 8 {
            if ((i >> b) & 1) != 0 {
                v |= 1u16 << (2 * b);
            }
            b += 1;
        }
        t[i] = v;
        i += 1;
    }
    t
};

impl Gf2n {
    pub fn new(n: u32, poly: u32) -> Self {
        assert!((2..=30).contains(&n));
        let mask = (1u32 << n) - 1;
        Self {
            n,
            poly,
            low_poly: poly & mask,
            mask,
        }
    }

    #[inline(always)]
    fn clmul_small(x: u64, mut low: u32) -> u64 {
        let mut acc = 0u64;
        while low != 0 {
            let tz = low.trailing_zeros();
            acc ^= x << tz;
            low &= low - 1;
        }
        acc
    }

    #[inline(always)]
    fn reduce64(&self, prod: u64) -> u32 {
        let n = self.n;
        let mask = self.mask as u64;
        let low = self.low_poly;
        // Fast 2-step reduction when deg(low_poly) <= n/2 (holds for all low-weight polys).
        let hi1 = prod >> n;
        let p1 = (prod & mask) ^ Self::clmul_small(hi1, low);
        let hi2 = p1 >> n;
        if hi2 == 0 {
            return p1 as u32;
        }
        let p2 = (p1 & mask) ^ Self::clmul_small(hi2, low);
        let mut hi3 = p2 >> n;
        let mut lo = p2 & mask;
        while hi3 != 0 {
            let p3 = lo ^ Self::clmul_small(hi3, low);
            hi3 = p3 >> n;
            lo = p3 & mask;
        }
        lo as u32
    }

    #[inline(always)]
    pub fn add(&self, a: u32, b: u32) -> u32 {
        a ^ b
    }

    #[inline(always)]
    pub fn mul(&self, a: u32, b: u32) -> u32 {
        let a64 = a as u64;
        let mut prod = 0u64;
        let mut bb = b;
        while bb != 0 {
            let tz = bb.trailing_zeros();
            prod ^= a64 << tz;
            bb &= bb - 1;
        }
        self.reduce64(prod)
    }

    #[inline(always)]
    pub fn sq(&self, a: u32) -> u32 {
        let prod = (SQ_BYTE[(a & 0xff) as usize] as u64)
            | ((SQ_BYTE[((a >> 8) & 0xff) as usize] as u64) << 16)
            | ((SQ_BYTE[((a >> 16) & 0xff) as usize] as u64) << 32)
            | ((SQ_BYTE[((a >> 24) & 0xff) as usize] as u64) << 48);
        self.reduce64(prod)
    }

    pub fn pow(&self, mut base: u32, mut exp: u64) -> u32 {
        let mut res = 1u32;
        while exp > 0 {
            if (exp & 1) != 0 {
                res = self.mul(res, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        res
    }

    /// Multiplicative inverse in `GF(2^n)` via binary extended Euclidean algorithm.
    #[inline]
    pub fn inv(&self, a: u32) -> u32 {
        assert!(a != 0, "GF(2^n) division by zero");
        let mut u = a;
        let mut v = self.poly;
        let mut g1 = 1u32;
        let mut g2 = 0u32;
        while u != 1 {
            let deg_u = 31 - u.leading_zeros();
            let deg_v = 31 - v.leading_zeros();
            if deg_u < deg_v {
                std::mem::swap(&mut u, &mut v);
                std::mem::swap(&mut g1, &mut g2);
            }
            let shift = (31 - u.leading_zeros()) - (31 - v.leading_zeros());
            u ^= v << shift;
            g1 ^= g2 << shift;
        }
        g1
    }

    /// Montgomery batch inversion for slice of non-zero elements.
    pub fn batch_inv(&self, inputs: &[u32], out: &mut Vec<u32>) {
        let len = inputs.len();
        out.clear();
        if len == 0 {
            return;
        }
        out.resize(len, 0);
        let mut acc = 1u32;
        for i in 0..len {
            out[i] = acc;
            acc = self.mul(acc, inputs[i]);
        }
        let mut inv_acc = self.inv(acc);
        for i in (0..len).rev() {
            let prev = out[i];
            out[i] = self.mul(inv_acc, prev);
            inv_acc = self.mul(inv_acc, inputs[i]);
        }
    }

    /// Absolute trace `Tr(x) = sum_{i=0}^{n-1} x^{2^i} in {0, 1}`.
    #[inline]
    pub fn trace(&self, x: u32) -> u32 {
        let mut t = x;
        let mut cur = x;
        for _ in 1..self.n {
            cur = self.sq(cur);
            t ^= cur;
        }
        t & 1
    }

    /// Half-trace `H(x) = sum_{i=0}^{(n-1)/2} x^{2^{2i}}` (valid for odd `n`).
    /// Satisfies `H(x)^2 + H(x) = x + Tr(x)`.
    #[inline]
    pub fn half_trace(&self, x: u32) -> u32 {
        debug_assert!(self.n % 2 == 1);
        let mut h = x;
        let mut cur = x;
        for _ in 0..(self.n - 1) / 2 {
            cur = self.sq(self.sq(cur));
            h ^= cur;
        }
        h
    }

    /// Apply Frobenius `tau^j(x) = x^{2^j}` (`0 <= j < n`).
    #[inline]
    pub fn frob(&self, mut x: u32, j: u32) -> u32 {
        for _ in 0..(j % self.n) {
            x = self.sq(x);
        }
        x
    }

    /// Canonical `tau`-orbit representative `(x_canon, shift)` where `x_canon = x^{2^shift}`
    /// minimizes integer value over `0 <= shift < n`.
    #[inline]
    pub fn tau_orbit_canon(&self, x: u32) -> (u32, u32) {
        let mut best = x;
        let mut best_j = 0u32;
        let mut cur = x;
        for j in 1..self.n {
            cur = self.sq(cur);
            if cur < best {
                best = cur;
                best_j = j;
            }
        }
        (best, best_j)
    }

    /// Check if `x == tau_orbit_canon(x).0`.
    #[inline]
    pub fn is_tau_canon(&self, x: u32) -> bool {
        let mut cur = x;
        for _ in 1..self.n {
            cur = self.sq(cur);
            if cur < x {
                return false;
            }
        }
        true
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum BinPoint {
    Inf,
    Affine(u32, u32),
}

#[derive(Clone, Debug)]
pub struct KoblitzCurve {
    pub field: Gf2n,
    pub a: u32, // 0 or 1
    pub order: u64,
    pub cofactor: u64,
    pub r: u64,
    pub generator: BinPoint,
    pub lambda_tau: u64,
    pub lambda_tau_pows: Vec<u64>,
}

impl KoblitzCurve {
    pub fn new(n: u32, poly: u32, a: u32, order: u64, cofactor: u64, r: u64) -> Self {
        let field = Gf2n::new(n, poly);
        assert!(a == 0 || a == 1);
        assert_eq!(order, cofactor * r);

        let mut curve = Self {
            field,
            a,
            order,
            cofactor,
            r,
            generator: BinPoint::Inf,
            lambda_tau: 0,
            lambda_tau_pows: Vec::new(),
        };

        // Find generator G of exact order r in odd subgroup.
        let mut x = 2u32;
        loop {
            if let Some(p) = curve.lift_x(x) {
                let g = curve.scalar_mul(cofactor, p);
                if g != BinPoint::Inf && curve.scalar_mul(r, g) == BinPoint::Inf {
                    // For composite r (n=29: 6323*42457), verify exact order r.
                    let mut exact = true;
                    if r == 268_455_611 {
                        if curve.scalar_mul(6323, g) == BinPoint::Inf
                            || curve.scalar_mul(42457, g) == BinPoint::Inf
                        {
                            exact = false;
                        }
                    } else if r == 134_207_651
                        && (curve.scalar_mul(8353, g) == BinPoint::Inf
                            || curve.scalar_mul(16067, g) == BinPoint::Inf)
                    {
                        exact = false;
                    }
                    if exact {
                        curve.generator = g;
                        break;
                    }
                }
            }
            x += 1;
        }

        // Compute and verify exact Frobenius eigenvalue lambda_tau mod r:
        // tau^2 - mu * tau + 2 == 0 (mod r), mu = -1 (a=0) or +1 (a=1).
        let lam = curve.find_tau_eigenvalue();
        assert_eq!(
            curve.tau(curve.generator),
            curve.scalar_mul(lam, curve.generator),
            "tau(G) != [lambda_tau]G"
        );
        let mut pows = vec![1u64; n as usize];
        for j in 1..(n as usize) {
            pows[j] = ((pows[j - 1] as u128 * lam as u128) % r as u128) as u64;
        }
        assert_eq!(
            ((pows[(n - 1) as usize] as u128 * lam as u128) % r as u128) as u64,
            1,
            "lambda_tau^n != 1 mod r"
        );
        curve.lambda_tau = lam;
        curve.lambda_tau_pows = pows;
        curve
    }

    pub fn is_on_curve(&self, p: BinPoint) -> bool {
        match p {
            BinPoint::Inf => true,
            BinPoint::Affine(x, y) => {
                let f = &self.field;
                let x2 = f.sq(x);
                let lhs = f.sq(y) ^ f.mul(x, y);
                let rhs = f.mul(x2, x) ^ (if self.a == 1 { x2 } else { 0 }) ^ 1;
                lhs == rhs
            }
        }
    }

    /// Check whether nonzero `x` is the abscissa of a point on `E_a(F_{2^n})`.
    #[inline]
    pub fn is_valid_x(&self, x: u32) -> bool {
        if x == 0 {
            return false;
        }
        let f = &self.field;
        let inv_x = f.inv(x);
        let rhs = x ^ self.a ^ f.sq(inv_x);
        f.trace(rhs) == 0
    }

    /// Lift nonzero `x` to canonical `P = (x, min(y1, y2))` on `E_a(F_{2^n})`.
    #[inline]
    pub fn lift_x(&self, x: u32) -> Option<BinPoint> {
        if x == 0 {
            return None;
        }
        let f = &self.field;
        let inv_x = f.inv(x);
        let rhs = x ^ self.a ^ f.sq(inv_x);
        if f.trace(rhs) != 0 {
            return None;
        }
        let z = f.half_trace(rhs);
        let y1 = f.mul(x, z);
        let y2 = y1 ^ x;
        Some(BinPoint::Affine(x, y1.min(y2)))
    }

    #[inline]
    pub fn neg(&self, p: BinPoint) -> BinPoint {
        match p {
            BinPoint::Inf => BinPoint::Inf,
            BinPoint::Affine(x, y) => BinPoint::Affine(x, x ^ y),
        }
    }

    #[inline]
    pub fn tau(&self, p: BinPoint) -> BinPoint {
        match p {
            BinPoint::Inf => BinPoint::Inf,
            BinPoint::Affine(x, y) => BinPoint::Affine(self.field.sq(x), self.field.sq(y)),
        }
    }

    pub fn tau_pow(&self, mut p: BinPoint, j: u32) -> BinPoint {
        for _ in 0..(j % self.field.n) {
            p = self.tau(p);
        }
        p
    }

    #[inline]
    pub fn double(&self, p: BinPoint) -> BinPoint {
        match p {
            BinPoint::Inf => BinPoint::Inf,
            BinPoint::Affine(x, y) => {
                if x == 0 {
                    return BinPoint::Inf;
                }
                let f = &self.field;
                let lam = x ^ f.mul(y, f.inv(x));
                let x3 = f.sq(lam) ^ lam ^ self.a;
                let y3 = f.sq(x) ^ f.mul(lam ^ 1, x3);
                BinPoint::Affine(x3, y3)
            }
        }
    }

    #[inline]
    pub fn add(&self, p: BinPoint, q: BinPoint) -> BinPoint {
        match (p, q) {
            (BinPoint::Inf, r) | (r, BinPoint::Inf) => r,
            (BinPoint::Affine(x1, y1), BinPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double(p);
                    } else {
                        return BinPoint::Inf;
                    }
                }
                let f = &self.field;
                let lam = f.mul(y1 ^ y2, f.inv(x1 ^ x2));
                let x3 = f.sq(lam) ^ lam ^ x1 ^ x2 ^ self.a;
                let y3 = f.mul(lam, x1 ^ x3) ^ x3 ^ y1;
                BinPoint::Affine(x3, y3)
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: BinPoint) -> BinPoint {
        let mut acc = BinPoint::Inf;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    /// Evaluate binary Semaev `S_3(x1, x2, x3) = (x1 x2 + x1 x3 + x2 x3)^2 + x1 x2 x3 + 1`.
    #[inline]
    pub fn eval_s3(&self, x1: u32, x2: u32, x3: u32) -> u32 {
        let f = &self.field;
        let x12 = f.mul(x1, x2);
        let x13 = f.mul(x1, x3);
        let x23 = f.mul(x2, x3);
        let s = x12 ^ x13 ^ x23;
        f.sq(s) ^ f.mul(x12, x3) ^ 1
    }

    /// Canonicalize `P` under `<-1, tau>`, returning `(P_canon, shift_j, negated)`
    /// such that `P_canon = (if negated { -1 } else { +1 }) * tau^{shift_j}(P)`.
    #[inline]
    pub fn canonicalize_orbit(&self, p: BinPoint) -> (BinPoint, u32, bool) {
        match p {
            BinPoint::Inf => (BinPoint::Inf, 0, false),
            BinPoint::Affine(x, y) => {
                let mut best_x = x;
                let mut best_y = y;
                let mut best_j = 0u32;
                let mut cx = x;
                let mut cy = y;
                for j in 1..self.field.n {
                    cx = self.field.sq(cx);
                    cy = self.field.sq(cy);
                    if cx < best_x {
                        best_x = cx;
                        best_y = cy;
                        best_j = j;
                    }
                }
                let neg_y = best_y ^ best_x;
                if neg_y < best_y {
                    (BinPoint::Affine(best_x, neg_y), best_j, true)
                } else {
                    (BinPoint::Affine(best_x, best_y), best_j, false)
                }
            }
        }
    }

    /// Find exact `lambda_tau mod r` solving `lam^2 - mu*lam + 2 == 0 (mod r)`.
    fn find_tau_eigenvalue(&self) -> u64 {
        let mu: i128 = if self.a == 0 { -1 } else { 1 };
        let solve_prime = |q: u64| -> Vec<u64> {
            // lam = (mu +- sqrt(-7)) / 2 mod q
            let neg7 = (q - (7 % q)) % q;
            let sq = crate::fp_ec::mod_sqrt(neg7, q).expect("sqrt(-7) exists mod q");
            let inv2 = q.div_ceil(2);
            let mu_mod = if mu < 0 { q - 1 } else { 1 };
            let r1 = ((mu_mod as u128 + sq as u128) % q as u128 * inv2 as u128) % q as u128;
            let r2 = ((mu_mod as u128 + q as u128 - sq as u128) % q as u128 * inv2 as u128)
                % q as u128;
            vec![r1 as u64, r2 as u64]
        };

        let candidates: Vec<u64> = if self.r == 268_455_611 {
            let p1 = 6323u64;
            let p2 = 42457u64;
            let inv_p1 = crate::fp_ec::mod_inv(p1 % p2, p2);
            let mut out = Vec::new();
            for &a1 in &solve_prime(p1) {
                for &a2 in &solve_prime(p2) {
                    let t = ((a2 + p2 - (a1 % p2)) % p2) as u128 * inv_p1 as u128
                        % p2 as u128;
                    out.push(a1 + p1 * t as u64);
                }
            }
            out
        } else if self.r == 134_207_651 {
            let p1 = 8353u64;
            let p2 = 16067u64;
            let inv_p1 = crate::fp_ec::mod_inv(p1 % p2, p2);
            let mut out = Vec::new();
            for &a1 in &solve_prime(p1) {
                for &a2 in &solve_prime(p2) {
                    let t = ((a2 + p2 - (a1 % p2)) % p2) as u128 * inv_p1 as u128
                        % p2 as u128;
                    out.push(a1 + p1 * t as u64);
                }
            }
            out
        } else {
            solve_prime(self.r)
        };

        let tau_g = self.tau(self.generator);
        for lam in candidates {
            if self.scalar_mul(lam, self.generator) == tau_g {
                return lam;
            }
        }
        panic!("failed to find tau eigenvalue mod r={}", self.r);
    }
}
