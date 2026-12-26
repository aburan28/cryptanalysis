//! Exact counted prime-field (`F_p`), scalar-field (`F_r`), univariate polynomial (`F_p[z]`),
//! matrix rank / Berlekamp-Massey / 6x6 `L(3O)` determinant, and Short Weierstrass elliptic-curve
//! arithmetic for `P1553-DIVISOR-KRYLOV-20261223`.

#[derive(Clone, Copy, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub const fn new(seed: u64) -> Self {
        Self { state: seed }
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
    pub fn next_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        self.next_u64() % bound
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounters {
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
    pub fr_mul: u64,
    pub fr_inv: u64,
    pub table_ops: u64,
}

impl OpCounters {
    #[inline]
    pub const fn fp_ops(&self, inv_w: u64) -> u64 {
        self.fp_mul + self.fp_sqr + inv_w * self.fp_inv
    }

    #[inline]
    pub const fn fr_ops(&self, inv_w: u64) -> u64 {
        self.fr_mul + inv_w * self.fr_inv
    }

    #[inline]
    pub const fn total_ops(&self, inv_w: u64) -> u64 {
        self.fp_ops(inv_w) + self.fr_ops(inv_w) + self.table_ops
    }

    #[inline]
    pub const fn ops30(&self) -> u64 {
        self.total_ops(30)
    }

    pub fn add_assign(&mut self, rhs: OpCounters) {
        self.fp_mul += rhs.fp_mul;
        self.fp_sqr += rhs.fp_sqr;
        self.fp_inv += rhs.fp_inv;
        self.fr_mul += rhs.fr_mul;
        self.fr_inv += rhs.fr_inv;
        self.table_ops += rhs.table_ops;
    }
}

#[inline]
pub const fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    let m128 = m as u128;
    if s >= m128 {
        (s - m128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub const fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

#[inline]
pub const fn mod_neg(a: u64, m: u64) -> u64 {
    if a == 0 {
        0
    } else {
        m - a
    }
}

#[inline]
pub const fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    if m <= 0xFFFF_FFFF {
        (a * b) % m
    } else {
        (((a as u128) * (b as u128)) % (m as u128)) as u64
    }
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, m: u64) -> u64 {
    assert!(!a.is_multiple_of(m), "modular inverse of zero mod {m}");
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert!(r == 1, "non-invertible element {a} mod {m}");
    if t < 0 {
        (t + m as i128) as u64
    } else {
        t as u64
    }
}

#[inline]
pub fn fp_mul_c(a: u64, b: u64, p: u64, c: &mut OpCounters) -> u64 {
    c.fp_mul += 1;
    mod_mul(a, b, p)
}

#[inline]
pub fn fp_sqr_c(a: u64, p: u64, c: &mut OpCounters) -> u64 {
    c.fp_sqr += 1;
    mod_mul(a, a, p)
}

#[inline]
pub fn fp_inv_c(a: u64, p: u64, c: &mut OpCounters) -> u64 {
    c.fp_inv += 1;
    mod_inv(a, p)
}

/// Montgomery batch inversion over `F_p`. Zero entries map to `0`.
pub fn batch_inv_fp(
    inputs: &[u64],
    prefix: &mut [u64],
    outputs: &mut [u64],
    p: u64,
    c: &mut OpCounters,
) {
    let n = inputs.len();
    debug_assert_eq!(prefix.len(), n);
    debug_assert_eq!(outputs.len(), n);

    let mut acc = 1u64;
    let mut nonzero = 0usize;
    for i in 0..n {
        let v = inputs[i];
        if v == 0 {
            prefix[i] = 0;
        } else {
            prefix[i] = acc;
            acc = if nonzero == 0 {
                v
            } else {
                fp_mul_c(acc, v, p, c)
            };
            nonzero += 1;
        }
    }
    if nonzero == 0 {
        outputs.fill(0);
        return;
    }
    let mut inv_acc = fp_inv_c(acc, p, c);
    let mut remaining = nonzero;
    for i in (0..n).rev() {
        let v = inputs[i];
        if v == 0 {
            outputs[i] = 0;
        } else if remaining == 1 {
            outputs[i] = inv_acc;
            remaining = 0;
        } else {
            outputs[i] = fp_mul_c(inv_acc, prefix[i], p, c);
            inv_acc = fp_mul_c(inv_acc, v, p, c);
            remaining -= 1;
        }
    }
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if (n & 1) == 0 || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5u64;
    while d.saturating_mul(d) <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

pub fn largest_prime_factor(mut n: u64) -> u64 {
    let mut best = 1u64;
    while (n & 1) == 0 {
        best = 2;
        n >>= 1;
    }
    let mut d = 3u64;
    while d.saturating_mul(d) <= n {
        if n.is_multiple_of(d) {
            best = d;
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += 2;
    }
    if n > 1 {
        best = n;
    }
    best
}

pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    for _ in 0..64 {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut t2 = mod_mul(t, t, p);
        while t2 != 1 && i < m {
            t2 = mod_mul(t2, t2, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    None
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub id: String,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub cofactor: u64,
    pub g: Point,
    pub dp_bits: u32,
}

impl Curve {
    pub fn validate(&self) {
        assert!(is_prime(self.p), "{}: p is not prime", self.id);
        assert!(is_prime(self.r), "{}: r is not prime", self.id);
        assert_ne!(self.p, self.r, "{}: curve is anomalous", self.id);
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let disc = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        assert_ne!(disc, 0, "{}: curve is singular", self.id);
        assert_ne!(self.a % self.p, 0, "{}: j == 1728", self.id);
        assert_ne!(self.b % self.p, 0, "{}: j == 0", self.id);
        assert!(self.is_on_curve(self.g), "{}: G not on curve", self.id);
        assert_ne!(self.g, Point::Infinity, "{}: G == O", self.id);
        assert_eq!(
            self.scalar_mul_raw(self.r, self.g),
            Point::Infinity,
            "{}: rG != O",
            self.id
        );
    }

    #[inline]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine { x, y } => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let rhs = mod_add(
                    mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    #[inline]
    pub const fn neg_raw(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => Point::Affine {
                x,
                y: mod_neg(y, self.p),
            },
        }
    }

    #[inline]
    pub fn sub_raw(&self, p1: Point, p2: Point) -> Point {
        self.add_raw(p1, self.neg_raw(p2))
    }

    #[inline]
    pub fn add_raw(&self, p1: Point, p2: Point) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (q, Point::Infinity) => q,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Infinity;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let lam = mod_mul(num, mod_inv(den, p), p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine { x: x3, y: y3 }
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let lam = mod_mul(num, mod_inv(den, p), p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    #[inline]
    pub fn add_counted(&self, p1: Point, p2: Point, c: &mut OpCounters) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (q, Point::Infinity) => q,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Infinity;
                    }
                    let x1_sq = fp_sqr_c(x1, p, c);
                    let num = mod_add(mod_add(mod_add(x1_sq, x1_sq, p), x1_sq, p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let lam = fp_mul_c(num, fp_inv_c(den, p, c), p, c);
                    let x3 = mod_sub(mod_sub(fp_sqr_c(lam, p, c), x1, p), x2, p);
                    let y3 = mod_sub(fp_mul_c(lam, mod_sub(x1, x3, p), p, c), y1, p);
                    Point::Affine { x: x3, y: y3 }
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let lam = fp_mul_c(num, fp_inv_c(den, p, c), p, c);
                    let x3 = mod_sub(mod_sub(fp_sqr_c(lam, p, c), x1, p), x2, p);
                    let y3 = mod_sub(fp_mul_c(lam, mod_sub(x1, x3, p), p, c), y1, p);
                    Point::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    pub fn scalar_mul_raw(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_raw(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_raw(base, base);
            }
        }
        acc
    }

    pub fn scalar_mul_counted(&self, mut k: u64, mut base: Point, c: &mut OpCounters) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_counted(acc, base, c);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_counted(base, base, c);
            }
        }
        acc
    }

    /// Generate canonical `x`-small curve points `(x, min(y, p - y))` with `x >= 1`.
    pub fn canonical_points(&self, count: usize) -> Vec<(u64, u64)> {
        let p = self.p;
        let mut out = Vec::with_capacity(count);
        let mut x = 1u64;
        while out.len() < count && x < p {
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, p), mod_mul(self.a, x, p), p),
                self.b,
                p,
            );
            if let Some(y) = mod_sqrt(rhs, p) {
                let y_canon = y.min(mod_neg(y, p));
                out.push((x, y_canon));
            }
            x += 1;
        }
        assert_eq!(out.len(), count, "{}: insufficient canonical points", self.id);
        out
    }

    /// Generate canonical `x`-small points belonging to the prime-order subgroup `<G>` (`[r]P == O`).
    pub fn canonical_subgroup_points(&self, count: usize) -> Vec<(u64, u64)> {
        if self.cofactor == 1 {
            return self.canonical_points(count);
        }
        let p = self.p;
        let mut out = Vec::with_capacity(count);
        let mut x = 1u64;
        while out.len() < count && x < p {
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, p), mod_mul(self.a, x, p), p),
                self.b,
                p,
            );
            if let Some(y) = mod_sqrt(rhs, p) {
                let y_canon = y.min(mod_neg(y, p));
                let pt = Point::Affine { x, y: y_canon };
                if self.scalar_mul_raw(self.r, pt) == Point::Infinity {
                    out.push((x, y_canon));
                }
            }
            x += 1;
        }
        assert_eq!(
            out.len(),
            count,
            "{}: insufficient subgroup canonical points",
            self.id
        );
        out
    }

    /// Enumerate all affine points on `E(F_p)` (used on small curves `p <= 8209`).
    pub fn all_affine_points(&self) -> Vec<(u64, u64)> {
        let p = self.p;
        let mut out = Vec::with_capacity(p as usize);
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(self.a, x, p), p), self.b, p);
            if rhs == 0 {
                out.push((x, 0));
            } else if let Some(y) = mod_sqrt(rhs, p) {
                let yn = mod_neg(y, p);
                if y <= yn {
                    out.push((x, y));
                    out.push((x, yn));
                } else {
                    out.push((x, yn));
                    out.push((x, y));
                }
            }
        }
        out
    }
}

/// Exact group order `#E(F_p)` for toy primes `p <= 262147` via Legendre-symbol scan or BSGS.
pub fn curve_order_small(p: u64, a: u64, b: u64) -> u64 {
    assert!(p <= 300_000, "curve_order_small intended for p <= 300k");
    let mut order = 1u64; // Infinity
    let half = (p - 1) / 2;
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
        if rhs == 0 {
            order += 1;
        } else if mod_pow(rhs, half, p) == 1 {
            order += 2;
        }
    }
    order
}

/// Deterministically sample `count` distinct ordinary Short Weierstrass curves over `F_p`
/// (`j not in {0, 1728}`, `#E != p` non-anomalous, `#E != p + 1` non-supersingular, large prime subgroup `r >= p / 6`).
pub fn deterministic_ordinary_curves(p: u64, count: usize, stream_tag: &str, seed: u64) -> Vec<Curve> {
    assert!(is_prime(p));
    let mut rng = SplitMix64::new(seed ^ p.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let mut curves = Vec::with_capacity(count);
    let mut seen_ab: Vec<(u64, u64)> = Vec::with_capacity(count);

    for guard in 0..10_000u64 {
        if curves.len() >= count {
            break;
        }
        let a = rng.next_range(p - 1) + 1;
        let b = rng.next_range(p - 1) + 1;
        if seen_ab.contains(&(a, b)) {
            continue;
        }
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        if disc == 0 {
            continue;
        }
        let ord = curve_order_small(p, a, b);
        // Ordinary (trace t = p + 1 - ord not divisible by p => ord != p + 1) and non-anomalous (ord != p)
        if ord == p || ord == p + 1 {
            continue;
        }
        let r = largest_prime_factor(ord);
        if r < p / 6 || r < 43 {
            continue;
        }
        let cof = ord / r;
        // Find deterministic generator G of order r
        let mut g_opt = None;
        for x in 1..p {
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
            if let Some(y) = mod_sqrt(rhs, p) {
                let y_c = y.min(mod_neg(y, p));
                let tmp = Curve {
                    id: String::new(),
                    p,
                    a,
                    b,
                    r,
                    cofactor: cof,
                    g: Point::Affine { x, y: y_c },
                    dp_bits: 4,
                };
                let cand = tmp.scalar_mul_raw(cof, Point::Affine { x, y: y_c });
                if cand != Point::Infinity && tmp.scalar_mul_raw(r, cand) == Point::Infinity {
                    g_opt = Some(cand);
                    break;
                }
            }
        }
        if let Some(g) = g_opt {
            seen_ab.push((a, b));
            let idx = curves.len();
            let c = Curve {
                id: format!("p{p}_{stream_tag}_c{idx}_g{guard}"),
                p,
                a,
                b,
                r,
                cofactor: cof,
                g,
                dp_bits: 4,
            };
            c.validate();
            curves.push(c);
        }
    }
    assert_eq!(curves.len(), count, "failed to sample {count} ordinary curves at p={p}");
    curves
}

/// Sealed Part 3 end-to-end prime-order curves (`16b, 18b, 20b, 22b`) matching `SEEDS.json`.
pub fn sealed_e2e_curves() -> Vec<(u32, Curve)> {
    let specs = [
        (16u32, "p65521", 65_521u64, 1u64, 35u64, 65_761u64, 2u64, 36_051u64, 4u32),
        (18u32, "p262147", 262_147u64, 1u64, 6u64, 262_111u64, 2u64, 4u64, 5u32),
        (20u32, "p1048583", 1_048_583u64, 1u64, 104u64, 1_048_601u64, 4u64, 49_280u64, 6u32),
        (22u32, "p4194319", 4_194_319u64, 1u64, 57u64, 4_194_389u64, 2u64, 1_628_463u64, 7u32),
    ];
    let mut out = Vec::with_capacity(specs.len());
    for (bits, id, p, a, b, r, gx, gy, dp_bits) in specs {
        let c = Curve {
            id: id.to_string(),
            p,
            a,
            b,
            r,
            cofactor: 1,
            g: Point::Affine { x: gx, y: gy },
            dp_bits,
        };
        c.validate();
        out.push((bits, c));
    }
    out
}

/// Riemann-Roch `L(3O)` (`L(6O)`) basis vector `v(A) = (1, x, y, x^2, x*y, x^3) in F_p^6`.
#[inline]
pub fn rr_l3o_vec(x: u64, y: u64, p: u64) -> [u64; 6] {
    let x2 = mod_mul(x, x, p);
    let xy = mod_mul(x, y, p);
    let x3 = mod_mul(x2, x, p);
    [1, x % p, y % p, x2, xy, x3]
}

#[inline]
pub fn rr_l3o_vec_counted(x: u64, y: u64, p: u64, c: &mut OpCounters) -> [u64; 6] {
    let x2 = fp_sqr_c(x, p, c);
    let xy = fp_mul_c(x, y, p, c);
    let x3 = fp_mul_c(x2, x, p, c);
    [1, x % p, y % p, x2, xy, x3]
}

/// Exact `6x6` determinant over `F_p` via Gaussian elimination.
pub fn det6_fp(mat: &[[u64; 6]; 6], p: u64) -> u64 {
    let mut m = *mat;
    let mut sign_neg = false;
    let mut det = 1u64;
    for col in 0..6 {
        let mut piv = None;
        for (r, row) in m.iter().enumerate().skip(col) {
            if row[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(pr) = piv else {
            return 0;
        };
        if pr != col {
            m.swap(pr, col);
            sign_neg = !sign_neg;
        }
        let pval = m[col][col];
        det = mod_mul(det, pval, p);
        let inv_p = mod_inv(pval, p);
        let pivot_row = m[col];
        for row_r in m.iter_mut().skip(col + 1) {
            let factor = mod_mul(row_r[col], inv_p, p);
            if factor == 0 {
                continue;
            }
            row_r[col] = 0;
            for (val, &pv) in row_r.iter_mut().zip(pivot_row.iter()).skip(col + 1) {
                let sub = mod_mul(factor, pv, p);
                *val = mod_sub(*val, sub, p);
            }
        }
    }
    if sign_neg {
        mod_neg(det, p)
    } else {
        det
    }
}

/// Op-counted `6x6` determinant over `F_p`.
pub fn det6_fp_counted(mat: &[[u64; 6]; 6], p: u64, c: &mut OpCounters) -> u64 {
    let mut m = *mat;
    let mut sign_neg = false;
    let mut det = 1u64;
    for col in 0..6 {
        let mut piv = None;
        for (r, row) in m.iter().enumerate().skip(col) {
            if row[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(pr) = piv else {
            return 0;
        };
        if pr != col {
            m.swap(pr, col);
            sign_neg = !sign_neg;
        }
        let pval = m[col][col];
        det = fp_mul_c(det, pval, p, c);
        if col < 5 {
            let inv_p = fp_inv_c(pval, p, c);
            let pivot_row = m[col];
            for row_r in m.iter_mut().skip(col + 1) {
                if row_r[col] == 0 {
                    continue;
                }
                let factor = fp_mul_c(row_r[col], inv_p, p, c);
                row_r[col] = 0;
                for (val, &pv) in row_r.iter_mut().zip(pivot_row.iter()).skip(col + 1) {
                    let sub = fp_mul_c(factor, pv, p, c);
                    *val = mod_sub(*val, sub, p);
                }
            }
        }
    }
    if sign_neg {
        mod_neg(det, p)
    } else {
        det
    }
}

/// Exact `5x5` minor determinant over `F_p` (used to form the 6-entry cofactor vector of 5 rows).
pub fn det5_fp(mat: &[[u64; 5]; 5], p: u64) -> u64 {
    let mut m = *mat;
    let mut sign_neg = false;
    let mut det = 1u64;
    for col in 0..5 {
        let mut piv = None;
        for (r, row) in m.iter().enumerate().skip(col) {
            if row[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(pr) = piv else {
            return 0;
        };
        if pr != col {
            m.swap(pr, col);
            sign_neg = !sign_neg;
        }
        let pval = m[col][col];
        det = mod_mul(det, pval, p);
        if col < 4 {
            let inv_p = mod_inv(pval, p);
            let pivot_row = m[col];
            for row_r in m.iter_mut().skip(col + 1) {
                let factor = mod_mul(row_r[col], inv_p, p);
                if factor == 0 {
                    continue;
                }
                for (val, &pv) in row_r.iter_mut().zip(pivot_row.iter()).skip(col + 1) {
                    let sub = mod_mul(factor, pv, p);
                    *val = mod_sub(*val, sub, p);
                }
            }
        }
    }
    if sign_neg {
        mod_neg(det, p)
    } else {
        det
    }
}

/// Signed cofactor row `w in F_p^6` of 5 vectors `(v1..v5)` such that
/// `det(v1, v2, v3, v4, v5, v6) == sum_{c=0}^5 w[c] * v6[c] (mod p)` identically.
pub fn cofactor_vec5_fp(rows: &[[u64; 6]; 5], p: u64) -> [u64; 6] {
    let mut out = [0u64; 6];
    for (skip_col, out_slot) in out.iter_mut().enumerate() {
        let mut sub = [[0u64; 5]; 5];
        for (sub_row, src_row) in sub.iter_mut().zip(rows.iter()) {
            let mut dst = 0usize;
            for (c, &val) in src_row.iter().enumerate() {
                if c != skip_col {
                    sub_row[dst] = val;
                    dst += 1;
                }
            }
        }
        let minor = det5_fp(&sub, p);
        // Row 6 (0-indexed row 5) cofactor sign is (-1)^(5 + skip_col)
        if ((5 + skip_col) & 1) == 1 {
            *out_slot = mod_neg(minor, p);
        } else {
            *out_slot = minor;
        }
    }
    out
}

/// Incremental streaming row-echelon rank reducer over `F_p` (`ncols` columns).
pub struct StreamingRankFp {
    p: u64,
    ncols: usize,
    pivot_cols: Vec<usize>,
    pivot_rows: Vec<Vec<u64>>,
}

impl StreamingRankFp {
    pub fn new(ncols: usize, max_expected_rank: usize, p: u64) -> Self {
        Self {
            p,
            ncols,
            pivot_cols: Vec::with_capacity(max_expected_rank),
            pivot_rows: Vec::with_capacity(max_expected_rank),
        }
    }

    pub fn push_row(&mut self, row: &mut [u64]) {
        debug_assert_eq!(row.len(), self.ncols);
        let p = self.p;
        for (idx, &pcol) in self.pivot_cols.iter().enumerate() {
            let factor = row[pcol];
            if factor == 0 {
                continue;
            }
            let prow = &self.pivot_rows[idx];
            row[pcol] = 0;
            for j in (pcol + 1)..self.ncols {
                let pv = prow[j];
                if pv != 0 {
                    row[j] = mod_sub(row[j], mod_mul(factor, pv, p), p);
                }
            }
        }
        let mut new_piv = None;
        for (j, &v) in row.iter().enumerate() {
            if v != 0 {
                new_piv = Some(j);
                break;
            }
        }
        if let Some(pcol) = new_piv {
            let inv = mod_inv(row[pcol], p);
            row[pcol] = 1;
            for v in row.iter_mut().skip(pcol + 1) {
                if *v != 0 {
                    *v = mod_mul(*v, inv, p);
                }
            }
            self.pivot_cols.push(pcol);
            self.pivot_rows.push(row.to_vec());
        }
    }

    #[inline]
    pub fn rank(&self) -> usize {
        self.pivot_cols.len()
    }
}

/// Exact dense matrix rank over `F_p` for an `nrows x ncols` row-major buffer.
/// Automatically transposes when `nrows > ncols` so Gaussian elimination works on `min(nrows, ncols)` rows.
pub fn dense_matrix_rank_fp(buf: &[u64], nrows: usize, ncols: usize, p: u64) -> usize {
    assert_eq!(buf.len(), nrows * ncols);
    if nrows <= ncols {
        let mut red = StreamingRankFp::new(ncols, nrows, p);
        let mut tmp = vec![0u64; ncols];
        for r in 0..nrows {
            tmp.copy_from_slice(&buf[r * ncols..(r + 1) * ncols]);
            red.push_row(&mut tmp);
            if red.rank() == nrows {
                break;
            }
        }
        red.rank()
    } else {
        let mut red = StreamingRankFp::new(nrows, ncols, p);
        let mut tmp = vec![0u64; nrows];
        for c in 0..ncols {
            for r in 0..nrows {
                tmp[r] = buf[r * ncols + c];
            }
            red.push_row(&mut tmp);
            if red.rank() == ncols {
                break;
            }
        }
        red.rank()
    }
}

// ============================================================================
// Univariate polynomials over `F_p[z]` (low-degree first: `c[0] + c[1]*z + ...`)
// ============================================================================

pub fn poly_trim(poly: &mut Vec<u64>) {
    while poly.last() == Some(&0) {
        poly.pop();
    }
}

pub fn poly_make_monic(poly: &mut Vec<u64>, p: u64, c: &mut OpCounters) {
    poly_trim(poly);
    let Some(&lc) = poly.last() else {
        return;
    };
    if lc != 1 {
        let inv = fp_inv_c(lc, p, c);
        for coeff in poly.iter_mut() {
            *coeff = fp_mul_c(*coeff, inv, p, c);
        }
    }
}

pub fn poly_mul_counted(a: &[u64], b: &[u64], p: u64, c: &mut OpCounters) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            let prod = fp_mul_c(ai, bj, p, c);
            out[i + j] = mod_add(out[i + j], prod, p);
        }
    }
    poly_trim(&mut out);
    out
}

pub fn poly_rem_counted(dividend: &[u64], divisor: &[u64], p: u64, c: &mut OpCounters) -> Vec<u64> {
    let mut rem = dividend.to_vec();
    poly_trim(&mut rem);
    let mut div = divisor.to_vec();
    poly_trim(&mut div);
    assert!(!div.is_empty(), "polynomial division by zero");
    let ddeg = div.len() - 1;
    let dlc = div[ddeg];
    let inv_dlc = if dlc == 1 { 1 } else { fp_inv_c(dlc, p, c) };
    while rem.len() > ddeg {
        let rdeg = rem.len() - 1;
        let shift = rdeg - ddeg;
        let lead = rem[rdeg];
        let factor = if inv_dlc == 1 {
            lead
        } else {
            fp_mul_c(lead, inv_dlc, p, c)
        };
        rem.pop();
        if factor != 0 {
            for j in 0..ddeg {
                let dv = div[j];
                if dv != 0 {
                    let sub = fp_mul_c(factor, dv, p, c);
                    rem[shift + j] = mod_sub(rem[shift + j], sub, p);
                }
            }
        }
        poly_trim(&mut rem);
    }
    rem
}

pub fn poly_gcd_counted(a: &[u64], b: &[u64], p: u64, c: &mut OpCounters) -> Vec<u64> {
    let mut u = a.to_vec();
    let mut v = b.to_vec();
    poly_trim(&mut u);
    poly_trim(&mut v);
    while !v.is_empty() {
        let r = poly_rem_counted(&u, &v, p, c);
        u = v;
        v = r;
    }
    poly_make_monic(&mut u, p, c);
    u
}

pub fn poly_eval_counted(poly: &[u64], z: u64, p: u64, c: &mut OpCounters) -> u64 {
    let mut acc = 0u64;
    for &coeff in poly.iter().rev() {
        acc = mod_add(fp_mul_c(acc, z, p, c), coeff, p);
    }
    acc
}

/// Exact Berlekamp-Massey algorithm over `F_p`.
/// Given sequence `s[0..2d]` with `s[t] = u^T M^t v`, returns the monic minimal linear recurrence
/// polynomial `mu(z) = z^L + c_{L-1} z^{L-1} + ... + c_0` (low-degree first `[c_0, ..., c_{L-1}, 1]`)
/// annihilating `(s_t)`: `s_{t+L} + sum_{j=0}^{L-1} c_j s_{t+j} == 0`.
pub fn berlekamp_massey_fp(seq: &[u64], p: u64, counters: &mut OpCounters) -> Vec<u64> {
    let mut c_poly = vec![1u64]; // C(D) = 1 + c_1 D + ... + c_L D^L
    let mut b_poly = vec![1u64];
    let mut l_deg = 0usize;
    let mut m_shift = 1usize;
    let mut b_prev = 1u64;

    for (n, &sn) in seq.iter().enumerate() {
        let mut disc = sn;
        for i in 1..=l_deg {
            if c_poly[i] != 0 && seq[n - i] != 0 {
                let term = fp_mul_c(c_poly[i], seq[n - i], p, counters);
                disc = mod_add(disc, term, p);
            }
        }
        if disc == 0 {
            m_shift += 1;
        } else if 2 * l_deg <= n {
            let t_copy = c_poly.clone();
            let coef = fp_mul_c(disc, fp_inv_c(b_prev, p, counters), p, counters);
            let need = b_poly.len() + m_shift;
            if c_poly.len() < need {
                c_poly.resize(need, 0);
            }
            for (j, &bj) in b_poly.iter().enumerate() {
                if bj != 0 {
                    let sub = fp_mul_c(coef, bj, p, counters);
                    c_poly[j + m_shift] = mod_sub(c_poly[j + m_shift], sub, p);
                }
            }
            l_deg = n + 1 - l_deg;
            b_poly = t_copy;
            b_prev = disc;
            m_shift = 1;
        } else {
            let coef = fp_mul_c(disc, fp_inv_c(b_prev, p, counters), p, counters);
            let need = b_poly.len() + m_shift;
            if c_poly.len() < need {
                c_poly.resize(need, 0);
            }
            for (j, &bj) in b_poly.iter().enumerate() {
                if bj != 0 {
                    let sub = fp_mul_c(coef, bj, p, counters);
                    c_poly[j + m_shift] = mod_sub(c_poly[j + m_shift], sub, p);
                }
            }
            m_shift += 1;
        }
    }

    // Convert connection polynomial C(D) = 1 + c_1 D + ... + c_L D^L into monic characteristic/minimal
    // polynomial mu(z) = z^L + c_1 z^{L-1} + ... + c_L (low-degree first: [c_L, ..., c_1, 1]).
    c_poly.resize(l_deg + 1, 0);
    let mut mu = vec![0u64; l_deg + 1];
    for i in 0..=l_deg {
        mu[l_deg - i] = c_poly[i];
    }
    mu
}

/// Ordinary least squares slope `d(y) / d(x)` on `(xs, ys)`.
pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    assert!(xs.len() >= 2);
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0f64;
    let mut den = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    num / den
}

/// Median of a slice of `u64` values (rounded down on even lengths).
pub fn median_u64(vals: &[u64]) -> u64 {
    assert!(!vals.is_empty());
    let mut v = vals.to_vec();
    v.sort_unstable();
    let mid = v.len() / 2;
    if (v.len() & 1) == 1 {
        v[mid]
    } else {
        (v[mid - 1] + v[mid]) / 2
    }
}

/// Read peak resident set size (`VmHWM` in KiB) from `/proc/self/status` on Linux.
pub fn peak_rss_kb() -> u64 {
    let Ok(txt) = std::fs::read_to_string("/proc/self/status") else {
        return 0;
    };
    for line in txt.lines() {
        if let Some(rest) = line.strip_prefix("VmHWM:") {
            if let Some(tok) = rest.split_whitespace().next() {
                if let Ok(v) = tok.parse::<u64>() {
                    return v;
                }
            }
        }
    }
    0
}
