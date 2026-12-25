#![forbid(unsafe_code)]

use std::cell::Cell;

/// Binary finite field F_{2^k} for 2 <= k <= 14 with verified irreducible modulus
/// and L1-cached log/exp lookup tables plus exact op counting.
#[derive(Clone, Debug)]
pub struct Gf2k {
    pub k: usize,
    pub mod_poly: u32,
    pub order: usize, // 2^k
    pub exp_tbl: Vec<u16>,
    pub log_tbl: Vec<u16>,
    pub mul_count: Cell<u64>,
    pub add_count: Cell<u64>,
}

impl Gf2k {
    /// Standard primitive/irreducible polynomials over F_2 for k in {4, 5, 7, 8, 9, 11, 13}.
    pub fn standard(k: usize) -> Self {
        let mod_poly = match k {
            4 => 0b1_0011,               // z^4 + z + 1
            5 => 0b10_0101,              // z^5 + z^2 + 1
            7 => 0b1000_0011,            // z^7 + z + 1
            8 => 0b1_0001_1011,          // z^8 + z^4 + z^3 + z + 1 (AES / msolve)
            9 => 0b10_0001_0001,         // z^9 + z^4 + 1
            11 => 0b1000_0000_0101,      // z^11 + z^2 + 1
            13 => 0b10_0000_0001_1011,   // z^13 + z^4 + z^3 + z + 1
            _ => panic!("unsupported k={k}"),
        };
        Self::new(k, mod_poly)
    }

    pub fn new(k: usize, mod_poly: u32) -> Self {
        assert!((2..=14).contains(&k));
        assert!(
            is_irreducible_f2(mod_poly, k),
            "modulus 0x{mod_poly:x} not irreducible of deg {k}"
        );
        let order = 1usize << k;
        let qm1 = order - 1;
        // Find a primitive element g in F_{2^k}^*
        let mut gen = 2u16;
        let mut exp_tbl = vec![0u16; 2 * qm1 + 2];
        let mut log_tbl = vec![0u16; order];
        loop {
            let mut cur = 1u16;
            let mut seen = vec![false; order];
            let mut ok = true;
            for i in 0..qm1 {
                if seen[cur as usize] {
                    ok = false;
                    break;
                }
                seen[cur as usize] = true;
                exp_tbl[i] = cur;
                exp_tbl[i + qm1] = cur;
                log_tbl[cur as usize] = i as u16;
                cur = raw_mul(cur, gen, k, mod_poly);
            }
            if ok && cur == 1 {
                break;
            }
            gen += 1;
            assert!((gen as usize) < order, "no primitive element found");
        }
        Self {
            k,
            mod_poly,
            order,
            exp_tbl,
            log_tbl,
            mul_count: Cell::new(0),
            add_count: Cell::new(0),
        }
    }

    pub fn reset_counts(&self) {
        self.mul_count.set(0);
        self.add_count.set(0);
    }

    pub fn counts(&self) -> (u64, u64) {
        (self.mul_count.get(), self.add_count.get())
    }

    #[inline]
    pub fn add(&self, a: u16, b: u16) -> u16 {
        self.add_count.set(self.add_count.get() + 1);
        a ^ b
    }

    #[inline]
    pub fn mul(&self, a: u16, b: u16) -> u16 {
        self.mul_count.set(self.mul_count.get() + 1);
        if a == 0 || b == 0 {
            return 0;
        }
        let idx = (self.log_tbl[a as usize] as usize) + (self.log_tbl[b as usize] as usize);
        self.exp_tbl[idx]
    }

    #[inline]
    pub fn mul_fast(&self, a: u16, b: u16) -> u16 {
        if a == 0 || b == 0 {
            return 0;
        }
        let idx = (self.log_tbl[a as usize] as usize) + (self.log_tbl[b as usize] as usize);
        self.exp_tbl[idx]
    }

    #[inline]
    pub fn sq(&self, a: u16) -> u16 {
        self.mul(a, a)
    }

    pub fn pow(&self, mut a: u16, mut e: u64) -> u16 {
        let mut r = 1u16;
        while e > 0 {
            if (e & 1) != 0 {
                r = self.mul(r, a);
            }
            e >>= 1;
            if e > 0 {
                a = self.sq(a);
            }
        }
        r
    }

    #[inline]
    pub fn inv(&self, a: u16) -> u16 {
        assert!(a != 0, "Gf2k::inv(0)");
        self.mul_count.set(self.mul_count.get() + 1);
        let qm1 = self.order - 1;
        let lg = self.log_tbl[a as usize] as usize;
        if lg == 0 {
            1
        } else {
            self.exp_tbl[qm1 - lg]
        }
    }

    /// Exact characteristic-2 square root: a^{2^{k-1}}.
    pub fn sqrt(&self, a: u16) -> u16 {
        if a == 0 {
            return 0;
        }
        let mut r = a;
        for _ in 0..(self.k - 1) {
            r = self.sq(r);
        }
        r
    }

    /// Frobenius pi_4 : x -> x^{16} on F_{2^k}.
    pub fn frob4(&self, a: u16) -> u16 {
        let mut r = a;
        for _ in 0..4 {
            r = self.sq(r);
        }
        r
    }

    /// Exact bit-ops for one schoolbook F_{2^k} multiplication (k^2 AND + k(k-1) XOR + reduction).
    pub fn schoolbook_mul_bitops(&self) -> u64 {
        let k = self.k as u64;
        let red_terms = (self.mod_poly.count_ones() as u64).saturating_sub(1);
        k * k + k * (k - 1) + (k - 1) * red_terms
    }
}

pub fn raw_mul(a: u16, b: u16, k: usize, mod_poly: u32) -> u16 {
    let mut r = 0u32;
    let au = a as u32;
    let bu = b as u32;
    for i in 0..k {
        if ((bu >> i) & 1) != 0 {
            r ^= au << i;
        }
    }
    for i in (k..=(2 * k - 2)).rev() {
        if ((r >> i) & 1) != 0 {
            r ^= mod_poly << (i - k);
        }
    }
    r as u16
}

fn poly_gcd_f2(mut a: u32, mut b: u32) -> u32 {
    while b != 0 {
        let da = 31 - a.leading_zeros() as i32;
        let db = 31 - b.leading_zeros() as i32;
        if da < db {
            std::mem::swap(&mut a, &mut b);
            continue;
        }
        a ^= b << (da - db);
    }
    a
}

fn poly_mul_mod_f2(a: u32, b: u32, mod_poly: u32, deg: usize) -> u32 {
    let mut r = 0u64;
    let au = a as u64;
    let bu = b as u64;
    for i in 0..deg {
        if ((bu >> i) & 1) != 0 {
            r ^= au << i;
        }
    }
    let mp = mod_poly as u64;
    for i in (deg..=(2 * deg - 2)).rev() {
        if ((r >> i) & 1) != 0 {
            r ^= mp << (i - deg);
        }
    }
    r as u32
}

pub fn is_irreducible_f2(mod_poly: u32, deg: usize) -> bool {
    if (mod_poly >> deg) != 1 || (mod_poly & 1) == 0 {
        return false;
    }
    // Rabin test: x^{2^deg} == x mod f, and gcd(x^{2^{deg/p}} - x, f) == 1 for prime p | deg
    let mut x_pow = 2u32; // x
    for i in 1..=deg {
        x_pow = poly_mul_mod_f2(x_pow, x_pow, mod_poly, deg);
        if deg.is_multiple_of(i) && i < deg && is_prime_usize(deg / i) {
            let g = poly_gcd_f2(x_pow ^ 2, mod_poly);
            if g != 1 {
                return false;
            }
        }
    }
    x_pow == 2
}

pub fn is_prime_usize(n: usize) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 1;
    }
    true
}

/// Element of degree-4 tower F_{2^{4k}} = F_{2^k}[t]/(t^4 + t + 1) (valid for odd k).
pub type Ext4 = [u16; 4];

pub const EXT4_ZERO: Ext4 = [0, 0, 0, 0];
pub const EXT4_ONE: Ext4 = [1, 0, 0, 0];

/// Quartic extension arithmetic over Gf2k with modulus t^4 + t + 1 (or t^4 + t + alpha).
#[derive(Clone, Debug)]
pub struct Tower4 {
    pub base: Gf2k,
    pub alpha: u16, // t^4 + t + alpha; alpha = 1 for odd k (gcd(4,k)=1)
    pub gamma_tr1: Ext4,
}

impl Tower4 {
    pub fn new_odd_k(k: usize) -> Self {
        assert!(k % 2 == 1, "k must be odd for t^4 + t + 1 irreducibility");
        let base = Gf2k::standard(k);
        let mut t = Self {
            base,
            alpha: 1,
            gamma_tr1: EXT4_ZERO,
        };
        t.gamma_tr1 = t.find_trace_one();
        t
    }

    fn find_trace_one(&self) -> Ext4 {
        for j in 0..4 {
            for v in 1..self.base.order {
                let mut e = EXT4_ZERO;
                e[j] = v as u16;
                if self.trace_f2(e) == 1 {
                    return e;
                }
            }
        }
        panic!("failed to find trace-1 element");
    }

    #[inline]
    pub fn add(&self, a: Ext4, b: Ext4) -> Ext4 {
        [
            self.base.add(a[0], b[0]),
            self.base.add(a[1], b[1]),
            self.base.add(a[2], b[2]),
            self.base.add(a[3], b[3]),
        ]
    }

    /// Karatsuba multiplication in F_Q[t]/(t^4 + t + alpha): exact 9 F_Q multiplications!
    pub fn mul(&self, a: Ext4, b: Ext4) -> Ext4 {
        // Split a = A0 + A1 t^2, b = B0 + B1 t^2
        // 3 degree-2 Karatsuba products -> 9 F_Q mults total!
        let f = &self.base;
        let mul2 = |x0: u16, x1: u16, y0: u16, y1: u16| -> [u16; 3] {
            let p0 = f.mul(x0, y0);
            let p2 = f.mul(x1, y1);
            let p1 = f.add(
                f.add(f.mul(f.add(x0, x1), f.add(y0, y1)), p0),
                p2,
            );
            [p0, p1, p2]
        };
        let z0 = mul2(a[0], a[1], b[0], b[1]);
        let z2 = mul2(a[2], a[3], b[2], b[3]);
        let z1_raw = mul2(
            f.add(a[0], a[2]),
            f.add(a[1], a[3]),
            f.add(b[0], b[2]),
            f.add(b[1], b[3]),
        );
        let mut res = [0u16; 7];
        res[0] = z0[0];
        res[1] = z0[1];
        res[2] = f.add(z0[2], f.add(f.add(z1_raw[0], z0[0]), z2[0]));
        res[3] = f.add(f.add(z1_raw[1], z0[1]), z2[1]);
        res[4] = f.add(z2[0], f.add(f.add(z1_raw[2], z0[2]), z2[2]));
        res[5] = z2[1];
        res[6] = z2[2];
        // Reduce mod t^4 + t + alpha
        for i in (4..7).rev() {
            let c = res[i];
            if c != 0 {
                res[i - 3] = f.add(res[i - 3], c);
                let ca = if self.alpha == 1 {
                    c
                } else {
                    f.mul(c, self.alpha)
                };
                res[i - 4] = f.add(res[i - 4], ca);
            }
        }
        [res[0], res[1], res[2], res[3]]
    }

    pub fn sq(&self, a: Ext4) -> Ext4 {
        let f = &self.base;
        let s0 = f.sq(a[0]);
        let s1 = f.sq(a[1]);
        let s2 = f.sq(a[2]);
        let s3 = f.sq(a[3]);
        // s0 + s1 t^2 + s2 t^4 + s3 t^6 mod (t^4 + t + alpha)
        // t^4 = t + alpha, t^6 = t^3 + alpha t^2
        let s2a = if self.alpha == 1 { s2 } else { f.mul(s2, self.alpha) };
        let s3a = if self.alpha == 1 { s3 } else { f.mul(s3, self.alpha) };
        [
            f.add(s0, s2a),
            s2,
            f.add(s1, s3a),
            s3,
        ]
    }

    /// Frobenius F_Q-automorphism: sigma(x) = x^Q = x^{2^k}.
    pub fn frob_q(&self, mut a: Ext4) -> Ext4 {
        for _ in 0..self.base.k {
            a = self.sq(a);
        }
        a
    }

    /// Frobenius pi_4: x -> x^{16} (fixes F_{2^4} = F_2[t]/(t^4+t+1), acts with order k on F_Q).
    pub fn frob4(&self, mut a: Ext4) -> Ext4 {
        for _ in 0..4 {
            a = self.sq(a);
        }
        a
    }

    /// Itoh-Tsujii inversion via norm down to F_Q!
    pub fn inv(&self, a: Ext4) -> Ext4 {
        assert!(a != EXT4_ZERO, "Tower4::inv(0)");
        // a^{Q + Q^2 + Q^3} = a^Q * (a^Q * a^{Q^2})^Q -> norm N = a * a^{Q+Q^2+Q^3} in F_Q!
        let a1 = self.frob_q(a);
        let a2 = self.frob_q(a1);
        let a3 = self.frob_q(a2);
        let a12 = self.mul(a1, a2);
        let conj = self.mul(a12, a3);
        let norm = self.mul(a, conj);
        debug_assert_eq!(norm[1], 0);
        debug_assert_eq!(norm[2], 0);
        debug_assert_eq!(norm[3], 0);
        let inv_n = self.base.inv(norm[0]);
        [
            self.base.mul(conj[0], inv_n),
            self.base.mul(conj[1], inv_n),
            self.base.mul(conj[2], inv_n),
            self.base.mul(conj[3], inv_n),
        ]
    }

    pub fn trace_f2(&self, a: Ext4) -> u16 {
        let mut s = EXT4_ZERO;
        let mut x = a;
        for _ in 0..(4 * self.base.k) {
            s = self.add(s, x);
            x = self.sq(x);
        }
        s[0] & 1
    }

    /// Solve z^2 + z = c in F_{2^{4k}} (exists iff Tr(c) == 0).
    pub fn solve_quad(&self, c: Ext4) -> Option<Ext4> {
        if self.trace_f2(c) != 0 {
            return None;
        }
        let m = 4 * self.base.k;
        let mut z = EXT4_ZERO;
        let mut g = self.gamma_tr1;
        let mut csum = EXT4_ZERO;
        let mut cp = c;
        for _ in 0..m {
            z = self.add(z, self.mul(g, csum));
            csum = self.add(csum, cp);
            cp = self.sq(cp);
            g = self.sq(g);
        }
        debug_assert_eq!(self.add(self.sq(z), z), c);
        Some(z)
    }

    pub fn embed_f16(c: u16) -> Ext4 {
        [
            c & 1,
            (c >> 1) & 1,
            (c >> 2) & 1,
            (c >> 3) & 1,
        ]
    }
}

/// Affine point on ordinary binary curve E: y^2 + xy = x^3 + a x^2 + b.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Aff(Ext4, Ext4),
}

#[derive(Clone, Debug)]
pub struct BinCurve {
    pub tower: Tower4,
    pub a: Ext4,
    pub b: Ext4,
}

impl BinCurve {
    pub fn new(k: usize, a_f16: u16, b_f16: u16) -> Self {
        let tower = Tower4::new_odd_k(k);
        let a = Tower4::embed_f16(a_f16);
        let b = Tower4::embed_f16(b_f16);
        Self { tower, a, b }
    }

    #[cfg(test)]
    pub fn is_on_curve(&self, p: EcPoint) -> bool {
        match p {
            EcPoint::Inf => true,
            EcPoint::Aff(x, y) => {
                let t = &self.tower;
                let lhs = t.add(t.sq(y), t.mul(x, y));
                let x2 = t.sq(x);
                let rhs = t.add(t.add(t.mul(x2, x), t.mul(self.a, x2)), self.b);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, p: EcPoint) -> EcPoint {
        match p {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Aff(x, y) => EcPoint::Aff(x, self.tower.add(x, y)),
        }
    }

    pub fn frob4(&self, p: EcPoint) -> EcPoint {
        match p {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Aff(x, y) => EcPoint::Aff(self.tower.frob4(x), self.tower.frob4(y)),
        }
    }

    pub fn add(&self, p: EcPoint, q: EcPoint) -> EcPoint {
        let t = &self.tower;
        match (p, q) {
            (EcPoint::Inf, r) | (r, EcPoint::Inf) => r,
            (EcPoint::Aff(x1, y1), EcPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 != y2 || x1 == EXT4_ZERO {
                        return EcPoint::Inf;
                    }
                    let lam = t.add(x1, t.mul(y1, t.inv(x1)));
                    let x3 = t.add(t.add(t.sq(lam), lam), self.a);
                    let y3 = t.add(t.sq(x1), t.mul(t.add(lam, EXT4_ONE), x3));
                    EcPoint::Aff(x3, y3)
                } else {
                    let lam = t.mul(t.add(y1, y2), t.inv(t.add(x1, x2)));
                    let x3 = t.add(t.add(t.add(t.add(t.sq(lam), lam), x1), x2), self.a);
                    let y3 = t.add(t.add(t.mul(lam, t.add(x1, x3)), x3), y1);
                    EcPoint::Aff(x3, y3)
                }
            }
        }
    }

    /// Affine point addition with externally supplied (pre-batched Montgomery) inverse `inv_dx`.
    pub fn add_with_inv(&self, x1: Ext4, y1: Ext4, x2: Ext4, y2: Ext4, inv_dx: Ext4) -> EcPoint {
        let t = &self.tower;
        let lam = t.mul(t.add(y1, y2), inv_dx);
        let x3 = t.add(t.add(t.add(t.add(t.sq(lam), lam), x1), x2), self.a);
        let y3 = t.add(t.add(t.mul(lam, t.add(x1, x3)), x3), y1);
        EcPoint::Aff(x3, y3)
    }

    pub fn scalar_mul(&self, mut n: u64, mut base: EcPoint) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while n > 0 {
            if (n & 1) != 0 {
                acc = self.add(acc, base);
            }
            n >>= 1;
            if n > 0 {
                base = self.add(base, base);
            }
        }
        acc
    }

    /// Lift x in F_{2^{4k}} to the canonical pair (x, y) if it lies on E.
    pub fn lift_x(&self, x: Ext4) -> Option<(EcPoint, EcPoint)> {
        let t = &self.tower;
        if x == EXT4_ZERO {
            // y^2 = b => y = b^{2^{4k-1}}
            let mut y = self.b;
            for _ in 0..(4 * t.base.k - 1) {
                y = t.sq(y);
            }
            let p = EcPoint::Aff(x, y);
            return Some((p, p));
        }
        let x2 = t.sq(x);
        let rhs = t.add(t.add(t.mul(x2, x), t.mul(self.a, x2)), self.b);
        let c = t.mul(rhs, t.inv(x2));
        let z = t.solve_quad(c)?;
        let y = t.mul(x, z);
        let y2 = t.add(x, y);
        // Canonicalize y by lexicographic order
        if y <= y2 {
            Some((EcPoint::Aff(x, y), EcPoint::Aff(x, y2)))
        } else {
            Some((EcPoint::Aff(x, y2), EcPoint::Aff(x, y)))
        }
    }

    /// All factor-base points with x in F_{2^k}^* (one canonical point per x, plus its negation).
    pub fn factor_base_x(&self) -> Vec<(u16, EcPoint)> {
        let mut out = Vec::new();
        for x0 in 1..self.tower.base.order {
            let x = [x0 as u16, 0, 0, 0];
            if let Some((p, _)) = self.lift_x(x) {
                out.push((x0 as u16, p));
            }
        }
        out
    }

    /// Canonicalize x in F_{2^k} under pi_4 orbit: returns (min_x_in_orbit, frob_shift j such that pi_4^j(min_x) = x).
    pub fn orbit_canonical(&self, x0: u16) -> (u16, usize) {
        let k = self.tower.base.k;
        let mut best = x0;
        let mut best_step = 0usize;
        let mut cur = x0;
        for step in 0..k {
            if cur < best {
                best = cur;
                best_step = step;
            }
            cur = self.tower.base.frob4(cur);
        }
        // pi_4^{best_step}(x0) = best => pi_4^{(k - best_step) % k}(best) = x0
        (best, (k - best_step) % k)
    }
}

/// Count exact curve order over F_{2^4} for (a, b) in F_{2^4}.
pub fn count_e_f16(a: u16, b: u16) -> u64 {
    let f = Gf2k::standard(4);
    let mut cnt = 1u64;
    for x in 0..16u16 {
        let x2 = f.mul(x, x);
        let rhs = f.mul(x2, x) ^ f.mul(a, x2) ^ b;
        for y in 0..16u16 {
            if (f.mul(y, y) ^ f.mul(x, y)) == rhs {
                cnt += 1;
            }
        }
    }
    cnt
}
