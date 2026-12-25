//! Prime-field F_p, Short Weierstrass E(F_p) arithmetic (affine + Jacobian + W=16 Montgomery
//! batching + fixed-base 4-bit comb + Pippenger MSM), and unified cost/memory accounting.

use std::collections::HashMap;

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub group_ops: u64,
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
    pub table_lookups: u64,
    pub dp_stored: u64,
    pub peak_table_entries: usize,
    pub peak_memory_bytes: usize,
    pub preprocess_steps: u64,
    pub stage1_steps: u64,
    pub stage2_steps: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fp_mul + self.fp_sqr + 30 * self.fp_inv
    }

    pub fn total_cheon_steps(&self) -> u64 {
        self.preprocess_steps + self.stage1_steps + self.stage2_steps
    }

    pub fn record_memory(&mut self, entries: usize, bytes: usize) {
        if entries > self.peak_table_entries {
            self.peak_table_entries = entries;
        }
        if bytes > self.peak_memory_bytes {
            self.peak_memory_bytes = bytes;
        }
    }
}

/// Deterministic SplitMix64 PRNG.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        self.next_u64() % bound
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    let m128 = m as u128;
    if s >= m128 {
        (s - m128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, m: u64) -> u64 {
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
    assert_eq!(r, 1, "mod_inv requires gcd(a, m) == 1");
    if t < 0 {
        (t + m as i128) as u64
    } else {
        t as u64
    }
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let d = (n - 1) >> (n - 1).trailing_zeros();
    let s = (n - 1).trailing_zeros();
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    while ((x + 1) as u128) * ((x + 1) as u128) <= n as u128 {
        x += 1;
    }
    x
}

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut factors = Vec::new();
    let mut d = 2u64;
    while d * d <= n && d <= 1_000_000 {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            factors.push((d, e));
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        if is_prime_u64(n) {
            factors.push((n, 1));
        } else {
            // Pollard rho fallback for any composite <= 2^45
            let mut stack = vec![n];
            let mut raw = Vec::new();
            while let Some(cur) = stack.pop() {
                if cur == 1 {
                    continue;
                }
                if is_prime_u64(cur) {
                    raw.push(cur);
                    continue;
                }
                let mut found = 1u64;
                'seed_loop: for c in 1u64..100 {
                    let mut x = 2u64;
                    let mut y = 2u64;
                    let mut g = 1u64;
                    let mut steps = 0u64;
                    while g == 1 && steps < 200_000 {
                        x = mod_add(mod_mul(x, x, cur), c, cur);
                        y = mod_add(mod_mul(y, y, cur), c, cur);
                        y = mod_add(mod_mul(y, y, cur), c, cur);
                        let diff = x.abs_diff(y);
                        g = gcd_u64(diff, cur);
                        steps += 1;
                    }
                    if g > 1 && g < cur {
                        found = g;
                        break 'seed_loop;
                    }
                }
                assert!(found > 1 && found < cur, "failed to factor {cur}");
                stack.push(found);
                stack.push(cur / found);
            }
            raw.sort_unstable();
            for p in raw {
                if let Some(last) = factors.last_mut() {
                    if last.0 == p {
                        last.1 += 1;
                        continue;
                    }
                }
                factors.push((p, 1));
            }
        }
    }
    factors.sort_unstable_by_key(|&(p, _)| p);
    factors
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct AffinePoint {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl AffinePoint {
    pub const INF: Self = Self {
        x: 0,
        y: 0,
        inf: true,
    };

    pub const fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct JacPoint {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

impl JacPoint {
    pub const INF: Self = Self { x: 1, y: 1, z: 0 };

    pub fn from_affine(p: AffinePoint) -> Self {
        if p.inf {
            Self::INF
        } else {
            Self {
                x: p.x,
                y: p.y,
                z: 1,
            }
        }
    }

    pub fn is_inf(&self) -> bool {
        self.z == 0
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub j: u64,
    pub gen: AffinePoint,
}

impl Curve {
    #[inline]
    fn fmul(&self, x: u64, y: u64, c: &mut OpCounter) -> u64 {
        c.fp_mul += 1;
        mod_mul(x, y, self.p)
    }

    #[inline]
    fn fsqr(&self, x: u64, c: &mut OpCounter) -> u64 {
        c.fp_sqr += 1;
        mod_mul(x, x, self.p)
    }

    #[inline]
    fn finv(&self, x: u64, c: &mut OpCounter) -> u64 {
        c.fp_inv += 1;
        mod_inv(x, self.p)
    }

    pub fn is_on_curve(&self, pt: AffinePoint) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = mod_mul(pt.y, pt.y, self.p);
        let x2 = mod_mul(pt.x, pt.x, self.p);
        let x3 = mod_mul(x2, pt.x, self.p);
        let ax = mod_mul(self.a, pt.x, self.p);
        let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
        lhs == rhs
    }

    pub fn verify_curve_params(&self) -> bool {
        if !is_prime_u64(self.p) || !is_prime_u64(self.r) {
            return false;
        }
        // Check non-singular and j-invariant
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let four_a3 = mod_mul(4, a3, self.p);
        let disc = mod_add(four_a3, mod_mul(27, b2, self.p), self.p);
        if disc == 0 {
            return false;
        }
        let j_calc = mod_mul(1728 % self.p, mod_mul(four_a3, mod_inv(disc, self.p), self.p), self.p);
        if j_calc != self.j || self.j == 0 || self.j == 1728 % self.p {
            return false;
        }
        if self.gen.inf || !self.is_on_curve(self.gen) {
            return false;
        }
        let mut dummy = OpCounter::default();
        self.scalar_mul(self.r, self.gen, &mut dummy).inf
    }

    pub fn neg_affine(&self, pt: AffinePoint) -> AffinePoint {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            AffinePoint::new(pt.x, self.p - pt.y)
        }
    }

    pub fn add_affine(&self, p1: AffinePoint, p2: AffinePoint, c: &mut OpCounter) -> AffinePoint {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        c.group_ops += 1;
        if p1.x == p2.x {
            if mod_add(p1.y, p2.y, self.p) == 0 {
                return AffinePoint::INF;
            }
            let x2 = self.fsqr(p1.x, c);
            let num = mod_add(mod_add(mod_add(x2, x2, self.p), x2, self.p), self.a, self.p);
            let den = mod_add(p1.y, p1.y, self.p);
            let lam = self.fmul(num, self.finv(den, c), c);
            let x3 = mod_sub(mod_sub(self.fsqr(lam, c), p1.x, self.p), p2.x, self.p);
            let y3 = mod_sub(self.fmul(lam, mod_sub(p1.x, x3, self.p), c), p1.y, self.p);
            return AffinePoint::new(x3, y3);
        }
        let num = mod_sub(p2.y, p1.y, self.p);
        let den = mod_sub(p2.x, p1.x, self.p);
        let lam = self.fmul(num, self.finv(den, c), c);
        let x3 = mod_sub(mod_sub(self.fsqr(lam, c), p1.x, self.p), p2.x, self.p);
        let y3 = mod_sub(self.fmul(lam, mod_sub(p1.x, x3, self.p), c), p1.y, self.p);
        AffinePoint::new(x3, y3)
    }

    pub fn jac_double(&self, pt: JacPoint, c: &mut OpCounter) -> JacPoint {
        if pt.is_inf() || pt.y == 0 {
            return JacPoint::INF;
        }
        c.group_ops += 1;
        let xx = self.fsqr(pt.x, c);
        let yy = self.fsqr(pt.y, c);
        let yyyy = self.fsqr(yy, c);
        let zz = self.fsqr(pt.z, c);
        let zzzz = self.fsqr(zz, c);
        let t1 = mod_add(pt.x, yy, self.p);
        let t2 = self.fsqr(t1, c);
        let t3 = mod_sub(mod_sub(t2, xx, self.p), yyyy, self.p);
        let s = mod_add(t3, t3, self.p);
        let three_xx = mod_add(mod_add(xx, xx, self.p), xx, self.p);
        let m = mod_add(three_xx, self.fmul(self.a, zzzz, c), self.p);
        let x3 = mod_sub(self.fsqr(m, c), mod_add(s, s, self.p), self.p);
        let eight_yyyy = mod_mul(8, yyyy, self.p);
        let y3 = mod_sub(self.fmul(m, mod_sub(s, x3, self.p), c), eight_yyyy, self.p);
        let yz = self.fmul(pt.y, pt.z, c);
        let z3 = mod_add(yz, yz, self.p);
        JacPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    pub fn jac_add_mixed(&self, p1: JacPoint, p2: AffinePoint, c: &mut OpCounter) -> JacPoint {
        if p2.inf {
            return p1;
        }
        if p1.is_inf() {
            return JacPoint::from_affine(p2);
        }
        let z1z1 = self.fsqr(p1.z, c);
        let u2 = self.fmul(p2.x, z1z1, c);
        let s2 = self.fmul(p2.y, self.fmul(p1.z, z1z1, c), c);
        if p1.x == u2 {
            if p1.y == s2 {
                return self.jac_double(p1, c);
            } else {
                return JacPoint::INF;
            }
        }
        c.group_ops += 1;
        let h = mod_sub(u2, p1.x, self.p);
        let hh = self.fsqr(h, c);
        let i = mod_add(mod_add(hh, hh, self.p), mod_add(hh, hh, self.p), self.p);
        let j = self.fmul(h, i, c);
        let r_val = mod_add(mod_sub(s2, p1.y, self.p), mod_sub(s2, p1.y, self.p), self.p);
        let v = self.fmul(p1.x, i, c);
        let x3 = mod_sub(mod_sub(self.fsqr(r_val, c), j, self.p), mod_add(v, v, self.p), self.p);
        let y1j = self.fmul(p1.y, j, c);
        let y3 = mod_sub(
            self.fmul(r_val, mod_sub(v, x3, self.p), c),
            mod_add(y1j, y1j, self.p),
            self.p,
        );
        let z1_plus_h = mod_add(p1.z, h, self.p);
        let z3 = mod_sub(mod_sub(self.fsqr(z1_plus_h, c), z1z1, self.p), hh, self.p);
        JacPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    pub fn jac_add(&self, p1: JacPoint, p2: JacPoint, c: &mut OpCounter) -> JacPoint {
        if p1.is_inf() {
            return p2;
        }
        if p2.is_inf() {
            return p1;
        }
        let z1z1 = self.fsqr(p1.z, c);
        let z2z2 = self.fsqr(p2.z, c);
        let u1 = self.fmul(p1.x, z2z2, c);
        let u2 = self.fmul(p2.x, z1z1, c);
        let s1 = self.fmul(p1.y, self.fmul(p2.z, z2z2, c), c);
        let s2 = self.fmul(p2.y, self.fmul(p1.z, z1z1, c), c);
        if u1 == u2 {
            if s1 == s2 {
                return self.jac_double(p1, c);
            } else {
                return JacPoint::INF;
            }
        }
        c.group_ops += 1;
        let h = mod_sub(u2, u1, self.p);
        let two_h = mod_add(h, h, self.p);
        let i = self.fsqr(two_h, c);
        let j = self.fmul(h, i, c);
        let r_diff = mod_sub(s2, s1, self.p);
        let r_val = mod_add(r_diff, r_diff, self.p);
        let v = self.fmul(u1, i, c);
        let x3 = mod_sub(mod_sub(self.fsqr(r_val, c), j, self.p), mod_add(v, v, self.p), self.p);
        let s1j = self.fmul(s1, j, c);
        let y3 = mod_sub(
            self.fmul(r_val, mod_sub(v, x3, self.p), c),
            mod_add(s1j, s1j, self.p),
            self.p,
        );
        let z1_plus_z2 = mod_add(p1.z, p2.z, self.p);
        let z3 = self.fmul(
            mod_sub(mod_sub(self.fsqr(z1_plus_z2, c), z1z1, self.p), z2z2, self.p),
            h,
            c,
        );
        JacPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    pub fn jac_to_affine(&self, pt: JacPoint, c: &mut OpCounter) -> AffinePoint {
        if pt.is_inf() {
            return AffinePoint::INF;
        }
        let zinv = self.finv(pt.z, c);
        let zinv2 = self.fsqr(zinv, c);
        let zinv3 = self.fmul(zinv2, zinv, c);
        AffinePoint::new(self.fmul(pt.x, zinv2, c), self.fmul(pt.y, zinv3, c))
    }

    pub fn batch_jac_to_affine(&self, pts: &[JacPoint], c: &mut OpCounter) -> Vec<AffinePoint> {
        let mut out = vec![AffinePoint::INF; pts.len()];
        let mut idx = Vec::with_capacity(pts.len());
        let mut zs = Vec::with_capacity(pts.len());
        for (i, pt) in pts.iter().enumerate() {
            if !pt.is_inf() {
                idx.push(i);
                zs.push(pt.z);
            }
        }
        if zs.is_empty() {
            return out;
        }
        let invs = self.batch_inv(&zs, c);
        for (k, &i) in idx.iter().enumerate() {
            let zinv = invs[k];
            let zinv2 = self.fsqr(zinv, c);
            let zinv3 = self.fmul(zinv2, zinv, c);
            out[i] = AffinePoint::new(self.fmul(pts[i].x, zinv2, c), self.fmul(pts[i].y, zinv3, c));
        }
        out
    }

    pub fn batch_inv(&self, vals: &[u64], c: &mut OpCounter) -> Vec<u64> {
        let n = vals.len();
        if n == 0 {
            return Vec::new();
        }
        if n == 1 {
            return vec![self.finv(vals[0], c)];
        }
        let mut prefix = vec![0u64; n];
        prefix[0] = vals[0];
        for i in 1..n {
            prefix[i] = self.fmul(prefix[i - 1], vals[i], c);
        }
        let mut inv_acc = self.finv(prefix[n - 1], c);
        let mut res = vec![0u64; n];
        for i in (1..n).rev() {
            res[i] = self.fmul(inv_acc, prefix[i - 1], c);
            inv_acc = self.fmul(inv_acc, vals[i], c);
        }
        res[0] = inv_acc;
        res
    }

    /// 4-bit windowed scalar multiplication returning Jacobian point (0 inversions).
    pub fn scalar_mul_jac(&self, k: u64, pt: AffinePoint, c: &mut OpCounter) -> JacPoint {
        if k == 0 || pt.inf {
            return JacPoint::INF;
        }
        if k == 1 {
            return JacPoint::from_affine(pt);
        }
        let mut tbl = [JacPoint::INF; 16];
        tbl[1] = JacPoint::from_affine(pt);
        for i in 2..16 {
            tbl[i] = self.jac_add_mixed(tbl[i - 1], pt, c);
        }
        let nbits = 64 - k.leading_zeros();
        let top_nibble = ((nbits - 1) / 4) as i32;
        let mut acc = JacPoint::INF;
        for nib in (0..=top_nibble).rev() {
            if !acc.is_inf() {
                acc = self.jac_double(acc, c);
                acc = self.jac_double(acc, c);
                acc = self.jac_double(acc, c);
                acc = self.jac_double(acc, c);
            }
            let d = ((k >> (nib * 4)) & 0xF) as usize;
            if d != 0 {
                acc = self.jac_add(acc, tbl[d], c);
            }
        }
        acc
    }

    pub fn scalar_mul(&self, k: u64, pt: AffinePoint, c: &mut OpCounter) -> AffinePoint {
        let j = self.scalar_mul_jac(k, pt, c);
        self.jac_to_affine(j, c)
    }

    /// Batched affine additions: out[i] = p1[i] + p2[i] with 1 Montgomery inversion.
    pub fn batch_add_affine(
        &self,
        p1: &[AffinePoint],
        p2: &[AffinePoint],
        c: &mut OpCounter,
    ) -> Vec<AffinePoint> {
        let n = p1.len();
        let mut out = vec![AffinePoint::INF; n];
        let mut todo = Vec::with_capacity(n);
        let mut dens = Vec::with_capacity(n);
        for i in 0..n {
            if p1[i].inf {
                out[i] = p2[i];
            } else if p2[i].inf {
                out[i] = p1[i];
            } else if p1[i].x == p2[i].x {
                out[i] = self.add_affine(p1[i], p2[i], c);
            } else {
                todo.push(i);
                dens.push(mod_sub(p2[i].x, p1[i].x, self.p));
            }
        }
        if todo.is_empty() {
            return out;
        }
        let invs = self.batch_inv(&dens, c);
        for (k, &i) in todo.iter().enumerate() {
            c.group_ops += 1;
            let num = mod_sub(p2[i].y, p1[i].y, self.p);
            let lam = self.fmul(num, invs[k], c);
            let x3 = mod_sub(mod_sub(self.fsqr(lam, c), p1[i].x, self.p), p2[i].x, self.p);
            let y3 = mod_sub(self.fmul(lam, mod_sub(p1[i].x, x3, self.p), c), p1[i].y, self.p);
            out[i] = AffinePoint::new(x3, y3);
        }
        out
    }
}

/// 4-bit fixed-base comb table for fast `[k]B` on a fixed base point `B` (up to 44-bit scalars).
pub struct FixedBaseComb {
    nibbles: usize,
    /// `table[nib][digit]` = `[digit * 16^nib] B`
    table: Vec<[AffinePoint; 16]>,
}

impl FixedBaseComb {
    pub fn build(curve: &Curve, base: AffinePoint, max_bits: u32, c: &mut OpCounter) -> Self {
        let nibbles = max_bits.div_ceil(4) as usize;
        let mut jac_all = Vec::with_capacity(nibbles * 15);
        let mut cur_base = JacPoint::from_affine(base);
        for _ in 0..nibbles {
            let mut acc = cur_base;
            jac_all.push(acc);
            for _ in 2..16 {
                acc = curve.jac_add(acc, cur_base, c);
                jac_all.push(acc);
            }
            // Advance cur_base by 16x (4 doublings)
            for _ in 0..4 {
                cur_base = curve.jac_double(cur_base, c);
            }
        }
        let aff_all = curve.batch_jac_to_affine(&jac_all, c);
        let mut table = Vec::with_capacity(nibbles);
        for nib in 0..nibbles {
            let mut row = [AffinePoint::INF; 16];
            for d in 1..16 {
                row[d] = aff_all[nib * 15 + (d - 1)];
            }
            table.push(row);
        }
        Self { nibbles, table }
    }

    pub fn memory_bytes(&self) -> usize {
        self.nibbles * 16 * 16
    }

    pub fn mul_jac(&self, curve: &Curve, k: u64, c: &mut OpCounter) -> JacPoint {
        let mut acc = JacPoint::INF;
        for nib in 0..self.nibbles {
            let d = ((k >> (nib * 4)) & 0xF) as usize;
            if d != 0 {
                acc = curve.jac_add_mixed(acc, self.table[nib][d], c);
            }
        }
        acc
    }

    pub fn mul_affine(&self, curve: &Curve, k: u64, c: &mut OpCounter) -> AffinePoint {
        let j = self.mul_jac(curve, k, c);
        curve.jac_to_affine(j, c)
    }
}

/// 4-bit Pippenger bucketed multi-scalar multiplication `sum_i [scalars[i]] points[i]`.
pub fn pippenger_msm(
    curve: &Curve,
    scalars: &[u64],
    points: &[AffinePoint],
    max_bits: u32,
    c: &mut OpCounter,
) -> AffinePoint {
    assert_eq!(scalars.len(), points.len());
    let nibbles = max_bits.div_ceil(4) as usize;
    let mut total = JacPoint::INF;
    for nib in (0..nibbles).rev() {
        if !total.is_inf() {
            for _ in 0..4 {
                total = curve.jac_double(total, c);
            }
        }
        let mut buckets = [JacPoint::INF; 16];
        for (&s, &pt) in scalars.iter().zip(points.iter()) {
            let d = ((s >> (nib * 4)) & 0xF) as usize;
            if d != 0 && !pt.inf {
                buckets[d] = curve.jac_add_mixed(buckets[d], pt, c);
            }
        }
        let mut running = JacPoint::INF;
        let mut window_sum = JacPoint::INF;
        for d in (1..16).rev() {
            if !buckets[d].is_inf() {
                running = curve.jac_add(running, buckets[d], c);
            }
            if !running.is_inf() {
                window_sum = curve.jac_add(window_sum, running, c);
            }
        }
        total = curve.jac_add(total, window_sum, c);
    }
    curve.jac_to_affine(total, c)
}

/// Matched cold `W = 16` cycle-free Pollard rho baseline (batched Montgomery affine).
pub fn cyclefree_pollard_rho(
    curve: &Curve,
    target_q: AffinePoint,
    seed: u64,
    c: &mut OpCounter,
) -> Option<u64> {
    const W: usize = 16;
    const JUMPS: usize = 32;
    let r = curve.r;
    let sqrt_r = isqrt_u64(r).max(16);
    let r_bits = 64 - r.leading_zeros();
    let dp_bits = (r_bits / 2).saturating_sub(8).clamp(2, 13);
    let dp_mask = (1u64 << dp_bits) - 1;
    let cycle_limit = 20 * (1u64 << dp_bits);
    let max_rounds = 16 * (sqrt_r / W as u64 + 64);

    let mut rng = SplitMix64::new(seed);
    let mut jump_a = [0u64; JUMPS];
    let mut jump_b = [0u64; JUMPS];
    let mut jump_pts = [AffinePoint::INF; JUMPS];
    let comb_p = FixedBaseComb::build(curve, curve.gen, r_bits, c);
    let comb_q = FixedBaseComb::build(curve, target_q, r_bits, c);
    let mut jump_jac = Vec::with_capacity(JUMPS);
    for t in 0..JUMPS {
        let a = 1 + rng.next_range(r - 1);
        let b = 1 + rng.next_range(r - 1);
        jump_a[t] = a;
        jump_b[t] = b;
        let jp = comb_p.mul_jac(curve, a, c);
        let jq = comb_q.mul_jac(curve, b, c);
        jump_jac.push(curve.jac_add(jp, jq, c));
    }
    let jump_aff = curve.batch_jac_to_affine(&jump_jac, c);
    jump_pts.copy_from_slice(&jump_aff);

    let base_mem = comb_p.memory_bytes() + comb_q.memory_bytes() + JUMPS * 32;
    let mut dp_table: HashMap<(u64, u64), (u64, u64)> = HashMap::new();

    for _attempt in 0..4 {
        let mut pts = [AffinePoint::INF; W];
        let mut a_arr = [0u64; W];
        let mut b_arr = [0u64; W];
        let mut since_dp = [0u64; W];
        let mut init_jac = Vec::with_capacity(W);
        for l in 0..W {
            a_arr[l] = 1 + rng.next_range(r - 1);
            b_arr[l] = 1 + rng.next_range(r - 1);
            let jp = comb_p.mul_jac(curve, a_arr[l], c);
            let jq = comb_q.mul_jac(curve, b_arr[l], c);
            init_jac.push(curve.jac_add(jp, jq, c));
        }
        let init_aff = curve.batch_jac_to_affine(&init_jac, c);
        pts.copy_from_slice(&init_aff);

        for _round in 0..max_rounds {
            let mut step_pts = [AffinePoint::INF; W];
            for l in 0..W {
                let t = (pts[l].x as usize) & (JUMPS - 1);
                step_pts[l] = jump_pts[t];
                a_arr[l] = mod_add(a_arr[l], jump_a[t], r);
                b_arr[l] = mod_add(b_arr[l], jump_b[t], r);
                since_dp[l] += 1;
            }
            let next_pts = curve.batch_add_affine(&pts, &step_pts, c);
            pts.copy_from_slice(&next_pts);
            c.stage1_steps += W as u64;

            for l in 0..W {
                if pts[l].inf {
                    a_arr[l] = 1 + rng.next_range(r - 1);
                    b_arr[l] = 1 + rng.next_range(r - 1);
                    let jp = comb_p.mul_jac(curve, a_arr[l], c);
                    let jq = comb_q.mul_jac(curve, b_arr[l], c);
                    pts[l] = curve.jac_to_affine(curve.jac_add(jp, jq, c), c);
                    since_dp[l] = 0;
                    continue;
                }
                if (pts[l].x & dp_mask) == 0 {
                    since_dp[l] = 0;
                    c.table_lookups += 1;
                    let key = (pts[l].x, pts[l].y);
                    if let Some(&(a_prev, b_prev)) = dp_table.get(&key) {
                        if b_prev != b_arr[l] {
                            let num = mod_sub(a_prev, a_arr[l], r);
                            let den = mod_sub(b_arr[l], b_prev, r);
                            let x_cand = mod_mul(num, mod_inv(den, r), r);
                            c.record_memory(dp_table.len(), base_mem + dp_table.len() * 32);
                            return Some(x_cand);
                        }
                        // Trivial collision: re-randomize lane
                        a_arr[l] = 1 + rng.next_range(r - 1);
                        b_arr[l] = 1 + rng.next_range(r - 1);
                        let jp = comb_p.mul_jac(curve, a_arr[l], c);
                        let jq = comb_q.mul_jac(curve, b_arr[l], c);
                        pts[l] = curve.jac_to_affine(curve.jac_add(jp, jq, c), c);
                    } else {
                        dp_table.insert(key, (a_arr[l], b_arr[l]));
                        c.dp_stored += 1;
                        c.record_memory(dp_table.len(), base_mem + dp_table.len() * 32);
                    }
                } else if since_dp[l] > cycle_limit {
                    // Cycle-free restart on stalled lane
                    a_arr[l] = 1 + rng.next_range(r - 1);
                    b_arr[l] = 1 + rng.next_range(r - 1);
                    let jp = comb_p.mul_jac(curve, a_arr[l], c);
                    let jq = comb_q.mul_jac(curve, b_arr[l], c);
                    pts[l] = curve.jac_to_affine(curve.jac_add(jp, jq, c), c);
                    since_dp[l] = 0;
                }
            }
        }
        dp_table.clear();
    }
    None
}
