//! Exact unramified 2-adic ring arithmetic Z_2[t]/(f(t)) mod 2^M (n <= 12) and
//! Mestre's 2-adic AGM canonical-lift point-counting algorithm over E(F_{2^n}).

pub const MAX_N: usize = 12;

#[derive(Clone, Copy, Debug)]
pub struct Z2Poly {
    pub c: [u64; MAX_N],
}

impl Z2Poly {
    pub fn zero() -> Self {
        Self { c: [0; MAX_N] }
    }
    pub fn one() -> Self {
        let mut c = [0; MAX_N];
        c[0] = 1;
        Self { c }
    }
}

pub struct Z2ExtCtx {
    pub n: usize,
    pub f: [u64; MAX_N + 1],
    pub ring_muls: u64,
}

impl Z2ExtCtx {
    pub fn new(poly: &[u64]) -> Self {
        let n = poly.len() - 1;
        assert!((2..=MAX_N).contains(&n));
        let mut f = [0u64; MAX_N + 1];
        f[..=n].copy_from_slice(poly);
        Self {
            n,
            f,
            ring_muls: 0,
        }
    }

    #[inline]
    pub fn add(&self, a: &Z2Poly, b: &Z2Poly, mask: u64) -> Z2Poly {
        let mut out = Z2Poly::zero();
        for i in 0..self.n {
            out.c[i] = a.c[i].wrapping_add(b.c[i]) & mask;
        }
        out
    }

    #[inline]
    pub fn sub(&self, a: &Z2Poly, b: &Z2Poly, mask: u64) -> Z2Poly {
        let mut out = Z2Poly::zero();
        for i in 0..self.n {
            out.c[i] = a.c[i].wrapping_sub(b.c[i]) & mask;
        }
        out
    }

    #[inline]
    pub fn mul(&mut self, a: &Z2Poly, b: &Z2Poly, mask: u64) -> Z2Poly {
        self.ring_muls += 1;
        let n = self.n;
        let mut tmp = [0u64; 2 * MAX_N];
        for i in 0..n {
            let ai = a.c[i];
            if ai == 0 {
                continue;
            }
            for j in 0..n {
                tmp[i + j] = tmp[i + j].wrapping_add(ai.wrapping_mul(b.c[j])) & mask;
            }
        }
        for i in (n..(2 * n - 1)).rev() {
            let top = tmp[i] & mask;
            if top != 0 {
                for j in 0..n {
                    if self.f[j] != 0 {
                        tmp[i - n + j] =
                            tmp[i - n + j].wrapping_sub(top.wrapping_mul(self.f[j])) & mask;
                    }
                }
            }
        }
        let mut out = Z2Poly::zero();
        for (dst, &src) in out.c.iter_mut().zip(tmp.iter()).take(n) {
            *dst = src & mask;
        }
        out
    }

    pub fn inv_2adic(&mut self, a: &Z2Poly, m: u32) -> Z2Poly {
        // First invert mod 2 via a^(2^n - 2) in F_{2^n}
        let mut x = Z2Poly::one();
        let mut base = Z2Poly::zero();
        for i in 0..self.n {
            base.c[i] = a.c[i] & 1;
        }
        let mut e = (1u64 << self.n) - 2;
        while e > 0 {
            if e & 1 == 1 {
                x = self.mul(&x, &base, 1);
            }
            base = self.mul(&base, &base, 1);
            e >>= 1;
        }
        // Newton doubling mod 2^prec
        let mut prec = 1u32;
        let mut two = Z2Poly::zero();
        two.c[0] = 2;
        while prec < m {
            prec = (2 * prec).min(m);
            let mask = (1u64 << prec) - 1;
            let ax = self.mul(a, &x, mask);
            let t = self.sub(&two, &ax, mask);
            x = self.mul(&x, &t, mask);
        }
        x
    }

    /// Exact 2-adic square root of x == 1 (mod 8), returning y == 1 (mod 4) with y^2 == x (mod 2^m).
    pub fn sqrt_1_mod_8(&mut self, x: &Z2Poly, m: u32) -> Z2Poly {
        let mut y = Z2Poly::one();
        let mut prec = 3u32;
        while prec < m {
            let next_prec = (2 * prec - 1).min(m);
            let mask_hi = (1u64 << (next_prec + 1)) - 1;
            let mask_lo = (1u64 << next_prec) - 1;
            let y2 = self.mul(&y, &y, mask_hi);
            let mut half_diff = Z2Poly::zero();
            for i in 0..self.n {
                let d = (x.c[i] & mask_hi).wrapping_sub(y2.c[i]) & mask_hi;
                half_diff.c[i] = (d >> 1) & mask_lo;
            }
            let y_inv = self.inv_2adic(&y, next_prec);
            let corr = self.mul(&half_diff, &y_inv, mask_lo);
            y = self.add(&y, &corr, mask_lo);
            prec = next_prec;
        }
        let mask_m = (1u64 << m) - 1;
        for i in 0..self.n {
            y.c[i] &= mask_m;
        }
        y
    }

    /// Exact 2-adic norm N_{Z_q / Z_2}(a) mod 2^m for a unit a (determinant of mult-by-a matrix).
    pub fn norm_2adic(&self, a: &Z2Poly, m: u32) -> u64 {
        let n = self.n;
        let mask = (1u64 << m) - 1;
        let mut mat = [[0u64; MAX_N]; MAX_N];
        let mut cur = *a;
        for col in 0..n {
            for (row_arr, &val) in mat.iter_mut().zip(cur.c.iter()).take(n) {
                row_arr[col] = val & mask;
            }
            // Multiply cur by t mod f
            let mut nxt = Z2Poly::zero();
            let top = cur.c[n - 1] & mask;
            for i in (1..n).rev() {
                nxt.c[i] = cur.c[i - 1] & mask;
            }
            if top != 0 {
                for i in 0..n {
                    if self.f[i] != 0 {
                        nxt.c[i] = nxt.c[i].wrapping_sub(top.wrapping_mul(self.f[i])) & mask;
                    }
                }
            }
            cur = nxt;
        }

        let mut det = 1u64;
        for col in 0..n {
            let mut piv = col;
            while piv < n && (mat[piv][col] & 1) == 0 {
                piv += 1;
            }
            assert!(piv < n, "element must be a 2-adic unit");
            if piv != col {
                mat.swap(col, piv);
                det = 0u64.wrapping_sub(det) & mask;
            }
            let pv = mat[col][col];
            det = det.wrapping_mul(pv) & mask;
            let inv_pv = inv_mod_2k(pv, m);
            let piv_row = mat[col];
            for row in mat.iter_mut().take(n).skip(col + 1) {
                let fac = row[col].wrapping_mul(inv_pv) & mask;
                if fac != 0 {
                    for (cell, &pcell) in row.iter_mut().zip(piv_row.iter()).take(n).skip(col) {
                        *cell = cell.wrapping_sub(fac.wrapping_mul(pcell)) & mask;
                    }
                }
            }
        }
        det
    }
}

pub fn inv_mod_2k(a: u64, k: u32) -> u64 {
    debug_assert_eq!(a & 1, 1);
    let mask = if k == 64 { u64::MAX } else { (1u64 << k) - 1 };
    let mut x = 1u64;
    let mut prec = 1u32;
    while prec < k {
        prec = (2 * prec).min(k);
        let m = if prec == 64 { u64::MAX } else { (1u64 << prec) - 1 };
        x = x.wrapping_mul(2u64.wrapping_sub(a.wrapping_mul(x))) & m;
    }
    x & mask
}

/// Exact brute-force point count on E_c(F_{2^n}): y^2 + x*y = x^3 + c.
pub fn brute_force_count_f2n(poly: &[u64], c_bits: u64) -> u64 {
    let n = poly.len() - 1;
    let mut f_mask = 0u64;
    for (i, &b) in poly.iter().enumerate() {
        if b & 1 == 1 {
            f_mask |= 1u64 << i;
        }
    }
    let mul = |a: u64, b: u64| -> u64 {
        let mut res = 0u64;
        for i in 0..n {
            if (b >> i) & 1 == 1 {
                res ^= a << i;
            }
        }
        for i in (n..(2 * n - 1)).rev() {
            if (res >> i) & 1 == 1 {
                res ^= f_mask << (i - n);
            }
        }
        res
    };
    let inv = |a: u64| -> u64 {
        let mut res = 1u64;
        let mut base = a;
        let mut e = (1u64 << n) - 2;
        while e > 0 {
            if e & 1 == 1 {
                res = mul(res, base);
            }
            base = mul(base, base);
            e >>= 1;
        }
        res
    };
    let trace = |a: u64| -> u64 {
        let mut s = 0u64;
        let mut cur = a;
        for _ in 0..n {
            s ^= cur;
            cur = mul(cur, cur);
        }
        s & 1
    };
    let mut pts = 2u64; // O and (0, sqrt(c))
    for x in 1..(1u64 << n) {
        let x2 = mul(x, x);
        let rhs = x ^ mul(c_bits, inv(x2));
        if trace(rhs) == 0 {
            pts += 2;
        }
    }
    pts
}

pub struct MestreAgmResult {
    pub trace_agm: i64,
    pub order_agm: u64,
    pub agm_steps: u32,
    pub ring_muls: u64,
}

/// Mestre's 2-adic AGM canonical-lift point-counting on E_c(F_{2^n}): y^2 + x*y = x^3 + c.
pub fn mestre_2adic_agm_point_count(poly: &[u64], c_bits: u64) -> MestreAgmResult {
    let n = poly.len() - 1;
    let mut f_mask = 0u64;
    for (i, &b) in poly.iter().enumerate() {
        if b & 1 == 1 {
            f_mask |= 1u64 << i;
        }
    }
    let mul2 = |a: u64, b: u64| -> u64 {
        let mut res = 0u64;
        for i in 0..n {
            if (b >> i) & 1 == 1 {
                res ^= a << i;
            }
        }
        for i in (n..(2 * n - 1)).rev() {
            if (res >> i) & 1 == 1 {
                res ^= f_mask << (i - n);
            }
        }
        res
    };
    // u = sqrt(c) in F_{2^n} = c^(2^(n-1))
    let mut u_bits = c_bits;
    for _ in 0..(n - 1) {
        u_bits = mul2(u_bits, u_bits);
    }
    debug_assert_eq!(mul2(u_bits, u_bits), c_bits);

    let m = (n as u32) + 4;
    let work_bits = 28u32;
    let mask_w = (1u64 << work_bits) - 1;
    let mut ctx = Z2ExtCtx::new(poly);

    // Initialize x_0 = b_0 / a_0 = 1 + 8 * u_lift in Z_q / 2^work_bits
    let mut x = Z2Poly::one();
    for i in 0..n {
        if (u_bits >> i) & 1 == 1 {
            x.c[i] = x.c[i].wrapping_add(8) & mask_w;
        }
    }
    let one = Z2Poly::one();
    let agm_steps = m + 8;
    for _ in 0..agm_steps {
        let y = ctx.sqrt_1_mod_8(&x, work_bits);
        let one_plus_x = ctx.add(&one, &x, mask_w);
        let mut half_opx = Z2Poly::zero();
        for i in 0..n {
            half_opx.c[i] = one_plus_x.c[i] >> 1;
        }
        let inv_h = ctx.inv_2adic(&half_opx, work_bits);
        x = ctx.mul(&y, &inv_h, mask_w);
    }
    let one_plus_x = ctx.add(&one, &x, mask_w);
    let mut half_opx = Z2Poly::zero();
    for i in 0..n {
        half_opx.c[i] = one_plus_x.c[i] >> 1;
    }
    // Unit root alpha = Norm(a_k / a_{k+1}) = Norm(2 / (1 + x)) mod 2^m
    let ratio = ctx.inv_2adic(&half_opx, m);
    let alpha = ctx.norm_2adic(&ratio, m);
    let mod_m = 1u64 << m;
    let mask_m = mod_m - 1;
    let inv_alpha = inv_mod_2k(alpha, m);
    let t_mod = alpha.wrapping_add((1u64 << n).wrapping_mul(inv_alpha)) & mask_m;
    let trace_agm = if t_mod >= (1u64 << (m - 1)) {
        (t_mod as i64) - (mod_m as i64)
    } else {
        t_mod as i64
    };
    let order_agm = (((1u64 << n) + 1) as i64 - trace_agm) as u64;
    MestreAgmResult {
        trace_agm,
        order_agm,
        agm_steps,
        ring_muls: ctx.ring_muls,
    }
}

/// Verify univariate 2-adic AGM quadratic convergence: v_2(a_{k+1} - b_{k+1}) = 2 v_2(a_k - b_k) - 3.
/// Starting from a_0 = 1, b_0 = 1 + 16 (v_2 = 4), returns valuations [4, 5, 7, 11, 19, 35].
pub fn verify_univariate_2adic_agm_quadratic() -> Vec<u32> {
    let mut a: u64 = 1;
    let mut b: u64 = 1 + 16; // v_2(a - b) = 4
    let mut vals = Vec::new();
    for _ in 0..6 {
        let diff = a.wrapping_sub(b);
        vals.push(diff.trailing_zeros());
        // Compute a_next = (a + b) / 2 in Z / 2^62 Z
        let a_next = (a.wrapping_add(b) & ((1u64 << 63) - 1)) >> 1;
        // Compute b_next = sqrt(a * b) mod 2^62 via Newton
        let prod = a.wrapping_mul(b);
        let mut y = 1u64;
        for _ in 0..6 {
            let y2 = y.wrapping_mul(y);
            let d = prod.wrapping_sub(y2) >> 1;
            let yinv = inv_mod_2k(y, 62);
            y = y.wrapping_add(d.wrapping_mul(yinv)) & ((1u64 << 62) - 1);
        }
        a = a_next & ((1u64 << 62) - 1);
        b = y & ((1u64 << 62) - 1);
    }
    vals
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_univariate_agm_quadratic_convergence() {
        let vals = verify_univariate_2adic_agm_quadratic();
        assert_eq!(vals, vec![4, 5, 7, 11, 19, 35]);
    }

    #[test]
    fn test_mestre_agm_n5_and_n11() {
        let poly5 = [1u64, 0, 1, 0, 0, 1];
        let bf5 = brute_force_count_f2n(&poly5, 3);
        let agm5 = mestre_2adic_agm_point_count(&poly5, 3);
        assert_eq!(agm5.order_agm, bf5);

        let poly11 = [1u64, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1];
        let bf11 = brute_force_count_f2n(&poly11, 3);
        let agm11 = mestre_2adic_agm_point_count(&poly11, 3);
        assert_eq!(agm11.order_agm, bf11);
    }
}
