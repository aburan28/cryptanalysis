//! Exact `u64` bit-packed `F_{2^n}` arithmetic (`n in {23, 29, 37, 43}`), normal-basis conversion,
//! and Koblitz curve `E_a(F_{2^n}): y^2 + xy = x^3 + a x^2 + 1` operations for Panel 2.

/// Small binary field `F_{2^n}` (`n <= 48`, stored in `u64`) with precomputed normal-basis maps.
pub struct Field2Small {
    pub n: usize,
    pub mask: u64,
    /// Non-zero exponents of the low terms of `mod_poly` (at most 4 for pentanomials, excluding bit 0).
    pub low_shifts: [u32; 4],
    pub num_low_shifts: usize,
    /// Byte-table `poly -> normal` (`6 * 256 * 8 = 12 KiB`, fits in L1).
    pub p2n_tab: [[u64; 256]; 6],
    /// Byte-table `normal -> poly`.
    pub n2p_tab: [[u64; 256]; 6],
    /// Rows of `p2n` for O(1) single-bit extraction of `y_nb[pivot]`.
    pub p2n_rows: Vec<u64>,
    /// Precomputed Frobenius byte-tables `tau^j` in polynomial basis for `j = 0..n`.
    pub frob_tabs: Vec<[[u64; 256]; 6]>,
    /// Modular inverses mod `n` (`n` is prime).
    pub inv_mod_n: Vec<usize>,
}

fn build_byte_table(cols: &[u64]) -> [[u64; 256]; 6] {
    let n = cols.len();
    let mut tab = [[0u64; 256]; 6];
    for (bi, t) in tab.iter_mut().enumerate() {
        let base = bi * 8;
        if base >= n {
            break;
        }
        for (mask, slot) in t.iter_mut().enumerate().skip(1) {
            let mut acc = 0u64;
            for b in 0..8usize {
                if ((mask >> b) & 1) != 0 && base + b < n {
                    acc ^= cols[base + b];
                }
            }
            *slot = acc;
        }
    }
    tab
}

#[inline]
fn apply_byte_table(tab: &[[u64; 256]; 6], x: u64) -> u64 {
    tab[0][(x & 0xff) as usize]
        ^ tab[1][((x >> 8) & 0xff) as usize]
        ^ tab[2][((x >> 16) & 0xff) as usize]
        ^ tab[3][((x >> 24) & 0xff) as usize]
        ^ tab[4][((x >> 32) & 0xff) as usize]
        ^ tab[5][((x >> 40) & 0xff) as usize]
}

impl Field2Small {
    pub fn new(n: usize, mod_poly: u64, normal_gen: u64) -> Self {
        assert!(n <= 48);
        let mask = (1u64 << n) - 1;
        let mul_raw = |mut a: u64, mut b: u64| -> u64 {
            let mut r = 0u64;
            let top = 1u64 << n;
            while b != 0 {
                if (b & 1) != 0 {
                    r ^= a;
                }
                b >>= 1;
                a <<= 1;
                if (a & top) != 0 {
                    a ^= mod_poly;
                }
            }
            r & mask
        };

        // Build normal basis columns alpha^{2^0}, ..., alpha^{2^{n-1}}.
        let mut n2p_cols = vec![0u64; n];
        let mut cur = normal_gen & mask;
        for c in &mut n2p_cols {
            *c = cur;
            cur = mul_raw(cur, cur);
        }

        // Invert n x n binary matrix via Gauss-Jordan.
        let mut aug_l = vec![0u64; n];
        let mut aug_r = vec![0u64; n];
        for r in 0..n {
            aug_r[r] = 1u64 << r;
            for (c, &col) in n2p_cols.iter().enumerate() {
                if ((col >> r) & 1) != 0 {
                    aug_l[r] |= 1u64 << c;
                }
            }
        }
        for col in 0..n {
            let mut piv = col;
            while piv < n && ((aug_l[piv] >> col) & 1) == 0 {
                piv += 1;
            }
            assert!(piv < n, "normal basis generator singular for n={n}");
            aug_l.swap(col, piv);
            aug_r.swap(col, piv);
            let rl = aug_l[col];
            let rr = aug_r[col];
            for r in 0..n {
                if r != col && ((aug_l[r] >> col) & 1) != 0 {
                    aug_l[r] ^= rl;
                    aug_r[r] ^= rr;
                }
            }
        }
        let p2n_rows = aug_r;
        let mut p2n_cols = vec![0u64; n];
        for (r, &row) in p2n_rows.iter().enumerate() {
            for (c, col) in p2n_cols.iter_mut().enumerate() {
                if ((row >> c) & 1) != 0 {
                    *col |= 1u64 << r;
                }
            }
        }
        let p2n_tab = build_byte_table(&p2n_cols);
        let n2p_tab = build_byte_table(&n2p_cols);

        // Precompute Frobenius byte tables tau^j for j = 0..n.
        let mut frob_tabs = Vec::with_capacity(n);
        let mut cols: Vec<u64> = (0..n).map(|i| 1u64 << i).collect();
        for _ in 0..n {
            frob_tabs.push(build_byte_table(&cols));
            for c in &mut cols {
                *c = mul_raw(*c, *c);
            }
        }

        let mut inv_mod_n = vec![0usize; n];
        for (w, slot) in inv_mod_n.iter_mut().enumerate().skip(1) {
            for x in 1..n {
                if (w * x) % n == 1 {
                    *slot = x;
                    break;
                }
            }
        }

        let mut low_shifts = [0u32; 4];
        let mut num_low_shifts = 0usize;
        let mut rem = (mod_poly & mask) & !1u64;
        while rem != 0 {
            let tz = rem.trailing_zeros();
            low_shifts[num_low_shifts] = tz;
            num_low_shifts += 1;
            rem &= rem - 1;
        }

        Self {
            n,
            mask,
            low_shifts,
            num_low_shifts,
            p2n_tab,
            n2p_tab,
            p2n_rows,
            frob_tabs,
            inv_mod_n,
        }
    }

    /// Fast 4-bit windowed carryless multiply + sparse reduction in `F_{2^n}` (`n <= 48`).
    #[inline]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        let mut tab = [0u128; 16];
        let a128 = a as u128;
        tab[1] = a128;
        tab[2] = a128 << 1;
        tab[4] = a128 << 2;
        tab[8] = a128 << 3;
        tab[3] = tab[2] ^ tab[1];
        tab[5] = tab[4] ^ tab[1];
        tab[6] = tab[4] ^ tab[2];
        tab[7] = tab[6] ^ tab[1];
        for i in 1..8usize {
            tab[8 + i] = tab[8] ^ tab[i];
        }
        let mut prod = tab[(b & 0xf) as usize];
        let mut sh = 4u32;
        while sh < self.n as u32 {
            prod ^= tab[((b >> sh) & 0xf) as usize] << sh;
            sh += 4;
        }
        // Reduce `prod` (degree < 2n) modulo `mod_poly` using precomputed sparse shift exponents.
        let n = self.n;
        let m128 = self.mask as u128;
        let hi1 = prod >> n;
        let mut r1 = (prod & m128) ^ hi1;
        for &s in &self.low_shifts[..self.num_low_shifts] {
            r1 ^= hi1 << s;
        }
        let hi2 = r1 >> n;
        let mut r2 = (r1 & m128) ^ hi2;
        for &s in &self.low_shifts[..self.num_low_shifts] {
            r2 ^= hi2 << s;
        }
        (r2 as u64) & self.mask
    }

    #[inline]
    pub fn sqr(&self, a: u64) -> u64 {
        apply_byte_table(&self.frob_tabs[1], a)
    }

    #[inline]
    pub fn frob(&self, a: u64, j: usize) -> u64 {
        apply_byte_table(&self.frob_tabs[j % self.n], a)
    }

    #[inline]
    pub fn p2n(&self, x: u64) -> u64 {
        apply_byte_table(&self.p2n_tab, x)
    }

    #[inline]
    pub fn n2p(&self, x: u64) -> u64 {
        apply_byte_table(&self.n2p_tab, x)
    }

    #[inline]
    pub fn p2n_single_bit(&self, y: u64, idx: usize) -> u8 {
        ((self.p2n_rows[idx] & y).count_ones() & 1) as u8
    }

    #[inline]
    pub fn rotl(&self, x_nb: u64, k: usize) -> u64 {
        let k = k % self.n;
        if k == 0 {
            return x_nb;
        }
        ((x_nb << k) | (x_nb >> (self.n - k))) & self.mask
    }

    /// Inversion via binary exponentiation `a^{2^n - 2}`.
    pub fn inv(&self, a: u64) -> u64 {
        if a == 0 {
            return 0;
        }
        // a^{2^n - 2} = prod_{i=1}^{n-1} a^{2^i}
        let mut cur = self.sqr(a);
        let mut acc = cur;
        for _ in 2..self.n {
            cur = self.sqr(cur);
            acc = self.mul(acc, cur);
        }
        acc
    }

    /// Montgomery simultaneous inversion across a compact slice of active lanes.
    #[inline]
    pub fn batch_inv_slice(&self, vals: &mut [u64], prefix: &mut [u64]) {
        let len = vals.len();
        if len == 0 {
            return;
        }
        let mut acc = 1u64;
        for i in 0..len {
            prefix[i] = acc;
            let v = if vals[i] == 0 { 1 } else { vals[i] };
            acc = self.mul(acc, v);
        }
        let mut inv_acc = self.inv(acc);
        for i in (0..len).rev() {
            let orig = vals[i];
            let v = if orig == 0 { 1 } else { orig };
            vals[i] = if orig == 0 {
                0
            } else {
                self.mul(inv_acc, prefix[i])
            };
            inv_acc = self.mul(inv_acc, v);
        }
    }

    #[inline]
    pub fn autocorr_key(&self, x_nb: u64) -> (u32, u32, u32, u32) {
        let hw = x_nb.count_ones();
        let r1 = self.rotl(x_nb, 1);
        let r2 = self.rotl(x_nb, 2);
        let r3 = self.rotl(x_nb, 3);
        let a1 = (x_nb & r1).count_ones();
        let a2 = (x_nb & r2).count_ones();
        let a3 = (x_nb & r3).count_ones();
        (hw, a1, a2, a3)
    }

    #[inline]
    pub fn v3_phase_and_pivot(&self, x_nb: u64) -> (usize, usize, u32) {
        let hw = x_nb.count_ones();
        if hw == 0 || hw as usize >= self.n {
            return (0, 0, hw);
        }
        let mut weighted = 0usize;
        let mut tmp = x_nb;
        while tmp != 0 {
            let tz = tmp.trailing_zeros() as usize;
            weighted += tz;
            tmp &= tmp - 1;
        }
        let k = ((weighted % self.n) * self.inv_mod_n[hw as usize]) % self.n;
        let shifted = self.rotl(x_nb, self.n - k);
        let msb = 63 - shifted.leading_zeros() as usize;
        let pivot = (msb + k) % self.n;
        (k, pivot, hw)
    }
}

/// Affine point on `E_a(F_{2^n}): y^2 + xy = x^3 + a x^2 + 1` (`inf == true` denotes point at infinity).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct PtSmall {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl PtSmall {
    pub const INF: PtSmall = PtSmall {
        x: 0,
        y: 0,
        inf: true,
    };

    #[inline]
    pub fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }

    #[inline]
    pub fn neg(self) -> Self {
        if self.inf {
            self
        } else {
            Self {
                x: self.x,
                y: self.x ^ self.y,
                inf: false,
            }
        }
    }
}

/// Koblitz curve `E_a(F_{2^n}): y^2 + xy = x^3 + a x^2 + 1`.
pub struct KoblitzSmall {
    pub f: Field2Small,
    pub a: u64, // 0 or 1
    pub order: u64,
    pub gen: PtSmall,
    /// Precomputed `lam^k mod order` for `k = 0..n`.
    pub lam_pow: Vec<u64>,
}

impl KoblitzSmall {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        n: usize,
        a: u64,
        mod_poly: u64,
        normal_gen: u64,
        order: u64,
        gen_x: u64,
        gen_y: u64,
        lam: u64,
    ) -> Self {
        let f = Field2Small::new(n, mod_poly, normal_gen);
        let mut lam_pow = vec![1u64; n];
        for k in 1..n {
            lam_pow[k] = ((lam_pow[k - 1] as u128 * lam as u128) % order as u128) as u64;
        }
        let curve = Self {
            f,
            a,
            order,
            gen: PtSmall::new(gen_x, gen_y),
            lam_pow,
        };
        assert!(curve.on_curve(curve.gen), "generator not on Koblitz curve n={n}");
        assert!(curve.scalar_mul(curve.gen, order).inf, "order mismatch n={n}");
        assert_eq!(
            curve.frob_pt(curve.gen, 1),
            curve.scalar_mul(curve.gen, lam),
            "Frobenius eigenvalue mismatch n={n}"
        );
        curve
    }

    #[inline]
    pub fn on_curve(&self, p: PtSmall) -> bool {
        if p.inf {
            return true;
        }
        let x2 = self.f.sqr(p.x);
        let lhs = self.f.sqr(p.y) ^ self.f.mul(p.x, p.y);
        let rhs = self.f.mul(x2, p.x) ^ (if self.a != 0 { x2 } else { 0 }) ^ 1;
        lhs == rhs
    }

    #[inline]
    pub fn frob_pt(&self, p: PtSmall, j: usize) -> PtSmall {
        if p.inf {
            p
        } else {
            PtSmall::new(self.f.frob(p.x, j), self.f.frob(p.y, j))
        }
    }

    pub fn add(&self, p: PtSmall, q: PtSmall) -> PtSmall {
        if p.inf {
            return q;
        }
        if q.inf {
            return p;
        }
        if p.x == q.x {
            if p.y != q.y || p.x == 0 {
                return PtSmall::INF;
            }
            let lam = p.x ^ self.f.mul(p.y, self.f.inv(p.x));
            let x3 = self.f.sqr(lam) ^ lam ^ self.a;
            let y3 = self.f.sqr(p.x) ^ self.f.mul(lam ^ 1, x3);
            return PtSmall::new(x3, y3);
        }
        let inv = self.f.inv(p.x ^ q.x);
        let lam = self.f.mul(p.y ^ q.y, inv);
        let x3 = self.f.sqr(lam) ^ lam ^ p.x ^ q.x ^ self.a;
        let y3 = self.f.mul(lam, p.x ^ x3) ^ x3 ^ p.y;
        PtSmall::new(x3, y3)
    }

    pub fn scalar_mul(&self, mut base: PtSmall, mut k: u64) -> PtSmall {
        let mut acc = PtSmall::INF;
        while k != 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Full `< -1, tau >`-orbit canonicalization.
    /// Returns `(canon_pt, rot_j, neg_flip)` such that `canon_pt == (-1)^{neg_flip} * tau^{rot_j}(p)`.
    #[inline]
    pub fn canon_orbit(&self, p: PtSmall) -> (PtSmall, usize, bool) {
        if p.inf {
            return (p, 0, false);
        }
        let x_nb = self.f.p2n(p.x);
        let mut best_x = x_nb;
        let mut best_j = 0usize;
        let mut cur = x_nb;
        for j in 1..self.f.n {
            cur = self.f.rotl(cur, 1);
            if cur < best_x {
                best_x = cur;
                best_j = j;
            }
        }
        let cx = self.f.n2p(best_x);
        let cy = self.f.frob(p.y, best_j);
        let cy_neg = cy ^ cx;
        if cy_neg < cy {
            (PtSmall::new(cx, cy_neg), best_j, true)
        } else {
            (PtSmall::new(cx, cy), best_j, false)
        }
    }
}

/// Extended GCD modular inverse of `a` mod `m` (returns `None` if `gcd(a, m) != 1`).
pub fn mod_inv_u64(a: u64, m: u64) -> Option<u64> {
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
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}
