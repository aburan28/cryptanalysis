//! Zero-dependency prime-field arithmetic, FIPS 180-4 SHA-256, SplitMix64 PRNG,
//! Montgomery batch inversion, and Short Weierstrass curve operations over F_p.

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounter {
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
}

impl OpCounter {
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.fp_mul + self.fp_sqr + 30 * self.fp_inv
    }

    #[inline]
    pub fn add_assign(&mut self, other: OpCounter) {
        self.fp_mul += other.fp_mul;
        self.fp_sqr += other.fp_sqr;
        self.fp_inv += other.fp_inv;
    }
}

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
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
    pub fn next_bounded(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        // Bounded rejection cap (expected <= 2 draws)
        for _ in 0..256 {
            let x = self.next_u64();
            let m = (x as u128) * (bound as u128);
            if (m as u64) >= threshold {
                return (m >> 64) as u64;
            }
        }
        self.next_u64() % bound
    }
}

// ---------------- FIPS 180-4 SHA-256 ----------------

const SHA256_K: [u32; 64] = [
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
];

pub fn sha256(msg: &[u8]) -> [u8; 32] {
    let mut h: [u32; 8] = [
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
        0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19,
    ];
    let bit_len = (msg.len() as u64) * 8;
    let pad_zeros = (55usize.wrapping_sub(msg.len())) & 63;
    let total_len = msg.len() + 1 + pad_zeros + 8;
    let mut buf = vec![0u8; total_len];
    buf[..msg.len()].copy_from_slice(msg);
    buf[msg.len()] = 0x80;
    buf[total_len - 8..].copy_from_slice(&bit_len.to_be_bytes());

    for block in buf.as_chunks::<64>().0 {
        let mut w = [0u32; 64];
        for i in 0..16 {
            w[i] = u32::from_be_bytes([
                block[4 * i],
                block[4 * i + 1],
                block[4 * i + 2],
                block[4 * i + 3],
            ]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }
        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut hh] = h;
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ ((!e) & g);
            let temp1 = hh
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(SHA256_K[i])
                .wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let temp2 = s0.wrapping_add(maj);

            hh = g;
            g = f;
            f = e;
            e = d.wrapping_add(temp1);
            d = c;
            c = b;
            b = a;
            a = temp1.wrapping_add(temp2);
        }
        h[0] = h[0].wrapping_add(a);
        h[1] = h[1].wrapping_add(b);
        h[2] = h[2].wrapping_add(c);
        h[3] = h[3].wrapping_add(d);
        h[4] = h[4].wrapping_add(e);
        h[5] = h[5].wrapping_add(f);
        h[6] = h[6].wrapping_add(g);
        h[7] = h[7].wrapping_add(hh);
    }

    let mut out = [0u8; 32];
    for (i, word) in h.iter().enumerate() {
        out[4 * i..4 * i + 4].copy_from_slice(&word.to_be_bytes());
    }
    out
}

/// Exact `int(hashlib.sha256(str(x).encode()).hexdigest(), 16) % m` (matches Stage-0 Python `rt_exp_1._sha`).
pub fn sha256_decimal_str_mod(x: u64, m: usize) -> usize {
    let s = x.to_string();
    let dig = sha256(s.as_bytes());
    let mut rem: u64 = 0;
    let m64 = m as u64;
    for &b in &dig {
        rem = ((rem << 8) | (b as u64)) % m64;
    }
    rem as usize
}

/// Deterministic FIPS 180-4 SHA-256 `(x, y, inf) -> [0, m)`.
pub fn sha256_xy_mod(x: u64, y: u64, inf: bool, m: usize) -> usize {
    let mut buf = [0u8; 17];
    buf[0] = u8::from(inf);
    buf[1..9].copy_from_slice(&x.to_le_bytes());
    buf[9..17].copy_from_slice(&y.to_le_bytes());
    let dig = sha256(&buf);
    let mut rem: u64 = 0;
    let m64 = m as u64;
    for &b in &dig {
        rem = ((rem << 8) | (b as u64)) % m64;
    }
    rem as usize
}

/// Deterministic even (`x`-only) FIPS 180-4 SHA-256 `x -> [0, m)` (`h(P) = h(-P)`).
pub fn sha256_x_even_mod(x: u64, m: usize) -> usize {
    let dig = sha256(&x.to_le_bytes());
    let mut rem: u64 = 0;
    let m64 = m as u64;
    for &b in &dig {
        rem = ((rem << 8) | (b as u64)) % m64;
    }
    rem as usize
}

// ---------------- Prime-Field F_p Primitives ----------------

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
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn fp_mul_c(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_mul += 1;
    fp_mul(a, b, p)
}

#[inline]
pub fn fp_sqr_c(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_sqr += 1;
    fp_mul(a, a, p)
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    for _ in 0..64 {
        if exp == 0 {
            break;
        }
        if (exp & 1) == 1 {
            acc = fp_mul(acc, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

/// Extended Euclidean modular inverse mod `p` (`x != 0`), explicit 128-iteration cap.
pub fn fp_inv(x: u64, p: u64) -> u64 {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (x % p) as i128;
    assert!(new_r != 0, "fp_inv on zero");
    for _ in 0..128 {
        if new_r == 0 {
            break;
        }
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "fp_inv gcd != 1");
    if t < 0 {
        t += p as i128;
    }
    t as u64
}

#[inline]
pub fn fp_inv_c(x: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_inv += 1;
    fp_inv(x, p)
}

/// Legendre symbol `(v | p) in {-1, 0, 1}`.
pub fn legendre_symbol(v: i64, p: u64) -> i32 {
    let p_i = p as i64;
    let rem = ((v % p_i) + p_i) % p_i;
    if rem == 0 {
        return 0;
    }
    let e = fp_pow(rem as u64, (p - 1) / 2, p);
    if e == 1 { 1 } else { -1 }
}

/// Montgomery batch inversion in-place; zero entries are left as zero and skipped cleanly.
/// Charges `1` `fp_inv` and `3 * (k - 1)` `fp_mul` for `k >= 1` non-zero entries.
pub fn batch_invert_in_place(vals: &mut [u64], p: u64, prefix_scratch: &mut Vec<u64>, ops: &mut OpCounter) {
    prefix_scratch.clear();
    prefix_scratch.reserve(vals.len());
    let mut acc = 1u64;
    let mut nz_count = 0usize;
    for &v in vals.iter() {
        prefix_scratch.push(acc);
        if v != 0 {
            if nz_count > 0 {
                acc = fp_mul_c(acc, v, p, ops);
            } else {
                acc = v;
            }
            nz_count += 1;
        }
    }
    if nz_count == 0 {
        return;
    }
    let mut inv_acc = fp_inv_c(acc, p, ops);
    let mut seen_rev = 0usize;
    for i in (0..vals.len()).rev() {
        let v = vals[i];
        if v != 0 {
            seen_rev += 1;
            if seen_rev < nz_count {
                let inv_v = fp_mul_c(inv_acc, prefix_scratch[i], p, ops);
                inv_acc = fp_mul_c(inv_acc, v, p, ops);
                vals[i] = inv_v;
            } else {
                vals[i] = inv_acc;
            }
        }
    }
}

// ---------------- Short Weierstrass Curve E / F_p ----------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct AffinePoint {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl AffinePoint {
    pub const INFINITY: Self = Self { x: 0, y: 0, inf: true };

    #[inline]
    pub const fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }

    #[inline]
    pub fn compressed_key(&self) -> u64 {
        if self.inf {
            u64::MAX
        } else {
            (self.x << 1) | (self.y & 1)
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: AffinePoint,
}

impl CurveFp {
    pub fn is_on_curve(&self, pt: AffinePoint) -> bool {
        if pt.inf {
            return true;
        }
        let p = self.p;
        let lhs = fp_mul(pt.y, pt.y, p);
        let x2 = fp_mul(pt.x, pt.x, p);
        let x3 = fp_mul(x2, pt.x, p);
        let ax = fp_mul(self.a, pt.x, p);
        let rhs = fp_add(fp_add(x3, ax, p), self.b, p);
        lhs == rhs
    }

    #[inline]
    pub fn neg(&self, pt: AffinePoint) -> AffinePoint {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            AffinePoint::new(pt.x, self.p - pt.y)
        }
    }

    pub fn add_uncounted(&self, p1: AffinePoint, p2: AffinePoint) -> AffinePoint {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        let p = self.p;
        if p1.x == p2.x {
            if fp_add(p1.y, p2.y, p) == 0 {
                return AffinePoint::INFINITY;
            }
            // Tangent doubling
            let x1_sq = fp_mul(p1.x, p1.x, p);
            let num = fp_add(fp_add(fp_add(x1_sq, x1_sq, p), x1_sq, p), self.a, p);
            let den = fp_add(p1.y, p1.y, p);
            let lam = fp_mul(num, fp_inv(den, p), p);
            let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), p1.x, p), p2.x, p);
            let y3 = fp_sub(fp_mul(lam, fp_sub(p1.x, x3, p), p), p1.y, p);
            return AffinePoint::new(x3, y3);
        }
        let num = fp_sub(p2.y, p1.y, p);
        let den = fp_sub(p2.x, p1.x, p);
        let lam = fp_mul(num, fp_inv(den, p), p);
        let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), p1.x, p), p2.x, p);
        let y3 = fp_sub(fp_mul(lam, fp_sub(p1.x, x3, p), p), p1.y, p);
        AffinePoint::new(x3, y3)
    }

    pub fn add_counted(&self, p1: AffinePoint, p2: AffinePoint, ops: &mut OpCounter) -> AffinePoint {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        let p = self.p;
        let lam = if p1.x == p2.x {
            if fp_add(p1.y, p2.y, p) == 0 {
                return AffinePoint::INFINITY;
            }
            let x1_sq = fp_sqr_c(p1.x, p, ops);
            let num = fp_add(fp_add(fp_add(x1_sq, x1_sq, p), x1_sq, p), self.a, p);
            let den = fp_add(p1.y, p1.y, p);
            let inv_den = fp_inv_c(den, p, ops);
            fp_mul_c(num, inv_den, p, ops)
        } else {
            let num = fp_sub(p2.y, p1.y, p);
            let den = fp_sub(p2.x, p1.x, p);
            let inv_den = fp_inv_c(den, p, ops);
            fp_mul_c(num, inv_den, p, ops)
        };
        let lam2 = fp_sqr_c(lam, p, ops);
        let x3 = fp_sub(fp_sub(lam2, p1.x, p), p2.x, p);
        let y3 = fp_sub(fp_mul_c(lam, fp_sub(p1.x, x3, p), p, ops), p1.y, p);
        AffinePoint::new(x3, y3)
    }

    /// Width-batched pairwise affine additions `out[i] = p1[i] + p2[i]` sharing one Montgomery
    /// batch inversion across each slice call.
    #[allow(clippy::too_many_arguments)]
    pub fn batch_add_pairs(
        &self,
        p1: &[AffinePoint],
        p2: &[AffinePoint],
        out: &mut [AffinePoint],
        dens: &mut Vec<u64>,
        nums: &mut Vec<u64>,
        scratch: &mut Vec<u64>,
        ops: &mut OpCounter,
    ) {
        let k = p1.len();
        assert_eq!(k, p2.len());
        assert_eq!(k, out.len());
        let p = self.p;
        dens.clear();
        nums.clear();
        dens.reserve(k);
        nums.reserve(k);

        for i in 0..k {
            let a = p1[i];
            let b = p2[i];
            if a.inf || b.inf {
                dens.push(0);
                nums.push(0);
            } else if a.x == b.x {
                if fp_add(a.y, b.y, p) == 0 {
                    dens.push(0);
                    nums.push(0);
                } else {
                    let x2 = fp_sqr_c(a.x, p, ops);
                    let num = fp_add(fp_add(fp_add(x2, x2, p), x2, p), self.a, p);
                    let den = fp_add(a.y, a.y, p);
                    dens.push(den);
                    nums.push(num);
                }
            } else {
                dens.push(fp_sub(b.x, a.x, p));
                nums.push(fp_sub(b.y, a.y, p));
            }
        }

        batch_invert_in_place(dens, p, scratch, ops);

        for i in 0..k {
            let a = p1[i];
            let b = p2[i];
            if a.inf {
                out[i] = b;
            } else if b.inf {
                out[i] = a;
            } else if dens[i] == 0 {
                out[i] = AffinePoint::INFINITY;
            } else {
                let lam = fp_mul_c(nums[i], dens[i], p, ops);
                let lam2 = fp_sqr_c(lam, p, ops);
                let x3 = fp_sub(fp_sub(lam2, a.x, p), b.x, p);
                let y3 = fp_sub(fp_mul_c(lam, fp_sub(a.x, x3, p), p, ops), a.y, p);
                out[i] = AffinePoint::new(x3, y3);
            }
        }
    }

    pub fn scalar_mul_uncounted(&self, mut base: AffinePoint, mut k: u64) -> AffinePoint {
        let mut acc = AffinePoint::INFINITY;
        for _ in 0..64 {
            if k == 0 {
                break;
            }
            if (k & 1) == 1 {
                acc = self.add_uncounted(acc, base);
            }
            base = self.add_uncounted(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn scalar_mul_counted(&self, mut base: AffinePoint, mut k: u64, ops: &mut OpCounter) -> AffinePoint {
        let mut acc = AffinePoint::INFINITY;
        for _ in 0..64 {
            if k == 0 {
                break;
            }
            if (k & 1) == 1 {
                acc = self.add_counted(acc, base, ops);
            }
            base = self.add_counted(base, base, ops);
            k >>= 1;
        }
        acc
    }

    /// Build exact whole-group discrete-log table `pts[0..n]` where `pts[i] = [i]g`
    /// in `O(n)` batched affine steps (`O(n / 64)` field inversions instead of `n`).
    pub fn build_dlog_table(&self) -> Vec<AffinePoint> {
        let n = self.n as usize;
        assert!(self.is_on_curve(self.g) && !self.g.inf);
        let mut pts = vec![AffinePoint::INFINITY; n];
        if n == 0 {
            return pts;
        }
        let block = 64usize.min(n);
        let mut cur = AffinePoint::INFINITY;
        for item in pts.iter_mut().take(block) {
            *item = cur;
            cur = self.add_uncounted(cur, self.g);
        }
        // Step block-by-block using width-64 Montgomery batch addition!
        let step_pt = cur; // [block] * g
        let mut filled = block;
        let mut p1_buf = Vec::with_capacity(block);
        let mut p2_buf = Vec::with_capacity(block);
        let mut out_buf = vec![AffinePoint::INFINITY; block];
        let mut dens = Vec::with_capacity(block);
        let mut nums = Vec::with_capacity(block);
        let mut scratch = Vec::with_capacity(block);
        let mut dummy_ops = OpCounter::default();

        while filled < n {
            let chunk = (n - filled).min(block);
            p1_buf.clear();
            p2_buf.clear();
            p1_buf.extend_from_slice(&pts[filled - block..filled - block + chunk]);
            p2_buf.resize(chunk, step_pt);
            out_buf.resize(chunk, AffinePoint::INFINITY);
            self.batch_add_pairs(
                &p1_buf,
                &p2_buf,
                &mut out_buf,
                &mut dens,
                &mut nums,
                &mut scratch,
                &mut dummy_ops,
            );
            pts[filled..filled + chunk].copy_from_slice(&out_buf);
            filled += chunk;
        }
        let wrap = self.add_uncounted(pts[n - 1], self.g);
        assert!(wrap.inf, "generator did not have exact order n={}", self.n);
        pts
    }
}
