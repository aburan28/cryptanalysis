#![forbid(unsafe_code)]

/// Deterministic SplitMix64 PRNG (zero external dependencies).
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

    pub fn next_bit(&mut self) -> bool {
        (self.next_u64() & 1) != 0
    }

    pub fn next_usize(&mut self, bound: usize) -> usize {
        assert!(bound > 0);
        (self.next_u64() as usize) % bound
    }
}

/// Binary extension field F_{2^n} = F_2[alpha] / (poly), for 2 <= n <= 24.
#[derive(Clone, Debug)]
pub struct Gf2n {
    pub n: usize,
    pub poly: u32,
    pub mask: u32,
}

impl Gf2n {
    pub fn canonical(n: usize) -> Self {
        let poly = match n {
            7 => 0x83,
            9 => 0x211,
            11 => 0x805,
            12 => 0x1053,
            15 => 0x8003,
            _ => panic!("unsupported extension degree n={n}"),
        };
        Self {
            n,
            poly,
            mask: (1u32 << n) - 1,
        }
    }

    #[cfg(test)]
    #[inline]
    pub fn add(&self, a: u32, b: u32) -> u32 {
        (a ^ b) & self.mask
    }

    #[inline]
    pub fn mul(&self, mut a: u32, mut b: u32) -> u32 {
        let mut res = 0u32;
        let top = 1u32 << self.n;
        for _ in 0..self.n {
            if (b & 1) != 0 {
                res ^= a;
            }
            b >>= 1;
            a <<= 1;
            if (a & top) != 0 {
                a ^= self.poly;
            }
        }
        res & self.mask
    }

    #[inline]
    pub fn sq(&self, a: u32) -> u32 {
        self.mul(a, a)
    }

    pub fn pow(&self, mut base: u32, mut exp: u32) -> u32 {
        let mut res = 1u32;
        base &= self.mask;
        for _ in 0..32 {
            if exp == 0 {
                break;
            }
            if (exp & 1) != 0 {
                res = self.mul(res, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        res
    }

    pub fn inv(&self, a: u32) -> u32 {
        assert!(a != 0, "inversion of zero in GF(2^n)");
        let exp = (1u32 << self.n) - 2;
        self.pow(a, exp)
    }

    pub fn trace(&self, a: u32) -> u32 {
        let mut acc = 0u32;
        let mut cur = a & self.mask;
        for _ in 0..self.n {
            acc ^= cur;
            cur = self.sq(cur);
        }
        acc & 1
    }

    /// Solve z^2 + z = c in F_{2^n}; returns Some(z) if Tr(c) == 0, else None.
    pub fn solve_artin_schreier(&self, c: u32) -> Option<u32> {
        if self.trace(c) != 0 {
            return None;
        }
        // Build linear system M * z = c where M_j = (alpha^j)^2 + alpha^j.
        // Column j is M(alpha^j) as an n-bit vector; represent augmented matrix rows.
        let mut cols = vec![0u32; self.n];
        for (j, col) in cols.iter_mut().enumerate() {
            let ej = 1u32 << j;
            *col = self.sq(ej) ^ ej;
        }
        // Rows: row[i] has bit j = bit i of cols[j], and bit n = bit i of c.
        let mut rows = vec![0u64; self.n];
        for (i, row) in rows.iter_mut().enumerate() {
            let mut r = 0u64;
            for (j, &col) in cols.iter().enumerate() {
                if ((col >> i) & 1) != 0 {
                    r |= 1u64 << j;
                }
            }
            if ((c >> i) & 1) != 0 {
                r |= 1u64 << self.n;
            }
            *row = r;
        }
        // Gaussian elimination over F_2 on variables 0..n
        let mut piv_col = vec![None; self.n];
        let mut r_idx = 0usize;
        for col in 0..self.n {
            let mut found = None;
            for (r, &row) in rows.iter().enumerate().skip(r_idx) {
                if ((row >> col) & 1) != 0 {
                    found = Some(r);
                    break;
                }
            }
            let Some(p) = found else {
                continue;
            };
            rows.swap(r_idx, p);
            let prow = rows[r_idx];
            for (r, row) in rows.iter_mut().enumerate() {
                if r != r_idx && ((*row >> col) & 1) != 0 {
                    *row ^= prow;
                }
            }
            piv_col[r_idx] = Some(col);
            r_idx += 1;
        }
        // Check consistency and read off solution with free variable = 0
        let mut z = 0u32;
        for (r, &row) in rows.iter().enumerate() {
            let rhs = ((row >> self.n) & 1) != 0;
            if let Some(col) = piv_col[r] {
                if rhs {
                    z |= 1u32 << col;
                }
            } else if rhs {
                return None;
            }
        }
        debug_assert_eq!(self.sq(z) ^ z, c & self.mask);
        Some(z)
    }

    /// Check irreducibility of self.poly over F_2 by testing gcd(x^{2^d} + x, poly) for 1 <= d <= n/2.
    #[cfg(test)]
    pub fn is_irreducible(&self) -> bool {
        // Compute x^{2^n} mod poly == x, and for every prime divisor p of n, gcd(x^{2^{n/p}} + x, poly) == 1
        let mut cur = 2u32; // alpha
        for _ in 0..self.n {
            cur = self.sq(cur);
        }
        if cur != 2u32 {
            return false;
        }
        for d in 1..=(self.n / 2) {
            if !self.n.is_multiple_of(d) {
                continue;
            }
            let mut x_pow = 2u32;
            for _ in 0..d {
                x_pow = self.sq(x_pow);
            }
            let diff = x_pow ^ 2u32;
            if poly_gcd_u32(diff, self.poly) != 1 {
                return false;
            }
        }
        true
    }
}

#[cfg(test)]
fn poly_deg_u32(p: u32) -> i32 {
    if p == 0 {
        -1
    } else {
        31 - p.leading_zeros() as i32
    }
}

#[cfg(test)]
fn poly_gcd_u32(mut a: u32, mut b: u32) -> u32 {
    for _ in 0..64 {
        if b == 0 {
            return a;
        }
        while poly_deg_u32(a) >= poly_deg_u32(b) && a != 0 {
            let shift = (poly_deg_u32(a) - poly_deg_u32(b)) as u32;
            a ^= b << shift;
        }
        std::mem::swap(&mut a, &mut b);
    }
    a
}

/// Ordinary binary elliptic curve E: y^2 + x*y = x^3 + a*x^2 + b over F_{2^n}.
#[derive(Clone, Debug)]
pub struct BinaryCurve {
    pub field: Gf2n,
    pub a: u32,
    pub b: u32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Inf,
    Affine(u32, u32),
}

impl BinaryCurve {
    pub fn new(field: Gf2n, a: u32, b: u32) -> Self {
        assert!(b != 0, "ordinary binary curve requires b != 0");
        Self {
            a: a & field.mask,
            b: b & field.mask,
            field,
        }
    }

    #[cfg(test)]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = self.field.sq(y) ^ self.field.mul(x, y);
                let x2 = self.field.sq(x);
                let x3 = self.field.mul(x2, x);
                let rhs = x3 ^ self.field.mul(self.a, x2) ^ self.b;
                lhs == rhs
            }
        }
    }

    #[cfg(test)]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, x ^ y),
        }
    }

    pub fn lift_x(&self, x: u32) -> Vec<Point> {
        let x = x & self.field.mask;
        if x == 0 {
            // y^2 = b => y = b^{2^{n-1}}
            let mut y = self.b;
            for _ in 0..(self.field.n - 1) {
                y = self.field.sq(y);
            }
            return vec![Point::Affine(0, y)];
        }
        let inv_x = self.field.inv(x);
        let inv_x2 = self.field.sq(inv_x);
        let c = x ^ self.a ^ self.field.mul(self.b, inv_x2);
        if let Some(z) = self.field.solve_artin_schreier(c) {
            let y1 = self.field.mul(x, z);
            let y2 = y1 ^ x;
            vec![Point::Affine(x, y1), Point::Affine(x, y2)]
        } else {
            Vec::new()
        }
    }

    pub fn add(&self, p: Point, q: Point) -> Point {
        match (p, q) {
            (Point::Inf, r) | (r, Point::Inf) => r,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == (x2 ^ y2) {
                        return Point::Inf;
                    }
                    // Point doubling
                    if x1 == 0 {
                        return Point::Inf;
                    }
                    let lam = x1 ^ self.field.mul(y1, self.field.inv(x1));
                    let x3 = self.field.sq(lam) ^ lam ^ self.a;
                    let y3 = self.field.sq(x1) ^ self.field.mul(lam ^ 1, x3);
                    Point::Affine(x3, y3)
                } else {
                    let lam = self.field.mul(y1 ^ y2, self.field.inv(x1 ^ x2));
                    let x3 = self.field.sq(lam) ^ lam ^ x1 ^ x2 ^ self.a;
                    let y3 = self.field.mul(lam, x1 ^ x3) ^ x3 ^ y1;
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    /// S_3(x1, x2, x3) = (x1*x2 + x1*x3 + x2*x3)^2 + x1*x2*x3 + B.
    #[cfg(test)]
    pub fn s3_eval(&self, x1: u32, x2: u32, x3: u32) -> u32 {
        let s2 = self.field.mul(x1, x2) ^ self.field.mul(x1, x3) ^ self.field.mul(x2, x3);
        let s3 = self.field.mul(self.field.mul(x1, x2), x3);
        self.field.sq(s2) ^ s3 ^ self.b
    }

    /// Sample a decomposable target R = P1 + P2 + P3 with x(Pi) in V = span(1..alpha^{k-1}),
    /// returning (R_x, u_witness = x(P1+P2), x1, x2, x3).
    pub fn sample_decomposable_target(
        &self,
        k: usize,
        rng: &mut SplitMix64,
    ) -> (u32, u32, u32, u32, u32) {
        let v_size = 1usize << k;
        let mut candidates = Vec::with_capacity(v_size);
        for x in 1..v_size {
            let pts = self.lift_x(x as u32);
            for pt in pts {
                candidates.push(pt);
            }
        }
        assert!(
            candidates.len() >= 3,
            "insufficient factor-base points for n={}, k={}",
            self.field.n,
            k
        );
        for _ in 0..4096 {
            let i1 = rng.next_usize(candidates.len());
            let i2 = rng.next_usize(candidates.len());
            let i3 = rng.next_usize(candidates.len());
            if i1 == i2 || i1 == i3 || i2 == i3 {
                continue;
            }
            let p1 = candidates[i1];
            let p2 = candidates[i2];
            let p3 = candidates[i3];
            let p12 = self.add(p1, p2);
            let r = self.add(p12, p3);
            if let (
                Point::Affine(x1, _),
                Point::Affine(x2, _),
                Point::Affine(x3, _),
                Point::Affine(u, _),
                Point::Affine(rx, _),
            ) = (p1, p2, p3, p12, r)
            {
                if rx != 0 && u != 0 && x1 != x2 && u != x3 {
                    return (rx, u, x1, x2, x3);
                }
            }
        }
        panic!("failed to sample decomposable target within 4096 attempts");
    }
}
