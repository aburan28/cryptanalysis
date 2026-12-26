//! Deterministic PRNG and exact arithmetic in GF(2^n) for prime n in {17, 19, 23}.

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

    pub fn next_usize(&mut self, bound: usize) -> usize {
        (self.next_u64() as usize) % bound
    }
}

#[derive(Clone, Debug)]
pub struct Gf2n {
    pub n: usize,
    pub mod_poly: u32,
    pub mask: u32,
    /// Precomputed trace mask: bit i is Tr(t^i).
    pub trace_mask: u32,
    /// Precomputed half-trace basis: ht_basis[i] = H(t^i) for odd n.
    pub ht_basis: Vec<u32>,
    /// Optional O(1) log/exp tables for n <= 20 (speeds up mul/sq/inv by ~15x).
    log_tbl: Vec<u32>,
    exp_tbl: Vec<u32>,
}

impl Gf2n {
    pub fn new(n: usize) -> Self {
        let mod_poly: u32 = match n {
            17 => (1u32 << 17) | (1u32 << 3) | 1,
            19 => (1u32 << 19) | (1u32 << 5) | (1u32 << 2) | (1u32 << 1) | 1,
            23 => (1u32 << 23) | (1u32 << 5) | 1,
            _ => panic!("Unsupported GF(2^n) degree n={n}"),
        };
        let mask = (1u32 << n) - 1;
        let mut field = Self {
            n,
            mod_poly,
            mask,
            trace_mask: 0,
            ht_basis: vec![0; n],
            log_tbl: Vec::new(),
            exp_tbl: Vec::new(),
        };
        if n <= 20 {
            let order = (1usize << n) - 1;
            let mut log_tbl = vec![0u32; 1usize << n];
            let mut exp_tbl = vec![0u32; 2 * order + 2];
            // Find deterministic primitive element g (for prime n=17, 19, 2^n - 1 is Mersenne prime,
            // so EVERY element != 0, 1 is primitive!).
            let mut cur = 1u32;
            let g = 2u32; // t is primitive for Mersenne-prime order 2^17-1 and 2^19-1.
            for e in 0..order {
                log_tbl[cur as usize] = e as u32;
                exp_tbl[e] = cur;
                exp_tbl[e + order] = cur;
                cur = field.mul_slow(cur, g);
            }
            debug_assert_eq!(cur, 1);
            field.log_tbl = log_tbl;
            field.exp_tbl = exp_tbl;
        }
        // Precompute trace and half-trace on monomial basis t^i.
        let mut tmask = 0u32;
        for i in 0..n {
            let mut cur = 1u32 << i;
            let mut tr = cur;
            for _ in 1..n {
                cur = field.sq(cur);
                tr ^= cur;
            }
            debug_assert!(tr == 0 || tr == 1);
            if tr == 1 {
                tmask |= 1u32 << i;
            }
            // Half-trace H(x) = sum_{j=0}^{(n-1)/2} x^{2^{2j}} (valid for odd n).
            let mut hcur = 1u32 << i;
            let mut ht = hcur;
            for _ in 0..(n - 1) / 2 {
                hcur = field.sq(field.sq(hcur));
                ht ^= hcur;
            }
            field.ht_basis[i] = ht;
        }
        field.trace_mask = tmask;
        field
    }

    #[inline]
    fn mul_slow(&self, mut a: u32, mut b: u32) -> u32 {
        let mut res = 0u32;
        let high_bit = 1u32 << self.n;
        while b != 0 {
            if (b & 1) != 0 {
                res ^= a;
            }
            a <<= 1;
            if (a & high_bit) != 0 {
                a ^= self.mod_poly;
            }
            b >>= 1;
        }
        res
    }

    #[inline]
    pub fn mul(&self, a: u32, b: u32) -> u32 {
        if a == 0 || b == 0 {
            return 0;
        }
        if !self.log_tbl.is_empty() {
            let s = (self.log_tbl[a as usize] + self.log_tbl[b as usize]) as usize;
            return self.exp_tbl[s];
        }
        self.mul_slow(a, b)
    }

    #[inline]
    pub fn sq(&self, a: u32) -> u32 {
        if a == 0 {
            return 0;
        }
        if !self.log_tbl.is_empty() {
            let l = self.log_tbl[a as usize] as usize;
            return self.exp_tbl[l + l];
        }
        self.mul_slow(a, a)
    }

    /// Multiplicative inverse in GF(2^n) via O(1) table (n <= 20) or extended binary Euclidean.
    pub fn inv(&self, a: u32) -> u32 {
        debug_assert_ne!(a, 0);
        if !self.log_tbl.is_empty() {
            let order = (1usize << self.n) - 1;
            let l = self.log_tbl[a as usize] as usize;
            return self.exp_tbl[order - l];
        }
        let mut u = a;
        let mut v = self.mod_poly;
        let mut g1 = 1u32;
        let mut g2 = 0u32;
        while u != 1 {
            let deg_u = 31 - u.leading_zeros() as i32;
            let deg_v = 31 - v.leading_zeros() as i32;
            let mut j = deg_u - deg_v;
            if j < 0 {
                std::mem::swap(&mut u, &mut v);
                std::mem::swap(&mut g1, &mut g2);
                j = -j;
            }
            u ^= v << (j as u32);
            g1 ^= g2 << (j as u32);
        }
        g1 & self.mask
    }

    #[inline]
    pub fn trace(&self, a: u32) -> u32 {
        (a & self.trace_mask).count_ones() & 1
    }

    /// Returns a solution z to z^2 + z = c if Tr(c) == 0, else None.
    pub fn solve_quad(&self, c: u32) -> Option<u32> {
        if self.trace(c) != 0 {
            return None;
        }
        let mut z = 0u32;
        let mut rem = c;
        while rem != 0 {
            let bit = rem.trailing_zeros() as usize;
            z ^= self.ht_basis[bit];
            rem &= rem - 1;
        }
        debug_assert_eq!(self.sq(z) ^ z, c);
        Some(z)
    }

    /// Test whether `vecs` are linearly independent over F_2.
    pub fn is_f2_independent(&self, vecs: &[u32]) -> bool {
        let mut basis: Vec<u32> = Vec::with_capacity(vecs.len());
        for &v in vecs {
            let mut x = v & self.mask;
            for &b in &basis {
                let pivot = 1u32 << (31 - b.leading_zeros());
                if (x & pivot) != 0 {
                    x ^= b;
                }
            }
            if x == 0 {
                return false;
            }
            basis.push(x);
            basis.sort_by(|a, b| b.cmp(a));
        }
        true
    }

    /// Deterministic normal basis [alpha, alpha^2, ..., alpha^{2^{n-1}}] over F_2.
    pub fn find_normal_basis(&self, seed: u64) -> Vec<u32> {
        let mut rng = SplitMix64::new(seed);
        for attempt in 0..10_000u32 {
            let alpha = if attempt < 64 {
                (attempt + 1) & self.mask
            } else {
                (rng.next_u64() as u32) & self.mask
            };
            if alpha == 0 {
                continue;
            }
            let mut cols = Vec::with_capacity(self.n);
            let mut cur = alpha;
            for _ in 0..self.n {
                cols.push(cur);
                cur = self.sq(cur);
            }
            if self.is_f2_independent(&cols) {
                return cols;
            }
        }
        panic!("Failed to find normal basis for GF(2^{})", self.n);
    }

    /// Generate a deterministic random F_2-basis (columns of GL_n(F_2)).
    pub fn random_basis(&self, rng: &mut SplitMix64) -> Vec<u32> {
        let mut basis_raw = Vec::with_capacity(self.n);
        let mut reduced: Vec<u32> = Vec::with_capacity(self.n);
        while basis_raw.len() < self.n {
            let cand = (rng.next_u64() as u32) & self.mask;
            let mut x = cand;
            for &b in &reduced {
                let pivot = 1u32 << (31 - b.leading_zeros());
                if (x & pivot) != 0 {
                    x ^= b;
                }
            }
            if x != 0 {
                basis_raw.push(cand);
                reduced.push(x);
                reduced.sort_by(|a, b| b.cmp(a));
            }
        }
        basis_raw
    }

    /// Generate a deterministic l-dimensional subspace V subset GF(2^n) (all 2^l elements).
    pub fn random_subspace_elements(&self, dim: usize, rng: &mut SplitMix64) -> Vec<u32> {
        let full = self.random_basis(rng);
        let gens = &full[..dim];
        let mut elems = Vec::with_capacity(1usize << dim);
        elems.push(0u32);
        for &g in gens {
            let len = elems.len();
            for i in 0..len {
                elems.push(elems[i] ^ g);
            }
        }
        elems
    }

    /// Weight <= 2 Hamming ball in a given basis: all weight-1 and weight-2 combinations.
    pub fn hamming_ball_w2(&self, basis: &[u32]) -> Vec<u32> {
        let n = basis.len();
        let mut out = Vec::with_capacity(n + n * (n - 1) / 2);
        for &b in basis {
            out.push(b);
        }
        for i in 0..n {
            for j in (i + 1)..n {
                out.push(basis[i] ^ basis[j]);
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn field_inverses_and_normal_basis() {
        for &n in &[17usize, 19, 23] {
            let f = Gf2n::new(n);
            assert_eq!(f.trace(1), 1);
            let mut rng = SplitMix64::new(12345 + n as u64);
            for _ in 0..200 {
                let a = ((rng.next_u64() as u32) & f.mask).max(1);
                let inv = f.inv(a);
                assert_eq!(f.mul(a, inv), 1);
                let c = (rng.next_u64() as u32) & f.mask;
                if let Some(z) = f.solve_quad(c) {
                    assert_eq!(f.sq(z) ^ z, c);
                } else {
                    assert_eq!(f.trace(c), 1);
                }
            }
            let nb = f.find_normal_basis(42);
            assert_eq!(nb.len(), n);
            assert!(f.is_f2_independent(&nb));
            // Verify Frobenius cyclically shifts the normal basis
            for i in 0..n {
                assert_eq!(f.sq(nb[i]), nb[(i + 1) % n]);
            }
            // Verify weight<=2 ball is Frobenius-stable
            let ball = f.hamming_ball_w2(&nb);
            assert_eq!(ball.len(), n * (n + 1) / 2);
            let mut sorted = ball.clone();
            sorted.sort_unstable();
            for &x in &ball {
                assert!(sorted.binary_search(&f.sq(x)).is_ok());
            }
        }
    }
}
