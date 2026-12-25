#![forbid(unsafe_code)]

//! Zero-dependency synthetic toy prime-field HNP Kannan-embedding LLL solver
//! and cycle-free Pollard's rho baseline.

use std::time::Instant;

// ---------------------------------------------------------------------------
// Seeded PRNG (SplitMix64)
// ---------------------------------------------------------------------------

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
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Uniform in `[0, bound)` using rejection sampling.
    pub fn next_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }

    /// Uniform in `[1, bound - 1]`.
    pub fn next_nonzero(&mut self, bound: u64) -> u64 {
        assert!(bound > 1);
        1 + self.next_range(bound - 1)
    }
}

// ---------------------------------------------------------------------------
// Modular arithmetic mod m (m < 2^63)
// ---------------------------------------------------------------------------

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= m as u128 {
        (s - m as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

/// Extended Euclidean modular inverse for `a != 0` mod prime `m`.
pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if a == 0 || m <= 1 {
        return None;
    }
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

// ---------------------------------------------------------------------------
// Short Weierstrass prime-order elliptic curve y^2 = x^3 + a x + b (mod p)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Inf,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub name: &'static str,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
}

impl Curve {
    pub fn toy32() -> Self {
        Self {
            name: "toy32",
            bits: 32,
            p: 4_294_967_111,
            a: 4_294_959_663,
            b: 247_646,
            n: 4_294_866_787,
            g: Point::Affine {
                x: 1,
                y: 3_619_403_276,
            },
        }
    }

    pub fn toy48() -> Self {
        Self {
            name: "toy48",
            bits: 48,
            p: 281_474_976_700_667,
            a: 281_474_976_700_059,
            b: 5_776,
            n: 281_474_966_277_431,
            g: Point::Affine {
                x: 8,
                y: 236_750_312_321_278,
            },
        }
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine { x, y } => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine { x, y } => Point::Affine {
                x,
                y: if y == 0 { 0 } else { self.p - y },
            },
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let (x1, y1) = match p1 {
            Point::Inf => return p2,
            Point::Affine { x, y } => (x, y),
        };
        let (x2, y2) = match p2 {
            Point::Inf => return p1,
            Point::Affine { x, y } => (x, y),
        };
        let p = self.p;
        let lam = if x1 == x2 {
            if add_mod(y1, y2, p) == 0 {
                return Point::Inf;
            }
            let num = add_mod(mul_mod(3, mul_mod(x1, x1, p), p), self.a, p);
            let den = add_mod(y1, y1, p);
            let inv = inv_mod(den, p).expect("nonzero denominator");
            mul_mod(num, inv, p)
        } else {
            let num = sub_mod(y2, y1, p);
            let den = sub_mod(x2, x1, p);
            let inv = inv_mod(den, p).expect("nonzero denominator");
            mul_mod(num, inv, p)
        };
        let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
        let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
        Point::Affine { x: x3, y: y3 }
    }

    pub fn mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base);
            }
        }
        acc
    }

    #[inline]
    pub fn bitlen_n(&self) -> u32 {
        64 - self.n.leading_zeros()
    }
}

// ---------------------------------------------------------------------------
// Synthetic ECDSA signer with controlled MSB nonce leakage
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
pub struct Signature {
    pub r: u64,
    pub s: u64,
    pub z: u64,
}

#[derive(Clone, Debug)]
pub struct HnpInstance {
    pub d_secret: u64,
    pub q_pub: Point,
    pub leak_bits: u32,
    pub sigs: Vec<Signature>,
}

pub fn generate_hnp_instance(
    curve: &Curve,
    leak_bits: u32,
    d_sig: usize,
    rng: &mut SplitMix64,
) -> HnpInstance {
    let d_secret = rng.next_nonzero(curve.n);
    let q_pub = curve.mul(d_secret, curve.g);
    let n_bits = curve.bitlen_n();
    assert!(leak_bits < n_bits);

    let k_bound = if leak_bits == 0 {
        curve.n
    } else {
        let shift = n_bits - leak_bits;
        (1u64 << shift).min(curve.n)
    };
    assert!(k_bound > 2);

    let mut sigs = Vec::with_capacity(d_sig);
    while sigs.len() < d_sig {
        let k = rng.next_nonzero(k_bound);
        let z = rng.next_nonzero(curve.n);
        let r_pt = curve.mul(k, curve.g);
        let r = match r_pt {
            Point::Inf => continue,
            Point::Affine { x, .. } => x % curve.n,
        };
        if r == 0 {
            continue;
        }
        let k_inv = match inv_mod(k, curve.n) {
            Some(v) => v,
            None => continue,
        };
        let num = add_mod(z, mul_mod(r, d_secret, curve.n), curve.n);
        let s = mul_mod(k_inv, num, curve.n);
        if s == 0 {
            continue;
        }
        let sig = Signature { r, s, z };
        debug_assert!(verify_sig_equation(curve, q_pub, &sig, r_pt));
        sigs.push(sig);
    }

    HnpInstance {
        d_secret,
        q_pub,
        leak_bits,
        sigs,
    }
}

pub fn verify_sig_equation(curve: &Curve, q_pub: Point, sig: &Signature, r_pt: Point) -> bool {
    let Some(s_inv) = inv_mod(sig.s, curve.n) else {
        return false;
    };
    let u1 = mul_mod(s_inv, sig.z, curve.n);
    let u2 = mul_mod(s_inv, sig.r, curve.n);
    let lhs = curve.add(curve.mul(u1, curve.g), curve.mul(u2, q_pub));
    lhs == r_pt
}

// ---------------------------------------------------------------------------
// Double-double (106-bit significand) floating point for stable Gram-Schmidt
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct Dd {
    hi: f64,
    lo: f64,
}

impl Dd {
    const ZERO: Self = Self { hi: 0.0, lo: 0.0 };

    #[inline]
    fn from_i128(v: i128) -> Self {
        let hi = v as f64;
        let rem = v - (hi as i128);
        let lo = rem as f64;
        Self::quick_two_sum(hi, lo)
    }

    #[inline]
    fn from_f64(x: f64) -> Self {
        Self { hi: x, lo: 0.0 }
    }

    #[inline]
    fn to_f64(self) -> f64 {
        self.hi + self.lo
    }

    #[inline]
    fn quick_two_sum(a: f64, b: f64) -> Self {
        let s = a + b;
        let e = b - (s - a);
        Self { hi: s, lo: e }
    }

    #[inline]
    fn two_sum(a: f64, b: f64) -> Self {
        let s = a + b;
        let bb = s - a;
        let e = (a - (s - bb)) + (b - bb);
        Self { hi: s, lo: e }
    }

    #[inline]
    fn split(a: f64) -> (f64, f64) {
        let c = 134_217_729.0 * a; // 2^27 + 1
        let hi = c - (c - a);
        let lo = a - hi;
        (hi, lo)
    }

    #[inline]
    fn two_prod(a: f64, b: f64) -> Self {
        let p = a * b;
        let (a_hi, a_lo) = Self::split(a);
        let (b_hi, b_lo) = Self::split(b);
        let e = ((a_hi * b_hi - p) + a_hi * b_lo + a_lo * b_hi) + a_lo * b_lo;
        Self { hi: p, lo: e }
    }

    #[inline]
    fn add(self, other: Self) -> Self {
        let s = Self::two_sum(self.hi, other.hi);
        let t = Self::two_sum(self.lo, other.lo);
        let c = s.lo + t.hi;
        let v = Self::quick_two_sum(s.hi, c);
        Self::quick_two_sum(v.hi, v.lo + t.lo)
    }

    #[inline]
    fn sub(self, other: Self) -> Self {
        self.add(Self {
            hi: -other.hi,
            lo: -other.lo,
        })
    }

    #[inline]
    fn mul(self, other: Self) -> Self {
        let p = Self::two_prod(self.hi, other.hi);
        let e = p.lo + (self.hi * other.lo + self.lo * other.hi);
        Self::quick_two_sum(p.hi, e)
    }

    #[inline]
    fn div(self, other: Self) -> Self {
        let q1 = self.hi / other.hi;
        let r1 = self.sub(other.mul(Self::from_f64(q1)));
        let q2 = r1.hi / other.hi;
        let r2 = r1.sub(other.mul(Self::from_f64(q2)));
        let q3 = r2.hi / other.hi;
        let out = Self::quick_two_sum(q1, q2);
        out.add(Self::from_f64(q3))
    }

    #[inline]
    fn neg(self) -> Self {
        Self {
            hi: -self.hi,
            lo: -self.lo,
        }
    }

    #[inline]
    fn abs_gt_half(self) -> bool {
        let a = if self.hi < 0.0 { self.neg() } else { self };
        a.hi > 0.5 || (a.hi == 0.5 && a.lo > 0.0)
    }

    #[inline]
    fn round_to_i128(self) -> Option<i128> {
        let f = self.to_f64().round();
        if !f.is_finite() || f.abs() > 1.0e30 {
            return None;
        }
        let hi_i = f as i128;
        let diff = self.sub(Self::from_i128(hi_i)).to_f64();
        let adj = diff.round() as i128;
        hi_i.checked_add(adj)
    }
}

// ---------------------------------------------------------------------------
// Exact i128 Kannan-embedding HNP lattice + LLL reduction
// ---------------------------------------------------------------------------

pub fn build_kannan_basis(curve: &Curve, inst: &HnpInstance) -> Vec<Vec<i128>> {
    let n = curve.n;
    let m = inst.sigs.len();
    let dim = m + 2;
    let scale: i128 = 1i128 << (inst.leak_bits + 1);
    let n_bits = curve.bitlen_n();
    let midpoint = if inst.leak_bits == 0 {
        n / 2
    } else {
        1u64 << (n_bits - inst.leak_bits - 1)
    };

    let mut basis = vec![vec![0i128; dim]; dim];
    for (i, sig) in inst.sigs.iter().enumerate() {
        let s_inv = inv_mod(sig.s, n).expect("nonzero s");
        let t_i = mul_mod(s_inv, sig.r, n);
        let a_i = mul_mod(s_inv, sig.z, n);
        let u_i = sub_mod(a_i, midpoint % n, n);

        basis[i][i] = scale * (n as i128);
        basis[m][i] = scale * (t_i as i128);
        basis[m + 1][i] = scale * (u_i as i128);
    }
    basis[m][m] = 1;
    basis[m + 1][m + 1] = n as i128;
    basis
}

#[derive(Clone, Debug)]
pub struct LllSolveResult {
    pub recovered: Option<u64>,
    pub exact_verified: bool,
    pub canonical_row: bool,
    pub lll_iters: u64,
    pub swaps: u64,
    pub elapsed_ns: u64,
    pub overflowed: bool,
}

fn dot_dd(a: &[Dd], b: &[Dd]) -> Dd {
    let mut acc = Dd::ZERO;
    for (x, y) in a.iter().zip(b.iter()) {
        acc = acc.add(x.mul(*y));
    }
    acc
}

fn compute_gso(basis: &[Vec<i128>], bstar: &mut [Vec<Dd>], mu: &mut [Vec<Dd>], norm_sq: &mut [Dd]) {
    let d = basis.len();
    for i in 0..d {
        for c in 0..d {
            bstar[i][c] = Dd::from_i128(basis[i][c]);
        }
        for j in 0..i {
            let denom = norm_sq[j];
            if denom.hi == 0.0 && denom.lo == 0.0 {
                mu[i][j] = Dd::ZERO;
                continue;
            }
            let num = dot_dd(&bstar[i], &bstar[j]);
            let m_ij = num.div(denom);
            mu[i][j] = m_ij;
            let (head, tail) = bstar.split_at_mut(i);
            for (dst, &src) in tail[0].iter_mut().zip(head[j].iter()) {
                *dst = dst.sub(m_ij.mul(src));
            }
        }
        norm_sq[i] = dot_dd(&bstar[i], &bstar[i]);
    }
}

fn size_reduce_row(basis: &mut [Vec<i128>], k: usize, j: usize, q: i128) -> bool {
    if q == 0 {
        return true;
    }
    let (low, high) = if j < k {
        let (a, b) = basis.split_at_mut(k);
        (&a[j], &mut b[0])
    } else {
        let (a, b) = basis.split_at_mut(j);
        (&b[0], &mut a[k])
    };
    for (dst, &src) in high.iter_mut().zip(low.iter()) {
        let Some(prod) = q.checked_mul(src) else {
            return false;
        };
        let Some(updated) = dst.checked_sub(prod) else {
            return false;
        };
        *dst = updated;
    }
    true
}

fn candidate_mod_n(val: i128, n: u64) -> Option<u64> {
    let ni = n as i128;
    let r = val.rem_euclid(ni) as u64;
    if r == 0 {
        None
    } else {
        Some(r)
    }
}

pub fn solve_hnp_lll(curve: &Curve, inst: &HnpInstance) -> LllSolveResult {
    let t0 = Instant::now();
    let mut basis = build_kannan_basis(curve, inst);
    let d = basis.len();
    let m = inst.sigs.len();

    let mut bstar = vec![vec![Dd::ZERO; d]; d];
    let mut mu = vec![vec![Dd::ZERO; d]; d];
    let mut norm_sq = vec![Dd::ZERO; d];

    compute_gso(&basis, &mut bstar, &mut mu, &mut norm_sq);

    let delta = Dd::from_f64(0.99);
    let max_iters: u64 = 50_000;
    let mut iters: u64 = 0;
    let mut swaps: u64 = 0;
    let mut overflowed = false;
    let mut k = 1usize;

    while k < d && iters < max_iters {
        iters += 1;

        // Size-reduce row k against j = k-1 .. 0 with O(d) mu updates.
        for j in (0..k).rev() {
            if mu[k][j].abs_gt_half() {
                let Some(q) = mu[k][j].round_to_i128() else {
                    overflowed = true;
                    break;
                };
                if q != 0 {
                    if !size_reduce_row(&mut basis, k, j, q) {
                        overflowed = true;
                        break;
                    }
                    let q_dd = Dd::from_i128(q);
                    let (head, tail) = mu.split_at_mut(k);
                    let mu_k = &mut tail[0];
                    let mu_j = &head[j];
                    mu_k[j] = mu_k[j].sub(q_dd);
                    for (dst, &src) in mu_k.iter_mut().zip(mu_j.iter()).take(j) {
                        *dst = dst.sub(q_dd.mul(src));
                    }
                }
            }
        }
        if overflowed {
            break;
        }

        // Lovasz condition: ||b*_k||^2 >= (delta - mu_{k,k-1}^2) ||b*_{k-1}||^2
        let mu_prev = mu[k][k - 1];
        let lhs = norm_sq[k];
        let rhs = delta.sub(mu_prev.mul(mu_prev)).mul(norm_sq[k - 1]);
        if lhs.sub(rhs).to_f64() >= 0.0 {
            k += 1;
        } else {
            basis.swap(k, k - 1);
            swaps += 1;
            if swaps.is_multiple_of(64) {
                compute_gso(&basis, &mut bstar, &mut mu, &mut norm_sq);
            } else {
                // Standard O(d) Lovasz swap update for mu and norm_sq.
                let b_k1 = norm_sq[k - 1];
                let b_k = norm_sq[k];
                let mu_k_k1 = mu[k][k - 1];
                let b_new = b_k.add(mu_k_k1.mul(mu_k_k1).mul(b_k1));
                if b_new.hi == 0.0 && b_new.lo == 0.0 {
                    compute_gso(&basis, &mut bstar, &mut mu, &mut norm_sq);
                } else {
                    let mu_new = mu_k_k1.mul(b_k1).div(b_new);
                    let b_k_new = b_k.mul(b_k1).div(b_new);
                    norm_sq[k - 1] = b_new;
                    norm_sq[k] = b_k_new;
                    mu[k][k - 1] = mu_new;
                    let (head, tail) = mu.split_at_mut(k);
                    for (a, b) in head[k - 1].iter_mut().zip(tail[0].iter_mut()).take(k - 1) {
                        std::mem::swap(a, b);
                    }
                    for row in tail.iter_mut().take(d - k).skip(1) {
                        let t = row[k];
                        row[k] = row[k - 1].sub(mu_k_k1.mul(t));
                        row[k - 1] = t.add(mu_new.mul(row[k]));
                    }
                }
            }
            if k > 1 {
                k -= 1;
            }
        }
    }

    // Scan every reduced basis row for exact scalar recovery [d_hat]G == Q.
    let mut recovered = None;
    let mut canonical_row = false;
    for row in &basis {
        let embed = row[m + 1];
        let is_canon = embed == curve.n as i128 || embed == -(curve.n as i128);
        for &cand_raw in &[row[m], row[m].saturating_neg()] {
            if let Some(d_hat) = candidate_mod_n(cand_raw, curve.n) {
                if curve.mul(d_hat, curve.g) == inst.q_pub {
                    recovered = Some(d_hat);
                    canonical_row = is_canon;
                    break;
                }
            }
        }
        if recovered.is_some() {
            break;
        }
    }

    let elapsed_ns = t0.elapsed().as_nanos() as u64;
    let exact_verified = match recovered {
        Some(d_hat) => curve.mul(d_hat, curve.g) == inst.q_pub,
        None => false,
    };

    LllSolveResult {
        recovered,
        exact_verified,
        canonical_row,
        lll_iters: iters,
        swaps,
        elapsed_ns,
        overflowed,
    }
}

// ---------------------------------------------------------------------------
// Cycle-free Pollard's rho baseline (Brent's cycle detection, r-adding walk)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub recovered: Option<u64>,
    pub exact_verified: bool,
    pub group_ops: u64,
    pub elapsed_ns: u64,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

pub fn cyclefree_pollard_rho(curve: &Curve, q_pub: Point, seed: u64) -> RhoSolveResult {
    const BRANCHES: usize = 32;
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);

    let mut step_a = [0u64; BRANCHES];
    let mut step_b = [0u64; BRANCHES];
    let mut step_pt = [Point::Inf; BRANCHES];
    for i in 0..BRANCHES {
        step_a[i] = rng.next_nonzero(curve.n);
        step_b[i] = rng.next_nonzero(curve.n);
        step_pt[i] = curve.add(
            curve.mul(step_a[i], curve.g),
            curve.mul(step_b[i], q_pub),
        );
    }

    let step = |st: WalkState| -> WalkState {
        let idx = match st.pt {
            Point::Inf => 0,
            Point::Affine { x, .. } => (x as usize) % BRANCHES,
        };
        WalkState {
            pt: curve.add(st.pt, step_pt[idx]),
            a: add_mod(st.a, step_a[idx], curve.n),
            b: add_mod(st.b, step_b[idx], curve.n),
        }
    };

    let mut ops: u64 = 0;
    for restart in 0u64..16 {
        let a0 = rng.next_nonzero(curve.n);
        let b0 = rng.next_nonzero(curve.n);
        let start = WalkState {
            pt: curve.add(curve.mul(a0, curve.g), curve.mul(b0, q_pub)),
            a: a0,
            b: b0,
        };

        let mut tortoise = start;
        let mut hare = step(start);
        ops += 1;
        let mut power: u64 = 1;
        let mut lam: u64 = 1;
        let max_steps = 1u64 << 30;

        while tortoise.pt != hare.pt && ops < max_steps {
            if power == lam {
                tortoise = hare;
                power = power.saturating_mul(2);
                lam = 0;
            }
            hare = step(hare);
            lam += 1;
            ops += 1;
        }

        if tortoise.pt == hare.pt {
            let db = sub_mod(tortoise.b, hare.b, curve.n);
            if db != 0 {
                if let Some(db_inv) = inv_mod(db, curve.n) {
                    let da = sub_mod(hare.a, tortoise.a, curve.n);
                    let d_hat = mul_mod(da, db_inv, curve.n);
                    let ok = curve.mul(d_hat, curve.g) == q_pub;
                    let elapsed_ns = t0.elapsed().as_nanos() as u64;
                    return RhoSolveResult {
                        recovered: if ok { Some(d_hat) } else { None },
                        exact_verified: ok,
                        group_ops: ops,
                        elapsed_ns,
                    };
                }
            }
        }
        let _ = restart;
    }

    RhoSolveResult {
        recovered: None,
        exact_verified: false,
        group_ops: ops,
        elapsed_ns: t0.elapsed().as_nanos() as u64,
    }
}

// ---------------------------------------------------------------------------
// Unit tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn curves_valid_prime_order() {
        for curve in [Curve::toy32(), Curve::toy48()] {
            assert!(curve.is_on_curve(curve.g));
            assert_ne!(curve.g, Point::Inf);
            assert_eq!(curve.mul(curve.n, curve.g), Point::Inf);
            assert_eq!(curve.bitlen_n(), curve.bits);
        }
    }

    #[test]
    fn hnp_null_and_positive_toy32() {
        let curve = Curve::toy32();
        let mut rng = SplitMix64::new(42);
        let null_inst = generate_hnp_instance(&curve, 0, 12, &mut rng);
        let null_res = solve_hnp_lll(&curve, &null_inst);
        assert!(null_res.recovered.is_none());

        let pos_inst = generate_hnp_instance(&curve, 8, 8, &mut rng);
        let pos_res = solve_hnp_lll(&curve, &pos_inst);
        assert_eq!(pos_res.recovered, Some(pos_inst.d_secret));
        assert!(pos_res.exact_verified);
        assert!(!pos_res.overflowed);
    }

    #[test]
    fn hnp_positive_toy48() {
        let curve = Curve::toy48();
        let mut rng = SplitMix64::new(12345);
        let pos_inst = generate_hnp_instance(&curve, 8, 10, &mut rng);
        let pos_res = solve_hnp_lll(&curve, &pos_inst);
        assert_eq!(pos_res.recovered, Some(pos_inst.d_secret));
        assert!(pos_res.exact_verified);
        assert!(!pos_res.overflowed);
    }

    #[test]
    fn rho_recovers_exact_toy32() {
        let curve = Curve::toy32();
        let mut rng = SplitMix64::new(777);
        let d = rng.next_nonzero(curve.n);
        let q = curve.mul(d, curve.g);
        let res = cyclefree_pollard_rho(&curve, q, 999);
        assert_eq!(res.recovered, Some(d));
        assert!(res.exact_verified);
    }
}
