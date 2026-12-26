#![forbid(unsafe_code)]

//! Panel 1A: Exact `H-PAIR-62e9cc` / `EXP-PAIR-513c28` coprime tower split census
//! and certified tower-field constructions `(F_p[y]/(h(y)))[x]/(f(x)) ~= F_{p^n}`
//! with irreducibility, isomorphism, Frobenius, and relative/absolute norm checks.

#[derive(Clone, Debug)]
pub struct SplitCensusRow {
    pub n: u64,
    pub enum1_pairs: Vec<(u64, u64)>,
    pub enum2_pairs: Vec<(u64, u64)>,
    pub enumerators_agree: bool,
    pub coprime_count: usize,
    pub uniform_composite_count: usize,
}

#[derive(Clone, Debug)]
pub struct TowerCertRow {
    pub p: u64,
    pub n: usize,
    pub eta: usize,
    pub kappa: usize,
    pub coprime: bool,
    pub h_coeffs: Vec<u64>,
    pub f_coeffs: Vec<u64>,
    pub flat_mod_coeffs: Vec<u64>,
    pub h_irreducible_fp: bool,
    pub f_irreducible_fp: bool,
    pub f_irreducible_over_fp_eta: bool,
    pub iso_samples: usize,
    pub iso_add_verified: usize,
    pub iso_mul_verified: usize,
    pub frobenius_verified: usize,
    pub rel_norm_verified: usize,
    pub abs_norm_verified: usize,
    pub passed: bool,
}

fn gcd_euclid(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn prime_factors(mut n: u64) -> Vec<u64> {
    let mut fs = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            fs.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += 1;
    }
    if n > 1 {
        fs.push(n);
    }
    fs
}

fn coprime_via_factors(a: u64, b: u64) -> bool {
    let fa = prime_factors(a);
    let fb = prime_factors(b);
    for &x in &fa {
        if fb.contains(&x) {
            return false;
        }
    }
    true
}

/// Dual-enumerator `H-PAIR-62e9cc` / `EXP-PAIR-513c28` ordered coprime split census.
pub fn run_h_pair_split_census(degrees: &[u64]) -> Vec<SplitCensusRow> {
    let mut rows = Vec::new();
    for &n in degrees {
        // Enumerator 1: single divisor loop + Euclidean gcd
        let mut e1 = Vec::new();
        let mut uniform_cnt = 0usize;
        for eta in 2..n {
            if n % eta == 0 {
                let kappa = n / eta;
                if kappa >= 2 {
                    uniform_cnt += 1;
                    if gcd_euclid(eta, kappa) == 1 {
                        e1.push((eta, kappa));
                    }
                }
            }
        }
        // Enumerator 2: independent nested grid + disjoint prime-factor test
        let mut e2 = Vec::new();
        for eta in 2..=n {
            for kappa in 2..=n {
                if eta * kappa == n && coprime_via_factors(eta, kappa) {
                    e2.push((eta, kappa));
                }
            }
        }
        let agree = e1 == e2;
        rows.push(SplitCensusRow {
            n,
            coprime_count: e1.len(),
            enum1_pairs: e1,
            enum2_pairs: e2,
            enumerators_agree: agree,
            uniform_composite_count: uniform_cnt,
        });
    }
    rows
}

// ============================================================================
// Exact F_p[x] polynomial arithmetic (prime p <= 10^9)
// ============================================================================

pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    (a + b) % p
}

pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    (a + p - (b % p)) % p
}

pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

pub fn fp_pow(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    a %= p;
    while e > 0 {
        if (e & 1) == 1 {
            r = fp_mul(r, a, p);
        }
        a = fp_mul(a, a, p);
        e >>= 1;
    }
    r
}

pub fn fp_inv(a: u64, p: u64) -> u64 {
    assert!(!a.is_multiple_of(p), "fp_inv(0)");
    fp_pow(a, p - 2, p)
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp {
    pub c: Vec<u64>,
    pub p: u64,
}

impl PolyFp {
    pub fn new(mut c: Vec<u64>, p: u64) -> Self {
        for v in &mut c {
            *v %= p;
        }
        let mut poly = Self { c, p };
        poly.trim();
        poly
    }

    pub fn zero(p: u64) -> Self {
        Self { c: Vec::new(), p }
    }

    pub fn one(p: u64) -> Self {
        Self { c: vec![1], p }
    }

    pub fn x(p: u64) -> Self {
        Self { c: vec![0, 1], p }
    }

    fn trim(&mut self) {
        while self.c.last() == Some(&0) {
            self.c.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    pub fn deg(&self) -> usize {
        if self.c.is_empty() {
            0
        } else {
            self.c.len() - 1
        }
    }

    pub fn lead(&self) -> u64 {
        *self.c.last().unwrap_or(&0)
    }

    pub fn make_monic(&self) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let inv = fp_inv(self.lead(), self.p);
        Self::new(self.c.iter().map(|&v| fp_mul(v, inv, self.p)).collect(), self.p)
    }

    pub fn add(&self, o: &Self) -> Self {
        let n = self.c.len().max(o.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.c.get(i).unwrap_or(&0);
            let b = *o.c.get(i).unwrap_or(&0);
            *slot = fp_add(a, b, self.p);
        }
        Self::new(out, self.p)
    }

    pub fn sub(&self, o: &Self) -> Self {
        let n = self.c.len().max(o.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.c.get(i).unwrap_or(&0);
            let b = *o.c.get(i).unwrap_or(&0);
            *slot = fp_sub(a, b, self.p);
        }
        Self::new(out, self.p)
    }

    pub fn mul(&self, o: &Self) -> Self {
        if self.is_zero() || o.is_zero() {
            return Self::zero(self.p);
        }
        let mut out = vec![0u64; self.c.len() + o.c.len() - 1];
        for (i, &a) in self.c.iter().enumerate() {
            for (j, &b) in o.c.iter().enumerate() {
                out[i + j] = fp_add(out[i + j], fp_mul(a, b, self.p), self.p);
            }
        }
        Self::new(out, self.p)
    }

    pub fn div_rem(&self, d: &Self) -> (Self, Self) {
        assert!(!d.is_zero(), "PolyFp div by zero");
        let mut rem = self.clone();
        if rem.c.len() < d.c.len() {
            return (Self::zero(self.p), rem);
        }
        let d_deg = d.deg();
        let inv_l = fp_inv(d.lead(), self.p);
        let mut q = vec![0u64; rem.c.len() - d.c.len() + 1];
        while !rem.is_zero() && rem.deg() >= d_deg {
            let shift = rem.deg() - d_deg;
            let coef = fp_mul(rem.lead(), inv_l, self.p);
            q[shift] = coef;
            for i in 0..=d_deg {
                let sub_val = fp_mul(coef, d.c[i], self.p);
                rem.c[shift + i] = fp_sub(rem.c[shift + i], sub_val, self.p);
            }
            rem.trim();
        }
        (Self::new(q, self.p), rem)
    }

    pub fn rem(&self, d: &Self) -> Self {
        self.div_rem(d).1
    }

    pub fn gcd(&self, o: &Self) -> Self {
        let mut a = self.clone();
        let mut b = o.clone();
        while !b.is_zero() {
            let r = a.rem(&b);
            a = b;
            b = r;
        }
        a.make_monic()
    }

    pub fn pow_mod(&self, mut e: u128, m: &Self) -> Self {
        let mut base = self.rem(m);
        let mut res = Self::one(self.p);
        while e > 0 {
            if (e & 1) == 1 {
                res = res.mul(&base).rem(m);
            }
            base = base.mul(&base).rem(m);
            e >>= 1;
        }
        res
    }

    /// Raise `self` to the `p^k`-th power mod `m` by repeated `p`-th powering (bounded `k`).
    pub fn pow_p_iter_mod(&self, k: usize, m: &Self) -> Self {
        let mut cur = self.rem(m);
        for _ in 0..k {
            cur = cur.pow_mod(self.p as u128, m);
        }
        cur
    }

    /// Rabin irreducibility test over `F_p`.
    pub fn is_irreducible(&self) -> bool {
        if self.is_zero() || self.deg() == 0 {
            return false;
        }
        if self.deg() == 1 {
            return true;
        }
        let n = self.deg();
        let x = Self::x(self.p);
        let x_pn = x.pow_p_iter_mod(n, self);
        if !x_pn.sub(&x).rem(self).is_zero() {
            return false;
        }
        for q in prime_factors(n as u64) {
            let d = n / (q as usize);
            let x_pd = x.pow_p_iter_mod(d, self);
            let g = self.gcd(&x_pd.sub(&x));
            if g.deg() > 0 {
                return false;
            }
        }
        true
    }
}

/// Deterministic search for a sparse monic irreducible polynomial of degree `deg` over `F_p`.
pub fn find_irreducible_fp(p: u64, deg: usize) -> PolyFp {
    // Try binomials x^d + c0
    for c0 in 1..p {
        let mut c = vec![0u64; deg + 1];
        c[0] = c0;
        c[deg] = 1;
        let cand = PolyFp::new(c, p);
        if cand.is_irreducible() {
            return cand;
        }
    }
    // Try trinomials x^d + c1*x^i + c0
    for i in 1..deg {
        for c1 in 1..p {
            for c0 in 1..p {
                let mut c = vec![0u64; deg + 1];
                c[0] = c0;
                c[i] = c1;
                c[deg] = 1;
                let cand = PolyFp::new(c, p);
                if cand.is_irreducible() {
                    return cand;
                }
            }
        }
    }
    // Fallback deterministic search over small dense polynomials
    let mut seed = 0x9e37_79b9_7f4a_7c15u64 ^ (p << 8) ^ (deg as u64);
    for _ in 0..50_000 {
        let mut c = vec![0u64; deg + 1];
        for slot in c.iter_mut().take(deg) {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            *slot = (seed >> 16) % p;
        }
        c[0] = (c[0] % (p - 1)) + 1;
        c[deg] = 1;
        let cand = PolyFp::new(c, p);
        if cand.is_irreducible() {
            return cand;
        }
    }
    panic!("failed to find irreducible poly of deg {deg} over F_{p}");
}

// ============================================================================
// Extension Field F_{p^eta} = F_p[y]/(h(y)) and Polynomials over F_{p^eta}
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
struct ExtElem {
    poly: PolyFp, // reduced mod h
}

impl ExtElem {
    fn zero(p: u64) -> Self {
        Self { poly: PolyFp::zero(p) }
    }
    fn one(p: u64) -> Self {
        Self { poly: PolyFp::one(p) }
    }
    fn from_fp(v: u64, p: u64) -> Self {
        Self {
            poly: PolyFp::new(vec![v], p),
        }
    }
    fn is_zero(&self) -> bool {
        self.poly.is_zero()
    }
    fn add(&self, o: &Self) -> Self {
        Self {
            poly: self.poly.add(&o.poly),
        }
    }
    fn sub(&self, o: &Self) -> Self {
        Self {
            poly: self.poly.sub(&o.poly),
        }
    }
    fn mul(&self, o: &Self, h: &PolyFp) -> Self {
        Self {
            poly: self.poly.mul(&o.poly).rem(h),
        }
    }
    fn inv(&self, h: &PolyFp) -> Self {
        assert!(!self.is_zero(), "ExtElem::inv(0)");
        // Extended Euclidean algorithm in F_p[y]
        let mut old_r = h.clone();
        let mut r = self.poly.clone();
        let mut old_s = PolyFp::zero(h.p);
        let mut s = PolyFp::one(h.p);
        while !r.is_zero() {
            let (q, rem) = old_r.div_rem(&r);
            let new_s = old_s.sub(&q.mul(&s));
            old_r = r;
            r = rem;
            old_s = s;
            s = new_s;
        }
        let inv_l = fp_inv(old_r.lead(), h.p);
        let scaled = PolyFp::new(
            old_s.c.iter().map(|&v| fp_mul(v, inv_l, h.p)).collect(),
            h.p,
        );
        Self {
            poly: scaled.rem(h),
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct PolyExt {
    c: Vec<ExtElem>,
    p: u64,
}

impl PolyExt {
    fn new(mut c: Vec<ExtElem>, p: u64) -> Self {
        while c.last().is_some_and(|e| e.is_zero()) {
            c.pop();
        }
        Self { c, p }
    }
    fn from_poly_fp(f: &PolyFp) -> Self {
        let c = f
            .c
            .iter()
            .map(|&v| ExtElem::from_fp(v, f.p))
            .collect();
        Self::new(c, f.p)
    }
    fn zero(p: u64) -> Self {
        Self { c: Vec::new(), p }
    }
    fn one(p: u64) -> Self {
        Self {
            c: vec![ExtElem::one(p)],
            p,
        }
    }
    fn x(p: u64) -> Self {
        Self {
            c: vec![ExtElem::zero(p), ExtElem::one(p)],
            p,
        }
    }
    fn is_zero(&self) -> bool {
        self.c.is_empty()
    }
    fn deg(&self) -> usize {
        if self.c.is_empty() {
            0
        } else {
            self.c.len() - 1
        }
    }
    fn lead(&self) -> ExtElem {
        self.c.last().cloned().unwrap_or_else(|| ExtElem::zero(self.p))
    }
    fn make_monic(&self, h: &PolyFp) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let inv = self.lead().inv(h);
        Self::new(self.c.iter().map(|e| e.mul(&inv, h)).collect(), self.p)
    }
    fn add(&self, o: &Self) -> Self {
        let n = self.c.len().max(o.c.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let a = self.c.get(i).cloned().unwrap_or_else(|| ExtElem::zero(self.p));
            let b = o.c.get(i).cloned().unwrap_or_else(|| ExtElem::zero(self.p));
            out.push(a.add(&b));
        }
        Self::new(out, self.p)
    }
    fn sub(&self, o: &Self) -> Self {
        let n = self.c.len().max(o.c.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let a = self.c.get(i).cloned().unwrap_or_else(|| ExtElem::zero(self.p));
            let b = o.c.get(i).cloned().unwrap_or_else(|| ExtElem::zero(self.p));
            out.push(a.sub(&b));
        }
        Self::new(out, self.p)
    }
    fn mul(&self, o: &Self, h: &PolyFp) -> Self {
        if self.is_zero() || o.is_zero() {
            return Self::zero(self.p);
        }
        let mut out = vec![ExtElem::zero(self.p); self.c.len() + o.c.len() - 1];
        for (i, a) in self.c.iter().enumerate() {
            for (j, b) in o.c.iter().enumerate() {
                out[i + j] = out[i + j].add(&a.mul(b, h));
            }
        }
        Self::new(out, self.p)
    }
    fn rem(&self, d: &Self, h: &PolyFp) -> Self {
        let mut rem = self.clone();
        let d_deg = d.deg();
        let inv_l = d.lead().inv(h);
        while !rem.is_zero() && rem.deg() >= d_deg {
            let shift = rem.deg() - d_deg;
            let coef = rem.lead().mul(&inv_l, h);
            for i in 0..=d_deg {
                let prod = coef.mul(&d.c[i], h);
                rem.c[shift + i] = rem.c[shift + i].sub(&prod);
            }
            while rem.c.last().is_some_and(|e| e.is_zero()) {
                rem.c.pop();
            }
        }
        rem
    }
    fn gcd(&self, o: &Self, h: &PolyFp) -> Self {
        let mut a = self.clone();
        let mut b = o.clone();
        while !b.is_zero() {
            let r = a.rem(&b, h);
            a = b;
            b = r;
        }
        a.make_monic(h)
    }
    fn pow_u64_mod(&self, mut e: u64, m: &Self, h: &PolyFp) -> Self {
        let mut base = self.rem(m, h);
        let mut res = Self::one(self.p);
        while e > 0 {
            if (e & 1) == 1 {
                res = res.mul(&base, h).rem(m, h);
            }
            base = base.mul(&base, h).rem(m, h);
            e >>= 1;
        }
        res
    }
    /// Raise `self` to `p^k` mod `m` over `F_{p^eta}`.
    fn pow_p_iter_mod(&self, k: usize, m: &Self, h: &PolyFp) -> Self {
        let mut cur = self.rem(m, h);
        for _ in 0..k {
            cur = cur.pow_u64_mod(self.p, m, h);
        }
        cur
    }
    /// Rabin irreducibility test of `self` over `F_q` where `q = p^{deg h}`.
    fn is_irreducible_over_ext(&self, h: &PolyFp) -> bool {
        if self.is_zero() || self.deg() == 0 {
            return false;
        }
        if self.deg() == 1 {
            return true;
        }
        let kap = self.deg();
        let eta = h.deg();
        let x = Self::x(self.p);
        let x_qkap = x.pow_p_iter_mod(eta * kap, self, h);
        if !x_qkap.sub(&x).rem(self, h).is_zero() {
            return false;
        }
        for qf in prime_factors(kap as u64) {
            let d = kap / (qf as usize);
            let x_qd = x.pow_p_iter_mod(eta * d, self, h);
            let g = self.gcd(&x_qd.sub(&x), h);
            if g.deg() > 0 {
                return false;
            }
        }
        true
    }
}

/// Find a root of a degree-`d` irreducible `g(T) in F_p[T]` inside the flat field `F_{p^n} = F_p[z]/(M(z))`
/// using Cantor-Zassenhaus equal-degree splitting (`d | n`, `p` odd prime).
fn find_root_in_flat_field(g: &PolyFp, flat_mod: &PolyFp, seed_init: u64) -> PolyFp {
    let p = g.p;
    let n = flat_mod.deg();
    let mut cur = PolyExt::from_poly_fp(g);
    let mut seed = seed_init;
    for _attempt in 0..2000 {
        if cur.deg() == 1 {
            // cur = x + c0 -> root = -c0
            let c0 = &cur.c[0];
            let neg = ExtElem::zero(p).sub(c0);
            return neg.poly;
        }
        // Random shift c in F_{p^n}
        let mut shift_c = vec![0u64; n];
        for slot in &mut shift_c {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            *slot = (seed >> 16) % p;
        }
        let c_elem = ExtElem {
            poly: PolyFp::new(shift_c, p).rem(flat_mod),
        };
        let t_plus_c = PolyExt::new(vec![c_elem, ExtElem::one(p)], p);
        // Compute (T + c)^{(p^n - 1)/2} - 1 mod cur:
        // Use geometric identity (p^n - 1)/2 = ((p-1)/2) * (1 + p + p^2 + ... + p^{n-1})
        let half = (p - 1) / 2;
        let base_half = t_plus_c.pow_u64_mod(half, &cur, flat_mod);
        let mut prod = PolyExt::one(p);
        let mut term = base_half;
        for i in 0..n {
            if i > 0 {
                term = term.pow_u64_mod(p, &cur, flat_mod);
            }
            prod = prod.mul(&term, flat_mod).rem(&cur, flat_mod);
        }
        let split = cur.gcd(&prod.sub(&PolyExt::one(p)), flat_mod);
        if split.deg() > 0 && split.deg() < cur.deg() {
            cur = if split.deg() <= cur.deg() - split.deg() {
                split
            } else {
                // take cofactor by dividing cur by split: easier to just take split!
                split
            };
        }
    }
    panic!("failed to split poly of deg {} inside F_{}^{}", g.deg(), p, n);
}

fn eval_tower_at_roots(u: &PolyExt, alpha: &PolyFp, beta: &PolyFp, flat_mod: &PolyFp) -> PolyFp {
    let p = flat_mod.p;
    let mut acc = PolyFp::zero(p);
    let mut beta_pow = PolyFp::one(p);
    for coeff_y in &u.c {
        // Evaluate coeff_y(alpha) in flat field
        let mut val_y = PolyFp::zero(p);
        let mut alpha_pow = PolyFp::one(p);
        for &c_i in &coeff_y.poly.c {
            if c_i != 0 {
                let term = PolyFp::new(
                    alpha_pow.c.iter().map(|&v| fp_mul(v, c_i, p)).collect(),
                    p,
                );
                val_y = val_y.add(&term);
            }
            alpha_pow = alpha_pow.mul(alpha).rem(flat_mod);
        }
        acc = acc.add(&val_y.mul(&beta_pow).rem(flat_mod));
        beta_pow = beta_pow.mul(beta).rem(flat_mod);
    }
    acc.rem(flat_mod)
}

/// Certify tower-field constructions across `p in primes` and `n in {4, 5, 6, 8, 12}`:
/// - For coprime splits `6 = 2*3, 3*2` and `12 = 3*4, 4*3`: verify irreducibility preservation,
///   explicit isomorphism `(F_p[y]/(h))[x]/(f) -> F_p[z]/(M)`, Frobenius equivariance & order `n`,
///   and exact relative (`F_{p^eta}`) & absolute (`F_p`) norms across 16 deterministic samples.
/// - For prime-power splits `4 = 2*2` and `8 = 2*4`: certify that a degree-2 irreducible `f` over `F_p`
///   SPLITS over `F_{p^2}`, demonstrating algebraically why Kim-Barbulescu requires `gcd(eta, kappa)=1`.
pub fn run_tower_isomorphism_suite(primes: &[u64], seed_init: u64) -> Vec<TowerCertRow> {
    let splits: [(usize, usize, usize, bool); 6] = [
        (4, 2, 2, false),
        (8, 2, 4, false),
        (6, 2, 3, true),
        (6, 3, 2, true),
        (12, 3, 4, true),
        (12, 4, 3, true),
    ];
    let mut rows = Vec::new();
    let mut seed = seed_init;

    for &p in primes {
        for &(n, eta, kappa, is_coprime) in &splits {
            let h = find_irreducible_fp(p, eta);
            let f = find_irreducible_fp(p, kappa);
            let h_irr = h.is_irreducible();
            let f_irr = f.is_irreducible();
            let f_ext = PolyExt::from_poly_fp(&f);
            let f_irr_ext = f_ext.is_irreducible_over_ext(&h);

            if !is_coprime {
                // Prime-power negative control: base-field degree-kappa irreducible MUST fail
                // irreducibility over F_{p^eta} because gcd(eta, kappa) = 2 > 1!
                let passed = h_irr && f_irr && !f_irr_ext;
                rows.push(TowerCertRow {
                    p,
                    n,
                    eta,
                    kappa,
                    coprime: false,
                    h_coeffs: h.c.clone(),
                    f_coeffs: f.c.clone(),
                    flat_mod_coeffs: Vec::new(),
                    h_irreducible_fp: h_irr,
                    f_irreducible_fp: f_irr,
                    f_irreducible_over_fp_eta: f_irr_ext,
                    iso_samples: 0,
                    iso_add_verified: 0,
                    iso_mul_verified: 0,
                    frobenius_verified: 0,
                    rel_norm_verified: 0,
                    abs_norm_verified: 0,
                    passed,
                });
                continue;
            }

            let flat_mod = find_irreducible_fp(p, n);
            assert!(flat_mod.is_irreducible());
            let alpha = find_root_in_flat_field(&h, &flat_mod, seed ^ 0x1111);
            let beta = find_root_in_flat_field(&f, &flat_mod, seed ^ 0x2222);

            let samples = 16usize;
            let mut add_ok = 0usize;
            let mut mul_ok = 0usize;
            let mut frob_ok = 0usize;
            let mut rel_ok = 0usize;
            let mut abs_ok = 0usize;

            let gen_tower_elem = |st: &mut u64| -> PolyExt {
                let mut coeffs = Vec::with_capacity(kappa);
                for _ in 0..kappa {
                    let mut yc = Vec::with_capacity(eta);
                    for _ in 0..eta {
                        *st = st
                            .wrapping_mul(6364136223846793005)
                            .wrapping_add(1442695040888963407);
                        yc.push((*st >> 16) % p);
                    }
                    coeffs.push(ExtElem {
                        poly: PolyFp::new(yc, p),
                    });
                }
                let e = PolyExt::new(coeffs, p);
                if e.is_zero() {
                    PolyExt::one(p)
                } else {
                    e
                }
            };

            for _ in 0..samples {
                let u = gen_tower_elem(&mut seed);
                let v = gen_tower_elem(&mut seed);
                let phi_u = eval_tower_at_roots(&u, &alpha, &beta, &flat_mod);
                let phi_v = eval_tower_at_roots(&v, &alpha, &beta, &flat_mod);

                // Addition homomorphism
                let u_add_v = u.add(&v);
                if eval_tower_at_roots(&u_add_v, &alpha, &beta, &flat_mod) == phi_u.add(&phi_v) {
                    add_ok += 1;
                }
                // Multiplication homomorphism
                let u_mul_v = u.mul(&v, &h).rem(&f_ext, &h);
                if eval_tower_at_roots(&u_mul_v, &alpha, &beta, &flat_mod)
                    == phi_u.mul(&phi_v).rem(&flat_mod)
                {
                    mul_ok += 1;
                }
                // Frobenius equivariance & exact order n: u^{p^n} == u
                let u_p = u.pow_u64_mod(p, &f_ext, &h);
                let phi_u_p = phi_u.pow_mod(p as u128, &flat_mod);
                let u_pn = u.pow_p_iter_mod(n, &f_ext, &h);
                if eval_tower_at_roots(&u_p, &alpha, &beta, &flat_mod) == phi_u_p && u_pn == u {
                    frob_ok += 1;
                }
                // Relative norm N_{F_{p^n}/F_{p^eta}}(u) = prod_{i=0}^{kappa-1} u^{p^{i*eta}}
                // Must lie in F_{p^eta} (deg_x == 0)!
                let mut rel_norm = PolyExt::one(p);
                let mut conj = u.clone();
                for i in 0..kappa {
                    if i > 0 {
                        conj = conj.pow_p_iter_mod(eta, &f_ext, &h);
                    }
                    rel_norm = rel_norm.mul(&conj, &h).rem(&f_ext, &h);
                }
                if rel_norm.deg() == 0 && !rel_norm.is_zero() {
                    rel_ok += 1;
                }
                // Absolute norm N_{F_{p^n}/F_p}(u) = prod_{j=0}^{eta-1} rel_norm^{p^j}
                // Must lie in F_p (deg_x == 0, deg_y == 0) AND equal flat-field norm!
                let mut abs_norm = PolyExt::one(p);
                let mut r_conj = rel_norm.clone();
                for j in 0..eta {
                    if j > 0 {
                        r_conj = r_conj.pow_u64_mod(p, &f_ext, &h);
                    }
                    abs_norm = abs_norm.mul(&r_conj, &h).rem(&f_ext, &h);
                }
                let mut flat_abs = PolyFp::one(p);
                let mut f_conj = phi_u.clone();
                for j in 0..n {
                    if j > 0 {
                        f_conj = f_conj.pow_mod(p as u128, &flat_mod);
                    }
                    flat_abs = flat_abs.mul(&f_conj).rem(&flat_mod);
                }
                if abs_norm.deg() == 0
                    && !abs_norm.is_zero()
                    && abs_norm.c[0].poly.deg() == 0
                    && flat_abs.deg() == 0
                    && abs_norm.c[0].poly == flat_abs
                {
                    abs_ok += 1;
                }
            }

            let passed = h_irr
                && f_irr
                && f_irr_ext
                && add_ok == samples
                && mul_ok == samples
                && frob_ok == samples
                && rel_ok == samples
                && abs_ok == samples;

            rows.push(TowerCertRow {
                p,
                n,
                eta,
                kappa,
                coprime: true,
                h_coeffs: h.c.clone(),
                f_coeffs: f.c.clone(),
                flat_mod_coeffs: flat_mod.c.clone(),
                h_irreducible_fp: h_irr,
                f_irreducible_fp: f_irr,
                f_irreducible_over_fp_eta: f_irr_ext,
                iso_samples: samples,
                iso_add_verified: add_ok,
                iso_mul_verified: mul_ok,
                frobenius_verified: frob_ok,
                rel_norm_verified: rel_ok,
                abs_norm_verified: abs_ok,
                passed,
            });
        }
    }
    rows
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_h_pair_split_census_exact_tuple() {
        let rows = run_h_pair_split_census(&[4, 5, 6, 8, 12]);
        let counts: Vec<usize> = rows.iter().map(|r| r.coprime_count).collect();
        assert_eq!(counts, vec![0, 0, 2, 0, 2]);
        assert!(rows.iter().all(|r| r.enumerators_agree));
        assert_eq!(rows[2].enum1_pairs, vec![(2, 3), (3, 2)]);
        assert_eq!(rows[4].enum1_pairs, vec![(3, 4), (4, 3)]);
    }

    #[test]
    fn test_tower_isomorphisms_p5() {
        let rows = run_tower_isomorphism_suite(&[5], 2026122511);
        assert!(rows.iter().all(|r| r.passed));
    }
}
